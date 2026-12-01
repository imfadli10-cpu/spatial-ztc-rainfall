# 01_simulation_study.R
# Simulation study for the spatial zero-inflated triple collocation (spatial ZTC) model.
# Each replicate is one independent single-thread job; replicates run in parallel across cores.
# Every finished replicate is saved immediately to results/sim/<scenario>/rep_<r>.rds and existing
# files are skipped, so an interrupted run resumes where it stopped.
#
# Jobs are dispatched by a memory-aware scheduler: a job starts only when its estimated peak memory
# fits into the remaining memory budget, so the run never exceeds the RAM limit given below.
#
# Usage (from the project root):
#   Rscript R/01_simulation_study.R                      # all scenarios, 100 replicates, cores - 1, 12 GB
#   Rscript R/01_simulation_study.R S01,S07 100 4 12     # scenarios, replicates, workers, memory budget (GB)
#   Rscript R/01_simulation_study.R "" 100 4 12          # all scenarios with explicit settings

suppressPackageStartupMessages({ library(TMB); library(fmesher); library(Matrix); library(parallel) })

args <- commandArgs(trailingOnly = TRUE)
n_rep <- if (length(args) >= 2) as.integer(args[2]) else 100L
n_workers <- if (length(args) >= 3) as.integer(args[3]) else max(1L, detectCores() - 1L)
mem_budget <- if (length(args) >= 4) as.numeric(args[4]) else 12      # GB available to the workers

# ---- compile the models once ----------------------------------------------------------------
for (m in c("ztc", "ztc_pixel")) {
  src <- file.path("src", paste0(m, ".cpp"))
  if (!file.exists(dynlib(file.path("src", m))) ||
      file.mtime(dynlib(file.path("src", m))) < file.mtime(src)) {
    TMB::compile(src, flags = "-O2 -w", framework = "TMBad")
  }
}

source("R/sim_functions.R")
scenarios <- scenario_table()
if (length(args) >= 1 && nchar(args[1]) > 0) scenarios <- scenarios[scenarios$scenario %in% strsplit(args[1], ",")[[1]], ]
dir.create(file.path("results", "sim"), recursive = TRUE, showWarnings = FALSE)
write.csv(scenario_table(), "results/sim_scenarios.csv", row.names = FALSE)

# ---- job list (skip replicates that are already saved) --------------------------------------
jobs <- do.call(rbind, lapply(seq_len(nrow(scenarios)), function(i) {
  data.frame(scn_row = i, scn_id = as.integer(sub("S", "", scenarios$scenario[i])), rep = seq_len(n_rep))
}))
out_file <- function(j) file.path("results", "sim", scenarios$scenario[jobs$scn_row[j]],
                                   sprintf("rep_%03d.rds", jobs$rep[j]))
for (s in scenarios$scenario) dir.create(file.path("results", "sim", s), recursive = TRUE, showWarnings = FALSE)
todo <- which(!file.exists(vapply(seq_len(nrow(jobs)), out_file, "")))
# Estimated peak memory (GB) of one replicate: about 43 kB per non-dry pixel-day in the TMBad tape
# (measured: 2.4 GB for 730 days x 100 pixels, 5.4 GB for 1825 days x 100 pixels), plus 15% margin.
job_mem <- function(j) {
  sc <- scenarios[jobs$scn_row[j], ]
  g <- true_globals(sc$pi)
  wet <- 1 - ((1 - sc$pi) * prod(1 - g$f) + sc$pi * prod(1 - plogis(g$h0)))
  1.15 * (0.4 + 43e-6 * sc$nday * sc$G^2 * wet)
}
mem <- vapply(seq_len(nrow(jobs)), job_mem, 0)
todo <- todo[order(-mem[todo])]               # largest jobs first
cat(sprintf("%d of %d replicates to run on %d workers, memory budget %.1f GB (largest job %.1f GB)\n",
            length(todo), nrow(jobs), n_workers, mem_budget, max(mem[todo], 0)))

run_job <- function(j) {
  f <- out_file(j)
  if (file.exists(f)) return("skipped")
  res <- run_replicate(scenarios[jobs$scn_row[j], ], jobs$rep[j], jobs$scn_id[j])
  tmp <- paste0(f, ".tmp")
  saveRDS(res, tmp); file.rename(tmp, f)       # atomic write: no half-written result files
  msg <- sprintf("%s %s rep %03d: spatial %s (%.0fs), pixel-wise %.0fs", format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                 res$scenario, res$rep, if (isTRUE(res$spatial$ok)) "ok" else paste("FAILED:", res$spatial$error),
                 res$spatial$time, res$pixelwise$time)
  cat(msg, "\n", file = file.path("results", "sim", "progress.log"), append = TRUE)
  msg
}

if (length(todo) > 0) {
  cl <- makeCluster(n_workers)                  # PSOCK: works on Windows, macOS and Linux

  clusterExport(cl, c("scenarios", "jobs", "out_file", "run_job"))
  clusterEvalQ(cl, {
    suppressPackageStartupMessages({ library(TMB); library(fmesher); library(Matrix) })
    source("R/sim_functions.R")
    dyn.load(dynlib("src/ztc")); dyn.load(dynlib("src/ztc_pixel"))
    try(TMB::openmp(1, DLL = "ztc"), silent = TRUE)
    NULL
  })
  # memory-aware dispatch: send the largest queued job that fits into the free memory
  safe_job <- function(j) tryCatch(run_job(j), error = function(e) {
    m <- paste("ERROR job", j, conditionMessage(e))
    cat(m, "\n", file = file.path("results", "sim", "progress.log"), append = TRUE); m
  })
  clusterExport(cl, "safe_job")
  queue <- todo; busy <- rep(NA_integer_, n_workers); n_fail <- 0L
  repeat {
    for (w in which(is.na(busy))) {
      free <- mem_budget - sum(mem[busy[!is.na(busy)]])
      fit <- queue[mem[queue] <= free]
      if (length(fit) == 0 && all(is.na(busy)) && length(queue) > 0) fit <- queue[1]   # too large: run alone
      if (length(fit) == 0) break
      j <- fit[1]; queue <- setdiff(queue, j); busy[w] <- j
      parallel:::sendCall(cl[[w]], function(j) safe_job(j), list(j), tag = w)
    }
    if (all(is.na(busy))) break
    r <- parallel:::recvOneResult(cl)
    busy[r$tag] <- NA_integer_
    if (inherits(r$value, "try-error") || grepl("ERROR|FAILED", r$value)) n_fail <- n_fail + 1L
  }
  cat(n_fail, "failed replicates (see results/sim/progress.log)\n")
  stopCluster(cl)
}
cat("done\n")
