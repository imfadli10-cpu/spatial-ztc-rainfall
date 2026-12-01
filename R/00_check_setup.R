# 00_check_setup.R
# Checks that this computer can run the analysis: installs the required packages, compiles the TMB
# models, runs one full-size simulation replicate (scenario S02, replicate 1) and compares it with
# the reference result. It then reports the number of cores and the amount of RAM, and prints the
# recommended settings and an estimated run time for 01_simulation_study.R.
#
# Usage (from the project root):
#   Rscript R/00_check_setup.R

t_start <- Sys.time()
cat("== 1. Packages\n")
pkgs <- c("TMB", "fmesher", "Matrix")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) install.packages(missing, repos = "https://cloud.r-project.org")
suppressPackageStartupMessages({ library(TMB); library(fmesher); library(Matrix) })
cat(R.version.string, "| TMB", as.character(packageVersion("TMB")), "| fmesher",
    as.character(packageVersion("fmesher")), "\n")

cat("== 2. Compiling the models (a few minutes the first time)\n")
for (m in c("ztc", "ztc_pixel")) {
  src <- file.path("src", paste0(m, ".cpp"))
  if (!file.exists(dynlib(file.path("src", m))) ||
      file.mtime(dynlib(file.path("src", m))) < file.mtime(src)) {
    TMB::compile(src, flags = "-O2 -w", framework = "TMBad")
  }
  dyn.load(dynlib(file.path("src", m)))
}
invisible(try(TMB::openmp(1, DLL = "ztc"), silent = TRUE))
cat("compiled and loaded\n")

cat("== 3. One full-size replicate (scenario S02, replicate 1; takes about 4-10 minutes)\n")
source("R/sim_functions.R")
sc <- scenario_table()
res <- run_replicate(sc[sc$scenario == "S02", ], 1L, 2L)
ref_objective <- 127231.913966            # reference value from the development machine
ref_eta_h <- c(2.06790515, 2.20182710, 2.21021059)
d_obj <- abs(res$spatial$objective - ref_objective)
d_eta <- max(abs(res$spatial$eta_h[1:3, 1] - ref_eta_h))
cat(sprintf("spatial fit: ok %s, convergence %s, max|gradient| %.1e, positive-definite Hessian %s\n",
            res$spatial$ok, res$spatial$conv, res$spatial$maxgrad, res$spatial$pdHess))
cat(sprintf("objective %.6f (reference %.6f, difference %.1e)\n", res$spatial$objective, ref_objective, d_obj))
cat(sprintf("max difference in the first fitted values: %.1e\n", d_eta))
pass <- isTRUE(res$spatial$ok) && res$spatial$conv == 0 && d_obj < 1e-3 && d_eta < 1e-4
cat(if (pass) "RESULT: PASS - results match the reference\n" else
      "RESULT: CHECK - results differ from the reference; please send this output\n")
t_rep <- res$spatial$time + res$pixelwise$time

cat("== 4. This computer\n")
cores <- parallel::detectCores(logical = FALSE); threads <- parallel::detectCores()
ram_gb <- tryCatch({
  if (.Platform$OS.type == "windows") {
    as.numeric(system2("powershell", c("-NoProfile", "-Command",
      "(Get-CimInstance Win32_ComputerSystem).TotalPhysicalMemory"), stdout = TRUE)[1]) / 1024^3
  } else if (file.exists("/proc/meminfo")) {
    as.numeric(sub("[^0-9]*([0-9]+).*", "\\1", readLines("/proc/meminfo")[1])) / 1024^2
  } else as.numeric(system("sysctl -n hw.memsize", intern = TRUE)) / 1024^3
}, error = function(e) NA_real_)
cat(sprintf("physical cores %s, logical processors %s, RAM %.1f GB\n", cores, threads, ram_gb))

cat("== 5. Recommended settings for 01_simulation_study.R\n")
budget <- if (is.finite(ram_gb)) floor(0.7 * ram_gb) else 6     # leave 30% for Windows and other programs
workers <- max(1L, min(cores, threads - 1L))
cat(sprintf("workers %d, memory budget %d GB\n", workers, budget))
if (budget < 9.4) cat("NOTE: the 20 x 20 grid scenario (S10) needs about 9.4 GB per replicate;",
                      "with this budget it runs one replicate at a time and may use swap.\n")
# relative cost of the 14 scenarios per replicate, in units of S02 (measured on the development machine)
rel <- c(S01 = 1.9, S02 = 1, S03 = 4.7, S04 = 1.4, S05 = 2.3, S06 = 1.8, S07 = 1.9, S08 = 2.0,
         S09 = 2.1, S10 = 9.5, S11 = 1.0, S12 = 4.7, S13 = 1.0, S14 = 4.8)
hours <- 100 * sum(rel) * t_rep / 3600 / workers
cat(sprintf("estimated run time for all 1400 replicates: about %.0f hours (%.1f days)\n", hours, hours / 24))
cat(sprintf("command:  Rscript R/01_simulation_study.R \"\" 100 %d %d\n", workers, budget))
cat(sprintf("total time of this check: %.1f minutes\n", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
