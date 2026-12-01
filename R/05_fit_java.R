# 05_fit_java.R
# Fits spatial ZTC, pixel-wise ZTC, MTC and CTC to the Java data prepared by 04_prepare_java.R
# (data/processed/java_daily.rds) for one rain/no-rain threshold, and writes
# results/real/fit_thr_<threshold>.rds plus quick maps of the hit rates and error SDs.
#
# Usage (from the project root):
#   Rscript R/05_fit_java.R 1        # threshold 1 mm/day (main analysis); 0.5 and 2 were used as sensitivity checks
# Peak memory is about 6 GB; one fit takes about 30 minutes on one core.

suppressPackageStartupMessages({ library(TMB); library(fmesher); library(Matrix) })

args <- commandArgs(trailingOnly = TRUE)
thr <- if (length(args) >= 1) as.numeric(args[1]) else 1
in_file <- if (length(args) >= 2) args[2] else file.path("data", "processed", "java_daily.rds")
out_dir <- file.path("results", "real")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

source("R/sim_functions.R")
for (m in c("ztc", "ztc_pixel")) {
  src <- file.path("src", paste0(m, ".cpp"))
  if (!file.exists(dynlib(file.path("src", m))) || file.mtime(dynlib(file.path("src", m))) < file.mtime(src))
    TMB::compile(src, flags = "-O2 -w", framework = "TMBad")
  dyn.load(dynlib(file.path("src", m)))
}
invisible(try(TMB::openmp(1, DLL = "ztc"), silent = TRUE))

d <- readRDS(in_file)
products <- c("imerg", "era5", "sm2rain")
cells <- d$cells
P <- nrow(cells); nd <- length(d$dates)
s <- max(diff(range(cells$lon)), diff(range(cells$lat)))
xy <- data.frame(x = (cells$lon - min(cells$lon)) / s, y = (cells$lat - min(cells$lat)) / s)
h <- 0.25 / s

amt <- sapply(products, function(k) as.vector(t(d[[k]])))
pix <- rep(seq_len(P), each = nd)
day <- rep(seq_len(nd), times = P)
ok <- stats::complete.cases(amt)
amt <- amt[ok, , drop = FALSE]; pix <- pix[ok]; day <- day[ok]
D <- matrix(as.integer(amt >= thr), ncol = 3)
lY <- ifelse(D == 1, log(pmax(amt, thr)), 0)
dat <- list(D = D, lY = lY, pix = pix, P = P)
cat(sprintf("threshold %.2f mm/day: %d cells, %d days, %d cell-days used (%.2f%% dropped for missing values)\n",
            thr, P, nd, nrow(D), 100 * mean(!ok)))
cat("detection frequency:", paste(sprintf("%s %.3f", products, colMeans(D)), collapse = ", "), "\n")

fit_spatial_grid <- function(dat, xy, h, pc = c(0.1, 0.05, 1, 0.05)) {
  t0 <- proc.time()[3]
  mesh <- fmesher::fm_mesh_2d(loc = as.matrix(xy), max.edge = c(1.5 * h, 0.3),
                              offset = c(0.05, 0.3), cutoff = 0.5 * h)
  fem <- fmesher::fm_fem(mesh); A <- fmesher::fm_basis(mesh, as.matrix(xy)); nv <- mesh$n
  cp <- compress_rows(dat$D, dat$lY, dat$pix - 1L)
  tmbdat <- list(D = cp$D, lY = cp$lY, pix = cp$pix, w = cp$w, A = A,
                 M0 = fem$c0, M1 = fem$g1, M2 = fem$g2, pc = pc, report_maps = 1L)
  par <- c(start_globals(), list(lrho = rep(log(0.5), 6), lmic = rep(log(0.3 * sqrt(8) / 0.5), 6),
                                 uh = matrix(0, nv, 3), us = matrix(0, nv, 3)))
  out <- list(ok = FALSE, nv = nv, rows = nrow(cp$D))
  res <- tryCatch({
    obj <- TMB::MakeADFun(tmbdat, par, random = c("uh", "us"), DLL = "ztc", silent = TRUE)
    opt <- nlminb(obj$par, obj$fn, obj$gr, control = list(iter.max = 1000, eval.max = 2000))
    opt <- newton_polish(obj, opt)
    sdr <- TMB::sdreport(obj, opt$par, hessian.fixed = opt$H)
    rep <- summary(sdr, "report"); fx <- summary(sdr, "fixed")
    take <- function(nm) rep[rownames(rep) == nm, , drop = FALSE]
    list(ok = TRUE, conv = opt$convergence, iters = opt$iterations, maxgrad = opt$maxgrad,
         pdHess = sdr$pdHess, objective = opt$objective,
         eta_h = matrix(take("eta_h_v")[, 1], nrow(xy), 3), se_h = matrix(take("eta_h_v")[, 2], nrow(xy), 3),
         eta_s = matrix(take("eta_s_v")[, 1], nrow(xy), 3), se_s = matrix(take("eta_s_v")[, 2], nrow(xy), 3),
         h0c = take("h0c"), ls0c = take("ls0c"), fixed = fx, nv = nv, rows = nrow(cp$D))
  }, error = function(e) list(ok = FALSE, error = conditionMessage(e), nv = nv))
  res$time <- proc.time()[3] - t0
  res
}

cat("mesh and spatial fit ...\n")
sp <- fit_spatial_grid(dat, xy, h)
cat(sprintf("spatial: ok %s, convergence %s, max|gradient| %.1e, pdHess %s, %d mesh nodes, %.0f s\n",
            sp$ok, sp$conv, sp$maxgrad, sp$pdHess, sp$nv, sp$time))
if (!isTRUE(sp$ok)) cat("error:", sp$error, "\n")
cat("pixel-wise fits ...\n")
pw <- fit_pixelwise(dat)
cat(sprintf("pixel-wise: %d of %d converged, %.0f s\n", sum(pw$conv == 0, na.rm = TRUE), P, pw$time))
mtc <- fit_mtc(dat); ctc <- fit_ctc(dat)

res <- list(threshold = thr, products = products, cells = cells, xy = xy, scale_deg = s, dates = d$dates,
            n_rows = nrow(D), detection_freq = colMeans(D),
            spatial = sp, pixelwise = pw, mtc = mtc, ctc = ctc,
            session = list(R = R.version.string, TMB = as.character(packageVersion("TMB")),
                           fmesher = as.character(packageVersion("fmesher"))))
f <- file.path(out_dir, sprintf("fit_thr_%s.rds", format(thr)))
saveRDS(res, f)

if (isTRUE(sp$ok)) {
  lon <- sort(unique(cells$lon)); lat <- sort(unique(cells$lat))
  grid_map <- function(v) { m <- matrix(NA_real_, length(lon), length(lat)); m[cbind(match(cells$lon, lon), match(cells$lat, lat))] <- v; m }
  pal <- colorRampPalette(c("#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"))(20)
  for (q in c("h", "sigma")) {
    v <- if (q == "h") plogis(sp$eta_h) else exp(sp$eta_s)
    png(file.path(out_dir, sprintf("map_%s_thr_%s.png", q, format(thr))), width = 2400, height = 1500, res = 200)
    op <- par(mfrow = c(3, 1), mar = c(3, 4, 2.5, 6), las = 1)
    for (k in 1:3) {
      image(lon, lat, grid_map(v[, k]), col = pal, zlim = range(v), asp = 1, xlab = "", ylab = "",
            ylim = range(lat) + c(-0.3, 0.3), main = sprintf("%s  %s (threshold %s mm/day)", toupper(products[k]),
            if (q == "h") "hit rate" else "error SD of log amounts", format(thr)), font.main = 1)
      br <- signif(seq(min(v), max(v), length.out = 5), 3)
      legend("right", inset = c(-0.07, 0), xpd = TRUE, bty = "n", fill = pal[c(1, 5, 10, 15, 20)],
             legend = format(br), cex = 0.9, title = "value")
    }
    par(op); invisible(dev.off())
  }
}
cat("written:", f, "\n")
