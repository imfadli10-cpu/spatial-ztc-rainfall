# 02_simulation_analysis.R
# Performance measures of the simulation study (design section 4) from the merged result file.
#
# Usage (from the project root):
#   Rscript R/02_simulation_analysis.R          # reads sim-results/sim_results.rds, or else results/sim/<scenario>/rep_*.rds
#   Rscript R/02_simulation_analysis.R path/to/sim_results.rds
#
# Output (results/analysis/):
#   maps_summary.csv         hit rate h, error SD sigma and balanced accuracy BA per scenario, method, product:
#                            bias, RMSE, coverage of 95% intervals, Monte Carlo SEs, share of missing estimates
#   globals_summary.csv      global parameters of the spatial model: bias, RMSE, coverage, Monte Carlo SEs
#   computation_summary.csv  convergence, positive-definite Hessians, run times
#   mtc_missing.csv          share of pixels where MTC gives no estimate (negative variance estimate), and the
#                            RMSE of sigma of MTC, spatial and pixel-wise ZTC on the pixels where MTC has one
#   fig_rmse_h.png, fig_rmse_sigma.png, fig_rmse_ba.png, fig_coverage_h.png, fig_coverage_sigma.png
#   fig_bias_sigma_rho.png, fig_relbias_sigma_rho.png   bias of sigma against the error cross-correlation
#
# Definitions (R = number of replicates used, P = number of pixels):
#   map measures are first averaged over the P pixels within a replicate, then over replicates:
#   bias = mean_r mean_s (est - true); relative bias = mean_r mean_s (est - true) / true; RMSE = sqrt(mean_r mean_s (est - true)^2);
#   coverage = mean_r mean_s 1{true in 95% interval}.
#   Monte Carlo SE: sd of the replicate-level values / sqrt(R); for RMSE by the delta method.
#   Intervals for h and sigma are Wald intervals on the logit / log scale, transformed back.
#   Spatial ZTC measures use replicates with a successful fit (spatial$ok); pixel-wise, MTC and CTC
#   measures use all non-missing pixel estimates (the share of missing ones is reported).
#   CTC identifies J_k * sd(W) (J = Youden index); it is converted to BA = (J + 1) / 2 with the TRUE
#   sd(W) = sqrt(pi (1 - pi)), i.e. an oracle scaling that favours CTC.

args <- commandArgs(trailingOnly = TRUE)
in_file <- if (length(args) >= 1) args[1] else file.path("sim-results", "sim_results.rds")
out_dir <- file.path("results", "analysis")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

if (file.exists(in_file)) {
  cat("reading", in_file, "\n")
  sim <- readRDS(in_file)
} else {
  # no merged file: collect the replicate files written by 01_simulation_study.R
  source("R/sim_functions.R")
  files <- list.files(file.path("results", "sim"), pattern = "^rep_\\d+\\.rds$", recursive = TRUE, full.names = TRUE)
  if (length(files) == 0) stop("neither ", in_file, " nor results/sim/<scenario>/rep_*.rds found")
  cat("reading", length(files), "replicate files from results/sim\n")
  reps <- lapply(files, readRDS)
  names(reps) <- vapply(reps, function(r) sprintf("%s_rep_%03d", r$scenario, r$rep), "")
  sim <- list(scenarios = scenario_table(), replicates = reps, missing = character(0))
}
sc <- sim$scenarios
reps <- sim$replicates
cat(length(reps), "replicates,", length(sim$missing), "missing\n")
z <- qnorm(0.975)

# ---- per-replicate map measures ----------------------------------------------------------------
# returns one row per (method, quantity, product) with pixel averages of error, squared error,
# coverage indicator, and the share of missing estimates
map_rows <- function(est, lo, hi, true, method, quantity) {
  do.call(rbind, lapply(1:3, function(k) {
    e <- est[, k] - true[, k]
    ok <- is.finite(e)
    cv <- if (is.null(lo)) NA_real_ else {
      inside <- lo[, k] <= true[, k] & true[, k] <= hi[, k]
      if (any(is.finite(inside))) mean(inside, na.rm = TRUE) else NA_real_
    }
    data.frame(method = method, quantity = quantity, product = k,
               err = if (any(ok)) mean(e[ok]) else NA_real_,
               sqerr = if (any(ok)) mean(e[ok]^2) else NA_real_,
               relerr = if (any(ok)) mean(e[ok] / true[ok, k]) else NA_real_,
               cover = cv, na = mean(!ok))
  }))
}

rep_maps <- function(r) {
  tru <- r$truth; g <- tru$g
  ba_true <- sweep(tru$h, 2, 1 - g$f, "+") / 2
  out <- list()
  # spatial ZTC
  sp <- r$spatial
  if (isTRUE(sp$ok)) {
    f_sp <- plogis(sp$fixed[rownames(sp$fixed) == "lf", 1])
    h <- plogis(sp$eta_h)
    out$sh <- map_rows(h, plogis(sp$eta_h - z * sp$se_h), plogis(sp$eta_h + z * sp$se_h), tru$h, "spatial ZTC", "h")
    out$ss <- map_rows(exp(sp$eta_s), exp(sp$eta_s - z * sp$se_s), exp(sp$eta_s + z * sp$se_s), tru$sig, "spatial ZTC", "sigma")
    out$sb <- map_rows(sweep(h, 2, 1 - f_sp, "+") / 2, NULL, NULL, ba_true, "spatial ZTC", "BA")
  }
  # pixel-wise ZTC
  pw <- r$pixelwise
  h <- plogis(pw$eta_h)
  out$ph <- map_rows(h, plogis(pw$eta_h - z * pw$se_h), plogis(pw$eta_h + z * pw$se_h), tru$h, "pixel-wise ZTC", "h")
  out$ps <- map_rows(exp(pw$eta_s), exp(pw$eta_s - z * pw$se_s), exp(pw$eta_s + z * pw$se_s), tru$sig, "pixel-wise ZTC", "sigma")
  out$pb <- map_rows((h + 1 - plogis(pw$lf)) / 2, NULL, NULL, ba_true, "pixel-wise ZTC", "BA")
  # MTC (error SD) and CTC (balanced accuracy, oracle sd(W))
  out$m <- map_rows(r$mtc, NULL, NULL, tru$sig, "MTC", "sigma")
  out$c <- map_rows((r$ctc / sqrt(g$pi * (1 - g$pi)) + 1) / 2, NULL, NULL, ba_true, "CTC", "BA")
  res <- do.call(rbind, out)
  res$scenario <- r$scenario; res$rep <- r$rep
  res
}

# MTC returns no estimate where its variance estimate is negative. To compare like with like, the
# squared errors of all three sigma estimators are also computed on the pixels where MTC has an estimate.
rep_mtc <- function(r) {
  tru <- r$truth$sig; sp <- r$spatial; pw <- r$pixelwise
  do.call(rbind, lapply(1:3, function(k) {
    has <- is.finite(r$mtc[, k])
    se <- function(est) if (any(has)) mean((est[has] - tru[has, k])^2) else NA_real_
    data.frame(scenario = r$scenario, rep = r$rep, product = k, mtc_missing = mean(!has),
               sq_mtc = se(r$mtc[, k]),
               sq_spatial = if (isTRUE(sp$ok)) se(exp(sp$eta_s[, k])) else NA_real_,
               sq_pixelwise = se(exp(pw$eta_s[, k])))
  }))
}

# ---- per-replicate global parameters (spatial ZTC) ---------------------------------------------
rep_globals <- function(r) {
  sp <- r$spatial
  if (!isTRUE(sp$ok)) return(NULL)
  g <- r$truth$g; fx <- sp$fixed
  take <- function(nm) fx[rownames(fx) == nm, , drop = FALSE]
  # name, working-scale estimate and SE, back-transformation, truth
  rows <- list(
    list("pi", take("lpi"), plogis, g$pi),
    list("mu", take("mu"), identity, g$mu),
    list("tau", take("ltau"), exp, g$tau),
    list(paste0("f", 1:3), take("lf"), plogis, g$f),
    list(paste0("a", 2:3), take("a"), identity, g$a[2:3]),
    list(paste0("b", 2:3), take("b"), identity, g$b[2:3]),
    list(paste0("m0_", 1:3), take("m0"), identity, g$m0),
    list(paste0("sd0_", 1:3), take("lsd0"), exp, g$sd0),
    # centred intercepts: spatial means of logit h and log sigma
    list(paste0("h0c", 1:3), sp$h0c, identity, colMeans(qlogis(r$truth$h))),
    list(paste0("ls0c", 1:3), sp$ls0c, identity, colMeans(log(r$truth$sig))))
  out <- do.call(rbind, lapply(rows, function(x) {
    est <- x[[2]][, 1]; se <- x[[2]][, 2]; tf <- x[[3]]
    data.frame(parameter = x[[1]], est = tf(est), lo = tf(est - z * se), hi = tf(est + z * se), true = x[[4]])
  }))
  out$scenario <- r$scenario; out$rep <- r$rep
  out
}

# ---- per-replicate computation measures --------------------------------------------------------
rep_comp <- function(r) {
  sp <- r$spatial; pw <- r$pixelwise
  data.frame(scenario = r$scenario, rep = r$rep,
             sp_ok = isTRUE(sp$ok),
             sp_conv = isTRUE(sp$ok) && isTRUE(sp$conv == 0),
             sp_pd = isTRUE(sp$ok) && isTRUE(sp$pdHess),
             sp_time = sp$time, sp_maxgrad = if (isTRUE(sp$ok)) sp$maxgrad else NA_real_,
             pw_conv = mean(pw$conv == 0, na.rm = TRUE), pw_pd = mean(pw$pdHess == 1, na.rm = TRUE),
             pw_fail = mean(is.na(pw$conv)), pw_time = pw$time)
}

cat("computing per-replicate measures\n")
maps <- do.call(rbind, lapply(reps, rep_maps))
glob <- do.call(rbind, lapply(reps, rep_globals))
comp <- do.call(rbind, lapply(reps, rep_comp))
mtcd <- do.call(rbind, lapply(reps, rep_mtc))

# ---- aggregation over replicates with Monte Carlo SEs ------------------------------------------
mcse <- function(x) { x <- x[is.finite(x)]; if (length(x) > 1) sd(x) / sqrt(length(x)) else NA_real_ }
agg_rmse <- function(se2) {
  se2 <- se2[is.finite(se2)]; rmse <- sqrt(mean(se2))
  c(rmse = rmse, mcse_rmse = if (length(se2) > 1) sd(se2) / sqrt(length(se2)) / (2 * rmse) else NA_real_)
}
key <- interaction(maps$scenario, maps$quantity, maps$method, maps$product, drop = TRUE, lex.order = TRUE)
maps_sum <- do.call(rbind, lapply(split(maps, key), function(d) {
  rm <- agg_rmse(d$sqerr)
  data.frame(scenario = d$scenario[1], quantity = d$quantity[1], method = d$method[1], product = d$product[1],
             n_rep = sum(is.finite(d$err)),
             bias = mean(d$err, na.rm = TRUE), mcse_bias = mcse(d$err),
             rel_bias = mean(d$relerr, na.rm = TRUE), mcse_rel_bias = mcse(d$relerr),
             rmse = rm[["rmse"]], mcse_rmse = rm[["mcse_rmse"]],
             coverage = if (all(is.na(d$cover))) NA_real_ else mean(d$cover, na.rm = TRUE),
             mcse_coverage = if (all(is.na(d$cover))) NA_real_ else mcse(d$cover),
             missing_share = mean(d$na))
}))
maps_sum <- merge(sc, maps_sum, by = "scenario")
maps_sum <- maps_sum[order(maps_sum$quantity, maps_sum$scenario, maps_sum$product, maps_sum$method), ]

key <- interaction(glob$scenario, glob$parameter, drop = TRUE, lex.order = TRUE)
glob_sum <- do.call(rbind, lapply(split(glob, key), function(d) {
  e <- d$est - d$true; cov <- as.numeric(d$lo <= d$true & d$true <= d$hi)
  rm <- agg_rmse(e^2)
  data.frame(scenario = d$scenario[1], parameter = d$parameter[1], true_mean = mean(d$true), n_rep = sum(is.finite(e)),
             bias = mean(e, na.rm = TRUE), mcse_bias = mcse(e),
             rmse = rm[["rmse"]], mcse_rmse = rm[["mcse_rmse"]],
             coverage = mean(cov, na.rm = TRUE), mcse_coverage = mcse(cov))
}))
par_order <- unique(glob$parameter)
glob_sum <- glob_sum[order(glob_sum$scenario, match(glob_sum$parameter, par_order)), ]

comp_sum <- do.call(rbind, lapply(split(comp, comp$scenario), function(d) {
  data.frame(scenario = d$scenario[1], n_rep = nrow(d),
             spatial_ok = mean(d$sp_ok), spatial_converged = mean(d$sp_conv), spatial_pdHess = mean(d$sp_pd),
             spatial_maxgrad_median = median(d$sp_maxgrad, na.rm = TRUE),
             spatial_time_median_s = median(d$sp_time), spatial_time_mean_s = mean(d$sp_time),
             pixelwise_pixels_converged = mean(d$pw_conv), pixelwise_pixels_pdHess = mean(d$pw_pd),
             pixelwise_pixels_failed = mean(d$pw_fail),
             pixelwise_time_median_s = median(d$pw_time))
}))
comp_sum <- merge(sc, comp_sum, by = "scenario")

mtc_sum <- do.call(rbind, lapply(split(mtcd, interaction(mtcd$scenario, mtcd$product, drop = TRUE, lex.order = TRUE)), function(d) {
  a <- agg_rmse(d$sq_mtc); b <- agg_rmse(d$sq_spatial); c <- agg_rmse(d$sq_pixelwise)
  data.frame(scenario = d$scenario[1], product = d$product[1],
             mtc_missing_share = mean(d$mtc_missing), mtc_missing_max = max(d$mtc_missing),
             reps_with_missing = mean(d$mtc_missing > 0),
             rmse_mtc = a[["rmse"]], rmse_spatial = b[["rmse"]], rmse_pixelwise = c[["rmse"]],
             mcse_rmse_mtc = a[["mcse_rmse"]], mcse_rmse_spatial = b[["mcse_rmse"]], mcse_rmse_pixelwise = c[["mcse_rmse"]])
}))
mtc_sum <- merge(sc, mtc_sum, by = "scenario")
mtc_sum <- mtc_sum[order(mtc_sum$scenario, mtc_sum$product), ]
write.csv(mtc_sum, file.path(out_dir, "mtc_missing.csv"), row.names = FALSE)

write.csv(maps_sum, file.path(out_dir, "maps_summary.csv"), row.names = FALSE)
write.csv(glob_sum, file.path(out_dir, "globals_summary.csv"), row.names = FALSE)
write.csv(comp_sum, file.path(out_dir, "computation_summary.csv"), row.names = FALSE)

# ---- figures -----------------------------------------------------------------------------------
# One panel per product; scenarios on the x axis; one marker shape and colour per method.
# Colours: fixed categorical order (blue, orange, aqua, yellow); shapes give a second encoding.
methods <- c("spatial ZTC", "pixel-wise ZTC", "MTC", "CTC")
mcol <- setNames(c("#2a78d6", "#eb6834", "#1baf7a", "#eda100"), methods)
mpch <- setNames(c(16, 17, 15, 18), methods)
labs <- function(s) {
  base <- list(nday = 730, pi = 0.45, err = 1, rho_e = 0, field = "smooth", G = 10)
  vapply(s, function(id) {
    row <- sc[sc$scenario == id, ]
    d <- names(base)[vapply(names(base), function(f) !identical(row[[f]], base[[f]]) &&
                              !isTRUE(all.equal(row[[f]], base[[f]])), TRUE)]
    if (length(d) == 0) return(paste(id, "baseline"))
    paste(id, paste(paste0(d, "=", vapply(d, function(f) as.character(row[[f]]), "")), collapse = ", "))
  }, "")
}
ink <- "#52514e"; grid_col <- "#e4e3df"

dot_panels <- function(file, quantity, measure, ylab, ref = NULL) {
  d <- maps_sum[maps_sum$quantity == quantity & is.finite(maps_sum[[measure]]), ]
  if (nrow(d) == 0) return(invisible())
  ms <- methods[methods %in% d$method]
  scs <- sort(unique(d$scenario)); x <- seq_along(scs)
  off <- setNames((seq_along(ms) - (length(ms) + 1) / 2) * 0.18, ms)
  png(file, width = 2400, height = 1500, res = 200)
  op <- par(mfrow = c(1, 3), mar = c(11, 4.2, 2.5, 0.8), oma = c(0, 0, 2.2, 0), fg = ink, col.axis = ink,
            col.lab = ink, las = 1, bty = "n")
  ends <- c(d[[measure]] - 2 * d[[paste0("mcse_", measure)]], d[[measure]] + 2 * d[[paste0("mcse_", measure)]])
  yl <- if (measure == "rmse") c(0, max(ends, d[[measure]], na.rm = TRUE)) else
    c(max(0, min(ends, d[[measure]], ref, na.rm = TRUE)), min(1, max(ends, d[[measure]], ref, na.rm = TRUE)))
  for (k in 1:3) {
    plot(NA, xlim = c(0.5, length(scs) + 0.5), ylim = yl, xaxt = "n", xlab = "", ylab = ylab,
         main = paste("product", k), font.main = 1, col.main = "#0b0b0b")
    abline(h = pretty(yl), col = grid_col, lwd = 1)
    if (!is.null(ref)) abline(h = ref, col = ink, lty = 2)
    axis(1, at = x, labels = labs(scs), las = 2, cex.axis = 0.75, col = grid_col)
    for (m in ms) {
      dm <- d[d$method == m & d$product == k, ]
      xi <- match(dm$scenario, scs) + off[[m]]
      y <- dm[[measure]]; se <- dm[[paste0("mcse_", measure)]]
      segments(xi, y - 2 * se, xi, y + 2 * se, col = mcol[[m]], lwd = 2)
      points(xi, y, pch = mpch[[m]], col = mcol[[m]], cex = 1.3)
    }
  }
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot(0, 0, type = "n", axes = FALSE, xlab = "", ylab = "")
  legend("top", legend = paste0(ms, "    "), col = mcol[ms], pch = mpch[ms], horiz = TRUE, bty = "n", text.col = "#0b0b0b",
         cex = 1.1, pt.cex = 1.4)
  par(op); invisible(dev.off())
}
dot_panels(file.path(out_dir, "fig_rmse_h.png"), "h", "rmse", "RMSE of hit rate h")
dot_panels(file.path(out_dir, "fig_rmse_sigma.png"), "sigma", "rmse", "RMSE of error SD sigma")
dot_panels(file.path(out_dir, "fig_rmse_ba.png"), "BA", "rmse", "RMSE of balanced accuracy")
dot_panels(file.path(out_dir, "fig_coverage_h.png"), "h", "coverage", "coverage of 95% intervals for h", ref = 0.95)
dot_panels(file.path(out_dir, "fig_coverage_sigma.png"), "sigma", "coverage", "coverage of 95% intervals for sigma", ref = 0.95)

# Bias of sigma against the error cross-correlation: rows = product, columns = series length.
bias_vs_rho <- function(file, measure = "bias") {
  d <- maps_sum[maps_sum$quantity == "sigma" & maps_sum$err == 1 & maps_sum$field == "smooth" & maps_sum$G == 10 &
                  maps_sum$pi == 0.45, ]
  ms <- methods[methods %in% d$method]; nds <- sort(unique(d$nday)); rhos <- sort(unique(d$rho_e))
  off <- setNames((seq_along(ms) - (length(ms) + 1) / 2) * 0.012, ms)
  se <- d[[paste0("mcse_", measure)]]
  yl <- range(0, d[[measure]] - 2 * se, d[[measure]] + 2 * se, na.rm = TRUE)
  png(file, width = 2400, height = 2100, res = 200)
  op <- par(mfrow = c(3, length(nds)), mar = c(4.2, 4.6, 2.5, 0.8), oma = c(0, 0, 3, 0), fg = ink, col.axis = ink,
            col.lab = ink, las = 1, bty = "n")
  for (k in 1:3) for (nd in nds) {
    plot(NA, xlim = range(rhos) + c(-0.04, 0.04), ylim = yl, xaxt = "n",
         xlab = "error cross-correlation (products 2, 3)",
         ylab = if (measure == "bias") "bias of sigma" else "relative bias of sigma",
         main = sprintf("product %d, %d days", k, nd), font.main = 1, col.main = "#0b0b0b")
    abline(h = pretty(yl), col = grid_col)
    abline(h = 0, col = ink)
    axis(1, at = rhos, col = grid_col)
    for (m in ms) {
      dm <- d[d$method == m & d$product == k & d$nday == nd, ]
      dm <- dm[order(dm$rho_e), ]
      if (nrow(dm) == 0) next
      xi <- dm$rho_e + off[[m]]; y <- dm[[measure]]; s <- dm[[paste0("mcse_", measure)]]
      lines(xi, y, col = mcol[[m]], lwd = 2)
      segments(xi, y - 2 * s, xi, y + 2 * s, col = mcol[[m]], lwd = 2)
      points(xi, y, pch = mpch[[m]], col = mcol[[m]], cex = 1.3)
    }
  }
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot(0, 0, type = "n", axes = FALSE, xlab = "", ylab = "")
  legend("top", legend = paste0(ms, "    "), col = mcol[ms], pch = mpch[ms], lwd = 2, horiz = TRUE, bty = "n", text.col = "#0b0b0b",
         cex = 1.1, pt.cex = 1.4)
  par(op); invisible(dev.off())
}
bias_vs_rho(file.path(out_dir, "fig_bias_sigma_rho.png"), "bias")
bias_vs_rho(file.path(out_dir, "fig_relbias_sigma_rho.png"), "rel_bias")

# ---- console overview --------------------------------------------------------------------------
cat("\n== Computation\n")
print(comp_sum[, c("scenario", "spatial_ok", "spatial_converged", "spatial_pdHess", "spatial_time_median_s",
                   "pixelwise_pixels_converged")], row.names = FALSE, digits = 3)
cat("\n== RMSE averaged over the three products\n")
avg <- aggregate(rmse ~ scenario + quantity + method, maps_sum, mean)
for (q in c("h", "sigma", "BA")) {
  w <- reshape(avg[avg$quantity == q, c("scenario", "method", "rmse")], idvar = "scenario",
               timevar = "method", direction = "wide")
  names(w) <- sub("rmse.", "", names(w), fixed = TRUE)
  cat("\n", q, "\n"); print(w, row.names = FALSE, digits = 3)
}
cat("\n== MTC: share of pixels without an estimate, and RMSE of sigma on the pixels where MTC has one\n")
print(mtc_sum[mtc_sum$mtc_missing_share > 0.01, c("scenario", "product", "mtc_missing_share", "rmse_mtc",
                                                   "rmse_spatial", "rmse_pixelwise")], row.names = FALSE, digits = 3)
cat("\noutput written to", out_dir, "\n")
