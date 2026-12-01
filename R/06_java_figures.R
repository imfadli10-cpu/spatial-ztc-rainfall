# 06_java_figures.R
# Figures and a summary table for the application to Java, from the model fits of 05_fit_java.R
# (one file per rain/no-rain threshold: results/real/fit_thr_<threshold>.rds).
#
# Output (results/real/paper/):
#   fig_real_maps_thr1.png   3 x 3 maps at the 1 mm/day threshold: hit rate h_k(s), error SD sigma_k(s) of the
#                            log amounts, and the share of the variance of the log amounts explained by the
#                            true log intensity, R2_k(s) = b_k^2 tau^2 / (b_k^2 tau^2 + sigma_k(s)^2), which is
#                            comparable across products (sigma alone is not, because b_k differs)
#   fig_real_thresholds.png  detection skill (h - f) and R2 against the threshold, per product
#   table_real_summary.csv   per threshold and product: hit rate (median and range over the map), false-alarm
#                            rate with 95% interval, detection skill, sigma, b with 95% interval, R2, pi
#
# Usage (from the project root):  source("R/06_java_figures.R")

in_dir <- file.path("results", "real")
out_dir <- file.path(in_dir, "paper")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
files <- list.files(in_dir, pattern = "^fit_thr_.*\\.rds$", full.names = TRUE)
if (length(files) == 0) stop("no fit_thr_*.rds files in ", in_dir)
fits <- lapply(files, readRDS)
fits <- fits[order(vapply(fits, `[[`, 0, "threshold"))]
labels <- c(imerg = "IMERG", era5 = "ERA5", sm2rain = "SM2RAIN-ASCAT")

# ---- per-fit quantities ------------------------------------------------------------------------
quant <- function(r) {
  sp <- r$spatial; fx <- sp$fixed; nm <- rownames(fx)
  est <- function(n) fx[nm == n, 1]; se <- function(n) fx[nm == n, 2]
  tau <- exp(est("ltau"))
  b <- c(1, est("b")); b_se <- c(0, se("b"))
  f <- plogis(est("lf")); f_lo <- plogis(est("lf") - 1.96 * se("lf")); f_hi <- plogis(est("lf") + 1.96 * se("lf"))
  H <- plogis(sp$eta_h); S <- exp(sp$eta_s)
  R2 <- sweep(S^2, 2, b^2 * tau^2, function(s2, bt) bt / (bt + s2))
  list(H = H, S = S, R2 = R2, f = f, f_lo = f_lo, f_hi = f_hi, b = b, b_lo = b - 1.96 * b_se, b_hi = b + 1.96 * b_se,
       tau = tau, pi = plogis(est("lpi")), ok = isTRUE(sp$ok) && sp$conv == 0 && isTRUE(sp$pdHess))
}
Q <- lapply(fits, quant)

tab <- do.call(rbind, lapply(seq_along(fits), function(i) {
  r <- fits[[i]]; q <- Q[[i]]
  data.frame(threshold_mm = r$threshold, product = labels[r$products],
             hit_median = apply(q$H, 2, median), hit_min = apply(q$H, 2, min), hit_max = apply(q$H, 2, max),
             false_alarm = q$f, false_alarm_lo = q$f_lo, false_alarm_hi = q$f_hi,
             detection_skill = apply(q$H, 2, median) - q$f,
             sigma_median = apply(q$S, 2, median), sigma_min = apply(q$S, 2, min), sigma_max = apply(q$S, 2, max),
             b = q$b, b_lo = q$b_lo, b_hi = q$b_hi,
             R2_median = apply(q$R2, 2, median), R2_min = apply(q$R2, 2, min), R2_max = apply(q$R2, 2, max),
             rain_prob_pi = q$pi, tau = q$tau, fit_ok = q$ok, row.names = NULL)
}))
num <- vapply(tab, is.numeric, TRUE)
tab[num] <- lapply(tab[num], function(x) round(x, 3))
write.csv(tab, file.path(out_dir, "table_real_summary.csv"), row.names = FALSE)

# ---- maps at 1 mm/day --------------------------------------------------------------------------
ink <- "#52514e"; grid_col <- "#e4e3df"
seq_pal <- colorRampPalette(c("#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"))(40)
i1 <- which(vapply(fits, `[[`, 0, "threshold") == 1)
if (length(i1) == 1) {
  r <- fits[[i1]]; q <- Q[[i1]]; cells <- r$cells
  lon <- sort(unique(cells$lon)); lat <- sort(unique(cells$lat))
  as_grid <- function(v) { m <- matrix(NA_real_, length(lon), length(lat)); m[cbind(match(cells$lon, lon), match(cells$lat, lat))] <- v; m }
  cols <- list(list(x = q$H, name = "hit rate h(s)"),
               list(x = q$S, name = expression("error SD " * sigma(s) * " (log scale)")),
               list(x = q$R2, name = expression(R^2 * "(s) of amounts")))
  png(file.path(out_dir, "fig_real_maps_thr1.png"), width = 3200, height = 1500, res = 220)
  layout(matrix(1:12, 4, 3, byrow = TRUE), heights = c(1, 1, 1, 0.45))   # rows: products; columns: measures
  par(oma = c(0, 3.5, 0, 0), las = 1, fg = ink, col.axis = ink, col.lab = ink)
  for (k in 1:3) for (j in 1:3) {
    v <- cols[[j]]$x; zl <- range(v)
    par(mar = c(1.6, 2.2, if (k == 1) 2.2 else 0.6, 0.6))
    image(lon, lat, as_grid(v[, k]), col = seq_pal, zlim = zl, asp = 1, xlab = "", ylab = "", axes = FALSE,
          ylim = range(lat) + c(-0.2, 0.2))
    axis(1, cex.axis = 0.7, col = grid_col, mgp = c(2, 0.4, 0)); axis(2, cex.axis = 0.7, col = grid_col, mgp = c(2, 0.4, 0))
    if (k == 1) mtext(cols[[j]]$name, side = 3, line = 0.5, cex = 0.75, col = "#0b0b0b")
    if (j == 1) mtext(labels[r$products[k]], side = 2, line = 2.6, cex = 0.75, col = "#0b0b0b", las = 0)
  }
  for (j in 1:3) {                                              # colour keys, one per column
    v <- cols[[j]]$x; zl <- range(v); br <- seq(zl[1], zl[2], length.out = 41)
    par(mar = c(2.2, 2.2, 0.8, 0.6))
    image(br[-41] + diff(br) / 2, 1, matrix(br[-41], ncol = 1), col = seq_pal, axes = FALSE, xlab = "", ylab = "")
    axis(1, at = pretty(zl, 4), cex.axis = 0.7, col = grid_col, mgp = c(2, 0.4, 0))
  }
  invisible(dev.off())
}

# ---- skill against the threshold ----------------------------------------------------------------
pcol <- c(IMERG = "#2a78d6", ERA5 = "#eb6834", "SM2RAIN-ASCAT" = "#1baf7a")
ppch <- c(IMERG = 16, ERA5 = 17, "SM2RAIN-ASCAT" = 15)
png(file.path(out_dir, "fig_real_thresholds.png"), width = 2400, height = 1100, res = 220)
par(mfrow = c(1, 2), mar = c(4.2, 4.4, 2.6, 1), oma = c(0, 0, 2, 0), las = 1, fg = ink, col.axis = ink, col.lab = ink, bty = "n")
thr <- sort(unique(tab$threshold_mm))
for (m in c("detection_skill", "R2_median")) {
  plot(NA, xlim = range(thr) + c(-0.15, 0.15), ylim = c(0, 1), xaxt = "n", xlab = "rain/no-rain threshold (mm/day)",
       ylab = if (m == "detection_skill") "detection skill (hit rate - false-alarm rate)" else expression("median " * R^2 * " of amounts"),
       main = if (m == "detection_skill") "Detection" else "Amounts on rain days", font.main = 1, col.main = "#0b0b0b")
  abline(h = seq(0, 1, 0.2), col = grid_col); axis(1, at = thr, col = grid_col)
  for (p in names(pcol)) {
    d <- tab[tab$product == p, ]; d <- d[order(d$threshold_mm), ]
    lines(d$threshold_mm, d[[m]], col = pcol[[p]], lwd = 2)
    points(d$threshold_mm, d[[m]], col = pcol[[p]], pch = ppch[[p]], cex = 1.4)
  }
}
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot(0, 0, type = "n", axes = FALSE, xlab = "", ylab = "")
legend("top", legend = paste0(names(pcol), "    "), col = pcol, pch = ppch, lwd = 2, horiz = TRUE, bty = "n",
       text.col = "#0b0b0b", cex = 0.95)
invisible(dev.off())

print(tab[, c("threshold_mm", "product", "hit_median", "false_alarm", "detection_skill", "sigma_median", "b", "R2_median", "fit_ok")],
      row.names = FALSE)
cat("written to", out_dir, "\n")
