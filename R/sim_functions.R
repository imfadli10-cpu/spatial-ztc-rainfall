# Functions for the simulation study: data generation, the four estimators and summaries.
# Used by 01_simulation_study.R. Requires TMB, fmesher and Matrix, and the compiled models
# src/ztc.cpp (spatial ZTC) and src/ztc_pixel.cpp (pixel-wise ZTC).

# ---- scenario table -------------------------------------------------------------------------
# Baseline plus one-factor-at-a-time variation, plus the cross of error cross-correlation (0.2, 0.4)
# with series length (365, 1825).
scenario_table <- function() {
  base <- list(nday = 730, pi = 0.45, err = 1.0, rho_e = 0, field = "smooth", G = 10)
  vary <- list(nday = c(365, 1825), pi = c(0.25, 0.65), err = 1.5, rho_e = c(0.2, 0.4),
               field = "rough", G = 20)
  rows <- list(base)
  for (f in names(vary)) for (v in vary[[f]]) { r <- base; r[[f]] <- v; rows[[length(rows) + 1]] <- r }
  for (rho in c(0.2, 0.4)) for (nd in c(365, 1825)) {
    r <- base; r$rho_e <- rho; r$nday <- nd; rows[[length(rows) + 1]] <- r
  }
  tab <- do.call(rbind, lapply(rows, as.data.frame))
  tab$scenario <- sprintf("S%02d", seq_len(nrow(tab)))
  tab[, c("scenario", "nday", "pi", "err", "rho_e", "field", "G")]
}

# ---- fixed (non-spatial) truth --------------------------------------------------------------
true_globals <- function(pi) {
  list(pi = pi, mu = 1.6, tau = 1, h0 = qlogis(c(0.85, 0.75, 0.90)), f = c(0.10, 0.20, 0.05),
       a = c(0, 0.3, -0.2), b = c(1, 0.8, 1.1), s0 = log(c(0.5, 0.8, 0.6)),
       m0 = c(0, 0.2, -0.3), sd0 = c(0.8, 0.9, 0.7))
}

# ---- spatial truth --------------------------------------------------------------------------
# Matern (alpha = 2) field on the pixel centres, simulated through an SPDE mesh.
rmatern_grid <- function(xy, range, sd, nfield) {
  mesh <- fmesher::fm_mesh_2d(loc = as.matrix(xy), max.edge = c(range / 4, 0.3),
                              offset = c(range, 0.4), cutoff = range / 10)
  fem <- fmesher::fm_fem(mesh)
  kappa <- sqrt(8) / range
  Q <- kappa^4 * fem$c0 + 2 * kappa^2 * fem$g1 + fem$g2
  Q <- Q / (4 * pi * kappa^2 * sd^2)            # marginal SD = sd (unit-Q variance is 1/(4 pi kappa^2))
  R <- Matrix::chol(Matrix::forceSymmetric(Q))
  A <- fmesher::fm_basis(mesh, as.matrix(xy))
  sapply(seq_len(nfield), function(j) as.vector(A %*% Matrix::solve(R, rnorm(mesh$n))))
}

make_truth <- function(scn) {
  G <- scn$G
  xy <- expand.grid(x = (seq_len(G) - 0.5) / G, y = (seq_len(G) - 0.5) / G)
  if (scn$field == "smooth") {
    fh <- cbind(0.8 * sin(2 * pi * xy$x), 0.8 * cos(2 * pi * xy$y), 0.6 * (xy$x - xy$y))
    fs <- cbind(0.4 * cos(pi * xy$x), 0.4 * sin(pi * (xy$x + xy$y)), 0.35 * (2 * xy$y - 1))
  } else {
    fh <- rmatern_grid(xy, range = 0.15, sd = 0.6, nfield = 3)
    fs <- rmatern_grid(xy, range = 0.15, sd = 0.3, nfield = 3)
  }
  g <- true_globals(scn$pi)
  h <- sapply(1:3, function(k) plogis(g$h0[k] + fh[, k]))
  sig <- sapply(1:3, function(k) scn$err * exp(g$s0[k] + fs[, k]))
  list(xy = xy, h = h, sig = sig, g = g)
}

# ---- data generation ------------------------------------------------------------------------
simulate_data <- function(scn, tru) {
  P <- nrow(tru$xy); n <- P * scn$nday; g <- tru$g
  pix <- rep(seq_len(P), each = scn$nday)
  W <- rbinom(n, 1, g$pi); L <- rnorm(n, g$mu, g$tau)
  z <- matrix(rnorm(3 * n), n, 3)
  z[, 3] <- scn$rho_e * z[, 2] + sqrt(1 - scn$rho_e^2) * z[, 3]   # cross-correlated errors (2, 3)
  D <- matrix(0L, n, 3); lY <- matrix(0, n, 3)
  for (k in 1:3) {
    D[, k] <- rbinom(n, 1, ifelse(W == 1, tru$h[pix, k], g$f[k]))
    hit <- D[, k] == 1 & W == 1; fa <- D[, k] == 1 & W == 0
    lY[hit, k] <- g$a[k] + g$b[k] * L[hit] + tru$sig[pix[hit], k] * z[hit, k]
    lY[fa, k] <- rnorm(sum(fa), g$m0[k], g$sd0[k])
  }
  list(D = D, lY = lY, pix = pix, P = P)
}

# Collapse rows in which no product detects rain: within a pixel they contribute identically.
compress_rows <- function(D, lY, pix0) {
  z <- rowSums(D) == 0
  lev <- sort(unique(pix0))
  zc <- as.vector(table(factor(pix0[z], levels = lev)))
  keep <- which(zc > 0)
  list(D = rbind(D[!z, , drop = FALSE], matrix(0L, length(keep), 3)),
       lY = rbind(lY[!z, , drop = FALSE], matrix(0, length(keep), 3)),
       pix = c(pix0[!z], lev[keep]),
       w = c(rep(1, sum(!z)), zc[keep]))
}

start_globals <- function() {
  list(lpi = 0, mu = 1, ltau = 0, h0 = rep(1, 3), lf = rep(-2, 3), a = c(0, 0), b = c(1, 1),
       ls0 = rep(-0.5, 3), m0 = rep(0, 3), lsd0 = rep(0, 3))
}

# Newton polishing with the Hessian of the outer objective; returns the final Hessian.
newton_polish <- function(obj, opt, maxit = 3, tol = 1e-6) {
  H <- NULL
  for (j in seq_len(maxit)) {
    g <- as.vector(obj$gr(opt$par))
    if (max(abs(g)) < tol) break
    H <- optimHess(opt$par, obj$fn, obj$gr)
    step <- tryCatch(solve(H, g), error = function(e) NULL)
    if (is.null(step)) break
    np <- opt$par - step; fv <- obj$fn(np)
    if (is.finite(fv) && fv <= opt$objective + 1e-8) { opt$par <- np; opt$objective <- fv } else break
  }
  opt$H <- optimHess(opt$par, obj$fn, obj$gr)
  opt$maxgrad <- max(abs(obj$gr(opt$par)))
  opt
}

# ---- method 1: spatial ZTC ------------------------------------------------------------------
fit_spatial <- function(dat, xy, pc = c(0.1, 0.05, 1, 0.05)) {
  t0 <- proc.time()[3]
  G <- sqrt(nrow(xy))
  mesh <- fmesher::fm_mesh_2d(loc = as.matrix(xy), max.edge = c(1.5 / G, 0.3),
                              offset = c(0.05, 0.3), cutoff = 0.5 / G)
  fem <- fmesher::fm_fem(mesh); A <- fmesher::fm_basis(mesh, as.matrix(xy)); nv <- mesh$n
  cp <- compress_rows(dat$D, dat$lY, dat$pix - 1L)
  tmbdat <- list(D = cp$D, lY = cp$lY, pix = cp$pix, w = cp$w, A = A,
                 M0 = fem$c0, M1 = fem$g1, M2 = fem$g2, pc = pc, report_maps = 1L)
  par <- c(start_globals(), list(lrho = rep(log(0.5), 6), lmic = rep(log(0.3 * sqrt(8) / 0.5), 6),
                                 uh = matrix(0, nv, 3), us = matrix(0, nv, 3)))
  out <- list(ok = FALSE, nv = nv)
  res <- tryCatch({
    obj <- TMB::MakeADFun(tmbdat, par, random = c("uh", "us"), DLL = "ztc", silent = TRUE)
    opt <- nlminb(obj$par, obj$fn, obj$gr, control = list(iter.max = 1000, eval.max = 2000))
    opt <- newton_polish(obj, opt)
    sdr <- TMB::sdreport(obj, opt$par, hessian.fixed = opt$H)
    rep <- summary(sdr, "report"); fx <- summary(sdr, "fixed")
    P <- nrow(xy)
    take <- function(nm) rep[rownames(rep) == nm, , drop = FALSE]
    list(ok = TRUE, conv = opt$convergence, iters = opt$iterations, maxgrad = opt$maxgrad,
         pdHess = sdr$pdHess, objective = opt$objective,
         eta_h = matrix(take("eta_h_v")[, 1], P, 3), se_h = matrix(take("eta_h_v")[, 2], P, 3),
         eta_s = matrix(take("eta_s_v")[, 1], P, 3), se_s = matrix(take("eta_s_v")[, 2], P, 3),
         h0c = take("h0c"), ls0c = take("ls0c"), fixed = fx, nv = nv)
  }, error = function(e) list(ok = FALSE, error = conditionMessage(e), nv = nv))
  res$time <- proc.time()[3] - t0
  res
}

# ---- method 2: pixel-wise ZTC ---------------------------------------------------------------
fit_pixelwise <- function(dat) {
  t0 <- proc.time()[3]
  P <- dat$P
  est <- lapply(seq_len(P), function(p) {
    idx <- dat$pix == p
    cp <- compress_rows(dat$D[idx, , drop = FALSE], dat$lY[idx, , drop = FALSE], rep(0L, sum(idx)))
    tryCatch({
      obj <- TMB::MakeADFun(list(D = cp$D, lY = cp$lY, w = cp$w), start_globals(),
                            DLL = "ztc_pixel", silent = TRUE)
      opt <- nlminb(obj$par, obj$fn, obj$gr, control = list(iter.max = 1000, eval.max = 2000))
      sdr <- TMB::sdreport(obj, opt$par)
      fx <- summary(sdr, "fixed")
      ih <- which(rownames(fx) == "h0"); is <- which(rownames(fx) == "ls0")
      c(conv = opt$convergence, pdHess = sdr$pdHess,
        eta_h = fx[ih, 1], se_h = fx[ih, 2], eta_s = fx[is, 1], se_s = fx[is, 2],
        lf = fx[rownames(fx) == "lf", 1])
    }, error = function(e) rep(NA_real_, 17))
  })
  m <- do.call(rbind, est)
  list(conv = m[, 1], pdHess = m[, 2], eta_h = m[, 3:5], se_h = m[, 6:8],
       eta_s = m[, 9:11], se_s = m[, 12:14], lf = m[, 15:17], time = proc.time()[3] - t0)
}

# ---- method 3: multiplicative triple collocation (Alemohammad et al., 2015) ------------------
# Covariance estimator on log amounts, using days on which all three products report rain.
# Returns error SDs in the units of each product (comparable to sigma_k(s)).
fit_mtc <- function(dat) {
  t(sapply(seq_len(dat$P), function(p) {
    idx <- dat$pix == p & rowSums(dat$D) == 3
    if (sum(idx) < 10) return(rep(NA_real_, 3))
    C <- cov(dat$lY[idx, , drop = FALSE])
    v <- c(C[1, 1] - C[1, 2] * C[1, 3] / C[2, 3],
           C[2, 2] - C[1, 2] * C[2, 3] / C[1, 3],
           C[3, 3] - C[1, 3] * C[2, 3] / C[1, 2])
    ifelse(v > 0, sqrt(v), NA_real_)
  }))
}

# ---- method 4: categorical triple collocation (McColl et al., 2016) --------------------------
# For binary detections with conditionally independent errors, cov(X_j, X_k) = J_j J_k var(W),
# where J = h - f (Youden index, J = 2 * balanced accuracy - 1). CTC identifies J_k * sd(W).
fit_ctc <- function(dat) {
  t(sapply(seq_len(dat$P), function(p) {
    C <- cov(dat$D[dat$pix == p, , drop = FALSE])
    v <- c(C[1, 2] * C[1, 3] / C[2, 3], C[1, 2] * C[2, 3] / C[1, 3], C[1, 3] * C[2, 3] / C[1, 2])
    ifelse(is.finite(v) & v > 0, sqrt(v), NA_real_)
  }))
}

# ---- one replicate --------------------------------------------------------------------------
run_replicate <- function(scn, rep_id, scn_id) {
  seed <- 1000L * scn_id + rep_id
  set.seed(seed)
  tru <- make_truth(scn)
  dat <- simulate_data(scn, tru)
  list(scenario = scn$scenario, rep = rep_id, seed = seed, truth = tru,
       spatial = fit_spatial(dat, tru$xy),
       pixelwise = fit_pixelwise(dat),
       mtc = fit_mtc(dat), ctc = fit_ctc(dat),
       session = list(R = R.version.string, TMB = as.character(packageVersion("TMB"))))
}
