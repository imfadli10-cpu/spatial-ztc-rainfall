# Simulation study design

## 1. Data-generating model (baseline)

- Domain: unit square, regular G x G pixel grid; daily series of length T.
- Latent rain occurrence W ~ Bernoulli(pi); latent log intensity L ~ N(mu, tau^2), mu = 1.6, tau = 1.
- Three products k = 1, 2, 3:
  - hit rate h_k(s) = logit^-1(h0_k + u_k(s)); false-alarm rate f_k = (0.10, 0.20, 0.05);
  - on a hit: log Y_k = a_k + b_k L + e_k, e_k ~ N(0, sigma_k(s)^2), sigma_k(s) = exp(s0_k + v_k(s));
  - a = (0, 0.3, -0.2), b = (1, 0.8, 1.1) (product 1 is the scale reference);
  - false-alarm log amounts ~ N(m0_k, sd0_k^2), m0 = (0, 0.2, -0.3), sd0 = (0.8, 0.9, 0.7);
  - baseline hit rates (0.85, 0.75, 0.90), baseline error SDs (0.5, 0.8, 0.6).
- Baseline fields u_k, v_k: smooth deterministic surfaces (large-scale trends), as in the prototype.

## 2. Factors (baseline in bold)

| Factor | Levels |
|---|---|
| Series length T (days) | 365, **730**, 1825 |
| Rain frequency pi | 0.25, **0.45**, 0.65 |
| Error magnitude (multiplies sigma_k) | **1.0**, 1.5 |
| Error cross-correlation, products 2 and 3 (misspecification) | **0**, 0.2, 0.4 |
| Field roughness | **smooth trends**, rough Matern fields (range 0.15) |
| Grid size G x G | **10 x 10**, 20 x 20 |

Design: baseline plus one-factor-at-a-time variation over every level of every factor, plus the
full cross of error cross-correlation (0.2, 0.4) with series length (365, 1825), because the
behaviour of the estimator under misspecification is expected to depend on the amount of data.
This gives 14 scenarios, each with 100 independent replicates (1400 data sets).

## 3. Methods compared on every replicate

1. **Spatial ZTC (proposed)**: SPDE fields for hit rates and log error SDs, PC priors on range and
   SD (Fuglstad et al., 2019), Laplace approximation in TMB, followed by Newton polishing.
2. **Pixel-wise ZTC**: the same zero-inflated likelihood fitted independently at each pixel
   (no spatial pooling).
3. **Multiplicative triple collocation (MTC)**: Alemohammad et al. (2015), log-transformed
   amounts on days on which all three products report rain, covariance-based estimator per pixel.
4. **Categorical triple collocation (CTC)**: McColl et al. (2016), binary rain/no-rain detection,
   balanced accuracy per product and pixel.

## 4. Performance measures

- Hit-rate maps h_k(s): bias, RMSE, coverage of 95% intervals (spatial ZTC, pixel-wise ZTC).
- Error-SD maps sigma_k(s): bias, RMSE, coverage (spatial ZTC, pixel-wise ZTC, MTC).
- Balanced accuracy (h_k(s) + 1 - f_k)/2: bias, RMSE (spatial ZTC, pixel-wise ZTC, CTC).
- Global parameters (pi, mu, tau, a, b, f, centred intercepts): bias, RMSE, coverage.
- Computation: convergence rate, positive-definite Hessian rate, run time.
- Monte Carlo standard errors are reported for every measure.

## 5. Computation

- One replicate = one independent job (single thread); jobs run in parallel across cores.
- Each finished replicate is written immediately to results/sim/<scenario>/rep_<r>.rds;
  existing files are skipped on restart (checkpointing).
- Seeds: seed = 1000 * scenario_id + replicate, recorded in every output file.
