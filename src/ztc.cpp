// Bayesian spatial zero-inflated triple collocation (spatial ZTC).
// Three rainfall products observe a latent rain occurrence W ~ Bern(pi) and a latent log intensity
// L ~ N(mu, tau^2). Product k detects rain with hit rate h_k(s) and false-alarm rate f_k; on a hit,
// log Y_k = a_k + b_k L + e_k with e_k ~ N(0, sigma_k(s)^2). logit h_k(s) and log sigma_k(s) carry
// Matern SPDE fields (alpha = 2) with PC priors. W and L are integrated out exactly; the fields are
// integrated out by the Laplace approximation. Rows that are identical within a pixel carry weights.
#include <TMB.hpp>
template<class Type>
Type objective_function<Type>::operator() ()
{
  using namespace density;
  DATA_IMATRIX(D);          // n x 3 detection indicators
  DATA_MATRIX(lY);          // n x 3 log amounts (ignored where D = 0)
  DATA_IVECTOR(pix);        // pixel index (0-based) of each row
  DATA_VECTOR(w);           // row weights (number of identical rows)
  DATA_SPARSE_MATRIX(A); DATA_SPARSE_MATRIX(M0); DATA_SPARSE_MATRIX(M1); DATA_SPARSE_MATRIX(M2);
  PARAMETER(lpi); PARAMETER(mu); PARAMETER(ltau);
  PARAMETER_VECTOR(h0); PARAMETER_VECTOR(lf);
  PARAMETER_VECTOR(a); PARAMETER_VECTOR(b);
  PARAMETER_VECTOR(ls0); PARAMETER_VECTOR(m0); PARAMETER_VECTOR(lsd0);
  PARAMETER_VECTOR(lrho); PARAMETER_VECTOR(lmic);   // 6 fields: log range, log(sigma*kappa) (microergodic, Zhang 2004)
  DATA_INTEGER(report_maps); // 1: ADREPORT pixel-level logit h and log sigma maps
  DATA_VECTOR(pc);          // PC prior: rho0, alpha_rho, sig0, alpha_sig (P(rho<rho0)=a_r, P(sig>sig0)=a_s)
  PARAMETER_MATRIX(uh); PARAMETER_MATRIX(us);
  parallel_accumulator<Type> nll(this);   // every term must go through the accumulator
  // Matern (alpha = 2, d = 2) SPDE fields: kappa = sqrt(8)/rho, marginal SD of GMRF(Q) = 1/(sqrt(4 pi) kappa)
  Type lam_r = -log(pc(1)) * pc(0), lam_s = -log(pc(3)) / pc(2);
  vector<Type> kappa(6);
  for (int j = 0; j < 6; j++) {
    Type rho = exp(lrho(j));
    kappa(j) = sqrt(Type(8.0)) / rho;
    Type lsigj = lmic(j) - log(kappa(j)), sig = exp(lsigj);
    Type k2 = kappa(j)*kappa(j);
    Eigen::SparseMatrix<Type> Q = k2*k2*M0 + Type(2.0)*k2*M1 + M2;
    Type sc = sig * sqrt(Type(4.0)*M_PI) * kappa(j);
    if (j < 3) nll += SCALE(GMRF(Q), sc)(uh.col(j)); else nll += SCALE(GMRF(Q), sc)(us.col(j-3));
    // PC prior (Fuglstad et al. 2019), with Jacobians of the log transforms
    nll -= log(lam_r) - Type(2.0)*lrho(j) - lam_r/rho + lrho(j);
    nll -= log(lam_s) - lam_s*sig + lsigj;
  }
  matrix<Type> uhp = A * uh; matrix<Type> usp = A * us;
  int P = uhp.rows();
  matrix<Type> lh(P, 3), l1h(P, 3), sig2(P, 3), ldet(P, 3);
  for (int s = 0; s < P; s++) for (int k = 0; k < 3; k++) {
    Type eta = h0(k) + uhp(s, k);
    lh(s, k) = -logspace_add(Type(0.0), -eta);    // log h
    l1h(s, k) = -logspace_add(Type(0.0), eta);    // log(1 - h)
    ldet(s, k) = Type(2.0)*(ls0(k) + usp(s, k));  // log sigma^2
    sig2(s, k) = exp(ldet(s, k));
  }
  vector<Type> lfv(3), l1f(3), sd0(3);
  for (int k = 0; k < 3; k++) {
    lfv(k) = -logspace_add(Type(0.0), -lf(k)); l1f(k) = -logspace_add(Type(0.0), lf(k)); sd0(k) = exp(lsd0(k));
  }
  Type lpi1 = -logspace_add(Type(0.0), -lpi), lpi0 = -logspace_add(Type(0.0), lpi), tau2 = exp(Type(2.0)*ltau);
  vector<Type> av(3), bv(3); av(0) = 0; bv(0) = 1;
  for (int k = 1; k < 3; k++) { av(k) = a(k-1); bv(k) = b(k-1); }
  Type l2pi = log(Type(2.0)*M_PI);
  int n = D.rows();
  for (int i = 0; i < n; i++) {
    int s = pix(i);
    Type l0 = lpi0, l1 = lpi1;
    Type sumq = 0, sumr = 0, logdet = 0, quad = 0; int m = 0;
    vector<Type> rr(3); rr.setZero();
    for (int k = 0; k < 3; k++) {
      if (D(i, k) == 1) {
        l1 += lh(s, k); l0 += lfv(k);
        l0 += dnorm(lY(i, k), m0(k), sd0(k), true);
        Type r = lY(i, k) - av(k) - bv(k)*mu, dinv = Type(1.0)/sig2(s, k);
        logdet += ldet(s, k); rr(k) = r;
        sumq += bv(k)*bv(k)*dinv; sumr += bv(k)*r*dinv; m++;
      } else { l1 += l1h(s, k); l0 += l1f(k); }
    }
    if (m > 0) {
      Type c = Type(1.0) + tau2*sumq;
      logdet += log(c);
      // stable quadratic form: r' Sigma^-1 r = sum_k (r_k - b_k t)^2 / sig2_k + t^2 / tau2, t = tau2 sumr / c
      Type t = tau2*sumr/c;
      for (int k = 0; k < 3; k++) if (D(i, k) == 1) { Type e = rr(k) - bv(k)*t; quad += e*e/sig2(s, k); }
      quad += t*t/tau2;
      l1 += -Type(0.5)*(quad + logdet + Type(m)*l2pi);
    }
    nll -= w(i) * logspace_add(l0, l1);
  }
  // identified intercepts: spatial averages of the linear predictors over the pixels
  vector<Type> h0c(3), ls0c(3);
  for (int k = 0; k < 3; k++) { h0c(k) = h0(k) + uhp.col(k).sum()/Type(P); ls0c(k) = ls0(k) + usp.col(k).sum()/Type(P); }
  ADREPORT(h0c); ADREPORT(ls0c);
  if (report_maps == 1) {
    matrix<Type> eta_h(P, 3), eta_s(P, 3);
    for (int s = 0; s < P; s++) for (int k = 0; k < 3; k++) {
      eta_h(s, k) = h0(k) + uhp(s, k); eta_s(s, k) = ls0(k) + usp(s, k);
    }
    vector<Type> eta_h_v = eta_h.vec(), eta_s_v = eta_s.vec();   // column-major: pixel fastest
    ADREPORT(eta_h_v); ADREPORT(eta_s_v);
  }
  return nll;
}
