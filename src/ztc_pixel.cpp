// Pixel-wise zero-inflated triple collocation: the spatial ZTC likelihood without spatial fields,
// fitted independently at a single pixel. Used as a benchmark in the simulation study.
#include <TMB.hpp>
template<class Type>
Type objective_function<Type>::operator() ()
{
  DATA_IMATRIX(D);          // n x 3 detection indicators
  DATA_MATRIX(lY);          // n x 3 log amounts (ignored where D = 0)
  DATA_VECTOR(w);           // row weights (number of identical rows)
  PARAMETER(lpi); PARAMETER(mu); PARAMETER(ltau);
  PARAMETER_VECTOR(h0); PARAMETER_VECTOR(lf);
  PARAMETER_VECTOR(a); PARAMETER_VECTOR(b);
  PARAMETER_VECTOR(ls0); PARAMETER_VECTOR(m0); PARAMETER_VECTOR(lsd0);
  Type nll = 0;
  vector<Type> lh(3), l1h(3), lfv(3), l1f(3), sig2(3), sd0(3);
  for (int k = 0; k < 3; k++) {
    lh(k) = -logspace_add(Type(0.0), -h0(k)); l1h(k) = -logspace_add(Type(0.0), h0(k));
    lfv(k) = -logspace_add(Type(0.0), -lf(k)); l1f(k) = -logspace_add(Type(0.0), lf(k));
    sig2(k) = exp(Type(2.0)*ls0(k)); sd0(k) = exp(lsd0(k));
  }
  Type lpi1 = -logspace_add(Type(0.0), -lpi), lpi0 = -logspace_add(Type(0.0), lpi), tau2 = exp(Type(2.0)*ltau);
  vector<Type> av(3), bv(3); av(0) = 0; bv(0) = 1;
  for (int k = 1; k < 3; k++) { av(k) = a(k-1); bv(k) = b(k-1); }
  Type l2pi = log(Type(2.0)*M_PI);
  for (int i = 0; i < D.rows(); i++) {
    Type l0 = lpi0, l1 = lpi1, sumq = 0, sumr = 0, logdet = 0, quad = 0; int m = 0;
    vector<Type> rr(3); rr.setZero();
    for (int k = 0; k < 3; k++) {
      if (D(i, k) == 1) {
        l1 += lh(k); l0 += lfv(k) + dnorm(lY(i, k), m0(k), sd0(k), true);
        Type r = lY(i, k) - av(k) - bv(k)*mu;
        logdet += Type(2.0)*ls0(k); rr(k) = r;
        sumq += bv(k)*bv(k)/sig2(k); sumr += bv(k)*r/sig2(k); m++;
      } else { l1 += l1h(k); l0 += l1f(k); }
    }
    if (m > 0) {
      Type c = Type(1.0) + tau2*sumq, t = tau2*sumr/c;
      logdet += log(c);
      for (int k = 0; k < 3; k++) if (D(i, k) == 1) { Type e = rr(k) - bv(k)*t; quad += e*e/sig2(k); }
      quad += t*t/tau2;
      l1 += -Type(0.5)*(quad + logdet + Type(m)*l2pi);
    }
    nll -= w(i) * logspace_add(l0, l1);
  }
  return nll;
}
