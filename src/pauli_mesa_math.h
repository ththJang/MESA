#ifndef LMP_PAULI_MESA_MATH_H
#define LMP_PAULI_MESA_MATH_H

#include <math.h>

namespace PauliMesaMath {

// exp() argument limit (x = beta V / n) for the lam = 1 generalized force n(e^x - 1);
// atoms with beta V > 700 n are never visited at full coupling.
static const double XMAX = 700.0;

struct State {
  double lam;    // coupling parameter in [0, 1]
  double ell;    // logit(lam) = ln lam - ln(1 - lam)
  double l1m;    // ln(1 - lam)
  int edge;      // -1: lam = 0, +1: lam = 1, 0: interior
  int linear;    // 1: linear path u = lam V
  double n;      // MESA member n
};

inline double softplus(double z) {
  return (z > 0.0) ? z + log1p(exp(-z)) : log1p(exp(z));
}

inline double sigmoid(double z) {
  if (z >= 0.0) { double e = exp(-z); return 1.0 / (1.0 + e); }
  double e = exp(z);
  return e / (1.0 + e);
}

inline void prepare(double lam, int linear, State &s, double n = 2.0) {
  s.lam = lam;
  s.linear = linear;
  s.n = n;
  if (lam <= 0.0) { s.edge = -1; s.lam = 0.0; s.ell = 0.0; s.l1m = 0.0; }
  else if (lam >= 1.0) { s.edge = 1; s.lam = 1.0; s.ell = 0.0; s.l1m = 0.0; }
  else { s.edge = 0; s.l1m = log1p(-lam); s.ell = log(lam) - s.l1m; }
}

// beta u for 0 < lam < 1, accurate to a few ulp in both regimes:
// w = (1 - lam) + lam e^{-x};  w >= 1/2: -n log1p(lam expm1(-x));  w < 1/2: softplus form
inline double bu_interior(const State &s, double x) {
  const double y = s.lam * expm1(-x);
  if (y > -0.5) return -s.n * log1p(y);
  return -s.n * s.l1m - s.n * softplus(s.ell - x);
}

inline void eval(const State &s, double x, double &bu, double &fp, double &bdudl) {
  if (x < 0.0) x = 0.0;
  if (s.linear) { bu = 2.0 * x * s.lam; fp = s.lam; bdudl = 2.0 * x; return; }
  if (s.edge < 0) { bu = 0.0; fp = 0.0; bdudl = -s.n * expm1(-x); return; }
  if (s.edge > 0) { bu = s.n * x; fp = 1.0; bdudl = s.n * expm1(x < XMAX ? x : XMAX); return; }
  bu = bu_interior(s, x);
  fp = sigmoid(s.ell - x);
  bdudl = -s.n * expm1(-x) / ((1.0 - s.lam) + s.lam * exp(-x));
}

// energy only (for the lambda list used by MBAR)
inline double energy(const State &s, double x) {
  if (x < 0.0) x = 0.0;
  if (s.linear) return 2.0 * x * s.lam;
  if (s.edge < 0) return 0.0;
  if (s.edge > 0) return s.n * x;
  return bu_interior(s, x);
}

}    // namespace PauliMesaMath

#endif
