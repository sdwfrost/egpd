#ifndef EGPD_EDW_KIES_H
#define EGPD_EDW_KIES_H
// Scalar cell kernel of the exponentiated discrete Weibull (EDW) and the discretised,
// scaled, exponentiated Kies law with a known endpoint M (egpd_EDW_Kies_implementation_
// spec.md, sections 3, 6 and 7). One templated expression gives the value (Jet<0>), the
// gradient and Hessian (Jet<N>, egpd_jet.h) and the third and fourth derivatives (Tay4,
// egpd_taylor4.h) in the link predictors
//
//   (u, v, h) = (log s, log b, log alpha),   kappa = alpha / b.
//
// For s, b, alpha > 0 and 0 < z < M (M = +Inf for EDW) the latent CDF is
//
//   t(z) = b [log z - log s - log(1 - z/M)],   H = e^t,   B = 1 - e^-H,   F = B^kappa,
//
// with F = 0 for z <= 0 and F = 1 for z >= M. A count y has mass F(y + 1) - F(y).
//
// The cell is never formed as a difference of two CDFs. With L(t) = log(1 - exp(-e^t))
// (= log B) and D(v) = log(log(1 + e^v)) (spec 6.1):
//
//   y = 0:            log p = kappa L(t_1)                       (0 if M <= 1)
//   y < M <= y + 1:   log p = log S(y) = L(log kappa + D(-H_y - log B_y))   (top cell)
//   y >= M:           log p = -Inf                                (impossible)
//   otherwise         log p = kappa L(t_r) + L(log kappa + D(v)),  r = y + 1,
//                     v = -H_y + L(log(H_r - H_y)) - log B_y,
//                     log(H_r - H_y) = t_r + log(1 - e^-delta),
//                     delta = log(H_r / H_y) = b [log1p(1/y) + log1p(1/(M - r))]
//
// (spec 6.2). These are survival-scale expressions: in the upper tail, where F rounds to
// one, v ~ -H_y + log(1 - e^-(H_r - H_y)) carries log p ~ log kappa - H_y + ... to full
// relative accuracy, and so do its derivatives, which are those of the same expression
// (no F-scale edge formulas, whose differences lose the digits that F ~ 1 hides). A zero
// probability is never floored: an impossible count is -Inf. Each branch of L and D keeps
// its derivatives accurate: a series where e^t (or e^v) is small, the plain composition in
// the middle, and the exact limit where e^-H underflows.
//
// M is known data (per row), never a parameter here. log(1 - z/M) is log1p(-z/M) for
// z/M < 1/2 and log(M - z) - log(M) above, where M - z is exact (Sterbenz).
#include <cmath>
#include <limits>
#include "egpd_jet.h"
#include "egpd_taylor4.h"

namespace edwk {
using namespace egpd_ad;

// L(t) = log(1 - exp(-exp(t)))
template<class T> inline T Lfun(const T& t) {
  if (t.v == R_NegInf) return T(R_NegInf);
  if (t.v < -5.0) {
    // L = t + log((1 - e^-H)/H) = t - H/2 + H^2/24 - H^4/2880 + H^6/181440 - H^8/9676800,
    // H < 6.8e-3: the next term is below 1e-29 (and its derivatives below 1e-25).
    T H = jexp(t);
    T H2 = H * H;
    T g = H * (-0.5 + H * (1.0 / 24.0 + H2 * (-1.0 / 2880.0 +
                                              H2 * (1.0 / 181440.0 - H2 * (1.0 / 9676800.0)))));
    return t + g;
  }
  if (t.v > 6.62) return T(0.0);   // H > 750: e^-H and all its derivatives underflow
  return log1mexp(-jexp(t));
}

// D(v) = log(log(1 + e^v))
template<class T> inline T Dfun(const T& v) {
  if (v.v == R_NegInf) return T(R_NegInf);
  if (v.v < -5.0) {
    // log1p(e)/e = 1 - e/2 + e^2/3 - ... ; e < 6.8e-3, truncation below 1e-19 relative
    T e = jexp(v);
    T w = e * (-0.5 + e * (1.0 / 3.0 + e * (-0.25 + e * (0.2 + e * (-1.0 / 6.0 +
                                                       e * (1.0 / 7.0 + e * (-0.125 + e / 9.0)))))));
    return v + jlog1p(w);
  }
  if (v.v > 30.0) return jlog(v + jlog1p(jexp(-v)));
  return jlog(jlog1p(jexp(v)));
}

// log(1 - z/M) as a constant (z, M are data); 0 for EDW
inline double log1m_ratio(double z, double M) {
  if (!std::isfinite(M)) return 0.0;
  double r = z / M;
  return r < 0.5 ? std::log1p(-r) : std::log(M - z) - std::log(M);
}

// log P(Y = y) for count y >= 0 (an integer) and endpoint M > 0 (+Inf for EDW).
template<class T>
T cell(double y, double M, const T& ls, const T& lb, const T& la) {
  if (!(y < M)) return T(R_NegInf);              // impossible count
  if (y == 0.0 && M <= 1.0) return T(0.0);       // support {0}
  T b = jexp(lb);
  T lk = la - lb;
  const double r = y + 1.0;
  if (y == 0.0) {
    T t1 = b * (-log1m_ratio(1.0, M) - ls);       // log 1 = 0
    return jexp(lk) * Lfun(t1);
  }
  T tl = b * ((std::log(y) - log1m_ratio(y, M)) - ls);
  T Hl = jexp(tl);
  T lBl = Lfun(tl);
  if (M <= r) return Lfun(lk + Dfun(-Hl - lBl));  // top cell: log S(y)
  T tr = b * ((std::log(r) - log1m_ratio(r, M)) - ls);
  double dl = std::log1p(1.0 / y);
  if (std::isfinite(M)) dl += std::log1p(1.0 / (M - r));
  T delta = b * dl;
  T ldH = tr + log1mexp(-delta);                  // log(H_r - H_y)
  T v = -Hl + Lfun(ldH) - lBl;
  return jexp(lk) * Lfun(tr) + Lfun(lk + Dfun(v));
}

// log F(z) and log S(z) = log(1 - F(z)) at a latent point z (value only).
inline void tails(double z, double M, double ls, double lb, double la, double& lF, double& lS) {
  if (!(z > 0.0)) { lF = R_NegInf; lS = 0.0; return; }
  if (!(z < M)) { lF = 0.0; lS = R_NegInf; return; }
  Jet<0> b = jexp(Jet<0>(lb)), lk = Jet<0>(la - lb);
  Jet<0> t = b * Jet<0>((std::log(z) - log1m_ratio(z, M)) - ls);
  Jet<0> lB = Lfun(t);
  lF = (jexp(lk) * lB).v;
  lS = Lfun(lk + Dfun(-jexp(t) - lB)).v;
}

} // namespace edwk
#endif
