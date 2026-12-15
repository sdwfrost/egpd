#ifndef EGPD_TAYLOR4_H
#define EGPD_TAYLOR4_H
// Fourth-order forward-mode automatic differentiation in three directions: a
// truncated multivariate Taylor polynomial. Tay4 stores the value v and the
// Taylor coefficients c[m] = (d^alpha f)/alpha! of the 34 monomials d^alpha with
// 1 <= |alpha| <= 4. It provides the same operations and function names as the
// second-order Jet<N> (egpd_jet.h), so one templated kernel yields the value, the
// gradient/Hessian (Jet) and the third/fourth derivatives (Tay4) of the same
// numerical expression. Elementary functions are composed by their Taylor series
// in the non-constant part; a bivariate power x^a is expanded without forming
// exp(a log x), so that a derivative of x^a near x = 0 is never the difference of
// two terms of order x^(a-2) (see pow2 below).
#include <cmath>
#include <Rcpp.h>

namespace egpd_ad {

struct Tay4Index {
  int e[34][3];       // exponents of each monomial
  int deg[34];
  int prod[34][34];   // monomial index of the product, -1 if its degree exceeds 4
  int first[5];       // first index of each degree (graded lexicographic order)
  int np;             // the (i, j, k) with prod[i][j] = k >= 0, for products
  int ti[160], tj[160], tk[160];
  Tay4Index() {
    int m = 0;
    for (int d = 1; d <= 4; ++d) {
      first[d] = m;
      for (int a = d; a >= 0; --a)
        for (int b = d - a; b >= 0; --b) {
          e[m][0] = a; e[m][1] = b; e[m][2] = d - a - b; deg[m] = d; ++m;
        }
    }
    first[0] = 0;
    for (int i = 0; i < 34; ++i)
      for (int j = 0; j < 34; ++j) {
        prod[i][j] = -1;
        if (deg[i] + deg[j] > 4) continue;
        for (int k = 0; k < 34; ++k)
          if (e[k][0] == e[i][0] + e[j][0] && e[k][1] == e[i][1] + e[j][1] &&
              e[k][2] == e[i][2] + e[j][2]) { prod[i][j] = k; break; }
      }
    np = 0;
    for (int i = 0; i < 34; ++i)
      for (int j = 0; j < 34; ++j)
        if (prod[i][j] >= 0) { ti[np] = i; tj[np] = j; tk[np] = prod[i][j]; ++np; }
  }
  int find(int a, int b, int c) const {
    for (int k = 0; k < 34; ++k)
      if (e[k][0] == a && e[k][1] == b && e[k][2] == c) return k;
    return -1;
  }
};
inline const Tay4Index& tay4_index() { static const Tay4Index I; return I; }

struct Tay4 {
  double v, c[34];
  Tay4(double value = 0.0) : v(value) { for (int i = 0; i < 34; ++i) c[i] = 0.0; }
};
inline Tay4 tay4_variable(double value, int i) {
  Tay4 x(value);
  x.c[i] = 1.0;            // monomials 0, 1, 2 are the first-degree directions
  return x;
}
// the non-constant parts: products of two of them
inline void tay4_mul_nc(const double* a, const double* b, double* out) {
  const Tay4Index& I = tay4_index();
  for (int k = 0; k < 34; ++k) out[k] = 0.0;
  for (int q = 0; q < I.np; ++q) out[I.tk[q]] += a[I.ti[q]] * b[I.tj[q]];
}
inline Tay4 operator+(const Tay4& a, const Tay4& b) {
  Tay4 r(a.v + b.v);
  for (int i = 0; i < 34; ++i) r.c[i] = a.c[i] + b.c[i];
  return r;
}
inline Tay4 operator-(const Tay4& a) {
  Tay4 r(-a.v);
  for (int i = 0; i < 34; ++i) r.c[i] = -a.c[i];
  return r;
}
inline Tay4 operator-(const Tay4& a, const Tay4& b) { return a + (-b); }
inline Tay4 operator*(double s, const Tay4& a) {
  Tay4 r(s * a.v);
  for (int i = 0; i < 34; ++i) r.c[i] = s * a.c[i];
  return r;
}
inline Tay4 operator*(const Tay4& a, double s) { return s * a; }
inline Tay4 operator*(const Tay4& a, const Tay4& b) {
  Tay4 r(a.v * b.v);
  tay4_mul_nc(a.c, b.c, r.c);
  for (int i = 0; i < 34; ++i) r.c[i] += a.v * b.c[i] + b.v * a.c[i];
  return r;
}
inline Tay4 operator+(const Tay4& a, double b) { Tay4 r(a); r.v += b; return r; }
inline Tay4 operator+(double a, const Tay4& b) { return b + a; }
inline Tay4 operator-(const Tay4& a, double b) { return a + (-b); }
inline Tay4 operator-(double a, const Tay4& b) { return (-b) + a; }
// f(x) from the derivatives f[0..4] of f at x.v: sum_k f[k]/k! u^k, u = x - x.v
inline Tay4 tay4_compose(const Tay4& x, const double* f) {
  double u2[34], u3[34], u4[34];
  tay4_mul_nc(x.c, x.c, u2);
  tay4_mul_nc(u2, x.c, u3);
  tay4_mul_nc(u3, x.c, u4);
  Tay4 r(f[0]);
  for (int i = 0; i < 34; ++i)
    r.c[i] = f[1] * x.c[i] + (f[2] / 2.0) * u2[i] + (f[3] / 6.0) * u3[i] + (f[4] / 24.0) * u4[i];
  return r;
}
inline Tay4 reciprocal(const Tay4& x) {
  double r = 1.0 / x.v;
  double f[5] = {r, -r * r, 2 * r * r * r, -6 * r * r * r * r, 24 * r * r * r * r * r};
  return tay4_compose(x, f);
}
inline Tay4 operator/(const Tay4& a, const Tay4& b) { return a * reciprocal(b); }
inline Tay4 operator/(const Tay4& a, double b) { return a * (1.0 / b); }
inline Tay4 operator/(double a, const Tay4& b) { return a * reciprocal(b); }
inline Tay4 jexp(const Tay4& x) {
  double e = std::exp(x.v);
  double f[5] = {e, e, e, e, e};
  return tay4_compose(x, f);
}
inline Tay4 jexpm1(const Tay4& x) {
  double e = std::exp(x.v);
  double f[5] = {std::expm1(x.v), e, e, e, e};
  return tay4_compose(x, f);
}
inline Tay4 jlog(const Tay4& x) {
  double r = 1.0 / x.v;
  double f[5] = {std::log(x.v), r, -r * r, 2 * r * r * r, -6 * r * r * r * r};
  return tay4_compose(x, f);
}
inline Tay4 jlog1p(const Tay4& x) {
  double r = 1.0 / (1.0 + x.v);
  double f[5] = {std::log1p(x.v), r, -r * r, 2 * r * r * r, -6 * r * r * r * r};
  return tay4_compose(x, f);
}
// log(1 - exp(x)), x < 0. With q = exp(x)/(1 - exp(x)) = 1/expm1(-x), q' = q(1 + q).
inline Tay4 log1mexp(const Tay4& x) {
  double q = 1.0 / std::expm1(-x.v);
  double f[5] = {x.v > -0.6931471805599453 ? std::log(-std::expm1(x.v)) : std::log1p(-std::exp(x.v)),
                 -q, -q * (1 + q), -q * (1 + q) * (1 + 2 * q),
                 -q * (1 + q) * (1 + 6 * q + 6 * q * q)};
  return tay4_compose(x, f);
}
// x^a for x > 0 with both arguments varying. With x = x0 (1 + t) and a = a0 + w,
// x^a = x0^a0 (1 + t)^a0 exp(w (log x0 + log1p(t))): the binomial coefficients
// a0 (a0 - 1) ... are exact, so for a0 = 1 the second derivative in x is exactly
// zero rather than the difference of a0^2 x^(a0-2) and a0 x^(a0-2).
inline Tay4 pow2(const Tay4& x, const Tay4& a) {
  const double x0 = x.v, a0 = a.v, p0 = std::pow(x0, a0);
  Tay4 t(0.0), w(0.0);
  for (int i = 0; i < 34; ++i) { t.c[i] = x.c[i] / x0; w.c[i] = a.c[i]; }
  double b[5] = {1.0, a0, a0 * (a0 - 1), a0 * (a0 - 1) * (a0 - 2),
                 a0 * (a0 - 1) * (a0 - 2) * (a0 - 3)};
  Tay4 B = tay4_compose(t, b);                           // (1 + t)^a0
  double l[5] = {0.0, 1.0, -1.0, 2.0, -6.0};
  Tay4 q = w * (std::log(x0) + tay4_compose(t, l));      // no constant term
  double one[5] = {1.0, 1.0, 1.0, 1.0, 1.0};
  return p0 * (B * tay4_compose(q, one));
}
// derivative D^alpha f (alpha! times the Taylor coefficient)
inline double tay4_deriv(const Tay4& x, int a, int b, int c) {
  static const double fact[5] = {1, 1, 2, 6, 24};
  int k = tay4_index().find(a, b, c);
  return x.c[k] * fact[a] * fact[b] * fact[c];
}

} // namespace egpd_ad
#endif
