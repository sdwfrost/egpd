// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include "gfunc_derivs.h"
#include "egpd_jet.h"
#include "gpd_endpoint.h"
#include "egpd_taylor4.h"
#include <limits>

namespace {
using namespace egpd_ad;
// Second-order forward differentiation in the predictors (never in log(xi)).
// Keeping the removable singularity inside log1p(z)/z also differentiates the
// exponential limit correctly: replacing a small xi by zero would not.
// Cells are templated on the number of active derivative directions: NPAR for
// d12 and 0 (value only) for d0, so objective-only calls skip the Hessians.
const int NPAR = 5;
// log(1 - exp(x)) for x <= 0 (log1mexp(-Inf) = 0, log1mexp(0) = -Inf); NaN for
// x > 0, so callers must keep the argument non-positive.
inline double log1mexp_d(double x) {
  return x > -0.6931471805599453 ? std::log(-std::expm1(x)) : std::log1p(-std::exp(x));
}
template<int N>
struct GpdPoint {
  Jet<N> e;   // log(1 - H(t)) in [-Inf, 0]
  Jet<N> lh;  // log(H(t))     in [-Inf, 0]
  Jet<N> lu;  // log(-e)       when -Inf < e < 0
};
template<int N>
GpdPoint<N> gpd_point(double t, const Jet<N>& ls, const Jet<N>& xi) {
  if (t <= 0.0) return {Jet<N>(0.0), Jet<N>(R_NegInf), Jet<N>(R_NegInf)};
  Jet<N> a = t * jexp(-ls), z = xi * a;
  if (z.v < -0.5) {
    // Keep the chain derivatives of 1+xi*t/scale, but evaluate its value
    // from the response-scale parameters, as in the standalone count law.
    Jet<N> gap = 1.0 + z;
    const double scale = std::exp(ls.v);
    if (scale > 0 && std::isfinite(scale)) gap.v = egpd_endpoint_gap(t, scale, xi.v);
    if (gap.v <= 0) return {Jet<N>(R_NegInf), Jet<N>(0.0), Jet<N>(R_PosInf)};
    Jet<N> e = -jlog(gap)/xi;
    return {e, log1mexp(e), jlog(-e)};
  }
  Jet<N> r;
  if (std::abs(z.v) < 0.1) {
    // At |z| <= .1 the omitted terms in r'' are < 4e-17.
    r = Jet<N>(1.0/21.0);
    for (int k = 19; k >= 0; --k)
      r = Jet<N>((k % 2 ? -1.0 : 1.0)/(k+1.0)) + z*r;
  } else {
    r = jlog1p(z)/z;
  }
  Jet<N> u = a * r;
  Jet<N> e = -u;
  Jet<N> lu = Jet<N>(std::log(t)) - ls + jlog(r);
  Jet<N> lh = (u.v < 0.1) ? (lu + jlog(expm1_over_z(-u))) : log1mexp(e);
  return {e, lh, lu};
}
template<int N>
Jet<N> log_power_sf_from_pair(const Jet<N>& e, const Jet<N>& lh, const Jet<N>& k,
                              const Jet<N>& lk) {
  if (e.v == R_NegInf) return Jet<N>(R_NegInf);
  if (lh.v == R_NegInf) return Jet<N>(0.0);
  // A subnormal k (log k below -708.4) keeps only a few significant bits while
  // lk = log(k) is exact, and a subnormal k*lh has lost its relative precision;
  // log(k) is then taken from lk (the cell objective varied by O(1) there).
  bool sub = k.v < std::numeric_limits<double>::min();
  // 1-(1-s)^k = k*s*(1+O(k*s)). Below machine precision, retaining
  // log(k)+log(s) avoids underflow; this is not a count/shape cutoff.
  if (e.v < -36.0 && e.v + std::log(std::max(1.0, k.v)) < -36.0)
    return (sub ? lk : jlog(k)) + e;
  Jet<N> klh = k * lh;
  // 1-(1-s)^k = -k*lh*(1+O(k*lh)), |k*lh| < 4e-305 here (|lh| < 1500)
  if (sub || std::abs(klh.v) < std::numeric_limits<double>::min())
    return lk + jlog(-lh);
  return log1mexp(klh);
}
template<int N>
Jet<N> carrier3_logsf(const GpdPoint<N>& pt, const Jet<N>& ldelta) {
  if (pt.e.v == R_NegInf) return Jet<N>(R_NegInf);
  if (pt.lh.v == R_NegInf) return Jet<N>(0.0);
  double d_clamp = std::exp(std::min(ldelta.v, 700.0));
  if (d_clamp * pt.e.v < -50.0) {
    return pt.e + jlog1p(jexp(-ldelta));
  }
  Jet<N> delta = jexp(ldelta);
  Jet<N> z = delta * pt.e;
  // 1-G3(1-s) = s * (1 - (s^delta - 1)/delta); factor e out near delta*e = 0.
  Jet<N> ratio = std::abs(z.v) < 0.1 ? pt.e * expm1_over_z(z) : jexpm1(z) / delta;
  return pt.e + jlog1p(-ratio);
}
template<int N>
Jet<N> carrier3_logcdf(const GpdPoint<N>& pt, const Jet<N>& ldelta) {
  if (pt.lh.v == R_NegInf) return Jet<N>(R_NegInf);
  if (pt.e.v == R_NegInf) return Jet<N>(0.0);
  Jet<N> u = -pt.e;
  if (u.v >= 1.0) return log1mexp(carrier3_logsf(pt, ldelta));
  Jet<N> ldu = ldelta + pt.lu;
  if (ldelta.v <= 40.0) {
    Jet<N> dp1 = Jet<N>(1.0) + jexp(ldelta);
    if (dp1.v * u.v < 0.2) {
      // G3(1-exp(-u)) = ((delta+1)/2)*u^2 * sum_{k>=0} (-1)^k P_{k+1}(delta) 2/(k+2)! u^k
      Jet<N> P[17];
      P[0] = Jet<N>(1.0);
      for (int k = 1; k < 17; ++k) P[k] = Jet<N>(1.0) + dp1 * P[k - 1];
      Jet<N> s = P[16];
      for (int k = 15; k >= 0; --k)
        s = P[k] - (1.0 / static_cast<double>(k + 3)) * (u * s);
      return jlog(dp1) - std::log(2.0) + 2.0 * pt.lu + jlog(s);
    }
  } else if (ldu.v < -1.6) {
    Jet<N> du = jexp(ldu);
    Jet<N> s(1.0);
    for (int k = 16; k >= 1; --k)
      s = Jet<N>(1.0) - (1.0 / static_cast<double>(k + 2)) * (du * s);
    return pt.lu + ldu - std::log(2.0) + jlog(s);
  }
  Jet<N> term2 = (ldu.v > 50.0) ? jexp(-ldu) : expm1_over_z(-jexp(ldu));
  return pt.e + pt.lu + jlog(expm1_over_z(u) - term2);
}
template<int N>
Jet<N> carrier_logsf(int m, const GpdPoint<N>& pt, const Jet<N>* p) {
  if (pt.e.v == R_NegInf) return Jet<N>(R_NegInf);
  if (pt.lh.v == R_NegInf) return Jet<N>(0.0);
  if (m == 1) return log_power_sf_from_pair(pt.e, pt.lh, jexp(p[2]), p[2]);
  if (m == 2) {
    Jet<N> k1 = jexp(p[2]), k2 = k1 + jexp(p[3]);
    Jet<N> lp, lq;
    if (p[4].v >= 0.0) {
      lp = -jlog1p(jexp(-p[4])); lq = lp-p[4];
    } else {
      lq = -jlog1p(jexp(p[4])); lp = lq+p[4];
    }
    // Both components in the k*s regime of log_power_sf_from_pair (k2 > k1):
    // factor e out of the mixture. Adding e (as large as -1e12) to each term
    // before the log-sum-exp lost ~|e|*eps in their difference, and with it the
    // mixture-weight derivatives (relative errors up to 2e-2 at e = -1e13).
    if (pt.e.v < -36.0 && pt.e.v + std::log(std::max(1.0, k2.v)) < -36.0 &&
        k1.v >= std::numeric_limits<double>::min())
      return pt.e + logadd(lp + p[2], lq + logadd(p[2], p[3]));
    return logadd(lp + log_power_sf_from_pair(pt.e, pt.lh, k1, p[2]),
                  lq + log_power_sf_from_pair(pt.e, pt.lh, k2, logadd(p[2], p[3])));
  }
  Jet<N> b = carrier3_logsf(pt, p[2]);
  if (m == 3) return b;
  Jet<N> lcdf3 = carrier3_logcdf(pt, p[2]);
  return log_power_sf_from_pair(b, lcdf3, 0.5 * jexp(p[3]), p[3] - std::log(2.0));
}
template<int N>
Jet<N> carrier_logcdf(int m, const GpdPoint<N>& pt, const Jet<N>* p) {
  if (pt.lh.v == R_NegInf) return Jet<N>(R_NegInf);
  if (pt.e.v == R_NegInf) return Jet<N>(0.0);
  if (m == 1) return jexp(p[2]) * pt.lh;
  if (m == 2) {
    Jet<N> k1 = jexp(p[2]);
    Jet<N> lp, lq;
    if (p[4].v >= 0.0) {
      lp = -jlog1p(jexp(-p[4])); lq = lp-p[4];
    } else {
      lq = -jlog1p(jexp(p[4])); lp = lq+p[4];
    }
    // log(p u^k1 + q u^k2) = k1 log u + log(p + q u^(k2 - k1)): the weight of the
    // second component then does not depend on the difference of two products
    // k * log u, which loses ~k1 |log u| eps when k1 is large.
    return k1 * pt.lh + logadd(lp, lq + jexp(p[3]) * pt.lh);
  }
  Jet<N> f3 = carrier3_logcdf(pt, p[2]);
  if (m == 3) return f3;
  return 0.5 * jexp(p[3]) * f3;
}
template<int N, class F>
Jet<N> log_carrier_integral(const F& f, double a = 0, double b = 1, int depth = 0);

template<int N>
struct BetaDensity {
  Jet<N> k;
  Jet<N> operator()(double s) const {
    return (k-1.0)*std::log1p(-4.0*(15.0/32.0)*(15.0/32.0)*s*s);
  }
};

template<int N>
struct CarrierDensity {
  int model;
  Jet<N> k, head, s0, w, inv_omc2s0;
  // lw = log(1 - S0(y + 1)/S0(y)), the log width of the survival interval
  // relative to its upper end
  // relative to its upper end; slo and shi are S0(y) and S0(y + 1) themselves
  // (formed as powers of the gap next to the endpoint, see m1k::point)
  CarrierDensity(int m, const Jet<N>& slo, const Jet<N>& shi, bool top, const Jet<N>& lk,
                 const Jet<N>& lw) :
    model(m), k(jexp(lk)) {
    s0 = top ? Jet<N>(0.0) : shi;
    w = top ? slo : slo * jexp(lw);
    Jet<N> lognorm;
    if (m == 5) {
      Jet<N> a = jexp(0.5 * lk)/std::sqrt(2.0);
      if (a.v < 0.05) {
        Jet<N> a2 = a * a;
        const double denom_c[8] = {1.0, 3.0, 10.0, 42.0, 216.0, 1320.0, 9360.0, 75600.0};
        Jet<N> s(1.0 / 685440.0);
        for (int n = 7; n >= 0; --n)
          s = Jet<N>(1.0 / denom_c[n]) - a2 * s;
        lognorm = jlog(s);
      } else {
        double d = 2.0/std::sqrt(arma::datum::pi)*std::exp(-a.v*a.v);
        Jet<N> erf = unary(a, std::erf(a.v), d, -2*a.v*d);
        lognorm = jlog(0.5 * erf) + 0.5*std::log(2*arma::datum::pi) - 0.5 * lk;
      }
      head = -0.5 * k * (s0 * s0) - lognorm;
    } else {
      // The beta-function constant and interval Jacobian cancel. Integrating
      // the unnormalized density avoids subtracting incomplete-beta moments.
      // Truncate negligible Gaussian tail at large k so adaptive GK finishes in O(1) splits.
      double b_upper = (R_finite(k.v) && k.v > 120.0)
        ? std::min(1.0, 10.0 / ((15.0 / 16.0) * std::sqrt(k.v - 1.0)))
        : 1.0;
      lognorm = log_carrier_integral<N>(BetaDensity<N>{k}, 0.0, b_upper);
      Jet<N> c2s0 = (225.0 / 256.0) * (s0 * s0);
      inv_omc2s0 = reciprocal(Jet<N>(1.0) - c2s0);
      head = (k - 1.0) * jlog1p(-c2s0) - lognorm;
    }
  }
  Jet<N> operator()(double t) const {
    Jet<N> ds2 = w * (2.0 * s0 + t * w);
    if (model == 5) return (-0.5 * t) * (k * ds2);
    return (k - 1.0) * jlog1p((-(225.0 / 256.0) * t) * (ds2 * inv_omc2s0));
  }
};
template<int N>
bool quad_close(const Jet<N>& a, const Jet<N>& b) {
  const double tol = 2e-11;
  if (!(a.v > 0) || !R_finite(a.v) || !R_finite(b.v) ||
      std::abs(a.v-b.v) > tol*a.v) return false;
  for (int i = 0; i < N; ++i) {
    if (!R_finite(a.g[i]) || !R_finite(b.g[i]) ||
        std::abs(a.g[i]-b.g[i]) > tol*(a.v+std::abs(a.g[i]))) return false;
    for (int j = 0; j < N; ++j)
      if (!R_finite(a.h[i][j]) || !R_finite(b.h[i][j]) ||
          std::abs(a.h[i][j]-b.h[i][j]) > tol*(a.v+std::abs(a.h[i][j]))) return false;
  }
  return true;
}
// Integrate G'(1-s) over the actual survival interval, factoring its width out
// in log space. Unlike subtracting pbeta/pnorm CDFs this retains arbitrarily
// small cell probabilities. The embedded 7/15 rule checks derivatives as well
// (value only for Jet<0>, so d0 may stop at a coarser, equally accurate split).
template<int N, class F>
Jet<N> log_carrier_integral(const F& f, double a, double b, int depth) {
  double mid = (a+b)/2, half = (b-a)/2;
  Jet<N> v[15];
  v[14] = f(mid);
  int imax = 14;
  for (int i = 0; i < 7; ++i) {
    v[2*i] = f(mid-half*EGPD_XGK[i]);
    v[2*i+1] = f(mid+half*EGPD_XGK[i]);
    if (v[2*i].v > v[imax].v) imax = 2*i;
    if (v[2*i+1].v > v[imax].v) imax = 2*i+1;
  }
  const Jet<N>& base = v[imax];
  if (!R_finite(base.v)) return Jet<N>(R_NaN);
  Jet<N> c14 = jexp(v[14]-base);
  Jet<N> high = EGPD_WGK[7]*c14, low = EGPD_WG[3]*c14;
  for (int i = 0; i < 7; ++i) {
    Jet<N> pair = jexp(v[2*i]-base) + jexp(v[2*i+1]-base);
    high = high + EGPD_WGK[i]*pair;
    if (i % 2) low = low + EGPD_WG[(i-1)/2]*pair;
  }
  if (quad_close(high, low) || depth >= 20) return jlog(half*high)+base;
  return logadd(log_carrier_integral<N>(f,a,mid,depth+1),
                log_carrier_integral<N>(f,mid,b,depth+1));
}
// Very large counts: S(y) and S(y+1) then agree to ~1/(sigma + xi*y), and
// differencing them (below) loses ~eps*y*log(y) of the cell probability (the
// NLL was 5e-3 off at y = 1e12, and 1e20 once y + 1 == y). Across such a cell
// the density is flat, so integrate the continuous EGPD density (same carriers
// and predictors, egpd_cont_nll_jet) by 3-point Gauss-Legendre, accepted only
// where it agrees with the 2-point rule. Otherwise (e.g. next to the xi < 0
// endpoint, or a light tail with small sigma, where the difference is accurate)
// the cell is differenced as before.
const double BIG_COUNT = 65536.0;
// The 2- and 3-point log-integrals must agree in value and, when derivatives are
// carried (N > 0), in gradient and Hessian. Next to the xi < 0 endpoint at
// xi = -1/k the density is a polynomial, so the values agree exactly while the
// xi-derivatives carry log(1 + xi t/sigma) singularities that both rules miss
// (Hessians were 25-79% off within ~1e-8 of xi = -1). Away from the endpoint the
// derivatives agree to ~1e-12 (relative), so those cells are unaffected.
template<int N>
bool big_count_agree(const Jet<N>& a, const Jet<N>& b) {
  if (!(std::abs(a.v - b.v) <= 1e-10)) return false;
  const double tol = 1e-9;
  for (int i = 0; i < N; ++i) {
    if (!(std::abs(a.g[i] - b.g[i]) <= tol * (1.0 + std::abs(a.g[i])))) return false;
    for (int j = i; j < N; ++j)
      if (!(std::abs(a.h[i][j] - b.h[i][j]) <= tol * (1.0 + std::abs(a.h[i][j])))) return false;
  }
  return true;
}
template<int N>
bool big_count_cell(double y, const Jet<N>* p, int m, Jet<N>& out) {
  // the top attainable bin (y + 1 beyond the xi < 0 endpoint) is left to the difference
  if (p[1].v < 0) {
    const double scale = std::exp(p[0].v);
    if (!(scale > 0 && std::isfinite(scale)) ||
        egpd_endpoint_gap(y + 1.0, scale, p[1].v) <= 0) return false;
  }
  const double x2[2] = {0.5 - 0.28867513459481287, 0.5 + 0.28867513459481287};
  const double x3[3] = {0.5 - 0.38729833462074169, 0.5, 0.5 + 0.38729833462074169};
  const double w3[3] = {5.0 / 18.0, 4.0 / 9.0, 5.0 / 18.0};
  Jet<N> l2(R_NegInf), l3(R_NegInf);
  for (int i = 0; i < 2; ++i) {
    Jet<N> f = std::log(0.5) - egpd_cont_nll_jet<N>(y + x2[i], p, m);
    if (!R_finite(f.v)) return false;
    l2 = logadd(l2, f);
  }
  for (int i = 0; i < 3; ++i) {
    Jet<N> f = std::log(w3[i]) - egpd_cont_nll_jet<N>(y + x3[i], p, m);
    if (!R_finite(f.v)) return false;
    l3 = logadd(l3, f);
  }
  if (!big_count_agree(l3, l2)) return false;
  out = -l3;
  return true;
}
// ---------------------------------------------------------------------------
// Exact, boundary-aware cells for the power carrier G(u) = u^kappa (model 1, and
// the two components of model 2). Written once for any AD number type T: the
// value (Jet<0>), gradient and Hessian (Jet<NPAR>) and third/fourth derivatives
// (Tay4) are derivatives of the same expression.
//
// With S0 the baseline GPD survival, H = 1 - S0 and F(y) = P(Y < y) = H(y)^kappa,
//   P(Y = y) = F(y + 1) - F(y) = F(y + 1) (1 - exp(-kappa w)),
//   w = log(H(y + 1)/H(y)) = log1p(delta/H(y)), delta = S0(y) - S0(y + 1),
// and delta = S0(y) (1 - S0(y + 1)/S0(y)) is formed from the ratio of the two
// survivals directly: 1 + xi/(sigma + xi y) for the GPD, never from a difference
// of two rounded survivals or log-survivals. Every factor is then relatively
// accurate, in both tails, so no switch between survival and CDF differences is
// needed and no probability is ever floored: P(Y = y) = 0 only for y >= M, the
// endpoint M = -sigma/xi (xi < 0), where the NLL is +Inf. The top count y < M <=
// y + 1 has P(Y = y) = S(y) = 1 - F(y) exactly.
//
// Next to the endpoint the gap 1 + xi t/sigma is tiny and S0 = gap^a (a = -1/xi)
// has derivatives of order a gap^(a-1), a(a-1) gap^(a-2), .... Forming S0 as
// exp(a log gap) makes each derivative of S0 the difference of terms of order
// a^2 gap^(a-2): one ulp from a support switch the model-1 Hessian was 20 times
// its size off at a = 1 (where the true second derivative in gap is zero).
// There S0 and the survival ratio are therefore powers pow2(x, a) with exact
// binomial coefficients a(a-1)....
namespace m1k {

template<int N> Jet<N> pow2(const Jet<N>& x, const Jet<N>& a) {
  const double lx = std::log(x.v), f = std::pow(x.v, a.v);
  const double fx = a.v * f / x.v, fa = f * lx;
  const double fxx = a.v * (a.v - 1.0) * f / (x.v * x.v), fxa = f / x.v * (1.0 + a.v * lx);
  const double faa = f * lx * lx;
  Jet<N> c(f);
  for (int i = 0; i < N; ++i) {
    c.g[i] = fx * x.g[i] + fa * a.g[i];
    for (int j = 0; j < N; ++j)
      c.h[i][j] = fx * x.h[i][j] + fa * a.h[i][j] + fxx * x.g[i] * x.g[j] +
        fxa * (x.g[i] * a.g[j] + a.g[i] * x.g[j]) + faa * a.g[i] * a.g[j];
  }
  return c;
}
// A function of one AD number from its derivatives f[0..4] at the value.
template<int N> Jet<N> ad_unary(const Jet<N>& z, const double* f) {
  return unary(z, f[0], f[1], f[2]);
}
inline Tay4 ad_unary(const Tay4& z, const double* f) { return tay4_compose(z, f); }
// log1p(z)/z = sum (-1)^k z^k/(k + 1) and expm1(z)/z = sum z^k/(k + 1)! for
// |z| < 0.1, with their first four derivatives summed in double precision and
// composed once (omitted terms below 1e-21 in the fourth derivative)
template<class T> T log1p_over_z(const T& z) {
  if (std::abs(z.v) < 0.1) {
    double f[5] = {0, 0, 0, 0, 0};
    for (int k = 34; k >= 0; --k) {
      // the j-th derivative of z^k is k!/(k - j)! z^(k - j)
      double c = ((k % 2) ? -1.0 : 1.0) / (k + 1.0), fall = 1.0;
      for (int j = 0; j <= 4 && j <= k; ++j) {
        f[j] = f[j] * z.v + c * fall;
        fall *= (k - j);
      }
    }
    return ad_unary(z, f);
  }
  return jlog1p(z) / z;
}
template<class T> T expm1_over(const T& z) {
  if (std::abs(z.v) < 0.1) {
    double f[5] = {0, 0, 0, 0, 0};
    double inv_fact = 1.0;                      // 1/(k + 1)!, from k = 0 up
    double c[24];
    for (int k = 0; k < 24; ++k) { inv_fact /= (k + 1.0); c[k] = inv_fact; }
    for (int k = 23; k >= 0; --k) {
      double fall = 1.0;
      for (int j = 0; j <= 4 && j <= k; ++j) {
        f[j] = f[j] * z.v + c[k] * fall;
        fall *= (k - j);
      }
    }
    return ad_unary(z, f);
  }
  return jexpm1(z) / z;
}
// The baseline at one point t.
template<class T> struct Point {
  int kind = 0;      // 0: t = 0, 1: inside the support, 2: at or beyond the endpoint
  bool lin = false;  // endpoint regime with S0 representable: s0 and g are set
  T e, lh, s0, g;    // log S0, log H = log(1 - S0), S0, the gap 1 + xi t/sigma
};
// scale: sigma itself where the caller has it exactly (the R functions), otherwise
// NaN for exp(log sigma) (the predictors); it decides the support at the endpoint.
template<class T> Point<T> point(double t, const T& ls, const T& xi, double scale = R_NaN) {
  Point<T> P;
  if (t <= 0.0) { P.kind = 0; P.e = T(0.0); P.lh = T(R_NegInf); P.s0 = T(1.0); return P; }
  T isg = jexp(-ls);
  T z = xi * (t * isg);
  if (z.v < -0.5) {
    // the gap's value from the fused residual (its rounding decides the support);
    // its derivatives are those of 1 + xi t/sigma
    T g = 1.0 + z;
    if (std::isnan(scale)) scale = std::exp(ls.v);
    if (scale > 0 && std::isfinite(scale)) g.v = egpd_endpoint_gap(t, scale, xi.v);
    if (!(g.v > 0)) { P.kind = 2; P.e = T(R_NegInf); P.lh = T(0.0); P.s0 = T(0.0); return P; }
    P.kind = 1; P.g = g;
    T a = (-1.0) / xi;
    P.e = a * jlog(g);
    if (P.e.v > -700.0) {
      P.lin = true;
      P.s0 = pow2(g, a);
      P.lh = (P.s0.v < 0.5) ? jlog1p(-P.s0) : log1mexp(P.e);
    } else {
      P.lh = log1mexp(P.e);
    }
    return P;
  }
  // log S0 = -(t/sigma) log1p(z)/z: continuous through xi = 0
  P.kind = 1;
  T r = log1p_over_z(z);
  T u = (t * isg) * r;
  P.e = -u;
  P.lh = (u.v < 0.1) ? (std::log(t) - ls + jlog(r)) + jlog(expm1_over(-u)) : log1mexp(P.e);
  return P;
}
// log(1 - S0(y + 1)/S0(y)) for an interior cell (both points inside the support)
template<class T> T log1m_ratio(double y, const T& ls, const T& xi, const Point<T>& lo,
                                const Point<T>& hi) {
  T isg = jexp(-ls);
  T zy = xi * (y * isg);
  T g = (zy.v < -0.5) ? lo.g : 1.0 + zy;
  T v = xi * isg / g;                  // 1 + v = gap(y + 1)/gap(y)
  if (v.v < -0.5) {
    // the ratio (gap(y + 1)/gap(y))^a <= 2^-a; hi is in the endpoint regime
    T ratio = pow2(hi.g / g, (-1.0) / xi);
    return jlog1p(-ratio);
  }
  // D = log S0(y + 1) - log S0(y) = -log1p(v)/xi = -(1/(sigma g)) log1p(v)/v;
  // log(1 - exp(D)) = log(-D) + log(expm1(D)/D) keeps log sigma separate for |D| < .1
  T r = log1p_over_z(v);
  T D = -(isg / g) * r;
  if (std::abs(D.v) >= 0.1) return log1mexp(D);
  return (-ls) - jlog(g) + jlog(r) + jlog(expm1_over(D));
}
// kappa log H at a point (log F); -kappa S0 (1 + S0/2 + ...) for S0 < e^-36
template<class T> T power_logcdf(const Point<T>& P, const T& k, const T& lk) {
  if (P.kind == 2) return T(0.0);
  if (P.kind == 0) return T(R_NegInf);
  if (!P.lin && P.e.v < -36.0) return -jexp(lk + P.e);
  return k * P.lh;
}
// log S = log(1 - H^kappa) at a point inside the support. With x = kappa log H,
// S = -x expm1(x)/x, so for |x| < 0.1
//   log S = log kappa + log(-log H) + log(expm1(x)/x),
//   log(-log H) = log S0 + log(log1p(-S0)/(-S0))   (S0 < 0.1),
// which is exact (no threshold approximation) and keeps log kappa and log S0 as
// separate terms: composing log1mexp at a tiny x instead made every mixed
// kappa derivative the difference of terms of order 1/S0^k (third derivatives
// were 1e15 off at the top count one ulp below the endpoint).
template<class T> T power_logsf(const Point<T>& P, const T& k, const T& lk) {
  if (P.kind == 0) return T(0.0);
  T x = k * P.lh;
  if (std::abs(x.v) >= 0.1) return log1mexp(x);
  T lmlh;                              // log(-log H)
  if (P.lin && P.s0.v < 0.1) lmlh = P.e + jlog(log1p_over_z(-P.s0));
  else if (!P.lin && P.e.v < -2.302585092994046) lmlh = P.e + jlog(log1p_over_z(-jexp(P.e)));
  else lmlh = jlog(-P.lh);
  return lk + lmlh + jlog(expm1_over(x));
}
// log(log1p(exp(q)))
template<class T> T log_log1pexp(const T& q) {
  if (q.v > 0.0) return jlog(q + jlog1p(jexp(-q)));
  return q + jlog(log1p_over_z(jexp(q)));
}
// log(1 - exp(-exp(lx)))
template<class T> T log1mexp_negexp(const T& lx) {
  if (lx.v > 6.5) return T(0.0);       // exp(-exp(6.5)) < 1e-288
  T x = jexp(lx);
  if (x.v < 0.1) return lx + jlog(expm1_over(-x));
  return log1mexp(-x);
}
// All a cell needs from the baseline, shared by the components of a mixture.
template<class T> struct Cell {
  int kind;          // 0: impossible (y >= M), 1: top count (y < M <= y + 1),
                     // 2: zero count below the top, 3: interior count
  Point<T> lo, hi;
  T lq;              // log(delta/H(y)) for an interior count
};
template<class T> Cell<T> cell_base(double y, const T& ls, const T& xi, double scale = R_NaN) {
  Cell<T> C;
  C.lo = point(y, ls, xi, scale);
  if (C.lo.kind == 2) { C.kind = 0; return C; }
  C.hi = point(y + 1.0, ls, xi, scale);
  if (C.hi.kind == 2) { C.kind = 1; return C; }
  if (C.lo.kind == 0) { C.kind = 2; return C; }
  C.kind = 3;
  C.lq = C.lo.e + log1m_ratio(y, ls, xi, C.lo, C.hi) - C.lo.lh;
  return C;
}
// log P(Y = y) for G(u) = u^kappa
template<class T> T cell_logp(const Cell<T>& C, const T& lk) {
  if (C.kind == 0) return T(R_NegInf);
  T k = jexp(lk);
  if (C.kind == 1) return power_logsf(C.lo, k, lk);
  T c1 = power_logcdf(C.hi, k, lk);
  if (C.kind == 2) return c1;
  return c1 + log1mexp_negexp(lk + log_log1pexp(C.lq));
}
// log P(Y = y) for the two-power mixture G(u) = p u^k1 + q u^k2 (model 2), with
// lk1 = log k1, lk2 = log k2, dk = k2 - k1, lp = log p, lq = log q. The two
// component log-probabilities share a term that can be huge (log w ~ log S0(y),
// as low as -1e15 far in the tail): it is factored out before the log-sum-exp,
// which otherwise loses ~|log w| eps in the weights and carrier scores.
template<class T> T cell_logp_mix(const Cell<T>& C, const T& lk1, const T& lk2, const T& dk,
                                  const T& lp, const T& lq) {
  if (C.kind == 0) return T(R_NegInf);
  T k1 = jexp(lk1), k2 = jexp(lk2);
  if (C.kind == 1) {
    // log S_i = log(-log H) + r_i at the top count
    const Point<T>& P = C.lo;
    if (P.kind == 0) return T(0.0);    // 0 < M <= 1: all the mass is at zero
    T lmlh;
    if (P.lin && P.s0.v < 0.1) lmlh = P.e + jlog(log1p_over_z(-P.s0));
    else if (!P.lin && P.e.v < -2.302585092994046) lmlh = P.e + jlog(log1p_over_z(-jexp(P.e)));
    else lmlh = jlog(-P.lh);
    T x1 = k1 * P.lh, x2 = k2 * P.lh;
    T r1 = std::abs(x1.v) < 0.1 ? lk1 + jlog(expm1_over(x1)) : log1mexp(x1) - lmlh;
    T r2 = std::abs(x2.v) < 0.1 ? lk2 + jlog(expm1_over(x2)) : log1mexp(x2) - lmlh;
    return lmlh + logadd(lp + r1, lq + r2);
  }
  // kappa log H(y + 1) of each component: the second is the first plus D
  const Point<T>& H = C.hi;
  T c1 = power_logcdf(H, k1, lk1);
  T D = (!H.lin && H.e.v < -36.0) ? -(dk * jexp(H.e)) : dk * H.lh;
  if (C.kind == 2) return c1 + logadd(lp, lq + D);
  // log(1 - exp(-k w)) = log w + r(k)
  T lw = log_log1pexp(C.lq);
  auto rel = [&](const T& lk) -> T {
    T lx = lk + lw;
    if (lx.v > 6.5) return -lw;
    T x = jexp(lx);
    if (x.v < 0.1) return lk + jlog(expm1_over(-x));
    return log1mexp(-x) - lw;
  };
  return lw + c1 + logadd(lp + rel(lk1), lq + D + rel(lk2));
}
// Model 1 cell NLL in the predictors (log sigma, xi, log kappa)
template<class T> T nll1(double y, const T& ls, const T& xi, const T& lk) {
  if (!(y >= 0.0) || !std::isfinite(y)) return T(R_PosInf);
  T lp = cell_logp(cell_base(y, ls, xi), lk);
  return -lp;
}
} // namespace m1k

// ---------------------------------------------------------------------------
// Continuous EGPD model 1 (G(u) = u^kappa), the same baseline as m1k: one templated
// NLL whose value (Jet<0>), gradient and Hessian (Jet<3>) and third and fourth
// derivatives (Tay4) are derivatives of one numerical expression (egpd1d0, egpd1d12,
// egpd1d34). With S0 the GPD survival and H = 1 - S0 at y > 0,
//   -log f(y) = log sigma - (1 + xi) log S0 - log kappa - (kappa - 1) log H,
// since the GPD density is S0/(sigma (1 + xi y/sigma)) and log(1 + xi y/sigma) =
// -xi log S0. m1k::point supplies log S0 and log H: continuous through xi = 0
// (log1p(z)/z), with log H kept separate from log(y/sigma) as y/sigma -> 0, the gap
// 1 + xi y/sigma next to the xi < 0 endpoint taken from the fused residual, and S0
// formed there as an exact-binomial power of the gap, so no derivative is the
// difference of large terms. These replace the generated closed forms (which
// cancelled near xi = 0, as y/sigma -> 0, in the far tail and next to the endpoint)
// and the predictor-scale stencils of d34.
//
// y = 0 is the lower end of the support: the density there is 1/sigma for kappa = 1
// and 0 or unbounded otherwise, as before. A y at or beyond the endpoint (y >= M =
// sigma/|xi|), a negative or non-finite y, or predictors the kernel cannot evaluate
// give NLL +Inf, never a finite penalty, and zero derivatives.
namespace c1k {
template<class T> T nll1(double y, const T& ls, const T& xi, const T& lk) {
  if (!(y >= 0.0) || !std::isfinite(y)) return T(R_PosInf);
  if (!std::isfinite(ls.v) || !std::isfinite(xi.v) || !std::isfinite(lk.v)) return T(R_PosInf);
  if (y == 0.0) return (lk.v == 0.0) ? ls : T(R_PosInf);
  m1k::Point<T> P = m1k::point(y, ls, xi);
  if (P.kind != 1) return T(R_PosInf);
  T f = ls - (1.0 + xi) * P.e - lk - jexpm1(lk) * P.lh;
  if (std::isnan(f.v)) return T(R_PosInf);
  return f;
}
} // namespace c1k

// ---------------------------------------------------------------------------
// Model 1 with the endpoint itself as a parameter (degpd_endpoint()). The baseline
// is S0(z) = (1 - z/M)^a with a = -1/xi and sigma = M/a, and the endpoint is held
// as M = B + d: B an integer (the largest count m, or m + 1) and d a gap
// coordinate carried exactly, so that M - t = (B - t) + d is exact for every count
// t next to the endpoint. Forming the gap from (sigma, xi), or from sigma = M/a,
// rounds it: one ulp of M is a relative change of 1/ulp in a gap of one ulp.
// The cell is then that of m1k (same Point, Cell and power-carrier formulas), with
// only the baseline and the survival ratio written in (M, a). Derivatives are in
// (d, log a, log kappa); dM/dd = 1.
namespace m1ep {
using m1k::Point;
// x^a as m1k::pow2, with the derivative coefficients a x^(a-1), a(a-1) x^(a-2)
// formed as powers: as quotients f/x, f/x^2 they underflow to 0/0 for a gap
// x below ~1e-154 (reached here, since the gap is carried exactly).
template<int N> Jet<N> pow2(const Jet<N>& x, const Jet<N>& a) {
  const double lx = std::log(x.v), f = std::pow(x.v, a.v);
  const double p1 = std::pow(x.v, a.v - 1.0);
  const double fx = a.v * p1, fa = f * lx;
  const double fxx = a.v * (a.v - 1.0) * std::pow(x.v, a.v - 2.0), fxa = p1 * (1.0 + a.v * lx);
  const double faa = f * lx * lx;
  Jet<N> c(f);
  for (int i = 0; i < N; ++i) {
    c.g[i] = fx * x.g[i] + fa * a.g[i];
    for (int j = 0; j < N; ++j)
      c.h[i][j] = fx * x.h[i][j] + fa * a.h[i][j] + fxx * x.g[i] * x.g[j] +
        fxa * (x.g[i] * a.g[j] + a.g[i] * x.g[j]) + faa * a.g[i] * a.g[j];
  }
  return c;
}
// the baseline at t >= 0; lM = log M, la = log a, a = exp(la)
template<int N> Point<Jet<N>> point(double t, double B, const Jet<N>& d, const Jet<N>& lM,
                                    const Jet<N>& a, const Jet<N>& la) {
  typedef Jet<N> T;
  Point<T> P;
  if (t <= 0.0) { P.kind = 0; P.e = T(0.0); P.lh = T(R_NegInf); P.s0 = T(1.0); return P; }
  T q = (B - t) + d;                          // M - t, exact next to the endpoint
  if (!(q.v > 0.0)) { P.kind = 2; P.e = T(R_NegInf); P.lh = T(0.0); P.s0 = T(0.0); return P; }
  P.kind = 1;
  T iM = jexp(-lM);
  T w = t * iM;                               // t/M
  if (w.v > 0.5) {
    // endpoint regime: S0 = (q/M)^a as an exact power, log S0 kept separately
    T g = q * iM;
    P.g = g;
    P.e = a * (jlog(q) - lM);
    if (P.e.v > -700.0) {
      P.lin = true;
      P.s0 = pow2(g, a);
      P.lh = (P.s0.v < 0.5) ? jlog1p(-P.s0) : log1mexp(P.e);
    } else {
      P.lh = log1mexp(P.e);
    }
    return P;
  }
  // log S0 = a log1p(-w) = -a w r, r = log1p(-w)/(-w); continuous as a -> Inf
  // with M/a fixed (the exponential limit)
  T r = m1k::log1p_over_z(-w);
  T u = a * w * r;
  P.e = -u;
  P.lh = (u.v < 0.1) ? (la + std::log(t) - lM + jlog(r)) + jlog(m1k::expm1_over(-u))
                     : log1mexp(P.e);
  return P;
}
// log(1 - S0(y + 1)/S0(y)) for an interior cell, S0(y + 1)/S0(y) = (1 - 1/(M - y))^a
template<int N> Jet<N> log1m_ratio(double y, double B, const Jet<N>& d, const Jet<N>& a,
                                   const Jet<N>& la) {
  typedef Jet<N> T;
  T qlo = (B - y) + d;
  if (qlo.v < 2.0) {
    T qhi = (B - y - 1.0) + d;
    return jlog1p(-pow2(qhi / qlo, a));
  }
  T v = (-1.0) / qlo;
  T r = m1k::log1p_over_z(v);
  T D = a * v * r;                            // a log1p(-1/(M - y))
  if (std::abs(D.v) >= 0.1) return log1mexp(D);
  return la - jlog(qlo) + jlog(r) + jlog(m1k::expm1_over(D));
}
template<int N> m1k::Cell<Jet<N>> cell_base(double y, double B, const Jet<N>& d, const Jet<N>& lM,
                                            const Jet<N>& a, const Jet<N>& la) {
  m1k::Cell<Jet<N>> C;
  C.lo = point(y, B, d, lM, a, la);
  if (C.lo.kind == 2) { C.kind = 0; return C; }
  C.hi = point(y + 1.0, B, d, lM, a, la);
  if (C.hi.kind == 2) { C.kind = 1; return C; }
  if (C.lo.kind == 0) { C.kind = 2; return C; }
  C.kind = 3;
  C.lq = C.lo.e + log1m_ratio(y, B, d, a, la) - C.lo.lh;
  return C;
}
// cell NLL; +Inf for an impossible count (y >= M)
template<int N> Jet<N> nll(double y, double B, double d, double la, double lk) {
  Jet<N> dv = variable<N>(d, 0), lav = variable<N>(la, 1), lkv = variable<N>(lk, 2);
  Jet<N> lM = jlog(B + dv), a = jexp(lav);
  m1k::Cell<Jet<N>> C = cell_base(y, B, dv, lM, a, lav);
  if (C.kind == 0) return Jet<N>(R_PosInf);
  return -m1k::cell_logp(C, lkv);
}
} // namespace m1ep

// Survival S = 1 - G(1 - S0) of carriers 3 (G4) and 4 (G4^(kappa/2)) at a point
// next to the endpoint (P.lin, S0 < 1/2), both itself (sf) and its log (lsf):
//   S4 = S0 (1 - r),  r = (S0^delta - 1)/delta,  S = 1 - (1 - S4)^(kappa/2),
//   log S4 = log S0 + log1p(-r),
//   log S = log(kappa/2) + log S4 + log(log1p(-S4)/(-S4)) + log(expm1(x)/x),
//   x = (kappa/2) log1p(-S4).
// S0 = gap^a and S0^delta are exact powers, and log S0 = a log(gap) stays a
// separate term: exponentiating it (or taking the log of S) makes the derivatives
// differences of terms of order 1/gap^2 (O(1) errors one ulp from a switch).
// Returns false (leaving the log-domain path in charge) where S4 >= 1/2.
template<int N>
bool carrier34_sf(int m, const m1k::Point<Jet<N>>& P, const Jet<N>* p, Jet<N>& sf,
                  Jet<N>& lsf) {
  Jet<N> delta = jexp(p[2]);
  Jet<N> z = delta * P.e;
  Jet<N> r = std::abs(z.v) < 0.1 ? P.e * m1k::expm1_over(z)
                                 : (m1k::pow2(P.s0, delta) - 1.0) / delta;
  Jet<N> s4 = P.s0 * (1.0 - r);
  if (!(s4.v < 0.5)) return false;
  Jet<N> ls4 = P.e + jlog1p(-r);
  if (m == 3) { sf = s4; lsf = ls4; return true; }
  Jet<N> x = (0.5 * jexp(p[3])) * jlog1p(-s4);
  if (std::abs(x.v) < 0.1) {
    Jet<N> q = m1k::expm1_over(x);
    sf = (-x) * q;
    lsf = (p[3] - std::log(2.0)) + ls4 + jlog(m1k::log1p_over_z(-s4)) + jlog(q);
  } else {
    sf = -jexpm1(x);
    lsf = jlog(sf);
  }
  return true;
}
// log P(Y = y) for a cell whose rounded survival (or CDF) logs coincide: the cell
// is then far narrower than the scale of the density, and 3-point Gauss-Legendre
// on the continuous density over [y, y + 1] is exact to rounding. Used instead of
// a probability floor.
template<int N>
Jet<N> narrow_cell_logp(double y, const Jet<N>* p, int m) {
  const double x3[3] = {0.5 - 0.38729833462074169, 0.5, 0.5 + 0.38729833462074169};
  const double w3[3] = {5.0 / 18.0, 4.0 / 9.0, 5.0 / 18.0};
  Jet<N> l3(R_NegInf);
  for (int i = 0; i < 3; ++i)
    l3 = logadd(l3, std::log(w3[i]) - egpd_cont_nll_jet<N>(y + x3[i], p, m));
  return l3;
}
// Cell NLL. A count with no probability (y < 0, or y >= M = -sigma/xi for xi < 0)
// has NLL +Inf, never a finite penalty. Predictors that cannot be evaluated (non-
// finite, or kappa overflowing) give NaN, which the evaluators below report as the
// finite penalty 1e20, as before; both with zero derivatives.
template<int N>
Jet<N> cell(double y, const arma::rowvec& eta, int m) {
  if (y < 0.0 || !std::isfinite(y)) return Jet<N>(R_PosInf);
  if (!eta.is_finite()) return Jet<N>(R_NaN);
  Jet<N> p[NPAR];
  for (unsigned i = 0; i < eta.n_elem; ++i) p[i] = variable<N>(eta[i], i);
  if (m <= 2 && y + 1.0 > y) {
    // power carriers: the exact cell kernel (model 2 is a mixture of two powers
    // with kappa2 = kappa1 + exp(p[3]) sharing the baseline cell)
    m1k::Cell<Jet<N>> C = m1k::cell_base(y, p[0], p[1]);
    if (C.kind == 0) return Jet<N>(R_PosInf);
    if (m == 1) return -m1k::cell_logp(C, p[2]);
    Jet<N> lp, lq;
    if (p[4].v >= 0.0) {
      lp = -jlog1p(jexp(-p[4])); lq = lp - p[4];
    } else {
      lq = -jlog1p(jexp(p[4])); lp = lq + p[4];
    }
    return -m1k::cell_logp_mix(C, p[2], logadd(p[2], p[3]), jexp(p[3]), lp, lq);
  }
  GpdPoint<N> lo = gpd_point(y, p[0], p[1]);
  if (lo.e.v == R_NegInf) return Jet<N>(R_PosInf);   // y >= M: impossible
  if (y >= BIG_COUNT) {
    Jet<N> big;
    if (big_count_cell<N>(y, p, m, big)) return big;
  }
  GpdPoint<N> hi = gpd_point(y+1.0, p[0], p[1]);
  if ((m == 3 || m == 4) && hi.e.v == R_NegInf) {
    // top count: log S(y), from S(y) itself next to the endpoint (for the same
    // reason as below; carrier 4's log-domain power lost O(1) in its Hessian)
    m1k::Point<Jet<N>> PL = m1k::point(y, p[0], p[1]);
    Jet<N> slo, sl;
    if (PL.lin && PL.s0.v < 0.5 && carrier34_sf(m, PL, p, slo, sl)) return -sl;
  }
  if ((m == 3 || m == 4) && hi.e.v != R_NegInf && y + 1.0 > y) {
    // Next to the endpoint S(y + 1) ~ c S0(y + 1) has log-derivatives of order
    // 1/gap: differencing log-survivals then cancels in every derivative (one ulp
    // from a support switch the Hessian was O(1) off). There P(Y = y) =
    // S(y) (1 - S(y + 1)/S(y)) is formed with S(y + 1) itself, from S0 = gap^a.
    m1k::Point<Jet<N>> PU = m1k::point(y + 1.0, p[0], p[1]);
    Jet<N> shi, lshi;
    if (PU.lin && PU.s0.v < 0.5 && carrier34_sf(m, PU, p, shi, lshi)) {
      m1k::Point<Jet<N>> PL = m1k::point(y, p[0], p[1]);
      Jet<N> slo, sl;
      Jet<N> rr;
      if (PL.lin && PL.s0.v < 0.5 && carrier34_sf(m, PL, p, slo, sl)) {
        rr = shi / slo;
      } else {
        sl = carrier_logsf(m, lo, p);
        rr = shi * jexp(-sl);
      }
      if (rr.v < 0.5) return -(sl + jlog1p(-rr));
    }
  }
  if (m <= 4) {
    Jet<N> sl = carrier_logsf(m, lo, p);
    // Upper tail (F(y) > 1/2): difference survival probabilities.
    if (sl.v < -0.6931471805599453) {
      Jet<N> sh = carrier_logsf(m, hi, p);
      if (sh.v < sl.v) return -logdiff(sl, sh);
      return -narrow_cell_logp<N>(y, p, m);
    }
    // Lower tail / bulk (F(y) <= 1/2): evaluate log-CDF directly so small F(y+1)
    // never underflows exp(logF) in log(1 - F(y+1)).
    Jet<N> fl = carrier_logcdf(m, lo, p), fh = carrier_logcdf(m, hi, p);
    if (fl.v == R_NegInf) return -fh;
    if (fl.v < fh.v) return -logdiff(fh, fl);
    return -narrow_cell_logp<N>(y, p, m);
  }
  if (!R_finite(std::exp(p[2].v))) return Jet<N>(R_NaN);   // kappa overflows
  if (lo.e.v == 0.0 && hi.e.v == R_NegInf) return Jet<N>(0.0);
  // log(S0(y) - S0(y + 1)) - log S0(y), from the survival ratio of the cell rather
  // than the difference of the two rounded log-survivals (which could coincide)
  Jet<N> log_width;
  if (hi.e.v == R_NegInf) {
    log_width = Jet<N>(0.0);
  } else if (y == 0.0) {
    log_width = hi.lh;
  } else {
    m1k::Point<Jet<N>> L = m1k::point(y, p[0], p[1]), U = m1k::point(y + 1.0, p[0], p[1]);
    log_width = (y + 1.0 > y && U.kind == 1) ? m1k::log1m_ratio(y, p[0], p[1], L, U)
                                             : log1mexp(hi.e - lo.e);
  }
  m1k::Point<Jet<N>> PL = m1k::point(y, p[0], p[1]), PU = m1k::point(y + 1.0, p[0], p[1]);
  Jet<N> slo = PL.lin ? PL.s0 : jexp(lo.e);
  Jet<N> shi = hi.e.v == R_NegInf ? Jet<N>(0.0) : (PU.lin ? PU.s0 : jexp(hi.e));
  CarrierDensity<N> density(m, slo, shi, hi.e.v == R_NegInf, p[2], log_width);
  if (!R_finite(density.head.v)) return Jet<N>(R_NaN);
  double s0 = density.s0.v;
  double w = density.w.v;
  double rate = (m == 5)
    ? (0.5 * density.k.v)
    : ((density.k.v - 1.0) * (15.0 / 16.0) * (15.0 / 16.0) * density.inv_omc2s0.v);
  double t_upper = 1.0;
  if (rate > 100.0 && w > 0.0) {
    t_upper = std::min(t_upper, 10.0 / (w * std::sqrt(rate)));
    if (s0 > 0.0) t_upper = std::min(t_upper, 50.0 / (rate * s0 * w));
  }
  if (!(t_upper > 0.0)) return Jet<N>(R_NaN);
  return -(lo.e + log_width + density.head + log_carrier_integral<N>(density, 0.0, t_upper));
}
arma::mat predictors(const Rcpp::List& pars, const std::vector<arma::mat>& X,
                     const arma::uvec& dupid, int dcate, const Rcpp::List& offsets) {
  arma::mat eta;
  for (unsigned i = 0; i < X.size(); ++i) {
    arma::vec v = X[i] * Rcpp::as<arma::vec>(pars[i]);
    if (dcate == 1) v = v.elem(dupid);
    arma::vec off = Rcpp::as<arma::vec>(offsets[i]);
    if (off.n_elem) v += off;
    if (!i) eta.set_size(v.n_elem, X.size());
    eta.col(i) = v;
  }
  return eta;
}
}

// Shared, non-exported entry points keep the Rcpp interface unchanged.
// With value_only = true only the NLL column is computed (value-only Jets), so
// d0 does not pay for gradients and Hessians that it would discard. A row with
// no probability has NLL +Inf (so the sample's is +Inf), not a finite penalty;
// the fitting code treats a non-finite objective as infeasible. Predictors the
// kernel cannot evaluate keep the penalty 1e20.
arma::mat degpd_identity_eval(const Rcpp::List& pars, const std::vector<arma::mat>& X,
                             const arma::vec& y, const arma::uvec& dupid, int dcate,
                             const Rcpp::List& offsets, int m, bool value_only) {
  arma::mat eta = predictors(pars, X, dupid, dcate, offsets);
  int n = X.size();
  arma::mat out(y.n_elem, value_only ? 1 : 1+n+n*(n+1)/2, arma::fill::zeros);
  for (unsigned r = 0; r < y.n_elem; ++r) {
    if (value_only) {
      double v = cell<0>(y[r], eta.row(r), m).v;
      out(r, 0) = std::isnan(v) ? 1e20 : v;
      continue;
    }
    Jet<NPAR> z = cell<NPAR>(y[r], eta.row(r), m);
    if (!R_finite(z.v) || z.v >= 1e19) {
      // no probability (+Inf), one below exp(-1e19), or predictors the kernel
      // cannot evaluate (NaN: the finite penalty 1e20): no usable derivatives
      out(r, 0) = std::isnan(z.v) ? 1e20 : z.v;
      continue;
    }
    out(r, 0) = z.v;
    for (int i = 0; i < n; ++i) out(r, i+1) = z.g[i];
    int c = n+1;
    for (int i = 0; i < n; ++i) for (int j = i; j < n; ++j) out(r, c++) = z.h[i][j];
  }
  return out;
}

// Log-link (and bounded-shape) DEGPD evaluator for models 1..6.
// Maps lxi -> xi = exp(lxi_eff) into the stabilized identity Jet evaluator and
// applies the exact log-link chain rule, preserving full precision as xi -> 0+.
arma::mat degpd_loglink_eval(const Rcpp::List& pars, const std::vector<arma::mat>& X,
                             const arma::vec& y, const arma::uvec& dupid, int dcate,
                             const Rcpp::List& offsets, int m, double xi_max,
                             bool apply_bounded_chain, bool value_only) {
  arma::mat eta = predictors(pars, X, dupid, dcate, offsets);
  int n = X.size();
  arma::mat out(y.n_elem, value_only ? 1 : 1 + n + n * (n + 1) / 2, arma::fill::zeros);
  for (unsigned r = 0; r < y.n_elem; ++r) {
    arma::rowvec row = eta.row(r);
    if (!row.is_finite()) {
      out(r, 0) = 1e20;
      continue;
    }
    double lxi_eff = row[1], mp_xi = 1.0, mpp_xi = 0.0;
    if (R_finite(xi_max)) {
      double log_xm = std::log(xi_max);
      double t = std::exp(row[1] - log_xm);
      if (t > 700.0) {
        lxi_eff = log_xm;
        mp_xi = 0.0;
        mpp_xi = 0.0;
      } else if (t < 1e-4) {
        lxi_eff = row[1] + std::log1p(t * (-0.5 + t * (1.0 / 6.0 - t / 24.0)));
        mp_xi = 1.0 - 0.5 * t + t * t / 12.0;
        mpp_xi = mp_xi * (1.0 - t - mp_xi);
      } else {
        double em = std::exp(-t);
        double omem = -std::expm1(-t);
        lxi_eff = log_xm + std::log(omem);
        mp_xi = (t * em) / omem;
        mpp_xi = mp_xi * (1.0 - t - mp_xi);
      }
    }
    double xi = std::exp(lxi_eff);
    if (!R_finite(xi)) {
      out(r, 0) = 1e20;
      continue;
    }
    row[1] = xi;
    if (value_only) {
      double v = cell<0>(y[r], row, m).v;
      out(r, 0) = std::isnan(v) ? 1e20 : v;
      continue;
    }
    Jet<NPAR> z = cell<NPAR>(y[r], row, m);
    if (!R_finite(z.v) || z.v >= 1e19) {
      // no probability (+Inf), one below exp(-1e19), or predictors the kernel
      // cannot evaluate (NaN: the finite penalty 1e20): no usable derivatives
      out(r, 0) = std::isnan(z.v) ? 1e20 : z.v;
      continue;
    }
    double g[NPAR], H[NPAR][NPAR];
    for (int i = 0; i < n; ++i)
      g[i] = (i == 1) ? xi * z.g[1] : z.g[i];
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < n; ++j) {
        if (i == 1 && j == 1) H[1][1] = xi * xi * z.h[1][1] + xi * z.g[1];
        else if (i == 1) H[1][j] = xi * z.h[1][j];
        else if (j == 1) H[i][1] = xi * z.h[i][1];
        else H[i][j] = z.h[i][j];
      }
    }
    if (apply_bounded_chain && (mp_xi != 1.0 || mpp_xi != 0.0)) {
      double g1 = g[1], h11 = H[1][1];
      g[1] = g1 * mp_xi;
      for (int k = 0; k < n; ++k) {
        if (k != 1) {
          H[1][k] *= mp_xi;
          H[k][1] *= mp_xi;
        }
      }
      H[1][1] = h11 * mp_xi * mp_xi + g1 * mpp_xi;
    }
    out(r, 0) = z.v;
    for (int i = 0; i < n; ++i) out(r, i + 1) = g[i];
    int c = n + 1;
    for (int i = 0; i < n; ++i)
      for (int j = i; j < n; ++j)
        out(r, c++) = H[i][j];
  }
  return out;
}

// Log-link ZIDEGPD evaluator for models 1..6.
// Combines the stabilized DEGPD log-PMF Jet with logit(pi) in log-sum-exp space.
// Preserves zidegpd4's parameter order (lsigma, lxi, lkappa, ldelta, logitpi).
arma::mat zidegpd_loglink_eval(const Rcpp::List& pars, const std::vector<arma::mat>& X,
                               const arma::vec& y, const arma::uvec& dupid, int dcate,
                               const Rcpp::List& offsets, int m, bool value_only) {
  arma::mat eta = predictors(pars, X, dupid, dcate, offsets);
  int n = X.size(), d = n - 1;
  arma::mat out(y.n_elem, value_only ? 1 : 1 + n + n * (n + 1) / 2, arma::fill::zeros);
  for (unsigned r = 0; r < y.n_elem; ++r) {
    arma::rowvec row = eta.row(r);
    if (y[r] < 0.0 || !std::isfinite(y[r]) || !row.is_finite()) {
      out(r, 0) = 1e20;
      continue;
    }
    double xi = std::exp(row[1]);
    if (!R_finite(xi)) {
      out(r, 0) = 1e20;
      continue;
    }
    arma::rowvec eta_id(d);
    eta_id[0] = row[0];
    eta_id[1] = xi;
    if (m == 4) {
      // zidegpd4 has X3 = lkappa, X4 = ldelta; carrier 4 expects (ldelta, lkappa).
      eta_id[2] = row[3];
      eta_id[3] = row[2];
    } else {
      for (int k = 2; k < d; ++k) eta_id[k] = row[k];
    }
    Jet<NPAR> z;
    double L;
    if (value_only) {
      L = cell<0>(y[r], eta_id, m).v;
    } else {
      z = cell<NPAR>(y[r], eta_id, m);
      L = z.v;
    }
    // A zero count with P(0) below exp(-1e19) (e.g. kappa = 1e20) still has the
    // zero-inflation mass pi: the cell sentinel only stands for that underflow,
    // so the row is -log(pi) rather than rejected (it was 1e20 at any pi).
    bool p0_under = y[r] == 0.0 && !std::isnan(L) && L >= 1e19;
    if (!p0_under && (L >= 1e19 || !R_finite(L))) {
      out(r, 0) = 1e20;
      continue;
    }
    double lp_eta = row[d], lpi, lompi;
    if (lp_eta >= 0.0) {
      lpi = -std::log1p(std::exp(-lp_eta));
      lompi = -lp_eta + lpi;
    } else {
      lompi = -std::log1p(std::exp(lp_eta));
      lpi = lp_eta + lompi;
    }
    if (p0_under) {
      // P(0) = 0 in double: weights w1 = 1, w2 = 0, so only the logit of pi moves.
      out(r, 0) = -lpi;
      if (!value_only) {
        out(r, d + 1) = -std::exp(lompi);
        int c = n + 1;
        for (int i = 0; i < n; ++i)
          for (int j = i; j < n; ++j)
            out(r, c++) = (i == d && j == d) ? std::exp(lpi + lompi) : 0.0;
      }
      continue;
    }
    // y = 0: log(pi + (1 - pi) P(0)). A log-sum-exp (with log1p) is accurate
    // while the probability is below 1/2; above it, evaluate the complement
    // log(1 - (1 - pi)(1 - P(0))) so that a tiny NLL keeps full relative
    // accuracy. Either way the NLL is never negative. When P(0) is within
    // rounding of 1 the cell NLL L = -log P(0) can come out as -1e-16 (mixture
    // log-sum-exp, quadrature); P(0) <= 1, so treat that as 1 - P(0) = 0.
    double lse = std::max(lpi, lompi - L) +
      std::log1p(std::exp(-std::abs(lpi - (lompi - L))));
    if (lse > -0.6931471805599453) {
      double log_1mP0 = L > 0.0 ? log1mexp_d(-L) : R_NegInf;
      lse = log1mexp_d(lompi + log_1mP0);
    }
    double nll0 = -lse;
    if (value_only) {
      out(r, 0) = (y[r] > 0.0) ? (-lompi + L) : nll0;
      continue;
    }
    int perm[NPAR] = {0, 1, 2, 3, 4};
    if (m == 4) { perm[2] = 3; perm[3] = 2; }
    double g[NPAR], H[NPAR][NPAR];
    for (int i = 0; i < d; ++i) {
      int pi = perm[i];
      g[i] = (i == 1) ? xi * z.g[1] : z.g[pi];
    }
    for (int i = 0; i < d; ++i) {
      int pi = perm[i];
      for (int j = 0; j < d; ++j) {
        int pj = perm[j];
        if (i == 1 && j == 1) H[1][1] = xi * xi * z.h[1][1] + xi * z.g[1];
        else if (i == 1) H[1][j] = xi * z.h[1][pj];
        else if (j == 1) H[i][1] = xi * z.h[pi][1];
        else H[i][j] = z.h[pi][pj];
      }
    }
    double pi_val = std::exp(lpi), ompi_val = std::exp(lompi);
    double pi_ompi = std::exp(lpi + lompi);
    double nll_r, gf[6], Hf[6][6];
    if (y[r] > 0.0) {
      nll_r = -lompi + L;
      for (int i = 0; i < d; ++i) {
        gf[i] = g[i];
        for (int j = i; j < d; ++j) Hf[i][j] = H[i][j];
        Hf[i][d] = 0.0;
      }
      gf[d] = pi_val;
      Hf[d][d] = pi_ompi;
    } else {
      nll_r = nll0;
      double diff = lpi - (lompi - L);
      double w1, w2;
      if (diff >= 0.0) {
        double e = std::exp(-diff);
        w1 = 1.0 / (1.0 + e);
        w2 = e * w1;
      } else {
        double e = std::exp(diff);
        w2 = 1.0 / (1.0 + e);
        w1 = e * w2;
      }
      double w12 = w1 * w2;
      for (int i = 0; i < d; ++i) {
        gf[i] = w2 * g[i];
        for (int j = i; j < d; ++j)
          Hf[i][j] = w2 * H[i][j] - w12 * g[i] * g[j];
        Hf[i][d] = -w12 * g[i];
      }
      double g_eta = pi_val * w2 - ompi_val * w1;
      gf[d] = g_eta;
      Hf[d][d] = g_eta * (w2 - pi_val);
    }
    out(r, 0) = nll_r;
    for (int i = 0; i < n; ++i) out(r, i + 1) = gf[i];
    int c = n + 1;
    for (int i = 0; i < n; ++i)
      for (int j = i; j < n; ++j)
        out(r, c++) = Hf[i][j];
  }
  return out;
}

// [[Rcpp::export]]
double degpd1id0(const Rcpp::List& pars, const arma::mat& X1, const arma::mat& X2,
                 const arma::mat& X3, arma::vec yvec, const arma::uvec& dupid,
                 int dcate, const Rcpp::List& offsets, double xi_max) {
  return arma::accu(degpd_identity_eval(pars, {X1, X2, X3}, yvec, dupid, dcate, offsets, 1, true).col(0));
}

// [[Rcpp::export]]
arma::mat degpd1id12(const Rcpp::List& pars, arma::mat X1, arma::mat X2, arma::mat X3,
                    arma::vec yvec, const arma::uvec dupid, int dcate,
                    const Rcpp::List& offsets, double xi_max) {
  return degpd_identity_eval(pars, {X1, X2, X3}, yvec, dupid, dcate, offsets, 1, false).cols(1, 9);
}

// Model-1 third and fourth derivatives of the cell NLL by fourth-order AD (Tay4) of
// m1k::nll1, in the predictors (log sigma, xi) [identity link] or (log sigma, log xi)
// [log link, with the xi_max cap xi = xi_max (1 - exp(-exp(eta)/xi_max)) when
// finite], and log kappa. Columns: the 10 third derivatives, then the 15 fourth,
// in graded lexicographic order. Rows with no probability are zero.
arma::mat degpd1_d34_eval(const Rcpp::List& pars, const std::vector<arma::mat>& X,
                          const arma::vec& y, const arma::uvec& dupid, int dcate,
                          const Rcpp::List& offsets, bool log_link, double xi_max) {
  arma::mat eta = predictors(pars, X, dupid, dcate, offsets);
  arma::mat out(y.n_elem, 25, arma::fill::zeros);
  static const double fact[5] = {1, 1, 2, 6, 24};
  const Tay4Index& I = tay4_index();
  for (unsigned r = 0; r < y.n_elem; ++r) {
    if (!eta.row(r).is_finite()) continue;
    Tay4 ls = tay4_variable(eta(r, 0), 0), e1 = tay4_variable(eta(r, 1), 1);
    Tay4 lk = tay4_variable(eta(r, 2), 2);
    Tay4 xi = e1;
    if (log_link) {
      if (R_finite(xi_max)) xi = xi_max * (-jexpm1(-(jexp(e1) / xi_max)));
      else xi = jexp(e1);
    }
    Tay4 f = m1k::nll1(y[r], ls, xi, lk);
    if (!R_finite(f.v)) continue;
    for (int k = I.first[3]; k < 34; ++k)
      out(r, k - I.first[3]) = f.c[k] * fact[I.e[k][0]] * fact[I.e[k][1]] * fact[I.e[k][2]];
  }
  return out;
}

// log P(Y = y) for model 1 (ddiscegpd type 1), elementwise over recycled-equal
// vectors: the same exact cell kernel as the fitting code, with sigma used as
// given. y must be a nonnegative integer and sigma, kappa > 0, xi finite.
// [[Rcpp::export]]
Rcpp::NumericVector degpd1_logpmf_cpp(const Rcpp::NumericVector& y,
                                      const Rcpp::NumericVector& sigma,
                                      const Rcpp::NumericVector& xi,
                                      const Rcpp::NumericVector& kappa) {
  const R_xlen_t n = y.size();
  Rcpp::NumericVector out(n);
  for (R_xlen_t i = 0; i < n; ++i) {
    const double yi = y[i];
    if (!(yi >= 0.0) || !std::isfinite(yi) || !(yi + 1.0 > yi)) { out[i] = R_NaN; continue; }
    Jet<0> ls(std::log(sigma[i])), x(xi[i]), lk(std::log(kappa[i]));
    out[i] = m1k::cell_logp(m1k::cell_base(yi, ls, x, sigma[i]), lk).v;
  }
  return out;
}

// Model 1 cell NLLs with the endpoint as a parameter (degpd_endpoint()): M = B + d
// with B an integer and the gap coordinate d exact, a = exp(la) = -1/xi,
// kappa = exp(lk), sigma = M/a. Columns: the NLL, and with deriv > 0 its gradient
// in (d, la, lk) and the Hessian upper triangle by row (dd, d-la, d-lk, la-la,
// la-lk, lk-lk). An impossible count (y >= M) has NLL +Inf and zero derivatives;
// invalid input gives NaN. B and d are scalars (a common endpoint) or have one
// element per row (a per-row endpoint M_i = B_i + d_i, degpd_endpoint() with an
// lM formula).
// [[Rcpp::export]]
Rcpp::NumericMatrix degpd1_ep_cpp(const Rcpp::NumericVector& y, const Rcpp::NumericVector& B,
                                  const Rcpp::NumericVector& d,
                                  const Rcpp::NumericVector& la,
                                  const Rcpp::NumericVector& lk, int deriv) {
  const R_xlen_t n = y.size();
  if (la.size() != n || lk.size() != n) Rcpp::stop("degpd1_ep_cpp: lengths differ");
  if ((B.size() != 1 && B.size() != n) || (d.size() != 1 && d.size() != n))
    Rcpp::stop("degpd1_ep_cpp: B and d must have length 1 or length(y)");
  const int nc = deriv > 0 ? 10 : 1;
  Rcpp::NumericMatrix out(n, nc);
  for (R_xlen_t i = 0; i < n; ++i) {
    const double yi = y[i];
    const double Bi = B[B.size() == 1 ? 0 : i], di = d[d.size() == 1 ? 0 : i];
    const bool ok = std::isfinite(Bi) && std::isfinite(di) && Bi + di > 0.0;
    if (!ok || !(yi >= 0.0) || !std::isfinite(yi) || yi != std::floor(yi) ||
        !std::isfinite(la[i]) || !std::isfinite(lk[i])) {
      for (int c = 0; c < nc; ++c) out(i, c) = R_NaN;
      continue;
    }
    if (deriv <= 0) {
      out(i, 0) = m1ep::nll<0>(yi, Bi, di, la[i], lk[i]).v;
      continue;
    }
    Jet<3> f = m1ep::nll<3>(yi, Bi, di, la[i], lk[i]);
    out(i, 0) = f.v;
    if (!std::isfinite(f.v)) continue;
    int c = 1;
    for (int j = 0; j < 3; ++j) out(i, c++) = f.g[j];
    for (int j = 0; j < 3; ++j)
      for (int k = j; k < 3; ++k) out(i, c++) = f.h[j][k];
  }
  return out;
}

// log P(Y = y) for ddiscegpd type 6, G(u) = prob u^kappa + (1 - prob) u^delta.
// [[Rcpp::export]]
Rcpp::NumericVector degpd6_logpmf_cpp(const Rcpp::NumericVector& y,
                                      const Rcpp::NumericVector& sigma,
                                      const Rcpp::NumericVector& xi,
                                      const Rcpp::NumericVector& kappa,
                                      const Rcpp::NumericVector& delta,
                                      const Rcpp::NumericVector& prob) {
  const R_xlen_t n = y.size();
  Rcpp::NumericVector out(n);
  for (R_xlen_t i = 0; i < n; ++i) {
    const double yi = y[i];
    if (!(yi >= 0.0) || !std::isfinite(yi) || !(yi + 1.0 > yi)) { out[i] = R_NaN; continue; }
    Jet<0> ls(std::log(sigma[i])), x(xi[i]);
    Jet<0> lp(std::log(prob[i])), lq(std::log1p(-prob[i]));
    out[i] = m1k::cell_logp_mix(m1k::cell_base(yi, ls, x, sigma[i]), Jet<0>(std::log(kappa[i])),
                                Jet<0>(std::log(delta[i])), Jet<0>(delta[i] - kappa[i]), lp, lq).v;
  }
  return out;
}

// Continuous EGPD model 1 (c1k::nll1) in the predictors (log psi, xi, log kappa), for
// egpd1d0, egpd1d12 and egpd1d34 (src/egpd.cpp). what = 0: the NLL of each row (one
// column); 1: the gradient, then the Hessian's upper triangle by row (9 columns);
// 2: the 10 third and then the 15 fourth derivatives in graded lexicographic order
// (25 columns). A row with no density (NLL +Inf) has zero derivatives.
arma::mat egpd1_cont_eval(const Rcpp::List& pars, const std::vector<arma::mat>& X,
                          const arma::vec& y, const arma::uvec& dupid, int dcate,
                          const Rcpp::List& offsets, int what) {
  arma::mat eta = predictors(pars, X, dupid, dcate, offsets);
  const int nc = what == 0 ? 1 : (what == 1 ? 9 : 25);
  arma::mat out(y.n_elem, nc, arma::fill::zeros);
  static const double fact[5] = {1, 1, 2, 6, 24};
  const Tay4Index& I = tay4_index();
  for (unsigned r = 0; r < y.n_elem; ++r) {
    if (what == 0) {
      out(r, 0) = c1k::nll1(y[r], Jet<0>(eta(r, 0)), Jet<0>(eta(r, 1)), Jet<0>(eta(r, 2))).v;
    } else if (what == 1) {
      Jet<3> f = c1k::nll1(y[r], variable<3>(eta(r, 0), 0), variable<3>(eta(r, 1), 1),
                           variable<3>(eta(r, 2), 2));
      if (!std::isfinite(f.v)) continue;
      int c = 0;
      for (int i = 0; i < 3; ++i) out(r, c++) = f.g[i];
      for (int i = 0; i < 3; ++i)
        for (int j = i; j < 3; ++j) out(r, c++) = f.h[i][j];
    } else {
      Tay4 f = c1k::nll1(y[r], tay4_variable(eta(r, 0), 0), tay4_variable(eta(r, 1), 1),
                         tay4_variable(eta(r, 2), 2));
      if (!std::isfinite(f.v)) continue;
      for (int k = I.first[3]; k < 34; ++k)
        out(r, k - I.first[3]) = f.c[k] * fact[I.e[k][0]] * fact[I.e[k][1]] * fact[I.e[k][2]];
    }
  }
  return out;
}
