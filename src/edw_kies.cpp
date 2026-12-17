// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include "edw_kies.h"

// Exponentiated discrete Weibull (EDW), its discrete Weibull restriction (alpha = b on
// every row) and the discretised exponentiated Kies law with a known endpoint: likelihoods
// for the native GAM fitter and the vectorised kernels behind dedw()/pedw()/dkies()/....
// The cell kernel is src/edw_kies.h.
//
// Fitting contract (as for the other count families, R/countfams.R):
//   d0   the summed negative log-likelihood; +Inf if any row is impossible (y >= M) or
//        its log mass is not finite;
//   d12  per row, derivatives of the NEGATIVE log-likelihood in the linear predictors:
//        npar = 3: [g1 g2 g3 H11 H12 H13 H22 H23 H33]  (nobs x 9)
//        npar = 2: [g1 g2 H11 H12 H22]                (nobs x 5)
//   d34  per row, third then fourth derivatives of the negative log-likelihood in the
//        graded lexicographic order of .indices() (R/logdetH.R):
//        npar = 3: 111 112 113 122 123 133 222 223 233 333, then 1111 ... 3333 (nobs x 25)
//        npar = 2: 111 112 122 222, then 1111 1112 1122 1222 2222              (nobs x 9)
// Predictors: (log s, log b, log alpha) for EDW and Kies; (log s, log b) for the discrete
// Weibull, where alpha = b. The endpoint M is data: a vector of length 0 (EDW, M = Inf),
// 1 (common) or nobs (row-specific). A row with no probability has zero derivatives.

using namespace egpd_ad;

static void ek_eta(const Rcpp::List& pars, const std::vector<const arma::mat*>& X,
                   const arma::uvec& dupid, int dcate, const Rcpp::List& offsets,
                   std::vector<arma::vec>& eta) {
  const int np = X.size();
  eta.resize(np);
  for (int j = 0; j < np; ++j) {
    eta[j] = (*X[j]) * Rcpp::as<arma::vec>(pars[j]);
    if (dcate == 1) eta[j] = eta[j].elem(dupid);
    arma::vec o = Rcpp::as<arma::vec>(offsets[j]);
    if (o.n_elem > 0) eta[j] += o;
  }
}

static inline double ek_M(const arma::vec& M, arma::uword i) {
  if (M.n_elem == 0) return R_PosInf;
  return M.n_elem == 1 ? M[0] : M[i];
}

// value (Jet<0>) of one row's log mass
static inline double ek_value(double y, double M, double ls, double lb, double la) {
  return edwk::cell(y, M, Jet<0>(ls), Jet<0>(lb), Jet<0>(la)).v;
}

static double ek_d0(const Rcpp::List& pars, const std::vector<const arma::mat*>& X,
                    const arma::vec& y, const arma::uvec& dupid, int dcate,
                    const Rcpp::List& offsets, const arma::vec& M, bool tied) {
  std::vector<arma::vec> eta;
  ek_eta(pars, X, dupid, dcate, offsets, eta);
  double nllh = 0.0;
  for (arma::uword i = 0; i < y.n_elem; ++i) {
    double la = tied ? eta[1][i] : eta[2][i];
    double lp = ek_value(y[i], ek_M(M, i), eta[0][i], eta[1][i], la);
    if (!std::isfinite(lp)) return R_PosInf;
    nllh -= lp;
  }
  return nllh;
}

static arma::mat ek_d12(const Rcpp::List& pars, const std::vector<const arma::mat*>& X,
                        const arma::vec& y, const arma::uvec& dupid, int dcate,
                        const Rcpp::List& offsets, const arma::vec& M, bool tied) {
  std::vector<arma::vec> eta;
  ek_eta(pars, X, dupid, dcate, offsets, eta);
  const int np = tied ? 2 : 3;
  arma::mat out(y.n_elem, np + np * (np + 1) / 2, arma::fill::zeros);
  for (arma::uword i = 0; i < y.n_elem; ++i) {
    Jet<3> ls = variable<3>(eta[0][i], 0), lb = variable<3>(eta[1][i], 1);
    Jet<3> la = tied ? lb : variable<3>(eta[2][i], 2);
    Jet<3> f = edwk::cell(y[i], ek_M(M, i), ls, lb, la);
    if (!std::isfinite(f.v)) continue;
    int c = 0;
    for (int a = 0; a < np; ++a) out(i, c++) = -f.g[a];
    for (int a = 0; a < np; ++a)
      for (int b = a; b < np; ++b) out(i, c++) = -f.h[a][b];
  }
  return out;
}

// the monomials (exponents of log s, log b, log alpha) of the d34 columns, in order
static std::vector<int> ek_d34_monomials(int np) {
  const Tay4Index& I = tay4_index();
  std::vector<int> k;
  for (int m = I.first[3]; m < 34; ++m)
    if (np == 3 || I.e[m][2] == 0) k.push_back(m);
  return k;
}

static arma::mat ek_d34(const Rcpp::List& pars, const std::vector<const arma::mat*>& X,
                        const arma::vec& y, const arma::uvec& dupid, int dcate,
                        const Rcpp::List& offsets, const arma::vec& M, bool tied) {
  std::vector<arma::vec> eta;
  ek_eta(pars, X, dupid, dcate, offsets, eta);
  const int np = tied ? 2 : 3;
  static const double fact[5] = {1, 1, 2, 6, 24};
  const Tay4Index& I = tay4_index();
  std::vector<int> mono = ek_d34_monomials(np);
  arma::mat out(y.n_elem, mono.size(), arma::fill::zeros);
  for (arma::uword i = 0; i < y.n_elem; ++i) {
    Tay4 ls = tay4_variable(eta[0][i], 0), lb = tay4_variable(eta[1][i], 1);
    Tay4 la = tied ? lb : tay4_variable(eta[2][i], 2);
    Tay4 f = edwk::cell(y[i], ek_M(M, i), ls, lb, la);
    if (!std::isfinite(f.v)) continue;
    for (size_t c = 0; c < mono.size(); ++c) {
      int m = mono[c];
      out(i, c) = -f.c[m] * fact[I.e[m][0]] * fact[I.e[m][1]] * fact[I.e[m][2]];
    }
  }
  return out;
}

// [[Rcpp::export]]
double edw1d0(const Rcpp::List& pars, const arma::mat& X1, const arma::mat& X2,
              const arma::mat& X3, arma::vec yvec, const arma::uvec& dupid, int dcate,
              const Rcpp::List& offsets, arma::vec M) {
  return ek_d0(pars, {&X1, &X2, &X3}, yvec, dupid, dcate, offsets, M, false);
}
// [[Rcpp::export]]
arma::mat edw1d12(const Rcpp::List& pars, const arma::mat& X1, const arma::mat& X2,
                  const arma::mat& X3, arma::vec yvec, const arma::uvec& dupid, int dcate,
                  const Rcpp::List& offsets, arma::vec M) {
  return ek_d12(pars, {&X1, &X2, &X3}, yvec, dupid, dcate, offsets, M, false);
}
// [[Rcpp::export]]
arma::mat edw1d34(const Rcpp::List& pars, const arma::mat& X1, const arma::mat& X2,
                  const arma::mat& X3, arma::vec yvec, const arma::uvec& dupid, int dcate,
                  const Rcpp::List& offsets, arma::vec M) {
  return ek_d34(pars, {&X1, &X2, &X3}, yvec, dupid, dcate, offsets, M, false);
}
// [[Rcpp::export]]
double dw1d0(const Rcpp::List& pars, const arma::mat& X1, const arma::mat& X2,
             arma::vec yvec, const arma::uvec& dupid, int dcate,
             const Rcpp::List& offsets, arma::vec M) {
  return ek_d0(pars, {&X1, &X2}, yvec, dupid, dcate, offsets, M, true);
}
// [[Rcpp::export]]
arma::mat dw1d12(const Rcpp::List& pars, const arma::mat& X1, const arma::mat& X2,
                 arma::vec yvec, const arma::uvec& dupid, int dcate,
                 const Rcpp::List& offsets, arma::vec M) {
  return ek_d12(pars, {&X1, &X2}, yvec, dupid, dcate, offsets, M, true);
}
// [[Rcpp::export]]
arma::mat dw1d34(const Rcpp::List& pars, const arma::mat& X1, const arma::mat& X2,
                 arma::vec yvec, const arma::uvec& dupid, int dcate,
                 const Rcpp::List& offsets, arma::vec M) {
  return ek_d34(pars, {&X1, &X2}, yvec, dupid, dcate, offsets, M, true);
}

// ------------------------------------------------------------ distribution kernels

// log P(Y = y) for valid, recycled-equal inputs: y a nonnegative integer (as a double),
// scale, b, alpha positive and finite, M positive (Inf for EDW).
// [[Rcpp::export]]
Rcpp::NumericVector edw_logpmf_cpp(const Rcpp::NumericVector& y, const Rcpp::NumericVector& s,
                                   const Rcpp::NumericVector& b, const Rcpp::NumericVector& a,
                                   const Rcpp::NumericVector& M) {
  const R_xlen_t n = y.size();
  Rcpp::NumericVector out(n);
  for (R_xlen_t i = 0; i < n; ++i)
    out[i] = ek_value(y[i], M[i], std::log(s[i]), std::log(b[i]), std::log(a[i]));
  return out;
}

// log F(z) and log S(z) at latent points z (columns lF, lS); same input contract.
// [[Rcpp::export]]
Rcpp::NumericMatrix edw_tails_cpp(const Rcpp::NumericVector& z, const Rcpp::NumericVector& s,
                                  const Rcpp::NumericVector& b, const Rcpp::NumericVector& a,
                                  const Rcpp::NumericVector& M) {
  const R_xlen_t n = z.size();
  Rcpp::NumericMatrix out(n, 2);
  for (R_xlen_t i = 0; i < n; ++i) {
    double lF, lS;
    edwk::tails(z[i], M[i], std::log(s[i]), std::log(b[i]), std::log(a[i]), lF, lS);
    out(i, 0) = lF;
    out(i, 1) = lS;
  }
  return out;
}

// Test hook: the log mass of each cell and its derivatives in (log s, log b, log alpha),
// inputs recycled to the longest. deriv = 0: value; 2: value, gradient (3) and Hessian
// upper triangle by row (6), by the Jet path of the likelihood; 4: value and the 34
// derivatives of orders 1-4 in graded lexicographic order (Tay4). Impossible cells give
// -Inf with zero derivatives.
// [[Rcpp::export]]
Rcpp::NumericMatrix edw_cell_cpp(const Rcpp::NumericVector& y, const Rcpp::NumericVector& ls,
                                 const Rcpp::NumericVector& lb, const Rcpp::NumericVector& la,
                                 const Rcpp::NumericVector& M, int deriv) {
  R_xlen_t n = std::max(std::max(y.size(), ls.size()),
                        std::max(std::max(lb.size(), la.size()), M.size()));
  if (y.size() == 0 || ls.size() == 0 || lb.size() == 0 || la.size() == 0 || M.size() == 0)
    n = 0;
  const int nc = deriv == 0 ? 1 : (deriv == 2 ? 10 : 35);
  if (deriv != 0 && deriv != 2 && deriv != 4) Rcpp::stop("deriv must be 0, 2 or 4");
  Rcpp::NumericMatrix out(n, nc);
  static const double fact[5] = {1, 1, 2, 6, 24};
  const Tay4Index& I = tay4_index();
  for (R_xlen_t i = 0; i < n; ++i) {
    double yi = y[i % y.size()], Mi = M[i % M.size()];
    double u = ls[i % ls.size()], v = lb[i % lb.size()], h = la[i % la.size()];
    if (deriv == 0) {
      out(i, 0) = ek_value(yi, Mi, u, v, h);
    } else if (deriv == 2) {
      Jet<3> f = edwk::cell(yi, Mi, variable<3>(u, 0), variable<3>(v, 1), variable<3>(h, 2));
      out(i, 0) = f.v;
      if (!std::isfinite(f.v)) continue;
      int c = 1;
      for (int a = 0; a < 3; ++a) out(i, c++) = f.g[a];
      for (int a = 0; a < 3; ++a)
        for (int b = a; b < 3; ++b) out(i, c++) = f.h[a][b];
    } else {
      Tay4 f = edwk::cell(yi, Mi, tay4_variable(u, 0), tay4_variable(v, 1), tay4_variable(h, 2));
      out(i, 0) = f.v;
      if (!std::isfinite(f.v)) continue;
      for (int m = 0; m < 34; ++m)
        out(i, m + 1) = f.c[m] * fact[I.e[m][0]] * fact[I.e[m][1]] * fact[I.e[m][2]];
    }
  }
  return out;
}
