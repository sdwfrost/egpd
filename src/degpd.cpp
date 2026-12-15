// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <Rcpp.h>
#include "gfunc_derivs.h"

// Shared stabilized Jet evaluators for identity-link and log-link DEGPD models 1..6.
arma::mat degpd_identity_eval(const Rcpp::List& pars, const std::vector<arma::mat>& X,
                             const arma::vec& y, const arma::uvec& dupid, int dcate,
                             const Rcpp::List& offsets, int m, bool value_only = false);

arma::mat degpd_loglink_eval(const Rcpp::List& pars, const std::vector<arma::mat>& X,
                             const arma::vec& y, const arma::uvec& dupid, int dcate,
                             const Rcpp::List& offsets, int m, double xi_max,
                             bool apply_bounded_chain, bool value_only = false);

// Model-1 third and fourth derivatives by fourth-order automatic differentiation
// of the same exact cell kernel (src/degpd1_identity.cpp).
arma::mat degpd1_d34_eval(const Rcpp::List& pars, const std::vector<arma::mat>& X,
                          const arma::vec& y, const arma::uvec& dupid, int dcate,
                          const Rcpp::List& offsets, bool log_link, double xi_max);

// [[Rcpp::export]]
double degpd1d0(const Rcpp::List& pars, const arma::mat& X1, const arma::mat& X2, const arma::mat& X3, arma::vec yvec, const arma::uvec& dupid, int dcate, const Rcpp::List& offsets, double xi_max)
{
  return arma::accu(degpd_loglink_eval(pars, {X1, X2, X3}, yvec, dupid, dcate, offsets, 1, xi_max, true, true).col(0));
}

// [[Rcpp::export]]
arma::mat degpd1d12(const Rcpp::List& pars, arma::mat X1, arma::mat X2, arma::mat X3, arma::vec yvec, const arma::uvec dupid, int dcate, const Rcpp::List& offsets, double xi_max)
{
  return degpd_loglink_eval(pars, {X1, X2, X3}, yvec, dupid, dcate, offsets, 1, xi_max, true).cols(1, 9);
}

// [[Rcpp::export]]
double degpd2d0(const Rcpp::List& pars, const arma::mat& X1, const arma::mat& X2, const arma::mat& X3, const arma::mat& X4, const arma::mat& X5, arma::vec yvec, const arma::uvec& dupid, int dcate, const Rcpp::List& offsets, double xi_max, bool xi_identity = false)
{
  if (xi_identity)
    return arma::accu(degpd_identity_eval(pars, {X1, X2, X3, X4, X5}, yvec, dupid, dcate, offsets, 2, true).col(0));
  return arma::accu(degpd_loglink_eval(pars, {X1, X2, X3, X4, X5}, yvec, dupid, dcate, offsets, 2, xi_max, false, true).col(0));
}

// [[Rcpp::export]]
arma::mat degpd2d12(const Rcpp::List& pars, arma::mat X1, arma::mat X2, arma::mat X3, arma::mat X4, arma::mat X5, arma::vec yvec, const arma::uvec dupid, int dcate, const Rcpp::List& offsets, double xi_max, bool xi_identity = false)
{
  if (xi_identity)
    return degpd_identity_eval(pars, {X1, X2, X3, X4, X5}, yvec, dupid, dcate, offsets, 2).cols(1, 20);
  return degpd_loglink_eval(pars, {X1, X2, X3, X4, X5}, yvec, dupid, dcate, offsets, 2, xi_max, false).cols(1, 20);
}

// [[Rcpp::export]]
double degpd3d0(const Rcpp::List& pars, const arma::mat& X1, const arma::mat& X2, const arma::mat& X3, arma::vec yvec, const arma::uvec& dupid, int dcate, const Rcpp::List& offsets, double xi_max, bool xi_identity = false)
{
  if (xi_identity)
    return arma::accu(degpd_identity_eval(pars, {X1, X2, X3}, yvec, dupid, dcate, offsets, 3, true).col(0));
  return arma::accu(degpd_loglink_eval(pars, {X1, X2, X3}, yvec, dupid, dcate, offsets, 3, xi_max, false, true).col(0));
}

// [[Rcpp::export]]
arma::mat degpd3d12(const Rcpp::List& pars, arma::mat X1, arma::mat X2, arma::mat X3, arma::vec yvec, const arma::uvec dupid, int dcate, const Rcpp::List& offsets, double xi_max, bool xi_identity = false)
{
  if (xi_identity)
    return degpd_identity_eval(pars, {X1, X2, X3}, yvec, dupid, dcate, offsets, 3).cols(1, 9);
  return degpd_loglink_eval(pars, {X1, X2, X3}, yvec, dupid, dcate, offsets, 3, xi_max, false).cols(1, 9);
}

// [[Rcpp::export]]
double degpd4d0(const Rcpp::List& pars, const arma::mat& X1, const arma::mat& X2, const arma::mat& X3, const arma::mat& X4, arma::vec yvec, const arma::uvec& dupid, int dcate, const Rcpp::List& offsets, double xi_max, bool xi_identity = false)
{
  if (xi_identity)
    return arma::accu(degpd_identity_eval(pars, {X1, X2, X3, X4}, yvec, dupid, dcate, offsets, 4, true).col(0));
  return arma::accu(degpd_loglink_eval(pars, {X1, X2, X3, X4}, yvec, dupid, dcate, offsets, 4, xi_max, false, true).col(0));
}

// [[Rcpp::export]]
arma::mat degpd4d12(const Rcpp::List& pars, arma::mat X1, arma::mat X2, arma::mat X3, arma::mat X4, arma::vec yvec, const arma::uvec dupid, int dcate, const Rcpp::List& offsets, double xi_max, bool xi_identity = false)
{
  if (xi_identity)
    return degpd_identity_eval(pars, {X1, X2, X3, X4}, yvec, dupid, dcate, offsets, 4).cols(1, 14);
  return degpd_loglink_eval(pars, {X1, X2, X3, X4}, yvec, dupid, dcate, offsets, 4, xi_max, false).cols(1, 14);
}

// [[Rcpp::export]]
double degpd5d0(const Rcpp::List& pars, const arma::mat& X1, const arma::mat& X2, const arma::mat& X3, arma::vec yvec, const arma::uvec& dupid, int dcate, const Rcpp::List& offsets, double xi_max, bool xi_identity = false)
{
  if (xi_identity)
    return arma::accu(degpd_identity_eval(pars, {X1, X2, X3}, yvec, dupid, dcate, offsets, 5, true).col(0));
  return arma::accu(degpd_loglink_eval(pars, {X1, X2, X3}, yvec, dupid, dcate, offsets, 5, xi_max, false, true).col(0));
}

// [[Rcpp::export]]
arma::mat degpd5d12(const Rcpp::List& pars, arma::mat X1, arma::mat X2, arma::mat X3, arma::vec yvec, const arma::uvec dupid, int dcate, const Rcpp::List& offsets, double xi_max, bool xi_identity = false)
{
  if (xi_identity)
    return degpd_identity_eval(pars, {X1, X2, X3}, yvec, dupid, dcate, offsets, 5).cols(1, 9);
  return degpd_loglink_eval(pars, {X1, X2, X3}, yvec, dupid, dcate, offsets, 5, xi_max, false).cols(1, 9);
}

// [[Rcpp::export]]
double degpd6d0(const Rcpp::List& pars, const arma::mat& X1, const arma::mat& X2, const arma::mat& X3, arma::vec yvec, const arma::uvec& dupid, int dcate, const Rcpp::List& offsets, double xi_max, bool xi_identity = false)
{
  if (xi_identity)
    return arma::accu(degpd_identity_eval(pars, {X1, X2, X3}, yvec, dupid, dcate, offsets, 6, true).col(0));
  return arma::accu(degpd_loglink_eval(pars, {X1, X2, X3}, yvec, dupid, dcate, offsets, 6, xi_max, false, true).col(0));
}

// [[Rcpp::export]]
arma::mat degpd6d12(const Rcpp::List& pars, arma::mat X1, arma::mat X2, arma::mat X3, arma::vec yvec, const arma::uvec dupid, int dcate, const Rcpp::List& offsets, double xi_max, bool xi_identity = false)
{
  if (xi_identity)
    return degpd_identity_eval(pars, {X1, X2, X3}, yvec, dupid, dcate, offsets, 6).cols(1, 9);
  return degpd_loglink_eval(pars, {X1, X2, X3}, yvec, dupid, dcate, offsets, 6, xi_max, false).cols(1, 9);
}
// Third and fourth derivatives of the model-1 cell NLL in the predictors
// (log sigma, log xi, log kappa), nobs x 25: third derivatives then fourth, each in
// the graded lexicographic order of .indices() in R/logdetH.R. They are computed by
// fourth-order automatic differentiation of the exact cell kernel, so they share its
// treatment of the endpoint; rows with no probability have zero derivatives. (They
// replace the closed forms generated by derive_degpd_d34.py, which lost all accuracy
// next to the endpoint.)
// [[Rcpp::export]]
arma::mat degpd1d34(const Rcpp::List& pars, arma::mat X1, arma::mat X2, arma::mat X3,
                  arma::vec yvec, const arma::uvec dupid, int dcate,
                  const Rcpp::List& offsets, double xi_max)
{
  return degpd1_d34_eval(pars, {X1, X2, X3}, yvec, dupid, dcate, offsets, true, xi_max);
}

// The same with the identity shape link: predictors (log sigma, xi, log kappa).
// [[Rcpp::export]]
arma::mat degpd1id34(const Rcpp::List& pars, arma::mat X1, arma::mat X2, arma::mat X3,
                  arma::vec yvec, const arma::uvec dupid, int dcate,
                  const Rcpp::List& offsets, double xi_max)
{
  return degpd1_d34_eval(pars, {X1, X2, X3}, yvec, dupid, dcate, offsets, false, R_PosInf);
}
