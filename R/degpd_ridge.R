## Diagnostic for the DEGPD model-1 sigma-kappa ridge (internal).
##
## With xi > 0, G = H^kappa and 1 - H(t) = (1 + xi t/sigma)^(-1/xi). As kappa -> Inf
## and sigma -> 0 with tau = sigma kappa^xi / xi fixed,
##   log P(X <= y) = kappa log H(y + 1) -> -((y + 1)/tau)^(-1/xi),
## a discretised Frechet law in which only (tau, xi) remain: the predictor direction
## (log sigma, log kappa) ~ (-xi, 1) is flat (a null eigenvector of the Hessian).
## The optimiser can walk along it to kappa ~ 1e54. The probability functions and
## likelihood kernels stay accurate there (checked against 512-bit references), so
## this is an identification problem, not a numerical one.
##
## .degpd_ridge_diagnostic() measures how far the fitted law is from that limit on the
## observed counts: max |log P_DEGPD(y_i) - log P_Frechet(y_i)| / max(1, |log P_DEGPD(y_i)|)
## (relative for astronomically improbable counts, whose log mass and its O(sigma/y)
## departure from the limit can both be huge). When it is below `tol`
## the data cannot separate sigma from kappa (whatever kappa is), and tau is the
## identified scale. Unlike a fixed kappa threshold it is data-dependent: a large kappa
## with sigma comparable to the counts is not flagged. It does not change any fit.
.degpd_ridge_diagnostic <- function(y, scale, xi, kappa, tol = 1e-6) {
  n <- max(length(y), length(scale), length(xi), length(kappa))
  y <- rep_len(as.numeric(y), n); scale <- rep_len(as.numeric(scale), n)
  xi <- rep_len(as.numeric(xi), n); kappa <- rep_len(as.numeric(kappa), n)
  ok <- is.finite(y) & y >= 0 & y == floor(y) & is.finite(scale) & scale > 0 &
    is.finite(xi) & xi > 0 & is.finite(kappa) & kappa > 0
  ltau <- log(scale) + xi * log(kappa) - log(xi)
  lfr <- rep(NA_real_, n)
  if (any(ok)) {
    lF <- function(t, i) ifelse(t <= 0, -Inf, -exp(-(log(t) - ltau[i]) / xi[i]))
    i <- which(ok)
    hi <- lF(y[i] + 1, i); lo <- lF(y[i], i)
    lfr[i] <- hi + .log1mexp(lo - hi)
  }
  ld <- ddiscegpd(y, sigma = scale, xi = xi, kappa = kappa, type = 1L, log = TRUE)
  d <- abs(ld - lfr) / pmax(1, abs(ld))
  d[ok & ld == lfr] <- 0
  gap <- if (any(ok)) max(d[ok]) else NA_real_
  list(tau = exp(ltau), max_logdiff = gap,
       on_ridge = isTRUE(all(ok)) && is.finite(gap) && gap < tol)
}
