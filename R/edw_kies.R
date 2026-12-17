## Exponentiated discrete Weibull (EDW) and discretised exponentiated Kies counts:
## distribution functions, likelihood bundles for egpd(), starts, and the known-endpoint
## policy of family = "kies". The cell kernel (value and derivatives) is src/edw_kies.h.

#' Exponentiated discrete Weibull distribution
#'
#' Density (probability mass), distribution function, quantile function and random
#' generation for the exponentiated discrete Weibull (EDW) count law, the integer part
#' \eqn{Y = \lfloor Z \rfloor} of a latent \eqn{Z} with CDF
#' \deqn{F(z) = [1 - \exp\{-(z/s)^b\}]^{\alpha/b}, \quad z > 0,}
#' so \eqn{P(Y = y) = F(y + 1) - F(y)}, \eqn{P(Y \le y) = F(y + 1)} and
#' \eqn{P(Y \ge y) = 1 - F(y)}.
#'
#' The parameters are the scale \eqn{s} of the Weibull coordinate (not the mean of
#' \eqn{Y}), the Weibull shape \eqn{b} of the tail decay and the lower-tail power
#' \eqn{\alpha}, with \eqn{F(z) \sim (z/s)^\alpha} as \eqn{z \downarrow 0}; the
#' conventional CDF exponent is \eqn{\kappa = \alpha / b}. The upper tail is
#' \eqn{P(Y \ge y) \sim \kappa \exp\{-(y/s)^b\}}: lighter than geometric for \eqn{b > 1}
#' (an unbounded, faster-than-exponential tail), geometric for \eqn{b = 1} and stretched
#' exponential for \eqn{b < 1}. Special cases: \eqn{\alpha = b} is the discrete Weibull
#' of Nakagawa and Osaki (1975); \eqn{b = 1} is \code{\link{ddiscegpd}} model 1 with
#' \eqn{\xi = 0}, \eqn{\sigma = s} and \eqn{\kappa = \alpha}; \eqn{b = \alpha = 1} is
#' the geometric law with success probability \eqn{1 - e^{-1/s}}; as \eqn{b \to \infty}
#' with \eqn{s, \alpha} fixed the law tends to model 1 with \eqn{\xi = -1}.
#'
#' Probabilities are computed on the log scale without differencing two CDFs (a stable
#' interior identity for the cell), so extreme cells, such as \code{dedw(40, 1, 2, 2,
#' log = TRUE)} \eqn{= -1600}, and both tails of the CDF keep their relative accuracy.
#' \code{qedw()} returns the smallest count whose reported CDF reaches \code{p}
#' (\code{pedw(y) >= p}; for upper tails, \code{pedw(y, lower.tail = FALSE) <= p}), on
#' the scale and in the tail supplied, from a latent-inverse candidate checked against
#' those values; at a tie it is the lower count. Its endpoints are 0 and \code{Inf}.
#' A quantile beyond \eqn{2^{53}}, where consecutive integers are not represented, is
#' \code{NaN} with a warning. \code{redw()} inverts open-interval uniforms.
#'
#' Argument conventions follow \code{\link{dgwaring}}: arguments are recycled; a
#' parameter that is \code{NA} gives \code{NA}; an invalid one (non-positive, infinite or
#' \code{NaN}) gives \code{NaN} with a warning; a non-integer \code{x} has mass 0 with a
#' warning; probabilities outside \eqn{[0, 1]} (\eqn{[-\infty, 0]} on the log scale)
#' give \code{NaN} with a warning.
#'
#' @param x,q vector of counts
#' @param p vector of probabilities
#' @param n number of draws; if \code{length(n) != 1}, the length is taken to be the
#'   number required
#' @param scale scale \eqn{s > 0} of the Weibull coordinate
#' @param b Weibull shape \eqn{b > 0}
#' @param alpha lower-tail power \eqn{\alpha > 0} (\eqn{\kappa = \alpha / b})
#' @param log,log.p logical; probabilities are given as their logarithms
#' @param lower.tail logical; if \code{TRUE} probabilities are \eqn{P(Y \le x)},
#'   otherwise \eqn{P(Y > x)}
#' @return A numeric vector (\code{dedw} a probability mass).
#' @references
#' Nakagawa, T. and Osaki, S. (1975). The discrete Weibull distribution. \emph{IEEE
#' Transactions on Reliability}, 24, 300--301. \doi{10.1109/TR.1975.5214915}
#'
#' Nekoukhou, V. and Bidram, H. (2015). The exponentiated discrete Weibull distribution.
#' \emph{SORT}, 39(1), 127--146.
#' @seealso \code{\link{dkies}} for the bounded (Kies) version, and
#'   \code{\link{egpd}} with \code{family = "edw"} or \code{"dweibull"} for regression.
#' @examples
#' dedw(0:5, scale = 3, b = 2, alpha = 1.5)
#' pedw(10, scale = 3, b = 2, alpha = 1.5, lower.tail = FALSE, log.p = TRUE)
#' qedw(c(0.5, 0.99), scale = 3, b = 2, alpha = 1.5)
#' # alpha = b: the discrete Weibull; b = alpha = 1: the geometric
#' all.equal(dedw(0:5, 2, 1, 1), dgeom(0:5, 1 - exp(-1/2)))
#' @name edw
NULL

#' @rdname edw
#' @export
dedw <- function(x, scale, b, alpha, log = FALSE) {
  .edwk_d(x, scale, b, alpha, Inf, log)
}
#' @rdname edw
#' @export
pedw <- function(q, scale, b, alpha, lower.tail = TRUE, log.p = FALSE) {
  .edwk_p(q, scale, b, alpha, Inf, lower.tail, log.p)
}
#' @rdname edw
#' @export
qedw <- function(p, scale, b, alpha, lower.tail = TRUE, log.p = FALSE) {
  .edwk_q(p, scale, b, alpha, Inf, lower.tail, log.p)
}
#' @rdname edw
#' @export
redw <- function(n, scale, b, alpha) {
  .edwk_r(n, scale, b, alpha, Inf)
}

#' Discretised exponentiated Kies distribution with a known endpoint
#'
#' Probability mass, distribution function, quantile function and random generation
#' for the integer part \eqn{Y = \lfloor Z \rfloor} of a latent \eqn{Z} on
#' \eqn{(0, M)} with CDF
#' \deqn{F(z) = \left[1 - \exp\left\{-\left(\frac{z}{s(1 - z/M)}\right)^b\right\}
#'   \right]^{\alpha/b}, \quad 0 < z < M,}
#' and \eqn{F(z) = 1} for \eqn{z \ge M}. The counts are \eqn{0, \ldots, N} with
#' \eqn{N = \lceil M \rceil - 1}, and \eqn{P(Y = N) = 1 - F(N)}; a known maximum count
#' \eqn{N} corresponds to any \eqn{N < M \le N + 1}, of which \eqn{M = N + 1}, giving
#' full-width cells, is a modelling convention. For \eqn{0 < M \le 1} the count is
#' always 0. The parameters \eqn{s, b, \alpha} are those of \code{\link{dedw}} on the
#' transformed coordinate \eqn{z / (1 - z/M)}, and \code{endpoint = Inf} gives EDW
#' exactly. Near the endpoint the law is depleted very rapidly:
#' \eqn{\log P(Y \ge y) \sim -(M^2/s)^b (M - y)^{-b}}.
#'
#' \code{dkies()} returns a probability \emph{mass}. Counts at or above \eqn{M} have
#' mass 0; that is not an error here, but a fit (\code{\link{egpd}} with
#' \code{family = "kies"}) rejects such an observation. Lower-tail quantiles at
#' probabilities 0 and 1 are 0 and \eqn{N}, reversed for upper tails. Other conventions
#' are those of \code{\link{dedw}}; an \code{endpoint} that is zero, negative or
#' \code{NaN} gives \code{NaN} with a warning, and one that is \code{NA} gives \code{NA}.
#'
#' @inheritParams edw
#' @param endpoint latent endpoint \eqn{M > 0} (recycled; \code{Inf} for EDW). There
#'   is no default.
#' @return A numeric vector (\code{dkies} a probability mass).
#' @references
#' Al-Olaimat, N. M., Bayoud, H. A. and Raqab, M. Z. (2021). Record data from Kies
#' distribution and related statistical inferences. \emph{Statistics in Transition New
#' Series}, 22(4), 153--170. \doi{10.21307/stattrans-2021-043}
#' @seealso \code{\link{dedw}}; \code{\link{egpd}} with \code{family = "kies"}.
#' @examples
#' dkies(0:9, scale = 6, b = 1.5, alpha = 0.9, endpoint = 10)
#' sum(dkies(0:9, 6, 1.5, 0.9, endpoint = 9.75))
#' qkies(1, 6, 1.5, 0.9, endpoint = 9.75)   # the largest possible count, 9
#' @name kies
NULL

#' @rdname kies
#' @export
dkies <- function(x, scale, b, alpha, endpoint, log = FALSE) {
  if (missing(endpoint)) stop("argument \"endpoint\" is missing, with no default", call. = FALSE)
  .edwk_d(x, scale, b, alpha, endpoint, log)
}
#' @rdname kies
#' @export
pkies <- function(q, scale, b, alpha, endpoint, lower.tail = TRUE, log.p = FALSE) {
  if (missing(endpoint)) stop("argument \"endpoint\" is missing, with no default", call. = FALSE)
  .edwk_p(q, scale, b, alpha, endpoint, lower.tail, log.p)
}
#' @rdname kies
#' @export
qkies <- function(p, scale, b, alpha, endpoint, lower.tail = TRUE, log.p = FALSE) {
  if (missing(endpoint)) stop("argument \"endpoint\" is missing, with no default", call. = FALSE)
  .edwk_q(p, scale, b, alpha, endpoint, lower.tail, log.p)
}
#' @rdname kies
#' @export
rkies <- function(n, scale, b, alpha, endpoint) {
  if (missing(endpoint)) stop("argument \"endpoint\" is missing, with no default", call. = FALSE)
  .edwk_r(n, scale, b, alpha, endpoint)
}

## ------------------------------------------------------------------- shared engine

## Recycle, and classify the rows: `na` (a parameter is NA, not NaN: result NA),
## `bad` (an invalid parameter: NaN with a warning, unless the first argument is NA),
## `ok`. The endpoint may be Inf (EDW).
.edwk_state <- function(v, scale, b, alpha, M) {
  z <- .gpig_recycle(v = v, scale = scale, b = b, alpha = alpha, M = M)
  pl <- z[c("scale", "b", "alpha", "M")]
  na <- Reduce(`|`, lapply(pl, function(u) is.na(u) & !is.nan(u)), FALSE)
  pos <- function(u) !is.na(u) & is.finite(u) & u > 0
  ok <- pos(z$scale) & pos(z$b) & pos(z$alpha) & !is.na(z$M) & z$M > 0
  ok <- ok & !na
  bad <- !ok & !na & !is.na(z$v)
  if (any(bad)) warning("NaNs produced", call. = FALSE)
  c(z, list(na = na, ok = ok, bad = bad))
}

.edwk_d <- function(x, scale, b, alpha, M, log) {
  z <- .edwk_state(x, scale, b, alpha, M)
  xv <- z$v
  n <- length(xv)
  if (n == 0L) return(numeric(0))
  out <- rep(NA_real_, n)
  out[z$bad] <- NaN
  isna <- !z$na & is.na(xv)
  out[isna] <- xv[isna]
  fin <- z$ok & !is.na(xv)
  nonint <- fin & is.finite(xv) & xv != floor(xv)
  for (v in unique(xv[nonint]))
    warning(sprintf("non-integer x = %f", v), call. = FALSE)
  out[fin & (!is.finite(xv) | xv < 0 | nonint)] <- -Inf
  good <- fin & is.finite(xv) & xv >= 0 & !nonint
  if (any(good))
    out[good] <- edw_logpmf_cpp(as.numeric(xv[good]), z$scale[good], z$b[good],
                                z$alpha[good], as.numeric(z$M[good]))
  if (log) out else exp(out)
}

## log F(k + 1) and log S(k + 1) = log P(Y > k) at integer k >= 0 (valid rows)
.edwk_tails <- function(k, s, b, a, M) {
  edw_tails_cpp(as.numeric(k) + 1, s, b, a, as.numeric(M))
}

## The values the p-function reports from a tail table
.edwk_report <- function(tab, lower.tail, log.p) {
  lF <- tab[, 1L]
  lS <- tab[, 2L]
  if (lower.tail) {
    if (log.p) lF else ifelse(lS < -log(2), -expm1(lS), exp(lF))
  } else {
    if (log.p) lS else exp(lS)
  }
}

.edwk_p <- function(q, scale, b, alpha, M, lower.tail, log.p) {
  z <- .edwk_state(q, scale, b, alpha, M)
  qv <- z$v
  n <- length(qv)
  if (n == 0L) return(numeric(0))
  out <- rep(NA_real_, n)
  out[z$bad] <- NaN
  isna <- !z$na & is.na(qv)
  out[isna] <- qv[isna]
  lo <- if (lower.tail) (if (log.p) -Inf else 0) else (if (log.p) 0 else 1)
  hi <- if (lower.tail) (if (log.p) 0 else 1) else (if (log.p) -Inf else 0)
  ok <- z$ok & !is.na(qv)
  out[ok & qv < 0] <- lo
  out[ok & qv == Inf] <- hi
  good <- ok & is.finite(qv) & qv >= 0
  if (any(good)) {
    tab <- .edwk_tails(floor(qv[good]), z$scale[good], z$b[good], z$alpha[good], z$M[good])
    out[good] <- .edwk_report(tab, lower.tail, log.p)
  }
  out
}

## Generalised inverse: the smallest count y whose reported value reaches the target
## (lower tail: P(Y <= y) >= p; upper tail: P(Y > y) <= p), compared on the caller's
## scale with the values the p-function reports, so that a stored CDF output returns its
## own count and a tie gives the lower count. A candidate from the latent inverse
## (spec 3.4 and 6.3, in log space) is checked and, if needed, moved by an exponential
## bracket and bisection.
.edwk_q <- function(p, scale, b, alpha, M, lower.tail, log.p) {
  z <- .edwk_state(p, scale, b, alpha, M)
  pv <- z$v
  n <- length(pv)
  if (n == 0L) return(numeric(0))
  out <- rep(NA_real_, n)
  out[z$bad] <- NaN
  isna <- !z$na & is.na(pv)
  out[isna] <- pv[isna]
  ok <- z$ok & !is.na(pv)
  inval <- ok & (if (log.p) pv > 0 else (pv < 0 | pv > 1))
  if (any(inval)) {
    warning("NaNs produced", call. = FALSE)
    out[inval] <- NaN
  }
  ok <- ok & !inval
  N <- ifelse(is.finite(z$M), ceiling(z$M) - 1, Inf)
  ## endpoints: lower-tail probability 0 -> 0, 1 -> N; reversed for upper tails
  p0 <- if (log.p) pv == -Inf else pv == 0
  p1 <- if (log.p) pv == 0 else pv == 1
  zero_end <- if (lower.tail) p0 else p1
  top_end <- if (lower.tail) p1 else p0
  out[ok & zero_end] <- 0
  out[ok & top_end] <- N[ok & top_end]
  g <- which(ok & !zero_end & !top_end)
  if (!length(g)) return(out)
  s <- z$scale[g]; bb <- z$b[g]; a <- z$alpha[g]; Mg <- as.numeric(z$M[g]); Ng <- N[g]
  tg <- pv[g]
  ## log u (lower probability) and log(1 - u)
  if (lower.tail) {
    lu <- if (log.p) tg else log(tg)
    l1u <- if (log.p) .edwk_l1mexp(tg) else log1p(-tg)
  } else {
    l1u <- if (log.p) tg else log(tg)
    lu <- if (log.p) .edwk_l1mexp(tg) else log1p(-tg)
  }
  ## v = log(-log u) - log kappa; log r_u = log s + D(-e^v - L(v)) / b
  lk <- log(a) - log(bb)
  v <- .edwk_D(l1u - lu) - lk
  lr <- log(s) + .edwk_D(-exp(v) - .edwk_L(v)) / bb
  zu <- ifelse(is.finite(Mg), Mg * stats::plogis(lr - log(Mg)), exp(lr))
  cand <- pmax(0, ceiling(zu) - 1)
  cand[is.na(cand)] <- 0
  cand <- pmin(cand, Ng, 2^53)
  hit <- function(k, i) {
    val <- .edwk_report(.edwk_tails(k, s[i], bb[i], a[i], Mg[i]), lower.tail, log.p)
    if (lower.tail) val >= tg[i] else val <= tg[i]
  }
  big <- 2^53
  res <- rep(NA_real_, length(g))
  h0 <- hit(cand, seq_along(g))
  ## up: the smallest hit lies above cand (cand is a miss); down: at or below cand
  lo <- ifelse(h0, NA_real_, cand)      # a known miss
  up <- ifelse(h0, cand, NA_real_)      # a known hit
  ## extend downwards from hits: find a miss below (or reach -1)
  act <- which(h0)
  step <- rep(1, length(g))
  while (length(act)) {
    tr <- up[act] - step[act]
    at0 <- tr < 0
    lo[act[at0]] <- -1
    act2 <- act[!at0]
    if (length(act2)) {
      hh <- hit(tr[!at0], act2)
      lo[act2[!hh]] <- tr[!at0][!hh]
      up[act2[hh]] <- tr[!at0][hh]
      step[act2[hh]] <- 2 * step[act2[hh]]
      act <- act2[hh]
    } else act <- integer(0)
  }
  ## extend upwards from misses: find a hit above
  act <- which(!h0)
  step[] <- 1
  while (length(act)) {
    tr <- pmin(lo[act] + step[act], Ng[act])
    over <- tr > big
    if (any(over)) {
      lo[act[over]] <- NA_real_
      act <- act[!over]
      tr <- tr[!over]
    }
    if (!length(act)) break
    hh <- hit(tr, act)
    up[act[hh]] <- tr[hh]
    lo[act[!hh]] <- tr[!hh]
    step[act[!hh]] <- 2 * step[act[!hh]]
    act <- act[!hh]
  }
  ## bisection between the miss lo and the hit up
  act <- which(!is.na(lo) & !is.na(up) & up - lo > 1)
  while (length(act)) {
    mid <- floor((lo[act] + up[act]) / 2)
    hh <- hit(mid, act)
    up[act[hh]] <- mid[hh]
    lo[act[!hh]] <- mid[!hh]
    act <- act[up[act] - lo[act] > 1]
  }
  res <- up
  lost <- is.na(res) | res > big
  if (any(lost)) {
    warning("quantile beyond 2^53, where consecutive counts are not represented; ",
            "returning NaN", call. = FALSE)
    res[lost] <- NaN
  }
  out[g] <- res
  out
}

.edwk_r <- function(n, scale, b, alpha, M) {
  n <- .count_rn(n)
  if (n == 0L) return(numeric(0))
  if (!length(scale) || !length(b) || !length(alpha) || !length(M)) {
    warning("NaNs produced", call. = FALSE)
    return(rep(NaN, n))
  }
  ## open-interval uniforms, so neither endpoint of the quantile function is drawn
  u <- stats::runif(n)
  u[u == 0] <- .Machine$double.xmin
  pars <- list(rep_len(scale, n), rep_len(b, n), rep_len(alpha, n), rep_len(M, n))
  out <- suppressWarnings(.edwk_q(u, pars[[1]], pars[[2]], pars[[3]], pars[[4]], TRUE, FALSE))
  z <- .edwk_state(u, pars[[1]], pars[[2]], pars[[3]], pars[[4]])  # warns for invalid rows
  out[z$na] <- NA_real_
  out
}

## log(1 - e^x), x <= 0
.edwk_l1mexp <- function(x) ifelse(x > -log(2), log(-expm1(x)), log1p(-exp(x)))
## L(t) = log(1 - exp(-e^t)), elementwise, each branch on its own elements
.edwk_L <- function(t) {
  out <- t
  i <- which(!is.na(t) & t < -5)
  ## (1 - e^-H)/H = 1 - H/2 + H^2/6 - H^3/24 + H^4/120 for small H
  if (length(i)) {
    H <- exp(t[i])
    out[i] <- t[i] + log1p(-H / 2 + H^2 / 6 - H^3 / 24 + H^4 / 120)
  }
  j <- which(!is.na(t) & t >= -5)
  if (length(j)) out[j] <- .edwk_l1mexp(-exp(t[j]))
  out
}
## D(v) = log(log(1 + e^v)), elementwise
.edwk_D <- function(v) {
  out <- v
  i <- which(!is.na(v) & v < -30)
  if (length(i)) out[i] <- v[i] + log1p(-exp(v[i]) / 2)
  j <- which(!is.na(v) & v > 30)
  if (length(j)) out[j] <- log(v[j] + log1p(exp(-v[j])))
  k <- which(!is.na(v) & v >= -30 & v <= 30)
  if (length(k)) out[k] <- log(log1p(exp(v[k])))
  out
}

## exponents (log s, log b, log alpha) of the 34 derivatives returned by edw_cell_cpp(),
## in its column order (graded lexicographic, as src/egpd_taylor4.h)
.edw_monomials <- function() {
  out <- NULL
  for (d in 1:4) for (a in d:0) for (b in (d - a):0) out <- rbind(out, c(a, b, d - a - b))
  out
}

## ---------------------------------------------------------------- likelihood bundles
## Predictors (log scale, log b, log alpha); the discrete Weibull ("dweibull") ties
## log alpha = log b on every row and has two. The endpoint of family = "kies" is known
## data, likdata$endpoint (length 1 or one per row); EDW has none (M = Inf).

.edwk_M <- function(likdata) {
  M <- likdata$endpoint
  if (is.null(M)) numeric(0) else as.numeric(M)
}
.edwk_split <- function(pars, likdata)
  split(pars, factor(likdata$idpars, levels = seq_along(likdata$X)))

.edw1.d0 <- function(pars, likdata) {
  if (likdata$censored) stop("Censored likelihoods not available for EDW/Kies.")
  edw1d0(.edwk_split(pars, likdata), likdata$X[[1]], likdata$X[[2]], likdata$X[[3]],
         likdata$y[, 1], likdata$dupid, likdata$duplicate, likdata$offsets, .edwk_M(likdata))
}
.edw1.d12 <- function(pars, likdata)
  edw1d12(.edwk_split(pars, likdata), likdata$X[[1]], likdata$X[[2]], likdata$X[[3]],
          likdata$y[, 1], likdata$dupid, likdata$duplicate, likdata$offsets, .edwk_M(likdata))
.edw1.d34 <- function(pars, likdata)
  edw1d34(.edwk_split(pars, likdata), likdata$X[[1]], likdata$X[[2]], likdata$X[[3]],
          likdata$y[, 1], likdata$dupid, likdata$duplicate, likdata$offsets, .edwk_M(likdata))
.dw1.d0 <- function(pars, likdata) {
  if (likdata$censored) stop("Censored likelihoods not available for the discrete Weibull.")
  dw1d0(.edwk_split(pars, likdata), likdata$X[[1]], likdata$X[[2]],
        likdata$y[, 1], likdata$dupid, likdata$duplicate, likdata$offsets, .edwk_M(likdata))
}
.dw1.d12 <- function(pars, likdata)
  dw1d12(.edwk_split(pars, likdata), likdata$X[[1]], likdata$X[[2]],
         likdata$y[, 1], likdata$dupid, likdata$duplicate, likdata$offsets, .edwk_M(likdata))
.dw1.d34 <- function(pars, likdata)
  dw1d34(.edwk_split(pars, likdata), likdata$X[[1]], likdata$X[[2]],
         likdata$y[, 1], likdata$dupid, likdata$duplicate, likdata$offsets, .edwk_M(likdata))

.edw1fns <- list(d0 = .edw1.d0, d120 = .edw1.d12, d340 = .edw1.d34, m = 1,
                 iG = function(v, scale, b, alpha) qedw(v, scale, b, alpha),
                 inits = function(likdata) .edwk_inits(likdata, .edw1fns, tied = FALSE))
.dweibull1fns <- list(d0 = .dw1.d0, d120 = .dw1.d12, d340 = .dw1.d34, m = 1,
                      iG = function(v, scale, b) qedw(v, scale, b, b),
                      inits = function(likdata) .edwk_inits(likdata, .dweibull1fns, tied = TRUE))
.kies1fns <- .edw1fns
.kies1fns$inits <- function(likdata) .edwk_inits(likdata, .kies1fns, tied = FALSE)
.edwk_families <- c("edw", "dweibull", "kies")

## ------------------------------------------------------------------------- starts
##
## Section 7.3 of the specification. A discrete Weibull pilot: at the integer edges
## z = j + 1 the empirical CDF (plotting positions (#{y <= j} + 1/2)/(n + 1), inside
## (0, 1)) satisfies log(-log(1 - F)) = b (log z - log(1 - z/M)) - b log s for the
## discrete Weibull, so a regression on the well-populated interior edges (at least 5
## observations on each side) gives b (slope) and s. It needs a common endpoint (or
## none); with row-specific endpoints, or too few edges, the pilot is a direct
## two-parameter likelihood fit instead. Then b at the pilot and 0.75, 1, 2, 5, 15, each
## with alpha = b and alpha = 1 (b only for the discrete Weibull), and s from a target
## latent median z0 (the midpoint of the median cell, inside the support):
##   s = z0 / (1 - z0/M) * [-log(1 - 2^(-1/kappa))]^(-1/b).
.edwk_pilot <- function(y, M = Inf) {
  y <- y[is.finite(y)]
  n <- length(y)
  common <- length(unique(M)) == 1L
  M1 <- M[1L]
  dw_nll <- function(p) {
    v <- -sum(.edwk_d(y, exp(p[1]), exp(p[2]), exp(p[2]), rep_len(M, n), TRUE))
    if (is.finite(v)) v else 1e20
  }
  if (common) {
    j <- sort(unique(y))
    cnt <- vapply(j, function(k) sum(y <= k), 0)
    keep <- cnt >= 5 & (n - cnt) >= 5 & (j + 1) < M1
    if (sum(keep) >= 2L) {
      z <- j[keep] + 1
      Fh <- (cnt[keep] + 0.5) / (n + 1)
      lz <- log(z) - if (is.finite(M1)) log1p(-z / M1) else 0
      fit <- stats::lm.fit(cbind(1, lz), log(-log1p(-Fh)))
      bh <- unname(fit$coefficients[2])
      if (is.finite(bh) && bh > 0) {
        sh <- exp(-unname(fit$coefficients[1]) / bh)
        if (is.finite(sh) && sh > 0) return(c(scale = sh, b = bh))
      }
    }
  }
  s0 <- (stats::median(y) + 0.5)
  if (common && is.finite(M1)) s0 <- min(s0, M1 / 2)
  o <- tryCatch(stats::optim(c(log(s0), 0), dw_nll), error = function(e) NULL)
  if (is.null(o) || o$value >= 1e20) return(c(scale = s0, b = 1))
  c(scale = exp(o$par[1]), b = exp(o$par[2]))
}

## Latent-median scale for given b and alpha (vectors), target z0 and endpoint M
.edwk_scale_for <- function(b, alpha, z0, M = Inf) {
  kappa <- alpha / b
  ## -log(1 - 2^(-1/kappa)), in logs
  lq <- log(-.edwk_l1mexp(-log(2) / kappa))
  r0 <- if (is.finite(M)) z0 / (1 - z0 / M) else z0
  exp(log(r0) - lq / b)
}

## Starting points on the link scale, c(log s, log b, log alpha) (or the first two),
## of the grid above. `y` the counts, `M` the endpoint per row (or Inf).
.edwk_grid <- function(y, M = Inf, tied = FALSE, pilot = TRUE, bs = c(0.75, 1, 2, 5, 15)) {
  Mr <- if (length(M)) stats::median(M) else Inf
  med <- stats::median(y)
  z0 <- med + 0.5
  if (is.finite(Mr) && z0 >= Mr) z0 <- (med + Mr) / 2
  if (!(z0 > 0)) z0 <- 0.5
  grid <- NULL
  if (pilot) {
    pl <- tryCatch(.edwk_pilot(y, M), error = function(e) NULL)
    if (!is.null(pl)) grid <- rbind(grid, c(log(pl[["scale"]]), log(pl[["b"]]), log(pl[["b"]])))
  }
  for (b in bs) {
    for (a in if (tied) b else unique(c(b, 1))) {
      s <- .edwk_scale_for(b, a, z0, Mr)
      grid <- rbind(grid, c(log(s), log(b), log(a)))
    }
  }
  grid <- grid[apply(is.finite(grid), 1, all), , drop = FALSE]
  if (tied) grid <- grid[, 1:2, drop = FALSE]
  unique(grid)
}

## Default start of egpd() for the three families (likfns$inits): the intercept-only
## model's objective is evaluated at every grid point, the three best are polished by
## Newton steps, and the best polished point is returned (as coefficients of the
## intercept-only start model).
.edwk_inits <- function(likdata, likfns, tied) {
  y <- likdata$y[, 1]
  M <- if (is.null(likdata$endpoint)) Inf else rep_len(likdata$endpoint, length(y))
  ld0 <- .start_model(likdata)
  pinned <- vapply(likdata$X, function(X) !ncol(X) || .is_pinned_block(X), logical(1))
  grid <- .edwk_grid(y, M, tied)
  starts <- lapply(seq_len(nrow(grid)), function(i) {
    b0 <- .start_coefficients(grid[i, ], ld0)
    b0[pinned] <- 0
    b0
  })
  val <- vapply(starts, function(b0) .nllh.nopen(b0, ld0, likfns), 0)
  ord <- order(val)[seq_len(min(3L, sum(val < 1e20)))]
  if (!length(ord))
    stop("no start of the EDW/Kies grid gives a finite log-likelihood on these data; ",
         "supply `inits`", call. = FALSE)
  best <- starts[[ord[1L]]]
  bestv <- val[ord[1L]]
  for (k in ord) {
    f <- tryCatch(.newton_step_inner(starts[[k]], .nllh.nopen, .search.nopen, likdata = ld0,
                                     likfns = likfns, control = likdata$control$inner),
                  error = function(e) NULL)
    if (!is.null(f) && is.finite(f$objective) && f$objective < bestv) {
      best <- as.vector(f$pars)
      bestv <- f$objective
    }
  }
  best
}

## The restart starts of egpd(restarts = TRUE): the default start (NULL: .edwk_inits)
## and the grid without the pilot, as link-scale intercept proposals (.eta_start).
.edwk_restart_starts <- function(y, M, tied) {
  grid <- .edwk_grid(y, M, tied, pilot = FALSE)
  c(list(NULL), lapply(seq_len(nrow(grid)), function(i) .eta_start(grid[i, ])))
}

## The number of columns of the design of a one-sided predictor formula on `data`
## (the b block of a staged start when no free fit gave it).
.edwk_block_cols <- function(f, data, knots = NULL) {
  out <- tryCatch({
    d <- data
    d$.edwk_resp0 <- 0
    G <- mgcv::gam(stats::update(f, .edwk_resp0 ~ .), data = d, knots = knots, fit = FALSE)
    ncol(G$X)
  }, error = function(e) 1L)
  as.integer(out)
}

## ---------------------------------------------------------- known Kies endpoints
##
## kies.args = list(endpoint = <positive number, or the name of a data column>) or
## list(max_count = <non-negative integer, or a column name>), which means M = N + 1.
## Exactly one is required (estimated endpoints are not implemented). Returns the
## policy: type, column (or NULL) and value (scalar, or NULL for a column).
.kies_policy <- function(kies.args) {
  if (!is.list(kies.args))
    stop("`kies.args` must be a list", call. = FALSE)
  unknown <- setdiff(names(kies.args), c("endpoint", "max_count"))
  if (length(unknown))
    stop("unknown `kies.args` element(s): ", paste(unknown, collapse = ", "), call. = FALSE)
  has <- c(endpoint = !is.null(kies.args$endpoint), max_count = !is.null(kies.args$max_count))
  if (sum(has) != 1L)
    stop("family = \"kies\" needs exactly one known endpoint policy: kies.args = ",
         "list(endpoint = M) (a positive number or the name of a data column) or ",
         "list(max_count = N) (M = N + 1). Estimated endpoints are not implemented.",
         call. = FALSE)
  type <- names(has)[has]
  v <- kies.args[[type]]
  if (is.character(v)) {
    if (length(v) != 1L || is.na(v) || !nzchar(v))
      stop(sprintf("`kies.args$%s` must be one column name or one number", type), call. = FALSE)
    return(list(type = type, column = v, value = NULL))
  }
  ok <- is.numeric(v) && length(v) == 1L && !is.na(v) && v > 0 && is.finite(v)
  if (type == "max_count")
    ok <- is.numeric(v) && length(v) == 1L && is.finite(v) && v >= 0 && v == floor(v)
  if (!ok)
    stop(if (type == "endpoint") "`kies.args$endpoint` must be a finite positive number or a column name"
         else "`kies.args$max_count` must be a non-negative integer or a column name", call. = FALSE)
  list(type = type, column = NULL, value = as.numeric(v))
}

## The latent endpoint M of each row of `data` under `policy`; `what` names the data for
## messages. NA where a column value is missing.
.kies_endpoint <- function(policy, data, what = "data") {
  n <- NROW(data)
  if (is.null(policy$column)) {
    v <- rep(policy$value, n)
  } else {
    if (!policy$column %in% names(data))
      stop(sprintf("the Kies %s column '%s' is not in %s", policy$type, policy$column, what),
           call. = FALSE)
    v <- data[[policy$column]]
    if (!is.numeric(v))
      stop(sprintf("the Kies %s column '%s' must be numeric", policy$type, policy$column),
           call. = FALSE)
    v <- as.numeric(v)
    bad <- which(!is.na(v) & (if (policy$type == "endpoint") !(v > 0 & is.finite(v)) else
      !(is.finite(v) & v >= 0 & v == floor(v))))
    if (length(bad))
      stop(sprintf("the Kies %s column '%s' has an invalid value %s in row %d (%s)",
                   policy$type, policy$column, format(v[bad[1]]), bad[1],
                   if (policy$type == "endpoint") "endpoints must be finite and positive"
                   else "maximum counts must be non-negative integers"), call. = FALSE)
  }
  if (policy$type == "max_count") v + 1 else v
}

## Stop if any count is impossible under its known endpoint, naming the row.
.kies_check_support <- function(y, M) {
  bad <- which(!is.na(y) & !is.na(M) & y >= M)
  if (length(bad))
    stop(sprintf(paste0("Kies: the count in row %d (y = %s) is impossible under its known ",
                        "endpoint M = %s (largest possible count N = %s)%s"),
                 bad[1], format(y[bad[1]]), format(M[bad[1]]), format(ceiling(M[bad[1]]) - 1),
                 if (length(bad) > 1) sprintf("; %d rows in all", length(bad)) else ""),
         call. = FALSE)
  invisible(NULL)
}

## The endpoint of each prediction row of a fitted Kies model: the training rows' own
## (in-sample), or from `newdata` (a row-specific column is required there; it is never
## recycled from the training rows).
.kies_predict_endpoint <- function(object, newdata, ndat) {
  pol <- object$kies
  if (missing(newdata) || is.null(newdata)) {
    M <- object$likdata$endpoint
    return(rep_len(as.numeric(M), ndat))
  }
  M <- .kies_endpoint(pol, newdata, "`newdata`")
  if (anyNA(M))
    stop(sprintf("the Kies %s column '%s' is missing in newdata row %d", pol$type, pol$column,
                 which(is.na(M))[1]), call. = FALSE)
  M
}

## Extra response-scale columns: kappa = alpha / b (EDW, Kies), and for Kies the endpoint
## and the largest possible count.
.edwk_response_extra <- function(out, object, newdata, ndat) {
  fam <- object$family
  if (fam %in% c("edw", "kies")) out$kappa <- out$alpha / out$b
  if (fam == "kies") {
    M <- .kies_predict_endpoint(object, newdata, ndat)
    out$endpoint <- M
    out$max_count <- ceiling(M) - 1
  }
  out
}
