## Exact common-endpoint fitting of a negative-shape DEGPD (model 1).
##
## EXACT_ENDPOINT_BRIEF section 3. The model is the DEGPD with G(u) = u^kappa and a
## negative shape, written in its endpoint parameters: M = -sigma/xi (common to all
## rows), a_i = -1/xi_i and kappa_i, with sigma_i = M/a_i. With m the largest count,
## the observed-data likelihood has one interior support switch, at M = m + 1: for
## m < M <= m + 1 the rows at the top count contribute log S(m), for M > m + 1 cell
## differences. It is continuous there, but not differentiable when some a_i <= 1
## (rows at y = m), and of reduced smoothness for a_i <= 2. The fit therefore searches
## the two smooth pieces and the knot separately, with the same objective.

## Linear predictor i (1 = log a, 2 = log kappa) of a design list built by .ep_design.
.ep_lp <- function(beta, D, i) drop(D$X[[i]] %*% beta[D$id[[i]]]) + D$off[[i]]

## The pieces of an egpd() likdata that the endpoint objective needs: design matrices
## expanded to observation order, offsets, coefficient indices and the penalty at the
## smoothing parameters of the fit.
.ep_design <- function(ld) {
  X <- lapply(1:2, function(i) {
    Xi <- ld$X[[i]]
    if (isTRUE(ld$duplicate == 1L)) Xi <- Xi[ld$dupid + 1L, , drop = FALSE]
    Xi
  })
  off <- lapply(1:2, function(i) { o <- ld$offsets[[i]]; if (length(o)) o else 0 })
  np <- length(ld$idpars)
  S <- ld$S
  if (is.null(S) || !length(S)) S <- matrix(0, np, np)
  list(y = as.numeric(ld$y[, 1]), X = X, off = off, np = np, S = as.matrix(S),
       id = lapply(1:2, function(i) which(ld$idpars == i)))
}

## Penalised negative log-likelihood at coefficients beta and endpoint M = B + d, and
## (deriv > 0) its gradient and Hessian in beta, and its derivatives in d (= in M).
.ep_eval <- function(beta, B, d, D, deriv = 0L) {
  la <- .ep_lp(beta, D, 1L); lk <- .ep_lp(beta, D, 2L)
  A <- degpd1_ep_cpp(D$y, B, d, la, lk, as.integer(deriv))
  nll <- sum(A[, 1])
  pen <- 0.5 * sum(beta * drop(D$S %*% beta))
  out <- list(f = nll + pen, nll = nll, pen = pen)
  if (is.na(out$f) || !is.finite(out$f)) {
    out$f <- Inf
    return(out)
  }
  if (deriv > 0) {
    X1 <- D$X[[1]]; X2 <- D$X[[2]]; i1 <- D$id[[1]]; i2 <- D$id[[2]]
    gb <- drop(D$S %*% beta)
    gb[i1] <- gb[i1] + drop(crossprod(X1, A[, 3]))
    gb[i2] <- gb[i2] + drop(crossprod(X2, A[, 4]))
    Hb <- D$S
    Hb[i1, i1] <- Hb[i1, i1] + crossprod(X1, X1 * A[, 8])
    h12 <- crossprod(X1, X2 * A[, 9])
    Hb[i1, i2] <- Hb[i1, i2] + h12
    Hb[i2, i1] <- Hb[i2, i1] + t(h12)
    Hb[i2, i2] <- Hb[i2, i2] + crossprod(X2, X2 * A[, 10])
    hdb <- numeric(D$np)
    hdb[i1] <- drop(crossprod(X1, A[, 6]))
    hdb[i2] <- drop(crossprod(X2, A[, 7]))
    out$gb <- gb; out$Hb <- Hb
    out$gd <- sum(A[, 2]); out$Hdd <- sum(A[, 5]); out$Hdb <- hdb
  }
  out
}

## The endpoint of a candidate coordinate x: candidate "below" (m < M < m + 1) has
## M = m + plogis(x), candidate "above" (M > m + 1) has M = m + 1 + exp(x). The gap
## d = M - B is returned exactly (never as a difference of M and an integer), with
## its first two derivatives in x.
.ep_map <- function(x, side, m) {
  if (side == "below") {
    p <- stats::plogis(x); q <- stats::plogis(-x)
    list(B = m, d = p, d1 = p * q, d2 = p * q * (q - p))
  } else {
    e <- exp(x)
    list(B = m + 1, d = e, d1 = e, d2 = e)
  }
}

## Damped Newton minimisation with an eigenvalue-modified Hessian and backtracking.
## fn(par, deriv) returns list(f, g, H) (g and H only for deriv > 0). Coordinates
## are kept within [lower, upper]; at_bound records a coordinate held there.
.ep_newton <- function(par, fn, maxit = 200L, gtol = 1e-7, lower = -Inf, upper = Inf) {
  clamp <- function(p) pmin(pmax(p, lower), upper)
  par <- clamp(par)
  okd <- function(e) is.finite(e$f) && all(is.finite(e$g)) && all(is.finite(e$H))
  ev <- fn(par, 2L)
  if (!okd(ev))
    return(list(par = par, f = if (is.finite(ev$f)) ev$f else Inf, conv = FALSE, pd = NA,
                iter = 0L, gmax = NA_real_, at_bound = integer(), ev = ev,
                msg = "non-finite objective or derivatives at the start"))
  conv <- FALSE; msg <- "iteration limit"; stall <- 0L
  for (it in seq_len(maxit)) {
    g <- ev$g; H <- (ev$H + t(ev$H)) / 2
    free <- !((par <= lower & g > 0) | (par >= upper & g < 0))
    gmax <- max(abs(g[free]), 0)
    if (!any(free)) { conv <- TRUE; msg <- "held at the bounds"; break }
    eg <- eigen(H[free, free, drop = FALSE], symmetric = TRUE)
    lam <- eg$values; big <- max(abs(lam), 1e-300)
    pd <- all(lam > 1e-10 * big)
    lamm <- pmax(abs(lam), 1e-8 * big)
    step <- numeric(length(par))
    step[free] <- -drop(eg$vectors %*% (crossprod(eg$vectors, g[free]) / lamm))
    dec <- -sum(g * step)
    if (gmax < gtol || (pd && dec < 1e-13)) { conv <- TRUE; msg <- "converged"; break }
    big_step <- max(abs(step))
    if (big_step > 5) step <- step * (5 / big_step)
    dec <- -sum(g * step)
    accepted <- FALSE
    for (dir in 1:2) {
      if (dir == 2L) {                         # steepest descent fallback
        step <- numeric(length(par)); step[free] <- -g[free]
        s <- max(abs(step)); if (s > 1) step <- step / s
        dec <- -sum(g * step)
      }
      t <- 1
      for (k in 1:60) {
        p1 <- clamp(par + t * step)
        e1 <- fn(p1, 0L)
        if (is.finite(e1$f) && e1$f <= ev$f - 1e-4 * t * dec) { accepted <- TRUE; break }
        t <- t / 2
      }
      if (accepted) break
    }
    if (!accepted) {
      conv <- gmax < 1e3 * gtol
      msg <- if (conv) "converged (objective at its resolution)" else "line search failed"
      break
    }
    ## the new point must have finite derivatives (they can overflow next to the
    ## endpoint, where they diverge); otherwise shorten the step further
    e2 <- fn(p1, 2L)
    while (!okd(e2) && t > 1e-12) {
      t <- t / 2
      p1 <- clamp(par + t * step)
      e2 <- fn(p1, 2L)
      if (!(is.finite(e2$f) && e2$f < ev$f)) e2$f <- NA
    }
    if (!okd(e2)) { msg <- "non-finite derivatives"; conv <- gmax < 1e3 * gtol; break }
    df <- ev$f - e2$f
    par <- p1
    ev <- e2
    stall <- if (df <= 1e-13 * (1 + abs(ev$f))) stall + 1L else 0L
    if (stall >= 3L) { conv <- TRUE; msg <- "objective stationary"; break }
  }
  g <- ev$g
  free <- !((par <= lower & g > 0) | (par >= upper & g < 0))
  H <- (ev$H + t(ev$H)) / 2
  lam <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
  list(par = par, f = ev$f, conv = conv, msg = msg, iter = it,
       gmax = max(abs(g[free]), 0), pd = all(lam > 1e-10 * max(abs(lam), 1e-300)),
       at_bound = which(!free | par <= lower | par >= upper), ev = ev)
}

## Inner (profile) fit: penalised NLL minimised over the coefficients at a fixed
## endpoint M = B + d, from each start in `starts`; the best is returned.
.ep_inner <- function(B, d, D, starts, gtol = 1e-7) {
  fn <- function(b, deriv) {
    e <- .ep_eval(b, B, d, D, deriv)
    list(f = e$f, g = e$gb, H = e$Hb)
  }
  best <- NULL; fs <- numeric()
  for (s in starts) {
    if (is.null(s)) next
    r <- .ep_newton(s, fn, gtol = gtol)
    fs <- c(fs, r$f)
    if (is.null(best) || r$f < best$f) best <- r
  }
  best$start_f <- fs
  best
}

## Joint fit of (x, beta) on one side of the knot.
.ep_joint <- function(x0, b0, side, m, D, xlim, gtol = 1e-7) {
  fn <- function(p, deriv) {
    mp <- .ep_map(p[1], side, m)
    e <- .ep_eval(p[-1], mp$B, mp$d, D, deriv)
    if (deriv == 0L || !is.finite(e$f)) return(list(f = e$f))
    g <- c(e$gd * mp$d1, e$gb)
    H <- rbind(c(e$Hdd * mp$d1^2 + e$gd * mp$d2, e$Hdb * mp$d1),
               cbind(e$Hdb * mp$d1, e$Hb))
    list(f = e$f, g = g, H = H)
  }
  .ep_newton(c(x0, b0), fn, gtol = gtol, lower = c(xlim[1], rep(-Inf, length(b0))),
             upper = c(xlim[2], rep(Inf, length(b0))))
}

## A plain start: log a = log(M / mean count), log kappa = 0 in the intercepts.
.ep_fresh_start <- function(D, M) {
  b <- numeric(D$np)
  ic <- .ep_intercepts(D)
  sig <- max(mean(D$y), 0.5)
  if (!is.na(ic[1])) b[ic[1]] <- log(M / sig)
  b
}
## Index (in beta) of the intercept column of each predictor, NA if none.
.ep_intercepts <- function(D) {
  vapply(1:2, function(i) {
    X <- D$X[[i]]
    j <- which(apply(X, 2L, function(v) all(abs(v - 1) < 1e-12)))
    if (length(j)) D$id[[i]][j[1]] else NA_integer_
  }, integer(1))
}
## Shift the log-a intercept with log M, keeping sigma = M/a: the warm start for the
## next endpoint of a profile sweep (the exponential limit has a -> Inf with M/a fixed).
.ep_shift <- function(b, D, M_old, M_new) {
  ic <- .ep_intercepts(D)[1]
  if (!is.na(ic)) b[ic] <- b[ic] + log(M_new) - log(M_old)
  b
}

## Whether a predictor is at an extreme: a_i < exp(-15) (xi_i < -3e6) or kappa_i
## outside exp(+/-15). Large a_i with M large is the exponential limit, reported
## through the profile in M instead.
.ep_extreme <- function(beta, D) {
  la <- .ep_lp(beta, D, 1L); lk <- .ep_lp(beta, D, 2L)
  isTRUE(min(la) < -15 || max(abs(lk)) > 15)
}

## Per-row parameters at coefficients beta and endpoint M = B + d.
.ep_params <- function(beta, B, d, D) {
  a <- exp(.ep_lp(beta, D, 1L)); k <- exp(.ep_lp(beta, D, 2L)); M <- B + d
  data.frame(a = a, kappa = k, xi = -1 / a, sigma = M / a)
}

## One-sided analysis of the knot M = m + 1 at the knot coefficients beta.
## In log-likelihood terms a local maximum needs left >= 0 and right <= 0. The left
## derivative is that of the top-count expression; the right one adds, for each row
## at y = m, the limit of d/de log(1 - S(m + 1)/S(m)) as e = M - m - 1 -> 0+, which
## is 0 for a > 1, -kappa/(M S(m)) for a = 1 and -Inf for a < 1.
.ep_knot_check <- function(beta, m, D, tol, hs = c(1e-8, 1e-6, 1e-4, 1e-2)) {
  B <- m + 1
  e <- .ep_eval(beta, B, 0, D, 2L)
  if (is.null(e$gd)) stop("the knot fit has a non-finite objective", call. = FALSE)
  left <- -e$gd
  top <- which(D$y == m)
  la <- .ep_lp(beta, D, 1L)[top]; lk <- .ep_lp(beta, D, 2L)[top]
  a <- exp(la); k <- exp(lk)
  lS <- -degpd1_ep_cpp(rep(m, length(top)), B, 0, la, lk, 0L)[, 1]
  jump <- ifelse(a < 1, -Inf, ifelse(a == 1, -k / (B * exp(lS)), 0))
  right <- left + sum(jump)
  ## derivatives just right of the knot (smooth side), at the knot coefficients
  near <- vapply(hs, function(h) {
    eh <- .ep_eval(beta, B, h, D, 2L)
    if (is.null(eh$gd)) NA_real_ else -eh$gd
  }, numeric(1))
  ## one-sided profile increments, coefficients re-optimised at M = m + 1 -/+ h
  f0 <- e$f
  inc <- t(vapply(hs, function(h) {
    lo <- .ep_inner(m, 1 - h, D, list(beta))
    hi <- .ep_inner(m + 1, h, D, list(beta))
    c(h = h, left = f0 - lo$f, right = f0 - hi$f)
  }, numeric(3)))
  regime <- if (any(a < 1)) "a < 1 at the top count: divergent one-sided derivative (not locally Lipschitz)" else
    if (any(a == 1)) "a = 1 at the top count: gradient kink" else
      if (any(a < 2)) "1 < a < 2 at the top count: continuous gradient, divergent one-sided curvature" else
        if (any(a == 2)) "a = 2 at the top count: Hessian jump" else
          "a > 2 at the top count: continuous gradient and Hessian"
  list(left = left, right = right, jump = sum(jump), right_near = stats::setNames(near, hs),
       increments = as.data.frame(inc), a_top = range(a), n_top = length(top),
       regime = regime, beta_grad = max(abs(e$gb)),
       local_max = isTRUE(left >= -sqrt(tol)) && isTRUE(right <= sqrt(tol)) &&
         all(inc[, 2:3] <= tol))
}

## Evaluate a profile sweep along candidate coordinates xs (in order), warm-started.
.ep_sweep <- function(xs, side, m, D, b0, M0, extra_start = TRUE) {
  out <- vector("list", length(xs))
  b <- b0; Mprev <- M0
  for (j in seq_along(xs)) {
    mp <- .ep_map(xs[j], side, m); M <- mp$B + mp$d
    st <- list(b, .ep_shift(b, D, Mprev, M))
    if (extra_start && (j == 1L || j == length(xs))) st <- c(st, list(.ep_fresh_start(D, M)))
    r <- .ep_inner(mp$B, mp$d, D, st)
    if (is.finite(r$f)) { b <- r$par; Mprev <- M }
    out[[j]] <- list(x = xs[j], B = mp$B, d = mp$d, M = M, f = r$f, conv = r$conv,
                     gmax = r$gmax, beta = r$par)
  }
  out
}

.ep_table <- function(sw, side) {
  data.frame(side = side, x = vapply(sw, `[[`, 0, "x"), M = vapply(sw, `[[`, 0, "M"),
             gap = vapply(sw, `[[`, 0, "d"), pen.nll = vapply(sw, `[[`, 0, "f"),
             converged = vapply(sw, `[[`, NA, "conv"))
}

## Refine one side: local minima of the profile on the grid are polished by a
## Brent search in x (warm-started profile) and a joint Newton fit of (x, beta).
## Returns the side's best point and its classification.
.ep_refine <- function(sw, side, m, D, xlim, tol) {
  f <- vapply(sw, `[[`, 0, "f"); xs <- vapply(sw, `[[`, 0, "x")
  n <- length(f)
  ## grid order: "below" runs from the knot (x large) towards M -> m+ (x small);
  ## "above" from the knot (x small) towards M -> Inf (x large). Index 1 is next to
  ## the knot in both.
  isloc <- vapply(seq_len(n), function(j)
    (j == 1L || f[j] <= f[j - 1L]) && (j == n || f[j] <= f[j + 1L]), logical(1))
  isloc[!is.finite(f)] <- FALSE
  locs <- which(isloc)
  res <- list()
  for (j in locs) {
    if (j == 1L) {
      res[[length(res) + 1L]] <- list(kind = "knot", f = f[j], x = xs[j], beta = sw[[j]]$beta,
                                      joint = NULL, d = sw[[j]]$d, B = sw[[j]]$B)
      next
    }
    if (j == n) {
      res[[length(res) + 1L]] <- list(kind = "limit", f = f[j], x = xs[j], beta = sw[[j]]$beta,
                                      joint = NULL, d = sw[[j]]$d, B = sw[[j]]$B)
      next
    }
    bwarm <- sw[[j]]$beta
    prof <- function(x) {
      mp <- .ep_map(x, side, m)
      r <- .ep_inner(mp$B, mp$d, D, list(bwarm, sw[[j]]$beta))
      if (is.finite(r$f)) bwarm <<- r$par
      if (is.finite(r$f)) r$f else .Machine$double.xmax
    }
    br <- stats::optimize(prof, sort(xs[c(j - 1L, j + 1L)]), tol = 1e-9)
    mp <- .ep_map(br$minimum, side, m)
    pr <- .ep_inner(mp$B, mp$d, D, list(bwarm, sw[[j]]$beta))
    jt <- .ep_joint(br$minimum, pr$par, side, m, D, xlim)
    use_joint <- is.finite(jt$f) && jt$f < pr$f
    x <- if (use_joint) jt$par[1] else br$minimum
    beta <- if (use_joint) jt$par[-1] else pr$par
    mp <- .ep_map(x, side, m)
    fin <- .ep_eval(beta, mp$B, mp$d, D, 2L)
    gx <- fin$gd * mp$d1
    ## a refinement that ran onto the knot or to the far end is not interior
    kind <- if ((side == "below" && mp$d >= 1 - 1e-12) || (side == "above" && x <= -700)) "knot" else
      if ((side == "below" && x <= xlim[1] + 1) || (side == "above" && x >= xlim[2] - 1e-8)) "limit" else
        "interior"
    res[[length(res) + 1L]] <- list(
      kind = kind, f = fin$f, x = x, beta = beta, B = mp$B, d = mp$d,
      profile.f = pr$f, joint.f = jt$f, joint.conv = jt$conv, joint.pd = jt$pd,
      joint.msg = jt$msg, grad = max(abs(c(gx, fin$gb))),
      at_xbound = 1L %in% jt$at_bound)
  }
  res
}

#' Exact endpoint fits of a negative-shape discrete EGPD (model 1)
#'
#' Fits the DEGPD with \eqn{G(u) = u^\kappa}{G(u) = u^kappa} (\code{ddiscegpd(type = 1)})
#' on its bounded-tail branch \eqn{\xi < 0}{xi < 0}, parameterised by a support
#' endpoint \eqn{M = -\sigma_i/\xi_i}{M = -sigma_i/xi_i} common to all rows, with
#' \eqn{a_i = -1/\xi_i}{a_i = -1/xi_i} and \eqn{\kappa_i}{kappa_i} free to vary with
#' covariates: \eqn{\log a_i}{log a_i} and \eqn{\log\kappa_i}{log kappa_i} are additive
#' predictors, and \eqn{\sigma_i = M/a_i}{sigma_i = M/a_i}. This is an explicit endpoint
#' parameterisation; it is not a reinterpretation of the \code{lsigma}/\code{xi}
#' formulas of \code{\link{egpd}()}, which give each row its own endpoint.
#' With a formula \code{lM} the endpoint itself varies with covariates,
#' \eqn{\log M_i = X_i\beta}{log M_i = X_i beta}, and an active-set solver is used (see
#' the section on covariate-dependent endpoints).
#'
#' With \eqn{m}{m} the largest count, the likelihood is finite only for \eqn{M > m}
#' and has a single interior support switch, at \eqn{M = m + 1}: for
#' \eqn{m < M \le m + 1}{m < M <= m + 1} the rows at the top count contribute
#' \eqn{\log S(m)}{log S(m)}, for \eqn{M > m + 1}{M > m + 1} cell differences. The
#' likelihood is continuous at the switch but, for rows at \eqn{y = m}, not
#' differentiable in \eqn{M} when \eqn{a \le 1}{a <= 1}, with a divergent one-sided
#' curvature for \eqn{1 < a < 2}{1 < a < 2}. Ordinary Newton or REML machinery is then
#' not justified at the switch, so three candidates are fitted with the same likelihood,
#' penalty and smoothing parameters:
#' \describe{
#'   \item{\code{below}}{\eqn{m < M < m + 1}{m < M < m + 1}, with \eqn{M = m +
#'     \mathrm{plogis}(x)}{M = m + plogis(x)};}
#'   \item{\code{above}}{\eqn{M > m + 1}{M > m + 1}, with \eqn{M = m + 1 + e^x}{M = m + 1 + exp(x)};}
#'   \item{\code{knot}}{\eqn{M = m + 1}{M = m + 1} exactly, with all the coefficients
#'     re-optimised there (from several starts, not one side's estimates).}
#' }
#' The gap \eqn{M - m}{M - m} or \eqn{M - m - 1}{M - m - 1} is passed to the exact cell
#' kernel as a separate coordinate, so the support near the endpoint is not decided by
#' the rounding of \eqn{M}. On each side the profile likelihood in \eqn{x} (the
#' coefficients re-optimised by damped Newton, warm-started along the grid) is evaluated
#' on a grid that is extended adaptively towards \eqn{M \to m^+}{M -> m+} and
#' \eqn{M \to \infty}{M -> Inf} while it improves; each local minimum of the penalised
#' negative log-likelihood is refined by a Brent search in \eqn{x} and a joint Newton fit
#' of \eqn{x} and the coefficients. At the knot the one-sided conditions are checked
#' (\code{$knot}): left and right derivatives of the log-likelihood in \eqn{M} (a
#' maximum needs left \eqn{\ge 0}{>= 0} and right \eqn{\le 0}{<= 0}; the right
#' derivative is \eqn{-\infty}{-Inf} when some row at the top count has \eqn{a < 1}),
#' and the change of the profile at \eqn{M = m + 1 \pm h}{M = m + 1 +/- h}.
#'
#' A side whose best point is the end of its grid is a limit, not an estimate:
#' \eqn{M \to m^+}{M -> m+} (with the shapes free to follow) or \eqn{M \to
#' \infty}{M -> Inf}, which with \eqn{M/a}{M/a} fixed is the exponential (\eqn{\xi =
#' 0}{xi = 0}) limit. If such a limit beats every attained candidate the result reports
#' nonattainment (\code{$selected$attained = FALSE}) instead of a finite estimate. A
#' sample of zeros only (\eqn{m = 0}) is not fitted: every \eqn{0 < M \le 1}{0 < M <= 1}
#' gives it probability one, so the endpoint and shapes are not identifiable.
#'
#' With \code{compare = TRUE} the same penalised objective is evaluated for the
#' \eqn{\xi = 0}{xi = 0} model, the positive-shape branch (log shape link) and the
#' unrestricted signed shape (identity link) fitted by \code{\link{egpd}()}, with
#' \code{lsigma} taking the \code{la} formula (\eqn{\log\sigma_i = \log M - \log a_i}{log
#' sigma_i = log M - log a_i}), \code{xi ~ 1} and the same \code{lkappa} formula and
#' smoothing parameters. With \code{la ~ 1} the endpoint model is exactly the
#' negative-shape part of the signed model; with covariates in \code{la} the signed
#' comparators hold the shape (not the endpoint) common, a different model that shares
#' only the \eqn{\xi = 0}{xi = 0} limit.
#'
#' @section Smoothing parameters: A Laplace (REML) approximation is not justified at a
#'   knot of the likelihood, so the smoothing parameters are not selected jointly with
#'   \eqn{M}. They are either supplied (\code{sp}) or selected once by REML
#'   \emph{conditional on} \eqn{M = } \code{sp.endpoint} (default \eqn{m + 1}{m + 1}),
#'   at which the likelihood is a smooth function of the remaining coefficients, and then
#'   held fixed for every candidate and comparator. Candidates are compared by the
#'   penalised log-likelihood at these smoothing parameters (\code{$smoothing}).
#'
#' @section Covariate-dependent endpoints: A formula \code{lM} for \eqn{\log
#'   M_i}{log M_i} (an explicit endpoint parameterisation, not a reinterpretation of the
#'   \code{egpd()} formulas) is fitted by an active-set solver (\code{method =
#'   "active-set"}; \code{"auto"} chooses it whenever \code{lM} is not \code{~ 1}), with
#'   \eqn{\log M_i = X_i\beta}{log M_i = X_i beta}, \eqn{\log a_i = Z_i\gamma}{log a_i =
#'   Z_i gamma}, \eqn{\log\kappa_i = W_i\delta}{log kappa_i = W_i delta} and the
#'   \code{\link{egpd}()} smooths and penalties of all three. For \eqn{y_i > 0} the
#'   likelihood is finite only for \eqn{X_i\beta > \log y_i}{X_i beta > log y_i}; every
#'   row, zeros included, has a support switch on the hyperplane \eqn{X_i\beta = \log(y_i +
#'   1)}{X_i beta = log(y_i + 1)}, across which the objective is continuous with one-sided
#'   derivatives in \eqn{X_i\beta}{X_i beta} that jump by \eqn{J_i \ge 0}{J_i >= 0}
#'   (\eqn{+\infty}{+Inf} for \eqn{a_i < 1}{a_i < 1}, \eqn{\kappa_i/S(y_i)}{kappa_i/S(y_i)}
#'   for \eqn{a_i = 1}{a_i = 1}, 0 for \eqn{a_i > 1}{a_i > 1}). The solver
#'   \itemize{
#'     \item starts from feasible coefficients: the \code{lM} intercept placed above every
#'       count (from several endpoint and shape values, including \eqn{a < 1}{a < 1}),
#'       \code{start} if supplied (raised to feasibility), or, without an intercept, a
#'       phase-1 search (a least-squares fit of the predictor to \eqn{\log(y + 1)}{log(y +
#'       1)}, then Newton on a convex softplus of the constraint violations with a
#'       proximal term);
#'     \item holds active switches exactly on their hyperplanes (rows evaluated with
#'       \eqn{M_i = y_i + 1}{M_i = y_i + 1} exactly) and takes damped Newton steps (exact
#'       Hessian, eigenvalue-modified, step-capped) in the null space of their normals;
#'     \item searches each step piecewise: switch times of the inactive rows along the
#'       direction are sorted and grouped, trial steps stop strictly before the first
#'       feasibility time, one-sided directional derivatives decide whether to stop on a
#'       switch (which then becomes active), cross it, or search inside the piece (Brent),
#'       and the value at the next switch beyond the trial step is compared explicitly;
#'     \item at a stationary point of the reduced problem computes each active switch's
#'       multiplier \eqn{\mu_k}{mu_k} (gradient in \eqn{\beta}{beta} \eqn{= \sum_k \mu_k
#'       X_k}{= sum mu_k X_k}); a local minimum of the penalised negative log-likelihood needs
#'       \eqn{-J_k \le \mu_k \le 0}{-J_k <= mu_k <= 0}, and a violating switch is released to
#'       the side that lowers the objective;
#'     \item searches adjacent active sets (adding nearby switches, releasing or swapping
#'       active ones, \code{control$explore}), since for \eqn{a < 1}{a < 1} every switch
#'       is sticky and there are many local optima;
#'     \item probes the result with one-sided finite increments along directions tangent
#'       to the active hyperplanes, releasing each active switch to either side, and random
#'       directions (\code{control$nrand}); if a probe improves or the iteration fails, a
#'       feasible pattern search over the same directions and the coordinate axes is run
#'       and the active-set iteration restarted.
#'   }
#'   No Clarke-gradient method is used: the one-sided analysis above needs no Lipschitz
#'   condition. The gap \eqn{M_i - c}{M_i - c} (\eqn{c = y_i}{c = y_i} or \eqn{y_i + 1}{y_i +
#'   1}) is formed as \eqn{c\,\mathrm{expm1}(X_i\beta - \log c)}{c expm1(X_i beta - log c)},
#'   exact relative to the rounded predictor up to the rounding of \eqn{\log c}{log c} (a
#'   few ulps of \eqn{M_i}{M_i}); active rows are evaluated exactly on their switch, and
#'   \code{$logLik.unsnapped} gives the value at the rounded coefficients. The exponential
#'   limit (\eqn{M}{M} and \eqn{a}{a} to infinity with \eqn{\sigma = M/a}{sigma = M/a}
#'   fixed) is checked along the ray of the two intercepts and reported as nonattainment
#'   when the objective is best at its far end. With \code{lM ~ 1} the active-set solver
#'   reproduces the common-endpoint profile fit.
#'
#'   Smoothing parameters are held fixed: supplied (\code{sp}), or from the REML fit of
#'   the regular exponential (\eqn{\xi = 0}{xi = 0}) model with \code{lsigma} taking the
#'   \code{lM} formula (with a common \eqn{a}{a}, \eqn{\log M_i = \log\sigma_i + \log
#'   a}{log M_i = log sigma_i + log a} has the same smooth). Smooths in \code{la} need
#'   \code{sp}. With \code{la ~ 1} the model is the identity-link \code{\link{egpd}()} DEGPD
#'   with \code{lsigma} taking the \code{lM} formula and \code{xi ~ 1}, restricted to
#'   \eqn{\xi < 0}{xi < 0}: at the same \code{sp} the two share one penalised objective.
#'
#'   \code{shape.restriction = "C2"} or \code{"C4"} restricts \eqn{a > 2}{a > 2} or
#'   \eqn{a > 4}{a > 4} (the \code{la} predictor is then \eqn{\log(a - 2)}{log(a - 2)} or
#'   \eqn{\log(a - 4)}{log(a - 4)}), for a likelihood with continuous derivatives through
#'   order 2 or 4. This excludes part of the model and is reported as a model restriction;
#'   when the fitted \eqn{a} runs to the bound the restriction binds
#'   (\code{$restriction.binding}, and a note), and the fit is the boundary of the
#'   restricted model.
#'
#' @section Uncertainty: No inverse-Hessian standard errors are given: at a knot
#'   solution the likelihood is not differentiable in \eqn{M}, and near it the Hessian
#'   need not describe the uncertainty. For a common endpoint,
#'   \code{\link[=confint.degpd_endpoint]{confint}()} gives profile-likelihood intervals
#'   for \eqn{M}, with a chi-squared or a parametric-bootstrap (full refits) critical
#'   value, and flags for bounds at the feasibility boundary or at infinity. Their
#'   coverage at and near integer endpoints was checked by simulation (see
#'   \code{vignette("degpd-endpoint")}); the chi-squared calibration is not justified in
#'   general for this non-regular problem.
#'
#' @param formula a list of two formulas, for \code{la} (\eqn{\log a}{log a}, \eqn{a =
#'   -1/\xi}{a = -1/xi}) and \code{lkappa} (\eqn{\log\kappa}{log kappa}), in that order
#'   or named. One of them carries the count response. Smooth terms as in
#'   \code{\link{egpd}()}.
#' @param data a data frame.
#' @param sp optional smoothing parameters, as for \code{\link{egpd}()}.
#' @param sp.endpoint the endpoint \eqn{M > m} at which smoothing parameters are
#'   selected when \code{sp} is not supplied (default \eqn{m + 1}{m + 1}; profile
#'   method only).
#' @param knots optional knots, as for \code{\link{egpd}()}.
#' @param compare logical: fit the signed-shape comparators (see Details; profile method
#'   only).
#' @param tol tolerance on the penalised log-likelihood for comparing candidates and
#'   for the one-sided increments at the knot (for the active-set solver: the largest
#'   probe increase accepted at a local optimum).
#' @param xmax the profile grids extend to \eqn{M - m = \mathrm{plogis}(-x_{max})}{M - m
#'   = plogis(-xmax)} below the knot and \eqn{M = m + 1 + e^{x_{max}}}{M = m + 1 + exp(xmax)}
#'   above it before adaptive extension (which goes at most to gaps of 1e-300 and to
#'   \eqn{M = 10^{15}(m + 1)}{M = 1e15 (m + 1)}; profile method only).
#' @param trace logical: print progress.
#' @param method \code{"profile"} (the common-endpoint fit, \code{lM ~ 1}),
#'   \code{"active-set"} (covariate-dependent endpoints; also usable with \code{lM ~ 1}),
#'   or \code{"auto"}: \code{"profile"} when \code{lM} is absent or \code{~ 1} and there is
#'   no shape restriction, otherwise \code{"active-set"}.
#' @param start optional starting coefficients for the active-set solver: a named list
#'   (\code{lM}, \code{la}, \code{lkappa}) of coefficient vectors in design order, or one
#'   vector. An infeasible start has its endpoint predictor raised to feasibility.
#' @param shape.restriction \code{"none"} (default), \code{"C2"} (\eqn{a > 2}{a > 2}) or
#'   \code{"C4"} (\eqn{a > 4}{a > 4}); active-set solver only.
#' @param control active-set solver settings: \code{nrand} (random probe directions,
#'   default 20), \code{explore} (inactive switches tried by the adjacent active-set
#'   search, default 20; 0 disables it) and \code{maxit} (Newton iterations per run,
#'   default 300).
#'
#' @return With \code{method = "active-set"}, an object of class
#'   \code{"degpd_endpoint_gam"}: a list with \code{status}, \code{coefficients} (by
#'   predictor), \code{params} (per row: \code{M}, its representation \code{B + gap},
#'   \code{a}, \code{kappa}, \code{xi}, \code{sigma}, \code{side} of the row's switch --
#'   \code{"below"}, \code{"switch"} or \code{"above"} -- and \code{slack} \eqn{= \log M_i
#'   - \log y_i}{= log M_i - log y_i}), \code{logLik} and \code{pen.logLik} (active rows
#'   exactly on their switch) and their \code{unsnapped} versions, \code{attained} and
#'   \code{limit}, \code{restriction.binding} (with a shape restriction: whether the
#'   fitted \eqn{a} is within 1e-4 of its bound, i.e. the restriction binds),
#'   \code{active} (the active switches: rows, count, shape range,
#'   multiplier \code{mu}, jump \code{J}, left derivative, whether the one-sided
#'   condition holds), \code{near.switch} and \code{near.feasibility} (rows within 1e-6
#'   of a switch or of the feasibility boundary), \code{stationarity} (reduced gradient,
#'   multiplier test, probe summary and table, the largest log-likelihood increase found
#'   by a probe, and \code{local.optimum}), \code{exponential.ray}, \code{convergence}
#'   (status, iterations, evaluations, evaluations at infeasible points, which the solver
#'   never makes, probe points skipped as infeasible, the smallest slack along the path,
#'   fallback rounds, Newton trace), \code{starts} (the result from each start),
#'   \code{smoothing}, \code{restrictions} (model and numerical) and \code{notes}.
#'   Otherwise an object of class \code{"degpd_endpoint"}: a list with
#'   \item{status}{\code{"fitted"} or \code{"all_zero"}.}
#'   \item{m}{the largest count.}
#'   \item{candidates}{a data frame with one row per candidate (\code{below},
#'     \code{knot}, \code{above}): its classification (\code{interior}, \code{knot},
#'     \code{limit}), endpoint \code{M} and exact gap, penalised and unpenalised
#'     log-likelihood, whether it is attained, gradient and convergence diagnostics.}
#'   \item{selected}{the selected candidate: \code{candidate}, \code{attained},
#'     \code{M}, \code{B} and \code{gap} (\eqn{M = B + gap}{M = B + gap}),
#'     \code{coefficients} by predictor (and \code{beta}, the coefficient vector),
#'     per-row parameters \code{params} (\code{a},
#'     \code{kappa}, \code{xi}, \code{sigma}, usable with \code{\link{ddiscegpd}(type =
#'     1)}), \code{logLik} and \code{pen.logLik}. When a limit beats every attained
#'     candidate, \code{attained} is \code{FALSE} and the parameters are those of the
#'     last profile point, which is not an estimate.}
#'   \item{knot}{the one-sided analysis at \eqn{M = m + 1}{M = m + 1}: \code{left} and
#'     \code{right} derivatives of the log-likelihood in \eqn{M}, the derivatives just
#'     right of the knot, the profile increments, the range of \eqn{a} at the top count
#'     and the resulting regularity class, and \code{local_max}.}
#'   \item{limits}{the behaviour of the profile at \eqn{M \to m^+}{M -> m+}
#'     (\code{below}) and \eqn{M \to \infty}{M -> Inf} (\code{above}): whether the far
#'     end of the grid is the best point of that side (\code{best.at.end}), whether the
#'     last extension step still improved by more than \code{tol} (\code{improving}),
#'     the last gap or endpoint and its penalised log-likelihood, and the range of
#'     \eqn{a}{a} (below) or \eqn{\sigma = M/a}{sigma = M/a} (above) there.}
#'   \item{profile}{the profile grid (penalised NLL by side, \code{x}, \code{M}, gap).}
#'   \item{comparison}{with \code{compare = TRUE}, the penalised and unpenalised
#'     log-likelihood of the \eqn{\xi = 0}{xi = 0}, positive-shape and signed-shape
#'     fits next to the endpoint model.}
#'   \item{smoothing}{\code{method}, \code{sp} and a note.}
#'   \item{restrictions}{the model and numerical restrictions of the search.}
#'   \item{notes}{messages (nonattainment, ties, no standard errors, no global
#'     guarantee).}
#'   \item{design, knots}{the model matrices, penalty and knots, used by
#'     \code{confint()}.}
#'
#' @examples
#' \donttest{
#' set.seed(1)
#' n <- 300
#' x <- runif(n)
#' y <- rdiscegpd(n, sigma = 12 / 2.5, xi = -1 / 2.5, kappa = exp(0.3 + x), type = 1)
#' fit <- degpd_endpoint(list(la = y ~ 1, lkappa = ~ x), data.frame(y = y, x = x))
#' fit
#' ## an endpoint that depends on a covariate: log M = b0 + b1 x
#' y2 <- rdiscegpd(n, sigma = exp(log(15) + 0.8 * x) / 0.7, xi = -1 / 0.7, kappa = 1.5,
#'                 type = 1)
#' fit2 <- degpd_endpoint(list(lM = y ~ x, la = ~ 1, lkappa = ~ 1),
#'                        data.frame(y = y2, x = x))
#' fit2
#' fit2$active
#' }
#' @seealso \code{\link{egpd}}, \code{\link{degpd_screen}}, \code{\link{ddiscegpd}}
#' @export
degpd_endpoint <- function(formula, data, sp = NULL, sp.endpoint = NULL, knots = NULL,
                           compare = TRUE, tol = 1e-6, xmax = 30, trace = FALSE,
                           method = c("auto", "profile", "active-set"), start = NULL,
                           shape.restriction = c("none", "C2", "C4"), control = list()) {
  cl <- match.call()
  method <- match.arg(method)
  shape.restriction <- match.arg(shape.restriction)
  if (inherits(formula, "formula") || !is.list(formula) || !(length(formula) %in% 2:3))
    stop("`formula` must be a list of two formulas (la: log a, a = -1/xi; lkappa) or three ",
         "(lM: log M; la; lkappa)", call. = FALSE)
  nm <- names(formula)
  pnames <- if (length(formula) == 3L) c("lM", "la", "lkappa") else c("la", "lkappa")
  if (!is.null(nm) && all(nzchar(nm))) {
    if (length(formula) == 2L && setequal(nm, c("lM", "la")))
      stop("`formula` must include lkappa", call. = FALSE)
    if (length(formula) == 2L && !setequal(nm, pnames))
      stop("`formula` names must be \"la\" and \"lkappa\" (and optionally \"lM\")", call. = FALSE)
    if (length(formula) == 3L && !setequal(nm, pnames))
      stop("`formula` names must be \"lM\", \"la\" and \"lkappa\"", call. = FALSE)
    formula <- formula[pnames]
  }
  names(formula) <- pnames
  has_lhs <- vapply(formula, function(f) length(f) == 3L, logical(1))
  if (sum(has_lhs) != 1L)
    stop("exactly one formula must carry the count response", call. = FALSE)
  resp <- formula[[which(has_lhs)]][[2L]]
  rhs <- function(f) if (length(f) == 3L) f[[3L]] else f[[2L]]
  if (!is.numeric(tol) || length(tol) != 1L || !(tol > 0))
    stop("`tol` must be a positive number", call. = FALSE)
  ## an endpoint formula other than ~ 1 (or a shape restriction) needs the active-set
  ## solver; lM ~ 1 is the common endpoint of the profile method
  lM_common <- is.null(formula$lM) ||
    identical(attr(stats::terms(formula$lM), "term.labels"), character()) &&
    attr(stats::terms(formula$lM), "intercept") == 1L &&
    is.null(attr(stats::terms(formula$lM), "offset"))
  if (method == "auto")
    method <- if (lM_common && shape.restriction == "none") "profile" else "active-set"
  if (method == "profile" && !lM_common)
    stop("method = \"profile\" fits a common endpoint: the lM formula must be ~ 1", call. = FALSE)
  if (method == "profile" && shape.restriction != "none")
    stop("`shape.restriction` needs method = \"active-set\"", call. = FALSE)
  if (method == "active-set") {
    fl <- list(
      lM = stats::as.formula(call("~", resp, if (is.null(formula$lM)) 1 else rhs(formula$lM)),
                             env = if (is.null(formula$lM)) environment(formula$la) else
                               environment(formula$lM)),
      la = stats::as.formula(call("~", rhs(formula$la)), env = environment(formula$la)),
      lkappa = stats::as.formula(call("~", rhs(formula$lkappa)), env = environment(formula$lkappa)))
    return(.degpd_endpoint_gam(fl, data, sp = sp, knots = knots, start = start,
                               shape.restriction = shape.restriction, tol = tol,
                               control = control, trace = trace, cl = cl))
  }
  if (!is.null(start)) warning("`start` is ignored by method = \"profile\"", call. = FALSE)
  formula <- list(
    la = stats::as.formula(call("~", resp, rhs(formula$la)), env = environment(formula$la)),
    lkappa = stats::as.formula(call("~", rhs(formula$lkappa)), env = environment(formula$lkappa)))

  yall <- eval(resp, data, environment(formula$la))
  yobs <- yall[!is.na(yall)]
  if (!is.numeric(yobs) || any(yobs < 0) || any(yobs != floor(yobs)) || any(!is.finite(yobs)))
    stop("the response must be nonnegative integer counts", call. = FALSE)
  m <- max(yobs)
  notes <- character()
  restrictions <- list(
    model = c("model 1 (G(u) = u^kappa) only",
              "negative shape branch: xi_i = -1/a_i < 0 with a common endpoint M (comparators cover xi >= 0)",
              "covariates enter log a and log kappa only; sigma_i = M/a_i"))

  if (m == 0) {
    out <- list(status = "all_zero", call = cl, m = 0, n = length(yobs),
                notes = paste("All counts are zero: every endpoint 0 < M <= 1 gives P(Y = 0) = 1,",
                              "the supremum of the likelihood, for any shape and kappa, and M > 1",
                              "approaches it as the scale shrinks. The endpoint and the shapes are",
                              "not identifiable; no fit is returned."),
                restrictions = restrictions)
    class(out) <- "degpd_endpoint"
    return(out)
  }

  ## ---- setup, and the smoothing parameters (conditional REML at a fixed endpoint) --
  Mref <- if (is.null(sp.endpoint)) m + 1 else sp.endpoint
  if (!is.numeric(Mref) || length(Mref) != 1L || !is.finite(Mref) || Mref <= m)
    stop("`sp.endpoint` must be a single number above the largest count", call. = FALSE)
  Bref <- if (Mref < m + 1) m else m + 1
  dref <- Mref - Bref
  fixed_fns <- function(B, d) list(
    d0 = function(pars, ld) {
      D <- .ep_design(ld)
      sum(degpd1_ep_cpp(D$y, B, d, .ep_lp(pars, D, 1L), .ep_lp(pars, D, 2L), 0L)[, 1])
    },
    d120 = function(pars, ld) {
      D <- .ep_design(ld)
      A <- degpd1_ep_cpp(D$y, B, d, .ep_lp(pars, D, 1L), .ep_lp(pars, D, 2L), 2L)
      out <- A[, c(3, 4, 8, 9, 10), drop = FALSE]
      out[!is.finite(out)] <- 0
      out
    },
    unlink = list(exp, exp))
  warns <- character()
  ref <- withCallingHandlers(
    egpd(formula, data, family = "custom", custom.fns = fixed_fns(Bref, dref), sp = sp,
         knots = knots, restarts = FALSE),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  D <- .ep_design(ref$likdata)
  if (length(D$y) != length(yobs))
    notes <- c(notes, sprintf("%d rows with missing values were dropped", length(yobs) - length(D$y)))
  m <- max(D$y)
  has_pen <- any(D$S != 0)
  smoothing <- list(
    method = if (!has_pen) "none (no penalised terms)" else if (!is.null(sp)) "supplied" else
      sprintf("REML conditional on M = %s, then held fixed", format(Mref, digits = 15)),
    sp = ref$sp, reference.endpoint = Mref,
    note = paste("The same smoothing parameters and penalty are used for every candidate and",
                 "comparator, which are compared by penalised log-likelihood. They are not",
                 "selected jointly with M: a Laplace/REML approximation is not justified at",
                 "the knot M = m + 1."))
  if (length(warns)) smoothing$reference.warnings <- unique(warns)
  b_ref <- as.vector(ref$coefficients)
  if (trace) message("degpd_endpoint: m = ", m, ", ", D$np, " coefficients")

  ## ---- the knot: M = m + 1 exactly, coefficients from several starts --------------
  knot_starts <- list(b_ref, .ep_fresh_start(D, m + 1), .ep_shift(b_ref, D, Mref, m + 1))
  kfit <- .ep_inner(m + 1, 0, D, knot_starts)

  ## ---- profile sweeps on both sides, warm-started from the knot --------------------
  xs_below <- c(36, 30, 25, 20, 16, 12, 9, 7, 5, 4, 3, 2, 1, 0, -1, -2, -3, -4, -5,
                -7, -9, -12, -16, -20, -25, -xmax)
  xs_below <- unique(xs_below[xs_below >= -xmax])
  top_above <- log(1e6 * (m + 1))
  xs_above <- c(-xmax, -25, -20, -16, -12, -9, -7, -5, -4, -3, -2, -1.5, -1, -0.5,
                seq(0, top_above, by = 0.5), top_above)
  xs_above <- unique(xs_above[xs_above >= -xmax])
  sw_below <- .ep_sweep(xs_below, "below", m, D, kfit$par, m + 1)
  sw_above <- .ep_sweep(xs_above, "above", m, D, kfit$par, m + 1)
  ## the knot-side grid ends are compared with the knot value
  ## adaptive extension while the far end keeps improving
  extend <- function(sw, side, step, limit) {
    repeat {
      n <- length(sw); f <- vapply(sw, `[[`, 0, "f")
      if (n < 2L || !(f[n] < f[n - 1L] - tol)) break
      xn <- sw[[n]]$x + step
      if ((step < 0 && xn < limit) || (step > 0 && xn > limit)) break
      sw <- c(sw, .ep_sweep(xn, side, m, D, sw[[n]]$beta, sw[[n]]$M, extra_start = TRUE))
    }
    sw
  }
  sw_below <- extend(sw_below, "below", -25, stats::qlogis(1e-300))
  sw_above <- extend(sw_above, "above", 2, log(1e15 * (m + 1)))
  profile <- rbind(.ep_table(rev(sw_below), "below"),
                   data.frame(side = "knot", x = NA_real_, M = m + 1, gap = 0,
                              pen.nll = kfit$f, converged = kfit$conv),
                   .ep_table(sw_above, "above"))

  ## ---- refine each side ------------------------------------------------------------
  ## prepend the knot so that a side whose profile falls towards the knot is
  ## classified as reaching it
  knot_pt <- function(side) list(x = if (side == "below") 36.7 else -700, B = m + 1, d = 0,
                                 M = m + 1, f = kfit$f, conv = kfit$conv, gmax = kfit$gmax,
                                 beta = kfit$par)
  ref_below <- .ep_refine(c(list(knot_pt("below")), sw_below), "below", m, D,
                          c(-745, 36.7), tol)
  ref_above <- .ep_refine(c(list(knot_pt("above")), sw_above), "above", m, D,
                          c(-745, log(1e15 * (m + 1))), tol)

  ## ---- candidates --------------------------------------------------------------------
  side_summary <- function(res, side) {
    if (!length(res)) stop("no finite profile value on the ", side, " side", call. = FALSE)
    fs <- vapply(res, `[[`, 0, "f")
    int <- Filter(function(r) r$kind == "interior", res)
    lim <- Filter(function(r) r$kind == "limit", res)
    best_int <- if (length(int)) int[[which.min(vapply(int, `[[`, 0, "f"))]] else NULL
    best <- res[[which.min(fs)]]
    list(best = best, interior = best_int, limit = if (length(lim)) lim[[1]] else NULL,
         n_local = length(res))
  }
  sb <- side_summary(ref_below, "below"); sa <- side_summary(ref_above, "above")
  cand_row <- function(name, r, attained, kind) {
    if (is.null(r)) return(NULL)
    e <- .ep_eval(r$beta, r$B, r$d, D, 2L)
    data.frame(candidate = name, class = kind, attained = attained, M = r$B + r$d,
               B = r$B, gap = r$d, pen.logLik = -e$f, logLik = -e$nll,
               grad = if (is.null(r$grad)) NA_real_ else r$grad,
               joint.converged = if (is.null(r$joint.conv)) NA else r$joint.conv,
               profile.vs.joint = if (is.null(r$profile.f)) NA_real_ else r$profile.f - r$joint.f,
               nuisance.extreme = .ep_extreme(r$beta, D), stringsAsFactors = FALSE)
  }
  ke <- .ep_eval(kfit$par, m + 1, 0, D, 2L)
  rows <- list(
    if (!is.null(sb$interior)) cand_row("below", sb$interior, TRUE, "interior") else
      if (sb$best$kind == "limit") cand_row("below", sb$best, FALSE, "limit M -> m+") else
        data.frame(candidate = "below", class = "reaches knot", attained = FALSE,
                   M = m + 1, B = m + 1, gap = 0, pen.logLik = -kfit$f, logLik = -ke$nll,
                   grad = NA_real_, joint.converged = NA, profile.vs.joint = NA_real_,
                   nuisance.extreme = .ep_extreme(kfit$par, D)),
    data.frame(candidate = "knot", class = "knot", attained = TRUE, M = m + 1, B = m + 1,
               gap = 0, pen.logLik = -kfit$f, logLik = -ke$nll, grad = kfit$gmax,
               joint.converged = kfit$conv, profile.vs.joint = NA_real_,
               nuisance.extreme = .ep_extreme(kfit$par, D)),
    if (!is.null(sa$interior)) cand_row("above", sa$interior, TRUE, "interior") else
      if (sa$best$kind == "limit") cand_row("above", sa$best, FALSE, "limit M -> Inf") else
        data.frame(candidate = "above", class = "reaches knot", attained = FALSE,
                   M = m + 1, B = m + 1, gap = 0, pen.logLik = -kfit$f, logLik = -ke$nll,
                   grad = NA_real_, joint.converged = NA, profile.vs.joint = NA_real_,
                   nuisance.extreme = .ep_extreme(kfit$par, D)))
  candidates <- do.call(rbind, rows)
  rownames(candidates) <- NULL
  ## a side with an interior local optimum and a better limit
  lim_rows <- list()
  if (!is.null(sb$interior) && !is.null(sb$limit) && sb$limit$f < sb$interior$f - tol)
    lim_rows <- c(lim_rows, list(cand_row("below (limit)", sb$limit, FALSE, "limit M -> m+")))
  if (!is.null(sa$interior) && !is.null(sa$limit) && sa$limit$f < sa$interior$f - tol)
    lim_rows <- c(lim_rows, list(cand_row("above (limit)", sa$limit, FALSE, "limit M -> Inf")))
  if (length(lim_rows)) candidates <- rbind(candidates, do.call(rbind, lim_rows))

  ## ---- knot analysis ---------------------------------------------------------------
  knot <- .ep_knot_check(kfit$par, m, D, tol)

  ## ---- selection -------------------------------------------------------------------
  ## A candidate whose shape predictors run to an extreme is a limit in the nuisance
  ## parameters, not an attained optimum.
  ext <- candidates$nuisance.extreme & candidates$attained
  candidates$attained[ext] <- FALSE
  candidates$class[ext] <- paste0(candidates$class[ext], ", nuisance limit")
  pick_beta <- function(name) {
    switch(name, knot = kfit$par,
           below = if (!is.null(sb$interior)) sb$interior$beta else sb$best$beta,
           above = if (!is.null(sa$interior)) sa$interior$beta else sa$best$beta,
           "below (limit)" = sb$limit$beta, "above (limit)" = sa$limit$beta)
  }
  mk_sel <- function(row, attained) {
    beta <- pick_beta(row$candidate)
    co <- lapply(1:2, function(i) stats::setNames(beta[D$id[[i]]], colnames(D$X[[i]])))
    names(co) <- c("la", "lkappa")
    list(candidate = row$candidate, class = row$class, attained = attained,
         M = row$M, B = row$B, gap = row$gap, coefficients = co, beta = beta,
         params = .ep_params(beta, row$B, row$gap, D),
         logLik = row$logLik, pen.logLik = row$pen.logLik)
  }
  att <- candidates[candidates$attained, , drop = FALSE]
  lim <- candidates[!candidates$attained & grepl("limit", candidates$class), , drop = FALSE]
  if (nrow(att)) {
    best_att <- att[which.max(att$pen.logLik), ]
    beat <- lim[lim$pen.logLik > best_att$pen.logLik + tol, , drop = FALSE]
  } else {
    best_att <- NULL
    beat <- if (nrow(lim)) lim else candidates
  }
  if (nrow(beat)) {
    lb <- beat[which.max(beat$pen.logLik), ]
    selected <- mk_sel(lb, FALSE)
    notes <- c(notes, sprintf(paste(
      "Nonattainment: the penalised log-likelihood is largest in a limit (%s, %s: %.6f),",
      "%s. There is no finite maximiser in the common-endpoint negative-shape model;",
      "the parameters reported are those of the last point of the search and are not an",
      "estimate."), lb$candidate, lb$class, lb$pen.logLik,
      if (is.null(best_att)) "and no candidate is attained" else
        sprintf("better than the best attained candidate (%s) by %.3g", best_att$candidate,
                lb$pen.logLik - best_att$pen.logLik)))
  } else {
    selected <- mk_sel(best_att, TRUE)
  }
  if (!is.null(best_att)) {
    ties <- att[att$candidate != best_att$candidate &
                  att$pen.logLik > best_att$pen.logLik - tol & abs(att$M - best_att$M) > 1e-6, ]
    if (nrow(ties))
      notes <- c(notes, paste("Several candidates attain the best penalised log-likelihood within",
                              "`tol` at different endpoints:", paste(ties$candidate, collapse = ", "),
                              "(the endpoint is not identified to that precision)."))
  }
  if (isTRUE(candidates$nuisance.extreme[candidates$candidate == selected$candidate]))
    notes <- c(notes, paste("Nuisance limit: at the selected candidate some a_i or kappa_i is at",
                            "an extreme (log a < -15 or |log kappa| > 15), i.e. the likelihood is",
                            "approached as a shape parameter tends to 0 or Inf. This is nonattainment",
                            "in the shape parameters, and the endpoint is not identified by it."))
  if (selected$candidate == "knot") {
    notes <- c(notes, paste0("The selected endpoint is the knot M = m + 1. ",
      if (knot$local_max) "The one-sided conditions hold (left >= 0, right <= 0, and the profile does not improve at M = m + 1 +/- h)."
      else "The one-sided conditions do NOT all hold: see $knot."))
  }
  if (any(!candidates$attained & candidates$class == "reaches knot"))
    notes <- c(notes, paste("A side whose profile rises monotonically to the knot has no interior",
                            "optimum; its supremum is the knot value."))
  far_best <- function(sw, kf) {
    f <- vapply(sw, `[[`, 0, "f")
    isTRUE(f[length(f)] <= min(c(f, kf)))
  }
  limits <- list(
    below = list(best.at.end = far_best(sw_below, kfit$f),
                 last.gap = sw_below[[length(sw_below)]]$d,
                 last.pen.logLik = -sw_below[[length(sw_below)]]$f,
                 improving = length(sw_below) > 1L &&
                   sw_below[[length(sw_below)]]$f < sw_below[[length(sw_below) - 1L]]$f - tol,
                 a.range = range(exp(.ep_lp(sw_below[[length(sw_below)]]$beta, D, 1L)))),
    above = list(best.at.end = far_best(sw_above, kfit$f),
                 last.M = sw_above[[length(sw_above)]]$M,
                 last.pen.logLik = -sw_above[[length(sw_above)]]$f,
                 improving = length(sw_above) > 1L &&
                   sw_above[[length(sw_above)]]$f < sw_above[[length(sw_above) - 1L]]$f - tol,
                 sigma.range = range(sw_above[[length(sw_above)]]$M /
                                       exp(.ep_lp(sw_above[[length(sw_above)]]$beta, D, 1L)))))

  ## ---- signed-shape comparison ----------------------------------------------------
  comparison <- NULL
  if (isTRUE(compare)) {
    fsig <- list(lsigma = formula$la, xi = ~ 1, lkappa = formula$lkappa)
    spc <- if (has_pen) ref$sp else NULL
    one <- function(label, args) {
      w <- character()
      f <- tryCatch(withCallingHandlers(
        do.call(egpd, c(list(fsig, data, family = "degpd", sp = spc, knots = knots), args)),
        warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") }),
        error = function(e) e)
      if (inherits(f, "error"))
        return(data.frame(model = label, pen.logLik = NA_real_, logLik = NA_real_, xi = NA_real_,
                          converged = FALSE, note = conditionMessage(f)))
      xi <- unique(signif(predict(f, type = "response")$shape, 8))
      pl <- if (is.null(f$likdata$S) || !length(f$likdata$S)) as.numeric(f$logLik) else .pen_loglik(f)
      data.frame(model = label, pen.logLik = pl, logLik = as.numeric(f$logLik),
                 xi = if (length(xi) == 1L) xi else NA_real_,
                 converged = isTRUE(f$convergence == 0L),
                 note = paste(unique(substr(w, 1, 120)), collapse = " | "))
    }
    comparison <- rbind(
      data.frame(model = "xi < 0, common endpoint (this fit)", pen.logLik = selected$pen.logLik,
                 logLik = selected$logLik,
                 xi = if (length(unique(selected$params$xi)) == 1L) selected$params$xi[1] else NA_real_,
                 converged = TRUE,
                 note = if (selected$attained) selected$candidate else "not attained (limit)"),
      one("xi = 0", list(degpd.args = list(m = 1, link = "identity"), fixed = list(xi = 0),
                         restarts = FALSE)),
      one("xi > 0 (log link)", list(degpd.args = list(m = 1))),
      one("signed xi (identity link)", list(degpd.args = list(m = 1, link = "identity"))))
    best_other <- suppressWarnings(max(comparison$pen.logLik[-1], na.rm = TRUE))
    if (is.finite(best_other) && best_other > selected$pen.logLik + tol)
      notes <- c(notes, sprintf(paste("A comparator beats the negative-shape common-endpoint model",
                                      "by %.4g in penalised log-likelihood (see $comparison)."),
                                best_other - selected$pen.logLik))
  }
  notes <- c(notes, paste("Candidates are local searches (grids, multiple starts, Newton);",
                          "their agreement does not establish a global optimum."),
             "No inverse-Hessian standard errors are given (non-differentiable at the knot).")
  restrictions$numerical <- c(
    sprintf("profile grid below the knot down to M - m = %.3g (adaptively extended to 1e-300)",
            stats::plogis(-xmax)),
    sprintf("profile grid above the knot up to M = %.3g (adaptively extended to 1e15 (m + 1))",
            m + 1 + exp(top_above)),
    sprintf("objective comparisons and knot increments at tolerance %g", tol))

  out <- list(status = "fitted", call = cl, formula = formula, m = m, n = length(D$y),
              candidates = candidates, selected = selected, knot = knot, limits = limits,
              profile = profile, comparison = comparison, smoothing = smoothing,
              restrictions = restrictions, notes = notes, design = D, knots = knots)
  class(out) <- "degpd_endpoint"
  out
}

#' @export
print.degpd_endpoint <- function(x, digits = 6, ...) {
  cat("Exact common-endpoint DEGPD fit (model 1, xi < 0)\n")
  if (identical(x$status, "all_zero")) {
    cat(strwrap(x$notes, prefix = "  "), sep = "\n")
    return(invisible(x))
  }
  cat(sprintf("  n = %d, largest count m = %s, knot at M = m + 1 = %s\n", x$n, format(x$m),
              format(x$m + 1)))
  cat("  smoothing:", x$smoothing$method, "\n\nCandidates (same penalised objective):\n")
  cc <- x$candidates[, c("candidate", "class", "attained", "M", "gap", "pen.logLik", "logLik")]
  print(cc, digits = digits, row.names = FALSE)
  s <- x$selected
  cat(sprintf("\nSelected: %s%s, M = %s (gap %s)\n", s$candidate,
              if (s$attained) "" else " [NOT ATTAINED]", format(s$M, digits = 15),
              format(s$gap, digits = 6)))
  k <- x$knot
  cat(sprintf("Knot M = m + 1: dlogLik/dM left = %.4g, right = %.4g; a at top count in [%.4g, %.4g]\n",
              k$left, k$right, k$a_top[1], k$a_top[2]))
  cat("  ", k$regime, "\n", sep = "")
  cat(sprintf("  one-sided profile increments (<= 0 at a local maximum): max left %.3g, max right %.3g\n",
              max(k$increments$left), max(k$increments$right)))
  if (!is.null(x$comparison)) {
    cat("\nSigned-shape comparison (same penalised objective):\n")
    print(x$comparison[, c("model", "pen.logLik", "logLik", "xi", "converged")],
          digits = digits, row.names = FALSE)
  }
  cat("\nNotes:\n")
  for (n in x$notes) cat(strwrap(n, initial = "  - ", prefix = "    "), sep = "\n")
  invisible(x)
}

## ---- profile-likelihood intervals for the common endpoint ----------------------------

## Profile penalised NLL at the endpoint of one point of the walk (side, x): "below" has
## M = m + plogis(x), "above" M = m + 1 + exp(x), "knot" M = m + 1. Warm-started.
.ep_ci_point <- function(side, x, m, D, starts) {
  mp <- if (side == "knot") list(B = m + 1, d = 0) else .ep_map(x, side, m)
  r <- .ep_inner(mp$B, mp$d, D, starts)
  list(side = side, x = x, B = mp$B, d = mp$d, M = mp$B + mp$d, f = r$f, beta = r$par)
}

## Walk the profile from the estimate (side0, x0) towards larger (dir = +1) or smaller
## (dir = -1) endpoints until the penalised NLL exceeds fhat + h, then locate the
## crossing by a root search in the coordinate of the bracketing piece. The walk
## crosses the knot M = m + 1 as an explicit point. Returns the bound and how it ended.
.ep_ci_walk <- function(side0, x0, beta0, m, D, fhat, h, dir) {
  xb_max <- 36.7; xa_min <- -36; xa_max <- log(1e15 * (m + 1)); xb_min <- stats::qlogis(1e-300)
  ## the points of the walk, in order, as (side, x)
  sq <- function(a, b, by) if ((b - a) * by < 0) numeric() else seq(a, b, by = by)
  seq_side <- function(side, from, to) {
    xs <- if (side == "below") {
      if (dir > 0) c(sq(from, 5, 0.25), sq(5, to, 1), to)
      else c(sq(from, -10, -0.25), sq(-10, -30, -1), sq(-30, to, -5), to)
    } else {
      if (dir > 0) c(sq(from, -5, 1), sq(-5, 5, 0.25), sq(5, to, 1), to)
      else c(sq(from, -5, -0.25), sq(-5, to, -1), to)
    }
    xs <- xs[if (dir > 0) xs > from & xs <= to else xs < from & xs >= to]
    xs <- unique(xs[is.finite(xs)])
    if (dir > 0) sort(xs) else sort(xs, decreasing = TRUE)
  }
  pts <- list()
  add <- function(side, xs) for (x in xs) pts[[length(pts) + 1L]] <<- list(side = side, x = x)
  if (dir > 0) {
    if (side0 == "below") { add("below", seq_side("below", x0, xb_max)); add("knot", NA) }
    if (side0 %in% c("below", "knot")) add("above", seq_side("above", xa_min - 0.5, xa_max))
    else add("above", seq_side("above", x0, xa_max))
  } else {
    if (side0 == "above") { add("above", seq_side("above", x0, xa_min)); add("knot", NA) }
    if (side0 %in% c("above", "knot")) add("below", seq_side("below", xb_max + 0.5, xb_min))
    else add("below", seq_side("below", x0, xb_min))
  }
  prev <- list(side = side0, x = x0, beta = beta0, f = fhat)
  fmin <- fhat; nev <- 0L
  for (p in pts) {
    cur <- .ep_ci_point(p$side, p$x, m, D, list(prev$beta))
    nev <- nev + 1L
    if (!is.finite(cur$f)) next
    fmin <- min(fmin, cur$f)
    if (cur$f - fhat > h) {
      ## bracket [prev, cur]; root in the coordinate of the side holding the segment
      side <- if (cur$side != "knot") cur$side else prev$side
      if (side == "knot") return(list(M = cur$M, how = "crossed", nev = nev, fmin = fmin))
      xa <- if (prev$side == "knot") (if (side == "below") xb_max else -745) else prev$x
      xc <- if (cur$side == "knot") (if (side == "below") xb_max else -745) else cur$x
      bw <- prev$beta
      g <- function(x) {
        r <- .ep_ci_point(side, x, m, D, list(bw, cur$beta))
        nev <<- nev + 1L
        if (is.finite(r$f)) bw <<- r$beta
        (if (is.finite(r$f)) r$f else .Machine$double.xmax) - fhat - h
      }
      ur <- tryCatch(stats::uniroot(g, sort(c(xa, xc)), tol = 1e-9), error = function(e) NULL)
      xr <- if (is.null(ur)) xc else ur$root
      mp <- .ep_map(xr, side, m)
      return(list(M = mp$B + mp$d, how = "crossed", nev = nev, fmin = fmin))
    }
    prev <- cur
  }
  list(M = if (dir > 0) Inf else m, how = if (dir > 0) "unbounded" else "boundary",
       nev = nev, fmin = fmin)
}

## An exact draw of the counts from a fitted common-endpoint model: the PMF on the
## support 0..N from the endpoint kernel (M = B + d kept exact), else rdiscegpd().
.ep_simulate <- function(B, d, la, lk, sigma, xi) {
  n <- length(la)
  N <- if (d == 0) B - 1 else if (d < 1) B else B + ceiling(d) - 1
  key <- paste(la, lk)
  u <- unique(key)
  if (!is.finite(N) || N > 1e5 || length(u) * (N + 1) > 5e6)
    return(rdiscegpd(n, sigma = sigma, xi = xi, kappa = exp(lk), type = 1))
  y <- numeric(n)
  for (k in u) {
    i <- which(key == k)
    lp <- -degpd1_ep_cpp(0:N, B, d, rep(la[i[1]], N + 1), rep(lk[i[1]], N + 1), 0L)[, 1]
    y[i] <- sample.int(N + 1L, length(i), replace = TRUE, prob = exp(lp - max(lp))) - 1L
  }
  y
}

#' Profile-likelihood interval for the common endpoint of a DEGPD
#'
#' A profile-likelihood interval for the support endpoint \eqn{M} of a
#' \code{\link{degpd_endpoint}()} fit with a common endpoint (\code{method =
#' "profile"}). The interval is \eqn{\{M : 2[\hat\ell - \ell_p(M)] \le c\}}{{M : 2
#' (lhat - lp(M)) <= c}}, where \eqn{\ell_p}{lp} is the penalised log-likelihood with all
#' coefficients re-optimised at each \eqn{M} (at the smoothing parameters of the fit) and
#' \eqn{\hat\ell}{lhat} its maximum. No inverse Hessian is used: at and near the knot
#' \eqn{M = m + 1} the likelihood is not differentiable in \eqn{M}.
#'
#' The critical value \eqn{c} is either the \eqn{\chi^2_1}{chi-squared (1 df)} quantile
#' (\code{calibration = "chisq"}), whose validity is \emph{not} established for this
#' non-regular problem, or calibrated by a parametric bootstrap with full refitting
#' (\code{calibration = "bootstrap"}): \code{nboot} samples are drawn from the fitted model
#' (exactly, from the probabilities of the endpoint kernel), each is refitted by
#' \code{degpd_endpoint()} with the same formulas and smoothing parameters, and the
#' likelihood-ratio statistic at the fitted endpoint is recorded. A refit that fails (an
#' error, or a sample of zeros only) is counted as exceeding every threshold, so failures
#' make the interval wider, never narrower. In a simulation study (see the vignette
#' \code{vignette("degpd-endpoint")}) both calibrations were checked at and near integer
#' endpoints.
#'
#' The profile is walked from the estimate in both directions, crossing the knot as an
#' explicit point, until it drops by \eqn{c/2}; the bound is then found by a root
#' search. If it does not drop by \eqn{c/2} before the feasibility boundary
#' \eqn{M \to m^+}{M -> m+} (gaps down to 1e-300) the lower bound is \eqn{m} (an open
#' bound, flagged \code{lower.at.boundary}); if it does not drop before \eqn{M = 10^{15}(m +
#' 1)}{M = 1e15 (m + 1)} the upper bound is \code{Inf} (\code{upper.unbounded}, the
#' exponential limit is then inside the interval). The interval is the connected piece of
#' the set around the estimate; \code{disconnected} flags profile grid points of the fit
#' outside it that are within the threshold.
#'
#' @param object a \code{"degpd_endpoint"} fit (common endpoint).
#' @param parm ignored (the interval is for \eqn{M}).
#' @param level confidence level.
#' @param calibration \code{"chisq"} or \code{"bootstrap"}.
#' @param data for \code{calibration = "bootstrap"}: the data frame of the fit.
#' @param nboot number of bootstrap samples.
#' @param seed optional seed for the bootstrap (the global RNG state is restored).
#' @param ... unused.
#' @return An object of class \code{"degpd_endpoint_confint"}: a list with
#'   \code{estimate} (\eqn{\hat M}{Mhat}, \code{NA} when not attained), \code{lower},
#'   \code{upper}, \code{level}, \code{calibration}, the critical value \code{crit}, the
#'   flags \code{lower.at.boundary}, \code{upper.unbounded}, \code{knot.inside}
#'   (\eqn{m + 1} in the interval), \code{estimate.at.knot}, \code{attained},
#'   \code{disconnected} and \code{improved} (the walk found a better point than the
#'   fit, by more than 1e-6), the number of profile evaluations, and for the bootstrap
#'   \code{boot} (the statistics, the number of failed refits and their messages).
#' @examples
#' \donttest{
#' set.seed(3)
#' y <- rdiscegpd(200, sigma = 10.5 / 2, xi = -1 / 2, kappa = 1, type = 1)
#' d <- data.frame(y = y)
#' fit <- degpd_endpoint(list(la = y ~ 1, lkappa = ~ 1), d, compare = FALSE)
#' confint(fit)
#' }
#' @seealso \code{\link{degpd_endpoint}}
#' @export
confint.degpd_endpoint <- function(object, parm = "M", level = 0.95,
                                   calibration = c("chisq", "bootstrap"), data = NULL,
                                   nboot = 199L, seed = NULL, ...) {
  calibration <- match.arg(calibration)
  if (!identical(object$status, "fitted"))
    stop("no fit: ", paste(object$notes, collapse = " "), call. = FALSE)
  if (is.null(object$design))
    stop("the fit does not carry its design; refit with this version of egpd", call. = FALSE)
  if (!is.numeric(level) || length(level) != 1L || !(level > 0 && level < 1))
    stop("`level` must be in (0, 1)", call. = FALSE)
  D <- object$design; m <- object$m; s <- object$selected
  fhat <- -s$pen.logLik
  beta <- s$beta
  if (is.null(beta)) stop("the fit does not carry its coefficients", call. = FALSE)
  side0 <- if (s$B == m + 1 && s$gap == 0) "knot" else if (s$B == m) "below" else "above"
  x0 <- switch(side0, knot = NA_real_, below = stats::qlogis(s$gap), above = log(s$gap))

  boot <- NULL
  if (calibration == "chisq") {
    crit <- stats::qchisq(level, 1)
  } else {
    if (is.null(data)) stop("calibration = \"bootstrap\" needs `data`", call. = FALSE)
    nboot <- as.integer(nboot)
    if (!(nboot >= 1L)) stop("`nboot` must be a positive integer", call. = FALSE)
    resp <- object$formula$la[[2L]]
    yall <- eval(resp, data, environment(object$formula$la))
    keep <- !is.na(yall)
    if (sum(keep) != length(D$y))
      stop("`data` does not match the fit (", sum(keep), " responses, ", length(D$y),
           " rows fitted)", call. = FALSE)
    db <- data[keep, , drop = FALSE]
    rname <- deparse(resp)
    if (!rname %in% names(db))
      stop("the response must be a column of `data` for the bootstrap", call. = FALSE)
    if (!is.null(seed)) {
      old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv()) else NULL
      on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
        assign(".Random.seed", old, globalenv()), add = TRUE)
      set.seed(seed)
    }
    la <- .ep_lp(beta, D, 1L); lk <- .ep_lp(beta, D, 2L)
    sp <- if (any(D$S != 0)) object$smoothing$sp else NULL
    stat <- rep(NA_real_, nboot); msgs <- character()
    for (b in seq_len(nboot)) {
      yb <- .ep_simulate(s$B, s$gap, la, lk, s$params$sigma, s$params$xi)
      db[[rname]] <- yb
      fb <- tryCatch(suppressWarnings(
        degpd_endpoint(object$formula, db, sp = sp, knots = object$knots, compare = FALSE,
                       method = "profile")), error = function(e) e)
      if (inherits(fb, "error") || !identical(fb$status, "fitted")) {
        stat[b] <- Inf
        msgs <- c(msgs, if (inherits(fb, "error")) conditionMessage(fb) else fb$status)
        next
      }
      pb <- .ep_inner(s$B, s$gap, fb$design, list(fb$selected$beta, beta))
      if (!is.finite(pb$f)) { stat[b] <- Inf; next }      # M-hat impossible for this sample
      stat[b] <- 2 * max(0, pb$f - min(-fb$selected$pen.logLik, pb$f))
    }
    crit <- unname(stats::quantile(stat, level, type = 1))
    boot <- list(stat = stat, nboot = nboot, failed = length(msgs), messages = unique(msgs),
                 impossible.at.estimate = sum(is.infinite(stat)) - length(msgs))
    if (!is.finite(crit)) crit <- Inf
  }
  h <- crit / 2
  if (is.finite(h)) {
    up <- .ep_ci_walk(side0, x0, beta, m, D, fhat, h, +1)
    lo <- .ep_ci_walk(side0, x0, beta, m, D, fhat, h, -1)
  } else {
    up <- list(M = Inf, how = "unbounded", nev = 0L, fmin = fhat)
    lo <- list(M = m, how = "boundary", nev = 0L, fmin = fhat)
  }
  pr <- object$profile
  fin <- is.finite(pr$pen.nll)
  disc <- any(fin & pr$pen.nll - fhat <= h & (pr$M < lo$M | pr$M > up$M))
  out <- list(estimate = if (s$attained) s$M else NA_real_, lower = lo$M, upper = up$M,
              level = level, calibration = calibration, crit = crit,
              lower.at.boundary = lo$how == "boundary", upper.unbounded = up$how == "unbounded",
              knot.inside = lo$M <= m + 1 && up$M >= m + 1,
              estimate.at.knot = side0 == "knot", attained = s$attained, m = m,
              disconnected = disc, improved = min(up$fmin, lo$fmin) < fhat - 1e-6,
              evaluations = up$nev + lo$nev, boot = boot)
  class(out) <- "degpd_endpoint_confint"
  out
}

#' @export
print.degpd_endpoint_confint <- function(x, digits = 6, ...) {
  cat(sprintf("Profile-likelihood %g%% interval for the endpoint M (%s calibration, c = %.4g)\n",
              100 * x$level, x$calibration, x$crit))
  cat(sprintf("  estimate %s, interval [%s, %s]%s\n",
              if (is.na(x$estimate)) "not attained" else format(x$estimate, digits = digits),
              if (x$lower.at.boundary) paste0("(", format(x$m), "+") else format(x$lower, digits = digits),
              format(x$upper, digits = digits), if (x$knot.inside) "; contains the knot m + 1" else ""))
  flags <- c(if (x$lower.at.boundary) "lower bound at the feasibility boundary M -> m+ (open)",
             if (x$upper.unbounded) "upper bound unbounded (the exponential limit is inside)",
             if (x$estimate.at.knot) "estimate at the knot M = m + 1",
             if (!x$attained) "the maximum is a limit, not attained",
             if (x$disconnected) "the confidence set is not connected; the piece around the estimate is given",
             if (x$improved) "the profile walk found a better point than the fit")
  if (!is.null(x$boot))
    flags <- c(flags, sprintf("bootstrap: %d samples, %d failed refits (counted as exceeding)",
                              x$boot$nboot, x$boot$failed))
  for (f in flags) cat("  -", f, "\n")
  invisible(x)
}
