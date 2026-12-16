## Robust zero-truncated DEGPD fitting (ZTDEGPD_ROBUST_BRIEF): family = "ztdegpd" gets the
## restarts of family = "degpd" (positive-shape, bounded-tail and staged starts, plus the
## intercept-only zero-truncated MLE that fit_hurdle() used), a lower shape bound
## degpd.args$xi.min, and a selection that never prefers a non-regular candidate.
##
## On a hurdle comparison of 28 count series with zeros the single default start of the
## zero-truncated DEGPD (identity shape link) ran into the non-regular corner (xi <= -1,
## kappa -> 0) on 10 series, although every one of them has a regular optimum: e.g. on
## OpenDengue MEXICO the fit stopped at xi = -1.06, logLik -6137.5, where the profile over
## fixed xi peaks at xi = -0.12, logLik -4948.7.

## a smooth scale with large counts and a bounded tail, positive counts only
zt_sim <- function(seed = 1, n = 300, xi = -0.2, zeros = FALSE) {
  set.seed(seed)
  t <- seq(0, 10, length.out = n)
  y <- rdiscegpd(n, sigma = exp(4 + 1.5 * sin(2 * pi * t / 3) + 0.1 * t), xi = xi, kappa = 3,
                 type = 1)
  d <- data.frame(y = y, t = t)
  if (zeros) d else d[y > 0, ]
}
zt_fl <- list(lsigma = y ~ s(t, k = 12), xi = ~1, lkappa = ~1)
zt_id <- list(m = 1, link = "identity")

## The profile reference: fits at fixed xi on a grid (each started with its endpoint
## sigma/|xi| at 1.5 times the largest count), then a free fit started from the best of
## them (its coefficients and smoothing parameters).
zt_profile_ref <- function(fl, d, grid, ...) {
  ymax <- max(d[[all.vars(fl[[1]])[1]]])
  fits <- lapply(grid, function(v)
    suppressWarnings(egpd(fl, d, family = "ztdegpd", degpd.args = zt_id, fixed = list(xi = v),
                          inits = c(if (v < 0) log(-v * 1.5 * (ymax + 1)) else log(ymax), 0, 0),
                          ...)))
  ok <- vapply(fits, function(f) f$convergence == 0 && is.null(f$nonregular), TRUE)
  ll <- vapply(fits, function(f) as.numeric(f$logLik), 0)
  b <- which(ok)[which.max(ll[ok])]
  f0 <- fits[[b]]
  st <- as.numeric(unlist(f0$coefficients))
  st[f0$likdata$idpars == 2L] <- c(grid[b], rep(0, sum(f0$likdata$idpars == 2L) - 1L))
  pol <- suppressWarnings(egpd(fl, d, family = "ztdegpd", degpd.args = zt_id,
                               inits = structure(st, egpd.full.coef = TRUE),
                               rho0 = log(f0$sp), restarts = FALSE, ...))
  list(grid = ll[b], polish = as.numeric(pol$logLik), xi = pol$shape$fitted[1],
       regular = is.null(pol$nonregular) && pol$convergence == 0)
}

## The default start is one of the candidates and ends in the corner; the selection must
## return a regular candidate (and one that reaches the profile), never the corner fit.
test_that("ztdegpd: the default fit escapes the non-regular corner the single start ran into", {
  skip_on_cran()
  d <- zt_sim(1)
  ## the single default start (the fitter before restarts) ends in the corner
  z1 <- suppressWarnings(egpd(zt_fl, d, family = "ztdegpd", degpd.args = zt_id, restarts = FALSE))
  expect_false(is.null(z1$nonregular))
  ref <- zt_profile_ref(zt_fl, d, c(-0.6, -0.4, -0.3, -0.2, -0.1, 0, 0.2))
  expect_true(ref$regular)
  expect_gt(ref$polish, as.numeric(z1$logLik) + 100)
  z <- egpd(zt_fl, d, family = "ztdegpd", degpd.args = zt_id)
  expect_null(z$nonregular)
  expect_identical(z$convergence, 0L)
  expect_gte(as.numeric(z$logLik), ref$polish - 0.05)
  expect_lt(abs(z$shape$fitted[1] - ref$xi), 0.02)
  ## regular, so Wald intervals exist
  expect_true(all(is.finite(unlist(confint(z, parm = "shape", method = "wald")))))
})

test_that("ztdegpd: xi.min = -0.5 reaches the fixed-shape profile at the bound", {
  ## a bounded tail below the bound (sigma = 20, xi = -0.8: endpoint 25): the profile
  ## over fixed xi rises from -1284.3 at xi = 0 through -1211.3 at -0.5 to -1188.1 at -0.8,
  ## where the endpoint is pinned by the largest count
  set.seed(2)
  y <- rdiscegpd(400, sigma = 20, xi = -0.8, kappa = 3, type = 1)
  d <- data.frame(y = y[y > 0])
  fl <- list(lsigma = y ~ 1, xi = ~1, lkappa = ~1)
  fx <- egpd(fl, d, family = "ztdegpd", degpd.args = zt_id, fixed = list(xi = -0.5),
             inits = c(log(0.5 * 1.5 * (max(d$y) + 1)), 0, 0))
  z <- egpd(fl, d, family = "ztdegpd", degpd.args = list(m = 1, xi.min = -0.5))
  expect_identical(z$convergence, 0L)
  expect_null(z$nonregular)
  expect_lt(abs(as.numeric(z$logLik) - as.numeric(fx$logLik)), 0.01)
  ps <- predict(z, type = "response")
  expect_gte(ps$shape[1], -0.5)
  expect_lt(ps$shape[1] - (-0.5), 1e-3)
  ## the free fit runs into the corner, is flagged, and points to xi.min
  ws <- list()
  zi <- withCallingHandlers(egpd(fl, d, family = "ztdegpd", degpd.args = zt_id),
                            warning = function(w) { ws[[length(ws) + 1L]] <<- w
                                                    invokeRestart("muffleWarning") })
  expect_false(is.null(zi$nonregular))
  expect_match(zi$nonregular$message, "xi.min")
  expect_true(any(grepl("xi.min", vapply(ws, conditionMessage, ""))))
  expect_true(all(is.na(unlist(suppressWarnings(confint(zi, method = "wald"))))))
  ## with a smooth scale as well
  d2 <- zt_sim(1, xi = -0.8)
  fx2 <- egpd(zt_fl, d2, family = "ztdegpd", degpd.args = zt_id, fixed = list(xi = -0.5),
              inits = c(log(0.5 * 1.5 * (max(d2$y) + 1)), 0, 0))
  z2 <- suppressWarnings(egpd(zt_fl, d2, family = "ztdegpd", degpd.args = list(m = 1, xi.min = -0.5)))
  expect_identical(z2$convergence, 0L)
  expect_lt(abs(as.numeric(z2$logLik) - as.numeric(fx2$logLik)), 0.01)
  expect_null(z2$nonregular)
})

test_that("ztdegpd: xi.min reaches the identity-link optimum when the bound does not bind", {
  d <- zt_sim(2, n = 300, xi = -0.2)
  fl <- list(lsigma = y ~ 1, xi = ~1, lkappa = ~1)
  zi <- egpd(fl, d, family = "ztdegpd", degpd.args = zt_id)
  zs <- egpd(fl, d, family = "ztdegpd", degpd.args = list(m = 1, xi.min = -0.5))
  expect_equal(as.numeric(zs$logLik), as.numeric(zi$logLik), tolerance = 1e-6)
  ps <- predict(zs, type = "response")
  expect_equal(ps$shape[1], predict(zi, type = "response")$shape[1], tolerance = 1e-3)
  ## the shape predictor is log(xi - xi.min)
  expect_equal(ps$shape[1], -0.5 + exp(predict(zs, type = "link")$logshape[1]), tolerance = 1e-12)
  ci <- confint(zs, parm = "shape", method = "wald")
  expect_true(ci[1] > -0.5 && ci[1] < ps$shape[1] && ci[2] > ps$shape[1])
})

test_that("ztdegpd: xi.min derivatives agree with finite differences", {
  d <- zt_sim(2, n = 200, xi = -0.2)
  z <- suppressWarnings(egpd(list(lsigma = y ~ t, xi = ~t, lkappa = ~1), d, family = "ztdegpd",
                             degpd.args = list(m = 1, xi.min = -0.5), restarts = FALSE))
  ld <- z$likdata; lf <- z$likfns
  expect_equal(lf$xi.min, -0.5)
  set.seed(1)
  b <- unlist(z$coefficients) + rnorm(length(unlist(z$coefficients)), 0, 0.01)
  g <- egpd:::.gH.nopen(b, ld, lf)
  f <- function(bb) egpd:::.nllh.nopen(bb, ld, lf)
  fd <- vapply(seq_along(b), function(j) {
    e <- replace(numeric(length(b)), j, 1e-5)
    (f(b + e) - f(b - e)) / 2e-5
  }, 0)
  expect_lt(max(abs(g[[1]] - fd) / pmax(1, abs(fd))), 1e-6)
  fdH <- vapply(seq_along(b), function(j) {
    e <- replace(numeric(length(b)), j, 1e-5)
    (egpd:::.gH.nopen(b + e, ld, lf)[[1]] - egpd:::.gH.nopen(b - e, ld, lf)[[1]]) / 2e-5
  }, numeric(length(b)))
  expect_lt(max(abs(g[[2]] - fdH) / pmax(1, abs(fdH))), 1e-5)
})

test_that("ztdegpd: xi.min is validated", {
  d <- zt_sim(2, n = 200, xi = -0.2)
  fl <- list(lsigma = y ~ 1, xi = ~1, lkappa = ~1)
  expect_error(egpd(fl, d, family = "ztdegpd", degpd.args = list(m = 1, link = "identity", xi.min = -0.5)),
               "cannot be combined")
  expect_error(egpd(fl, d, family = "ztdegpd", degpd.args = list(m = 1, xi.min = -0.5, xi.max = 1)),
               "finite `xi.max`")
  expect_error(suppressWarnings(egpd(fl, d, family = "ztdegpd", degpd.args = list(m = 1, xi.min = -0.5),
                                     fixed = list(xi = -0.6))), "must exceed")
  zf <- egpd(fl, d, family = "ztdegpd", degpd.args = list(m = 1, xi.min = -0.5), fixed = list(xi = -0.2))
  expect_equal(predict(zf, type = "response")$shape[1], -0.2, tolerance = 1e-12)
})

## The truncation term sum log(1 - f(0)), with f(0) = H(1)^kappa = (1 - S(1))^kappa and
## S(1) = (1 + xi / sigma)^(-1 / xi), against a 200-bit direct calculation, including
## scales sigma < 1, where f(0) is close to 1 and 1 - f(0) cancels in double precision.
zt_ld1 <- function(y) list(X = rep(list(matrix(1, length(y), 1)), 3), y = cbind(y), idpars = 1:3,
                           dupid = 0L, duplicate = 0L, offsets = rep(list(numeric()), 3),
                           censored = FALSE)
zt_l1mf0 <- function(sigma, xi, kappa, prec = 200L) {
  m <- function(v) Rmpfr::mpfr(v, prec)
  S1 <- (1 + m(xi) / m(sigma))^(-1 / m(xi))
  as.numeric(log(1 - (1 - S1)^m(kappa)))
}

test_that("ztdegpd: the truncation term agrees with a direct calculation, including sigma < 1", {
  skip_if_not_installed("Rmpfr")
  zt <- egpd:::.ztdegpd1idfns
  base <- egpd:::.degpd1idfns
  for (sigma in c(2e-3, 0.03, 0.2, 0.7, 1, 3, 40)) for (xi in c(-0.4, -0.1, 0.1, 0.6))
    for (kappa in c(0.3, 1, 4, 50)) {
      b <- c(log(sigma), xi, log(kappa))
      info <- sprintf("sigma %g, xi %g, kappa %g", sigma, xi, kappa)
      if (xi < 0 && sigma <= -xi) {
        ## the support ends at or below 1: no mass at 1 or above, so the zero-truncated
        ## probability of 1 is 0 (an infinite objective), never floored to a positive number
        expect_identical(zt$d0(b, zt_ld1(1)), Inf, info = info)
        next
      }
      trunc <- zt$d0(b, zt_ld1(1)) - base$d0(b, zt_ld1(1))
      ref <- zt_l1mf0(sigma, xi, kappa)
      expect_lt(abs(trunc - ref), 1e-9 * max(1, abs(ref)), label = info)
    }
  ## summed over rows: the fit's log-likelihood is sum log f(y) - sum log(1 - f(0))
  d <- zt_sim(2, n = 200, xi = -0.2)
  for (dargs in list(zt_id, list(m = 1, xi.min = -0.5))) {
    z <- suppressWarnings(egpd(list(lsigma = y ~ t, xi = ~1, lkappa = ~1), d, family = "ztdegpd",
                               degpd.args = dargs, restarts = FALSE))
    p <- predict(z, type = "response")
    direct <- sum(ddiscegpd(d$y, sigma = p$scale, xi = p$shape, kappa = p$kappa, type = 1, log = TRUE)) -
      sum(mapply(zt_l1mf0, p$scale, p$shape, p$kappa))
    expect_equal(as.numeric(z$logLik), direct, tolerance = 1e-9)
  }
})

## OpenDengue and Project Tycho series (CC BY 4.0; positive weeks, see
## fixtures/ztdegpd_positive.rds), scale ~ s(t) + cyclic s(season), constant xi and kappa.
## Profile references: the best of fixed xi in {-0.95, -0.9, -0.8, ..., -0.1, 0, 0.15, 0.3,
## 0.5}, then a free polish. The single default start ended at MEXICO xi = -1.06 (logLik
## -6137.5), CAMBODIA xi = -1.00 (did not converge), SMALLPOX xi = -1.08 (logLik -14484.7).
zt_series <- function(name, ...) {
  d <- readRDS(test_path("fixtures", "ztdegpd_positive.rds"))[[name]]
  egpd(list(lsigma = cases ~ s(t, k = 10) + s(season, bs = "cc", k = 6), xi = ~1, lkappa = ~1),
       d, family = "ztdegpd", degpd.args = zt_id, knots = list(season = c(0, 1)), ...)
}
zt_series_ref <- list(MEXICO   = c(logLik = -4948.7068,  xi = -0.1209),
                      CAMBODIA = c(logLik = -4006.4865,  xi = -0.2314),
                      SMALLPOX = c(logLik = -12458.1976, xi = 0.3565))

for (nm in names(zt_series_ref)) local({
  nm <- nm
  test_that(sprintf("ztdegpd series %s: the default fit is regular and reaches the profile", nm), {
    skip_on_cran()
    z <- zt_series(nm)
    ref <- zt_series_ref[[nm]]
    expect_identical(z$convergence, 0L)
    expect_null(z$nonregular)
    expect_gte(as.numeric(z$logLik), ref[["logLik"]] - 0.05)
    expect_lt(abs(z$shape$fitted[1] - ref[["xi"]]), 0.02)
  })
})
