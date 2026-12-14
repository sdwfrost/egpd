test_that("a Waring profile exhausted by score-product steps is recovered and rechecked", {
  set.seed(1)
  t <- seq(0, 1, length.out = 350)
  mu <- exp(3 + 1.5 * sin(2*pi*t) + t)
  y <- rnbinom(length(t), size = 3, prob = rbeta(length(t), 2.4, mu * 1.4/3))
  init <- c(log(mean(y)), 0, log(2.5))
  f <- egpd(list(y ~ s(t, k = 6), ~1, ~1), data.frame(y, t), family = "gwaring",
            sp = 1, inits = init, correctV = FALSE)
  ld <- f$likdata
  b <- numeric(length(f$coefficients))
  b[!duplicated(ld$idpars)] <- init
  profile <- function(budget) {
    ld$control$inner$itlim <- budget
    egpd:::.reml0(0, f$likfns, ld, f$Sdata, beta = b)
  }
  ref <- profile(100L)
  got <- profile(8L)
  expect_equal(attr(got, "inner.convergence"), 0L)
  expect_lt(abs(as.numeric(got) - as.numeric(ref)), 0.01)
  expect_lt(max(abs(attr(got, "beta") - attr(ref, "beta"))), 0.01)

  failed <- profile(1L)
  expect_false(isTRUE(attr(failed, "inner.convergence") == 0L))
  expect_true(egpd:::.egpd_invalid_objective(failed))
})

test_that("a Waring smooth can escape either shape clamp without rejecting the NB limit", {
  set.seed(1)
  t <- rep(seq(0, 1, length.out = 70), each = 5)
  off <- rep(c(0, 0.35), length.out = length(t))
  mu <- exp(3 + 1.5 * sin(2*pi*t) + t + off)
  d <- data.frame(t, off, y = rnbinom(length(t), 3, rbeta(length(t), 2.4, mu * 1.4/3)))
  fit <- function(restarts = TRUE, inits = NULL) {
    egpd(list(y ~ s(t, k = 6) + offset(off), ~1, ~1), d, family = "gwaring",
         sp = 0.7, fixed = list(k = 3), compact = TRUE, restarts = restarts,
         inits = inits, correctV = FALSE)
  }
  ref <- fit(inits = c(log(mean(d$y)) - mean(off), 0, log(2.5)))
  hi <- egpd:::cf_bounds_cpp()$gwaring[["rho_hi"]]
  wall <- log(hi) + 2
  marginal <- egpd:::.setup.inner.inits
  ## Reproduce the marginal prefit's overshoot independently of BLAS rounding.
  local_mocked_bindings(.setup.inner.inits = function(inits, likdata, likfns, npar, family, ...) {
    b <- marginal(inits, likdata, likfns, npar, family, ...)
    if (is.null(inits)) b[which(likdata$idpars == 3L)[1L]] <- wall
    b
  }, .package = "egpd")
  stuck <- fit(FALSE)
  expect_equal(unique(predict(stuck, type = "response")$rho), hi)
  expect_gt(ref$logLik - stuck$logLik, 10)
  for (wall in c(log(hi) + 2, log(0.9))) {
    f <- fit()
    p <- predict(f, type = "response")
    expect_equal(f$convergence, 0L)
    expect_equal(unique(p$k), 3)
    expect_lt(unique(p$rho), 10)
    expect_equal(f$logLik, ref$logLik, tolerance = 1e-6)
  }

  ## With underdispersed counts there is no gain from an interior power-law tail.
  d$y <- round(mu)
  wall <- log(hi) + 2
  preferred <- fit()
  expect_equal(unique(predict(preferred, type = "response")$rho), hi)
  expect_equal(preferred$logLik, fit(FALSE)$logLik, tolerance = 1e-8)
})

test_that("a Waring smoothing search that ends on the rho clamp is restarted inside it", {
  ## With the start screen bypassed, the smoothing search starts and stays on the
  ## clamp (zero score in log rho); the restart after it must recover the interior fit.
  set.seed(1)
  t <- rep(seq(0, 1, length.out = 70), each = 5)
  mu <- exp(3 + 1.5 * sin(2*pi*t) + t)
  d <- data.frame(t, y = rnbinom(length(t), 3, rbeta(length(t), 2.4, mu * 1.4/3)))
  fit <- function(restarts = TRUE, inits = NULL)
    egpd(list(y ~ s(t, k = 6), ~1, ~1), d, family = "gwaring", restarts = restarts,
         inits = inits, correctV = FALSE)
  ref <- fit(inits = c(log(mean(d$y)), 0, log(2.5)))
  expect_equal(ref$convergence, 0L)
  hi <- egpd:::cf_bounds_cpp()$gwaring[["rho_hi"]]
  marginal <- egpd:::.setup.inner.inits
  local_mocked_bindings(
    .setup.inner.inits = function(inits, likdata, likfns, npar, family, ...) {
      b <- marginal(inits, likdata, likfns, npar, family, ...)
      if (is.null(inits)) b[which(likdata$idpars == 3L)[1L]] <- log(hi) + 2
      b
    },
    .gwaring_profile_start = function(beta, ...) beta, .package = "egpd")
  stuck <- fit(FALSE)
  expect_equal(unique(predict(stuck, type = "response")$rho), hi)
  expect_gt(stuck$negREML - ref$negREML, 5)

  escaped <- fit()
  expect_equal(escaped$convergence, 0L)
  expect_lt(unique(predict(escaped, type = "response")$rho), 10)
  expect_lt(escaped$negREML, ref$negREML + 0.01)
  expect_equal(escaped$logLik, ref$logLik, tolerance = 1e-5)
  ## (The genuine negative-binomial limit is kept: see the underdispersed case above,
  ## whose default fit passes through the same restart.)
})

test_that("default Waring fits reach the negative-binomial corner the data call for", {
  ## Counts with variance linear in the mean lie in the corner k, rho -> Inf (with k / rho
  ## fixed) of the generalized Waring. The marginal prefit used to send the smooth fit to
  ## the other corner, rho -> Inf at finite k, 23 REML units worse here.
  set.seed(1)
  t <- seq(0, 1, length.out = 300)
  mu <- exp(2.5 + sin(6*pi*t) + t)
  d <- data.frame(t, y = rnbinom(300, mu = mu, size = mu / 2))
  fit <- function(inits = NULL)
    suppressWarnings(egpd(list(y ~ s(t, k = 8), ~1, ~1), d, family = "gwaring",
                          inits = inits, correctV = FALSE))
  ref <- fit(c(log(mean(d$y)), log(10), log(3)))
  p <- predict(ref, type = "response")
  expect_gt(min(p$k), 1e10)
  f <- fit()
  expect_equal(f$convergence, 0L)
  expect_lt(f$negREML, ref$negREML + 0.01)
  expect_gt(f$logLik, ref$logLik - 0.01)
  ## From the NB2 corner, where the marginal start leads, the criterion is much worse.
  nb2 <- fit(c(log(mean(d$y)), 0, log(30)))
  expect_gt(nb2$negREML - f$negREML, 10)
})
