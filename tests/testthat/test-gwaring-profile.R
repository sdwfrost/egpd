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
