## The non-regular corner of the identity-link DEGPD (xi < 0), and the outer-search
## stall and covariance ridge that hid it. On small national series (n = 96-162) the
## fits went to xi ~ -1 with the support endpoint sigma/|xi| of many rows pinned at
## their own count + 1, where the cell probability has a kink. There:
## - the analytic REML gradient (implicit derivatives of a smooth inner optimum) pointed
##   uphill, no line-search step was accepted, and .BFGS reported convergence (code 0,
##   "step tolerance reached") at the start sp = 1, 1;
## - Vp was indefinite, and .perturb() loaded a ridge of 101.01 onto Vc, so every Wald
##   half-width was 1.96 * sqrt(101.01) = 19.70 whatever the data.

bfgs_ctl <- list(steptol = 1e-12, itlim = 50, fntol = 1e-10, gradtol = 1e-6, stepmax = 3)

test_that("an outer search that never leaves its start is not converged", {
  fn <- function(p, ...) sum((p - 1)^2)
  ## a gradient of the wrong sign: no step along it lowers the objective
  bad <- egpd:::.BFGS(c(0, 0), fn, function(p, ...) -2 * (p - 1), control = bfgs_ctl)
  expect_identical(bad$convergence, 3L)
  expect_true(bad$noprogress)
  expect_equal(bad$par, c(0, 0))
  expect_match(bad$report, "made no progress from its start")
  ## the correct gradient converges
  good <- egpd:::.BFGS(c(0, 0), fn, function(p, ...) 2 * (p - 1), control = bfgs_ctl)
  expect_identical(good$convergence, 0L)
  expect_false(good$noprogress)
  expect_equal(good$par, c(1, 1), tolerance = 1e-6)
})

test_that("Vc gets a rounding-level ridge at most, never one that fakes a variance", {
  ## indefinite: the old .perturb() added 1e-16 + 1e-14 + ... + 1e2 = 101.0101 to the
  ## diagonal, the source of the recurring Wald half-width 19.70
  A <- matrix(c(1, 102, 102, 1), 2)  # smallest eigenvalue -101
  expect_equal(diag(egpd:::.perturb(A)) - diag(A), rep(101.0101, 2), tolerance = 1e-6)
  B <- egpd:::.perturb_bounded(A)
  expect_true(isTRUE(attr(B, "indefinite")))
  expect_equal(unclass(B)[1:4], A[1:4])
  ## singular but positive semi-definite: repaired with a negligible ridge
  P <- tcrossprod(c(1, 2, 3))
  Q <- egpd:::.perturb_bounded(P)
  expect_null(attr(Q, "indefinite"))
  expect_false(is.null(attr(Q, "chol")))
  expect_lt(max(abs(diag(Q) - diag(P))), 1e-6)
  ## positive definite: untouched
  expect_identical(diag(egpd:::.perturb_bounded(diag(2))), c(1, 1))
})

nonreg_data <- function() {
  set.seed(1)
  ## a bounded count whose probabilities increase towards its maximum: the
  ## identity-link DEGPD puts its endpoint at the largest counts
  data.frame(y = floor(30 * stats::rbeta(150, 2, 1)))
}

test_that("a DEGPD fit with its endpoint pinned by the data is flagged non-regular", {
  d <- nonreg_data()
  expect_warning(
    fit <- egpd(list(y ~ 1, ~1, ~1), d, family = "degpd",
                degpd.args = list(m = 1, link = "identity"), restarts = FALSE),
    class = "egpd_nonregular")
  nr <- fit$nonregular
  expect_false(is.null(nr))
  expect_true(length(nr$rows) > 0L)
  expect_true(all(d$y[nr$rows] == max(d$y)))
  expect_lte(nr$endpoint.gap, 1.01)
  expect_lt(nr$shape[1], -0.99)
  expect_match(fit$convergence.report, "non-regular fit")
  ## no Wald interval: NA, with a warning, instead of a number from an indefinite Hessian
  expect_warning(ci <- confint(fit, parm = "shape", method = "wald"), class = "egpd_nonregular")
  expect_true(all(is.na(ci)))
  expect_warning(cin <- confint(fit, newdata = d[1:2, , drop = FALSE]), class = "egpd_nonregular")
  expect_true(all(is.na(cin)))
  expect_output(print(fit), "non-regular DEGPD fit")
  expect_output(print(summary(fit)), "non-regular DEGPD fit")
})

test_that("a regular negative-shape DEGPD fit is not flagged and keeps its interval", {
  set.seed(1)
  d <- data.frame(y = stats::rbinom(150, 25, 0.35))
  fit <- egpd(list(y ~ 1, ~1, ~1), d, family = "degpd",
              degpd.args = list(m = 1, link = "identity"), restarts = FALSE)
  expect_lt(fit$coefficients[[2]], -0.1)
  expect_null(fit$nonregular)
  ci <- expect_no_warning(confint(fit, parm = "shape"))
  expect_true(all(is.finite(ci)))
  expect_lt(diff(ci[1, ]), 1)
  expect_null(egpd:::.degpd_nonregular(fit))
})

test_that("restarts prefer a regular fit, and say so when every start is non-regular", {
  set.seed(1)
  d <- data.frame(y = stats::rbinom(120, 25, 0.35))
  args <- list(list(y ~ 1, ~1, ~1), d, family = "degpd",
               degpd.args = list(m = 1, link = "identity"), restarts = TRUE)
  flag <- list(reasons = "test", rows = 1L, endpoint.gap = 1, shape = c(-1, -1),
               message = "non-regular DEGPD fit: test")
  ## only the default start (the first fit) is flagged: it must not be returned
  calls <- 0L
  local_mocked_bindings(.degpd_nonregular = function(fit, ...) {
    calls <<- calls + 1L
    if (calls == 1L) flag else NULL
  })
  fit <- suppressWarnings(do.call(egpd, args))
  expect_gt(calls, 1L)
  expect_null(fit$nonregular)
  ## every start flagged: one of them is returned, flagged, with a warning
  local_mocked_bindings(.degpd_nonregular = function(fit, ...) flag)
  ws <- character()
  fit <- withCallingHandlers(do.call(egpd, args), warning = function(w) {
    ws <<- c(ws, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  expect_false(is.null(fit$nonregular))
  expect_true(any(grepl("none of the \\d+ starts reached a regular fit", ws)))
})

test_that("an infeasible identity-link start names the count beyond the endpoint", {
  d <- nonreg_data()
  ## xi = -2, sigma = 3: endpoint 1.5, below most counts
  expect_error(egpd(list(y ~ 1, ~1, ~1), d, family = "degpd",
                    degpd.args = list(m = 1, link = "identity"), inits = c(log(3), -2, 0),
                    restarts = FALSE),
               "non-finite log-likelihood.*count\\(s\\) lie at or beyond it \\(e.g. row \\d+: count 29, endpoint 1.5")
})

test_that("an endpoint fixed by the user (scale and shape both held) is not flagged", {
  d <- data.frame(y = rep(0:3, c(10L, 16L, 439L, 136L)))
  ## sigma = 76, xi = -76/3: the endpoint is 3 + 2^-48, inside the top count's cell
  fit <- expect_no_warning(egpd(list(y ~ 1, ~1, ~1), d, family = "degpd",
                                degpd.args = list(m = 1, link = "identity"),
                                fixed = list(sigma = 76, xi = -76 / 3), inits = c(0, 0, 0),
                                restarts = FALSE, trace = -1))
  expect_null(fit$nonregular)
})
