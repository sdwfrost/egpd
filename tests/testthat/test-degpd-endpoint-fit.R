## Exact common-endpoint fitting (degpd_endpoint(), EXACT_ENDPOINT_BRIEF section 3).
##
## Simulated data with the truth in each regime: the endpoint M inside the top cell
## (m < M < m + 1), at the support switch M = m + 1 (a < 1, so the knot is a kink
## maximum), beyond it (M > m + 1) and nearly exponential (M/a fixed, a large).
## The objective at the returned parameters is checked against an independent
## Rmpfr evaluation of the model-1 log-likelihood, sum log(S(y) - S(y + 1)) with
## S(z) = 1 - (1 - ((M - z)/M)^a)^kappa, at 320 bits from the exact doubles M = B + gap,
## a_i and kappa_i.

ep_sim <- function(n, M, a, seed) {
  set.seed(seed)
  x <- runif(n)
  y <- rdiscegpd(n, sigma = M / a, xi = -1 / a, kappa = exp(0.3 + x), type = 1)
  data.frame(y = y, x = x)
}
## -log-likelihood at 320 bits
ep_mpfr_nll <- function(y, B, gap, a, k, prec = 320L) {
  M <- Rmpfr::mpfr(B, prec) + Rmpfr::mpfr(gap, prec)
  a <- Rmpfr::mpfr(a, prec); k <- Rmpfr::mpfr(k, prec)
  S <- function(z) {
    zz <- Rmpfr::mpfr(z, prec)
    s0 <- ((M - zz) / M)^a
    s <- 1 - (1 - s0)^k
    s[z <= 0] <- Rmpfr::mpfr(1, prec)
    s[zz >= M] <- Rmpfr::mpfr(0, prec)
    s
  }
  -Rmpfr::asNumeric(sum(log(S(y) - S(y + 1))))
}
ep_check_mpfr <- function(fit, d) {
  s <- fit$selected
  ref <- ep_mpfr_nll(d$y, s$B, s$gap, s$params$a, s$params$kappa)
  expect_lt(abs(-s$logLik - ref) / max(1, abs(ref)), 1e-10)
}

test_that("the endpoint kernel matches 320-bit references, including gaps of 1e-300", {
  skip_if_not_installed("Rmpfr")
  ep <- egpd:::degpd1_ep_cpp
  cases <- list(c(B = 10, d = 1e-12, a = 0.5, k = 2), c(B = 10, d = 1 - 2^-40, a = 3, k = 0.3),
                c(B = 11, d = 1e-300, a = 1, k = 1), c(B = 11, d = 1e-9, a = 2.5, k = 5),
                c(B = 5, d = 0.5, a = 200, k = 1.5), c(B = 6, d = 1e6, a = 1e5, k = 0.7),
                c(B = 20, d = 3, a = 0.05, k = 0.1))
  for (cc in cases) {
    top <- cc[["B"]] + ceiling(cc[["d"]]) - 1
    y <- unique(c(0:5, top - 0:2))
    ## (for M = 6 + 1e6, a = 1e5 the top counts have S0 ~ 1e-600000, beyond a plain
    ## 1400-bit reference; the counts up to B + 2 are not)
    y <- y[y >= 0 & y <= top & y <= cc[["B"]] + 2]
    got <- ep(y, cc[["B"]], cc[["d"]], rep(log(cc[["a"]]), length(y)),
              rep(log(cc[["k"]]), length(y)), 0L)[, 1]
    ref <- vapply(y, function(v) ep_mpfr_nll(v, cc[["B"]], cc[["d"]], cc[["a"]], cc[["k"]],
                                             prec = 1400L), 0)
    expect_lt(max(abs(got - ref) / pmax(1, abs(ref))), 1e-13)
  }
  ## impossible counts: +Inf; top count of M = 11 + 1e-300 is y = 11
  expect_identical(ep(c(11, 12), 11, 1e-300, c(0, 0), c(0, 0), 0L)[, 1] == Inf, c(FALSE, TRUE))
  ## the same values as the (sigma, xi) kernel away from the endpoint
  set.seed(2)
  for (i in 1:5) {
    M <- runif(1, 3, 50); a <- exp(runif(1, -1.5, 2)); k <- exp(runif(1, -1.5, 1.5))
    y <- 0:(ceiling(M) - 1); B <- floor(M)
    l1 <- -ep(y, B, M - B, rep(log(a), length(y)), rep(log(k), length(y)), 0L)[, 1]
    l2 <- ddiscegpd(y, sigma = M / a, xi = -1 / a, kappa = k, type = 1, log = TRUE)
    expect_lt(max(abs(l1 - l2) / pmax(1, abs(l2))), 1e-12)
  }
})

test_that("endpoint kernel derivatives are accurate within each smooth piece", {
  skip_if_not_installed("numDeriv")
  ep <- egpd:::degpd1_ep_cpp
  f0 <- function(p, y, B) sum(ep(y, B, p[1], rep(p[2], length(y)), rep(p[3], length(y)), 0L)[, 1])
  for (cs in list(list(y = c(0, 1, 3, 5, 7, 9, 10), B = 10, p = c(0.5, log(2), log(1.5))),
                  list(y = c(0, 1, 3, 5, 7, 9, 10), B = 11, p = c(0.7, log(0.6), log(0.8))),
                  list(y = c(0, 1, 3, 5, 7, 9, 10), B = 11, p = c(30, log(40), log(0.8))),
                  list(y = c(0, 4, 10, 10), B = 10, p = c(0.01, log(1.2), log(3))))) {
    A <- colSums(ep(cs$y, cs$B, cs$p[1], rep(cs$p[2], length(cs$y)), rep(cs$p[3], length(cs$y)), 2L))
    g <- numDeriv::grad(f0, cs$p, y = cs$y, B = cs$B)
    H <- numDeriv::hessian(f0, cs$p, y = cs$y, B = cs$B)
    hu <- c(H[1, 1], H[1, 2], H[1, 3], H[2, 2], H[2, 3], H[3, 3])
    expect_lt(max(abs(A[2:4] - g) / pmax(1, abs(g))), 1e-7)
    expect_lt(max(abs(A[5:10] - hu) / pmax(1, abs(hu))), 1e-6)
  }
  ## at the knot M = m + 1 (m = 10): the expression is the top-count one from the
  ## left, and the right derivative in M approaches it for a > 1 and diverges for a < 1
  y <- c(0, 3, 10)
  dleft <- function(la) ep(y, 11, 0, rep(la, 3), rep(0, 3), 2L)[, 2]
  dright <- function(la, h) ep(y, 11, h, rep(la, 3), rep(0, 3), 2L)[, 2]
  expect_equal(dleft(log(3)), ep(y, 10, 1, rep(log(3), 3), rep(0, 3), 2L)[, 2])
  ## (the difference is the O(h) change of the smooth rows' derivatives)
  expect_lt(abs(sum(dright(log(3), 1e-9)) - sum(dleft(log(3)))), 1e-7)
  expect_gt(sum(dright(log(0.5), 1e-12)), sum(dleft(log(0.5))) + 1e4)
})

test_that("degpd_endpoint selects an interior endpoint below the knot (m < M < m + 1)", {
  skip_on_cran()
  skip_if_not_installed("Rmpfr")
  d <- ep_sim(400, 12.5, 1.5, 21)
  fit <- degpd_endpoint(list(la = y ~ 1, lkappa = ~ x), d, compare = FALSE)
  s <- fit$selected
  expect_identical(fit$status, "fitted")
  expect_identical(s$candidate, "below")
  expect_true(s$attained)
  expect_true(s$M > fit$m && s$M < fit$m + 1)
  cb <- fit$candidates[fit$candidates$candidate == "below", ]
  expect_lt(cb$grad, 1e-4)
  expect_true(cb$joint.converged)
  expect_lt(abs(cb$profile.vs.joint), 1e-6)
  ## the knot is not a maximum: the log-likelihood decreases into it from the left
  expect_lt(fit$knot$left, 0)
  expect_false(fit$knot$local_max)
  expect_true(all(fit$knot$increments$left > 0))
  ## objective = independent high-precision log-likelihood at the returned parameters
  ep_check_mpfr(fit, d)
  ## and = ddiscegpd(type = 1) at the reported (sigma, xi, kappa)
  p <- s$params
  expect_equal(s$logLik, sum(ddiscegpd(d$y, sigma = p$sigma, xi = p$xi, kappa = p$kappa,
                                       type = 1, log = TRUE)), tolerance = 1e-9)
})

test_that("degpd_endpoint selects the knot M = m + 1 with one-sided optimality", {
  skip_on_cran()
  skip_if_not_installed("Rmpfr")
  d <- ep_sim(400, 12, 0.7, 11)
  fit <- degpd_endpoint(list(la = y ~ 1, lkappa = ~ x), d)
  s <- fit$selected
  expect_identical(s$candidate, "knot")
  expect_true(s$attained)
  expect_identical(s$M, fit$m + 1)
  expect_identical(s$gap, 0)
  k <- fit$knot
  expect_true(k$local_max)
  expect_gte(k$left, 0)                     # left derivative of log L in M
  expect_identical(k$right, -Inf)           # a < 1 at the top count
  expect_lt(max(k$a_top), 1)
  expect_match(k$regime, "a < 1")
  expect_true(all(c(k$increments$left, k$increments$right) <= 1e-6))
  expect_lt(k$beta_grad, 1e-4)
  ## both sides rise to the knot
  expect_true(all(fit$candidates$class[fit$candidates$candidate != "knot"] == "reaches knot"))
  ep_check_mpfr(fit, d)
  ## the same objective: no comparator does better (the free identity-link fit of the
  ## same model stalls at this endpoint)
  cmp <- fit$comparison
  expect_true(all(cmp$pen.logLik[-1] <= s$pen.logLik + 1e-6, na.rm = TRUE))
  expect_match(paste(capture.output(print(fit)), collapse = "\n"), "No inverse-Hessian")
})

test_that("degpd_endpoint selects an endpoint beyond the knot (M > m + 1)", {
  skip_on_cran()
  skip_if_not_installed("Rmpfr")
  d <- ep_sim(300, 30, 3, 12)
  fit <- degpd_endpoint(list(la = y ~ 1, lkappa = ~ x), d, compare = FALSE)
  s <- fit$selected
  expect_identical(s$candidate, "above")
  expect_true(s$attained)
  expect_gt(s$M, fit$m + 1)
  expect_identical(s$B, fit$m + 1)
  expect_gt(fit$knot$right, 0)              # log L still increasing right of the knot
  expect_false(fit$knot$local_max)
  ep_check_mpfr(fit, d)
})

test_that("a nearly exponential sample is reported as the M -> Inf limit, not an estimate", {
  skip_on_cran()
  skip_if_not_installed("Rmpfr")
  d <- ep_sim(300, 400, 100, 13)
  fit <- degpd_endpoint(list(la = y ~ 1, lkappa = ~ x), d)
  s <- fit$selected
  expect_false(s$attained)
  expect_match(s$class, "limit M -> Inf")
  expect_true(any(grepl("^Nonattainment", fit$notes)))
  expect_gt(s$M, 1e6)
  ## the limit is the xi = 0 model with M/a fixed: the same penalised objective
  xi0 <- fit$comparison$pen.logLik[fit$comparison$model == "xi = 0"]
  expect_lt(abs(s$pen.logLik - xi0), 1e-3)
  ep_check_mpfr(fit, d)
})

test_that("degenerate and all-zero samples are reported, not fitted", {
  skip_on_cran()
  z <- degpd_endpoint(list(la = y ~ 1, lkappa = ~ 1), data.frame(y = rep(0, 20)))
  expect_identical(z$status, "all_zero")
  expect_null(z$selected)
  expect_match(z$notes, "not identifiable")
  expect_match(paste(capture.output(print(z)), collapse = " "), "not identifiable")
  ## a two-point sample: the shapes run to a limit, nothing is attained
  y <- c(rep(0, 30), rep(5, 30))
  f <- degpd_endpoint(list(la = y ~ 1, lkappa = ~ 1), data.frame(y = y), compare = FALSE)
  expect_false(f$selected$attained)
  expect_false(any(f$candidates$attained))
  expect_true(any(grepl("^Nonattainment", f$notes)))
  expect_error(degpd_endpoint(list(la = y ~ 1, lkappa = ~ 1), data.frame(y = c(1, 2.5))),
               "nonnegative integer")
  expect_error(degpd_endpoint(y ~ 1, data.frame(y = 1:3)), "list of two formulas")
})

test_that("smoothing parameters are fixed across candidates and reproducible", {
  skip_on_cran()
  d <- ep_sim(400, 12, 0.7, 14)
  f1 <- degpd_endpoint(list(la = y ~ 1, lkappa = ~ s(x, k = 6)), d, compare = FALSE)
  expect_match(f1$smoothing$method, "REML conditional on M = 12")
  expect_length(f1$smoothing$sp, 1L)
  expect_identical(f1$selected$candidate, "knot")
  ## penalised = log-likelihood - penalty, the same penalty for every candidate
  b <- unlist(f1$selected$coefficients)
  expect_lt(f1$selected$pen.logLik, f1$selected$logLik)
  f2 <- degpd_endpoint(list(la = y ~ 1, lkappa = ~ s(x, k = 6)), d, sp = f1$smoothing$sp,
                       compare = FALSE)
  expect_identical(f2$smoothing$method, "supplied")
  expect_equal(f2$selected$pen.logLik, f1$selected$pen.logLik, tolerance = 1e-8)
  expect_equal(f2$selected$M, f1$selected$M)
  ## named formulas in either order, response on either formula
  f3 <- degpd_endpoint(list(lkappa = y ~ s(x, k = 6), la = ~ 1), d, sp = f1$smoothing$sp,
                       compare = FALSE)
  expect_equal(f3$selected$pen.logLik, f1$selected$pen.logLik, tolerance = 1e-8)
})
