## Distribution conventions of the bounded-tail DEGPD on the grid of
## EXACT_ENDPOINT_BRIEF section 5: xi in {-2, -1, -0.75, -0.5, -0.25, -0.1, -0.01, 0,
## 0.1}, endpoint integer parts {5, 20, 100}, fractions {0, 1e-4, 0.01, 0.5, 0.99},
## kappa in {0.25, 1, 5}. Normalisation over the finite support, exact zero mass outside
## it, CDF/survival consistency, monotone quantiles with the exact top count, simulation
## frequencies, the zero-inflated paths, and profile-likelihood intervals for the common
## endpoint.
##
## The support of Y = floor(Z) ends at N = ceiling(M) - 1 with M = -sigma/xi; M is
## computed exactly from the doubles (sigma, xi) with 200-bit Rmpfr arithmetic, so that
## an integer endpoint (fraction 0) is recognised as such only if the rounded sigma
## gives one.

grid_cases <- function() {
  g <- expand.grid(kappa = c(0.25, 1, 5), frac = c(0, 1e-4, 0.01, 0.5, 0.99),
                   int = c(5, 20, 100), xi = c(-2, -1, -0.75, -0.5, -0.25, -0.1, -0.01))
  g$sigma <- -g$xi * (g$int + g$frac)
  g
}
exact_N <- function(sigma, xi) {
  M <- -Rmpfr::mpfr(sigma, 200) / Rmpfr::mpfr(xi, 200)
  as.numeric(ceiling(M)) - 1
}

test_that("normalisation, zero mass outside the support and CDF/survival consistency on the grid", {
  skip_on_cran()
  skip_if_not_installed("Rmpfr")
  g <- grid_cases()
  for (i in seq_len(nrow(g))) {
    s <- g$sigma[i]; xi <- g$xi[i]; k <- g$kappa[i]
    N <- exact_N(s, xi)
    info <- sprintf("xi %g, M %g + %g, kappa %g (N = %d)", xi, g$int[i], g$frac[i], k, N)
    lp <- ddiscegpd(0:(N + 3), sigma = s, xi = xi, kappa = k, type = 1, log = TRUE)
    ## the top count has positive mass; nothing beyond it, exactly
    expect_true(is.finite(lp[N + 1]), info = info)
    expect_identical(lp[(N + 2):(N + 4)], rep(-Inf, 3), info = info)
    expect_identical(ddiscegpd(N + 1:3, sigma = s, xi = xi, kappa = k, type = 1), c(0, 0, 0),
                     info = info)
    expect_equal(sum(exp(lp[1:(N + 1)])), 1, tolerance = 1e-12, info = info)
    ## CDF and survival: complementary, exact at the top, increments equal to the PMF
    lc <- pdiscegpd(0:(N + 1), sigma = s, xi = xi, kappa = k, type = 1, log.p = TRUE)
    ls <- pdiscegpd(0:(N + 1), sigma = s, xi = xi, kappa = k, type = 1, log.p = TRUE,
                    lower.tail = FALSE)
    expect_lt(max(abs(pmax(lc, ls) + log1p(exp(-abs(lc - ls))))[1:N]), 1e-14, label = info)
    expect_identical(lc[(N + 1):(N + 2)], c(0, 0), info = info)
    expect_identical(ls[(N + 1):(N + 2)], c(-Inf, -Inf), info = info)
    pmf_from_cdf <- c(exp(lc[1]), diff(exp(lc[1:(N + 1)])))
    big <- exp(lp[1:(N + 1)]) > 1e-8
    expect_lt(max(abs(pmf_from_cdf[big] / exp(lp[1:(N + 1)][big]) - 1)), 1e-6, label = info)
    ## survival P(Y >= y) at the top count is the top-count mass, S(N)
    expect_equal(pdiscegpd(N - 1, sigma = s, xi = xi, kappa = k, type = 1, log.p = TRUE,
                           lower.tail = FALSE), lp[N + 1], tolerance = 1e-12, info = info)
  }
})

test_that("quantiles are monotone and end exactly at the top count on the grid", {
  skip_on_cran()
  skip_if_not_installed("Rmpfr")
  g <- grid_cases()
  pp <- c(0, 1e-12, seq(0.001, 0.999, length.out = 101), 1 - 1e-12, 1)
  for (i in seq_len(nrow(g))) {
    s <- g$sigma[i]; xi <- g$xi[i]; k <- g$kappa[i]
    N <- exact_N(s, xi)
    info <- sprintf("xi %g, M %g + %g, kappa %g", xi, g$int[i], g$frac[i], k)
    q <- qdiscegpd(pp, sigma = s, xi = xi, kappa = k, type = 1)
    expect_true(all(diff(q) >= 0), info = info)
    expect_identical(q[length(q)], N, info = info)
    expect_true(all(q >= 0 & q <= N), info = info)
    expect_identical(qdiscegpd(0, sigma = s, xi = xi, kappa = k, type = 1, lower.tail = FALSE), N,
                     info = info)
    ## integer ties: the quantile of the CDF at y is y
    yy <- as.numeric(0:N)
    lc <- pdiscegpd(yy, sigma = s, xi = xi, kappa = k, type = 1, log.p = TRUE)
    pm <- ddiscegpd(yy, sigma = s, xi = xi, kappa = k, type = 1)
    ## (a log CDF that rounds to 0 below the top count cannot be told from 1: for
    ## xi = -0.01, M = 5 + 2e-16, log P(Y = 5) = -3800 and log F(4) = -exp(-3800) = 0)
    ok <- pm > 1e-300 & c(TRUE, diff(lc) > 0) & (lc < 0 | yy == N)
    expect_identical(qdiscegpd(lc[ok], sigma = s, xi = xi, kappa = k, type = 1, log.p = TRUE),
                     yy[ok], info = info)
  }
})

test_that("xi = 0 and xi = 0.1 (no endpoint) keep normalisation and consistency", {
  for (xi in c(0, 0.1)) for (int in c(5, 20, 100)) for (k in c(0.25, 1, 5)) {
    s <- 0.1 * int
    info <- sprintf("xi %g, sigma %g, kappa %g", xi, s, k)
    K <- 2000
    lp <- ddiscegpd(0:K, sigma = s, xi = xi, kappa = k, type = 1, log = TRUE)
    expect_true(all(is.finite(lp[1:200])), info = info)
    tail_mass <- pdiscegpd(K, sigma = s, xi = xi, kappa = k, type = 1, lower.tail = FALSE)
    expect_equal(sum(exp(lp)) + tail_mass, 1, tolerance = 1e-12, info = info)
    lc <- pdiscegpd(0:200, sigma = s, xi = xi, kappa = k, type = 1, log.p = TRUE)
    ls <- pdiscegpd(0:200, sigma = s, xi = xi, kappa = k, type = 1, log.p = TRUE, lower.tail = FALSE)
    fin <- is.finite(ls)
    expect_lt(max(abs(pmax(lc, ls) + log1p(exp(-abs(lc - ls))))[fin]), 1e-13, label = info)
    q <- qdiscegpd(seq(0, 0.999, length.out = 201), sigma = s, xi = xi, kappa = k, type = 1)
    expect_true(all(diff(q) >= 0), info = info)
    expect_identical(qdiscegpd(1, sigma = s, xi = xi, kappa = k, type = 1), Inf, info = info)
  }
})

test_that("simulation frequencies match the PMF and never exceed the top count", {
  skip_on_cran()
  skip_if_not_installed("Rmpfr")
  cases <- list(c(-2, 5, 0, 0.25), c(-2, 5, 0.99, 5), c(-1, 20, 1e-4, 1), c(-0.75, 5, 0.5, 5),
                c(-0.5, 20, 0, 0.25), c(-0.25, 5, 0.01, 1), c(-0.1, 5, 0.99, 5),
                c(-0.01, 5, 0.5, 1), c(-1, 5, 0, 5), c(-2, 20, 0.01, 1))
  set.seed(20261215)
  nsim <- 4e4
  for (cc in cases) {
    xi <- cc[1]; M <- cc[2] + cc[3]; k <- cc[4]; s <- -xi * M
    N <- exact_N(s, xi)
    info <- sprintf("xi %g, M %g, kappa %g", xi, M, k)
    r <- rdiscegpd(nsim, sigma = s, xi = xi, kappa = k, type = 1)
    expect_true(max(r) <= N, info = info)
    expect_true(all(r == floor(r) & r >= 0), info = info)
    p <- ddiscegpd(0:N, sigma = s, xi = xi, kappa = k, type = 1)
    ## Pearson test on cells pooled to an expected count of at least 20
    o <- tabulate(r + 1, N + 1)
    grp <- pmin(cumsum(nsim * p) %/% 20, max(cumsum(nsim * p) %/% 20) - 1)
    E <- tapply(nsim * p, grp, sum); O <- tapply(o, grp, sum)
    keep <- E > 0
    stat <- sum((O[keep] - E[keep])^2 / E[keep])
    expect_gt(stats::pchisq(stat, sum(keep) - 1, lower.tail = FALSE), 1e-4, label = info)
  }
})

test_that("zero-inflated DEGPD: log-add-exp at zero, nonstructural mass on positive counts", {
  ## (sigma, xi, kappa): P(0) moderate, tiny (kappa = 5, M = 100.5), and one (M <= 1)
  pars <- list(c(2, -0.5, 1), c(50.25, -0.5, 5), c(0.4, -0.5, 1), c(6, -2, 0.25))
  for (pp in pars) for (pi in c(1e-300, 1e-8, 0.3, 0.999999)) {
    s <- pp[1]; xi <- pp[2]; k <- pp[3]
    N <- ceiling(-s / xi) - 1
    info <- sprintf("sigma %g, xi %g, kappa %g, pi %g", s, xi, k, pi)
    ld <- ddiscegpd(0:(N + 2), sigma = s, xi = xi, kappa = k, type = 1, log = TRUE)
    lz <- dzidiscegpd(0:(N + 2), pi = pi, sigma = s, xi = xi, kappa = k, type = 1, log = TRUE)
    ## y = 0: log(pi + (1 - pi) P(0)) by log-add-exp
    a <- log(pi); b <- log1p(-pi) + ld[1]
    ref0 <- if (ld[1] == 0) 0 else max(a, b) + log1p(exp(-abs(a - b)))
    expect_equal(lz[1], ref0, tolerance = 1e-14, info = info)
    expect_lte(lz[1], 0)
    ## y > 0: log(1 - pi) + log P(y), exact zero outside the support
    if (N >= 1) expect_equal(lz[2:(N + 1)], log1p(-pi) + ld[2:(N + 1)], tolerance = 1e-14, info = info)
    expect_identical(lz[(N + 2):(N + 3)], c(-Inf, -Inf), info = info)
    expect_identical(dzidiscegpd(N + 1, pi = pi, sigma = s, xi = xi, kappa = k, type = 1), 0)
    ## normalisation, CDF, survival and quantiles of the mixture
    expect_equal(sum(exp(lz[1:(N + 1)])), 1, tolerance = 1e-12, info = info)
    cz <- pzidiscegpd(0:(N + 1), pi = pi, sigma = s, xi = xi, kappa = k, type = 1)
    expect_equal(cz, cumsum(exp(lz[1:(N + 2)])), tolerance = 1e-12, info = info)
    expect_identical(cz[N + 1], 1)
    expect_identical(pzidiscegpd(N, pi = pi, sigma = s, xi = xi, kappa = k, type = 1,
                                 lower.tail = FALSE), 0)
    q <- qzidiscegpd(c(0, pi / 2, seq(0.01, 0.99, by = 0.01), 1), pi = pi, sigma = s, xi = xi,
                     kappa = k, type = 1)
    expect_true(all(diff(q) >= 0), info = info)
    expect_identical(q[length(q)], N, info = info)
    expect_identical(q[2], 0, info = info)
  }
  ## simulation: the zero frequency is pi + (1 - pi) P(0), nothing beyond N
  set.seed(5)
  r <- rzidiscegpd(4e4, pi = 0.3, sigma = 6, xi = -2, kappa = 0.25, type = 1)
  p0 <- dzidiscegpd(0, pi = 0.3, sigma = 6, xi = -2, kappa = 0.25, type = 1)
  expect_true(max(r) <= 2)
  expect_lt(abs(mean(r == 0) - p0), 4 * sqrt(p0 * (1 - p0) / 4e4))
})

test_that("the native ZIDEGPD objective (positive shape only) uses the same mixture", {
  ## The zero-inflated DEGPD carriers fitted by egpd() have a log link on xi, so
  ## xi = exp(eta) > 0 and they have no finite endpoint; their rows are
  ## -log(pi + (1 - pi) P(0)) at zero and -log(1 - pi) - log P(y) above it.
  X <- replicate(4, matrix(0, 1, 1), simplify = FALSE)
  nat <- function(y, s, xi, k, pi) do.call(egpd:::zidegpd1d0, c(list(list(0, 0, 0, 0)), X,
    list(y, 0L, 0L, list(log(s), log(xi), log(k), qlogis(pi)))))
  for (pp in list(c(2, 0.3, 1, 0.2), c(0.05, 0.1, 8, 1e-6), c(5, 0.5, 0.25, 0.9))) {
    for (y in c(0, 1, 7, 40)) {
      ref <- -dzidiscegpd(y, pi = pp[4], sigma = pp[1], xi = pp[2], kappa = pp[3], type = 1, log = TRUE)
      expect_equal(nat(y, pp[1], pp[2], pp[3], pp[4]), ref, tolerance = 1e-12,
                   info = paste(c(pp, y), collapse = " "))
    }
  }
})

test_that("profile-likelihood intervals for the common endpoint report their flags", {
  skip_on_cran()
  set.seed(3)
  d <- data.frame(y = rdiscegpd(200, sigma = 10.5 / 2, xi = -1 / 2, kappa = 1, type = 1))
  fit <- degpd_endpoint(list(la = y ~ 1, lkappa = ~ 1), d, compare = FALSE)
  ci <- confint(fit)
  expect_s3_class(ci, "degpd_endpoint_confint")
  expect_true(ci$lower > fit$m && ci$lower < fit$selected$M && ci$upper > fit$selected$M)
  ## the profile at the bounds is c/2 below the maximum
  D <- fit$design; m <- fit$m
  at <- function(M) {
    B <- if (M < m + 1) m else m + 1
    egpd:::.ep_inner(B, M - B, D, list(fit$selected$beta))$f
  }
  fhat <- -fit$selected$pen.logLik
  expect_equal(at(ci$lower) - fhat, qchisq(0.95, 1) / 2, tolerance = 1e-5)
  expect_equal(at(ci$upper) - fhat, qchisq(0.95, 1) / 2, tolerance = 1e-5)
  expect_false(ci$improved)
  ## a sample close to exponential: the upper bound is unbounded
  d2 <- data.frame(y = rdiscegpd(100, sigma = 3, xi = 0, kappa = 1, type = 1))
  ci2 <- confint(degpd_endpoint(list(la = y ~ 1, lkappa = ~ 1), d2, compare = FALSE))
  expect_true(ci2$upper.unbounded && is.infinite(ci2$upper))
  ## bootstrap calibration: full refits, failures counted as exceeding
  cb <- confint(fit, calibration = "bootstrap", data = d, nboot = 9, seed = 1)
  expect_identical(cb$boot$nboot, 9L)
  expect_true(is.finite(cb$crit) && cb$crit > 0)
  expect_identical(cb$calibration, "bootstrap")
  expect_error(confint(fit, calibration = "bootstrap"), "needs `data`")
})
