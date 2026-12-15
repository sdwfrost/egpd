## Covariate-dependent endpoints (degpd_endpoint(list(lM = ...)), the active-set solver of
## EXACT_ENDPOINT_BRIEF section 4).
##
## Simulated data with log M_i = b0 + b1 x_i. Checks: the solver never evaluates the
## likelihood at an infeasible point and every iterate is feasible; the objective at the
## returned parameters equals an independent Rmpfr evaluation (320 bits) of the model-1
## log-likelihood, sum log(S(y) - S(y + 1)) with S(z) = 1 - (1 - ((M - z)/M)^a)^kappa, the
## rows of active switches at M_i = y_i + 1 exactly and the others at M_i = exp(eta_i) with
## eta_i formed in 320 bits; one-sided increments along random and active-hyperplane
## tangent directions, evaluated independently with ddiscegpd(), never improve the
## objective; and a brute-force search over the hyperplane arrangement of a small problem
## finds nothing better.

epg_sim <- function(n, b, a, k = 1.5, seed = 1) {
  set.seed(seed)
  x <- runif(n)
  M <- exp(b[1] + b[2] * x)
  y <- rdiscegpd(n, sigma = M / a, xi = -1 / a, kappa = k, type = 1)
  data.frame(y = y, x = x)
}
## -log-likelihood at `prec` bits from the coefficients of a fit
epg_mpfr_nll <- function(fit, prec = 320L) {
  D <- fit$design; th <- fit$theta
  mp <- function(v) Rmpfr::mpfr(v, prec)
  lin <- function(i) {
    X <- D$X[[i]]; b <- th[D$id[[i]]]
    out <- mp(D$off[[i]])
    for (j in seq_along(b)) out <- out + mp(X[, j]) * mp(b[j])
    out
  }
  M <- exp(lin(1)); a <- exp(lin(2)); k <- exp(lin(3))
  snap <- fit$params$side == "switch"
  if (any(snap)) M[snap] <- mp(D$y[snap] + 1)
  S <- function(z) {
    zz <- mp(z)
    q <- M - zz
    s <- mp(rep(0, length(z)))
    ok <- q > 0
    if (any(ok)) s[ok] <- 1 - (1 - (q[ok] / M[ok])^a[ok])^k[ok]
    s[z <= 0] <- mp(1)
    s
  }
  -Rmpfr::asNumeric(sum(log(S(D$y) - S(D$y + 1))))
}
## penalised NLL at theta from ddiscegpd() (an independent kernel in (sigma, xi))
epg_ddisc_f <- function(fit, theta) {
  D <- fit$design
  lp <- function(i) drop(D$X[[i]] %*% theta[D$id[[i]]]) + D$off[[i]]
  M <- exp(lp(1)); a <- exp(lp(2)); k <- exp(lp(3))
  -sum(ddiscegpd(D$y, sigma = M / a, xi = -1 / a, kappa = k, type = 1, log = TRUE)) +
    0.5 * sum(theta * drop(D$S %*% theta))
}
epg_feasible <- function(fit) {
  p <- fit$params
  expect_identical(fit$convergence$infeasible.evaluations, 0L)
  expect_gt(fit$convergence$min.slack, 0)
  expect_true(all(p$M[p$y > 0] > p$y[p$y > 0]))
  expect_true(all(p$gap[p$side == "below" & p$y > 0] > 0))
}

test_that("a regular solution (a > 1): feasible path, Rmpfr objective, stationarity", {
  skip_on_cran()
  skip_if_not_installed("Rmpfr")
  d <- epg_sim(300, c(log(20), 1), 1.5, seed = 3)
  fit <- degpd_endpoint(list(lM = y ~ x, la = ~ 1, lkappa = ~ 1), d)
  expect_s3_class(fit, "degpd_endpoint_gam")
  expect_identical(fit$status, "fitted")
  expect_true(fit$attained)
  expect_match(fit$convergence$status, "^converged")
  epg_feasible(fit)
  expect_equal(nrow(fit$active), 0L)
  expect_true(fit$stationarity$local.optimum)
  expect_lt(fit$stationarity$max.logLik.increase, 1e-8)
  expect_lt(fit$stationarity$reduced.gradient, 1e-4)
  ref <- epg_mpfr_nll(fit)
  expect_lt(abs(-fit$logLik - ref) / max(1, abs(ref)), 1e-12)
  ## close to the truth (log M = log 20 + x, a = 1.5)
  expect_lt(abs(fit$coefficients$lM[["x"]] - 1), 0.2)
  expect_lt(abs(fit$coefficients$la[[1]] - log(1.5)), 0.3)
  ## and the objective is ddiscegpd()'s at the reported (sigma, xi, kappa)
  p <- fit$params
  expect_equal(fit$logLik, sum(ddiscegpd(p$y, sigma = p$sigma, xi = p$xi, kappa = p$kappa,
                                         type = 1, log = TRUE)), tolerance = 1e-10)
})

test_that("a < 1: active switches satisfy the one-sided conditions and no direction improves", {
  skip_on_cran()
  skip_if_not_installed("Rmpfr")
  d <- epg_sim(200, c(log(20), 1), 0.6, seed = 3)
  fit <- degpd_endpoint(list(lM = y ~ x, la = ~ 1, lkappa = ~ 1), d)
  expect_true(fit$attained)
  epg_feasible(fit)
  act <- fit$active
  expect_gte(nrow(act), 1L)
  expect_true(all(act$a.max < 1))
  expect_true(all(is.infinite(act$J)))
  ## multiplier test: mu_k <= 0 (lowering M_k off its switch does not help; raising it
  ## has an infinite one-sided slope)
  expect_true(all(act$one.sided.ok))
  expect_true(all(act$mu <= 1e-6 * pmax(1, abs(act$left.deriv))))
  expect_true(all(fit$params$side[fit$params$side == "switch"] == "switch"))
  expect_equal(fit$params$M[fit$params$side == "switch"],
               fit$params$y[fit$params$side == "switch"] + 1)
  ## the package's probes
  pr <- fit$stationarity$probes
  expect_true(all(pr$max.logLik.increase <= 1e-8))
  expect_true(fit$stationarity$local.optimum)
  ## independent probes with ddiscegpd(): random directions and the tangents of the
  ## active hyperplanes, one-sided steps h in both orientations
  D <- fit$design; th <- fit$theta
  f0 <- -fit$pen.logLik
  set.seed(99)
  dirs <- replicate(30, { v <- rnorm(D$np); v / sqrt(sum(v^2)) }, simplify = FALSE)
  N <- egpd:::.epv_null(D, fit$active.groups)
  dirs <- c(dirs, lapply(seq_len(ncol(N)), function(j) N[, j]))
  worst <- -Inf
  for (v in dirs) for (s in c(-1, 1)) for (h in c(1e-6, 1e-4, 1e-2)) {
    t2 <- th + s * h * v
    eM <- drop(D$X[[1]] %*% t2[D$id[[1]]])
    if (any(exp(eM[D$y > 0]) <= D$y[D$y > 0])) next          # infeasible: +Inf
    worst <- max(worst, f0 - epg_ddisc_f(fit, t2))
  }
  expect_lt(worst, 1e-7)
  ## the objective against 320-bit arithmetic (active rows exactly on their switch)
  ref <- epg_mpfr_nll(fit)
  expect_lt(abs(-fit$logLik - ref) / max(1, abs(ref)), 1e-12)
  ## the rounded coefficients put the active rows within rounding of their switch
  expect_lt(abs(fit$pen.logLik - fit$pen.logLik.unsnapped), 1e-4)
})

test_that("the solution matches a brute-force search of a small hyperplane arrangement", {
  skip_on_cran()
  d <- epg_sim(30, c(log(15), 0.8), 0.6, seed = 6)
  fit <- degpd_endpoint(list(lM = y ~ x, la = ~ 1, lkappa = ~ 1), d)
  D <- fit$design
  i1 <- D$id[[1]]; i23 <- c(D$id[[2]], D$id[[3]])
  ev <- egpd:::.epv_eval
  feas <- egpd:::.epv_is_feasible
  ## Newton in (log a, log kappa) with the endpoint coefficients and active set fixed
  inner <- function(beta, A, nu = c(-0.5, 0.4)) {
    th <- numeric(D$np); th[i1] <- beta; th[i23] <- nu
    e <- ev(th, D, A, 2L)
    if (!is.finite(e$f)) return(Inf)
    for (it in 1:80) {
      g <- e$g[i23]; H <- e$H[i23, i23]; es <- eigen(H, symmetric = TRUE)
      st <- -drop(es$vectors %*% (crossprod(es$vectors, g) / pmax(abs(es$values), 1e-8)))
      if (max(abs(st)) > 2) st <- st * 2 / max(abs(st))
      t <- 1
      repeat {
        t2 <- th; t2[i23] <- th[i23] + t * st
        e2 <- ev(t2, D, A, 2L)
        if (is.finite(e2$f) && e2$f <= e$f) break
        t <- t / 2
        if (t < 1e-10) return(e$f)
      }
      done <- e$f - e2$f < 1e-13
      th <- t2; e <- e2
      if (done) break
    }
    e$f
  }
  Xg <- D$Xg; cg <- D$lc1g - D$og; G <- D$ng
  best <- Inf
  ## vertices: two switches active
  for (i in 1:(G - 1)) for (j in (i + 1):G) {
    C <- Xg[c(i, j), ]
    if (abs(det(C)) < 1e-12) next
    b <- solve(C, cg[c(i, j)])
    th <- numeric(D$np); th[i1] <- b
    if (feas(th, D)) best <- min(best, inner(b, c(i, j)))
  }
  ## lines: one switch active; the profile is smooth between crossings
  for (i in 1:G) {
    n0 <- c(-Xg[i, 2], Xg[i, 1]); n0 <- n0 / sqrt(sum(n0^2))
    b0 <- Xg[i, ] * cg[i] / sum(Xg[i, ]^2)
    v <- drop(Xg %*% n0); e0 <- drop(Xg %*% b0)
    cr <- ((cg - e0) / v)[-i]
    fz <- D$yg > 0
    fb <- (D$lc0g[fz] - e0[fz]) / v[fz]
    br <- sort(unique(c(-6, 6, cr[is.finite(cr) & abs(cr) < 6], fb[is.finite(fb) & abs(fb) < 6])))
    pf <- function(s) {
      b <- b0 + s * n0; th <- numeric(D$np); th[i1] <- b
      if (!feas(th, D)) return(1e300)
      inner(b, i)
    }
    for (k in seq_len(length(br) - 1L)) {
      if (br[k + 1L] - br[k] < 1e-12) next
      th <- numeric(D$np); th[i1] <- b0 + (br[k] + br[k + 1L]) / 2 * n0
      if (!feas(th, D)) next
      best <- min(best, stats::optimize(pf, br[k:(k + 1L)], tol = 1e-11)$objective)
    }
  }
  ## no active switch: grid, refined by Nelder-Mead from the best points
  gp <- expand.grid(b0 = seq(log(max(d$y)), log(max(d$y)) + 1.5, length.out = 25),
                    b1 = seq(-1.5, 1.5, length.out = 25))
  pf2 <- function(b) {
    th <- numeric(D$np); th[i1] <- b
    if (!feas(th, D)) return(1e300)
    inner(b, integer())
  }
  gf <- apply(gp, 1, pf2)
  for (k in order(gf)[1:5])
    best <- min(best, stats::optim(unlist(gp[k, ]), pf2, control = list(reltol = 1e-14))$value)
  expect_lt(-fit$pen.logLik - best, 1e-8)
  expect_true(fit$stationarity$local.optimum)
})

test_that("lM ~ 1 with the active-set solver reproduces the common-endpoint profile fit", {
  skip_on_cran()
  ep_sim <- function(n, M, a, seed) {
    set.seed(seed); x <- runif(n)
    data.frame(y = rdiscegpd(n, sigma = M / a, xi = -1 / a, kappa = exp(0.3 + x), type = 1),
               x = x)
  }
  for (cs in list(c(400, 12.5, 1.5, 21), c(400, 12, 0.7, 11), c(300, 30, 3, 12))) {
    d <- ep_sim(cs[1], cs[2], cs[3], cs[4])
    p <- degpd_endpoint(list(la = y ~ 1, lkappa = ~ x), d, compare = FALSE)
    a <- degpd_endpoint(list(lM = y ~ 1, la = ~ 1, lkappa = ~ x), d, method = "active-set")
    expect_true(a$attained)
    expect_lt(abs(a$pen.logLik - p$selected$pen.logLik), 1e-8)
    expect_lt(abs(a$params$M[1] - p$selected$M) / p$selected$M, 1e-6)
    if (p$selected$candidate == "knot") {
      expect_equal(a$params$M[1], p$m + 1)
      expect_equal(nrow(a$active), 1L)
    }
  }
  ## "auto" keeps lM ~ 1 on the profile method
  d <- ep_sim(200, 12.5, 1.5, 21)
  expect_s3_class(degpd_endpoint(list(lM = y ~ 1, la = ~ 1, lkappa = ~ 1), d, compare = FALSE),
                  "degpd_endpoint")
})

test_that("the exponential limit is reported as nonattainment", {
  skip_on_cran()
  set.seed(13); x <- runif(300)
  d <- data.frame(y = rdiscegpd(300, sigma = 400 / 100, xi = -1 / 100,
                                kappa = exp(0.3 + x), type = 1), x = x)
  a <- degpd_endpoint(list(lM = y ~ 1, la = ~ 1, lkappa = ~ x), d, method = "active-set")
  expect_false(a$attained)
  expect_true(any(grepl("exponential", a$limit)))
  expect_true(any(grepl("^Nonattainment", a$notes)))
  expect_false(a$stationarity$local.optimum)
})

test_that("a design without an intercept is started by the phase-1 feasibility search", {
  skip_on_cran()
  set.seed(4); n <- 250
  x1 <- runif(n, 0.5, 1.5); x2 <- runif(n)
  M <- exp(2.5 * x1 + 0.8 * x2)
  d <- data.frame(y = rdiscegpd(n, sigma = M / 1.3, xi = -1 / 1.3, kappa = 2, type = 1),
                  x1 = x1, x2 = x2)
  fit <- degpd_endpoint(list(lM = y ~ x1 + x2 - 1, la = ~ 1, lkappa = ~ 1), d)
  expect_true(all(startsWith(fit$starts$start, "phase1")))
  expect_true(fit$attained)
  epg_feasible(fit)
  expect_true(fit$stationarity$local.optimum)
  expect_lt(abs(fit$coefficients$lM[["x1"]] - 2.5), 0.3)
  ## the feasibility search itself, from coefficients far below the counts
  D <- fit$design
  b <- egpd:::.epv_feasible(D, c(-5, -5))
  expect_true(all(drop(D$X[[1]] %*% b)[D$y > 0] > log(D$y[D$y > 0])))
})

test_that("zero counts: rows below their switch (M <= 1) contribute log 1", {
  skip_on_cran()
  skip_if_not_installed("Rmpfr")
  d <- epg_sim(300, c(-1, 3), 1.2, k = 1, seed = 8)
  expect_gt(mean(d$y == 0), 0.2)
  fit <- degpd_endpoint(list(lM = y ~ x, la = ~ 1, lkappa = ~ 1), d)
  expect_true(fit$attained)
  epg_feasible(fit)
  p <- fit$params
  z <- p$y == 0 & p$side == "below"
  expect_true(any(z))
  expect_true(all(p$M[z] < 1))
  ref <- epg_mpfr_nll(fit)
  expect_lt(abs(-fit$logLik - ref) / max(1, abs(ref)), 1e-12)
  expect_true(fit$stationarity$local.optimum)
})

test_that("with la ~ 1 the objective is that of the identity-link egpd() fit at its sp", {
  skip_on_cran()
  set.seed(5); n <- 400; x <- runif(n)
  M <- exp(log(30) + sin(2 * pi * x) * 0.4)
  d <- data.frame(y = rdiscegpd(n, sigma = M / 1.6, xi = -1 / 1.6, kappa = 1.3, type = 1), x = x)
  ef <- suppressWarnings(egpd(list(lsigma = y ~ s(x, k = 8), xi = ~ 1, lkappa = ~ 1), d,
                              family = "degpd", degpd.args = list(m = 1, link = "identity"),
                              restarts = FALSE))
  xi <- predict(ef, type = "response")$shape[1]
  expect_lt(xi, 0)
  b <- as.vector(ef$coefficients); id <- ef$likdata$idpars
  st <- list(lM = b[id == 1], la = log(-1 / xi), lkappa = b[id == 3])
  st$lM[1] <- st$lM[1] + log(-1 / xi)
  fit <- degpd_endpoint(list(lM = y ~ s(x, k = 8), la = ~ 1, lkappa = ~ 1), d, sp = ef$sp,
                        start = st)
  D <- fit$design
  expect_equal(unname(D$X[[1]]), unname(ef$likdata$X[[1]]))
  th <- egpd:::.epv_user_start(st, D)
  pll_egpd <- egpd:::.pen_loglik(ef)
  expect_lt(abs(-egpd:::.epv_eval(th, D)$f - pll_egpd), 1e-8)
  ## the endpoint fit is at least as good, and here the same regular optimum
  expect_gte(fit$pen.logLik, pll_egpd - 1e-6)
  expect_identical(fit$smoothing$method, "supplied")
  epg_feasible(fit)
})

test_that("smoothing parameters default to the exponential reference fit; la smooths need sp", {
  skip_on_cran()
  set.seed(6); n <- 300; x <- runif(n)
  M <- exp(log(25) + 0.5 * x)
  d <- data.frame(y = rdiscegpd(n, sigma = M / 2, xi = -1 / 2, kappa = 1.3, type = 1), x = x)
  fit <- degpd_endpoint(list(lM = y ~ s(x, k = 6), la = ~ 1, lkappa = ~ 1), d)
  expect_match(fit$smoothing$method, "exponential")
  expect_length(fit$smoothing$sp, 1L)
  ref <- suppressWarnings(egpd(list(lsigma = y ~ s(x, k = 6), xi = ~ 1, lkappa = ~ 1), d,
                               family = "degpd", degpd.args = list(m = 1, link = "identity"),
                               fixed = list(xi = 0), restarts = FALSE))
  expect_equal(unname(fit$smoothing$sp), unname(ref$sp), tolerance = 1e-8)
  epg_feasible(fit)
  expect_error(degpd_endpoint(list(lM = y ~ x, la = ~ s(x, k = 5), lkappa = ~ 1), d),
               "must be supplied")
})

test_that("shape.restriction = 'C2' restricts a > 2 and is reported", {
  skip_on_cran()
  d <- epg_sim(200, c(log(20), 1), 0.6, seed = 3)
  fit <- degpd_endpoint(list(lM = y ~ x, la = ~ 1, lkappa = ~ 1), d, shape.restriction = "C2")
  expect_true(all(fit$params$a > 2))
  expect_true(any(grepl("a > 2", fit$restrictions$model)))
  epg_feasible(fit)
  expect_equal(nrow(fit$active), 0L)
  free <- degpd_endpoint(list(lM = y ~ x, la = ~ 1, lkappa = ~ 1), d)
  expect_gt(free$pen.logLik, fit$pen.logLik)
  ## a = 0.6 in truth: the restriction binds (a runs to its bound) and says so
  expect_true(fit$restriction.binding)
  expect_true(any(grepl("restriction binds", fit$notes)))
  d3 <- epg_sim(300, c(log(20), 1), 4, seed = 4)
  fit3 <- degpd_endpoint(list(lM = y ~ x, la = ~ 1, lkappa = ~ 1), d3, shape.restriction = "C2")
  expect_false(fit3$restriction.binding)
  expect_false(degpd_endpoint(list(lM = y ~ x, la = ~ 1, lkappa = ~ 1), d3)$restriction.binding)
  expect_error(degpd_endpoint(list(la = y ~ 1, lkappa = ~ 1), d, method = "profile",
                              shape.restriction = "C2"), "active-set")
})

test_that("all-zero samples and bad formulas are reported", {
  z <- degpd_endpoint(list(lM = y ~ x, la = ~ 1, lkappa = ~ 1),
                      data.frame(y = rep(0, 20), x = runif(20)))
  expect_identical(z$status, "all_zero")
  expect_s3_class(z, "degpd_endpoint_gam")
  expect_output(print(z), "not identifiable")
  d <- data.frame(y = 1:5, x = 1:5)
  expect_error(degpd_endpoint(list(lM = y ~ x, la = ~ 1), d), "lkappa")
  expect_error(degpd_endpoint(list(lM = y ~ x, la = ~ 1, lkappa = ~ 1), d, method = "profile"),
               "common endpoint")
  expect_error(degpd_endpoint(list(lM = y ~ x, la = ~ 1, lkappa = ~ 1), d,
                              control = list(foo = 1)), "control")
})
