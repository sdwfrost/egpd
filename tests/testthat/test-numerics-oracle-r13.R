## Oracle comparisons at numerical stress points. Reference values were computed
## offline with independent 512-bit Rmpfr code (closed-form carriers 1, 4-6 and
## 32-point Gauss-Legendre quadrature in mpfr for the truncated-normal/-beta
## carriers; derivatives by mpfr central differences with h = 1e-30), not with any
## of this package's code paths.

rel <- function(a, b) max(abs(a - b) / pmax(1, abs(b)))
X1 <- function(n) replicate(n, matrix(0, 1, 1), simplify = FALSE)
nat0 <- function(f, n, y, eta, ...) do.call(f, c(list(replicate(n, 0, simplify = FALSE)), X1(n),
                                               list(y, 0L, 0L, as.list(eta)), list(...)))

test_that("carrier 5 (dDEGPD4) keeps log G4 accurate for large kappa", {
  ## kappa/2 multiplies log G4; log(G4) rounded where G4 ~ 1 (and was NaN once
  ## u rounded to one), giving -Inf or ~1e-4 relative errors in d/p.
  y <- c(1, 1e7, 1e5, 2); s <- c(1e-12, 1e-12, 1e-6, 1e-6)
  xi <- c(0.5, 1, 1, 0.5); k <- c(1e54, 1e20, 1e54, 1e20); d <- c(1e-3, 1, 1e3, 1e-3)
  lpmf <- c(-2.7381419317049672e+31, -23.815510157964276, -5.0049499504754954e+42, -645361092.38534415)
  lcdf <- c(-2.7381419317049672e+31, -9.9999990000001002, -5.0049499504754954e+42, -645361092.38534415)
  lsf  <- c(0, -4.5401005772498393e-05, 0, 0)
  expect_lt(rel(dDEGPD4(y, s, xi, d, k, log = TRUE), lpmf), 1e-9)
  expect_lt(rel(pDEGPD4(y, s, xi, d, k, log.p = TRUE), lcdf), 1e-12)
  expect_lt(rel(pDEGPD4(y, s, xi, d, k, log.p = TRUE, lower.tail = FALSE), lsf), 1e-12)
  expect_lt(rel(ddiscegpd(y, sigma = s, xi = xi, kappa = k, delta = d, type = 5, log = TRUE), lpmf), 1e-9)
})

test_that("DEGPD model 1 is accurate on the kappa -> Inf, sigma -> 0 ridge", {
  ## fixture-like fitted values (kappa ~ 1e54, sigma ~ 1e-11, Frechet limit)
  s <- 3.5e-11; xi <- 0.2610582; k <- 1.25e54
  y <- c(0, 1, 5880, 16647, 219862)
  lpmf <- c(-19011825929596836, -1336316496738993.2, -72.289451524306429, -9.4112285758251826, -20.592806143386035)
  lcdf <- c(-19011825929596836, -1336316496738993.2, -69.167472198176171, -1.2847794261853343, -6.539899064506091e-05)
  lsf  <- c(0, 0, -9.1400484345713099e-31, -0.32394725977940952, -9.635036432499092)
  expect_lt(rel(dDEGPD1(y, s, xi, k, log = TRUE), lpmf), 1e-10)
  expect_lt(rel(pDEGPD1(y, s, xi, k, log.p = TRUE), lcdf), 1e-12)
  expect_lt(rel(pDEGPD1(y, s, xi, k, log.p = TRUE, lower.tail = FALSE), lsf), 1e-12)
  ## self-consistent quantile round trips at the cell jumps
  expect_equal(qDEGPD1(pDEGPD1(y[3:5], s, xi, k, log.p = TRUE), s, xi, k, log.p = TRUE), y[3:5])
  expect_equal(qDEGPD1(pDEGPD1(y[3:5], s, xi, k, log.p = TRUE, lower.tail = FALSE), s, xi, k,
                       log.p = TRUE, lower.tail = FALSE), y[3:5])
  ## native identity-link objective; the reference uses the double exp(eta) it evaluates
  nll <- c(19011825929596628, 1336316496738978.8, 72.28945152430569, 9.411228575825179, 20.592806143386046)
  got <- sapply(y, function(yy) nat0(egpd:::degpd1id0, 3, yy, c(log(s), xi, log(k)), Inf))
  expect_lt(rel(got, nll), 1e-10)
  ## ridge diagnostic: the law equals its discretised Frechet limit on these counts
  rd <- egpd:::.degpd_ridge_diagnostic(y[3:5], s, xi, k)
  expect_true(rd$on_ridge)
  expect_lt(rd$max_logdiff, 1e-8)
  expect_equal(rd$tau[1], s * k^xi / xi, tolerance = 1e-12)
  expect_false(egpd:::.degpd_ridge_diagnostic(c(0, 3, 10), 5, 0.3, 1)$on_ridge)
})

test_that("continuous EGPD native objective is accurate next to the xi < 0 endpoint", {
  ## 1 + xi*y/sigma was formed by rounding: a gap of 1e-12 was ~1e-4 off (relative),
  ## and the NLL by up to 2e-5 (relative). sigma = 1 is exact under exp(log(.)).
  y <- c((1 - 1e-12) / 0.999, (1 - 1e-6) / 0.999, (1 - 1e-12) / 1.5)
  xi <- c(-0.999, -0.999, -1.5); k <- c(1, 1e20, 3)
  ld  <- c(-0.027658791296190519, -98626633260080.062, 10.308978519273641)
  ld4 <- c(0.37780631681197385, 0.39163576820944052, 9.6158313587126596)
  m1 <- sapply(1:3, function(i) nat0(egpd:::egpd1d0, 3, y[i], c(0, xi[i], log(k[i]))))
  m3 <- sapply(1:3, function(i) nat0(egpd:::egpd3d0, 3, y[i], c(0, xi[i], log(2))))
  expect_lt(rel(-m1, ld), 1e-12)
  expect_lt(rel(-m3, ld4), 1e-12)
  expect_lt(rel(degpd_density(y, sigma = 1, xi = xi, kappa = k, log = TRUE), ld), 1e-12)
  ## first derivatives stay finite and consistent with the objective
  g <- nat0(egpd:::egpd1d12, 3, y[1], c(0, xi[1], 0))
  h <- 1e-7
  f <- function(e) nat0(egpd:::egpd1d0, 3, y[1], e)
  fd <- (f(c(0, xi[1], h)) - f(c(0, xi[1], -h))) / (2 * h)
  expect_true(all(is.finite(g)))
  expect_equal(g[3], fd, tolerance = 1e-6)
})

test_that("DEGPD mixture (model 2) carrier derivatives are accurate far in the tail", {
  ## log S(y) ~ -1e12: adding it to each component before the log-sum-exp lost
  ## ~|log S| eps in the weights (carrier-parameter scores off by up to 2e-2).
  eta <- c(log(1e-12), log(1e-15), log(1e-6), log(9e-6), qlogis(0.3))
  g3 <- c(-499999999999999.44, -193147180559945.12, -0.13698630136986314, -0.86301369863013688, 0.25890410958904109)
  g7 <- c(-999900009998998.88, -8210540356977506, -0.13698630136986314, -0.86301369863013688, 0.25890410958904109)
  hc <- c(-0.11822105460686817, 0.11822105460686817, -0.11822105460686817, -0.035466316382060457, 0.035466316382060457, 0.1705929817977106)
  o3 <- nat0(egpd:::degpd2d12, 5, 1e3, eta, Inf)
  o7 <- nat0(egpd:::degpd2d12, 5, 1e7, eta, Inf)
  expect_lt(max(abs(o3[3:5] - g3[3:5]) / abs(g3[3:5])), 1e-12)
  expect_lt(max(abs(o7[3:5] - g7[3:5]) / abs(g7[3:5])), 1e-12)
  expect_lt(rel(o3[1:2], g3[1:2]), 1e-12)
  H <- matrix(0, 5, 5); cc <- 5
  for (i in 1:5) for (j in i:5) { cc <- cc + 1; H[i, j] <- H[j, i] <- o3[cc] }
  hb <- H[3:5, 3:5]
  expect_lt(max(abs(hb[upper.tri(hb, diag = TRUE)] - hc)), 1e-12)
})

test_that("all six carriers are accurate at shapes within 1e-9 of zero", {
  xs <- c(-1e-12, 0, 1e-15, 1e-9)
  ref <- list(
    `1` = list(c(-9.7655590161683872, -9.7655590161244987, -9.7655590161244561, -9.7655589722368958),
               c(-10.306861170385817, -10.306861170325318, -10.306861170325258, -10.306861109825824)),
    `2` = list(c(-10.16674959358747, -10.166749593543582, -10.166749593543537, -10.166749549654337),
               c(-10.708074447277196, -10.708074447216696, -10.708074447216635, -10.708074386716696)),
    `3` = list(c(-10.111994733124956, -10.111994733081067, -10.111994733081023, -10.111994689191823),
               c(-10.653319586928486, -10.653319586867987, -10.653319586867925, -10.653319526367987)),
    `4` = list(c(-10.053210038355592, -10.053210038311702, -10.05321003831166, -10.053209994422458),
               c(-10.594534892045317, -10.594534891984818, -10.594534891984758, -10.594534831484818)),
    `5` = list(c(-10.053210038355592, -10.053210038311702, -10.05321003831166, -10.053209994422458),
               c(-10.594534892045317, -10.594534891984818, -10.594534891984758, -10.594534831484818)),
    `6` = list(c(-9.0477987437396727, -9.0477987436957896, -9.0477987436957452, -9.047798699812386),
               c(-9.5890427634907116, -9.5890427634302124, -9.589042763430152, -9.5890427029320122)))
  for (t in 1:6) {
    a <- list(kappa = if (t != 4) 2 else NA, delta = if (t == 6) 5 else if (t %in% 4:5) 2 else NA,
              prob = if (t == 6) 0.3 else NA)
    d <- do.call(ddiscegpd, c(list(x = 10, sigma = 1, xi = xs, type = t, log = TRUE), a))
    s <- do.call(pdiscegpd, c(list(q = 10, sigma = 1, xi = xs, type = t, log.p = TRUE,
                                   lower.tail = FALSE), a))
    expect_lt(rel(d, ref[[t]][[1]]), 1e-13)
    expect_lt(rel(s, ref[[t]][[2]]), 1e-13)
  }
  ## native objectives through xi = 0 (identity link), carriers 1 and 4 (models 1, 3)
  m1 <- sapply(xs, function(x) nat0(egpd:::degpd1id0, 3, 10, c(0, x, log(2)), Inf))
  m3 <- sapply(xs, function(x) nat0(egpd:::degpd3d0, 3, 10, c(0, x, log(2)), Inf, TRUE))
  expect_lt(rel(-m1, ref[["1"]][[1]]), 1e-13)
  expect_lt(rel(-m3, ref[["4"]][[1]]), 1e-13)
})

test_that("zero-inflated DEGPD keeps the inflation mass when P(0) underflows", {
  ## kappa = 1e20 gives log P(0) ~ -5e19; the zero row is then -log(pi), not the
  ## 1e20 rejection value, and only the logit of pi has nonzero derivatives.
  X <- replicate(4, matrix(0, 1, 1), simplify = FALSE)
  e <- list(0, log(0.3), log(1e20), qlogis(0.7))
  v <- do.call(egpd:::zidegpd1d0, c(list(list(0, 0, 0, 0)), X, list(0, 0L, 0L, e)))
  expect_equal(v, -log(0.7), tolerance = 1e-14)
  o <- do.call(egpd:::zidegpd1d12, c(list(list(0, 0, 0, 0)), X, list(0, 0L, 0L, e)))
  expect_equal(o[1:4], c(0, 0, 0, -0.3), tolerance = 1e-14)
  expect_equal(o[14], 0.21, tolerance = 1e-14)
  expect_equal(sum(abs(o[5:13])), 0)
  ## a positive count at the same parameters is still out of reach
  expect_equal(do.call(egpd:::zidegpd1d0, c(list(list(0, 0, 0, 0)), X, list(1, 0L, 0L, e))), 1e20)
})
