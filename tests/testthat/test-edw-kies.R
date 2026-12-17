## Exponentiated discrete Weibull (EDW), its discrete Weibull restriction ("dweibull") and
## the discretised exponentiated Kies law with a known endpoint ("kies").
##
## For s, b, alpha > 0 and endpoint M (Inf for EDW) the latent CDF is
##   F(z) = [1 - exp(-{z / (s (1 - z/M))}^b)]^(alpha/b),   0 < z < M,
## and a count y has mass F(y + 1) - F(y). Every value below is checked against an
## INDEPENDENT reference: the mpmath generator data-raw/edw_kies_reference.py (direct
## arbitrary-precision CDF or survival differences of the binary inputs, and 150-digit
## numerical derivatives of them), or closed forms of the special cases.

fx <- function(f) test_path("fixtures", f)

## -------------------------------------------------- the spec's starter tests (section 9.5)

test_that("EDW nests the geometric law and retains extreme log masses", {
  y <- 0:50
  p <- -expm1(-1/2)
  expect_equal(dedw(y, 2, 1, 1, log = TRUE), dgeom(y, p, log = TRUE), tolerance = 1e-11)
  expect_equal(pedw(y, 2, 1, 1, lower.tail = FALSE, log.p = TRUE), -(y + 1)/2,
               tolerance = 1e-11)
  expect_equal(dedw(40, 1, 2, 2, log = TRUE), -1600, tolerance = 1e-12)
  lf <- dedw(0, 0.05, 2, 3, log = TRUE)
  expect_true(is.finite(lf) && lf < 0)
  expect_lt(abs(lf / (-2.872754395071009e-174) - 1), 1e-10)
})

test_that("Kies cells respect the latent endpoint", {
  for (M in c(0.8, 1, 1.2, 9.75, 10, 10.0001)) {
    N <- ceiling(M) - 1
    mass <- dkies(0:N, 6, 1.5, 0.9, endpoint = M)
    expect_lt(abs(sum(mass) - 1), 1e-12)
    expect_equal(qkies(1, 6, 1.5, 0.9, endpoint = M), N)
    expect_equal(dkies(N + 1, 6, 1.5, 0.9, M, log = TRUE), -Inf)
    expect_equal(dkies(N, 6, 1.5, 0.9, M, log = TRUE),
                 pkies(N - 1, 6, 1.5, 0.9, M, lower.tail = FALSE, log.p = TRUE),
                 tolerance = 1e-10)
  }
  expect_equal(dkies(9, 6, 1.5, 0.9, 10, log = TRUE), -58.60557581687724, tolerance = 1e-11)
})

test_that("the EDW limit and upper-tail quantiles are consistent", {
  y <- 0:20
  expect_equal(dkies(y, 5, 2, 1, Inf, log = TRUE), dedw(y, 5, 2, 1, log = TRUE))
  lp <- c(-0.1, -3, -20, -1000)
  z <- qedw(lp, 5, 2, 1, lower.tail = FALSE, log.p = TRUE)
  ltail <- function(q) pedw(q, 5, 2, 1, lower.tail = FALSE, log.p = TRUE)
  expect_true(all(ltail(z) <= lp & ltail(z - 1) > lp))
})

## ------------------------------------------------------------ Appendix A reference values

test_that("Appendix A: all 17 reference log masses", {
  ## Regenerated with data-raw/edw_kies_reference.py ("appendix") at 1000 and 1600 digits.
  ## Row 3 is the value for the binary input s = 0.05 (the decimal-input value in the
  ## spec, -2.872754395071009e-174, differs from it by 4e-14 relative).
  A <- read.table(header = TRUE, text = "
     y   s     b    a    M        lp
     0   2     1    1    Inf      -0.93275212956718857
     3   2     1    1    Inf      -2.4327521295671886
     0   0.05  2    3    Inf      -2.8727543950711361e-174
     1   0.05  2    3    Inf      -399.59453489189179
     4   3.2   0.7  2.1  Inf      -2.4532451745696101
     10  10    50   1    Inf      -4.696019314248506
     11  10    50   1    Inf      -121.30287588512346
     40  1     2    2    Inf      -1600.0
     0   1e8   7    3    Inf      -55.262042231857096
     0   4     2    1.2  1        0.0
     3   6     1.5  0.9  10       -1.7235568973891199
     8   6     1.5  0.9  10       -17.724084933553702
     9   6     1.5  0.9  10       -58.605575816877244
     10  6     1.5  0.9  10       -Inf
     9   6     1.5  0.9  9.75     -86.620494070462497
     9   6     1.5  0.9  10.0001  -58.597733986232062
     7   10    2    2    8        -31.36")
  expect_equal(nrow(A), 17L)
  got <- with(A, ifelse(is.infinite(M), dedw(y, s, b, a, log = TRUE),
                        dkies(y, s, b, a, endpoint = M, log = TRUE)))
  ## the EDW rows also through dkies(endpoint = Inf), the documented EDW limit
  expect_identical(with(A[is.infinite(A$M), ], dkies(y, s, b, a, Inf, log = TRUE)),
                   got[is.infinite(A$M)])
  fin <- is.finite(A$lp) & A$lp != 0
  ## relative error, so that a tiny log mass (row 3) is not accepted as zero
  expect_true(all(abs(got[fin] / A$lp[fin] - 1) < 1e-11),
              info = paste(format(abs(got[fin] / A$lp[fin] - 1), digits = 3), collapse = " "))
  expect_identical(got[A$lp == 0], 0)
  expect_identical(got[A$lp == -Inf], -Inf)
})

test_that("a seeded stress grid of 300 EDW and Kies cells matches 80-digit references", {
  ## data-raw/edw_kies_reference.py ("stress"): random.Random(712), y in 0..100, endpoints
  ## None, y + 0.5, y + 1, y + 1.001 and y + 0.25 + U(0, 250), log10 s in [-1, 2.5],
  ## log10 b in [-0.55, 1.25], log10 alpha in [-1.5, 1.5]; log masses down to -4e68.
  S <- utils::read.csv(fx("edw_kies_stress.csv"))
  expect_equal(nrow(S), 300L)
  got <- dkies(S$y, S$s, S$b, S$alpha, endpoint = S$M, log = TRUE)
  err <- abs(got - S$lp) / pmax(1, abs(S$lp))
  expect_true(all(is.finite(got)))
  expect_lt(max(err), 1e-9)
  nz <- S$lp != 0
  expect_lt(max(abs(got[nz] / S$lp[nz] - 1)), 1e-9)
  ## the same cells through the upper and lower log tails: log p is within rounding of
  ## log(S(y) - S(y + 1)) where both are resolved
  k <- which(is.infinite(S$M) & S$lp > -600)
  lS0 <- pedw(S$y[k] - 1, S$s[k], S$b[k], S$alpha[k], lower.tail = FALSE, log.p = TRUE)
  lS1 <- pedw(S$y[k], S$s[k], S$b[k], S$alpha[k], lower.tail = FALSE, log.p = TRUE)
  ok <- lS1 < lS0 - 1e-3
  expect_equal((lS0 + log(-expm1(lS1 - lS0)))[ok], S$lp[k][ok], tolerance = 1e-9)
})

## ---------------------------------------------------------------------- special cases

test_that("alpha = b gives the discrete Weibull, and b = alpha = 1 the geometric", {
  for (s in c(0.3, 2, 17)) for (b in c(0.4, 1, 2.5, 9)) {
    y <- 0:40
    ## log(e^-(y/s)^b - e^-((y+1)/s)^b), differenced stably
    ref <- -(y/s)^b + log(-expm1(-(((y + 1)/s)^b - (y/s)^b)))
    got <- dedw(y, s, b, b, log = TRUE)
    fin <- is.finite(ref)
    expect_equal(got[fin], ref[fin], tolerance = 1e-12)
    expect_equal(pedw(y, s, b, b, lower.tail = FALSE, log.p = TRUE), -((y + 1)/s)^b,
                 tolerance = 1e-12)
  }
  for (s in c(0.2, 2, 50)) {
    pr <- -expm1(-1/s)
    y <- 0:60
    expect_equal(pedw(y, s, 1, 1), pgeom(y, pr), tolerance = 1e-13)
    expect_equal(pedw(y, s, 1, 1, log.p = TRUE), pgeom(y, pr, log.p = TRUE), tolerance = 1e-12)
    u <- c(1e-6, 0.013, 0.3, 0.77, 0.9999)
    expect_equal(qedw(u, s, 1, 1), qgeom(u, pr))
  }
})

test_that("b = 1 is DEGPD model 1 with xi = 0, sigma = s and kappa = alpha", {
  for (s in c(0.5, 3, 40)) for (a in c(0.3, 1, 4.5)) {
    y <- 0:80
    ref <- ddiscegpd(y, kappa = a, sigma = s, xi = 0, type = 1, log = TRUE)
    expect_equal(dedw(y, s, 1, a, log = TRUE), ref, tolerance = 1e-10)
    expect_equal(pedw(y, s, 1, a, lower.tail = FALSE),
                 pdiscegpd(y, kappa = a, sigma = s, xi = 0, type = 1, lower.tail = FALSE),
                 tolerance = 1e-10)
    u <- c(0.05, 0.5, 0.95, 0.999)
    expect_equal(qedw(u, s, 1, a), qdiscegpd(u, kappa = a, sigma = s, xi = 0, type = 1))
    ## log-likelihoods of a sample
    x <- c(0, 0, 1, 3, 7, 12)
    expect_equal(sum(dedw(x, s, 1, a, log = TRUE)),
                 sum(ddiscegpd(x, kappa = a, sigma = s, xi = 0, type = 1, log = TRUE)),
                 tolerance = 1e-10)
  }
})

test_that("near-bounded EDW: S(10) is exact and the cells tend to the uniform law", {
  dev <- numeric(0)
  for (b in c(5, 10, 20, 50, 100, 500)) {
    ## P(Y >= 10) = 1 - (1 - e^-1)^(1/b) for s = 10, alpha = 1
    expect_equal(pedw(9, 10, b, 1, lower.tail = FALSE),
                 -expm1(log1p(-exp(-1)) / b), tolerance = 1e-13)
    p <- dedw(0:9, 10, b, 1)
    dev <- c(dev, max(abs(p - 0.1)))
  }
  expect_true(all(diff(dev) < 0))
  expect_lt(dev[length(dev)], 2e-3)
})

test_that("noninteger large-b limit: differences of min((z/s)^alpha, 1)", {
  for (a in c(0.4, 2)) {
    lim <- function(z) pmin((z / 7.3)^a, 1)
    ref <- lim(1:9) - lim(0:8)
    ## the approach is faster than exponential in b: rounding level by b = 1000
    err <- vapply(c(10, 1e2, 1e3, 1e4), function(b) max(abs(dedw(0:8, 7.3, b, a) - ref)), 0)
    expect_true(err[1] > err[2] && err[2] > err[3])
    expect_lt(max(err[3:4]), 1e-14)
    ## the partial final cell, y = 7: (7/7.3)^a to 1
    expect_equal(dedw(7, 7.3, 1e6, a), 1 - (7/7.3)^a, tolerance = 1e-4)
  }
})

## ------------------------------------------------------------------- Kies endpoints

test_that("Kies sums to one with no mass beyond N = ceiling(M) - 1, including adjacent doubles", {
  Ms <- c(1, 1.1, 2, 5, 5.3, 9.75, 10, 101)
  Ms <- c(Ms, 10 * (1 + 2^-52), 10 * (1 - 2^-53), 5 * (1 + 2^-52), 2 * (1 - 2^-53))
  for (M in Ms) for (pars in list(c(6, 1.5, 0.9), c(0.7, 3, 2), c(40, 0.6, 0.3))) {
    N <- ceiling(M) - 1
    lp <- dkies(0:(N + 3), pars[1], pars[2], pars[3], endpoint = M, log = TRUE)
    expect_identical(lp[(N + 2):(N + 4)], rep(-Inf, 3))
    expect_true(all(lp[1:(N + 1)] > -Inf))
    ## the last count's log mass is that of P(Y >= N) = S(N)
    expect_equal(lp[N + 1], pkies(N - 1, pars[1], pars[2], pars[3], M, lower.tail = FALSE,
                                  log.p = TRUE), tolerance = 1e-12)
    m <- exp(lp[1:(N + 1)])
    expect_lt(abs(sum(sort(m)) - 1), 1e-12)
    expect_identical(pkies(N, pars[1], pars[2], pars[3], M), 1)
    expect_identical(pkies(N, pars[1], pars[2], pars[3], M, lower.tail = FALSE), 0)
    expect_identical(qkies(1, pars[1], pars[2], pars[3], M), N)
  }
  ## one double above 10: count 10 is possible but its mass underflows; its log mass is
  ## finite, astronomically negative, and equals log S(10)
  M <- 10 * (1 + 2^-52)
  l10 <- dkies(10, 6, 1.5, 0.9, M, log = TRUE)
  expect_true(is.finite(l10) && l10 < -1e20)
  expect_identical(dkies(10, 6, 1.5, 0.9, M), 0)
  ## M <= 1: the count is always zero
  for (M in c(0.3, 1)) {
    expect_identical(dkies(0:2, 6, 1.5, 0.9, M), c(1, 0, 0))
    expect_identical(rkies(5, 6, 1.5, 0.9, M), rep(0, 5))
  }
})

test_that("the Kies baseline (alpha = b) matches the unit Kies CDF", {
  for (M in c(5.3, 10, 40)) for (b in c(0.7, 1.5, 3)) for (lam in c(0.2, 2)) {
    s <- M / lam^(1/b)
    y <- 0:(ceiling(M) - 1)
    u <- function(z) pmin(z / M, 1)
    ## unit Kies G(x) = 1 - exp(-lam (x/(1-x))^b); log of exp(-A_l) - exp(-A_r)
    A <- function(z) ifelse(z >= M, Inf, lam * (u(z) / (1 - u(z)))^b)
    ref <- -A(y) + log(-expm1(-(A(y + 1) - A(y))))
    expect_equal(dkies(y, s, b, b, M, log = TRUE), ref, tolerance = 1e-11)
  }
})

test_that("Kies tends to EDW from above as the endpoint grows", {
  z <- c(1, 3, 6, 12)
  Fk <- sapply(c(1e2, 1e4, 1e8, Inf), function(M) pkies(z - 1, 5, 2, 1.3, M))
  expect_true(all(t(apply(Fk, 1, diff)) <= 0))
  expect_identical(Fk[, 4], pedw(z - 1, 5, 2, 1.3))
  expect_equal(Fk[, 3], Fk[, 4], tolerance = 1e-6)
})

## ------------------------------------------------------------------ CDFs and quantiles

test_that("the CDF uses one-count conventions, and its two log tails are complements", {
  s <- 3; b <- 1.7; a <- 0.8
  for (y in c(0, 2, 7)) {
    expect_equal(pedw(y, s, b, a), sum(dedw(0:y, s, b, a)), tolerance = 1e-13)
    ## P(Y >= y) = S(y) is pedw(y - 1, lower.tail = FALSE)
    expect_equal(pedw(y - 1, s, b, a, lower.tail = FALSE), 1 - sum(dedw(0:y, s, b, a)) +
                   dedw(y, s, b, a), tolerance = 1e-13)
  }
  expect_identical(pedw(-1, s, b, a), 0)
  expect_identical(pedw(-0.5, s, b, a), 0)
  expect_identical(pedw(Inf, s, b, a), 1)
  expect_identical(pedw(-Inf, s, b, a, lower.tail = FALSE), 1)
  expect_identical(pedw(2.7, s, b, a), pedw(2, s, b, a))
  ## log F and log S add to one, from both tails, including tiny and near-unit tails
  q <- c(0:30, 60, 200)
  for (pp in list(c(3, 1.7, 0.8), c(0.05, 2, 3), c(1e4, 0.5, 6), c(1, 2, 2))) {
    lF <- pedw(q, pp[1], pp[2], pp[3], log.p = TRUE)
    lS <- pedw(q, pp[1], pp[2], pp[3], lower.tail = FALSE, log.p = TRUE)
    m <- pmax(lF, lS)
    expect_lt(max(abs(m + log1p(exp(pmin(lF, lS) - m)))), 4e-16)
  }
  ## a tiny upper tail is recovered directly, not as 1 - F
  expect_equal(pedw(39, 1, 2, 2, lower.tail = FALSE, log.p = TRUE), -1600, tolerance = 1e-14)
  expect_identical(pkies(9, 6, 1.5, 0.9, 10, lower.tail = FALSE, log.p = TRUE), -Inf)
  expect_equal(pkies(8, 6, 1.5, 0.9, 10, lower.tail = FALSE, log.p = TRUE),
               dkies(9, 6, 1.5, 0.9, 10, log = TRUE), tolerance = 1e-12)
})

test_that("quantiles invert the reported CDF at ties and adjacent probabilities", {
  ## b = alpha = 1, s = 1/log 2: F(1) = 1/2 in real arithmetic. For the binary input
  ## s = 1/log(2) its exact value is 0.500000000000000004889 (mpmath, 60 digits), which
  ## rounds to 0.5: so 0.5 and the double below it give 0, the double above it 1.
  s <- 1/log(2)
  F1 <- pedw(0, s, 1, 1)
  expect_identical(F1, 0.5)
  expect_identical(qedw(c(0.5 * (1 - 2^-53), 0.5, 0.5 * (1 + 2^-52)), s, 1, 1), c(0, 0, 1))
  ## stored CDF outputs return their own count, on every scale and in both tails
  for (pp in list(c(3, 1.7, 0.8), c(0.6, 4, 9), c(25, 0.5, 0.4))) {
    k <- as.numeric(0:40)
    Fk <- pedw(k, pp[1], pp[2], pp[3])
    ok <- Fk < 1 & c(TRUE, diff(Fk) > 0)
    expect_identical(qedw(Fk[ok], pp[1], pp[2], pp[3]), k[ok])
    lF <- pedw(k, pp[1], pp[2], pp[3], log.p = TRUE)
    ok <- lF < 0 & c(TRUE, diff(lF) > 0)
    expect_identical(qedw(lF[ok], pp[1], pp[2], pp[3], log.p = TRUE), k[ok])
    lS <- pedw(k, pp[1], pp[2], pp[3], lower.tail = FALSE, log.p = TRUE)
    ok <- lS > -Inf & c(TRUE, diff(lS) < 0)
    expect_identical(qedw(lS[ok], pp[1], pp[2], pp[3], lower.tail = FALSE, log.p = TRUE), k[ok])
    ## the adjacent doubles bracket the jump
    up <- Fk[Fk < 0.999 & Fk > 1e-3] * (1 + 2^-52)
    expect_true(all(pedw(qedw(up, pp[1], pp[2], pp[3]) - 1, pp[1], pp[2], pp[3]) < up))
  }
  ## endpoints: 0 and the largest support point (Inf for EDW); reversed for upper tails
  expect_identical(qedw(c(0, 1), 3, 2, 1), c(0, Inf))
  expect_identical(qedw(c(0, 1), 3, 2, 1, lower.tail = FALSE), c(Inf, 0))
  expect_identical(qedw(c(-Inf, 0), 3, 2, 1, log.p = TRUE), c(0, Inf))
  expect_identical(qkies(c(0, 1), 3, 2, 1, 9.75), c(0, 9))
  expect_identical(qkies(c(0, 1), 3, 2, 1, 9.75, lower.tail = FALSE), c(9, 0))
  ## extreme upper tail on the log scale
  lp <- c(-50, -1e3, -1e5)
  z <- qedw(lp, 2, 3, 1.5, lower.tail = FALSE, log.p = TRUE)
  expect_true(all(pedw(z, 2, 3, 1.5, lower.tail = FALSE, log.p = TRUE) <= lp &
                    pedw(z - 1, 2, 3, 1.5, lower.tail = FALSE, log.p = TRUE) > lp))
  zk <- qkies(lp, 30, 2, 1.5, 21.5, lower.tail = FALSE, log.p = TRUE)
  expect_true(all(zk <= 21))
  expect_true(all(pkies(zk, 30, 2, 1.5, 21.5, lower.tail = FALSE, log.p = TRUE) <= lp &
                    pkies(zk - 1, 30, 2, 1.5, 21.5, lower.tail = FALSE, log.p = TRUE) > lp))
})

test_that("simulation matches the probabilities", {
  set.seed(4)
  n <- 4e4
  for (pp in list(c(4, 1.6, 0.7, Inf), c(6, 1.5, 0.9, 9.75), c(2, 0.6, 3, Inf))) {
    x <- if (is.infinite(pp[4])) redw(n, pp[1], pp[2], pp[3]) else
      rkies(n, pp[1], pp[2], pp[3], pp[4])
    k <- 0:15
    e <- n * dkies(k, pp[1], pp[2], pp[3], pp[4])
    o <- tabulate(x + 1, nbins = 16)
    big <- e > 20
    ## simultaneous 5-sigma envelope
    expect_true(all(abs(o[big] - e[big]) < 5 * sqrt(e[big])))
    if (is.finite(pp[4])) expect_true(all(x <= ceiling(pp[4]) - 1))
  }
})

test_that("input conventions follow the package's count distributions", {
  expect_identical(dedw(numeric(0), 1, 1, 1), numeric(0))
  expect_identical(pedw(numeric(0), 1, 1, 1), numeric(0))
  expect_identical(qedw(numeric(0), 1, 1, 1), numeric(0))
  expect_identical(redw(0, 1, 1, 1), numeric(0))
  expect_identical(dkies(1:3, 2, 1, 1, endpoint = 5), dkies(1:3, c(2, 2, 2), 1, 1, 5))
  expect_identical(dedw(c(NA, 1), 2, 1, 1), c(NA, dedw(1, 2, 1, 1)))
  expect_identical(dedw(1, NA, 1, 1), NA_real_)
  expect_warning(v <- dedw(1, -1, 1, 1), "NaN")
  expect_identical(v, NaN)
  expect_warning(v <- dedw(1, 1, 0, 1), "NaN")
  expect_identical(v, NaN)
  expect_warning(v <- dedw(1.5, 2, 1, 1), "non-integer")
  expect_identical(v, 0)
  expect_identical(dedw(c(-1, Inf), 2, 1, 1), c(0, 0))
  expect_identical(dedw(-1, 2, 1, 1, log = TRUE), -Inf)
  expect_warning(v <- qedw(c(-0.1, 1.1), 2, 1, 1), "NaN")
  expect_identical(v, c(NaN, NaN))
  expect_warning(v <- qedw(0.1, 2, 1, 1, log.p = TRUE), "NaN")
  expect_identical(v, NaN)
  for (M in list(0, -1, NaN)) {
    expect_warning(v <- dkies(0, 2, 1, 1, endpoint = M), "NaN")
    expect_identical(v, NaN)
  }
  expect_identical(dkies(0, 2, 1, 1, endpoint = NA), NA_real_)
  expect_identical(rkies(3, 2, 1, 1, endpoint = 0.5), rep(0, 3))
  expect_error(dkies(0, 2, 1, 1), "endpoint")
})

## ------------------------------------------------------------------------ derivatives

## derivative columns of the native cell kernel (value, then the 34 derivatives in the
## graded lexicographic order of tests/testthat/fixtures/edw_kies_derivs.csv)
cell <- function(y, s, b, a, M, deriv = 4L)
  egpd:::edw_cell_cpp(y, log(s), log(b), log(a), M, deriv)

test_that("the native kernel's derivatives through fourth order match 150-digit references", {
  D <- utils::read.csv(fx("edw_kies_derivs.csv"))
  got <- cell(D$y, D$s, D$b, D$alpha, D$M, 4L)
  ref <- as.matrix(D[, -(1:5)])
  expect_identical(dim(got), dim(ref))
  ord <- c(0, rep(1, 3), rep(2, 6), rep(3, 10), rep(4, 15))
  for (o in 0:4) {
    j <- which(ord == o)
    err <- abs(got[, j] - ref[, j]) / pmax(1, abs(ref[, j]))
    expect_lt(max(err), 1e-9, label = sprintf("order %d max scaled error", o))
  }
  ## the Jet (gradient and Hessian) path of the likelihood agrees with the Taylor path
  g2 <- cell(D$y, D$s, D$b, D$alpha, D$M, 2L)
  expect_equal(g2, got[, 1:10], tolerance = 1e-13)
  expect_identical(cell(D$y, D$s, D$b, D$alpha, D$M, 0L)[, 1], got[, 1])
})

test_that("cell derivatives match finite differences of the cell log mass, by direction", {
  set.seed(2)
  cases <- rbind(c(3, 2.5, 1.7, 0.8, Inf), c(0, 1.3, 0.6, 2.2, Inf), c(17, 4, 2.5, 1.3, Inf),
                 c(5, 6, 1.5, 0.9, 7.4), c(6, 6, 1.5, 0.9, 7.4), c(2, 9, 0.8, 0.5, 30))
  for (i in seq_len(nrow(cases))) {
    cc <- cases[i, ]
    e0 <- log(cc[2:4])
    f <- function(e) dkies(cc[1], exp(e[1]), exp(e[2]), exp(e[3]), cc[5], log = TRUE)
    d <- cell(cc[1], cc[2], cc[3], cc[4], cc[5], 4L)
    for (r in 1:3) {
      v <- rnorm(3)
      ## directional derivatives of order 1..4 from the packed columns
      idx <- egpd:::.edw_monomials()
      dir <- vapply(1:4, function(o) {
        k <- which(rowSums(idx) == o)
        sum(d[1, 1 + k] * apply(idx[k, , drop = FALSE], 1, function(m)
          factorial(o) / prod(factorial(m)) * prod(v^m)))
      }, 0)
      ## fourth-order accurate central differences on 7 points
      h <- 2e-3
      g <- vapply(-3:3, function(j) f(e0 + j * h * v), 0)
      fd1 <- (-g[6] + 8 * g[5] - 8 * g[3] + g[2]) / (12 * h)
      fd2 <- (-g[6] + 16 * g[5] - 30 * g[4] + 16 * g[3] - g[2]) / (12 * h^2)
      fd3 <- (-g[7] + 8 * g[6] - 13 * g[5] + 13 * g[3] - 8 * g[2] + g[1]) / (8 * h^3)
      fd4 <- (-g[7] + 12 * g[6] - 39 * g[5] + 56 * g[4] - 39 * g[3] + 12 * g[2] - g[1]) / (6 * h^4)
      sc <- pmax(1, abs(dir))
      expect_lt(abs(dir[1] - fd1) / sc[1], 1e-6)
      expect_lt(abs(dir[2] - fd2) / sc[2], 1e-5)
      expect_lt(abs(dir[3] - fd3) / sc[3], 1e-3)
      expect_lt(abs(dir[4] - fd4) / sc[4], 1e-2)
    }
  }
})

test_that("the top Kies cell is smooth as the endpoint crosses y + 1", {
  ## For M just above y + 1 the cell is interior (the interior identity), at or below it
  ## the top cell, log S(y). The right-edge survival and its derivatives vanish as M
  ## falls to y + 1, so the value and all 34 derivatives through fourth order differ from
  ## those of the top cell at M = y + 1 only by O(M - y - 1) from either side -- they tend
  ## to those of log S(y), not to zero.
  y <- 6
  top <- cell(y, 4, 1.4, 0.7, y + 1)
  for (eps in c(1e-3, 1e-6, 1e-10)) {
    above <- cell(y, 4, 1.4, 0.7, y + 1 + eps)
    below <- cell(y, 4, 1.4, 0.7, y + 1 - eps)
    expect_lt(max(abs(above - top) / pmax(1, abs(top))), 20 * eps)
    expect_lt(max(abs(below - top) / pmax(1, abs(top))), 20 * eps)
  }
  expect_true(any(top[, -1] != 0))
  ## at M = y the count is impossible: -Inf with zero derivatives (infeasible in a fit)
  imp <- cell(y, 4, 1.4, 0.7, y)
  expect_identical(imp[1, 1], -Inf)
  expect_true(all(imp[1, -1] == 0))
  ## a row with N = 0 and y = 0 contributes zero log likelihood and derivatives
  expect_true(all(cell(0, 4, 1.4, 0.7, 0.6) == 0))
})

test_that("score and information identities hold by enumeration", {
  idx <- egpd:::.edw_monomials()
  i2 <- which(rowSums(idx) == 2)
  for (pp in list(c(6, 1.5, 0.9, 9.75), c(3, 0.7, 1.4, 9.3), c(2.5, 1.7, 0.8, Inf),
                  c(1.5, 0.8, 2, Inf))) {
    K <- if (is.finite(pp[4])) ceiling(pp[4]) - 1 else 400
    d <- cell(0:K, pp[1], pp[2], pp[3], pp[4], 2L)
    p <- exp(d[, 1])
    sc <- d[, 2:4]
    expect_lt(max(abs(colSums(p * sc))), 1e-12)
    ## E[d2 log p] + E[s s'] = 0, the 6 packed entries
    pr <- rbind(c(1, 1), c(1, 2), c(1, 3), c(2, 2), c(2, 3), c(3, 3))
    info <- colSums(p * d[, 5:10]) + vapply(1:6, function(k) sum(p * sc[, pr[k, 1]] * sc[, pr[k, 2]]), 0)
    expect_lt(max(abs(info)), 1e-11)
  }
})

## --------------------------------------------------------------------------- fitting

edw_data <- function(n = 400, seed = 1) {
  set.seed(seed)
  x <- runif(n)
  data.frame(x = x, y = redw(n, scale = exp(log(6) + 0.5 * sin(2 * pi * x)), b = 2.2,
                             alpha = 1.3))
}

## direct maximum likelihood of an intercept-only law from several starts
direct_mle <- function(nll, starts) {
  nll0 <- nll
  nll <- function(p) suppressWarnings(nll0(p))   # trial points can leave the parameter space
  best <- NULL
  for (s0 in starts) {
    o <- optim(s0, nll, method = "BFGS", control = list(reltol = 1e-14, maxit = 1000))
    o <- optim(o$par, nll, method = "Nelder-Mead", control = list(reltol = 1e-15, maxit = 4000))
    if (is.null(best) || o$value < best$value) best <- o
  }
  best
}

test_that("intercept-only EDW, DW and Kies fits agree with direct likelihood optimisation", {
  d <- edw_data(300)
  y <- d$y
  st <- list(c(log(5), log(2), log(2)), c(log(3), 0, 0), c(log(8), log(4), log(1)))
  ## EDW
  nll <- function(p) -sum(dedw(y, exp(p[1]), exp(p[2]), exp(p[3]), log = TRUE))
  ref <- direct_mle(nll, st)
  f <- egpd(list(y ~ 1, ~ 1, ~ 1), d, family = "edw")
  expect_identical(as.vector(f$family), "edw")
  expect_lt(abs(as.numeric(logLik(f)) + ref$value), 1e-7 * (1 + ref$value))
  df <- distfit(y, family = "edw")
  expect_lt(abs(df$loglik + ref$value), 1e-7 * (1 + ref$value))
  expect_equal(unname(df$estimate), exp(ref$par), tolerance = 1e-3)
  ## the native objective is the sum of the public log masses at the same parameters
  b <- as.vector(f$coefficients)
  expect_equal(f$likfns$d0(b, f$likdata),
               -sum(dedw(y, exp(b[1]), exp(b[2]), exp(b[3]), log = TRUE)), tolerance = 1e-12)
  ## discrete Weibull: alpha = b on every row
  nll2 <- function(p) -sum(dedw(y, exp(p[1]), exp(p[2]), exp(p[2]), log = TRUE))
  ref2 <- direct_mle(nll2, lapply(st, `[`, 1:2))
  f2 <- egpd(list(y ~ 1, ~ 1), d, family = "dweibull")
  expect_lt(abs(as.numeric(logLik(f2)) + ref2$value), 1e-7 * (1 + ref2$value))
  df2 <- distfit(y, family = "dweibull")
  expect_lt(abs(df2$loglik + ref2$value), 1e-7 * (1 + ref2$value))
  expect_identical(names(df2$estimate), c("scale", "b"))
  ## Kies with a known common endpoint
  M <- max(y) + 3.5
  nll3 <- function(p) -sum(dkies(y, exp(p[1]), exp(p[2]), exp(p[3]), M, log = TRUE))
  ref3 <- direct_mle(nll3, st)
  f3 <- egpd(list(y ~ 1, ~ 1, ~ 1), d, family = "kies", kies.args = list(endpoint = M))
  expect_lt(abs(as.numeric(logLik(f3)) + ref3$value), 1e-7 * (1 + ref3$value))
  df3 <- distfit(y, family = "kies", fix.arg = list(endpoint = M))
  expect_lt(abs(df3$loglik + ref3$value), 1e-7 * (1 + ref3$value))
  expect_identical(df3$npar, 3L)
  expect_error(distfit(y, family = "kies"), "endpoint")
})

test_that("the fitting likelihoods' derivatives match differences of their objectives", {
  d <- edw_data(60, seed = 3)
  d$M <- d$y + 1 + rep(c(0, 0.4, 3, 12), length.out = nrow(d))
  d$o <- rnorm(nrow(d), 0, 0.1)
  cases <- list(
    list(fam = "edw", f = list(y ~ x + offset(o), ~ x, ~ 1), args = list()),
    list(fam = "dweibull", f = list(y ~ x, ~ x), args = list()),
    list(fam = "kies", f = list(y ~ x, ~ 1, ~ x), args = list(kies.args = list(endpoint = "M"))))
  for (cs in cases) {
    fit <- do.call(egpd, c(list(cs$f, d, family = cs$fam, restarts = FALSE), cs$args))
    ld <- fit$likdata
    fns <- fit$likfns
    b <- as.vector(fit$coefficients) + 0.05
    np <- length(ld$X)
    ## per-row predictor derivatives: perturb each predictor through its offset
    eta_fd <- function(fun, j, h) {
      up <- dn <- ld
      for (s in c(1, -1)) {
        tmp <- ld
        off <- tmp$offsets[[j]]
        if (!length(off)) off <- numeric(nrow(ld$y))
        tmp$offsets[[j]] <- off + s * h
        if (s == 1) up <- tmp else dn <- tmp
      }
      (fun(b, up) - fun(b, dn)) / (2 * h)
    }
    rowd0 <- function(bb, l) vapply(seq_len(nrow(l$y)), function(i) {
      li <- l
      li$y <- l$y[i, , drop = FALSE]
      li$X <- lapply(l$X, function(X) X[i, , drop = FALSE])
      li$offsets <- lapply(l$offsets, function(o) if (length(o)) o[i] else o)
      if (!is.null(l$endpoint) && length(l$endpoint) > 1) li$endpoint <- l$endpoint[i]
      fns$d0(bb, li)
    }, 0)
    g <- fns$d120(b, ld)
    d34 <- fns$d340(b, ld)
    ind <- egpd:::.indices(np)
    for (j in seq_len(np)) {
      expect_equal(g[, j], eta_fd(rowd0, j, 1e-5), tolerance = 1e-6)
      d2 <- eta_fd(function(bb, l) fns$d120(bb, l), j, 1e-5)
      d3 <- eta_fd(function(bb, l) fns$d340(bb, l), j, 1e-5)
      for (i in seq_len(np)) for (k in i:np) {
        expect_equal(g[, ind$i2[i, j]], d2[, i], tolerance = 1e-6)
        expect_equal(d34[, ind$i3[i, k, j]], d2[, ind$i2[i, k]], tolerance = 1e-5)
        for (l in k:np)
          expect_equal(d34[, ind$i4[i, k, l, j]], d3[, ind$i3[i, k, l]], tolerance = 1e-4)
      }
    }
  }
})

test_that("a smooth EDW fit selects smoothing parameters with analytic derivatives", {
  d <- edw_data(400, seed = 5)
  f <- list(y ~ s(x, k = 8), ~ 1, ~ 1)
  fit <- expect_no_warning(egpd(f, d, family = "edw", restarts = FALSE))
  expect_identical(fit$convergence, 0L)
  expect_false(is.null(fit$likfns$d340))
  fd <- egpd(f, d, family = "edw", restarts = FALSE, outer = "fd")
  expect_equal(fit$negREML, fd$negREML, tolerance = 1e-5)
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(fd)), tolerance = 1e-4)
  ## the response-scale parameters, with the derived kappa = alpha / b
  pr <- predict(fit, type = "response")
  expect_identical(names(pr), c("scale", "b", "alpha", "kappa"))
  expect_equal(pr$kappa, pr$alpha / pr$b)
  expect_equal(pr$b[1], 2.2, tolerance = 0.25)
  ## formula permutation binds the predictors by name
  g <- egpd(list(lalpha = ~ 1, lscale = y ~ s(x, k = 8), lb = ~ 1), d, family = "edw",
            restarts = FALSE)
  expect_equal(as.numeric(logLik(g)), as.numeric(logLik(fit)), tolerance = 1e-8)
  ## post-fit methods
  r <- rqresid(fit, seed = 1)
  expect_lt(abs(mean(r)), 0.15)
  expect_lt(abs(sd(r) - 1), 0.15)
  ci <- confint(fit)
  expect_true(all(ci[, 1] < ci[, 2]))
  q <- predict(fit, newdata = d[1:5, ], prob = c(0.5, 0.99))
  expect_equal(q[, 1], qedw(0.5, pr$scale[1:5], pr$b[1:5], pr$alpha[1:5]))
  sim <- simulate(fit, nsim = 20, seed = 1, newdata = d[1:5, ], probs = 0.9)
  expect_identical(dim(sim[[1]]), c(5L, 20L))
  expect_true(is.finite(AIC(fit)))
  tmp <- tempfile(fileext = ".rds")
  saveRDS(fit, tmp)
  expect_equal(predict(readRDS(tmp), newdata = d[1:5, ], type = "response"),
               predict(fit, newdata = d[1:5, ], type = "response"))
})

test_that("Kies with a known endpoint: scalar, column and max_count policies", {
  d <- edw_data(300, seed = 7)
  d$N <- d$y + sample(0:6, nrow(d), replace = TRUE)
  ## max_count column: M = N + 1 per row
  f1 <- egpd(list(y ~ x, ~ 1, ~ 1), d, family = "kies", kies.args = list(max_count = "N"),
             restarts = FALSE)
  d$M <- d$N + 1
  f2 <- egpd(list(y ~ x, ~ 1, ~ 1), d, family = "kies", kies.args = list(endpoint = "M"),
             restarts = FALSE)
  expect_equal(as.numeric(logLik(f1)), as.numeric(logLik(f2)), tolerance = 1e-10)
  b <- as.vector(f1$coefficients)
  pr <- predict(f1, type = "response")
  expect_identical(names(pr), c("scale", "b", "alpha", "kappa", "endpoint", "max_count"))
  expect_identical(pr$endpoint, d$N + 1)
  expect_identical(pr$max_count, d$N)
  expect_equal(as.numeric(logLik(f1)),
               sum(dkies(d$y, pr$scale, pr$b, pr$alpha, pr$endpoint, log = TRUE)),
               tolerance = 1e-10)
  ## prediction needs the capacity column; it is not recycled from the training rows
  nd <- d[1:4, ]
  nd$N <- c(0, 3, 10, 50)
  p2 <- predict(f1, newdata = nd, type = "response")
  expect_identical(p2$max_count, nd$N)
  expect_error(predict(f1, newdata = nd[, c("x", "y")], type = "response"), "N")
  q <- predict(f1, newdata = nd, prob = 0.999)
  expect_true(all(q[, 1] <= nd$N))
  expect_identical(q[1, 1], 0)
  sim <- simulate(f1, nsim = 10, newdata = nd, probs = 0.999, seed = 2)
  expect_true(all(sim[[1]] <= nd$N))
  ## a scalar endpoint is reused at prediction
  f3 <- egpd(list(y ~ x, ~ 1, ~ 1), d, family = "kies",
             kies.args = list(endpoint = max(d$y) + 2.5), restarts = FALSE)
  expect_identical(predict(f3, newdata = nd, type = "response")$endpoint,
                   rep(max(d$y) + 2.5, 4))
  ## an impossible observation is reported with its row, count and bound
  bad <- d
  bad$y[17] <- 5
  bad$N[17] <- 3
  expect_error(egpd(list(y ~ x, ~ 1, ~ 1), bad, family = "kies",
                    kies.args = list(max_count = "N")), "row 17")
  expect_error(egpd(list(y ~ x, ~ 1, ~ 1), d, family = "kies"), "endpoint")
  expect_error(egpd(list(y ~ x, ~ 1, ~ 1), d, family = "kies",
                    kies.args = list(endpoint = 5, max_count = 4)), "exactly one")
  r <- rqresid(f1, seed = 3)
  expect_true(all(is.finite(r)))
  expect_true(all(is.finite(confint(f1)[2:3, ])))
})

test_that("restarts reach the best of the section 7.3 starts", {
  d <- edw_data(300, seed = 9)
  f0 <- egpd(list(y ~ s(x, k = 6), ~ 1, ~ 1), d, family = "edw", restarts = FALSE)
  f1 <- egpd(list(y ~ s(x, k = 6), ~ 1, ~ 1), d, family = "edw")
  expect_identical(f1$convergence, 0L)
  expect_lte(f1$negREML, f0$negREML + 0.01)
})
