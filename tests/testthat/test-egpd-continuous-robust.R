## Robust continuous EGPD fitting (EGPD_ROBUST_BRIEF): an exact model 1 kernel, +Inf
## out of support, a lower shape bound egpd.args$xi.min, negative-shape and staged
## restarts, and a non-regular flag for fits that run into xi <= -1.
##
## Derivative references: independent 700-bit Rmpfr code. The model 1 NLL in the
## predictors (log sigma, xi, log kappa) is
##   NLL = log sigma + (1 + xi) A - log kappa - (kappa - 1) log(1 - exp(-A)),
##   A = log1p(xi y/sigma)/xi,
## differentiated by tensor central differences with step 2^-133 (about 1e-40), whose
## truncation (about 1e-80) and rounding (about 1e-50) errors are far below double
## precision. The scale is the double exp(log(sigma)) that the native code uses, so
## sigma = se * exp(ls - ls0) about the test point ls0 = log(sigma).

cr_ld <- function(y, n = 3L) {
  list(X = rep(list(matrix(1, length(y), 1)), n), y = cbind(y), idpars = seq_len(n),
       dupid = 0L, duplicate = 0L, offsets = rep(list(numeric()), n), censored = FALSE)
}
cr_relerr <- function(a, b) max(abs(a - b) / pmax(1, abs(b)))

## multi-indices of order d in the graded lexicographic order of the d12/d34 packing
## (11, 12, 13, 22, 23, 33; 111, 112, ..., 333; 1111, ...)
cr_multi <- function(d) {
  out <- list()
  for (a in d:0) for (b in (d - a):0) out[[length(out) + 1L]] <- c(a, b, d - a - b)
  out
}

## the NLL and its derivatives of orders 1-4 at (log sigma, xi, log kappa), 700 bits
cr_ref <- function(y, sigma, xi, kappa, prec = 700L) {
  ls0 <- log(sigma); se <- exp(ls0); lk0 <- log(kappa)
  off <- list(0, c(-1, 1), c(-1, 0, 1), c(-2, -1, 1, 2), c(-2, -1, 0, 1, 2))
  wt <- list(1, c(-1, 1) / 2, c(1, -2, 1), c(-1, 2, -2, 1) / 2, c(1, -4, 6, -4, 1))
  alphas <- c(list(c(0, 0, 0)), unlist(lapply(1:4, cr_multi), recursive = FALSE))
  ## every grid point the stencils need, evaluated once
  pts <- unique(do.call(rbind, lapply(alphas, function(a)
    as.matrix(expand.grid(off[[a[1] + 1]], off[[a[2] + 1]], off[[a[3] + 1]])))))
  key <- function(m) paste(m[, 1], m[, 2], m[, 3])
  h <- Rmpfr::mpfr(2, prec)^-133
  ls <- Rmpfr::mpfr(ls0, prec) + pts[, 1] * h
  x <- Rmpfr::mpfr(xi, prec) + pts[, 2] * h
  lk <- Rmpfr::mpfr(lk0, prec) + pts[, 3] * h
  sig <- Rmpfr::mpfr(se, prec) * exp(ls - Rmpfr::mpfr(ls0, prec))
  A <- log1p(x * Rmpfr::mpfr(y, prec) / sig) / x
  f <- log(sig) + (1 + x) * A - lk - (exp(lk) - 1) * log(-expm1(-A))
  names(f) <- NULL
  fk <- key(pts)
  deriv <- function(a) {
    g <- as.matrix(expand.grid(off[[a[1] + 1]], off[[a[2] + 1]], off[[a[3] + 1]]))
    w <- as.vector(outer(outer(wt[[a[1] + 1]], wt[[a[2] + 1]]), wt[[a[3] + 1]]))
    s <- sum(w * f[match(key(g), fk)])
    as.numeric(s / h^sum(a))
  }
  list(nll = as.numeric(f[match("0 0 0", fk)]),
       d12 = vapply(c(cr_multi(1), cr_multi(2)), deriv, 0),
       d34 = vapply(c(cr_multi(3), cr_multi(4)), deriv, 0))
}

## test points: near xi = 0, next to the xi < 0 endpoint, tiny y/sigma, and a range of kappa
cr_points <- function() {
  p <- list()
  add <- function(y, s, xi, k, what) p[[length(p) + 1L]] <<- list(y = y, s = s, xi = xi, k = k, what = what)
  for (xi in c(-1e-3, -1e-6, -1e-9, -1e-12, 1e-12, 1e-9, 1e-6, 1e-3))
    for (y in c(0.5, 3, 20)) add(y, 2, xi, if (y == 3) 0.7 else 3, "xi near 0")
  for (xi in c(-0.25, -0.5, -0.9, -1.5))
    for (g in c(1e-12, 1e-9, 1e-6, 1e-3)) {
      se <- exp(log(2.5))
      add(se * (1 - g) / -xi, 2.5, xi, 2, sprintf("endpoint gap %g", g))
    }
  for (y in c(1e-8, 1e-6, 1e-4)) for (xi in c(-0.3, 0.3)) for (k in c(0.5, 4))
    add(y, 1, xi, k, "tiny y/sigma")
  for (k in c(1e-3, 0.1, 10, 1e3, 1e6)) for (xi in c(-0.2, 0.2)) for (y in c(0.5, 4))
    add(y, 2, xi, k, "kappa range")
  p
}

test_that("an observation out of the support has objective +Inf, not a finite penalty", {
  ## sigma = 2, xi = -0.5: the support is [0, 4), so y = 4 and beyond are impossible
  thetas <- list(c(log(2), -0.5, log(1.5)), c(log(2), -0.5, log(1.5), log(0.8), 0.3),
                 c(log(2), -0.5, log(1.5)), c(log(2), -0.5, log(1.5), log(1.7)),
                 c(log(2), -0.5, log(1.5)), c(log(2), -0.5, log(1.5)))
  for (m in 1:6) {
    fns <- get(paste0(".egpd", m, "fns"), asNamespace("egpd"))
    b <- thetas[[m]]; n <- length(b)
    for (y in c(4, 5, 100)) {
      expect_identical(fns$d0(b, cr_ld(y, n)), Inf, info = paste("carrier", m, "y", y))
      expect_identical(unname(fns$d120(b, cr_ld(y, n))[1, ]), rep(0, n + n * (n + 1) / 2),
                       info = paste("carrier", m, "y", y))
    }
    ## one impossible row makes the whole sample impossible
    expect_identical(fns$d0(b, cr_ld(c(0.5, 1, 3.9, 4.5), n)), Inf, info = paste("carrier", m))
    expect_true(is.finite(fns$d0(b, cr_ld(c(0.5, 1, 3.9), n))), info = paste("carrier", m))
  }
})

test_that("model 1 log-density, gradient and Hessian agree with 700-bit references", {
  skip_if_not_installed("Rmpfr")
  for (p in cr_points()) {
    r <- cr_ref(p$y, p$s, p$xi, p$k)
    b <- c(log(p$s), p$xi, log(p$k))
    info <- sprintf("%s: y %.17g, sigma %g, xi %g, kappa %g", p$what, p$y, p$s, p$xi, p$k)
    expect_lt(abs(egpd:::.egpd1fns$d0(b, cr_ld(p$y)) - r$nll), 1e-9 * max(1, abs(r$nll)),
              label = paste("NLL", info))
    g <- unname(egpd:::.egpd1fns$d120(b, cr_ld(p$y))[1, ])
    expect_lt(cr_relerr(g[1:3], r$d12[1:3]), 1e-9, label = paste("gradient", info))
    expect_lt(cr_relerr(g[4:9], r$d12[4:9]), 1e-9, label = paste("Hessian", info))
  }
})

test_that("model 1 third and fourth derivatives agree with 700-bit references", {
  skip_on_cran()
  skip_if_not_installed("Rmpfr")
  for (p in cr_points()) {
    r <- cr_ref(p$y, p$s, p$xi, p$k)
    b <- c(log(p$s), p$xi, log(p$k))
    info <- sprintf("%s: y %.17g, sigma %g, xi %g, kappa %g", p$what, p$y, p$s, p$xi, p$k)
    d34 <- unname(egpd:::.egpd1fns$d340(b, cr_ld(p$y))[1, ])
    expect_lt(cr_relerr(d34[1:10], r$d34[1:10]), 1e-8, label = paste("third derivatives", info))
    expect_lt(cr_relerr(d34[11:25], r$d34[11:25]), 1e-8, label = paste("fourth derivatives", info))
  }
})

test_that("model 1 third derivatives are the derivatives of the exact Hessian", {
  ## central differences of the d12 Hessian, at moderate points
  hidx <- matrix(c(1, 2, 3, 2, 4, 5, 3, 5, 6), 3)       # Hessian (i, j) -> packed column
  d3idx <- function(i, j, k) {                           # sorted multi-index -> column
    a <- tabulate(c(i, j, k), 3)
    which(vapply(cr_multi(3), function(m) all(m == a), TRUE))
  }
  for (th in list(c(log(2), 0.2, log(3), 1.5), c(log(2), -0.3, log(0.6), 4),
                  c(log(5), 1e-7, log(2), 2), c(log(1), -0.8, log(5), 1.2))) {
    b <- th[1:3]; y <- th[4]
    d3 <- unname(egpd:::.egpd1fns$d340(b, cr_ld(y))[1, 1:10])
    for (k in 1:3) {
      h <- 1e-5
      e <- replace(numeric(3), k, h)
      Hp <- unname(egpd:::.egpd1fns$d120(b + e, cr_ld(y))[1, 4:9])
      Hm <- unname(egpd:::.egpd1fns$d120(b - e, cr_ld(y))[1, 4:9])
      fd <- (Hp - Hm) / (2 * h)
      for (i in 1:3) for (j in i:3)
        expect_lt(abs(fd[hidx[i, j]] - d3[d3idx(i, j, k)]) / max(1, abs(fd[hidx[i, j]])), 1e-5,
                  label = sprintf("d3 (%d,%d,%d) at %s", i, j, k, paste(signif(th, 3), collapse = " ")))
    }
  }
})

## Data whose likelihood runs to xi <= -1: a J-shaped density rising to its endpoint
cr_corner_data <- function() {
  set.seed(1)
  data.frame(y = regpd(100, sigma = 3, xi = -1.5, kappa = 1, type = 1))
}

test_that("a free fit that runs into xi <= -1 is flagged non-regular and recommends xi.min", {
  d <- cr_corner_data()
  ws <- list()
  z <- withCallingHandlers(egpd(list(y ~ 1, ~1, ~1), d, family = "egpd"),
                           warning = function(w) { ws[[length(ws) + 1L]] <<- w
                                                   invokeRestart("muffleWarning") })
  expect_false(is.null(z$nonregular))
  expect_match(z$nonregular$message, "xi.min")
  nr <- Filter(function(w) inherits(w, "egpd_nonregular"), ws)
  expect_true(length(nr) >= 1L)
  expect_match(conditionMessage(nr[[1]]), "xi.min")
  ## no inverse-Hessian (Wald) intervals at a non-regular fit
  ci <- suppressWarnings(confint(z, method = "wald"))
  expect_true(all(is.na(unlist(ci))))
})

## malaria_colombia: cases ~ s(t) + cyclic s(season) on the scale, constant xi and kappa.
## At fixed xi the continuous fit has logLik -1008.71 at xi = -0.5 and -1004.46 at
## xi = -0.8 (and the DEGPD the same to 0.01); the free fit used to stop at
## xi = -0.109, logLik -1057.14.
cr_malaria <- function(...) {
  d <- malaria_colombia
  fl <- list(lpsi = cases ~ s(t, k = 16) + s(season, bs = "cc", k = 8), xi = ~1, lkappa = ~1)
  egpd(fl, d, family = "egpd", knots = list(season = c(0, 1)), ...)
}

test_that("malaria: xi.min = -0.5 reaches the fixed-shape profile at the bound", {
  skip_on_cran()
  z <- suppressWarnings(cr_malaria(egpd.args = list(m = 1, xi.min = -0.5)))
  expect_lt(abs(as.numeric(z$logLik) - (-1008.71)), 0.01)
  expect_lt(abs(predict(z, type = "response")$shape[1] - (-0.5)), 1e-3)
})

test_that("malaria: xi.min = -0.9 is not short of the profile at xi = -0.8", {
  skip_on_cran()
  z <- suppressWarnings(cr_malaria(egpd.args = list(m = 1, xi.min = -0.9)))
  expect_gte(as.numeric(z$logLik), -1004.46)
  expect_gte(predict(z, type = "response")$shape[1], -0.9)
})

## Without a bound the free fit cannot reach those profiles: at any smoothing parameters
## the likelihood rises towards xi = -1 (every start freed from a fit at fixed xi in
## [-0.5, 0] runs there), and beyond it is unbounded. The fit must say so and point to
## xi.min, whether it returns the corner (flagged) or the best regular local maximum.
test_that("malaria: the free fit reports the non-regular corner and recommends xi.min", {
  skip_on_cran()
  ws <- list()
  z <- withCallingHandlers(cr_malaria(egpd.args = list(m = 1)),
                           warning = function(w) { ws[[length(ws) + 1L]] <<- w
                                                   invokeRestart("muffleWarning") })
  nr <- Filter(function(w) inherits(w, c("egpd_nonregular", "egpd_nonregular_starts")), ws)
  expect_true(length(nr) >= 1L)
  expect_true(any(grepl("xi.min", vapply(nr, conditionMessage, ""))))
  if (is.null(z$nonregular)) {
    ## a regular local maximum, no worse than the fit the default start used to return
    ## (xi = -0.109, logLik -1057.14, negREML 1115.06)
    expect_lt(z$negREML, 1115.06)
    expect_gt(as.numeric(z$logLik), -1057.14)
  }
})
