## The endpoint margin of DEGPD fits (component endpoint.margin) and degpd_screen():
## fits with the shape held fixed, before a free-shape fit and to check one.

sim_screen <- function(xi, kappa, lsig, seed, n = 400) {
  set.seed(seed)
  d <- data.frame(x = runif(n))
  d$y <- rdiscegpd(n, kappa = kappa, sigma = exp(lsig + d$x), xi = xi, type = 1)
  d
}
f_screen <- list(y ~ s(x, k = 5), ~ 1, ~ 1)

test_that("endpoint.margin is min(1 + xi (y + 1) / sigma) for every shape link", {
  b <- sim_screen(-0.4, 3, 6, 2)
  for (da in list(list(link = "identity"), list(xi.min = -0.5))) {
    z <- suppressWarnings(egpd(f_screen, b, family = "degpd", degpd.args = da))
    p <- predict(z, type = "response")
    r <- 1 + p$shape * (b$y + 1) / p$scale
    em <- z$endpoint.margin
    expect_equal(em$margin, min(r), tolerance = 1e-8)
    expect_equal(em$row, which.min(r))
    expect_equal(em$count, b$y[em$row])
    expect_equal(em$endpoint, p$scale[em$row] / -p$shape[em$row], tolerance = 1e-8)
    expect_true(em$margin > 0 && em$margin < 0.2)
    expect_identical(summary(z)$endpoint.margin, em)
  }
  ## the default log link has xi > 0: no finite endpoint, margin above 1
  d <- sim_screen(0.2, 1, 2, 1)
  z <- egpd(f_screen, d, family = "degpd")
  expect_gt(z$endpoint.margin$margin, 1)
  expect_identical(z$endpoint.margin$endpoint, Inf)
})

test_that("a small endpoint margin gives no warning on a correctly specified bounded tail", {
  b <- sim_screen(-0.4, 3, 6, 2)
  expect_no_warning(z <- egpd(f_screen, b, family = "degpd", degpd.args = list(link = "identity")))
  expect_lt(z$endpoint.margin$margin, 0.1)
  expect_null(z$nonregular)
})

test_that("degpd_screen flags a bounded tail and passes its free fit", {
  b <- sim_screen(-0.4, 3, 6, 2)
  z <- egpd(f_screen, b, family = "degpd", degpd.args = list(link = "identity"))
  s <- degpd_screen(f_screen, b, fit = z)
  expect_s3_class(s, "degpd_screen")
  expect_identical(s$table$xi, c(0, -0.25, -0.5))
  expect_identical(s$criterion, "negREML")
  expect_true(s$bounded)
  expect_true(all(s$table$gain[-1] > 0))
  expect_equal(s$table$gain[1], 0)
  expect_true(s$free$reliable)
  expect_true(s$free$checked)
  expect_false(s$free$beaten)
  expect_false(s$free$short)
  ## the refit holds the shape at the free estimate and matches the free fit's likelihood
  xh <- predict(z, type = "response")$shape[1]
  expect_equal(s$free$xi.hat, xh, tolerance = 1e-10)
  expect_equal(predict(s$free$refit, type = "response")$shape, rep(xh, nrow(b)), tolerance = 1e-10)
  expect_lt(abs(s$free$short.by), 0.5)
  ## the free fit's negREML carries the Laplace term of the shape coefficient: a few units
  ## above the refit's, which is why the free fit's own criterion is not compared with the grid
  expect_equal(s$free$laplace, as.numeric(z$negREML) - s$free$criterion.hat)
  expect_true(s$free$laplace > 0.5 && s$free$laplace < 5)
  expect_lt(s$free$excess, 2)
  ## the fixed-shape fits are what egpd() gives with fixed = list(xi = v)
  z25 <- s$fits[["-0.25"]]
  expect_equal(predict(z25, type = "response")$shape, rep(-0.25, nrow(b)))
  out <- capture.output(print(s))
  expect_true(any(grepl("favour a bounded tail", out)))
  expect_true(any(grepl("No fixed-shape fit beats it", out)))
})

test_that("degpd_screen finds no bounded tail in a heavy-tailed series", {
  d <- sim_screen(0.2, 1, 2, 1)
  s <- degpd_screen(f_screen, d, xi = -0.25)
  expect_identical(s$table$xi, c(0, -0.25))
  expect_false(s$bounded)
  expect_identical(s$best, 0)
  expect_null(s$free)
  expect_true(any(grepl("no sign of a bounded tail", capture.output(print(s)))))
})

test_that("degpd_screen reports a free fit on a bound", {
  b <- sim_screen(-0.4, 3, 6, 2)
  zs <- suppressWarnings(egpd(f_screen, b, family = "degpd", degpd.args = list(xi.min = -0.3)))
  s <- degpd_screen(f_screen, b, fit = zs)
  expect_true(s$free$on.bound)
  expect_identical(s$free$at, -0.5)
  expect_gt(s$free$excess, 0)
  expect_false(s$free$reliable)
  expect_true(any(grepl("lower bound", capture.output(print(s)))))
})

test_that("degpd_screen reports a free fit away from the optimum over the shape", {
  ## a fit stopped at a poor shape (here held at 0.3 on a bounded tail): the grid beats the
  ## refit at its own shape, like for like
  b <- sim_screen(-0.4, 3, 6, 2)
  zp <- egpd(f_screen, b, family = "degpd", degpd.args = list(link = "identity"),
             fixed = list(xi = 0.3))
  s <- degpd_screen(f_screen, b, fit = zp)
  expect_equal(s$free$xi.hat, 0.3)
  expect_true(s$free$beaten)
  expect_identical(s$free$at, -0.5)
  expect_equal(s$free$excess, s$free$criterion.hat - min(s$table$criterion))
  expect_gt(s$free$excess, 20)
  expect_false(s$free$short)
  expect_false(s$free$reliable)
  expect_true(any(grepl("did not reach its optimum over the shape", capture.output(print(s)))))
  expect_false(degpd_screen(f_screen, b, xi = -0.5, fit = zp, tol.fit = 1e4)$free$beaten)
})

test_that("degpd_screen reports a free fit that did not converge at its own shape", {
  ## the malaria M0 failure: refitted with the shape held at its own estimate, the free fit
  ## gains log-likelihood (36 units there). Mimicked by a free fit 5 units short.
  b <- sim_screen(-0.4, 3, 6, 2)
  z <- egpd(f_screen, b, family = "degpd", degpd.args = list(link = "identity"))
  z$logLik <- z$logLik - 5
  s <- degpd_screen(f_screen, b, xi = -0.5, fit = z)
  expect_true(s$free$short)
  expect_equal(s$free$short.by, s$free$logLik.hat - as.numeric(z$logLik))
  expect_true(s$free$short.by > 4.5 && s$free$short.by < 5.5)
  expect_false(s$free$reliable)
  expect_true(any(grepl("did not converge in its other parameters", capture.output(print(s)))))
  expect_false(degpd_screen(f_screen, b, xi = -0.5, fit = z, tol.fit = 6)$free$short)
})

test_that("degpd_screen leaves a free fit with a varying shape unchecked", {
  d <- sim_screen(0.2, 1, 2, 1)
  fx <- list(y ~ s(x, k = 5), ~ x, ~ 1)
  zx <- suppressWarnings(egpd(fx, d, family = "degpd", degpd.args = list(link = "identity")))
  s <- suppressWarnings(degpd_screen(fx, d, fit = zx))
  expect_false(s$free$checked)
  expect_match(s$free$unchecked, "varies across rows")
  expect_true(is.na(s$free$reliable))
  expect_null(s$free$refit)
  expect_true(any(grepl("not checked against the fixed-shape fits", capture.output(print(s)))))
})

test_that("degpd_screen checks its arguments", {
  b <- sim_screen(-0.4, 3, 6, 2, n = 50)
  expect_error(degpd_screen(y ~ x, b), "list of formulae")
  expect_error(degpd_screen(f_screen, b, xi = -1), "above -1")
  expect_error(degpd_screen(f_screen, b, fixed = list(xi = 0.1)), "cannot hold the shape")
  expect_error(degpd_screen(f_screen, b, restarts = FALSE), "sets `restarts`")
  expect_error(degpd_screen(f_screen, b, fit = list()), "egpd\\(\\) fit")
})
