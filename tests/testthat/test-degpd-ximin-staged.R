## Lower-bounded DEGPD shape link (degpd.args$xi.min: xi = xi.min + exp(eta)) and the
## staged restart (shape held at 0, then freed from that fit's coefficients and
## smoothing parameters).

sim_ximin <- function(n = 300, xi = -0.2, seed = 3) {
  set.seed(seed)
  x <- runif(n)
  data.frame(y = rdiscegpd(n, sigma = exp(2 + sin(2 * pi * x)), xi = xi, kappa = 2, type = 1),
             x = x)
}

test_that("xi.min reaches the identity-link optimum when the bound does not bind", {
  d <- sim_ximin()
  fl <- list(y ~ 1, ~1, ~1)
  zi <- egpd(fl, d, family = "degpd", degpd.args = list(m = 1, link = "identity"))
  zs <- egpd(fl, d, family = "degpd", degpd.args = list(m = 1, xi.min = -0.5))
  expect_equal(as.numeric(zs$logLik), as.numeric(zi$logLik), tolerance = 1e-6)
  ps <- predict(zs, type = "response")
  expect_equal(ps$shape[1], predict(zi, type = "response")$shape[1], tolerance = 1e-3)
  ## the shape predictor is log(xi - xi.min)
  expect_equal(ps$shape[1], -0.5 + exp(predict(zs, type = "link")$logshape[1]), tolerance = 1e-12)
  ci <- confint(zs, parm = "shape", method = "wald")
  expect_true(ci[1] > -0.5 && ci[1] < ps$shape[1] && ci[2] > ps$shape[1])
})

test_that("xi.min derivatives agree with finite differences for every carrier", {
  d <- sim_ximin(200)
  for (m in c(1, 3, 6)) {
    fl <- c(list(y ~ x, ~1, ~1), if (m == 4) list(~1))
    z <- suppressWarnings(egpd(fl, d, family = "degpd", degpd.args = list(m = m, xi.min = -0.5),
                               restarts = FALSE))
    ld <- z$likdata; lf <- z$likfns
    set.seed(1)
    b <- unlist(z$coefficients) + rnorm(length(unlist(z$coefficients)), 0, 0.01)
    g <- egpd:::.gH.nopen(b, ld, lf)
    f <- function(bb) egpd:::.nllh.nopen(bb, ld, lf)
    fd <- vapply(seq_along(b), function(j) {
      e <- replace(numeric(length(b)), j, 1e-5)
      (f(b + e) - f(b - e)) / 2e-5
    }, 0)
    expect_lt(max(abs(g[[1]] - fd) / pmax(1, abs(fd))), 1e-6)
    fdH <- vapply(seq_along(b), function(j) {
      e <- replace(numeric(length(b)), j, 1e-5)
      (egpd:::.gH.nopen(b + e, ld, lf)[[1]] - egpd:::.gH.nopen(b - e, ld, lf)[[1]]) / 2e-5
    }, numeric(length(b)))
    expect_lt(max(abs(g[[2]] - fdH) / pmax(1, abs(fdH))), 1e-5)
  }
})

test_that("xi.min keeps the shape above the bound and validates its use", {
  ## a bounded truth below the bound: the estimate stays above xi.min
  d <- sim_ximin(300, xi = -0.7, seed = 5)
  z <- suppressWarnings(egpd(list(y ~ 1, ~1, ~1), d, family = "degpd",
                             degpd.args = list(m = 1, xi.min = -0.5)))
  expect_gt(predict(z, type = "response")$shape[1], -0.5)
  ## fixed values are natural shapes and must exceed the bound
  zf <- egpd(list(y ~ 1, ~1, ~1), d, family = "degpd", degpd.args = list(m = 1, xi.min = -0.5),
             fixed = list(xi = -0.2))
  expect_equal(predict(zf, type = "response")$shape[1], -0.2, tolerance = 1e-12)
  expect_error(suppressWarnings(egpd(list(y ~ 1, ~1, ~1), d, family = "degpd",
                                     degpd.args = list(m = 1, xi.min = -0.5),
                                     fixed = list(xi = -0.6))), "must exceed")
  expect_error(egpd(list(y ~ 1, ~1, ~1), d, family = "degpd",
                    degpd.args = list(m = 1, link = "identity", xi.min = -0.5)),
               "cannot be combined")
  expect_error(egpd(list(y ~ 1, ~1, ~1), d, family = "degpd",
                    degpd.args = list(m = 1, xi.min = -0.5, xi.max = 1)), "finite `xi.max`")
  expect_error(egpd(list(y ~ 1, ~1, ~1, ~1), d, family = "zidegpd",
                    degpd.args = list(xi.min = -0.5)), "degpd\\\" only")
})

test_that("a full-coefficient warm start is used as given", {
  d <- sim_ximin(200)
  fl <- list(y ~ s(x, k = 6), ~1, ~1)
  z <- egpd(fl, d, family = "degpd", degpd.args = list(m = 1, link = "identity"),
            restarts = FALSE)
  b <- structure(as.numeric(unlist(z$coefficients)), egpd.full.coef = TRUE)
  z2 <- egpd(fl, d, family = "degpd", degpd.args = list(m = 1, link = "identity"),
             inits = b, rho0 = log(z$sp), restarts = FALSE)
  expect_equal(as.numeric(z2$logLik), as.numeric(z$logLik), tolerance = 1e-6)
})

test_that("restarts add the staged start for a smooth DEGPD fit with a negative-capable shape", {
  d <- sim_ximin(200)
  fl <- list(y ~ s(x, k = 6), ~1, ~1)
  messages_of <- function(expr) {
    msgs <- character()
    withCallingHandlers(suppressWarnings(expr), message = function(m) {
      msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
    msgs
  }
  old <- options(egpd.degpd.staged = NULL)
  on.exit(options(old), add = TRUE)
  ## by default ("always") for either negative-capable link
  expect_message(z_all <- egpd(fl, d, family = "degpd",
                               degpd.args = list(m = 1, link = "identity"), trace = 1),
                 "staged start from")
  expect_message(egpd(fl, d, family = "degpd", degpd.args = list(m = 1, xi.min = -0.5),
                      trace = 1), "staged start from")
  ## "auto": only when no other start reached a regular fit (here they do), and never better
  options(egpd.degpd.staged = "auto")
  m <- messages_of(z_auto <- egpd(fl, d, family = "degpd",
                                  degpd.args = list(m = 1, link = "identity"), trace = 1))
  expect_false(any(grepl("staged start from", m)))
  expect_true(any(grepl("staged start is not needed", m)))
  ## (fits within 0.01 of the best REML criterion count as one optimum, and the one with the
  ## highest log-likelihood is returned, so "always" can return a criterion up to 0.01 higher)
  expect_lte(as.numeric(z_all$negREML), as.numeric(z_auto$negREML) + 0.01)
  options(egpd.degpd.staged = NULL)
  ## not for the plain log link, nor with "never"
  expect_false(any(grepl("staged start", messages_of(
    egpd(fl, d, family = "degpd", degpd.args = list(m = 1), trace = 1)))))
  options(egpd.degpd.staged = "never")
  expect_false(any(grepl("staged start", messages_of(
    egpd(fl, d, family = "degpd", degpd.args = list(m = 1, link = "identity"), trace = 1)))))
})
