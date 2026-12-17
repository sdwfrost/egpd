## Staged restarts from several held shapes (options(egpd.degpd.staged.xi)), and the
## multi-penalty log-determinant on badly scaled tensor penalties (Tycho rabies).

test_that(".logdetS_multi handles penalties whose weighted sum shows a spurious extra direction", {
  fx <- readRDS(test_path("fixtures", "logdetS_rabies.rds"))
  S <- fx$smthi$S
  lam <- exp(fx$rho)
  ## the failure mode: the lambda-weighted sum resolves one more direction than the
  ## structural range (the sum of the normalised penalties)
  tS <- lapply(S, function(x) x / norm(x, "F"))
  e0 <- eigen(Reduce("+", tS), symmetric = TRUE)
  ok0 <- e0$values > max(e0$values) * .Machine$double.eps^.8
  expect_gt(egpd:::.rank(Reduce("+", Map("*", S, lam))), sum(ok0))
  r <- egpd:::.logdetS_multi(fx$rho, fx$smthi, 2)
  ## log|S|+ on the structural range, directly
  U <- e0$vectors[, ok0, drop = FALSE]
  ref <- as.numeric(determinant(crossprod(U, Reduce("+", Map("*", S, lam)) %*% U))$modulus)
  expect_equal(r$d0, ref, tolerance = 1e-7)
  f <- function(rh) egpd:::.logdetS_multi(rh, fx$smthi, 0)$d0
  h <- 1e-5
  num <- vapply(1:2, function(i) {
    e <- replace(numeric(2), i, h)
    (f(fx$rho + e) - f(fx$rho - e)) / (2 * h)
  }, 0)
  expect_equal(r$d1, num, tolerance = 1e-5)
  expect_true(all(is.finite(r$d2)))
})

sim_staged <- function(n = 200) {
  set.seed(42)
  x <- runif(n)
  data.frame(x = x, y = rdiscegpd(n, kappa = 2, sigma = exp(2.5 + x), xi = 0.15, type = 1))
}
staged_messages <- function(expr) {
  msgs <- character()
  withCallingHandlers(suppressWarnings(expr), message = function(m) {
    msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  regmatches(msgs, regexpr("xi held at -?[0-9.]*[0-9]", msgs))
}

test_that("restarts stage starts from every shape in egpd.degpd.staged.xi", {
  d <- sim_staged()
  fl <- list(y ~ s(x, k = 6), ~1, ~1)
  old <- options(egpd.degpd.staged = NULL, egpd.degpd.staged.xi = NULL)
  on.exit(options(old), add = TRUE)
  m <- staged_messages(z <- egpd(fl, d, family = "degpd",
                                 degpd.args = list(m = 1, link = "identity"), trace = 1))
  expect_setequal(sub("xi held at ", "", m), c("0", "-0.5", "-0.25", "0.25", "0.5", "1"))
  ## a lower bound keeps only the shapes above it
  m <- staged_messages(egpd(fl, d, family = "degpd", degpd.args = list(m = 1, xi.min = -0.3),
                            trace = 1))
  expect_setequal(sub("xi held at ", "", m), c("0", "-0.25", "0.25", "0.5", "1"))
  ## a single staged shape, as before
  options(egpd.degpd.staged.xi = 0)
  m <- staged_messages(z0 <- egpd(fl, d, family = "degpd",
                                  degpd.args = list(m = 1, link = "identity"), trace = 1))
  expect_identical(m, "xi held at 0")
  ## more starts never select a worse fit by the criterion the fits are compared on
  expect_lte(as.numeric(z$negREML), as.numeric(z0$negREML) + 0.01)
  options(egpd.degpd.staged.xi = "a")
  expect_error(egpd(fl, d, family = "degpd", degpd.args = list(m = 1, link = "identity")),
               "egpd.degpd.staged.xi")
})
