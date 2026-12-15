#!/usr/bin/env Rscript
# Numerical benchmark of the bounded-tail (xi < 0) DEGPD fitters, model 1
# (G(u) = u^kappa). Precomputes the tables shown in vignettes/degpd-endpoint.Rmd.
#
# Methods, all on the same (penalised) log-likelihood:
#   egpd          egpd() identity shape link with restarts (the existing optimizer),
#                 run with the package under test and, in a separate R process, with
#                 a baseline installation (egpd_baseline);
#   nm            multi-start derivative-free reference: Nelder-Mead from 12 starts
#                 (then restarted from the best) on the signed parameterisation;
#   profile       degpd_endpoint(method = "profile"), the piecewise common-endpoint fit
#                 (common-endpoint designs only);
#   activeset     degpd_endpoint(method = "active-set") with an lM formula;
#   C2            the same with shape.restriction = "C2" (a > 2: a different model);
#   dense         a dense profile in M (about 570 grid points, the knot M = m + 1
#                 exactly, BFGS over log a and log kappa at each, then Brent
#                 refinement), for the intercept-only designs.
#
# Designs (model 1 throughout):
#   grid    intercept-only, the factorial xi in {-2,-1,-0.75,-0.5,-0.25,-0.1,-0.01}
#           x endpoint integer part {5,20,100} x fraction {0,1e-4,0.01,0.5,0.99}
#           x kappa {0.25,1,5} x n {50,200,1000}, plus xi in {0, 0.1} (no endpoint;
#           sigma = 0.1 x integer part) for every kappa and n; 2 replicates per cell.
#   knot    knot-heavy samples: a <= 1.25 and M just above an integer or just
#           below the next one, kappa {1,5}, n {200,1000}.
#   degen   near-degenerate (M in {1.01,1.5,2.2}) and all-zero (M in {0.5,0.99})
#           samples.
#   kcov    a common endpoint with log kappa = 0.3 + x.
#   linear  log M_i = log 15 + 0.8 x_i.
#   spline  log M_i = log 20 + 0.5 sin(2 pi x_i), fitted with s(x, k = 8) at a fixed
#           smoothing parameter (REML of the xi = 0 fit), shared by every method.
#
# Metrics: the objective gap to the best value found by any method (and, for the
# xi < 0 fitters, to the best xi < 0 value), invalid evaluations (objective
# evaluations at parameters under which the sample is impossible), failures (errors),
# runtime, endpoint error, and predictive calibration on held-out responses simulated
# at the same covariates (at least 5000 per data set): the share of held-out counts
# the fit calls impossible, the mean log-score excess over the true model on the
# others, and fitted/true exceedance probabilities beyond the true 0.9 and 0.99
# quantiles.
#
# Usage, from the package root:
#   Rscript vignettes/precompute/degpd-endpoint-benchmark.R --stage=all \
#       --lib-current=<library with the egpd under test> \
#       --lib-baseline=<library with a baseline egpd> [--cores=8] [--out=<dir>] [--quick]
# Stages: data, fit (--label=current|baseline --lib=<library>), summarise, all.
# --out holds the intermediate files (default degpd-endpoint-benchmark in the working
# directory); the summary is written to vignettes/degpd-endpoint-benchmark.rds
# (--summary=<file> to change). --quick runs a small subset (smoke test).
# The full run takes about an hour on 8 cores.

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default = NULL) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) sub(paste0("^--", name, "="), "", hit[[length(hit)]]) else default
}
stage <- get_arg("stage", "all")
quick <- "--quick" %in% args
cores <- as.integer(get_arg("cores", "8"))
if (.Platform$OS.type == "windows") cores <- 1L
out_dir <- get_arg("out", "degpd-endpoint-benchmark")
summary_file <- get_arg("summary", file.path("vignettes", "degpd-endpoint-benchmark.rds"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))

load_egpd <- function(lib) {
  if (is.null(lib) || !nzchar(lib)) {
    if (!file.exists("DESCRIPTION")) stop("run from the egpd package root or give --lib")
    pkgload::load_all(".", quiet = TRUE)
  } else {
    suppressPackageStartupMessages(library(egpd, lib.loc = lib))
  }
  invisible(asNamespace("egpd"))
}

## ---------------------------------------------------------------------------------
## data sets
## ---------------------------------------------------------------------------------
make_jobs <- function(quick) {
  g <- expand.grid(rep = 1:2, n = c(50, 200, 1000), kappa = c(0.25, 1, 5),
                   frac = c(0, 1e-4, 0.01, 0.5, 0.99), int = c(5, 20, 100),
                   xi = c(-2, -1, -0.75, -0.5, -0.25, -0.1, -0.01))
  g0 <- expand.grid(rep = 1:2, n = c(50, 200, 1000), kappa = c(0.25, 1, 5), frac = 0,
                    int = c(5, 20, 100), xi = c(0, 0.1))
  grid <- rbind(g, g0)
  grid$design <- "grid"
  knot <- expand.grid(rep = 1:2, n = c(200, 1000), kappa = c(1, 5),
                      pos = c("int+1e-6", "int+0.999", "int+0.9999"), int = c(5, 20),
                      xi = c(-2, -1.25, -1, -0.8))
  knot$frac <- c("int+1e-6" = 1e-6, "int+0.999" = 0.999, "int+0.9999" = 0.9999)[as.character(knot$pos)]
  knot$pos <- NULL
  knot$design <- "knot"
  degen <- rbind(
    transform(expand.grid(rep = 1:2, n = c(50, 200), kappa = 1, M = c(1.01, 1.5, 2.2),
                          xi = c(-0.5, -2)), design = "degen"),
    transform(expand.grid(rep = 1:2, n = 50, kappa = 1, M = c(0.5, 0.99), xi = -0.5),
              design = "allzero"))
  degen$int <- floor(degen$M); degen$frac <- degen$M - degen$int; degen$M <- NULL
  cov <- expand.grid(rep = 1:3, n = c(200, 1000), xi = c(-0.25, -0.5, -1, -2),
                     design = c("kcov", "linear", "spline"), stringsAsFactors = FALSE)
  cov$kappa <- 1; cov$int <- NA; cov$frac <- NA
  jobs <- rbind(grid[, c("design", "xi", "int", "frac", "kappa", "n", "rep")],
                knot[, c("design", "xi", "int", "frac", "kappa", "n", "rep")],
                degen[, c("design", "xi", "int", "frac", "kappa", "n", "rep")],
                cov[, c("design", "xi", "int", "frac", "kappa", "n", "rep")])
  jobs$design <- as.character(jobs$design)
  jobs$id <- seq_len(nrow(jobs))
  if (quick) {
    set.seed(1)
    keep <- c(sample(which(jobs$design == "grid"), 12), which(jobs$design != "grid")[
      !duplicated(jobs$design[jobs$design != "grid"])])
    jobs <- jobs[sort(keep), ]
  }
  jobs
}

simulate_job <- function(j) {
  set.seed(1000 + j$id)
  n <- j$n
  x <- stats::runif(n)
  if (j$design %in% c("grid", "knot", "degen", "allzero")) {
    M <- if (j$xi < 0) j$int + j$frac else NA_real_
    sigma <- rep(if (j$xi < 0) -j$xi * M else 0.1 * j$int, n)
    kappa <- rep(j$kappa, n)
  } else if (j$design == "kcov") {
    M <- 20.5
    sigma <- rep(-j$xi * M, n); kappa <- exp(0.3 + x)
  } else if (j$design == "linear") {
    M <- exp(log(15) + 0.8 * x)
    sigma <- -j$xi * M; kappa <- rep(1, n)
  } else {
    M <- exp(log(20) + 0.5 * sin(2 * pi * x))
    sigma <- -j$xi * M; kappa <- rep(1, n)
  }
  xi <- rep(j$xi, n)
  y <- rdiscegpd(n, sigma = sigma, xi = xi, kappa = kappa, type = 1)
  ## held-out responses at the same covariates
  reps <- ceiling(5000 / n)
  rt <- rep(seq_len(n), reps)
  yt <- rdiscegpd(length(rt), sigma = sigma[rt], xi = xi[rt], kappa = kappa[rt], type = 1)
  list(id = j$id, d = data.frame(y = y, x = x), truth = list(sigma = sigma, xi = xi,
       kappa = kappa, M = if (length(M) == 1L) rep(M, n) else M), test = list(row = rt, y = yt))
}

forms <- function(design) {
  switch(design,
    kcov = list(egpd = list(lsigma = y ~ 1, xi = ~ 1, lkappa = ~ x),
                ep = list(la = y ~ 1, lkappa = ~ x),
                as = list(lM = y ~ 1, la = ~ 1, lkappa = ~ x)),
    linear = list(egpd = list(lsigma = y ~ x, xi = ~ 1, lkappa = ~ 1),
                  as = list(lM = y ~ x, la = ~ 1, lkappa = ~ 1)),
    spline = list(egpd = list(lsigma = y ~ s(x, k = 8), xi = ~ 1, lkappa = ~ 1),
                  as = list(lM = y ~ s(x, k = 8), la = ~ 1, lkappa = ~ 1)),
    list(egpd = list(lsigma = y ~ 1, xi = ~ 1, lkappa = ~ 1),
         ep = list(la = y ~ 1, lkappa = ~ 1),
         as = list(lM = y ~ 1, la = ~ 1, lkappa = ~ 1)))
}

stage_data <- function() {
  load_egpd(get_arg("lib-current", get_arg("lib")))
  jobs <- make_jobs(quick)
  sets <- lapply(seq_len(nrow(jobs)), function(k) simulate_job(jobs[k, ]))
  ## a fixed smoothing parameter for the spline designs: REML of the xi = 0 fit
  for (k in which(jobs$design == "spline")) {
    f <- suppressWarnings(egpd(forms("spline")$egpd, sets[[k]]$d, family = "degpd",
                               degpd.args = list(m = 1, link = "identity"),
                               fixed = list(xi = 0), restarts = FALSE))
    sets[[k]]$sp <- f$sp
  }
  saveRDS(list(jobs = jobs, sets = sets), file.path(out_dir, "datasets.rds"))
  cat("wrote", nrow(jobs), "data sets\n")
}

## ---------------------------------------------------------------------------------
## fitting
## ---------------------------------------------------------------------------------
capture <- function(expr) {
  warns <- character()
  t0 <- proc.time()[["elapsed"]]
  val <- withCallingHandlers(
    tryCatch(expr, error = function(e) structure(list(msg = conditionMessage(e)), class = "fit_error")),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  list(value = val, error = if (inherits(val, "fit_error")) val$msg else NA_character_,
       warnings = unique(warns), secs = proc.time()[["elapsed"]] - t0)
}

## count objective evaluations of the model-1 DEGPD likelihoods, and those at which
## the sample is impossible (+Inf now, the finite penalty 1e20 before)
install_counter <- function(ns) {
  cnt <- new.env(); cnt$n <- 0L; cnt$bad <- 0L
  for (nm in c(".degpd1idfns", ".degpd1fns")) {
    fl <- get(nm, ns)
    fl$d0 <- local({
      d0 <- fl$d0
      function(pars, likdata) {
        v <- d0(pars, likdata)
        cnt$n <- cnt$n + 1L
        if (!is.finite(v) || v >= 1e19) cnt$bad <- cnt$bad + 1L
        v
      }
    })
    unlockBinding(nm, ns); assign(nm, fl, ns); lockBinding(nm, ns)
  }
  cnt
}

## the log-likelihood (current exact kernel) of per-row parameters
ll_rows <- function(y, sigma, xi, kappa) sum(ddiscegpd(y, sigma = sigma, xi = xi, kappa = kappa,
                                                       type = 1, log = TRUE))

row_egpd <- function(set, lab, res, cnt) {
  f <- res$value
  base <- data.frame(id = set$id, method = lab, error = res$error, secs = res$secs,
                     nonregular.warning = any(grepl("non-regular", res$warnings)),
                     stringsAsFactors = FALSE)
  if (!is.na(res$error)) return(list(row = base, par = NULL))
  p <- predict(f, type = "response")
  b <- as.vector(f$coefficients); S <- f$likdata$S
  pen <- if (!is.null(S) && length(S)) -0.5 * sum(b * drop(as.matrix(S) %*% b)) else 0
  base$reported.logLik <- as.numeric(f$logLik)
  base$penalty <- -pen
  base$convergence <- as.integer(f$convergence)
  base$evals <- cnt$n; base$invalid <- cnt$bad
  list(row = base, par = list(sigma = p$scale, xi = p$shape, kappa = p$kappa,
                              coef = as.vector(f$coefficients)))
}

fit_egpd <- function(set, lab, cnt) {
  fm <- forms(set$design)$egpd
  cnt$n <- 0L; cnt$bad <- 0L
  res <- capture(egpd(fm, set$d, family = "degpd", degpd.args = list(m = 1, link = "identity"),
                      restarts = TRUE, sp = set$sp))
  out <- row_egpd(set, lab, res, cnt)
  if (is.na(res$error)) out$fit <- res$value
  out
}

## multi-start Nelder-Mead on the penalised objective of the egpd() parameterisation
fit_nm <- function(set, efit) {
  t0 <- proc.time()[["elapsed"]]
  ld <- efit$likdata; lf <- efit$likfns
  np <- length(ld$idpars)
  nev <- 0L; bad <- 0L
  obj <- function(b) {
    nev <<- nev + 1L
    v <- lf$d0(b, ld)
    if (!is.null(ld$S) && length(ld$S)) v <- v + 0.5 * sum(b * drop(ld$S %*% b))
    if (!is.finite(v) || v >= 1e19) { bad <<- bad + 1L; return(1e300) }
    v
  }
  y <- set$d$y; m <- max(y)
  set.seed(set$id)
  ## starts: xi on a spread of values, sigma by matching the mean, kappa random
  xis <- c(-2, -1, -0.6, -0.3, -0.1, 0, 0.1, 0.3, stats::runif(4, -1.5, 0.4))
  best <- NULL
  for (k in seq_along(xis)) {
    b <- numeric(np)
    xi0 <- xis[k]
    s0 <- if (xi0 < 0) max(-xi0 * (m + 1 + stats::runif(1, 0, 3)), 1e-3) else max(mean(y), 0.5)
    i1 <- which(ld$idpars == 1)[1]; i2 <- which(ld$idpars == 2)[1]; i3 <- which(ld$idpars == 3)[1]
    b[i1] <- log(s0); b[i2] <- xi0; b[i3] <- stats::rnorm(1, 0, 0.7)
    r <- stats::optim(b, obj, method = "Nelder-Mead",
                      control = list(maxit = 3000 + 500 * np, reltol = 1e-12))
    if (is.null(best) || r$value < best$value) best <- r
  }
  for (k in 1:3) {
    r <- stats::optim(best$par, obj, method = "Nelder-Mead",
                      control = list(maxit = 3000 + 500 * np, reltol = 1e-14))
    if (r$value < best$value - 1e-12) best <- r else break
  }
  b <- best$par
  eta <- lapply(1:3, function(i) drop(ld$X[[i]] %*% b[ld$idpars == i]))
  if (isTRUE(ld$duplicate == 1L)) eta <- lapply(eta, function(e) e[ld$dupid + 1L])
  pen <- 0
  if (!is.null(ld$S) && length(ld$S)) pen <- 0.5 * sum(b * drop(ld$S %*% b))
  list(row = data.frame(id = set$id, method = "nm", error = NA_character_,
                        secs = proc.time()[["elapsed"]] - t0, evals = nev, invalid = bad,
                        penalty = pen, convergence = best$convergence, stringsAsFactors = FALSE),
       par = list(sigma = exp(eta[[1]]), xi = eta[[2]], kappa = exp(eta[[3]]), coef = b))
}

## per-row (B, gap, la, lk) of an endpoint fit
ep_par_profile <- function(f) {
  s <- f$selected; D <- f$design
  list(B = s$B, d = s$gap, la = log(s$params$a), lk = log(s$params$kappa),
       sigma = s$params$sigma, xi = s$params$xi, kappa = s$params$kappa)
}
ep_par_gam <- function(f) {
  p <- f$params
  list(B = p$B, d = p$gap, la = log(p$a), lk = log(p$kappa), sigma = p$sigma, xi = p$xi,
       kappa = p$kappa)
}

fit_profile <- function(set) {
  fm <- forms(set$design)$ep
  res <- capture(degpd_endpoint(fm, set$d, compare = FALSE, method = "profile"))
  f <- res$value
  base <- data.frame(id = set$id, method = "profile", error = res$error, secs = res$secs,
                     stringsAsFactors = FALSE)
  if (!is.na(res$error)) return(list(row = base, par = NULL))
  base$status <- f$status
  if (f$status != "fitted") return(list(row = base, par = NULL))
  base$evals <- NA_integer_; base$invalid <- 0L; base$penalty <- 0
  base$attained <- f$selected$attained; base$branch <- f$selected$candidate
  base$class <- f$selected$class
  base$knot.local.max <- f$knot$local_max
  base$a.top.min <- f$knot$a_top[1]
  base$limit.below <- f$limits$below$best.at.end; base$limit.above <- f$limits$above$best.at.end
  base$pen.logLik.reported <- f$selected$pen.logLik
  list(row = base, par = ep_par_profile(f))
}

fit_activeset <- function(set, restriction = "none") {
  fm <- forms(set$design)$as
  res <- capture(degpd_endpoint(fm, set$d, sp = set$sp, method = "active-set",
                                shape.restriction = restriction))
  f <- res$value
  lab <- if (restriction == "none") "activeset" else restriction
  base <- data.frame(id = set$id, method = lab, error = res$error, secs = res$secs,
                     stringsAsFactors = FALSE)
  if (!is.na(res$error)) return(list(row = base, par = NULL))
  base$status <- f$status
  if (f$status != "converged" && is.null(f$params)) return(list(row = base, par = NULL))
  base$evals <- f$convergence$evaluations
  base$invalid <- f$convergence$infeasible.evaluations
  base$penalty <- f$logLik - f$pen.logLik
  base$attained <- isTRUE(f$attained)
  base$branch <- if (!isTRUE(f$attained)) "limit" else if (nrow(f$active)) "active switches" else "regular"
  base$n.active <- if (is.null(f$active)) 0L else sum(f$active$rows)
  base$local.optimum <- isTRUE(f$stationarity$local.optimum)
  base$pen.logLik.reported <- f$pen.logLik
  list(row = base, par = ep_par_gam(f))
}

## dense profile in M for an intercept-only model: BFGS over (log a, log kappa) at each
## grid point (warm-started; a fresh start every 10th point), the knot exactly, then
## Brent refinement around the best grid point
fit_dense <- function(set) {
  t0 <- proc.time()[["elapsed"]]
  y <- set$d$y; m <- max(y)
  base <- data.frame(id = set$id, method = "dense", error = NA_character_, secs = NA_real_,
                     stringsAsFactors = FALSE)
  if (m == 0) { base$error <- "all zero"; base$secs <- 0; return(list(row = base, par = NULL)) }
  tb <- table(y); yu <- as.numeric(names(tb)); w <- as.numeric(tb)
  ep <- egpd:::degpd1_ep_cpp
  inner <- function(B, d, st) {
    fn <- function(p) {
      v <- sum(w * ep(yu, B, d, rep(p[1], length(yu)), rep(p[2], length(yu)), 0L)[, 1])
      if (is.finite(v)) v else 1e300
    }
    gr <- function(p) {
      A <- ep(yu, B, d, rep(p[1], length(yu)), rep(p[2], length(yu)), 1L)
      g <- c(sum(w * A[, 3]), sum(w * A[, 4])); g[!is.finite(g)] <- 0; g
    }
    best <- NULL
    for (s in st) {
      r <- try(stats::optim(s, fn, gr, method = "BFGS", control = list(maxit = 500, reltol = 1e-14)),
               silent = TRUE)
      if (inherits(r, "try-error")) next
      if (is.null(best) || r$value < best$value) best <- r
    }
    best
  }
  fresh <- function(M) c(log(M / max(mean(y), 0.5)), 0)
  xb <- seq(-30, 36, by = 0.2)
  xa <- seq(-30, log(1e6 * (m + 1)), by = 0.2)
  pts <- c(lapply(rev(xb), function(x) list(side = "below", x = x)), list(list(side = "knot", x = NA)),
           lapply(xa, function(x) list(side = "above", x = x)))
  map <- function(p) if (p$side == "below") list(B = m, d = stats::plogis(p$x)) else
    if (p$side == "above") list(B = m + 1, d = exp(p$x)) else list(B = m + 1, d = 0)
  ## sweep from the knot outwards on both sides
  kn <- which(vapply(pts, `[[`, "", "side") == "knot")
  val <- rep(NA_real_, length(pts)); par <- vector("list", length(pts))
  kp <- inner(m + 1, 0, list(fresh(m + 1), c(0, 0), c(-1, 1), c(1, -1)))
  val[kn] <- kp$value; par[[kn]] <- kp$par
  for (dirn in c(-1, 1)) {
    prev <- kp$par; k <- kn + dirn; cnt <- 0L
    while (k >= 1 && k <= length(pts)) {
      mp <- map(pts[[k]]); M <- mp$B + mp$d
      st <- list(prev, prev + c(log(M) - log(m + 1), 0))
      cnt <- cnt + 1L
      if (cnt %% 10L == 0L) st <- c(st, list(fresh(M)))
      r <- inner(mp$B, mp$d, st)
      if (!is.null(r)) { val[k] <- r$value; par[[k]] <- r$par; if (r$value < 1e299) prev <- r$par }
      k <- k + dirn
    }
  }
  j <- which.min(val)
  best <- list(f = val[j], p = pts[[j]], par = par[[j]])
  ## Brent refinement in the side coordinate around an interior grid minimum
  if (pts[[j]]$side != "knot" && j > 1 && j < length(pts) &&
      pts[[j - 1]]$side == pts[[j]]$side && pts[[j + 1]]$side == pts[[j]]$side) {
    side <- pts[[j]]$side; warm <- par[[j]]
    pf <- function(x) {
      mp <- map(list(side = side, x = x))
      r <- inner(mp$B, mp$d, list(warm, par[[j]]))
      if (!is.null(r) && r$value < 1e299) warm <<- r$par
      if (is.null(r)) 1e300 else r$value
    }
    br <- stats::optimize(pf, sort(c(pts[[j - 1]]$x, pts[[j + 1]]$x)), tol = 1e-10)
    if (br$objective < best$f) {
      mp <- map(list(side = side, x = br$minimum))
      r <- inner(mp$B, mp$d, list(warm, par[[j]]))
      best <- list(f = r$value, p = list(side = side, x = br$minimum), par = r$par)
    }
  }
  mp <- map(best$p)
  edge <- j == 1L || j == length(pts)
  base$secs <- proc.time()[["elapsed"]] - t0
  base$penalty <- 0; base$branch <- best$p$side; base$attained <- !edge
  base$evals <- NA_integer_; base$invalid <- 0L
  n <- length(y)
  list(row = base, par = list(B = rep(mp$B, n), d = rep(mp$d, n), la = rep(best$par[1], n),
                              lk = rep(best$par[2], n), sigma = rep((mp$B + mp$d) / exp(best$par[1]), n),
                              xi = rep(-exp(-best$par[1]), n), kappa = rep(exp(best$par[2]), n)),
       f = best$f)
}

stage_fit <- function() {
  label <- get_arg("label", "current")
  ns <- load_egpd(get_arg("lib"))
  cnt <- install_counter(ns)
  dat <- readRDS(file.path(out_dir, "datasets.rds"))
  sets <- dat$sets
  for (k in seq_along(sets)) sets[[k]]$design <- dat$jobs$design[k]
  do_one <- function(set) {
    res <- list()
    e <- fit_egpd(set, if (label == "current") "egpd" else "egpd_baseline", cnt)
    efit <- e$fit; e$fit <- NULL
    res$egpd <- e
    if (label == "current") {
      if (!is.null(efit))
        res$nm <- tryCatch(fit_nm(set, efit), error = function(err) list(row = data.frame(
          id = set$id, method = "nm", error = conditionMessage(err), secs = NA_real_)))
      if (set$design %in% c("grid", "knot", "degen", "allzero", "kcov")) res$profile <- fit_profile(set)
      res$activeset <- fit_activeset(set)
      res$C2 <- fit_activeset(set, "C2")
      if (set$design %in% c("grid", "knot", "degen", "allzero"))
        res$dense <- tryCatch(fit_dense(set), error = function(err) list(row = data.frame(
          id = set$id, method = "dense", error = conditionMessage(err), secs = NA_real_)))
    }
    res
  }
  ord <- order(-vapply(sets, function(s) nrow(s$d), 0))
  t0 <- Sys.time()
  out <- parallel::mclapply(sets[ord], function(s) tryCatch(do_one(s), error = function(e)
    list(fatal = conditionMessage(e), id = s$id)), mc.cores = cores, mc.preschedule = FALSE)
  out <- out[order(ord)]
  saveRDS(out, file.path(out_dir, sprintf("fits-%s.rds", label)))
  cat(sprintf("%s: %d data sets in %.1f min\n", label, length(out),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}

## ---------------------------------------------------------------------------------
## summaries
## ---------------------------------------------------------------------------------
metrics <- function(set, par, method) {
  y <- set$d$y; n <- length(y)
  tr <- set$truth; te <- set$test
  ## log-likelihood under the current exact kernel
  if (!is.null(par$B)) {
    par$B <- rep_len(par$B, n); par$d <- rep_len(par$d, n)
    ep <- egpd:::degpd1_ep_cpp
    nll <- ep(y, par$B, par$d, par$la, par$lk, 0L)[, 1]
    ll <- -sum(nll)
    lpt <- -ep(te$y, par$B[te$row], par$d[te$row], par$la[te$row], par$lk[te$row], 0L)[, 1]
    Mhat <- par$B + par$d
  } else {
    ll <- ll_rows(y, par$sigma, par$xi, par$kappa)
    lpt <- ddiscegpd(te$y, sigma = par$sigma[te$row], xi = par$xi[te$row],
                     kappa = par$kappa[te$row], type = 1, log = TRUE)
    Mhat <- ifelse(par$xi < 0, -par$sigma / par$xi, Inf)
  }
  ltrue <- ddiscegpd(te$y, sigma = tr$sigma[te$row], xi = tr$xi[te$row], kappa = tr$kappa[te$row],
                     type = 1, log = TRUE)
  imp <- !is.finite(lpt)
  ex <- vapply(c(0.9, 0.99), function(p) {
    u <- qdiscegpd(p, sigma = tr$sigma, xi = tr$xi, kappa = tr$kappa, type = 1)
    pt <- pdiscegpd(u, sigma = tr$sigma, xi = tr$xi, kappa = tr$kappa, type = 1, lower.tail = FALSE)
    ph <- pdiscegpd(u, sigma = par$sigma, xi = par$xi, kappa = par$kappa, type = 1, lower.tail = FALSE)
    if (sum(pt) > 0) mean(ph) / mean(pt) else NA_real_
  }, 0)
  Mt <- tr$M
  data.frame(logLik = ll, impossible.rate = mean(imp),
             logscore.excess = mean(ltrue[!imp] - lpt[!imp]),
             exc90.ratio = ex[1], exc99.ratio = ex[2],
             M.hat = stats::median(Mhat), M.true = stats::median(Mt),
             M.relerr = if (all(is.finite(Mt))) stats::median((Mhat - Mt) / Mt) else NA_real_,
             bounded = all(par$xi < 0), xi.hat = stats::median(par$xi))
}

stage_summarise <- function() {
  load_egpd(get_arg("lib-current", get_arg("lib")))
  dat <- readRDS(file.path(out_dir, "datasets.rds"))
  jobs <- dat$jobs; sets <- dat$sets
  for (k in seq_along(sets)) sets[[k]]$design <- jobs$design[k]
  fc <- readRDS(file.path(out_dir, "fits-current.rds"))
  fb <- if (file.exists(file.path(out_dir, "fits-baseline.rds")))
    readRDS(file.path(out_dir, "fits-baseline.rds")) else NULL
  rows <- list()
  for (k in seq_along(sets)) {
    set <- sets[[k]]
    res <- fc[[k]]
    if (!is.null(fb)) res$egpd_baseline <- fb[[k]]$egpd
    if (!is.null(res$fatal)) {
      rows[[length(rows) + 1L]] <- data.frame(id = set$id, method = "fatal", error = res$fatal)
      next
    }
    for (nm in setdiff(names(res), c("fatal", "id"))) {
      r <- res[[nm]]
      row <- r$row
      if (!is.null(r$par)) {
        mt <- metrics(set, r$par, nm)
        row <- cbind(row, mt)
        row$pen.logLik <- row$logLik - row$penalty
      }
      rows[[length(rows) + 1L]] <- row
    }
  }
  all_cols <- unique(unlist(lapply(rows, names)))
  rows <- lapply(rows, function(r) { for (cc in setdiff(all_cols, names(r))) r[[cc]] <- NA; r[all_cols] })
  tab <- do.call(rbind, rows)
  tab <- merge(jobs, tab, by = "id")
  ## samples of zeros only (endpoint and shapes not identifiable) are summarised apart
  mx <- vapply(sets, function(st) max(st$d$y), 0)
  tab$m <- mx[match(tab$id, jobs$id)]
  ## gaps: to the best value of any unrestricted method, and to the best xi < 0 value
  unres <- c("egpd", "egpd_baseline", "nm", "profile", "activeset", "dense")
  best <- tapply(ifelse(tab$method %in% unres, tab$pen.logLik, NA), tab$id, max, na.rm = TRUE)
  negv <- ifelse(tab$method %in% c("profile", "activeset", "dense") |
                   (tab$method %in% c("egpd", "egpd_baseline", "nm") & tab$bounded %in% TRUE),
                 tab$pen.logLik, NA)
  bestneg <- tapply(negv, tab$id, max, na.rm = TRUE)
  tab$gap <- as.numeric(best[as.character(tab$id)]) - tab$pen.logLik
  tab$gap.neg <- as.numeric(bestneg[as.character(tab$id)]) - tab$pen.logLik
  tab$gap[!is.finite(tab$gap)] <- NA; tab$gap.neg[!is.finite(tab$gap.neg)] <- NA
  saveRDS(tab, file.path(out_dir, "results-table.rds"))
  smry <- summarise_table(tab)
  saveRDS(smry, summary_file)
  cat("wrote", summary_file, "\n")
  print(smry$overall, digits = 3)
}

summarise_table <- function(tab) {
  meth <- c("egpd_baseline", "egpd", "nm", "profile", "activeset", "C2", "dense")
  q <- function(v, p) if (all(is.na(v))) NA_real_ else unname(stats::quantile(v, p, na.rm = TRUE))
  per <- function(d) {
    do.call(rbind, lapply(intersect(meth, unique(d$method)), function(mm) {
      s <- d[d$method == mm, ]
      ok <- is.na(s$error) & is.finite(s$pen.logLik)
      neg <- mm %in% c("profile", "activeset", "dense", "C2")
      g <- if (neg) s$gap.neg[ok] else s$gap[ok]
      data.frame(method = mm, fits = nrow(s), failed = sum(!ok),
                 gap.median = q(g, 0.5), gap.gt.1e3 = mean(g > 1e-3, na.rm = TRUE),
                 gap.gt.1 = mean(g > 1, na.rm = TRUE), gap.max = suppressWarnings(max(g, na.rm = TRUE)),
                 invalid.evals = sum(s$invalid, na.rm = TRUE),
                 fits.with.invalid = sum(s$invalid > 0, na.rm = TRUE),
                 secs.median = q(s$secs, 0.5), secs.total = sum(s$secs, na.rm = TRUE),
                 not.attained = if ("attained" %in% names(s)) sum(s$attained %in% FALSE) else NA,
                 not.verified.local = if (mm %in% c("activeset", "C2")) sum(s$local.optimum[ok] %in% FALSE) else NA,
                 impossible.rate = mean(s$impossible.rate[ok], na.rm = TRUE),
                 fits.calling.heldout.impossible = mean(s$impossible.rate[ok] > 0, na.rm = TRUE),
                 logscore.excess = q(s$logscore.excess[ok], 0.5),
                 exc99.ratio = q(s$exc99.ratio[ok], 0.5),
                 M.relerr.median = q(s$M.relerr[ok & s$xi < 0], 0.5),
                 M.abs.relerr.median = q(abs(s$M.relerr[ok & s$xi < 0]), 0.5),
                 unbounded.when.xi.neg = mean(!s$bounded[ok & s$xi < 0], na.rm = TRUE))
    }))
  }
  zero <- tab[tab$m == 0, ]
  all_zero <- do.call(rbind, lapply(intersect(meth, unique(zero$method)), function(mm) {
    s <- zero[zero$method == mm, ]
    data.frame(method = mm, samples = nrow(s),
               reported.all.zero = sum(s$status %in% "all_zero" | s$error %in% "all zero"),
               returned.fit = sum(is.na(s$error) & !s$status %in% "all_zero"),
               converged.code.0 = sum(s$convergence %in% 0L),
               median.xi.hat = q(s$xi.hat, 0.5))
  }))
  tab <- tab[tab$m > 0, ]
  overall <- per(tab)
  by_design <- lapply(split(tab, tab$design), per)
  grid <- tab[tab$design == "grid", ]
  by_xi <- lapply(split(grid, grid$xi), per)
  by_n <- lapply(split(grid, grid$n), per)
  by_frac <- lapply(split(grid[grid$xi < 0, ], grid$frac[grid$xi < 0]), per)
  ## baseline vs current for the existing optimizer, paired by data set
  pb <- merge(tab[tab$method == "egpd_baseline", c("id", "design", "xi", "pen.logLik", "secs", "invalid", "error")],
              tab[tab$method == "egpd", c("id", "pen.logLik", "secs", "invalid", "error")],
              by = "id", suffixes = c(".baseline", ".current"))
  d <- pb$pen.logLik.current - pb$pen.logLik.baseline
  paired <- data.frame(pairs = nrow(pb), both.ok = sum(is.finite(d)),
                       current.better.1e6 = sum(d > 1e-6, na.rm = TRUE),
                       baseline.better.1e6 = sum(d < -1e-6, na.rm = TRUE),
                       max.current.gain = suppressWarnings(max(d, na.rm = TRUE)),
                       max.baseline.gain = suppressWarnings(max(-d, na.rm = TRUE)),
                       invalid.baseline = sum(pb$invalid.baseline, na.rm = TRUE),
                       invalid.current = sum(pb$invalid.current, na.rm = TRUE),
                       secs.baseline = sum(pb$secs.baseline, na.rm = TRUE),
                       secs.current = sum(pb$secs.current, na.rm = TRUE),
                       nonzero.pairs = sum(pb$id %in% tab$id))
  list(overall = overall, all_zero = all_zero, by_design = by_design, by_xi = by_xi, by_n = by_n, by_frac = by_frac,
       paired = paired, paired.by.design = tapply(d, pb$design, function(v)
         c(n = length(v), current.better = sum(v > 1e-6, na.rm = TRUE),
           baseline.better = sum(v < -1e-6, na.rm = TRUE))),
       n.datasets = length(unique(tab$id)),
       errors = unique(tab[!is.na(tab$error), c("method", "error")]),
       created = Sys.time(), quick = quick)
}

switch(stage,
  data = stage_data(),
  fit = stage_fit(),
  summarise = stage_summarise(),
  all = {
    rs <- file.path(R.home("bin"), "Rscript")
    pass <- function(...) c(script, ..., paste0("--out=", out_dir), paste0("--cores=", cores),
                            if (quick) "--quick")
    lc <- get_arg("lib-current", ""); lb <- get_arg("lib-baseline", "")
    run <- function(a) { st <- system2(rs, a); if (st != 0) stop("stage failed: ", paste(a, collapse = " ")) }
    run(pass("--stage=data", paste0("--lib=", lc)))
    run(pass("--stage=fit", "--label=current", paste0("--lib=", lc)))
    if (nzchar(lb)) run(pass("--stage=fit", "--label=baseline", paste0("--lib=", lb)))
    run(pass("--stage=summarise", paste0("--lib=", lc), paste0("--summary=", summary_file)))
  },
  stop("unknown --stage"))
