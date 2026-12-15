#!/usr/bin/env Rscript
# Real-data fits for vignettes/degpd-endpoint.Rmd: the bounded-tail DEGPD (model 1)
# with a smooth endpoint, unrestricted and with shape.restriction = "C2", next to the
# signed-shape egpd() fit, on one penalised objective (the smoothing parameters of the
# egpd() fit are held fixed for every fit).
#
# Series:
#   malaria   national malaria counts for Colombia (the package data set
#             malaria_colombia), cases ~ s(t, k = 16) + s(season, bs = "cc", k = 8);
#   others    optional: OpenDengue weekly national dengue counts (Mexico, Philippines)
#             and Project Tycho national gonorrhoea counts, with
#             cases ~ s(t, k = 10) + s(season, bs = "cc", k = 6). These data are not
#             shipped with egpd; give --others=<dir> holding files egpd__<NAME>.rds,
#             each a list with the data frame `d`, the formula `form` and the egpd()
#             fit `fit` (identity shape link, restarts = TRUE, knots season = c(0, 1)).
#
# Usage, from the package root:
#   Rscript vignettes/precompute/degpd-endpoint-realdata.R [--lib=<library>]
#       [--others=<dir>] [--cores=4] [--out=vignettes/degpd-endpoint-realdata.rds]

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default = NULL) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) sub(paste0("^--", name, "="), "", hit[[length(hit)]]) else default
}
cores <- as.integer(get_arg("cores", "4"))
if (.Platform$OS.type == "windows") cores <- 1L
out <- get_arg("out", file.path("vignettes", "degpd-endpoint-realdata.rds"))
lib <- get_arg("lib")
if (is.null(lib)) pkgload::load_all(".", quiet = TRUE) else
  suppressPackageStartupMessages(library(egpd, lib.loc = lib))
kn <- list(season = c(0, 1))

quiet <- function(expr) {
  w <- character()
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  attr(v, "warnings") <- unique(w)
  v
}

series <- list(malaria = function() {
  d <- egpd::malaria_colombia
  form <- cases ~ s(t, k = 16) + s(season, bs = "cc", k = 8)
  fit <- quiet(egpd(list(lsigma = form, xi = ~ 1, lkappa = ~ 1), d, family = "degpd",
                    degpd.args = list(m = 1, link = "identity"), knots = kn, restarts = TRUE))
  list(d = d, form = form, fit = fit)
})
others <- get_arg("others")
if (!is.null(others)) for (nm in c("MEXICO", "PHILIPPINES", "GONORRHEA")) {
  f <- file.path(others, sprintf("egpd__%s.rds", nm))
  if (file.exists(f)) series[[nm]] <- local({ ff <- f; function() readRDS(ff)[c("d", "form", "fit")] })
}

summ_as <- function(f, secs) {
  list(pen.logLik = f$pen.logLik, logLik = f$logLik, attained = isTRUE(f$attained),
       a = range(f$params$a), xi = range(f$params$xi), n.active = sum(f$active$rows),
       active.y = if (nrow(f$active)) f$active$y else numeric(),
       local.optimum = isTRUE(f$stationarity$local.optimum),
       max.probe = f$stationarity$max.increase, infeasible = f$convergence$infeasible.evaluations,
       restrictions = f$restrictions$model, starts = f$starts, secs = secs,
       M.range = range(f$params$M), binding = isTRUE(f$restriction.binding), notes = f$notes)
}

one <- function(nm) {
  s <- series[[nm]]()
  z <- s$fit; d <- s$d; form <- s$form
  xi <- as.numeric(predict(z, type = "response")$shape[1])
  res <- list(series = nm, n = nrow(d), m = max(d[[all.vars(form)[1]]]),
              egpd = list(xi = xi, logLik = as.numeric(z$logLik),
                          pen.logLik = egpd:::.pen_loglik(z), sp = z$sp,
                          nonregular = !is.null(z$nonregular)))
  ## start the endpoint fits from the egpd() fit when it has a negative shape
  st <- NULL
  if (xi < 0) {
    ld <- z$likdata; b <- as.vector(z$coefficients)
    st <- list(lM = b[ld$idpars == 1], la = log(-1 / xi), lkappa = b[ld$idpars == 3])
    st$lM[1] <- st$lM[1] + log(-1 / xi)
  }
  fm <- list(lM = form, la = ~ 1, lkappa = ~ 1)
  t0 <- proc.time()[["elapsed"]]
  fu <- quiet(degpd_endpoint(fm, d, sp = z$sp, knots = kn, method = "active-set", start = st,
                             control = list(explore = 100L, nrand = 40L)))
  res$unrestricted <- summ_as(fu, proc.time()[["elapsed"]] - t0)
  t0 <- proc.time()[["elapsed"]]
  fc <- quiet(degpd_endpoint(fm, d, sp = z$sp, knots = kn, method = "active-set", start = st,
                             shape.restriction = "C2", control = list(explore = 100L, nrand = 40L)))
  res$C2 <- summ_as(fc, proc.time()[["elapsed"]] - t0)
  ## the fitted endpoint curves (for a figure)
  res$curves <- data.frame(t = d$t, y = d[[all.vars(form)[1]]], M.unrestricted = fu$params$M,
                           M.C2 = fc$params$M, side.unrestricted = fu$params$side)
  res
}
r <- parallel::mclapply(names(series), function(nm) tryCatch(one(nm), error = function(e)
  list(series = nm, error = conditionMessage(e))), mc.cores = cores, mc.preschedule = FALSE)
names(r) <- names(series)
tab <- do.call(rbind, lapply(r, function(x) {
  if (!is.null(x$error)) return(data.frame(series = x$series, error = x$error))
  data.frame(series = x$series, n = x$n, m = x$m,
             egpd.xi = x$egpd$xi, egpd.pen.logLik = x$egpd$pen.logLik,
             unres.pen.logLik = x$unrestricted$pen.logLik, unres.a = x$unrestricted$a[1],
             unres.xi = x$unrestricted$xi[1], unres.active = x$unrestricted$n.active,
             C2.pen.logLik = x$C2$pen.logLik, C2.a = x$C2$a[1], C2.xi = x$C2$xi[1],
             C2.active = x$C2$n.active, C2.local = x$C2$local.optimum,
             C2.attained = x$C2$attained, C2.binding = x$C2$binding, error = NA_character_)
}))
rownames(tab) <- NULL
saveRDS(list(table = tab, fits = lapply(r, function(x) x[setdiff(names(x), "starts")]),
             created = Sys.time()), out)
print(tab, digits = 6)
cat("wrote", out, "\n")
