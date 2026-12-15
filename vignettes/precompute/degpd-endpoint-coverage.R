#!/usr/bin/env Rscript
# Coverage of profile-likelihood intervals for the common endpoint M of a
# bounded-tail DEGPD (model 1), at and near integer endpoints. Precomputes the
# coverage table of vignettes/degpd-endpoint.Rmd.
#
# For each scenario (true M = 10 + fraction, a = -1/xi, kappa = 1, n = 200) samples are
# simulated, fitted by degpd_endpoint(), and 95% intervals for M computed by
# confint(): with the chi-squared(1) critical value (every scenario), and with a
# critical value calibrated by a parametric bootstrap with full refitting (a subset of
# scenarios, fewer replicates). A replicate whose fit or interval fails counts as not
# covering. Coverage is reported with its Monte Carlo standard error, with the rate of
# failures, of estimates at the knot M = m + 1, of lower bounds at the feasibility
# boundary and of unbounded upper bounds, and the median interval length.
#
# Usage, from the package root:
#   Rscript vignettes/precompute/degpd-endpoint-coverage.R [--lib=<library>] [--cores=8]
#       [--out=vignettes/degpd-endpoint-coverage.rds] [--quick]
# Without --lib the package is loaded from the source tree (pkgload::load_all). The
# full run takes about 40 minutes on 8 cores.

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default = NULL) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) sub(paste0("^--", name, "="), "", hit[[length(hit)]]) else default
}
quick <- "--quick" %in% args
cores <- as.integer(get_arg("cores", "8"))
if (.Platform$OS.type == "windows") cores <- 1L
out <- get_arg("out", if (quick) "degpd-endpoint-coverage-quick.rds" else
  file.path("vignettes", "degpd-endpoint-coverage.rds"))
lib <- get_arg("lib")
if (is.null(lib)) pkgload::load_all(".", quiet = TRUE) else
  suppressPackageStartupMessages(library(egpd, lib.loc = lib))

n <- 200
chisq_sc <- expand.grid(frac = c(0, 1e-4, 0.01, 0.5, 0.99), xi = c(-0.5, -1.25))
boot_sc <- expand.grid(frac = c(0, 0.5), xi = c(-0.5, -1.25))
R_chisq <- if (quick) 4 else 300
R_boot <- if (quick) 2 else 100
nboot <- if (quick) 9 else 99

one <- function(M, xi, seed, calibration) {
  set.seed(seed)
  d <- data.frame(y = rdiscegpd(n, sigma = -xi * M, xi = xi, kappa = 1, type = 1))
  res <- tryCatch({
    fit <- degpd_endpoint(list(la = y ~ 1, lkappa = ~ 1), d, compare = FALSE)
    if (!identical(fit$status, "fitted")) stop("no fit: ", fit$status)
    ci <- if (calibration == "chisq") confint(fit) else
      confint(fit, calibration = "bootstrap", data = d, nboot = nboot, seed = seed + 1e6)
    data.frame(failed = FALSE, m = fit$m, Mhat = fit$selected$M, attained = fit$selected$attained,
               at.knot = ci$estimate.at.knot, lower = ci$lower, upper = ci$upper,
               lower.boundary = ci$lower.at.boundary, upper.unbounded = ci$upper.unbounded,
               crit = ci$crit, boot.failed = if (is.null(ci$boot)) NA else ci$boot$failed,
               covered = ci$lower <= M && M <= ci$upper, msg = NA_character_)
  }, error = function(e) data.frame(failed = TRUE, m = max(d$y), Mhat = NA, attained = NA,
                                    at.knot = NA, lower = NA, upper = NA, lower.boundary = NA,
                                    upper.unbounded = NA, crit = NA, boot.failed = NA,
                                    covered = FALSE, msg = conditionMessage(e)))
  res
}

jobs <- rbind(
  do.call(rbind, lapply(seq_len(nrow(chisq_sc)), function(i)
    data.frame(frac = chisq_sc$frac[i], xi = chisq_sc$xi[i], rep = seq_len(R_chisq),
               calibration = "chisq"))),
  do.call(rbind, lapply(seq_len(nrow(boot_sc)), function(i)
    data.frame(frac = boot_sc$frac[i], xi = boot_sc$xi[i], rep = seq_len(R_boot),
               calibration = "bootstrap"))))
## the same samples for both calibrations (seed from scenario and replicate)
jobs$seed <- 1e5 * match(paste(jobs$frac, jobs$xi), unique(paste(jobs$frac, jobs$xi))) + jobs$rep
t0 <- Sys.time()
ord <- order(jobs$calibration != "bootstrap")       # long jobs first
res <- parallel::mclapply(ord, function(k) {
  j <- jobs[k, ]
  cbind(j, one(10 + j$frac, j$xi, j$seed, j$calibration))
}, mc.cores = cores, mc.preschedule = FALSE)
res <- do.call(rbind, res[order(ord)])
smry <- do.call(rbind, lapply(split(res, list(res$calibration, res$xi, res$frac), drop = TRUE), function(s) {
  cov <- mean(s$covered)
  data.frame(calibration = s$calibration[1], xi = s$xi[1], a = -1 / s$xi[1], M = 10 + s$frac[1],
             reps = nrow(s), failed = sum(s$failed), coverage = cov,
             mc.se = sqrt(cov * (1 - cov) / nrow(s)),
             at.knot = mean(s$at.knot, na.rm = TRUE),
             lower.boundary = mean(s$lower.boundary, na.rm = TRUE),
             upper.unbounded = mean(s$upper.unbounded, na.rm = TRUE),
             median.length = stats::median(pmin(s$upper, 1e6) - s$lower, na.rm = TRUE),
             median.crit = stats::median(s$crit, na.rm = TRUE),
             boot.failed = sum(s$boot.failed, na.rm = TRUE))
}))
smry <- smry[order(smry$calibration, smry$xi, smry$M), ]
rownames(smry) <- NULL
saveRDS(list(summary = smry, replicates = res, n = n, nboot = nboot, quick = quick,
             minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")), created = Sys.time()),
        out)
print(smry, digits = 3)
cat("wrote", out, "\n")
