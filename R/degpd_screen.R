#' Screen a DEGPD model's shape with fits at fixed shapes
#'
#' Fits a DEGPD model (\code{\link{egpd}}, \code{family = "degpd"}) with its shape held
#' fixed at a few values and compares them. Those fits are regular and quick: with
#' \eqn{\xi}{xi} fixed above -1 the scale cannot pin the support endpoint
#' \eqn{\sigma/|\xi|}{sigma/|xi|} to the counts. The screen answers two questions.
#'
#' \strong{Before a free-shape fit}: does a negative shape beat \eqn{\xi = 0}{xi = 0}
#' (\code{bounded})? Then the data favour a bounded tail, the case in which free-shape
#' fits run into trouble: with a flexible scale the fitted endpoint can follow the
#' largest counts into the non-regular corner of the likelihood (\code{nonregular} in
#' \code{\link{egpd}}), a lower bound on the shape (\code{degpd.args$xi.min}) can hold
#' the fit, or the optimiser can stop at a local optimum. On 25 OpenDengue weekly dengue
#' series (smooth trend plus cyclic season on the log scale), \eqn{\xi = -0.25}{xi =
#' -0.25} beat \eqn{\xi = 0}{xi = 0} by 4.9 to 78 REML units for each of the 14 series
#' whose free-shape fits were unstable (hundreds of divergent transitions in a Stan
#' version of the model), and lost by 2.3 to 111 units for each of the 11 stable ones.
#' A bounded tail is no failure by itself, though: simulated, correctly specified
#' bounded tails (\eqn{\xi}{xi} = -0.2 or -0.4, a smooth scale with 5 basis functions,
#' 400 counts) were flagged too, and their free-shape REML fits were accurate. So
#' \code{bounded} says the free fit needs checking, not that it failed.
#'
#' \strong{After a free-shape fit} (argument \code{fit}): did it reach its optimum? The
#' screen refits the model with the shape held at the free fit's estimate
#' \eqn{\hat\xi}{xi_hat} (one more fit) and makes two like-for-like comparisons:
#' \itemize{
#'   \item \code{beaten}: a shape on the grid has a criterion lower than the refit's by more
#'     than \code{tol.fit}, so the free fit is not at the optimum over the shape;
#'   \item \code{short}: the refit's log-likelihood exceeds the free fit's by more than
#'     \code{tol.fit}, so with its own shape the free fit had not finished optimising the
#'     other parameters.
#' }
#' The free fit is also reported as unreliable when it is non-regular (\code{nonregular})
#' or its shape is on a lower bound \code{degpd.args$xi.min}. On 73 weekly and monthly
#' series (25 OpenDengue countries, 15 climate-ladder cells, 33 Project Tycho diseases;
#' a smooth trend plus a cyclic season), the checks flagged three free fits, with
#' \code{tol.fit} anywhere from 1 to 3: a monthly malaria series whose free fit at
#' \eqn{\xi = -0.116}{xi = -0.116}, with no other warning, gained 36 log-likelihood units
#' when refitted at its own shape and was beaten by \eqn{\xi = -0.5}{xi = -0.5}; and two
#' dengue series with free fits near \eqn{\xi = -0.8}{xi = -0.8}, endpoints within 0.2\%
#' of a count, beaten by \eqn{\xi = -0.5}{xi = -0.5} by about 4 REML units. The free
#' fit's own REML criterion is not compared with the grid directly: it carries the
#' Laplace term of the shape coefficient (\code{laplace}; 0.9 to 4.3 units on the other 72
#' series), which flagged 21 sound fits with \eqn{\xi \approx 0}{xi near 0}. Nor is the
#' log-likelihood: a fixed-shape fit with more effective degrees of freedom can have a
#' higher one without the free fit having stopped short (two false alarms, and both
#' \eqn{\xi \approx -0.8}{xi near -0.8} fits missed, on the same 73 series). The check needs
#' one shape for every row above -1; otherwise \code{checked} is \code{FALSE} and
#' \code{reliable} is \code{NA} unless the fit is non-regular or on a bound.
#'
#' The screen says which fits not to trust, not how to fix them. Options are to bound
#' the shape (\code{degpd.args = list(xi.min = -0.5)}), to report the profile of the
#' criterion over a grid of fixed shapes, or to change the mean model (on the dengue
#' series, adding a time-by-season interaction made one series stable).
#'
#' @param formula a list of formulae as for \code{\link{egpd}} with
#'   \code{family = "degpd"}; the second, the shape's, is replaced by \code{~ 1}.
#' @param data a data frame.
#' @param xi the shape values to hold fixed, each above -1; 0 is added if absent.
#' @param degpd.args as for \code{\link{egpd}}; the identity shape link is used, and
#'   \code{xi.min} and \code{xi.max} are dropped.
#' @param fixed other parameters to hold fixed, as for \code{\link{egpd}}; not the
#'   shape.
#' @param fit optionally, a free-shape \code{egpd} fit of the same model and data, to
#'   check against the fixed-shape fits.
#' @param tol a negative shape whose criterion is lower than that at 0 by more than
#'   \code{tol} sets \code{bounded}.
#' @param tol.fit a grid shape whose criterion is lower than that of the refit at the free
#'   estimate by more than \code{tol.fit} sets \code{beaten}; a refit whose log-likelihood
#'   exceeds the free fit's by more than \code{tol.fit} sets \code{short}.
#' @param ... further arguments to \code{\link{egpd}}, such as \code{knots}.
#'
#' @return An object of class \code{"degpd_screen"}: a list with \code{table}, a data
#'   frame with one row per shape value (\code{xi}; \code{criterion}, the REML
#'   criterion \code{negREML}, or minus the log-likelihood for a model without
#'   smooths; \code{gain}, the criterion at 0 minus that at \code{xi}; \code{logLik};
#'   \code{df}; the endpoint \code{margin} of the fit, see \code{endpoint.margin} in
#'   \code{\link{egpd}}; and \code{convergence}); \code{criterion}, the name of the
#'   criterion; \code{best}, the shape value with the lowest criterion; \code{bounded},
#'   \code{TRUE} when a negative value beats 0 by more than \code{tol}; \code{fits},
#'   the fitted models; and, when \code{fit} is given, \code{free}, a list with the free
#'   fit's \code{shape} (its range over rows), \code{logLik}, \code{df}, \code{margin},
#'   \code{nonregular}, \code{on.bound}, \code{xi.hat} (its shape, when one for every
#'   row), \code{checked} (whether the refit at \code{xi.hat} was made) and
#'   \code{unchecked} (why not), \code{criterion.hat} and \code{logLik.hat} of that refit,
#'   \code{laplace} (the free fit's \code{negREML} less \code{criterion.hat}),
#'   \code{beaten}, \code{excess} (\code{criterion.hat} less the lowest criterion on the
#'   grid), \code{at} (the grid shape with that criterion), \code{short},
#'   \code{short.by} (\code{logLik.hat} less the free fit's log-likelihood),
#'   \code{refit}, and \code{reliable}: \code{FALSE} when any of \code{nonregular},
#'   \code{on.bound}, \code{beaten}, \code{short} holds, \code{NA} when the refit could
#'   not be checked, otherwise \code{TRUE}.
#'
#' @seealso \code{\link{egpd}}
#' @examples
#' \donttest{
#' set.seed(1)
#' d <- data.frame(x = runif(300))
#' d$y <- rdiscegpd(300, kappa = 1, sigma = exp(2 + d$x), xi = 0.2, type = 1)
#' f <- list(y ~ s(x, k = 5), ~ 1, ~ 1)
#' scr <- degpd_screen(f, d)          # before fitting
#' scr
#' z <- egpd(f, d, family = "degpd", degpd.args = list(link = "identity"))
#' degpd_screen(f, d, fit = z)        # check the free fit
#' }
#' @export
degpd_screen <- function(formula, data, xi = c(0, -0.25, -0.5), degpd.args = list(),
                         fixed = list(), fit = NULL, tol = 0, tol.fit = 2, ...) {
  if (!is.null(fit) && (!inherits(fit, "egpd") || !(as.vector(fit$family) %in% "degpd")))
    stop("`fit` must be an egpd() fit with family = \"degpd\"", call. = FALSE)
  if (!is.list(formula) || length(formula) < 2L)
    stop("`formula` must be a list of formulae, the second for the shape", call. = FALSE)
  if (!is.numeric(xi) || !length(xi) || any(!is.finite(xi)) || any(xi <= -1))
    stop("`xi` must be finite shape values above -1", call. = FALSE)
  dots <- list(...)
  bad <- intersect(names(dots), c("family", "inits", "restarts"))
  if (length(bad))
    stop("degpd_screen() sets ", paste0("`", bad, "`", collapse = ", "), " itself", call. = FALSE)
  if (length(fixed) && any(names(fixed) %in% c("xi", "lxi", "shape")))
    stop("`fixed` cannot hold the shape: degpd_screen() fixes it at each `xi`", call. = FALSE)
  xi <- sort(unique(c(0, xi)), decreasing = TRUE)
  form <- formula
  form[[2L]] <- ~ 1
  dargs <- degpd.args
  dargs$link <- "identity"
  dargs$xi.min <- NULL
  dargs$xi.max <- NULL
  fl <- formula[[1L]]
  y <- tryCatch(eval(fl[[2L]], data, environment(fl)), error = function(e) NULL)
  ymax <- if (is.numeric(y) && any(is.finite(y))) max(y, na.rm = TRUE) else NA_real_

  crit_of <- function(z) {
    r <- suppressWarnings(as.numeric(z$negREML))
    if (length(r) == 1L && is.finite(r)) c(r, 1) else c(-as.numeric(z$logLik), 0)
  }
  fit_at <- function(v) {
    ## the default start, and for a negative shape one whose endpoint sigma/|xi| is 1.5
    ## times the largest count (a start inside the support of every count)
    starts <- list(NULL)
    if (v < 0 && is.finite(ymax))
      starts[[2L]] <- c(log(abs(v) * 1.5 * (ymax + 1)), v, rep(0, length(form) - 2L))
    best <- NULL
    for (s0 in starts) {
      z <- tryCatch(suppressWarnings(do.call(egpd, c(list(form, data, family = "degpd",
                                                          degpd.args = dargs,
                                                          fixed = c(fixed, list(xi = v)),
                                                          inits = s0), dots))),
                    error = function(e) NULL)
      if (is.null(z) || !isTRUE(z$convergence == 0L) || !is.finite(crit_of(z)[1L]))
        next
      if (is.null(best) || crit_of(z)[1L] < crit_of(best)[1L])
        best <- z
    }
    best
  }
  fits <- lapply(xi, fit_at)
  names(fits) <- format(xi)
  ok <- !vapply(fits, is.null, logical(1))
  if (!ok[xi == 0])
    stop("degpd_screen(): the fit with the shape held at 0 did not converge", call. = FALSE)
  crit <- vapply(fits, function(z) if (is.null(z)) NA_real_ else crit_of(z)[1L], numeric(1))
  reml <- any(vapply(fits[ok], function(z) crit_of(z)[2L] == 1, logical(1)))
  tab <- data.frame(
    xi = xi, criterion = crit, gain = crit[xi == 0] - crit,
    logLik = vapply(fits, function(z) if (is.null(z)) NA_real_ else as.numeric(z$logLik), numeric(1)),
    df = vapply(fits, function(z) if (is.null(z) || is.null(z$df)) NA_real_ else sum(as.numeric(z$df)),
                numeric(1)),
    margin = vapply(fits, function(z)
      if (is.null(z) || is.null(z$endpoint.margin)) NA_real_ else z$endpoint.margin$margin, numeric(1)),
    convergence = vapply(fits, function(z) if (is.null(z)) NA_integer_ else as.integer(z$convergence),
                         integer(1)),
    row.names = NULL)
  neg <- tab$xi < 0 & is.finite(tab$gain)
  out <- list(table = tab, criterion = if (reml) "negREML" else "-logLik",
              best = tab$xi[which.min(tab$criterion)],
              bounded = any(tab$gain[neg] > tol), tol = tol, fits = fits)
  if (!is.null(fit))
    out$free <- .screen_free_fit(fit, tab, tol.fit, fit_at, crit_of)
  structure(out, class = "degpd_screen")
}

## The checks degpd_screen(fit = ) makes of a free-shape fit: non-regular, shape on a lower
## bound xi.min, and two against a refit with the shape held at the free estimate xi_hat
## (`refit`, the screen's own fixed-shape fitter). That refit is on the same footing as the
## fixed-shape grid in `tab`, so the comparisons are like for like:
##   beaten -- a grid shape has a criterion lower than the refit's by more than tol.fit: the
##             free fit is not at the optimum over the shape;
##   short  -- the refit's log-likelihood exceeds the free fit's by more than tol.fit: with
##             its own shape the free fit had not finished optimising the other parameters.
## The free fit's own negREML cannot be compared with the grid directly: it carries the
## Laplace term of the shape coefficient (reported as `laplace`), 0.9 to 4.3 units on 72 of
## 73 dengue, climate and Tycho series. Comparing log-likelihoods instead confounds the
## shape with smoothing (a fixed-shape fit with more effective degrees of freedom has a
## higher log-likelihood without the free fit having stopped short).
.screen_free_fit <- function(fit, tab, tol.fit, refit, crit_of) {
  sh <- tryCatch(.egpd_invlink(fit, names(fit)[2L], fit[[2L]]$fitted), error = function(e) NA_real_)
  xmin <- fit$likfns$xi.min
  on.bound <- !is.null(xmin) && xmin != 0 && isTRUE(min(sh) - xmin < 1e-3 * max(1, abs(xmin)))
  ll <- as.numeric(fit$logLik)
  nonreg <- !is.null(fit$nonregular)
  ## the refit needs one shape for every row, above -1
  xh <- if (all(is.finite(sh)) && diff(range(sh)) <= 1e-8 * max(1, abs(sh[1L]))) sh[1L] else NA_real_
  why.unchecked <- if (!is.finite(xh)) "the free fit's shape varies across rows"
                   else if (xh <= -1) "the free fit's shape is at or below -1"
  zh <- if (is.null(why.unchecked)) refit(xh)
  if (is.null(why.unchecked) && is.null(zh))
    why.unchecked <- "the refit with the shape held at the free estimate did not converge"
  crit.hat <- if (is.null(zh)) NA_real_ else crit_of(zh)[1L]
  ll.hat <- if (is.null(zh)) NA_real_ else as.numeric(zh$logLik)
  k <- which.min(tab$criterion)
  excess <- crit.hat - tab$criterion[k]
  short.by <- ll.hat - ll
  beaten <- isTRUE(excess > tol.fit)
  short <- isTRUE(short.by > tol.fit)
  nll <- suppressWarnings(as.numeric(fit$negREML))
  laplace <- if (!is.null(zh) && crit_of(zh)[2L] == 1 && length(nll) == 1L && is.finite(nll))
               nll - crit.hat else NA_real_
  reliable <- if (nonreg || on.bound || beaten || short) FALSE
              else if (!is.null(why.unchecked)) NA else TRUE
  list(shape = range(sh), logLik = ll,
       df = if (is.null(fit$df)) NA_real_ else sum(as.numeric(fit$df)),
       margin = if (is.null(fit$endpoint.margin)) NA_real_ else fit$endpoint.margin$margin,
       nonregular = nonreg, on.bound = on.bound, xi.hat = xh,
       checked = is.null(why.unchecked), unchecked = why.unchecked,
       criterion.hat = crit.hat, logLik.hat = ll.hat, laplace = laplace,
       beaten = beaten, excess = excess, at = tab$xi[k],
       short = short, short.by = short.by, tol.fit = tol.fit, reliable = reliable, refit = zh)
}

#' @param x a \code{degpd_screen} object
#' @rdname degpd_screen
#' @export
print.degpd_screen <- function(x, ...) {
  cat("DEGPD shape screen: fits with the shape held fixed (criterion ", x$criterion, ")\n\n",
      sep = "")
  tab <- x$table
  tab$criterion <- round(tab$criterion, 2)
  tab$gain <- round(tab$gain, 2)
  tab$logLik <- round(tab$logLik, 2)
  tab$margin <- signif(tab$margin, 3)
  print(tab, row.names = FALSE)
  cat("\n")
  if (isTRUE(x$bounded)) {
    k <- which(x$table$xi < 0 & x$table$gain > x$tol)
    k <- k[which.max(x$table$gain[k])]
    cat(sprintf(paste0("A negative shape beats xi = 0 (xi = %g, by %.3g): the data favour a ",
                       "bounded tail. Free-shape fits can fail there (non-regular corner, a ",
                       "bound on the shape, a local optimum); check one with ",
                       "degpd_screen(..., fit = ).\n"),
                x$table$xi[k], x$table$gain[k]))
  } else {
    cat("No negative shape beats xi = 0: no sign of a bounded tail.\n")
  }
  fr <- x$free
  if (!is.null(fr)) {
    cat(sprintf("\nFree-shape fit: xi %s, logLik %.2f, df %.1f, endpoint margin %.3g\n",
                if (diff(fr$shape) > 0) sprintf("%.3g to %.3g", fr$shape[1], fr$shape[2])
                else sprintf("= %.3g", fr$shape[1]), fr$logLik, fr$df, fr$margin))
    why <- c(if (fr$nonregular) "it is non-regular (see `nonregular`)",
             if (fr$on.bound) "its shape is on the lower bound degpd.args$xi.min",
             if (fr$beaten) sprintf(paste0("the fit with xi held at %g has a criterion %.3g lower ",
                                           "than with xi held at the free estimate %.3g, so the ",
                                           "free fit did not reach its optimum over the shape"),
                                    fr$at, fr$excess, fr$xi.hat),
             if (fr$short) sprintf(paste0("holding xi at the free estimate %.3g raises the ",
                                          "log-likelihood by %.3g, so the free fit did not ",
                                          "converge in its other parameters"),
                                   fr$xi.hat, fr$short.by))
    if (length(why))
      cat("Not reliable: ", paste(why, collapse = "; and "), ".\n", sep = "")
    else if (!isTRUE(fr$checked))
      cat("Regular and not on a bound, but not checked against the fixed-shape fits: ",
          fr$unchecked, ".\n", sep = "")
    else
      cat(sprintf(paste0("No fixed-shape fit beats it (by more than %g in the criterion, against ",
                         "a refit at xi = %.3g), it is regular and not on a bound.\n"),
                  fr$tol.fit, fr$xi.hat))
  }
  invisible(x)
}
