## Covariate-dependent endpoints for the negative-shape DEGPD (model 1):
## EXACT_ENDPOINT_BRIEF section 4, the constrained GAM solver behind
## degpd_endpoint(list(lM = ..., la = ..., lkappa = ...)).
##
## Model: log M_i = X_i beta (endpoint), log a_i = Z_i gamma (a = -1/xi), log kappa_i =
## W_i delta, with sigma_i = M_i/a_i and mgcv penalties on all three. For y_i > 0 the
## likelihood is finite only for X_i beta > log y_i (open linear constraints). Every row,
## zeros included, has one support switch, the hyperplane X_i beta = log(y_i + 1): below
## it the row contributes log S(y_i) (top count), above it log(S(y_i) - S(y_i + 1)).
## The objective is continuous across a switch, and in eta_i = X_i beta it is
##   h_i(eta) + c (gap_+)^a,   gap = M_i - y_i - 1,
## so the one-sided derivatives in eta_i differ by a jump J_i >= 0: +Inf for a_i < 1,
## kappa_i/S(y_i) for a_i = 1 and 0 for a_i > 1 (where the curvature diverges for a < 2).
## Every kink is convex in the negative log-likelihood. The solver is an active-set
## method on the switching hyperplanes:
##   * rows with identical (lM design row, offset, count) share a hyperplane ("group");
##   * active groups are held exactly on their hyperplane (evaluated with the exact gap
##     M_i - y_i = 1, never a rounded one), and Newton steps are taken in the null space
##     of their normals;
##   * a step is searched piecewise along its direction: switch times of the inactive
##     groups are sorted and grouped, trial steps stop strictly before the first
##     feasibility time, one-sided directional derivatives decide at each switch
##     whether to stop on it, cross it, or search inside the piece (Brent);
##   * at a stationary point of the reduced problem each active group's multiplier mu_k
##     (g_beta = sum mu_k X_k) must lie in [-J_k, 0]; otherwise the group is released to
##     the side that lowers the objective;
##   * the result is probed along tangent, release and random directions (finite
##     one-sided increments), and a feasible pattern search is used when the active-set
##     iteration fails or a probe improves.

## Design pieces of an egpd() likdata with three predictors (lM, la, lkappa).
.epv_design <- function(ld, amin = 0) {
  if (isTRUE(ld$duplicate == 1L)) stop("compact designs are not supported", call. = FALSE)
  X <- lapply(1:3, function(i) ld$X[[i]])
  y <- as.numeric(ld$y[, 1]); n <- length(y)
  off <- lapply(1:3, function(i) {
    o <- ld$offsets[[i]]
    if (length(o)) rep_len(as.numeric(o), n) else rep(0, n)
  })
  np <- length(ld$idpars)
  S <- ld$S
  if (is.null(S) || !length(S)) S <- matrix(0, np, np)
  id <- lapply(1:3, function(i) which(ld$idpars == i))
  ## switching hyperplanes: one per distinct (design row, offset, count), keyed exactly
  key <- do.call(paste, c(lapply(seq_len(ncol(X[[1]])), function(j) sprintf("%a", X[[1]][, j])),
                          list(sprintf("%a", off[[1]]), sprintf("%a", y), sep = "|")))
  ukey <- unique(key)
  grp <- match(key, ukey)
  rep1 <- match(seq_along(ukey), grp)
  lc1 <- log1p(y)
  lc0 <- ifelse(y > 0, log(y), -Inf)
  list(y = y, n = n, X = X, off = off, np = np, S = as.matrix(S), id = id,
       grp = grp, ng = length(ukey), rep = rep1, size = tabulate(grp, length(ukey)),
       Xg = X[[1]][rep1, , drop = FALSE], og = off[[1]][rep1], yg = y[rep1],
       lc1 = lc1, lc0 = lc0, lc1g = lc1[rep1], lc0g = lc0[rep1],
       amin = amin, m = max(y))
}

.epv_lp <- function(theta, D, i) drop(D$X[[i]] %*% theta[D$id[[i]]]) + D$off[[i]]
.epv_etag <- function(theta, D) drop(D$Xg %*% theta[D$id[[1]]]) + D$og
## log a from the la predictor: log a = eta, or log(a.min + exp(eta)) under a
## C2/C4 restriction (a > a.min)
.epv_la <- function(ea, amin) {
  if (amin > 0) log(amin) + log1p(exp(ea - log(amin))) else ea
}

## Per-row endpoint representation M_i = B_i + d_i with the gap formed exactly relative
## to the rounded predictor: d = c expm1(eta - log c) for the integer c = y or y + 1
## next to it. Rows of the groups in `snap` are on their switch, B = y + 1, d = 0.
.epv_rows <- function(etaM, D, snap_rows) {
  y <- D$y
  B <- y + 1; d <- numeric(length(y))
  up <- !snap_rows & etaM >= D$lc1
  d[up] <- B[up] * expm1(etaM[up] - D$lc1[up])
  lo <- !snap_rows & !up
  pos <- lo & y > 0
  B[pos] <- y[pos]
  d[pos] <- y[pos] * expm1(etaM[pos] - D$lc0[pos])
  z <- lo & y == 0
  d[z] <- expm1(etaM[z])
  list(B = B, d = d, infeasible = any(pos & !(d > 0)))
}

## Penalised NLL; deriv = 1 adds the gradient, deriv = 2 the Hessian. For each group in
## `A` (held on its switch) also the jump J of its one-sided derivative in eta and its
## left derivative.
.epv_eval <- function(theta, D, A = integer(), deriv = 0L, ctx = NULL) {
  if (!is.null(ctx)) ctx$nev <- ctx$nev + 1L
  snapg <- logical(D$ng); snapg[A] <- TRUE
  sr <- snapg[D$grp]
  etaM <- .epv_lp(theta, D, 1L); ea <- .epv_lp(theta, D, 2L); lk <- .epv_lp(theta, D, 3L)
  la <- .epv_la(ea, D$amin)
  R <- .epv_rows(etaM, D, sr)
  pen <- 0.5 * sum(theta * drop(D$S %*% theta))
  out <- list(f = Inf, nll = Inf, pen = pen, feasible = !R$infeasible)
  if (R$infeasible || any(!is.finite(c(R$d, la, lk)))) {
    if (!is.null(ctx)) {
      if (R$infeasible) ctx$ninfeasible <- ctx$ninfeasible + 1L else ctx$nonfinite <- ctx$nonfinite + 1L
    }
    return(out)
  }
  Am <- degpd1_ep_cpp(D$y, R$B, R$d, la, lk, if (deriv > 0) 2L else 0L)
  nll <- sum(Am[, 1])
  if (!is.finite(nll)) {
    if (!is.null(ctx)) ctx$nonfinite <- ctx$nonfinite + 1L
    return(out)
  }
  out$f <- nll + pen; out$nll <- nll
  if (deriv > 0) {
    M <- R$B + R$d
    gM <- M * Am[, 2]
    ga <- Am[, 3]; gk <- Am[, 4]
    hMM <- M^2 * Am[, 5] + gM; hMa <- M * Am[, 6]; hMk <- M * Am[, 7]
    haa <- Am[, 8]; hak <- Am[, 9]; hkk <- Am[, 10]
    if (D$amin > 0) {
      w <- stats::plogis(ea - log(D$amin))
      haa <- w^2 * haa + w * (1 - w) * ga
      ga <- w * ga; hMa <- w * hMa; hak <- w * hak
    }
    X1 <- D$X[[1]]; X2 <- D$X[[2]]; X3 <- D$X[[3]]
    i1 <- D$id[[1]]; i2 <- D$id[[2]]; i3 <- D$id[[3]]
    g <- drop(D$S %*% theta)
    g[i1] <- g[i1] + drop(crossprod(X1, gM))
    g[i2] <- g[i2] + drop(crossprod(X2, ga))
    g[i3] <- g[i3] + drop(crossprod(X3, gk))
    out$g <- g
    if (deriv > 1) {
      H <- D$S
      H[i1, i1] <- H[i1, i1] + crossprod(X1, X1 * hMM)
      H[i2, i2] <- H[i2, i2] + crossprod(X2, X2 * haa)
      H[i3, i3] <- H[i3, i3] + crossprod(X3, X3 * hkk)
      h12 <- crossprod(X1, X2 * hMa); h13 <- crossprod(X1, X3 * hMk); h23 <- crossprod(X2, X3 * hak)
      H[i1, i2] <- H[i1, i2] + h12; H[i2, i1] <- H[i2, i1] + t(h12)
      H[i1, i3] <- H[i1, i3] + h13; H[i3, i1] <- H[i3, i1] + t(h13)
      H[i2, i3] <- H[i2, i3] + h23; H[i3, i2] <- H[i3, i2] + t(h23)
      out$H <- H
    }
    if (length(A)) {
      a <- exp(la[sr]); k <- exp(lk[sr]); Sy <- exp(-Am[sr, 1])
      Jr <- ifelse(a < 1, Inf, ifelse(a == 1, k / Sy, 0))
      out$J <- numeric(D$ng); out$J[] <- NA
      out$J[A] <- 0
      tj <- tapply(Jr, D$grp[sr], sum)
      out$J[as.integer(names(tj))] <- tj
      out$gl <- numeric(D$ng); out$gl[] <- NA
      tg <- tapply(gM[sr], D$grp[sr], sum)
      out$gl[as.integer(names(tg))] <- tg
    }
  }
  out
}

## Orthonormal basis of the coefficient directions that keep the groups in A on their
## switches (beta block), together with all la and lkappa directions.
.epv_null <- function(D, A) {
  p1 <- length(D$id[[1]])
  if (length(A)) {
    q <- qr(t(D$Xg[A, , drop = FALSE]))
    Nb <- qr.Q(q, complete = TRUE)[, -seq_len(q$rank), drop = FALSE]
  } else Nb <- diag(p1)
  oth <- c(D$id[[2]], D$id[[3]])
  N <- matrix(0, D$np, ncol(Nb) + length(oth))
  N[D$id[[1]], seq_len(ncol(Nb))] <- Nb
  if (length(oth)) N[cbind(oth, ncol(Nb) + seq_along(oth))] <- 1
  N
}

## Move beta onto the switches of the groups in A (minimum-norm correction).
.epv_project <- function(theta, D, A) {
  if (!length(A)) return(theta)
  i1 <- D$id[[1]]
  C <- D$Xg[A, , drop = FALSE]; r <- D$lc1g[A] - D$og[A]
  for (k in 1:2) {
    res <- drop(C %*% theta[i1]) - r
    theta[i1] <- theta[i1] - drop(crossprod(C, solve(tcrossprod(C), res)))
  }
  theta
}

## Add groups to the active set while their normals stay linearly independent.
.epv_add <- function(A, new, D) {
  for (k in new) {
    if (k %in% A) next
    C <- D$Xg[c(A, k), , drop = FALSE]
    if (qr(t(C), tol = 1e-9)$rank == length(A) + 1L) A <- c(A, k)
  }
  A
}

## Multipliers of the active groups, mu = (C C')^-1 C g_beta, and the one-sided test
## -J_k <= mu_k <= 0 (directional derivative >= 0 into both sides of every switch).
.epv_mult <- function(ev, D, A, rtol = 1e-6) {
  if (!length(A)) return(data.frame())
  C <- D$Xg[A, , drop = FALSE]
  mu <- drop(solve(tcrossprod(C), C %*% ev$g[D$id[[1]]]))
  J <- ev$J[A]; gl <- ev$gl[A]
  tl <- rtol * pmax(1, abs(gl))
  down <- mu > tl                          # lowering M_k off its switch decreases the NLL
  up <- is.finite(J) & mu < -J - tl        # raising it does
  data.frame(group = A, mu = mu, J = J, left = gl, tol = tl,
             release = ifelse(down, "below", ifelse(up, "above", "")),
             score = ifelse(down, mu / tl, ifelse(up, (-J - mu) / tl, 0)),
             stringsAsFactors = FALSE)
}

## Coefficient direction that moves group k off its switch by s (in eta), keeping the
## other active groups on theirs (minimum norm).
.epv_release_dir <- function(D, A, k, s) {
  C <- D$Xg[c(A, k), , drop = FALSE]
  rhs <- c(rep(0, length(A)), s)
  db <- drop(crossprod(C, solve(tcrossprod(C), rhs)))
  dir <- numeric(D$np); dir[D$id[[1]]] <- db
  dir
}

## Piecewise search along `dir` from theta (objective f0, gradient g0, active set A).
## Returns list(ok, theta, A, f, t, crossed, stopped).
.epv_walk <- function(theta, f0, g0, dir, A, D, ctx, tfar = 4) {
  i1 <- D$id[[1]]
  vg <- drop(D$Xg %*% dir[i1]); eg <- .epv_etag(theta, D)
  inA <- seq_len(D$ng) %in% A
  gapk <- D$lc1g - eg
  near <- abs(gapk) <= 8 * .Machine$double.eps * pmax(1, abs(D$lc1g))
  sw <- gapk / vg
  cand <- which(!inA & !near & vg != 0 & is.finite(sw) & sw > 0)
  ## feasibility: the first time some y > 0 row reaches X beta = log y
  fz <- which(D$yg > 0 & vg < 0)
  tF <- if (length(fz)) min((D$lc0g[fz] - eg[fz]) / vg[fz]) else Inf
  ctx$tF <- tF
  sc <- max(abs(dir))
  t_far <- min(max(1, min(tfar, 5 / sc)), 0.999 * tF)
  t_main <- min(1, t_far)
  ## breakpoints: grouped switch times up to t_far
  sw <- sw[cand]; cg <- cand[order(sw)]; sw <- sort(sw)
  keep <- sw <= t_far
  sw <- sw[keep]; cg <- cg[keep]
  bps <- list()
  j <- 1L
  while (j <= length(sw)) {
    k <- j
    while (k < length(sw) && sw[k + 1L] - sw[j] <= 1e-12 * max(1, sw[j])) k <- k + 1L
    bps[[length(bps) + 1L]] <- list(t = sw[k], g = cg[j:k])
    j <- k + 1L
  }
  phi <- function(t, extra = integer()) .epv_eval(theta + t * dir, D, c(A, extra), 0L, ctx)$f
  best <- list(t = 0, f = f0, A = A)
  take <- function(t, f, Anew = A) if (is.finite(f) && f < best$f) best <<- list(t = t, f = f, A = Anew)
  brent <- function(lo, hi) {
    if (!(hi > lo)) return(invisible())
    r <- stats::optimize(function(t) { v <- phi(t); if (is.finite(v)) v else .Machine$double.xmax },
                         c(lo, hi), tol = max(1e-14, 1e-9 * (hi - lo)))
    take(r$minimum, r$objective)
  }
  t_lo <- 0; f_lo <- f0; slope_lo <- sum(g0 * dir)
  stopped <- FALSE; crossed <- integer()
  done <- FALSE
  for (b in bps) {
    if (b$t > t_main) break
    eb <- .epv_eval(theta + b$t * dir, D, c(A, b$g), 1L, ctx)
    if (!is.finite(eb$f)) { brent(t_lo, b$t); done <- TRUE; break }
    base <- sum(eb$g * dir)
    Jb <- eb$J[b$g]; vb <- vg[b$g]
    dl <- base + sum(ifelse(vb < 0, Jb * vb, 0))
    dr <- base + sum(ifelse(vb > 0, Jb * vb, 0))
    if (is.nan(dl)) dl <- Inf
    if (is.nan(dr)) dr <- Inf
    if (dl >= 0 || eb$f >= f_lo) {
      ## the minimum along the line lies inside the piece (t_lo, t_b): the slope into
      ## the switch is nonnegative, or the piece is not monotone (its end is higher)
      if (f_lo < best$f) take(t_lo, f_lo)
      brent(t_lo, b$t)
      take(b$t, eb$f, .epv_add(A, b$g, D))
      done <- TRUE; break
    }
    if (dr >= 0) {
      ## a one-dimensional minimum on the switch
      take(b$t, eb$f, .epv_add(A, b$g, D))
      stopped <- TRUE; done <- TRUE; break
    }
    take(b$t, eb$f, .epv_add(A, b$g, D))
    crossed <- c(crossed, b$g)
    t_lo <- b$t; f_lo <- eb$f; slope_lo <- dr
  }
  if (!done && t_main > t_lo) {
    fm <- phi(t_main)
    if (is.finite(fm) && fm <= f_lo + 1e-4 * (t_main - t_lo) * min(slope_lo, 0)) {
      take(t_main, fm)
    } else {
      brent(t_lo, t_main)
      if (is.finite(fm)) take(t_main, fm)
    }
  }
  ## compare the value at the next switch beyond the trial step explicitly (a curvature
  ## that diverges next to a switch would otherwise approach it geometrically)
  if (!stopped) {
    nxt <- Filter(function(b) b$t > max(best$t, t_main) * (1 + 1e-12), bps)
    if (length(nxt)) {
      b <- nxt[[1]]
      fb <- phi(b$t, b$g)
      if (is.finite(fb) && fb < best$f) {
        best <- list(t = b$t, f = fb, A = .epv_add(A, b$g, D))
        stopped <- TRUE
      }
    }
  }
  ok <- best$t > 0 && best$f < f0
  th <- theta + best$t * dir
  if (ok && length(best$A) > length(A)) th <- .epv_project(th, D, best$A)
  list(ok = ok, theta = th, A = best$A, f = best$f, t = best$t, stopped = stopped,
       crossed = crossed)
}

## Feasibility: M_i > y_i for every positive count, decided as by .epv_rows (gap > 0).
.epv_is_feasible <- function(theta, D) {
  pos <- D$y > 0
  if (!any(pos)) return(TRUE)
  e <- .epv_lp(theta, D, 1L)[pos]
  all(D$y[pos] * expm1(e - D$lc0[pos]) > 0)
}

## The exponential limit: M_i and a_i multiplied by e^s together (sigma_i = M_i/a_i
## fixed) through the lM and la intercepts. If the objective at the largest s is the
## lowest of the ray and lower than at the solution, the supremum is approached as
## M -> Inf (xi -> 0-), not attained (as for the profile end in the common-endpoint fit).
.epv_ray <- function(theta, D, f0, ss = c(0.5, 1, 2, 5, 10, 20, 30)) {
  ic <- .epv_intercepts(D)
  if (is.na(ic[1]) || is.na(ic[2])) return(NULL)
  fs <- vapply(ss, function(s) {
    th <- theta; th[ic[1:2]] <- th[ic[1:2]] + s
    .epv_eval(th, D, integer(), 0L)$f
  }, 0)
  gain <- f0 - fs
  ## evaluation noise is ~1e-12 |f|: a gain that rises monotonically (to that noise) to
  ## the far end, and exceeds ten times it, is the limit
  noise <- 1e-12 * max(1, abs(f0))
  best_end <- all(is.finite(fs)) && fs[length(fs)] <= min(fs) && all(diff(c(0, gain)) >= -noise)
  list(table = data.frame(s = ss, M.factor = exp(ss), pen.logLik.gain = gain),
       limit = best_end && gain[length(gain)] > 10 * noise,
       limit.pen.logLik = -fs[length(fs)])
}

## Limit indicators at theta: endpoint, shape or kappa running to 0 or infinity.
.epv_limit <- function(theta, D) {
  etaM <- .epv_lp(theta, D, 1L)
  la <- .epv_la(.epv_lp(theta, D, 2L), D$amin)
  lk <- .epv_lp(theta, D, 3L)
  out <- character()
  if (max(etaM) > log(D$m + 1) + 35) out <- c(out, "M -> Inf (endpoint beyond 1e15 (m + 1))")
  if (max(la) > 25) out <- c(out, "a -> Inf (xi -> 0-)")
  if (min(la) < -25 && D$amin == 0) out <- c(out, "a -> 0 (xi -> -Inf)")
  if (max(abs(lk)) > 25) out <- c(out, "kappa -> 0 or Inf")
  out
}

## Active-set Newton iteration from a feasible theta.
.epv_solve <- function(theta, D, ctx, A = integer(),
                       maxit = if (is.null(ctx$maxit)) 300L else ctx$maxit, gtol = 1e-7) {
  ev <- .epv_eval(theta, D, A, 2L, ctx)
  if (!is.finite(ev$f)) stop("infeasible or non-finite start", call. = FALSE)
  status <- "iteration limit"; stall <- 0L
  trace <- data.frame()
  for (it in seq_len(maxit)) {
    ## groups that sit on their switch (to rounding) join the active set
    eg <- .epv_etag(theta, D)
    on <- setdiff(which(abs(eg - D$lc1g) <= 1e-13 * pmax(1, abs(D$lc1g))), A)
    if (length(on)) {
      A2 <- .epv_add(A, on, D)
      if (length(A2) > length(A)) {
        th2 <- .epv_project(theta, D, A2)
        e2 <- .epv_eval(th2, D, A2, 2L, ctx)
        if (is.finite(e2$f)) { A <- A2; theta <- th2; ev <- e2 }
      }
    }
    lim <- .epv_limit(theta, D)
    if (length(lim)) { status <- paste("limit:", paste(lim, collapse = "; ")); break }
    sl <- .epv_lp(theta, D, 1L)[D$y > 0] - D$lc0[D$y > 0]
    ctx$minslack <- min(ctx$minslack, if (length(sl)) min(sl) else Inf)
    N <- .epv_null(D, A)
    gr <- drop(crossprod(N, ev$g))
    Hr <- crossprod(N, ev$H %*% N); Hr <- (Hr + t(Hr)) / 2
    if (any(!is.finite(Hr)) || any(!is.finite(gr))) { status <- "non-finite derivatives"; break }
    eg2 <- eigen(Hr, symmetric = TRUE)
    lam <- eg2$values; big <- max(abs(lam), 1e-300)
    pd <- all(lam > 1e-10 * big)
    p <- -drop(eg2$vectors %*% (crossprod(eg2$vectors, gr) / pmax(abs(lam), 1e-8 * big)))
    dec <- -sum(gr * p)
    trace <- rbind(trace, data.frame(it = it, f = ev$f, gmax = max(abs(gr), 0),
                                     nactive = length(A), dec = dec))
    if (max(abs(gr), 0) < gtol || (pd && dec < 1e-12 * max(1, abs(ev$f)))) {
      mt <- .epv_mult(ev, D, A)
      rel <- if (nrow(mt)) mt[mt$release != "", , drop = FALSE] else mt
      if (!nrow(rel)) { status <- "converged"; break }
      r <- rel[which.max(rel$score), ]
      A1 <- setdiff(A, r$group)
      dir <- .epv_release_dir(D, A1, r$group, if (r$release == "below") -1 else 1)
      w <- .epv_walk(theta, ev$f, ev$g, dir, A1, D, ctx)
      if (!w$ok) {
        ## for 1 < a < 2 the jump is 0 but the one-sided curvature diverges: the first-
        ## order gain mu t is then outweighed by c t^a for all t above rounding
        status <- if (is.finite(r$J)) "converged (release gain below resolution)" else
          "release step failed"
        break
      }
    } else {
      dir <- drop(N %*% p)
      s <- max(abs(dir)); if (s > 5) dir <- dir * (5 / s)
      w <- .epv_walk(theta, ev$f, ev$g, dir, A, D, ctx)
      if (!w$ok) {
        dir <- -drop(N %*% gr); s <- max(abs(dir)); if (s > 1) dir <- dir / s
        w <- .epv_walk(theta, ev$f, ev$g, dir, A, D, ctx)
      }
      if (!w$ok) {
        status <- if (max(abs(gr)) < 1e3 * gtol) "converged (objective at its resolution)" else
          "line search failed"
        if (status != "line search failed") {
          mt <- .epv_mult(ev, D, A)
          if (nrow(mt) && any(mt$release != "")) status <- "line search failed"
        }
        break
      }
    }
    df <- ev$f - w$f
    theta <- w$theta; A <- w$A
    ev <- .epv_eval(theta, D, A, 2L, ctx)
    if (!is.finite(ev$f)) { status <- "non-finite objective after a step"; break }
    stall <- if (df <= 1e-14 * max(1, abs(ev$f))) stall + 1L else 0L
    if (stall >= 5L) { status <- "objective stationary"; break }
  }
  list(theta = theta, A = A, f = ev$f, ev = ev, status = status, iter = it, trace = trace)
}

## Probe directions at a solution: tangent to the active switches, releasing each active
## group to either side, and random. Each probe is a one-sided finite increment
## f(theta + h d) - f(theta); a local minimum has none below -tol.
.epv_dirs <- function(D, A, nrand = 20L, seed = 1L) {
  N <- .epv_null(D, A)
  dirs <- list(); type <- character()
  for (j in seq_len(ncol(N))) {
    dirs <- c(dirs, list(N[, j], -N[, j])); type <- c(type, "tangent", "tangent")
  }
  for (k in A) {
    A1 <- setdiff(A, k)
    for (s in c(-1, 1)) {
      d <- .epv_release_dir(D, A1, k, s); d <- d / sqrt(sum(d^2))
      dirs <- c(dirs, list(d)); type <- c(type, if (s < 0) "release below" else "release above")
    }
  }
  if (nrand > 0) {
    old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv()) else NULL
    on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
      assign(".Random.seed", old, envir = globalenv()))
    set.seed(seed)
    for (j in seq_len(nrand)) {
      d <- stats::rnorm(D$np); d <- d / sqrt(sum(d^2))
      dirs <- c(dirs, list(d)); type <- c(type, "random")
    }
  }
  list(dirs = dirs, type = type)
}

.epv_probe <- function(theta, f0, D, A, ctx, hs = c(1e-8, 1e-6, 1e-4, 1e-2), nrand = 20L) {
  P <- .epv_dirs(D, A, nrand)
  i1 <- D$id[[1]]
  rows <- vector("list", length(P$dirs))
  best <- list(f = f0)
  for (j in seq_along(P$dirs)) {
    d <- P$dirs[[j]]
    ## groups the direction keeps on their switch stay snapped
    keepA <- A[abs(drop(D$Xg[A, , drop = FALSE] %*% d[i1])) <= 1e-12 * max(1, sqrt(sum(d[i1]^2)))]
    inc <- vapply(hs, function(h) {
      th <- theta + h * d
      if (length(keepA)) th <- .epv_project(th, D, keepA)
      ## an infeasible probe point (some y_i >= M_i) has objective +Inf: it is
      ## recorded as such without evaluating the likelihood there
      if (!.epv_is_feasible(th, D)) {
        ctx$probe.infeasible <- ctx$probe.infeasible + 1L
        return(Inf)
      }
      f <- .epv_eval(th, D, keepA, 0L, ctx)$f
      if (is.finite(f) && f < best$f) best <<- list(f = f, theta = th, A = keepA)
      f - f0
    }, numeric(1))
    rows[[j]] <- c(inc)
  }
  inc <- do.call(rbind, rows)
  colnames(inc) <- paste0("h=", format(hs))
  tab <- data.frame(type = P$type, inc, check.names = FALSE)
  ## summary in log-likelihood terms: the largest increase found along each kind
  summ <- do.call(rbind, lapply(split(tab, tab$type), function(z) {
    v <- -as.matrix(z[, -1, drop = FALSE])
    v[!is.finite(v)] <- -Inf
    data.frame(type = z$type[1], n = nrow(z), max.logLik.increase = max(v))
  }))
  rownames(summ) <- NULL
  list(table = tab, summary = summ, best = best,
       max.increase = max(-as.matrix(tab[, -1])[is.finite(as.matrix(tab[, -1]))], -Inf))
}

## Feasible pattern search (fallback): polls +/- directions of .epv_dirs (and the
## coordinate axes), halving the step on failure. Infeasible trial points are rejected
## without evaluation of the likelihood.
.epv_pattern <- function(theta, D, A, ctx, step = 0.1, minstep = 1e-10, maxeval = 20000L) {
  f <- .epv_eval(theta, D, A, 0L, ctx)$f
  i1 <- D$id[[1]]
  nev0 <- ctx$nev
  while (step > minstep && ctx$nev - nev0 < maxeval) {
    P <- .epv_dirs(D, A, nrand = 0L)
    ax <- lapply(seq_len(D$np), function(j) { e <- numeric(D$np); e[j] <- 1; e })
    dirs <- c(P$dirs, ax, lapply(ax, `-`))
    improved <- FALSE
    for (d in dirs) {
      keepA <- A[abs(drop(D$Xg[A, , drop = FALSE] %*% d[i1])) <= 1e-12]
      th <- theta + step * d
      if (length(keepA)) th <- .epv_project(th, D, keepA)
      ## reject infeasible trial points before evaluation
      if (!.epv_is_feasible(th, D)) { ctx$probe.infeasible <- ctx$probe.infeasible + 1L; next }
      f1 <- .epv_eval(th, D, keepA, 0L, ctx)$f
      if (is.finite(f1) && f1 < f - 1e-15 * max(1, abs(f))) {
        theta <- th; f <- f1; A <- keepA; improved <- TRUE
        break
      }
    }
    if (!improved) step <- step / 2
  }
  list(theta = theta, f = f, A = A)
}

## Phase-1 feasibility: coefficients with X_i beta + off_i > log y_i for every y_i > 0
## (used when the endpoint predictor has no intercept to raise). The anchor is the
## least-squares fit of eta to log(y + 1) + margin over the positive counts (or beta0 if
## that is feasible); violations are then removed by Newton on the convex
##   sum softplus(tau (log y_i + margin - eta_i)) / tau + (rho/2) |beta - anchor|^2,
## with rho halved until the minimiser is feasible. The proximal term keeps the start
## near the data: the softplus alone is minimised with the endpoint at infinity.
.epv_feasible <- function(D, beta0 = numeric(length(D$id[[1]])), margin = log(1.1), tau = 20) {
  X <- D$X[[1]]; off <- D$off[[1]]
  pos <- D$y > 0
  if (!any(pos)) return(beta0)
  Xp <- X[pos, , drop = FALSE]; r <- D$lc0[pos] + margin - off[pos]
  ok <- function(b) all(is.finite(b)) && all(drop(Xp %*% b) > r - margin)
  if (ok(beta0)) return(beta0)
  anchor <- tryCatch(drop(qr.coef(qr(Xp), D$lc1[pos] + margin - off[pos])), error = function(e) beta0)
  anchor[!is.finite(anchor)] <- 0
  if (ok(anchor)) return(anchor)
  b <- anchor
  for (rho in 2^-(0:40)) {
    obj <- function(b) { u <- tau * (r - drop(Xp %*% b))
      sum(ifelse(u > 30, u, log1p(exp(pmin(u, 30))))) / tau + 0.5 * rho * sum((b - anchor)^2) }
    for (it in 1:200) {
      u <- tau * (r - drop(Xp %*% b))
      sg <- stats::plogis(u)
      g <- -drop(crossprod(Xp, sg)) + rho * (b - anchor)
      H <- crossprod(Xp, Xp * (tau * sg * (1 - sg))) + diag(rho, length(b))
      step <- -solve(H, g)
      t <- 1; f0 <- obj(b)
      while (obj(b + t * step) > f0 && t > 1e-12) t <- t / 2
      b <- b + t * step
      if (max(abs(t * step)) < 1e-10) break
    }
    if (ok(b)) return(b)
  }
  stop("no endpoint coefficients satisfy X beta > log y for every positive count ",
       "(phase-1 feasibility search failed); the lM design cannot place the endpoint ",
       "above the data", call. = FALSE)
}

## Index (within the theta vector) of each predictor's intercept, NA if none.
.epv_intercepts <- function(D) {
  vapply(1:3, function(i) {
    X <- D$X[[i]]
    j <- which(apply(X, 2L, function(v) all(abs(v - 1) < 1e-12)))
    if (length(j)) D$id[[i]][j[1]] else NA_integer_
  }, integer(1))
}

## Feasible start: intercept placing max_i(log y_i - off_i) + log(c) (c > 1), or the
## phase-1 search; la intercept at log(a0), lkappa at 0.
.epv_start <- function(D, cM, a0 = 2, beta = NULL) {
  th <- numeric(D$np)
  ic <- .epv_intercepts(D)
  i1 <- D$id[[1]]
  pos <- D$y > 0
  if (!is.null(beta)) th[i1] <- beta
  if (!is.na(ic[1])) {
    if (is.null(beta)) {
      th[ic[1]] <- max(D$lc0[pos] - D$off[[1]][pos]) + log(cM)
    } else {
      ## raise the intercept until min_i (eta_i - log y_i) >= log(cM)
      need <- max(D$lc0[pos] - .epv_lp(th, D, 1L)[pos]) + log(cM)
      if (need > 0) th[ic[1]] <- th[ic[1]] + need
    }
  } else {
    th[i1] <- .epv_feasible(D, th[i1], margin = log(cM))
  }
  if (!is.na(ic[2])) th[ic[2]] <- if (D$amin > 0) log(max(a0 - D$amin, 0.5)) else log(a0)
  th
}

## Map a full start (named list of coefficient vectors, or a vector) onto theta.
.epv_user_start <- function(start, D) {
  if (is.list(start)) {
    th <- numeric(D$np)
    for (i in 1:3) {
      nm <- c("lM", "la", "lkappa")[i]
      if (!is.null(start[[nm]])) {
        if (length(start[[nm]]) != length(D$id[[i]]))
          stop("`start$", nm, "` must have ", length(D$id[[i]]), " coefficients", call. = FALSE)
        th[D$id[[i]]] <- start[[nm]]
      }
    }
    th
  } else {
    if (length(start) != D$np) stop("`start` must have ", D$np, " coefficients", call. = FALSE)
    as.numeric(start)
  }
}

## Discrete search over adjacent active sets (for a < 1 every switch is sticky and the
## objective has many local minima, one per reachable configuration): from a solution,
## put each of the `k` inactive switches nearest to it (in eta, scaled by the norm of
## the design row) on its hyperplane, move each active switch off to either side by
## `delta` in eta, and swap each active switch for one of the `nswap` nearest inactive
## ones (at most `budget` trials a round), re-solving after each; accept the first
## improvement and repeat. This is a local search over configurations, not a global one.
.epv_explore <- function(best, D, ctx, k = 20L, delta = 0.05, maxrounds = 10L, tol = 1e-9,
                         trace = FALSE, nswap = 5L, budget = 150L) {
  i1 <- D$id[[1]]
  nr <- sqrt(rowSums(D$Xg^2))
  moves <- 0L; tried <- 0L
  for (round in seq_len(maxrounds)) {
    improved <- FALSE
    eg <- .epv_etag(best$theta, D)
    dist <- abs(eg - D$lc1g) / pmax(nr, 1e-300)
    dist[best$A] <- Inf
    cand <- utils::head(order(dist), k)
    cand <- cand[is.finite(dist[cand])]
    trials <- c(lapply(cand, function(g) list(kind = "add", g = g)),
                unlist(lapply(best$A, function(g) list(list(kind = "release", g = g, s = -1),
                                                       list(kind = "release", g = g, s = 1))),
                       recursive = FALSE))
    ## swaps: an inactive switch among the nearest `nswap` replaces an active one, which
    ## is moved off its hyperplane to either side
    swaps <- list()
    for (g in utils::head(cand, nswap)) for (kk in best$A) for (s in c(-1, 1))
      swaps[[length(swaps) + 1L]] <- list(kind = "swap", g = g, k = kk, s = s)
    trials <- utils::head(c(trials, swaps), budget)
    for (tr in trials) {
      if (tr$kind == "swap") {
        A1 <- setdiff(best$A, tr$k)
        th <- best$theta + delta * .epv_release_dir(D, A1, tr$k, tr$s)
        A2 <- .epv_add(A1, tr$g, D)
        if (length(A2) == length(A1)) next
        th <- .epv_project(th, D, A2)
      } else if (tr$kind == "add") {
        A2 <- .epv_add(best$A, tr$g, D)
        if (length(A2) == length(best$A)) {
          ## dependent normal: put the group on its switch alone
          A2 <- tr$g
        }
        th <- .epv_project(best$theta, D, A2)
      } else {
        A2 <- setdiff(best$A, tr$g)
        th <- best$theta + delta * .epv_release_dir(D, A2, tr$g, tr$s)
      }
      if (!.epv_is_feasible(th, D)) next
      tried <- tried + 1L
      r <- tryCatch(.epv_solve(th, D, ctx, A = A2), error = function(e) NULL)
      if (is.null(r) || grepl("^limit", r$status) || !is.finite(r$f)) next
      if (r$f < best$f - tol * max(1, abs(best$f))) {
        if (trace) message(sprintf("  explore: %s group %d lowers the objective by %.4g (%d active)",
                                   tr$kind, tr$g, best$f - r$f, length(r$A)))
        r$name <- best$name
        best <- r; moves <- moves + 1L; improved <- TRUE
        break
      }
    }
    if (!improved) break
  }
  best$explore <- list(moves = moves, tried = tried)
  best
}

## Fit from several starts, keep the best; probe it; on a failed or improvable
## solution run the feasible pattern search and the active-set iteration again.
.epv_fit <- function(D, starts, tol, ctx, trace = FALSE, nrand = 20L, maxrounds = 4L,
                     explore = 20L) {
  runs <- list()
  for (nm in names(starts)) {
    th <- starts[[nm]]
    e0 <- .epv_eval(th, D, integer(), 0L)
    if (!is.finite(e0$f)) {
      runs[[nm]] <- list(name = nm, f = Inf, status = "infeasible start", theta = th, A = integer())
      next
    }
    r <- tryCatch(.epv_solve(th, D, ctx), error = function(e)
      list(f = Inf, status = paste("error:", conditionMessage(e)), theta = th, A = integer()))
    r$name <- nm
    runs[[nm]] <- r
    if (trace) message(sprintf("  start %-12s pen.NLL %.10g  %s, %d active", nm, r$f, r$status,
                               length(r$A)))
  }
  fs <- vapply(runs, function(r) r$f, 0)
  ok <- vapply(runs, function(r) !grepl("^limit|^error|infeasible", r$status), TRUE)
  pick <- if (any(ok & is.finite(fs))) which(ok & is.finite(fs))[which.min(fs[ok & is.finite(fs)])] else
    which.min(fs)
  best <- runs[[pick]]
  rounds <- 0L; fallback <- character()
  if (is.finite(best$f) && !grepl("^limit", best$status)) {
    if (explore > 0) {
      f_before <- best$f
      best <- .epv_explore(best, D, ctx, k = explore, trace = trace)
      if (best$explore$moves)
        fallback <- c(fallback, sprintf(paste("The search over adjacent active sets made %d move(s),",
                                              "lowering the objective by %.4g."), best$explore$moves,
                                        f_before - best$f))
    }
    repeat {
      pr <- .epv_probe(best$theta, best$f, D, best$A, ctx, nrand = nrand)
      needs <- pr$max.increase > tol || !grepl("^converged", best$status)
      if (!needs || rounds >= maxrounds) break
      rounds <- rounds + 1L
      th <- best$theta; A <- best$A; f <- best$f
      if (pr$max.increase > tol && is.finite(pr$best$f) && pr$best$f < f) {
        th <- pr$best$theta; A <- pr$best$A; f <- pr$best$f
        fallback <- c(fallback, sprintf("round %d: moved to the best probe point (%.3g lower)", rounds,
                                        best$f - f))
      }
      if (D$np <= 40L) {
        ps <- .epv_pattern(th, D, A, ctx)
        if (ps$f < f) {
          fallback <- c(fallback, sprintf("round %d: feasible pattern search lowered the objective by %.3g",
                                          rounds, f - ps$f))
          th <- ps$theta; A <- ps$A; f <- ps$f
        }
      }
      r <- tryCatch(.epv_solve(th, D, ctx, A = A), error = function(e) NULL)
      if (is.null(r) || !(r$f <= f)) {
        r <- list(theta = th, A = A, f = f, status = "pattern search", iter = 0L,
                  ev = .epv_eval(th, D, A, 2L, ctx), trace = data.frame())
      }
      r$name <- best$name
      if (explore > 0) r <- .epv_explore(r, D, ctx, k = explore, trace = trace)
      improved <- r$f < best$f - 1e-12 * max(1, abs(best$f))
      best <- r
      if (!improved && grepl("^converged", best$status)) {
        pr <- .epv_probe(best$theta, best$f, D, best$A, ctx, nrand = nrand)
        break
      }
    }
  } else pr <- NULL
  list(best = best, runs = runs, probe = pr, rounds = rounds, fallback = fallback)
}

## Smooth terms of a one-sided or two-sided formula
.epv_has_smooth <- function(f) length(mgcv::interpret.gam(f)$smooth.spec) > 0L

## The covariate-endpoint fit behind degpd_endpoint(); formula is list(lM, la, lkappa)
## with the response on lM.
.degpd_endpoint_gam <- function(formula, data, sp, knots, start, shape.restriction, tol,
                                control, trace, cl) {
  ctl <- list(nrand = 20L, explore = 20L, maxit = 300L)
  if (length(control)) {
    if (!is.list(control) || is.null(names(control)) || !all(names(control) %in% names(ctl)))
      stop("`control` must be a list with elements among: ", paste(names(ctl), collapse = ", "),
           call. = FALSE)
    ctl[names(control)] <- control
  }
  resp <- formula$lM[[2L]]
  yall <- eval(resp, data, environment(formula$lM))
  yobs <- yall[!is.na(yall)]
  if (!is.numeric(yobs) || any(yobs < 0) || any(yobs != floor(yobs)) || any(!is.finite(yobs)))
    stop("the response must be nonnegative integer counts", call. = FALSE)
  amin <- switch(shape.restriction, none = 0, C2 = 2, C4 = 4)
  restrictions <- list(model = c(
    "model 1 (G(u) = u^kappa) only",
    "negative shape branch: xi_i = -1/a_i < 0, endpoint M_i = exp(lM predictor), sigma_i = M_i/a_i",
    if (amin > 0) sprintf(paste("shape restricted to a > %d (xi > -1/%d) for a C%d likelihood: the la",
                                "predictor is log(a - %d); this excludes part of the model"),
                          amin, amin, amin, amin)))
  if (max(yobs) == 0) {
    out <- list(status = "all_zero", call = cl, m = 0, n = length(yobs), method = "active-set",
                notes = paste("All counts are zero: every endpoint 0 < M_i <= 1 gives P(Y = 0) = 1,",
                              "so the endpoint and the shapes are not identifiable; no fit is returned."),
                restrictions = restrictions)
    class(out) <- "degpd_endpoint_gam"
    return(out)
  }
  notes <- character()
  ## ---- smoothing parameters --------------------------------------------------------
  smooth <- vapply(formula, .epv_has_smooth, logical(1))
  smoothing <- list(method = "none (no penalised terms)", sp = NULL)
  if (any(smooth) && is.null(sp)) {
    if (smooth[["la"]])
      stop("`sp` must be supplied when the la formula has smooth terms: there is no regular ",
           "reference model for the shape smooths", call. = FALSE)
    rw <- character()
    ref <- withCallingHandlers(
      egpd(list(lsigma = formula$lM, xi = ~ 1, lkappa = formula$lkappa), data, family = "degpd",
           degpd.args = list(m = 1, link = "identity"), fixed = list(xi = 0), knots = knots,
           restarts = FALSE),
      warning = function(w) { rw <<- c(rw, conditionMessage(w)); invokeRestart("muffleWarning") })
    sp <- ref$sp
    smoothing <- list(method = "REML of the exponential (xi = 0) reference fit, then held fixed",
                      sp = sp, reference.logLik = as.numeric(ref$logLik),
                      reference.warnings = unique(rw))
  } else if (any(smooth)) {
    smoothing <- list(method = "supplied", sp = sp)
  }
  smoothing$note <- paste(
    "The smoothing parameters are held fixed. They are not selected with the endpoint:",
    "an ordinary Laplace/REML approximation is not justified at a knot of the likelihood.",
    "The default comes from the exponential (xi = 0) fit with lsigma taking the lM formula",
    "(log M_i = log sigma_i + log a with a common a has the same smooth), a regular model.")
  ## ---- design and penalty through egpd()'s setup (a dummy quadratic custom family) ----
  dummy <- list(
    d0 = function(pars, ld) {
      0.5 * sum(vapply(1:3, function(i) {
        e <- drop(ld$X[[i]] %*% pars[ld$idpars == i])
        sum(e^2)
      }, 0))
    },
    d120 = function(pars, ld) {
      e <- lapply(1:3, function(i) drop(ld$X[[i]] %*% pars[ld$idpars == i]))
      n <- length(e[[1]])
      cbind(e[[1]], e[[2]], e[[3]], 1, 0, 0, 1, 0, 1)[seq_len(n), , drop = FALSE]
    },
    unlink = list(exp, exp, exp))
  sw <- character()
  setup <- withCallingHandlers(
    egpd(formula, data, family = "custom", custom.fns = dummy, sp = sp, knots = knots,
         restarts = FALSE),
    warning = function(w) { sw <<- c(sw, conditionMessage(w)); invokeRestart("muffleWarning") })
  ld <- setup$likdata
  D <- .epv_design(ld, amin)
  if (D$n != length(yobs))
    notes <- c(notes, sprintf("%d rows with missing values were dropped", length(yobs) - D$n))
  if (any(smooth)) smoothing$sp <- setup$sp
  m <- D$m
  ## ---- starts --------------------------------------------------------------------------
  a0 <- max(2, 1.5 * amin)
  starts <- list()
  ic <- .epv_intercepts(D)
  if (!is.na(ic[1])) {
    starts$below <- .epv_start(D, 1 + 0.5 / max(m, 1), a0)
    starts$above <- .epv_start(D, 1.5, a0)
    starts$far <- .epv_start(D, 4, 4)
    ## a < 1 (below a.min, the smallest allowed): a start in the non-Lipschitz regime,
    ## whose switches are sticky, with the endpoint on the top row's switch
    if (amin == 0) starts$low.a <- .epv_start(D, 1 + 1 / max(m, 1), 0.7)
  } else {
    starts$phase1 <- .epv_start(D, 1.1, a0)
    starts$phase1.above <- .epv_start(D, 1.5, a0)
    if (amin == 0) starts$phase1.low.a <- .epv_start(D, 1 + 1 / max(m, 1), 0.7)
  }
  if (!is.null(start)) {
    th <- .epv_user_start(start, D)
    e0 <- .epv_eval(th, D, integer(), 0L)
    if (!is.finite(e0$f)) {
      th2 <- .epv_start(D, 1.05, beta = th[D$id[[1]]])
      th[D$id[[1]]] <- th2[D$id[[1]]]
      notes <- c(notes, "The supplied start was infeasible; its endpoint predictor was raised to feasibility.")
    }
    starts <- c(list(user = th), starts)
  }
  ctx <- new.env()
  ctx$nev <- 0L; ctx$ninfeasible <- 0L; ctx$nonfinite <- 0L; ctx$minslack <- Inf
  ctx$probe.infeasible <- 0L; ctx$maxit <- as.integer(ctl$maxit)
  if (trace) message("degpd_endpoint (active set): n = ", D$n, ", m = ", m, ", ", D$np,
                     " coefficients, ", D$ng, " switching hyperplanes")
  fit <- .epv_fit(D, starts, tol, ctx, trace, nrand = ctl$nrand, explore = ctl$explore)
  b <- fit$best
  th <- b$theta; A <- b$A
  ev <- .epv_eval(th, D, A, 2L)
  ## ---- report ---------------------------------------------------------------------------
  coefs <- lapply(1:3, function(i) stats::setNames(th[D$id[[i]]], colnames(D$X[[i]])))
  names(coefs) <- c("lM", "la", "lkappa")
  etaM <- .epv_lp(th, D, 1L)
  snapr <- (seq_len(D$ng) %in% A)[D$grp]
  R <- .epv_rows(etaM, D, snapr)
  a <- exp(.epv_la(.epv_lp(th, D, 2L), amin)); kap <- exp(.epv_lp(th, D, 3L))
  M <- R$B + R$d
  side <- ifelse(snapr, "switch", ifelse(etaM >= D$lc1, "above", "below"))
  params <- data.frame(y = D$y, M = M, B = R$B, gap = R$d, a = a, kappa = kap, xi = -1 / a,
                       sigma = M / a, side = side, slack = etaM - D$lc0, stringsAsFactors = FALSE)
  raw <- .epv_eval(th, D, integer(), 0L)
  mt <- .epv_mult(ev, D, A)
  N <- .epv_null(D, A)
  gr <- drop(crossprod(N, ev$g))
  active <- if (length(A)) {
    data.frame(group = A, rows = D$size[A], y = D$yg[A], M = D$yg[A] + 1,
               a.min = vapply(A, function(k) min(a[D$grp == k]), 0),
               a.max = vapply(A, function(k) max(a[D$grp == k]), 0),
               mu = mt$mu, J = mt$J, left.deriv = mt$left,
               one.sided.ok = mt$release == "", stringsAsFactors = FALSE)
  } else data.frame()
  egn <- .epv_etag(th, D)
  near_sw <- which(!(seq_len(D$ng) %in% A) & abs(egn - D$lc1g) <= 1e-6)
  near_feas <- which(D$y > 0 & params$slack <= 1e-6)
  pr <- fit$probe
  lim <- .epv_limit(th, D)
  ray <- if (!length(lim) && is.finite(b$f)) .epv_ray(th, D, b$f) else NULL
  if (isTRUE(ray$limit))
    lim <- c(lim, sprintf(paste("M -> Inf with sigma = M/a fixed (the exponential, xi = 0, limit):",
                                "the penalised log-likelihood rises along that ray by %.3g to %.10g"),
                          ray$table$pen.logLik.gain[nrow(ray$table)], ray$limit.pen.logLik))
  attained <- !length(lim) && is.finite(b$f)
  stationarity <- list(
    reduced.gradient = max(abs(gr), 0),
    multipliers.ok = !nrow(mt) || all(mt$release == ""),
    probes = if (is.null(pr)) NULL else pr$summary,
    probe.table = if (is.null(pr)) NULL else pr$table,
    max.logLik.increase = if (is.null(pr)) NA_real_ else pr$max.increase,
    local.optimum = attained && !is.null(pr) && pr$max.increase <= tol &&
      grepl("^converged|pattern", b$status))
  runs <- do.call(rbind, lapply(fit$runs, function(r) data.frame(
    start = r$name, pen.logLik = -r$f, status = r$status, n.active = length(r$A),
    stringsAsFactors = FALSE)))
  rownames(runs) <- NULL
  regime <- if (length(A)) {
    amin_act <- min(active$a.min)
    if (amin_act < 1) "a < 1 at an active switch: divergent one-sided derivative (not locally Lipschitz); the switch is held by an infinite one-sided slope" else
      if (amin_act == 1) "a = 1 at an active switch: gradient kink" else
        if (amin_act < 2) "1 < a < 2 at an active switch: continuous gradient, divergent one-sided curvature" else
          "a >= 2 at the active switches"
  } else "no active switch"
  ## a shape restriction that binds: the restricted optimum is on the boundary a -> a.min
  binding <- amin > 0 && min(a) - amin <= 1e-4 * amin
  restrictions$binding <- binding
  if (binding)
    notes <- c(notes, sprintf(paste(
      "The shape restriction binds: min a = %.6g is within 1e-4 (relative) of the bound %d",
      "(xi -> -1/%d). The restricted fit is on the boundary of the restricted model and its",
      "la coefficients run towards the bound (probes along them still gain a little); the",
      "unrestricted likelihood prefers a smaller a. Report the fit as conditional on the",
      "restriction."), min(a), amin, amin))
  if (length(lim))
    notes <- c(notes, paste0("Nonattainment: the search ran to a limit (", paste(lim, collapse = "; "),
                             "). The parameters are those of the last iterate, not an estimate."))
  if (length(A))
    notes <- c(notes, sprintf(paste("%d switching hyperplane(s) are active (%d rows with M_i = y_i + 1",
                                    "exactly). %s."), length(A), sum(D$size[A]), regime))
  if (nrow(mt) && any(mt$release != "")) {
    v <- mt[mt$release != "", , drop = FALSE]
    notes <- c(notes, sprintf(paste(
      "The first-order one-sided condition fails at %d active switch(es) (largest |mu| outside",
      "[-J, 0]: %.3g), with finite jump J (a >= 1), but no probe along the release",
      "directions improves the objective by more than %g: the curvature diverges on the far",
      "side of a switch for a < 2, so the first-order gain is outweighed above rounding."),
      nrow(v), max(abs(ifelse(v$release == "below", v$mu, -v$J - v$mu))), tol))
  }
  if (length(fit$fallback)) notes <- c(notes, fit$fallback)
  if (ctx$ninfeasible > 0)
    notes <- c(notes, sprintf("%d objective evaluations were at infeasible points (steps are capped before the first feasibility time, so this should be 0).",
                              ctx$ninfeasible))
  notes <- c(notes,
             paste("Starts are local searches; their agreement does not establish a global optimum."),
             "No inverse-Hessian standard errors are given (the likelihood is not differentiable at an active switch).")
  restrictions$numerical <- c(
    "gaps M_i - c (c = y_i or y_i + 1) are formed as c expm1(eta_i - log c): exact relative to the rounded predictor up to the rounding of log c (a few ulps of M_i)",
    "active rows are evaluated exactly on the switch (M_i = y_i + 1); the coefficients satisfy it to rounding (see logLik.unsnapped)",
    sprintf("trial steps stop before 0.999 of the first feasibility time; limits declared at log M > log(m + 1) + 35, |log a| > 25 or |log kappa| > 25; probe tolerance %g", tol))
  out <- list(status = "fitted", call = cl, method = "active-set", formula = formula,
              m = m, n = D$n, coefficients = coefs, params = params,
              logLik = -ev$nll, pen.logLik = -ev$f,
              logLik.unsnapped = -raw$nll, pen.logLik.unsnapped = -raw$f,
              attained = attained, limit = lim, restriction.binding = binding,
              active = active, near.switch = D$rep[near_sw], near.feasibility = near_feas,
              stationarity = stationarity,
              exponential.ray = if (is.null(ray)) NULL else ray$table,
              convergence = list(status = b$status, iterations = b$iter, evaluations = ctx$nev,
                                 infeasible.evaluations = ctx$ninfeasible,
                                 infeasible.probes.skipped = ctx$probe.infeasible,
                                 nonfinite.evaluations = ctx$nonfinite,
                                 min.slack = ctx$minslack, fallback.rounds = fit$rounds,
                                 trace = b$trace),
              starts = runs, smoothing = smoothing, restrictions = restrictions, notes = notes,
              theta = th, active.groups = A, design = D)
  class(out) <- "degpd_endpoint_gam"
  out
}

#' @export
print.degpd_endpoint_gam <- function(x, digits = 6, ...) {
  cat("Exact covariate-endpoint DEGPD fit (model 1, xi < 0, active-set solver)\n")
  if (identical(x$status, "all_zero")) {
    cat(strwrap(x$notes, prefix = "  "), sep = "\n")
    return(invisible(x))
  }
  cat(sprintf("  n = %d, largest count m = %s; smoothing: %s\n", x$n, format(x$m),
              x$smoothing$method))
  cat(sprintf("  penalised logLik %.*g, logLik %.*g%s\n", digits + 4, x$pen.logLik, digits + 4,
              x$logLik, if (x$attained) "" else "  [NOT ATTAINED]"))
  cat(sprintf("  a = -1/xi in [%.4g, %.4g]; M_i in [%.6g, %.6g]\n", min(x$params$a),
              max(x$params$a), min(x$params$M), max(x$params$M)))
  cat(sprintf("  active switches: %d (%d rows); rows above / below their switch: %d / %d\n",
              length(x$active.groups), sum(x$params$side == "switch"),
              sum(x$params$side == "above"), sum(x$params$side == "below")))
  s <- x$stationarity
  cat(sprintf("  convergence: %s; reduced gradient %.3g; multipliers ok: %s; max probe logLik increase %.3g\n",
              x$convergence$status, s$reduced.gradient, s$multipliers.ok, s$max.logLik.increase))
  cat("\nStarts:\n")
  print(x$starts, digits = digits, row.names = FALSE)
  cat("\nNotes:\n")
  for (n in x$notes) cat(strwrap(n, initial = "  - ", prefix = "    "), sep = "\n")
  invisible(x)
}
