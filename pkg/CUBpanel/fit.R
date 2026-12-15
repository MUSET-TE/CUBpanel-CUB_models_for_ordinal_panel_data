## Estimation: EM starting values, marginal likelihood maximisation,
## the specification ladder and restriction maps.

## ---------------------------------------------------------------------
## stage 1: EM on the pooled likelihood (three weighted GLMs)
## ---------------------------------------------------------------------

cub_em_pooled <- function(co, iter = 300L, tol = 1e-11) {
  D <- co$D; y <- D$y; m <- D$m; cs <- D$cs; n <- D$n
  X <- co$X; W <- co$W; Z <- co$Z
  Ind <- as.numeric(y == cs); lck <- lchoose(m - 1L, y - 1L)
  sfit <- function(M, r, w) {
    v <- tryCatch(suppressWarnings(stats::glm.fit(
      M, r, weights = w, family = stats::binomial())$coefficients),
      error = function(e) rep(0, ncol(M)))
    v[!is.finite(v)] <- 0; v
  }
  b <- sfit(X, pmin(pmax((y - 1) / (m - 1), .02), .98), rep(m - 1, n))
  g <- if (co$use_u) { v <- numeric(ncol(W)); v[1] <- stats::qlogis(0.25); v } else NULL
  a <- if (co$use_s) {
    v <- numeric(ncol(Z))
    v[1] <- stats::qlogis(min(max(mean(Ind) - 1 / m, 0.02), 0.5)); v
  } else NULL
  llo <- -Inf
  for (it in seq_len(iter)) {
    lp <- .pll(as.vector(X %*% b)); lq <- .pll(-as.vector(X %*% b))
    B  <- exp(lck + (y - 1) * lp + (m - y) * lq)
    up <- if (co$use_u) .pl(as.vector(W %*% g)) else rep(0, n)
    dl <- if (co$use_s) .pl(as.vector(Z %*% a)) else rep(0, n)
    f  <- pmax(dl * Ind + (1 - dl) * ((1 - up) * B + up / m), 1e-300)
    ll <- sum(log(f)); if (abs(ll - llo) < tol * max(1, abs(ll))) break
    llo <- ll
    ts <- dl * Ind / f
    tb <- (1 - dl) * (1 - up) * B / f
    tu <- (1 - dl) * up / (m * f)
    b <- sfit(X, (y - 1) / (m - 1), pmax(tb, 1e-8) * (m - 1))
    if (co$use_u) { wt <- pmax(tb + tu, 1e-8); g <- sfit(W, tu / wt, wt) }
    if (co$use_s) a <- sfit(Z, pmin(pmax(ts, 1e-8), 1 - 1e-8), rep(1, n))
  }
  c(b, g, a)
}

## ---------------------------------------------------------------------
## stage 2: marginal likelihood maximisation
## ---------------------------------------------------------------------

cub_proj_gmax <- function(g, x, lo, up, eps = 1e-6) {
  gg <- g; al <- x <= lo + eps; au <- x >= up - eps
  if (any(al)) gg[al] <- pmin(gg[al], 0)
  if (any(au)) gg[au] <- pmax(gg[au], 0)
  max(abs(gg))
}

cub_bounds <- function(co) {
  k <- co$p - length(co$iv)
  list(lo = c(rep(-20, k), if (co$re) c(-6, if (co$re2) -6, if (co$rho_free) -6)),
       up = c(rep( 20, k), if (co$re) c(1.5, if (co$re2) 1.5, if (co$rho_free) 6)))
}

## Frontier flags are read off the NATURAL parameters, not off the
## Cholesky coordinates in which the optimiser works.  Both ends are
## checked: a variance shrinking to zero, a correlation reaching +-1, and
## a standard deviation running away to the box (on the logit scale a
## standard deviation above 5 turns the component weight of each
## respondent into 0 or 1, i.e. the effect has become a latent class).
CUB_SIGMA_MAX <- 5
CUB_SIGMA_MIN <- 0.01

cub_nat_bnd <- function(th, co, lo, up = cub_bounds(co)$up) {
  if (!co$re) return(character(0))
  i <- co$iv; L <- co$chol_of(th)
  out <- character(0)
  ## a standard deviation below 0.01 on the logit scale is zero for every
  ## practical purpose, whether or not the optimiser reached the box
  if (th[i[1]] <= lo[i[1]] + 1e-3 || L$L11 < CUB_SIGMA_MIN)
    out <- c(out, "sigma_1 -> 0")
  if (th[i[1]] >= up[i[1]] - 1e-3 || L$L11 > CUB_SIGMA_MAX)
    out <- c(out, "sigma_1 -> infinity")
  if (!co$re2) return(out)
  s2 <- sqrt(L$L21^2 + L$L22^2)
  rho <- if (s2 > 0) L$L21 / s2 else 0
  at_up <- any(th[i[-1]] >= up[i[-1]] - 1e-3)
  if (s2 < CUB_SIGMA_MIN) out <- c(out, "sigma_2 -> 0")
  else {
    if (at_up || s2 > CUB_SIGMA_MAX)
      out <- c(out, sprintf("sigma_2 -> infinity (sigma_2 = %.2f)", s2))
    if (co$rho_free && abs(rho) >= 0.995)
      out <- c(out, sprintf("|rho_12| -> 1 (rho = %+.4f)", rho))
  }
  out
}

#' Fit one specification by maximum marginal likelihood
#'
#' Maximises the marginal log-likelihood with L-BFGS-B on box constraints,
#' from EM starting values or a supplied start.  The objective handed to
#' the optimiser is the negative log-likelihood PER RESPONDENT, so that the
#' convergence tolerances mean the same thing at every sample size, and
#' the likelihood and gradient are computed once per point.  Convergence
#' is certified by the projected gradient, again per respondent.
#'
#' @param D an object returned by \code{\link{cub_prepare}}.
#' @param spec specification rung, see \code{\link{cub_core}}.
#' @param rho_free estimate the correlation of the respondent effects.
#' @param Q Gauss-Hermite nodes per dimension.
#' @param nstart number of starts (the first is the supplied or EM start,
#'   the rest are random perturbations of it).
#' @param start optional starting vector on the full parameter scale.
#' @param tmap optional restriction map (internal).
#' @param label label used in reports.
#' @param seed seed for the random starts; the caller's RNG state is
#'   restored on exit.
#' @param gtol tolerance on the per-respondent projected gradient.
#' @param maxit maximum L-BFGS-B iterations per run.
#' @param deadline optional \code{POSIXct}; when it passes, the optimiser
#'   stops at the best point reached and the fit is flagged
#'   \code{timed_out}.  A timed-out fit is never certified.
#' @return An object of class \code{"cub_fit"}.
#' @export
cub_fit <- function(D, spec, rho_free = TRUE, Q = 15L, nstart = 1L,
                    start = NULL, tmap = NULL, label = NULL, seed = 11L,
                    gtol = 1e-4, maxit = 600L, deadline = NULL) {
  co <- cub_core(D, spec, rho_free); p <- co$p
  if (is.null(label)) label <- spec
  bb <- cub_bounds(co); lo <- bb$lo; up <- bb$up
  sc <- 1 / D$N

  th0 <- if (!is.null(start)) as.numeric(start) else
    c(cub_em_pooled(co),
      if (co$re) c(log(0.45), if (co$re2) log(0.45), if (co$rho_free) 0))
  stopifnot(length(th0) == p)
  th0 <- pmin(pmax(th0, lo + 1e-6), up - 1e-6)

  if (is.null(tmap)) {
    fo <- function(x) x; jacf <- NULL; nd <- p
    x0 <- th0; flo <- lo; fup <- up
  } else {
    fo <- tmap$fo; jacf <- tmap$jac; nd <- tmap$nd
    x0 <- tmap$x0; flo <- tmap$lo; fup <- tmap$up
    x0 <- pmin(pmax(x0, flo + 1e-6), fup - 1e-6)
  }

  ## One evaluation per point, shared by fn and gr (L-BFGS-B requests
  ## both at every point).  The best point seen is kept for the deadline.
  memo <- new.env(parent = emptyenv())
  memo$best_f <- Inf; memo$n <- 0L; memo$f_check <- Inf
  watch_frontier <- is.null(tmap) && co$re
  evx <- function(x) {
    if (!is.null(memo$x) && identical(memo$x, x)) return(memo$r)
    if (!is.null(deadline) && !is.null(memo$best_x) && Sys.time() > deadline)
      stop(structure(class = c("cub_timeout", "error", "condition"),
                     list(message = "time budget exhausted", call = NULL)))
    ## Ridge guard.  When the variance parameters run towards a natural
    ## frontier (sigma -> 0, sigma -> infinity, |rho| -> 1) the likelihood
    ## has no interior maximum in that direction and L-BFGS-B creeps along
    ## the ridge for thousands of evaluations.  Every 25 evaluations, if
    ## the best point is at a frontier and the objective has improved by
    ## less than 1e-6 per respondent since the last check, stop there.
    memo$n <- memo$n + 1L
    if (watch_frontier && memo$n %% 25L == 0L && !is.null(memo$best_x)) {
      at_front <- length(cub_nat_bnd(fo(memo$best_x), co, lo, up)) > 0L
      if (at_front && memo$f_check - memo$best_f < 1e-6)
        stop(structure(class = c("cub_frontier", "error", "condition"),
                       list(message = "frontier reached", call = NULL)))
      memo$f_check <- memo$best_f
    }
    r <- tryCatch(co$ev(fo(x), Q, grad = TRUE), error = function(e) NULL)
    if (is.null(r) || !is.finite(r$nll)) {
      out <- list(f = 1e10 * sc, g = rep(0, nd))
    } else {
      g <- r$grad
      if (!is.null(jacf))
        g <- as.vector(crossprod(if (is.function(jacf)) jacf(x) else jacf, g))
      g[!is.finite(g)] <- 0
      out <- list(f = r$nll * sc, g = g * sc)
    }
    memo$x <- x; memo$r <- out
    if (out$f < memo$best_f) { memo$best_f <- out$f; memo$best_x <- x }
    out
  }
  fn <- function(x) evx(x)$f
  gr <- function(x) evx(x)$g
  timed_out <- FALSE; frontier_stop <- FALSE
  run <- function(x, factr) tryCatch(
    stats::optim(x, fn, gr, method = "L-BFGS-B", lower = flo, upper = fup,
                 control = list(maxit = maxit, factr = factr,
                                pgtol = gtol / 20)),
    cub_timeout = function(e) {
      timed_out <<- TRUE
      if (is.null(memo$best_x)) stop(e)
      list(par = memo$best_x, value = memo$best_f, convergence = 99L)
    },
    cub_frontier = function(e) {
      frontier_stop <<- TRUE
      list(par = memo$best_x, value = memo$best_f, convergence = 98L)
    })

  best <- NULL
  starts <- .with_seed(seed, lapply(seq_len(max(1L, nstart)), function(s)
    if (s == 1L) x0 else
      pmin(pmax(x0 + stats::rnorm(nd, 0, 0.30), flo + 1e-6), fup - 1e-6)))
  for (x in starts) {
    if (timed_out || frontier_stop) break
    r <- try(run(x, 1e7), silent = TRUE)
    if (inherits(r, "try-error")) next
    if (is.null(best) || r$value < best$value) best <- r
  }
  if (is.null(best))
    stop(sprintf("cub_fit(%s): every start failed", label))

  ## tightening restarts until the projected gradient certifies KKT
  for (k in 1:3) {
    if (timed_out || frontier_stop) break
    if (cub_proj_gmax(gr(best$par), best$par, flo, fup) < gtol) break
    r2 <- try(run(best$par, 1e5), silent = TRUE)
    if (inherits(r2, "try-error") || r2$value >= best$value - 1e-14) break
    best <- r2
  }

  nll <- best$value / sc
  th <- fo(best$par); names(th) <- co$nms
  gpr <- if (timed_out || frontier_stop) {
    g <- co$ev(th, Q, grad = TRUE)$grad * sc
    if (!is.null(jacf))
      g <- as.vector(crossprod(if (is.function(jacf)) jacf(best$par) else jacf, g))
    cub_proj_gmax(g, best$par, flo, fup)
  } else cub_proj_gmax(gr(best$par), best$par, flo, fup)
  bnd <- if (is.null(tmap))
    c(paste0(co$nms[th <= lo + 1e-3], "[lo]"),
      paste0(co$nms[th >= up - 1e-3], "[up]")) else character(0)
  bnat <- if (is.null(tmap)) cub_nat_bnd(th, co, lo, up) else character(0)
  ok <- (gpr < gtol) && !timed_out && !frontier_stop

  structure(list(
    label = label, spec = spec, rho_free = rho_free, th = th,
    ll = -nll, p = nd, p_full = p, Q = Q, co = co, D = D,
    n = D$n, N = D$N, tmap = tmap, lo = lo, up = up,
    conv = best$convergence, gmax = gpr, gtol = gtol, boundary = bnd,
    boundary_nat = bnat, timed_out = timed_out, frontier_stop = frontier_stop,
    kkt_informative = ok && !length(bnat),
    hash = D$hash, ok = ok,
    nest_ok = NA, nest_ok_lr = NA, nest_gap = NA_real_,
    aic  = 2 * nll + 2 * nd,
    bic  = 2 * nll + log(D$n) * nd,
    bicN = 2 * nll + log(D$N) * nd), class = "cub_fit")
}

#' @export
print.cub_fit <- function(x, ...) {
  cat(cub_fit_line(x), "\n")
  invisible(x)
}

#' @export
coef.cub_fit <- function(object, ...) object$th

#' @export
logLik.cub_fit <- function(object, ...) {
  structure(object$ll, df = object$p, nobs = object$N, class = "logLik")
}

#' @export
nobs.cub_fit <- function(object, ...) object$N

#' @export
vcov.cub_fit <- function(object, ...) cub_vcov(object, ...)

cub_fit_line <- function(f) sprintf(
  "  %-30s p=%2d  ll=%13.4f  AIC=%10.2f  BIC_N=%10.2f  |g|/N=%.1e %-9s%s%s",
  f$label, f$p, f$ll, f$aic, f$bicN, f$gmax,
  if (isTRUE(f$timed_out)) "TIMEOUT" else if (isTRUE(f$frontier_stop))
    "FRONTIER" else if (f$ok) "KKT-ok" else "NOCONV",
  if (length(f$boundary_nat))
    paste0(" | FRONTIER: ", paste(f$boundary_nat, collapse = ", ")) else "",
  if (isFALSE(f$nest_ok))
    sprintf(" | NESTING AUDIT: %s (%.1e)",
            if (isFALSE(f$nest_ok_lr)) "FAIL" else "strict-only",
            f$nest_gap) else "")

cub_pad_start <- function(f_prev, D, spec, rho_free = TRUE, sigma0 = 0.45) {
  co <- cub_core(D, spec, rho_free)
  v <- numeric(co$p); names(v) <- co$nms
  if (co$re) {
    v["log.L11"] <- log(sigma0)
    if ("log.L22" %in% co$nms) v["log.L22"] <- log(sigma0)
  }
  k <- intersect(names(f_prev$th), co$nms)
  v[k] <- f_prev$th[k]
  as.numeric(v)
}

## Fit one rung of the ladder, warm-started from every rung it nests.
## A nested model attaining a higher log-likelihood than the model nesting
## it is an optimisation failure; the audit is reported at a strict 1e-6
## and at a tolerance anchored to the quadrature error (nest_tol).
cub_fit_rung <- function(D, spec, label, fits, parents = character(0),
                         rho_free = TRUE, Q = 15L, nstart = 1L,
                         nest_tol = 1e-2, gtol = 1e-4, deadline = NULL) {
  llref <- if (length(parents))
    max(vapply(fits[parents], `[[`, 0, "ll")) else -Inf
  starts <- if (!length(parents)) list(NULL) else c(
    lapply(parents, function(nm) cub_pad_start(fits[[nm]], D, spec, rho_free)),
    lapply(c(0.20, 0.75), function(s)
      cub_pad_start(fits[[parents[1]]], D, spec, rho_free, s)))
  best <- NULL; used <- 0L
  for (st in starts) {
    used <- used + 1L
    f <- try(cub_fit(D, spec, rho_free, Q = Q, nstart = nstart, start = st,
                     label = label, seed = 11L + 7L * used, gtol = gtol,
                     deadline = deadline),
             silent = TRUE)
    if (inherits(f, "try-error")) next
    if (is.null(best) || f$ll > best$ll) best <- f
    if (best$ll >= llref - 1e-6 && best$ok) break
    if (isTRUE(best$timed_out)) break
    ## a fit that has reached a natural frontier is not rescued by another
    ## start from the same parents: the frontier is a property of the data
    if (best$ll >= llref - 1e-6 && length(best$boundary_nat)) break
  }
  if (is.null(best)) stop(sprintf("cub_fit_rung(%s): total failure", label))
  gap <- if (is.finite(llref)) best$ll - llref else NA_real_
  best$nest_gap   <- gap
  best$nest_ok    <- if (is.finite(gap)) gap >= -1e-6 else NA
  best$nest_ok_lr <- if (is.finite(gap)) gap >= -nest_tol else NA
  best$n_starts   <- used
  best
}

## ---------------------------------------------------------------------
## restriction maps
## ---------------------------------------------------------------------

cub_map_fix <- function(f, k, val) {                  # fix coordinate k
  p <- f$co$p; idx <- setdiff(seq_len(p), k)
  M <- matrix(0, p, p - 1L); M[cbind(idx, seq_len(p - 1L))] <- 1
  e <- numeric(p); e[k] <- val
  list(fo = function(x) as.vector(M %*% x) + e, jac = M, nd = p - 1L,
       x0 = f$th[idx], lo = f$lo[idx], up = f$up[idx])
}
cub_map_equal <- function(f, k1, k2) {                # theta[k2] = theta[k1]
  p <- f$co$p; idx <- setdiff(seq_len(p), k2)
  M <- matrix(0, p, p - 1L); M[cbind(idx, seq_len(p - 1L))] <- 1
  M[k2, match(k1, idx)] <- 1
  list(fo = function(x) as.vector(M %*% x), jac = M, nd = p - 1L,
       x0 = f$th[idx], lo = f$lo[idx], up = f$up[idx])
}
cub_map_rho <- function(f, r) {            # fix rho_12 = r, free log sigma_2
  p <- f$co$p; iv <- f$co$iv; i2 <- iv[2]; i3 <- iv[3]
  idx <- setdiff(seq_len(p), c(i2, i3)); nf <- length(idx)
  L <- f$co$chol_of(f$th); s2 <- sqrt(L$L21^2 + L$L22^2)
  c0 <- log(max(s2, 1e-3)); k <- 0.5 * log(max(1 - r^2, 1e-12))
  list(
    fo = function(x) {
      t <- numeric(p); t[idx] <- x[1:nf]
      t[i2] <- x[nf + 1L] + k; t[i3] <- r * exp(x[nf + 1L]); t
    },
    jac = function(x) {
      J <- matrix(0, p, nf + 1L)
      J[cbind(idx, seq_len(nf))] <- 1
      J[i2, nf + 1L] <- 1; J[i3, nf + 1L] <- r * exp(x[nf + 1L]); J
    },
    nd = nf + 1L, x0 = c(f$th[idx], c0),
    lo = c(f$lo[idx], -6), up = c(f$up[idx], 1.5))
}
