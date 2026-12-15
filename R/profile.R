## Profile likelihood for sigma^2_1 and the correlation audit.
##
## Every profile fit receives a hard deadline.  A fit that hits the
## deadline is NOT used as a profile point (its log-likelihood is not a
## maximum, so its deviance would be overstated); the profile is reported
## as truncated instead.

.deadline <- function(t0, budget)
  if (is.finite(budget)) t0 + budget else NULL

#' Profile interval for sigma^2_1
#'
#' @param f a fitted random-effects rung (\code{\link{cub_fit}}).
#' @param lev confidence level.
#' @param nexp,maxit bracketing expansions and bisection steps per side.
#' @param budget seconds; a hard limit on the whole profile.
#' @return A list with the estimate and limits; a limit that could not be
#'   bracketed within the budget is flagged and reported as an inequality.
#' @export
cub_profile_s1 <- function(f, lev = 0.95, nexp = 6L, maxit = 7L,
                           budget = 150) {
  t0 <- Sys.time(); dl <- .deadline(t0, budget)
  k <- f$co$iv[1]
  ## On the boundary sigma^2_1 = 0 the likelihood-ratio statistic follows
  ## the 50:50 mixture of chi^2_0 and chi^2_1, so the 95 per cent set is
  ## one-sided, closed at zero, with the chi^2_1 0.90 quantile as cut-off.
  at_bnd <- f$th[[k]] <= f$lo[k] + 1e-3 || exp(f$th[[k]]) < CUB_SIGMA_MIN
  cutv <- if (at_bnd) stats::qchisq(1 - 2 * (1 - lev), 1) / 2
          else stats::qchisq(lev, 1) / 2
  pfx <- function(val) {
    r <- try(cub_fit(f$D, f$spec, f$rho_free, Q = f$Q, nstart = 1L,
                     tmap = cub_map_fix(f, k, val), label = "", maxit = 300L,
                     gtol = f$gtol, deadline = dl), silent = TRUE)
    if (inherits(r, "try-error") || isTRUE(r$timed_out)) NA_real_ else r$ll
  }
  side <- function(dir) {
    lo_ <- f$th[[k]]; step <- 0.4; hi_ <- NA_real_
    for (j in seq_len(nexp)) {
      cand <- f$th[[k]] + dir * step
      v <- pfx(cand)
      if (is.na(v)) return(c(cand, 0))
      if (f$ll - v >= cutv) { hi_ <- cand; break }
      lo_ <- cand; step <- step * 1.8
    }
    if (is.na(hi_)) return(c(f$th[[k]] + dir * step, 0))
    for (j in seq_len(maxit)) {
      mid <- (lo_ + hi_) / 2
      v <- pfx(mid)
      if (is.na(v)) break
      if (f$ll - v < cutv) lo_ <- mid else hi_ <- mid
    }
    c((lo_ + hi_) / 2, 1)
  }
  Up <- side(+1)
  if (at_bnd) {
    return(list(par = "sigma2_1", est = 0, lo = 0, hi = exp(2 * Up[1]),
                lo_ok = TRUE, hi_ok = Up[2] == 1, at_boundary = TRUE,
                secs = .el(t0)))
  }
  Lo <- side(-1)
  list(par = "sigma2_1", est = exp(2 * f$th[[k]]),
       lo = exp(2 * Lo[1]), hi = exp(2 * Up[1]),
       lo_ok = Lo[2] == 1, hi_ok = Up[2] == 1, at_boundary = FALSE,
       secs = .el(t0))
}

cub_profile_s1_grid <- function(f, lo = 0.28, hi = 1.25, ngrid = 7L,
                                budget = 180) {
  k <- f$co$iv[1]; t0 <- Sys.time(); dl <- .deadline(t0, budget)
  g <- seq(log(lo), log(hi), length.out = ngrid)
  rows <- list()
  for (v in g) {
    r <- try(cub_fit(f$D, f$spec, f$rho_free, Q = f$Q, nstart = 1L,
                     tmap = cub_map_fix(f, k, v), label = "", maxit = 300L,
                     gtol = f$gtol, deadline = dl), silent = TRUE)
    if (inherits(r, "try-error")) next
    if (isTRUE(r$timed_out)) break
    rows[[length(rows) + 1L]] <- data.frame(
      sigma2_1 = exp(2 * v), loglik = r$ll, deviance = 2 * (f$ll - r$ll))
  }
  if (length(rows)) do.call(rbind, rows) else NULL
}

cub_fmt_profile <- function(p) if (isTRUE(p$at_boundary)) sprintf(
  "%s = 0 (on the boundary)   95%% one-sided profile set [0, %s]   (50:50 chi^2_0 : chi^2_1 reference)",
  p$par, if (p$hi_ok) sprintf("%.4f", p$hi) else sprintf("> %.3g", p$hi)) else sprintf(
  "%s = %.4f   95%% profile [%s, %s]", p$par, p$est,
  if (p$lo_ok) sprintf("%.4f", p$lo) else sprintf("< %.3g", p$lo),
  if (p$hi_ok) sprintf("%.4f", p$hi) else sprintf("> %.3g", p$hi))

#' Correlation audit: chi-squared(1) test and profile for rho_12
#'
#' Because the covariance is parameterised through its Cholesky factor,
#' \eqn{\rho_{12}=0} is an interior point and the restriction is an
#' ordinary likelihood ratio on one degree of freedom.
#'
#' @param f_free the rung with a free correlation.
#' @param f_diag the same rung with a diagonal covariance.
#' @param grid values of \eqn{\rho_{12}} at which to profile.
#' @param budget seconds; a hard limit on the profile.
#' @return A list with the LR statistic, p-value, estimate, the profile
#'   table and the 95 per cent set on the grid.
#' @export
cub_rho_audit <- function(f_free, f_diag,
                          grid = c(-0.3, 0, 0.3, 0.5, 0.7, 0.9),
                          budget = 160) {
  stopifnot(f_free$co$rho_free, !f_diag$co$rho_free)
  lr <- max(2 * (f_free$ll - f_diag$ll), 0)
  pv <- stats::pchisq(lr, 1, lower.tail = FALSE)
  L <- f_free$co$chol_of(f_free$th); s2 <- sqrt(L$L21^2 + L$L22^2)
  rh <- if (s2 > 0) L$L21 / s2 else NA_real_
  t0 <- Sys.time(); prof <- NULL; truncated <- FALSE
  if (is.finite(budget) && budget > 0) {
    dl <- .deadline(t0, budget); rows <- list()
    for (r in grid) {
      fr <- try(cub_fit(f_free$D, f_free$spec, TRUE, Q = f_free$Q,
                        nstart = 1L, tmap = cub_map_rho(f_free, r),
                        label = "", maxit = 300L, gtol = f_free$gtol,
                        deadline = dl), silent = TRUE)
      if (inherits(fr, "try-error")) next
      if (isTRUE(fr$timed_out)) { truncated <- TRUE; break }
      rows[[length(rows) + 1L]] <- data.frame(
        rho = r, loglik = fr$ll, deviance = 2 * (f_free$ll - fr$ll))
    }
    if (length(rows)) prof <- do.call(rbind, rows)
  }
  ci <- c(NA_real_, NA_real_)
  if (!is.null(prof) && nrow(prof) >= 3L) {
    ok <- prof$deviance <= stats::qchisq(0.95, 1)
    if (any(ok)) ci <- range(prof$rho[ok])
  }
  list(lr = lr, p = pv, rho = rh, prof = prof, ci = ci,
       truncated = truncated, grid = grid,
       informative = lr >= stats::qchisq(0.95, 1), secs = .el(t0))
}
