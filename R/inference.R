## Observed information, clustered sandwich, natural variance
## components, average marginal effects, Wald and chi-bar-squared tests.

## Central differences of the ANALYTIC score: one order of accuracy lost
## instead of two.
cub_hess <- function(f, rel = 1e-4) {
  th <- f$th; p <- length(th); h <- rel * pmax(abs(th), 1)
  H <- matrix(0, p, p)
  for (i in seq_len(p)) {
    e <- numeric(p); e[i] <- h[i]
    H[, i] <- (f$co$ev(th + e, f$Q)$grad - f$co$ev(th - e, f$Q)$grad) / (2 * h[i])
  }
  (H + t(H)) / 2
}

#' Covariance matrix of the estimates
#'
#' Inverse observed information, optionally sandwiched with the
#' respondent-clustered outer product of scores (the default).
#'
#' @param f a fitted rung (\code{\link{cub_fit}}), unrestricted.
#' @param cluster use the respondent-clustered sandwich.
#' @param rel relative step of the central differences.
#' @return A matrix with attributes \code{kappa} (condition number of the
#'   information), \code{pd} and \code{score_sum}.
#' @export
cub_vcov <- function(f, cluster = TRUE, rel = 1e-4) {
  if (!is.null(f$tmap))
    stop("cub_vcov: restricted fit; standard errors are not reported")
  H <- cub_hess(f, rel)
  e <- eigen(H, symmetric = TRUE); pdef <- min(e$values) > 0
  Hi <- if (pdef) chol2inv(chol(H)) else {
    d <- e$values; d[abs(d) < max(abs(d)) * 1e-10] <- Inf
    e$vectors %*% diag(1 / d) %*% t(e$vectors)
  }
  V <- Hi; ssum <- NA_real_
  if (cluster) {
    Sc <- f$co$ev(f$th, f$Q, grad = FALSE, scores = TRUE)$scores
    ssum <- max(abs(colSums(Sc))); Nc <- nrow(Sc)
    V <- Hi %*% (crossprod(Sc) * Nc / max(Nc - 1, 1)) %*% Hi
  }
  dimnames(V) <- list(f$co$nms, f$co$nms)
  attr(V, "kappa") <- max(abs(e$values)) / min(abs(e$values))
  attr(V, "pd") <- pdef; attr(V, "score_sum") <- ssum
  V
}

cub_vc_natural <- function(f, V = NULL) {
  co <- f$co; if (!co$re) return(NULL)
  i <- co$iv; L <- co$chol_of(f$th)
  bad <- length(cub_nat_bnd(f$th, co, f$lo, f$up)) > 0L
  if (!co$re2) {
    est <- c(sigma2_1 = L$L11^2)
    J <- matrix(2 * L$L11^2, 1, 1)
    Vn <- if (!is.null(V)) J %*% V[i, i, drop = FALSE] %*% t(J) else NULL
    se <- if (!is.null(Vn) && !bad) sqrt(pmax(diag(Vn), 0)) else NA_real_
    return(list(est = est, se = se, J = J, Vnat = Vn,
                V12 = Vn, boundary = bad))
  }
  L11 <- L$L11; L22 <- L$L22; L21 <- L$L21
  s21 <- L11^2; s22 <- L21^2 + L22^2; s12 <- L11 * L21
  s2 <- sqrt(s22); rho <- if (s2 > 1e-12) L21 / s2 else NA_real_
  est <- c(sigma2_1 = s21, sigma2_2 = s22, sigma_12 = s12, rho_12 = rho)
  J <- if (co$rho_free)
    rbind(c(2 * s21, 0, 0),
          c(0, 2 * L22^2, 2 * L21),
          c(s12, 0, L11),
          c(0,
            if (s2 > 1e-12) -L21 * L22^2 / s2^3 else 0,
            if (s2 > 1e-12)  L22^2 / s2^3 else 0))
  else rbind(c(2 * s21, 0), c(0, 2 * L22^2), c(0, 0), c(0, 0))
  Vn <- NULL; se <- rep(NA_real_, 4L)
  if (!is.null(V)) {
    Vn <- J %*% V[i, i, drop = FALSE] %*% t(J)
    se <- sqrt(pmax(diag(Vn), 0))
  }
  ## at a frontier the natural variance components have no valid
  ## delta-method standard errors: withhold all of them
  if (bad) se[] <- NA_real_
  if (!co$rho_free) se[3:4] <- NA_real_
  list(est = est, se = se, J = J, Vnat = Vn,
       V12 = if (!is.null(Vn)) Vn[1:3, 1:3, drop = FALSE] else NULL,
       boundary = bad)
}

#' Chi-bar-squared p-value for a single variance on its boundary
#'
#' For H0: sigma^2_1 = 0 with one variance component the reference law is
#' the 50:50 mixture of chi-squared(0) and chi-squared(1).
#' @param lr likelihood-ratio statistic.
#' @return The p-value.
#' @noRd
cub_chibar1 <- function(lr) 0.5 * stats::pchisq(lr, 1, lower.tail = FALSE)

#' Two average marginal effects per coefficient
#'
#' \code{AME} is the average derivative of the quantity named in the
#' coefficient's own equation, on the (0,1) scale.  \code{AME_ER} is the
#' average derivative of \eqn{E(R_{it})} on the category scale.  They can
#' disagree in sign: raising the uncertainty weight pulls the conditional
#' mean towards \eqn{(m+1)/2}.
#'
#' @param f a fitted rung.
#' @param V optional covariance matrix, for delta-method standard errors.
#' @param Q quadrature order.
#' @return A data frame with one row per coefficient.
#' @export
cub_ame <- function(f, V = NULL, Q = f$Q) {
  co <- f$co; m <- co$D$m; cs <- co$D$cs; n <- co$D$n; p <- co$p
  amef <- function(th) {
    lam0 <- as.vector(co$X %*% th[co$ib])
    eta0 <- if (co$use_u) as.vector(co$W %*% th[co$ig]) else NULL
    del  <- if (co$use_s) .pl(as.vector(co$Z %*% th[co$ia])) else rep(0, n)
    if (co$re) {
      G <- co$grid_of(Q); L <- co$chol_of(th)
      uq <- L$L11 * G$z1; vq <- L$L21 * G$z1 + L$L22 * G$z2; w <- G$w
    } else { uq <- 0; vq <- 0; w <- 1 }
    XI  <- .pl(outer(lam0, uq, "+"))
    UPS <- if (co$use_u) .pl(outer(eta0, vq, "+")) else matrix(0, n, length(uq))
    mub <- 1 + (m - 1) * XI
    muG <- (1 - UPS) * mub + UPS * (m + 1) / 2
    d_xi_o <- mean(as.vector((XI * (1 - XI)) %*% w))
    d_up_o <- if (co$use_u) mean(as.vector((UPS * (1 - UPS)) %*% w)) else 0
    d_dl_o <- mean(del * (1 - del))
    d_xi_y <- mean(as.vector(((1 - del) * ((1 - UPS) * (m - 1) * XI * (1 - XI))) %*% w))
    d_up_y <- if (co$use_u)
      mean(as.vector(((1 - del) * (((m + 1) / 2 - mub) * UPS * (1 - UPS))) %*% w)) else 0
    d_dl_y <- mean(del * (1 - del) * (cs - as.vector(muG %*% w)))
    o <- numeric(2 * p)
    o[co$ib] <- d_xi_o * th[co$ib]; o[p + co$ib] <- d_xi_y * th[co$ib]
    if (co$use_u) { o[co$ig] <- d_up_o * th[co$ig]; o[p + co$ig] <- d_up_y * th[co$ig] }
    if (co$use_s) { o[co$ia] <- d_dl_o * th[co$ia]; o[p + co$ia] <- d_dl_y * th[co$ia] }
    o
  }
  a <- amef(f$th)
  out <- data.frame(AME = a[seq_len(p)], se_AME = NA_real_, p_AME = NA_real_,
                    AME_ER = a[p + seq_len(p)], row.names = co$nms)
  if (is.null(V)) return(out)
  J <- vapply(seq_len(p), function(i) {
    h <- 1e-5 * max(abs(f$th[i]), 1); e <- numeric(p); e[i] <- h
    (amef(f$th + e) - amef(f$th - e)) / (2 * h)
  }, numeric(2 * p))
  se <- sqrt(pmax(diag(J %*% V %*% t(J)), 0))[seq_len(p)]
  out$se_AME <- se
  out$p_AME <- 2 * stats::pnorm(-abs(out$AME / se))
  out
}

#' Coefficient table with clustered standard errors
#'
#' @param f a fitted rung.
#' @param V covariance matrix (computed when \code{NULL}).
#' @param A marginal effects from \code{\link{cub_ame}}, optional.
#' @param truth optional named vector of generating values (simulation).
#' @return A list with the table \code{tab}, the covariance, natural
#'   variance components and conditioning diagnostics.
#' @export
cub_coeftab <- function(f, V = NULL, A = NULL, truth = NULL) {
  co <- f$co
  if (is.null(V)) V <- cub_vcov(f)
  se <- sqrt(pmax(diag(V), 0))
  bd <- co$nms %in% sub("\\[(lo|up)\\]$", "", f$boundary)
  z  <- ifelse(bd, NA_real_, f$th / se)
  tb <- data.frame(est = f$th, se = ifelse(bd, NA_real_, se), z = z,
                   p = 2 * stats::pnorm(-abs(z)), row.names = co$nms)
  if (!is.null(A)) {
    tb$AME <- A$AME; tb$p_AME <- A$p_AME; tb$AME_ER <- A$AME_ER
    ic <- grepl("\\(Intercept\\)$", co$nms)
    tb$AME[ic] <- NA; tb$p_AME[ic] <- NA; tb$AME_ER[ic] <- NA
    if (length(co$iv)) {
      tb$AME[co$iv] <- NA; tb$p_AME[co$iv] <- NA; tb$AME_ER[co$iv] <- NA
    }
  }
  ## Cholesky coordinates are reported for completeness, never tested
  if (length(co$iv)) { tb$z[co$iv] <- NA; tb$p[co$iv] <- NA }
  vn <- cub_vc_natural(f, V)
  if (!is.null(vn)) {
    nat <- data.frame(est = vn$est, se = vn$se, z = NA_real_, p = NA_real_,
                      row.names = names(vn$est))
    if (!is.null(A)) {
      nat$AME <- NA_real_; nat$p_AME <- NA_real_; nat$AME_ER <- NA_real_
    }
    tb <- rbind(tb, nat)
  }
  cover <- NA_integer_; ncmp <- NA_integer_
  if (!is.null(truth)) {
    tb <- cbind(True = truth[match(rownames(tb), names(truth))], tb)
    cmp <- is.finite(tb$True) & is.finite(tb$se)
    ncmp <- sum(cmp)
    cover <- sum(abs(tb$True[cmp] - tb$est[cmp]) / tb$se[cmp] < 1.96)
  }
  list(tab = tb, kappa = attr(V, "kappa"), pd = attr(V, "pd"),
       score_sum = attr(V, "score_sum"), V = V, vcn = vn,
       cover = cover, ncomparable = ncmp, label = f$label,
       kkt_informative = f$kkt_informative)
}

cub_wald <- function(f, V, nms, what = "") {
  miss <- setdiff(nms, f$co$nms)
  if (length(miss) || !length(nms)) return(NULL)
  i <- match(nms, f$co$nms)
  st <- tryCatch(as.numeric(t(f$th[i]) %*% solve(V[i, i], f$th[i])),
                 error = function(e) NA_real_)
  c(W = st, df = length(i),
    p = stats::pchisq(st, length(i), lower.tail = FALSE))
}

#' Chi-bar-squared p-value for H0: Sigma = 0
#'
#' The reference law is obtained by exact projection of draws from the
#' estimated sampling distribution of \eqn{(\sigma^2_1,\sigma^2_2,\sigma_{12})}
#' onto the cone of positive semi-definite 2 x 2 matrices, in the metric
#' of the estimated information.
#'
#' @param V12 covariance of the three natural variance components.
#' @param lr observed likelihood-ratio statistic.
#' @param B number of simulation draws.
#' @param seed seed; the caller's RNG state is restored.
#' @param ngrid angular resolution of the projection.
#' @return A named vector with the p-value, the mean of the simulated
#'   statistic and \code{B}.
#' @export
cub_chibar <- function(V12, lr, B = 5000L, seed = 5L, ngrid = 721L) {
  bad <- c(p = NA_real_, mean_stat = NA_real_, B = B)
  if (is.null(V12) || any(!is.finite(V12))) return(bad)
  V12 <- (V12 + t(V12)) / 2
  e <- eigen(V12, symmetric = TRUE)
  if (min(e$values) <= 0) return(bad)
  A <- e$vectors %*% diag(1 / e$values) %*% t(e$vectors)
  L <- e$vectors %*% diag(sqrt(e$values)) %*% t(e$vectors)
  an <- seq(0, pi, length.out = ngrid + 1L)[-(ngrid + 1L)]
  Sv <- rbind(cos(an)^2, sin(an)^2, cos(an) * sin(an))
  AS <- A %*% Sv; den <- colSums(Sv * AS)
  Zs <- .with_seed(seed, matrix(stats::rnorm(3 * B), 3, B))
  stat <- vapply(seq_len(B), function(b) {
    z <- as.vector(L %*% Zs[, b])
    q0 <- as.numeric(t(z) %*% A %*% z)
    if (z[1] >= 0 && z[2] >= 0 && z[1] * z[2] - z[3]^2 >= 0) return(q0)
    nmr <- as.vector(crossprod(z, AS)); t_ <- pmax(nmr / den, 0)
    max(q0 - min(q0 - 2 * t_ * nmr + t_^2 * den), 0)
  }, 0)
  c(p = (1 + sum(stat >= lr - 1e-9)) / (1 + B), mean_stat = mean(stat), B = B)
}
