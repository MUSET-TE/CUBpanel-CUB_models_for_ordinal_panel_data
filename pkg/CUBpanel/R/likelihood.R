## Marginal likelihood, analytic gradient and respondent scores.
##
## Sigma is parameterised through its Cholesky factor:
##     u_i = L11 z1 ,  v_i = L21 z1 + L22 z2
##     L11 = exp(a) , L22 = exp(b) , L21 free
##     sigma1^2 = L11^2 , sigma2^2 = L21^2 + L22^2 , sigma12 = L11 L21
##     rho12    = L21 / sqrt(L21^2 + L22^2)
## so rho12 = 0 <=> L21 = 0, an INTERIOR point.
##
## Specification rungs:
##     "SB"       degenerate shifted binomial (lower boundary)
##     "0"        pooled three-component mixture, Sigma = 0
##     "LAG"      pooled, observation-driven dynamics
##     "RE"       correlated subject effects, no dynamics
##     "RE-LAG"   subject effects and dynamics
##     "CRE-LAG"  adds the correlated-random-effects block

CUB_SPECS <- c("SB", "0", "LAG", "RE", "RE-LAG", "CRE-LAG")

#' Likelihood closure for one specification rung
#'
#' Builds the design of one rung and returns a closure \code{ev} that
#' evaluates the marginal log-likelihood, its analytic gradient, the
#' respondent score contributions, posterior quantities and predicted
#' category probabilities on a fixed Gauss-Hermite product grid.
#'
#' @param D an object returned by \code{\link{cub_prepare}}.
#' @param spec one of \code{"SB"}, \code{"0"}, \code{"LAG"}, \code{"RE"},
#'   \code{"RE-LAG"}, \code{"CRE-LAG"}.
#' @param rho_free estimate the correlation of the two respondent effects
#'   (\code{FALSE} gives a diagonal covariance).
#' @return A list with the closure \code{ev(th, Q, grad, scores, post,
#'   pred, quant)}, a looped reference implementation \code{ev_ref},
#'   parameter names and index vectors.
#' @export
cub_core <- function(D, spec, rho_free = TRUE) {
  if (!(spec %in% CUB_SPECS))
    stop("spec must be one of: ", paste(CUB_SPECS, collapse = ", "))
  lag <- spec %in% c("LAG", "RE-LAG", "CRE-LAG")
  mk  <- spec == "CRE-LAG"
  re  <- spec %in% c("RE", "RE-LAG", "CRE-LAG")
  use_u <- use_s <- spec != "SB"
  if (lag && !D$info$lag_ok)
    stop("lagged specifications are unavailable: max T_i < 3")
  re2 <- re && !identical(D$re_dims, 1L)       # bivariate effects?
  if (!re2) rho_free <- FALSE

  X <- D$Xb; if (lag) X <- cbind(X, D$Xl); if (mk) X <- cbind(X, D$Xm)
  W <- NULL; Z <- NULL
  if (use_u) { W <- D$Wb; if (lag) W <- cbind(W, D$Wl); if (mk) W <- cbind(W, D$Wm) }
  if (use_s) Z <- D$Z

  n <- D$n; N <- D$N; m <- D$m; y <- D$y; gi <- D$gi; cs <- D$cs
  Ind <- as.numeric(y == cs)
  lck <- lchoose(m - 1L, y - 1L); y1 <- y - 1L; my <- m - y

  kx <- ncol(X)
  kw <- if (use_u) ncol(W) else 0L
  kz <- if (use_s) ncol(Z) else 0L
  nv <- if (!re) 0L else if (!re2) 1L else if (rho_free) 3L else 2L
  ib <- seq_len(kx)
  ig <- if (kw) kx + seq_len(kw) else integer(0)
  ia <- if (kz) kx + kw + seq_len(kz) else integer(0)
  iv <- if (re) kx + kw + kz + seq_len(nv) else integer(0)
  p  <- kx + kw + kz + nv
  nms <- c(paste0("xi:", colnames(X)),
           if (kw) paste0("ups:", colnames(W)),
           if (kz) paste0("del:", colnames(Z)),
           if (re) c("log.L11", if (re2) "log.L22", if (rho_free) "L21"))

  chol_of <- function(th) {
    list(L11 = exp(unname(th[iv[1]])),
         L22 = if (re2) exp(unname(th[iv[2]])) else 0,
         L21 = if (rho_free) unname(th[iv[3]]) else 0)
  }
  ## univariate rule when only the feeling effect is present
  grid_of <- function(Q) {
    if (re2) return(cub_gh2(Q))
    g <- cub_gh1(Q)
    list(z1 = g$z, z2 = rep(0, length(g$z)), w = g$w, lw = log(g$w), Q = Q)
  }

  ev <- function(th, Q = 15L, grad = TRUE, scores = FALSE, post = FALSE,
                 pred = FALSE, quant = FALSE) {
    if (quant) pred <- TRUE
    if (pred)  post <- TRUE
    th <- as.numeric(th)
    stopifnot(length(th) == p, all(is.finite(th)))

    lam0 <- as.vector(X %*% th[ib])
    eta0 <- if (use_u) as.vector(W %*% th[ig]) else NULL
    del  <- if (use_s) .pl(as.vector(Z %*% th[ia])) else NULL

    if (re) {
      G <- grid_of(Q); L <- chol_of(th)
      uq <- L$L11 * G$z1
      vq <- L$L21 * G$z1 + L$L22 * G$z2
      lw <- G$lw
    } else { G <- NULL; L <- NULL; uq <- 0; vq <- 0; lw <- 0 }
    nQ <- length(uq)

    LAM <- outer(lam0, uq, "+")
    lp <- .pll(LAM); lq <- .pll(-LAM); P <- exp(lp)
    B  <- exp(lck + y1 * lp + my * lq)
    UP <- if (use_u) .pl(outer(eta0, vq, "+")) else NULL
    Gm <- if (use_u) (1 - UP) * B + UP / m else B
    F_ <- if (use_s) del * Ind + (1 - del) * Gm else Gm
    F_ <- pmax(F_, 1e-300); dim(F_) <- c(n, nQ)
    LF <- log(F_); dim(LF) <- c(n, nQ)

    A  <- .rsum(LF, gi) + rep(lw, each = N)
    mx <- A[cbind(seq_len(N), max.col(A, ties.method = "first"))]
    Lc <- mx + log(rowSums(exp(A - mx)))
    ll <- sum(Lc)
    o <- list(ll = ll, nll = if (is.finite(ll)) -ll else 1e10, lc = Lc)
    if (!(grad || scores || post)) return(o)
    Wq <- exp(A - Lc)

    if (grad || scores) {
      Wr <- Wq[gi, , drop = FALSE]; iF <- 1 / F_
      od <- if (use_s) (1 - del) else 1
      ou <- if (use_u) (1 - UP) else 1
      dlam <- iF * (od * ou * B * (y1 - (m - 1) * P))
      glam <- rowSums(Wr * dlam)
      g <- numeric(p)
      g[ib] <- as.vector(crossprod(X, glam))
      deta <- NULL; geta <- NULL; gzet <- NULL
      if (use_u) {
        deta <- iF * (od * UP * (1 - UP) * (1 / m - B))
        geta <- rowSums(Wr * deta)
        g[ig] <- as.vector(crossprod(W, geta))
      }
      if (use_s) {
        dzet <- iF * (del * (1 - del) * (Ind - Gm))
        gzet <- rowSums(Wr * dzet)
        g[ia] <- as.vector(crossprod(Z, gzet))
      }
      if (re) {
        cl <- colSums(Wr * dlam); ce <- colSums(Wr * deta)
        g[iv[1]] <- sum(cl * uq)                  # d u / d log L11 = u
        if (re2) g[iv[2]] <- sum(ce * (L$L22 * G$z2))  # d v / d log L22
        if (rho_free) g[iv[3]] <- sum(ce * G$z1)  # d v / d L21     = z1
      }
      o$grad <- -g
      if (scores) {
        Sc <- matrix(0, N, p)
        Sc[, ib] <- .rsum(X * glam, gi)
        if (use_u) Sc[, ig] <- .rsum(W * geta, gi)
        if (use_s) Sc[, ia] <- .rsum(Z * gzet, gi)
        if (re) {
          Dl <- .rsum(Wr * dlam, gi); De <- .rsum(Wr * deta, gi)
          Sc[, iv[1]] <- as.vector(Dl %*% uq)
          if (re2) Sc[, iv[2]] <- as.vector(De %*% (L$L22 * G$z2))
          if (rho_free) Sc[, iv[3]] <- as.vector(De %*% G$z1)
        }
        o$scores <- Sc
      }
    }

    if (post) {
      Up <- if (re) as.vector(Wq %*% uq) else rep(0, N)
      Vp <- if (re) as.vector(Wq %*% vq) else rep(0, N)
      o$post <- list(
        Wq = Wq, uq = uq, vq = vq, wpri = if (re) G$w else 1,
        lam0 = lam0, eta0 = if (use_u) eta0 else rep(NA_real_, n),
        del = if (use_s) del else rep(0, n), Up = Up, Vp = Vp,
        xi  = .pl(lam0 + Up[gi]),
        ups = if (use_u) .pl(eta0 + Vp[gi]) else rep(0, n),
        sdU = if (re) sqrt(pmax(as.vector(Wq %*% uq^2) - Up^2, 0)) else rep(0, N),
        sdV = if (re) sqrt(pmax(as.vector(Wq %*% vq^2) - Vp^2, 0)) else rep(0, N))
    }

    if (pred) {
      wpri <- if (re) G$w else 1
      Pm <- matrix(0, n, m)
      rv <- 0:(m - 1L); lchv <- lchoose(m - 1L, rv)
      for (q in seq_len(nQ)) {
        lpr <- .pll(lam0 + uq[q]); lqr <- .pll(-(lam0 + uq[q]))
        BM  <- exp(outer(lpr, rv) + outer(lqr, rev(rv)) + rep(lchv, each = n))
        upq <- if (use_u) .pl(eta0 + vq[q]) else 0
        Pm  <- Pm + wpri[q] * ((1 - upq) * BM + upq / m)
      }
      if (use_s) { Pm <- (1 - del) * Pm; Pm[, cs] <- Pm[, cs] + del }
      o$pred <- list(Pm = Pm, Qpred = Q, Uq = NULL, Vq = NULL)
      if (quant) {
        qt <- function(nd, probs = c(0.025, 0.975)) {
          if (!re) return(cbind(rep(0, N), rep(0, N)))
          o2 <- order(nd); nds <- nd[o2]; Wo <- Wq[, o2, drop = FALSE]
          t(apply(Wo, 1, function(w) {
            sw <- sum(w)
            if (!is.finite(sw) || sw <= 0) return(range(nds))
            cw <- cumsum(w) / sw
            cwm <- cw - w / (2 * sw)                    # Hazen positions
            ok <- c(TRUE, diff(cwm) > 0)
            stats::approx(cwm[ok], nds[ok], xout = probs,
                          rule = 2, ties = "ordered")$y
          }))
        }
        o$pred$Uq <- qt(uq); o$pred$Vq <- qt(vq)
      }
    }
    o
  }

  ## Transparent looped reference, used only by self-check C5, on a
  ## subset of respondents so that its cost does not grow with N.
  ev_ref <- function(th, Q, subj = seq_len(N)) {
    stopifnot(re, use_u, use_s)
    lam0 <- as.vector(X %*% th[ib]); eta0 <- as.vector(W %*% th[ig])
    del  <- stats::plogis(as.vector(Z %*% th[ia]))
    G <- grid_of(Q); L <- chol_of(th)
    uq <- L$L11 * G$z1; vq <- L$L21 * G$z1 + L$L22 * G$z2
    tot <- 0
    for (i in subj) {
      k <- which(gi == i); acc <- numeric(length(uq))
      for (q in seq_along(uq)) {
        pr <- stats::plogis(lam0[k] + uq[q])
        up <- stats::plogis(eta0[k] + vq[q])
        bb <- stats::dbinom(y[k] - 1L, m - 1L, pr)
        acc[q] <- sum(log(del[k] * (y[k] == cs) +
                            (1 - del[k]) * ((1 - up) * bb + up / m))) + G$lw[q]
      }
      tot <- tot + .lse(acc)
    }
    tot
  }

  list(ev = ev, ev_ref = ev_ref, chol_of = chol_of, grid_of = grid_of,
       p = p, nms = nms, re = re, re2 = re2, rho_free = rho_free, spec = spec, use_u = use_u,
       use_s = use_s, lag = lag, mk = mk, kx = kx, kw = kw, kz = kz,
       ib = ib, ig = ig, ia = ia, iv = iv, X = X, W = W, Z = Z, D = D)
}
