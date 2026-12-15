## Out-of-sample validation on the held-out final wave, with a
## random-effects proportional-odds benchmark that receives exactly the
## mixture's information set; and the memory profile.

cub_oos_prep <- function(D) {
  last <- stats::ave(D$wave_idx, D$gi, FUN = max) == D$wave_idx
  tr <- !last
  ## recentre every constructed feature on the training rows only
  D$Xl[, 1] <- D$Xl[, 1] - mean(D$Xl[tr, 1])
  D$Wl[, 1] <- D$Wl[, 1] - mean(D$Wl[tr, 1])
  srcv <- function(j) {
    b <- sub("_bar$", "", j)
    if (b == "lag_f") return(D$Xl[, 1])
    if (b == "lag_u") return(D$Wl[, 1])
    if (b %in% colnames(D$Xb)) return(D$Xb[, b])
    if (b %in% colnames(D$Wb)) return(D$Wb[, b])
    NULL
  }
  for (nm in c("Xm", "Wm")) {
    M <- D[[nm]]; if (is.null(M) || !ncol(M)) next
    for (j in colnames(M)) {
      v <- if (grepl("_bar$", j)) srcv(j) else NULL
      if (!is.null(v)) {
        mu <- tapply(v[tr], D$gi[tr], mean)
        w <- as.numeric(mu[as.character(D$gi)])
        M[, j] <- w - mean(w[tr])
      } else M[, j] <- M[, j] - mean(M[tr, j])
    }
    D[[nm]] <- M
  }
  list(train = cub_subset(D, tr), test = cub_subset(D, last))
}

## exactly the regressors the mixture sees, intercept excluded
cub_info_set <- function(D, spec, rho_free = TRUE) {
  co <- cub_core(D, spec, rho_free)
  M <- cbind(co$X, if (co$use_u) co$W, if (co$use_s) co$Z)
  M <- M[, colnames(M) != "(Intercept)", drop = FALSE]
  M[, !duplicated(colnames(M)), drop = FALSE]
}

cub_pred_cond <- function(f_tr, D_te, Qp) {
  co_te <- cub_core(D_te, f_tr$spec, f_tr$rho_free)
  E  <- f_tr$co$ev(f_tr$th, Qp, grad = FALSE, post = TRUE)$post
  th <- f_tr$th; m <- D_te$m; n <- D_te$n
  lam0 <- as.vector(co_te$X %*% th[co_te$ib])
  eta0 <- if (co_te$use_u) as.vector(co_te$W %*% th[co_te$ig]) else NULL
  del  <- if (co_te$use_s) .pl(as.vector(co_te$Z %*% th[co_te$ia])) else rep(0, n)
  P <- matrix(0, n, m); rv <- 0:(m - 1L); lchv <- lchoose(m - 1L, rv)
  for (q in seq_along(E$uq)) {
    lp <- .pll(lam0 + E$uq[q]); lq <- .pll(-(lam0 + E$uq[q]))
    BM <- exp(outer(lp, rv) + outer(lq, rev(rv)) + rep(lchv, each = n))
    up <- if (co_te$use_u) .pl(eta0 + E$vq[q]) else 0
    P  <- P + E$Wq[D_te$gi, q] * ((1 - up) * BM + up / m)
  }
  P <- (1 - del) * P
  if (co_te$use_s) P[, D_te$cs] <- P[, D_te$cs] + del
  P / rowSums(P)
}

cub_po_fit <- function(y, X, gi, m, Q = 20L) {
  g <- cub_gh1(Q); k <- ncol(X); N <- max(gi)
  nll <- function(th) {
    cut <- c(-Inf, cumsum(c(th[1], exp(th[2:(m - 1)]))), Inf)
    xb <- as.vector(X %*% th[m - 1 + seq_len(k)])
    s <- exp(th[m - 1 + k + 1])
    A <- matrix(0, N, Q)
    for (q in seq_len(Q)) {
      e <- xb + s * g$z[q]
      pr <- stats::plogis(cut[y + 1L] - e) - stats::plogis(cut[y] - e)
      A[, q] <- .rsum(log(pmax(pr, 1e-300)), gi)[, 1] + log(g$w[q])
    }
    mx <- A[cbind(seq_len(N), max.col(A, ties.method = "first"))]
    -sum(mx + log(rowSums(exp(A - mx))))
  }
  th0 <- c(stats::qlogis(min(max(mean(y <= 1) + .02, .01), .5)),
           rep(log(0.8), m - 2), numeric(k), log(0.5))
  r <- stats::optim(th0, nll, method = "BFGS",
                    control = list(maxit = 800L, reltol = 1e-11))
  r2 <- stats::optim(r$par, nll, method = "BFGS",
                     control = list(maxit = 800L, reltol = 1e-12))
  if (r2$value < r$value) r <- r2
  list(th = r$par, ll = -r$value, Q = Q, m = m, k = k, g = g)
}

cub_po_pred <- function(fit, ytr, Xtr, gtr, Xte, gte) {
  th <- fit$th; m <- fit$m; k <- fit$k; g <- fit$g; Q <- fit$Q; N <- max(gtr)
  cut <- c(-Inf, cumsum(c(th[1], exp(th[2:(m - 1)]))), Inf)
  s <- exp(th[m - 1 + k + 1]); bt <- th[m - 1 + seq_len(k)]
  xtr <- as.vector(Xtr %*% bt); A <- matrix(0, N, Q)
  for (q in seq_len(Q)) {
    e <- xtr + s * g$z[q]
    pr <- stats::plogis(cut[ytr + 1L] - e) - stats::plogis(cut[ytr] - e)
    A[, q] <- .rsum(log(pmax(pr, 1e-300)), gtr)[, 1] + log(g$w[q])
  }
  mx <- A[cbind(seq_len(N), max.col(A, ties.method = "first"))]
  W <- exp(A - mx); W <- W / rowSums(W)
  xte <- as.vector(Xte %*% bt); P <- matrix(0, length(xte), m)
  for (q in seq_len(Q)) {
    e <- xte + s * g$z[q]
    for (r in seq_len(m))
      P[, r] <- P[, r] + W[gte, q] *
        (stats::plogis(cut[r + 1L] - e) - stats::plogis(cut[r] - e))
  }
  P / rowSums(P)
}

cub_score_pred <- function(P, y) {
  m <- ncol(P); CP <- t(apply(P, 1, cumsum))
  I <- outer(y, seq_len(m), "<=") * 1
  c(logscore = -mean(log(pmax(P[cbind(seq_along(y), y)], 1e-300))),
    RPS = mean(rowSums((CP - I)^2)),
    hit = mean(apply(P, 1, which.max) == y),
    diss = 0.5 * sum(abs(
      as.numeric(table(factor(y, levels = seq_len(m)))) / length(y) -
        colMeans(P))))
}

cubpanel_oos <- function(D, f_dyn, ct) {
  sp <- cub_oos_prep(D); Dtr <- sp$train; Dte <- sp$test
  stopifnot(identical(Dtr$subj, Dte$subj))
  ftr <- cub_fit(Dtr, f_dyn$spec, f_dyn$rho_free, Q = f_dyn$Q, nstart = 1L,
                 start = f_dyn$th, label = "training fit (CUBpanel)",
                 gtol = ct$gtol)
  Pc  <- cub_pred_cond(ftr, Dte, max(ct$Qpred, ftr$Q))
  fsb <- cub_fit(Dtr, "SB", nstart = 2L, Q = ct$Q,
                 label = "training fit (shifted binomial)", gtol = ct$gtol)
  Psb <- cub_core(Dte, "SB")$ev(fsb$th, 1L, grad = FALSE,
                                pred = TRUE)$pred$Pm
  Xtr <- cub_info_set(Dtr, f_dyn$spec); Xte <- cub_info_set(Dte, f_dyn$spec)
  stopifnot(identical(colnames(Xtr), colnames(Xte)))
  pof <- cub_po_fit(Dtr$y, Xtr, Dtr$gi, D$m)
  Pp  <- cub_po_pred(pof, Dtr$y, Xtr, Dtr$gi, Xte, Dte$gi)
  sc <- rbind(cub_score_pred(Pc, Dte$y),
              cub_score_pred(Pp, Dte$y),
              cub_score_pred(Psb, Dte$y))
  rownames(sc) <- c(sprintf("CUBpanel(%s)", f_dyn$spec),
                    "Random-effects proportional odds",
                    "Shifted binomial")
  direction <- c(logscore = -1, RPS = -1, hit = +1, diss = -1)
  winner <- vapply(names(direction), function(k)
    if (sign(sc[1, k] - sc[2, k]) == sign(direction[[k]]))
      "CUBpanel" else "prop-odds", "")
  nwin <- sum(winner == "CUBpanel")
  list(scores = sc, n_test = Dte$n, regressors = colnames(Xtr),
       ll = c(CUBpanel = ftr$ll, prop_odds = pof$ll, shifted_binomial = fsb$ll),
       p  = c(CUBpanel = ftr$p, prop_odds = length(pof$th),
              shifted_binomial = fsb$p),
       winner = winner, n_win = nwin,
       verdict = if (nwin >= 3L) "advantage CUBpanel"
       else if (nwin <= 1L) "advantage proportional odds"
       else "predictive parity",
       arbiter = if (sc[1, "RPS"] < sc[2, "RPS"]) "CUBpanel" else "prop-odds")
}

## The eccentricity feature is V-shaped, so the coefficient rho_u does not
## summarise what the dynamics do; the profile does.
cub_memory_profile <- function(f, Q = f$Q) {
  co <- f$co; D <- co$D; m <- D$m; th <- f$th
  if (!co$lag) return(NULL)
  ctr <- (m + 1) / 2; hw <- (m - 1) / 2
  xb <- colMeans(D$Xb); wb <- colMeans(D$Wb); zb <- colMeans(D$Z)
  nxb <- length(xb); nwb <- length(wb)
  bb <- th[co$ib]; gg <- if (co$use_u) th[co$ig] else NULL
  aa <- if (co$use_s) th[co$ia] else NULL
  G <- co$grid_of(Q); L <- co$chol_of(th)
  uq <- if (co$re) L$L11 * G$z1 else 0
  vq <- if (co$re) L$L21 * G$z1 + L$L22 * G$z2 else 0
  wq <- if (co$re) G$w else 1
  del <- if (co$use_s) stats::plogis(sum(zb * aa)) else 0
  out <- t(vapply(seq_len(m), function(r) {
    lf <- .feat_f(r, m) - D$ctr[["lag_f"]]
    lu <- .feat_u(r, m) - D$ctr[["lag_u"]]
    lam0 <- sum(xb * bb[seq_len(nxb)]) + lf * bb[nxb + 1L]
    phi <- .pl(lam0 + uq)
    ups <- if (co$use_u)
      .pl(sum(wb * gg[seq_len(nwb)]) + lu * gg[nwb + 1L] + vq) else 0
    muG <- (1 - ups) * (1 + (m - 1) * phi) + ups * (m + 1) / 2
    c(previous = r, eccentricity = abs(r - ctr) / hw,
      phi = sum(wq * phi), upsilon = sum(wq * ups), delta = del,
      ER = (1 - del) * sum(wq * muG) + del * D$cs,
      share_evaluation = (1 - del) * (1 - sum(wq * ups)),
      share_indifference = (1 - del) * sum(wq * ups),
      share_shelter = del)
  }, numeric(9)))
  as.data.frame(out)
}
