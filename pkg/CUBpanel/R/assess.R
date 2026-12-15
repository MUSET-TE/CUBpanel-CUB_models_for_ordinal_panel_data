## Fit assessment, the specification ladder and nested chains.

cub_fit_stats <- function(f, Qpred = f$Q, quant = FALSE) {
  E <- f$co$ev(f$th, Qpred, grad = FALSE, pred = TRUE, quant = quant)
  Pm <- E$pred$Pm; D <- f$D; m <- D$m
  obs  <- as.numeric(table(factor(D$y, levels = seq_len(m)))) / D$n
  fitp <- colMeans(Pm)
  mu <- as.vector(Pm %*% seq_len(m))
  v2 <- as.vector(Pm %*% (seq_len(m)^2)) - mu^2
  dw <- tapply(seq_len(D$n), D$wave, function(k)
    0.5 * sum(abs(as.numeric(table(factor(D$y[k], levels = seq_len(m)))) / length(k) -
                    colMeans(Pm[k, , drop = FALSE]))))
  nb_target <- max(3L, min(10L, floor(D$n / 15)))
  brk <- unique(stats::quantile(mu, seq(0, 1, length.out = nb_target + 1L)))
  q <- cut(mu, brk, include.lowest = TRUE)
  nb <- as.integer(table(q))
  br <- data.frame(bin = levels(q), n = nb,
                   mu = as.numeric(tapply(mu, q, mean)),
                   resid = as.numeric(tapply(D$y - mu, q, mean)),
                   band = 2 * as.numeric(tapply(sqrt(v2), q, mean)) / sqrt(pmax(nb, 1)))
  br <- br[!is.na(br$mu), ]
  list(diss = 0.5 * sum(abs(obs - fitp)), obs = obs, fit = fitp,
       diss_wave = dw, rowsum = max(abs(rowSums(Pm) - 1)),
       binres = br, mu = mu, nbins = nrow(br),
       out_band = sum(abs(br$resid) > br$band),
       logscore = -mean(log(pmax(Pm[cbind(seq_len(D$n), D$y)], 1e-300))),
       EV = mean(v2), VE = mean((mu - mean(mu))^2),
       var_obs = stats::var(D$y),
       floor_var = mean((mu - 1) * (m - mu) / (m - 1)),
       post = E$post, pred = E$pred, Qpred = Qpred)
}

cub_compare <- function(fits, diss = NULL) {
  tb <- data.frame(
    spec = vapply(fits, `[[`, "", "label"),
    p = vapply(fits, `[[`, 0, "p"),
    loglik = vapply(fits, `[[`, 0, "ll"),
    AIC = vapply(fits, `[[`, 0, "aic"),
    BIC_N = vapply(fits, `[[`, 0, "bicN"),
    Diss = if (is.null(diss)) NA_real_ else as.numeric(diss),
    KKT = vapply(fits, function(f)
      if (isTRUE(f$timed_out)) "TIMEOUT" else if (isTRUE(f$frontier_stop))
        "FRONTIER" else if (f$ok) "ok" else "NO", ""),
    frontier = vapply(fits, function(f)
      if (length(f$boundary_nat)) paste(f$boundary_nat, collapse = "; ") else "-", ""),
    stringsAsFactors = FALSE)
  tb$best_AIC   <- ifelse(seq_len(nrow(tb)) == which.min(tb$AIC), "<<", "")
  tb$best_BIC_N <- ifelse(seq_len(nrow(tb)) == which.min(tb$BIC_N), "<<", "")
  rownames(tb) <- names(fits)
  if (length(unique(vapply(fits, `[[`, "", "hash"))) != 1L)
    stop("the rungs were fitted to different estimation samples; ",
         "a likelihood ratio between them is not a likelihood ratio")
  list(table = tb,
       same_sample = length(unique(vapply(fits, `[[`, "", "hash"))) == 1L,
       best_bicN = names(fits)[which.min(tb$BIC_N)],
       best_aic  = names(fits)[which.min(tb$AIC)])
}

cub_chain <- function(fits, diss = NULL, nest_tol = 1e-2) {
  ll <- vapply(fits, `[[`, 0, "ll"); p <- vapply(fits, `[[`, 0, "p")
  tb <- data.frame(spec = vapply(fits, `[[`, "", "label"), p = p, loglik = ll,
                   Diss = if (is.null(diss)) NA_real_ else as.numeric(diss),
                   LR = c(NA, pmax(2 * diff(ll), 0)), df = c(NA, diff(p)),
                   stringsAsFactors = FALSE)
  tb$p_LR <- ifelse(is.na(tb$LR), NA,
                    stats::pchisq(tb$LR, pmax(tb$df, 1), lower.tail = FALSE))
  rownames(tb) <- names(fits)
  list(table = tb, min_step = min(diff(ll)),
       audit_strict = all(diff(ll) > -1e-6),
       audit_lr = all(diff(ll) > -nest_tol),
       nest_tol = nest_tol,
       same_sample = length(unique(vapply(fits, `[[`, "", "hash"))) == 1L)
}
