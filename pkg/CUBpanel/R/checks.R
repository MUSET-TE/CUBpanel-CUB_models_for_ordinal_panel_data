## Self-checks.  C1-C6 and C8 are gates; C7 is a reported diagnostic
## whose verdict is anchored to the scale of the inference.

#' Self-checks of the implementation on the data at hand
#'
#' Each check compares two computations of the same quantity that agree
#' only if the implementation is correct: quadrature moments, row sums of
#' the predicted probabilities, the Sigma -> 0 limit, the analytic
#' gradient against central differences, the vectorised likelihood
#' against a looped reference (on a subset of respondents), score
#' additivity, node covariance, and quadrature accuracy against a
#' deterministic 301 x 301 product rule.
#'
#' @param D an object returned by \code{\link{cub_prepare}}.
#' @param spec rung on which to check (the richest dynamic rung when NULL).
#' @param Q estimation quadrature order.
#' @param Qtol tolerance, in log-likelihood units, for the C7 verdict.
#' @param Qcheck orders compared in C7.
#' @param nref respondents used by the looped reference C5.
#' @return A list with the table of checks and the C7 quadrature table.
#' @export
cub_self_checks <- function(D, spec = NULL, Q = 15L, Qtol = 1e-2,
                            Qcheck = c(9L, 15L, 21L, 31L), nref = 60L) {
  if (is.null(spec)) spec <- if (D$info$lag_ok) "RE-LAG" else "RE"
  ## the checks exercise the full bivariate implementation, whatever the
  ## specification chosen for the analysis
  D$re_dims <- 2L
  rows <- list()
  add <- function(id, what, val, tol, gate = TRUE) {
    rows[[length(rows) + 1L]] <<- data.frame(
      id = id, identity = what, value = val, tolerance = tol,
      gate = gate, pass = is.finite(val) && val < tol,
      stringsAsFactors = FALSE)
  }

  G <- cub_gh2(15L)
  add("C1", "bivariate GH moments to order 4, and orthogonality",
      max(abs(c(sum(G$w) - 1, sum(G$w * G$z1), sum(G$w * G$z1^2) - 1,
                sum(G$w * G$z1^4) - 3, sum(G$w * G$z2^2) - 1,
                sum(G$w * G$z1 * G$z2)))), 1e-10)

  co <- cub_core(D, spec, TRUE)
  th <- .with_seed(4, c(cub_em_pooled(co), log(.65), log(.55), 0.25) +
                     stats::rnorm(co$p, 0, .12))

  add("C2", "sum_r p_itr = 1 at every row",
      max(abs(rowSums(co$ev(th, 15L, grad = FALSE, pred = TRUE)$pred$Pm) - 1)),
      1e-11)

  lim <- function(sp_re, sp_pool) {
    cr <- cub_core(D, sp_re, TRUE); cp <- cub_core(D, sp_pool)
    stopifnot(identical(cp$nms, cr$nms[seq_len(cp$p)]))
    t0 <- .with_seed(5, cub_em_pooled(cp) + stats::rnorm(cp$p, 0, .12))
    abs(cr$ev(c(t0, -20, -20, 0), 15L, grad = FALSE)$ll -
          cp$ev(t0, 1L, grad = FALSE)$ll)
  }
  add("C3a", "Sigma -> 0: RE rung equals the pooled rung", lim("RE", "0"), 1e-6)
  if (D$info$lag_ok)
    add("C3b", "Sigma -> 0: RE-LAG rung equals the LAG rung",
        lim("RE-LAG", "LAG"), 1e-6)

  g_an <- co$ev(th, 11L)$grad
  g_nu <- vapply(seq_along(th), function(i) {
    h <- 1e-5 * max(abs(th[i]), 1); e <- numeric(length(th)); e[i] <- h
    (co$ev(th + e, 11L, grad = FALSE)$nll -
       co$ev(th - e, 11L, grad = FALSE)$nll) / (2 * h)
  }, 0)
  add("C4", "analytic gradient against central differences",
      max(abs(g_an - g_nu) / pmax(abs(g_nu), 1)), 1e-6)

  ss_ref <- .with_seed(8, sort(sample(D$N, min(nref, D$N))))
  add("C5", sprintf("vectorised likelihood against a looped reference (%d respondents)",
                    length(ss_ref)),
      abs(sum(co$ev(th, 9L, grad = FALSE)$lc[ss_ref]) -
            co$ev_ref(th, 9L, ss_ref)), 1e-9)
  add("C6", "sum_i score_i equals the total gradient",
      max(abs(-colSums(co$ev(th, 11L, scores = TRUE)$scores) - g_an)), 1e-9)

  L <- co$chol_of(th); G8 <- cub_gh2(21L)
  u8 <- L$L11 * G8$z1; v8 <- L$L21 * G8$z1 + L$L22 * G8$z2
  add("C8", "covariance implied by the scaled nodes equals Sigma",
      max(abs(c(sum(G8$w * u8^2) - L$L11^2,
                sum(G8$w * v8^2) - (L$L21^2 + L$L22^2),
                sum(G8$w * u8 * v8) - L$L11 * L$L21))), 1e-10)

  ## C7: GH(Q) against a deterministic 301 x 301 product on a few subjects
  lam0 <- as.vector(co$X %*% th[co$ib])
  eta0 <- as.vector(co$W %*% th[co$ig])
  del  <- .pl(as.vector(co$Z %*% th[co$ia])); m <- D$m
  ss <- .with_seed(9, sample(D$N, min(5L, D$N)))
  Gq <- 301L; a <- seq(-6, 6, length.out = Gq); hh <- a[2] - a[1]
  Vg <- L$L21 * matrix(a, Gq, Gq) + L$L22 * matrix(a, Gq, Gq, byrow = TRUE)
  lpri <- outer(stats::dnorm(a, log = TRUE), stats::dnorm(a, log = TRUE), "+") +
    2 * log(hh)
  exact <- vapply(ss, function(i) {
    k <- which(D$gi == i); S <- lpri
    for (tt in k) {
      bb <- stats::dbinom(D$y[tt] - 1L, m - 1L,
                          stats::plogis(lam0[tt] + L$L11 * a))
      UPq <- stats::plogis(eta0[tt] + Vg)
      S <- S + log(pmax(del[tt] * (D$y[tt] == D$cs) +
                          (1 - del[tt]) * ((1 - UPq) * bb + UPq / m), 1e-300))
    }
    .lse(as.vector(S))
  }, 0)
  gh_ll <- function(i, Qx) {
    G <- cub_gh2(Qx); k <- which(D$gi == i)
    uq <- L$L11 * G$z1; vq <- L$L21 * G$z1 + L$L22 * G$z2
    U <- outer(lam0[k], uq, "+"); Vm <- outer(eta0[k], vq, "+")
    Bk <- exp(lchoose(m - 1L, D$y[k] - 1L) + (D$y[k] - 1) * .pll(U) +
                (m - D$y[k]) * .pll(-U))
    Fk <- del[k] * (D$y[k] == D$cs) +
      (1 - del[k]) * ((1 - .pl(Vm)) * Bk + .pl(Vm) / m)
    .lse(colSums(log(pmax(Fk, 1e-300))) + G$lw)
  }
  Qs <- sort(unique(as.integer(c(Qcheck, Q))))
  tabQ <- data.frame(
    Q = Qs,
    err_per_subject = vapply(Qs, function(Qx)
      max(abs(vapply(ss, function(i) gh_ll(i, Qx), 0) - exact)), 0))
  tabQ$implied_aggregate <- D$N * tabQ$err_per_subject
  eQ <- tabQ$err_per_subject[tabQ$Q == Q]
  monotone <- all(diff(tabQ$err_per_subject) <= 1e-12)
  add("C7", sprintf("quadrature accuracy at Q = %d (aggregate N*err)", Q),
      D$N * eQ, Qtol, gate = FALSE)

  tab <- do.call(rbind, rows)
  list(table = tab, quad = tabQ, monotone = monotone,
       err_per_subject = eQ, implied_aggregate = D$N * eQ,
       Qtol = Qtol, spec = spec,
       ok = all(tab$pass[tab$gate]),
       Q_adequate = D$N * eQ < Qtol,
       Q_recommended = {
         ok <- tabQ$Q[tabQ$implied_aggregate < Qtol]
         if (length(ok)) min(ok) else max(tabQ$Q)
       })
}
