## The analysis pipeline, the test battery and the collapse audit.

#' Control parameters for cubpanel_analyse
#'
#' @param Q,Qpred quadrature orders for estimation and prediction.
#' @param Qcheck orders compared in the quadrature certification.
#' @param Qtol tolerance, in log-likelihood units, for the quadrature
#'   verdicts.
#' @param gtol tolerance on the per-respondent projected gradient.
#' @param fit_budget seconds allowed to each rung of the ladder (a hard
#'   limit; a rung that hits it is reported as TIMEOUT, never as
#'   converged).
#' @param nstart_pool,nstart_re starts for the pooled and random-effects
#'   rungs.
#' @param selfcheck run \code{\link{cub_self_checks}} first.
#' @param refit_if_Q_inadequate refit the selected rung at the highest
#'   order when the quadrature drift exceeds \code{Qtol}.
#' @param rho_audit,rho_grid,rho_budget correlation audit and its budget
#'   (seconds, a hard limit).
#' @param profile,profile_budget profile interval for sigma^2_1.
#' @param profile_grid,profile_grid_budget,profile_grid_n profile grid.
#' @param chibar_B draws for the chi-bar-squared reference.
#' @param oos out-of-sample block (needs at least three waves for every
#'   respondent).
#' @param cold_start_audit refit the richest rung from cold starts.
#' @param nest_tol nesting-audit tolerance (derived from the quadrature
#'   error when \code{NULL}).
#' @param progress optional function \code{(fraction, message)}.
#' @return A list of control values.
#' @export
cubpanel_control <- function(
    Q = 15L, Qpred = 31L, Qcheck = c(9L, 15L, 21L, 27L), Qtol = 1e-2,
    gtol = 1e-4, fit_budget = 1800, nstart_pool = 3L, nstart_re = 1L,
    selfcheck = TRUE, refit_if_Q_inadequate = TRUE,
    rho_audit = TRUE, rho_grid = c(-0.3, 0, 0.3, 0.5, 0.7, 0.9),
    rho_budget = 160,
    profile = TRUE, profile_budget = 150,
    profile_grid = FALSE, profile_grid_budget = 180, profile_grid_n = 7L,
    chibar_B = 5000L, oos = TRUE, cold_start_audit = TRUE,
    nest_tol = NULL, progress = NULL) {
  as.list(environment())
}

#' Fit the specification ladder and every report block
#'
#' Fits the shifted-binomial boundary, the pooled mixture, the dynamic,
#' random-effects and correlated-random-effects rungs and a
#' diagonal-covariance variant, then computes the dispersion diagnostic,
#' self-checks, nested chains, correlation audit, clustered coefficient
#' tables with two marginal effects, a profile interval, the test battery,
#' quadrature certification, empirical Bayes summaries, out-of-sample
#' scores, the memory profile and the collapse audit.
#'
#' All printing lives in \code{\link{cubpanel_report}} and all plotting in
#' \code{\link{cub_draw}}, so every interface produces identical numbers.
#'
#' @param D an object returned by \code{\link{cub_prepare}}.
#' @param control a list from \code{\link{cubpanel_control}}.
#' @param truth,re_true generating values and realised respondent effects
#'   (simulation studies only).
#' @return An object of class \code{"cubpanel_analysis"}.
#' @examples
#' \donttest{
#' d <- cub_sim_panelB(N = 80, Tn = 4)
#' D <- cub_prepare(d, feeling = CUB_SIM_FORMULAS$feeling,
#'                  uncertainty = CUB_SIM_FORMULAS$uncertainty,
#'                  shelter = CUB_SIM_FORMULAS$shelter, shelter_cat = 4)
#' an <- cubpanel_analyse(D, cubpanel_control(Q = 9, Qpred = 15,
#'                        rho_audit = FALSE, profile = FALSE,
#'                        cold_start_audit = FALSE, chibar_B = 500))
#' an
#' }
#' @export
cubpanel_analyse <- function(D, control = cubpanel_control(),
                             truth = NULL, re_true = NULL) {
  if (!inherits(D, "cub_data")) stop("D must come from cub_prepare()")
  ct <- utils::modifyList(cubpanel_control(), control)
  t0 <- Sys.time()
  say <- function(frac, msg) {
    if (is.function(ct$progress)) ct$progress(frac, msg)
    invisible(NULL)
  }
  an <- list(control = ct, D = D, started = t0, timing = list())
  tick <- function(nm, t1) an$timing[[nm]] <<- .el(t1)

  ## ---- data and dispersion ----------------------------------------
  say(0.02, "Data and dispersion diagnostic")
  an$decomp <- cub_decomp(D$y, D$gi)
  an$floor  <- cub_floor_diag(D)

  ## ---- self-checks ------------------------------------------------
  if (isTRUE(ct$selfcheck)) {
    say(0.08, "Self-checks"); t1 <- Sys.time()
    an$checks <- cub_self_checks(D, Q = ct$Q, Qtol = ct$Qtol,
                                 Qcheck = ct$Qcheck)
    tick("self_checks", t1)
  }
  nest_tol <- ct$nest_tol
  if (is.null(nest_tol))
    nest_tol <- max(1e-2,
                    if (!is.null(an$checks)) an$checks$implied_aggregate else 0)
  an$nest_tol <- nest_tol

  ## ---- ladder and chains ------------------------------------------
  say(0.18, "Specification ladder"); t1 <- Sys.time()
  lag_ok <- D$info$lag_ok
  spec_dyn <- if (lag_ok) "RE-LAG" else "RE"
  re2 <- !identical(D$re_dims, 1L)
  dl <- function() if (is.finite(ct$fit_budget)) Sys.time() + ct$fit_budget
  rung <- function(spec, label, fits, parents, nstart)
    cub_fit_rung(D, spec, label, fits, parents, Q = ct$Q, nstart = nstart,
                 nest_tol = nest_tol, gtol = ct$gtol, deadline = dl())
  fits <- list()
  fits[["SB"]] <- rung("SB", "Shifted binomial (boundary)", fits,
                       character(0), 2L)
  fits[["0"]] <- rung("0", "CUBpanel(0)", fits, "SB", ct$nstart_pool)
  if (lag_ok)
    fits[["LAG"]] <- rung("LAG", "CUBpanel(LAG)", fits, "0", ct$nstart_re)
  fits[["RE"]] <- rung("RE", "CUBpanel(RE)", fits, "0", ct$nstart_re)
  if (lag_ok) {
    fits[["RE-LAG"]] <- rung("RE-LAG", "CUBpanel(RE-LAG)", fits,
                             c("RE", "LAG"), ct$nstart_re)
    fits[["CRE-LAG"]] <- rung("CRE-LAG", "CUBpanel(CRE-LAG)", fits,
                              "RE-LAG", ct$nstart_re)
  }
  if (re2) {
    fits[["DIAG"]] <- cub_fit(
      D, spec_dyn, rho_free = FALSE, Q = ct$Q, nstart = 1L,
      start = cub_pad_start(fits[[spec_dyn]], D, spec_dyn, FALSE),
      label = sprintf("CUBpanel(%s | Sigma diag)", spec_dyn), gtol = ct$gtol,
      deadline = dl())
    fits[["DIAG"]]$nest_ok <- TRUE; fits[["DIAG"]]$nest_ok_lr <- TRUE
  }
  ## ---- cold-start audit (Section 2.8) ------------------------------
  ## The richest rung is refitted from moment-based starting values.  If
  ## the cold start reaches a higher log-likelihood, it is the fit that is
  ## reported, and the warm-start value is kept beside it.
  richest <- if ("CRE-LAG" %in% names(fits)) "CRE-LAG" else spec_dyn
  an$cold <- list(done = FALSE, replaced = FALSE, rung = richest)
  if (isTRUE(ct$cold_start_audit)) {
    say(0.40, "Cold-start audit of the richest rung")
    fr <- fits[[richest]]
    cold <- try(cub_fit(D, fr$spec, fr$rho_free, Q = ct$Q, nstart = 1L,
                        start = NULL, label = fr$label, gtol = ct$gtol,
                        deadline = dl()), silent = TRUE)
    if (!inherits(cold, "try-error")) {
      an$cold <- list(done = TRUE, rung = richest, ll_warm = fr$ll,
                      ll_cold = cold$ll,
                      replaced = cold$ll > fr$ll + 1e-6)
      if (an$cold$replaced) {
        cold$nest_gap <- fr$nest_gap + (cold$ll - fr$ll)
        cold$nest_ok <- fr$nest_ok || cold$nest_gap >= -1e-6
        cold$nest_ok_lr <- fr$nest_ok_lr || cold$nest_gap >= -nest_tol
        cold$label <- paste(fr$label, "[cold start]")
        fits[[richest]] <- cold
      }
    }
  }
  tick("ladder", t1)

  an$fits <- fits
  an$spec_dyn <- spec_dyn
  say(0.42, "Fit assessment")
  an$stats <- lapply(fits, cub_fit_stats)
  an$diss  <- vapply(an$stats, `[[`, 0, "diss")

  ord <- c("SB", "0", if (lag_ok) "LAG", "RE", "DIAG",
           if (lag_ok) "RE-LAG", if (lag_ok) "CRE-LAG")
  ord <- ord[ord %in% names(fits)]
  an$ladder <- cub_compare(fits[ord], an$diss[ord])

  ch1 <- c("SB", "0", "RE", if (lag_ok) "RE-LAG", if (lag_ok) "CRE-LAG")
  ch1 <- ch1[ch1 %in% names(fits)]
  an$chain1 <- cub_chain(fits[ch1], an$diss[ch1], nest_tol)
  if (lag_ok) {
    ch2 <- c("SB", "0", "LAG", "RE-LAG", "CRE-LAG")
    ch2 <- ch2[ch2 %in% names(fits)]
    an$chain2 <- cub_chain(fits[ch2], an$diss[ch2], nest_tol)
  }
  an$selected <- list(bicN = an$ladder$best_bicN, aic = an$ladder$best_aic)

  ## ---- collapse, decided before any inference (Section 2.6) --------
  p0 <- fits[["0"]]$co$ev(fits[["0"]]$th, 1L, grad = FALSE, post = TRUE)$post
  an$collapsed <- abs(fits[["0"]]$ll - an$floor[["ll_sb_glm"]]) < 1e-2 &&
    max(p0$ups) < 1e-2 && max(p0$del) < 1e-2

  ## ---- correlation audit ------------------------------------------
  if (isTRUE(ct$rho_audit) && re2) {
    say(0.48, "Correlation audit (chi^2_1 test and profile)"); t1 <- Sys.time()
    an$rho <- try(cub_rho_audit(fits[[spec_dyn]], fits[["DIAG"]],
                                grid = ct$rho_grid, budget = ct$rho_budget),
                  silent = TRUE)
    if (inherits(an$rho, "try-error")) an$rho <- NULL
    tick("rho_audit", t1)
  }

  ## ---- coefficients -----------------------------------------------
  say(0.58, "Coefficients, clustered standard errors, marginal effects")
  t1 <- Sys.time()
  rep_rungs <- unique(c(spec_dyn, if (lag_ok) "CRE-LAG",
                        an$selected$bicN, an$selected$aic))
  rep_rungs <- rep_rungs[rep_rungs %in% names(fits)]
  an$coef <- list()
  for (nm in rep_rungs) {
    f <- fits[[nm]]
    V <- try(cub_vcov(f), silent = TRUE)
    if (inherits(V, "try-error")) next
    A <- try(cub_ame(f, V), silent = TRUE)
    if (inherits(A, "try-error")) A <- NULL
    tru <- if (!is.null(truth) && nm != "CRE-LAG") truth else NULL
    cc <- cub_coeftab(f, V, A, tru)
    ## a collapsed mixture: slopes on components of negligible weight are
    ## not reported with tests (their nulls are not hypotheses anyone holds)
    if (isTRUE(an$collapsed) && f$co$use_u) {
      k <- grepl("^(ups|del):", rownames(cc$tab))
      for (cl in intersect(c("se", "z", "p", "AME", "p_AME", "AME_ER"),
                           names(cc$tab))) cc$tab[k, cl] <- NA
      cc$collapsed <- TRUE
    }
    an$coef[[nm]] <- cc
  }
  an$coef_rungs <- names(an$coef)
  an$primary_coef <- if (spec_dyn %in% names(an$coef)) spec_dyn
  else names(an$coef)[1]
  tick("coefficients", t1)

  ## ---- profile interval -------------------------------------------
  if (isTRUE(ct$profile)) {
    say(0.66, "Profile interval for sigma^2_1"); t1 <- Sys.time()
    an$profile_s1 <- try(cub_profile_s1(fits[[spec_dyn]],
                                        budget = ct$profile_budget),
                         silent = TRUE)
    if (inherits(an$profile_s1, "try-error")) an$profile_s1 <- NULL
    if (isTRUE(ct$profile_grid)) {
      an$profile_s1_grid <- cub_profile_s1_grid(
        fits[[spec_dyn]], ngrid = ct$profile_grid_n,
        budget = ct$profile_grid_budget)
    }
    tick("profile", t1)
  }

  ## ---- test battery -----------------------------------------------
  say(0.72, "Test battery"); t1 <- Sys.time()
  an$tests <- cubpanel_tests(an)
  tick("tests", t1)

  ## ---- fit of the selected rung, quadrature -----------------------
  say(0.80, "Quadrature certification on the selected rung"); t1 <- Sys.time()
  sel <- an$selected$bicN
  fsel <- fits[[sel]]
  Qseq <- sort(unique(as.integer(c(ct$Qcheck, ct$Q))))
  qq <- vapply(Qseq, function(q) fsel$co$ev(fsel$th, q, grad = FALSE)$ll, 0)
  quad <- data.frame(Q = Qseq, nodes = Qseq^2, loglik = qq,
                     deviation = qq - qq[length(qq)])
  dQ <- abs(qq[Qseq == ct$Q] - qq[length(qq)])
  an$quad <- list(table = quad, drift = dQ, tol = ct$Qtol,
                  adequate = dQ < ct$Qtol, refitted = FALSE,
                  ll_before = fsel$ll, re = fsel$co$re)
  an$quad$frontier <- length(fsel$boundary_nat) > 0L
  ## a rung stopped at a frontier is not refitted at a higher order: its
  ## log-likelihood is a lower bound on a ridge, not a maximum to polish
  if (fsel$co$re && dQ >= ct$Qtol && isTRUE(ct$refit_if_Q_inadequate) &&
      !an$quad$frontier) {
    Qhi <- max(Qseq)
    fsel <- cub_fit(D, fsel$spec, fsel$rho_free, Q = Qhi, nstart = 1L,
                    start = fsel$th,
                    label = paste0(fits[[sel]]$label, sprintf(" (Q = %d)", Qhi)),
                    gtol = ct$gtol,
                    deadline = if (is.finite(ct$fit_budget))
                      Sys.time() + ct$fit_budget)
    an$quad$refitted <- TRUE; an$quad$Q_used <- Qhi
    an$quad$ll_after <- fsel$ll
    an$quad$ll_change <- fsel$ll - an$quad$ll_before
  }
  an$fit_selected <- fsel
  an$stats_selected <- cub_fit_stats(fsel, max(ct$Qpred, fsel$Q), quant = TRUE)
  tick("quadrature", t1)

  ## ---- subject effects --------------------------------------------
  say(0.86, "Subject effects")
  fdyn <- fits[[spec_dyn]]
  an$eb <- list(
    estimated = cub_eb_summary(fdyn$co, fdyn$th, ct$Qpred, re_true),
    sigma = { L <- fdyn$co$chol_of(fdyn$th)
      c(sigma_1 = unname(L$L11), sigma_2 = unname(sqrt(L$L21^2 + L$L22^2))) })
  if (!is.null(truth) && !is.null(re_true) && lag_ok) {
    tho <- try(cub_theta_oracle(D, attr(truth, "truth_list"), spec_dyn),
               silent = TRUE)
    if (!inherits(tho, "try-error")) {
      an$eb$oracle <- cub_eb_summary(tho$co, tho$th, ct$Qpred, re_true)
      an$eb$ll_oracle <- tho$co$ev(tho$th, ct$Q, grad = FALSE)$ll
      an$eb$ll_ml <- fdyn$ll
      an$eb$sigma_true <- c(
        sigma_1 = sqrt(attr(truth, "truth_list")$s1),
        sigma_2 = sqrt(attr(truth, "truth_list")$s2))
    }
  }

  ## ---- out-of-sample ----------------------------------------------
  if (isTRUE(ct$oos) && D$info$oos_ok) {
    say(0.92, "Out-of-sample: held-out final wave"); t1 <- Sys.time()
    an$oos <- try(cubpanel_oos(D, fits[[spec_dyn]], ct), silent = TRUE)
    if (inherits(an$oos, "try-error")) {
      an$note_oos <- paste("the out-of-sample block failed:",
                           conditionMessage(attr(an$oos, "condition")))
      an$oos <- NULL
    }
    tick("oos", t1)
  } else {
    an$note_oos <- if (!D$info$oos_ok)
      "withheld: the held-out split requires min T_i >= 3" else "disabled"
  }

  ## ---- memory profile and collapse audit --------------------------
  say(0.96, "Memory profile and collapse audit"); t1 <- Sys.time()
  an$memory <- cub_memory_profile(fdyn, max(ct$Qpred, fdyn$Q))
  an$verif  <- cubpanel_verify(an, ct)
  tick("audit", t1)
  an$truth  <- truth
  an$secs   <- .el(t0)
  an$stamp  <- list(when = Sys.time(), R = as.character(getRversion()),
                    platform = R.version$platform,
                    version = as.character(utils::packageVersion("CUBpanel")))
  say(1, "Done")
  class(an) <- "cubpanel_analysis"
  an
}

#' @export
print.cubpanel_analysis <- function(x, ...) {
  cat(sprintf("CUBpanel analysis: N = %d, %d rows, m = %d, c = %d, %.0f s\n",
              x$D$N, x$D$n, x$D$m, x$D$cs, x$secs))
  cat(sprintf("  dispersion ratio R = %.3f | BIC_N selects %s | AIC selects %s\n",
              x$floor[["R"]], x$fits[[x$selected$bicN]]$label,
              x$fits[[x$selected$aic]]$label))
  for (f in x$fits) cat(cub_fit_line(f), "\n")
  cat("Use summary() or cubpanel_report() for the full report.\n")
  invisible(x)
}

#' @export
summary.cubpanel_analysis <- function(object, blocks = NULL, ...) {
  structure(list(text = cubpanel_report(object, blocks = blocks)),
            class = "summary.cubpanel_analysis")
}

#' @export
print.summary.cubpanel_analysis <- function(x, ...) {
  cat(x$text, sep = "\n")
  invisible(x)
}

#' @export
plot.cubpanel_analysis <- function(x, which = "ladder", ...) {
  cub_draw(x, which)
}

## ---------------------------------------------------------------------
## test battery
## ---------------------------------------------------------------------

cubpanel_tests <- function(an) {
  fits <- an$fits; ct <- an$control
  spec_dyn <- an$spec_dyn; D <- an$D
  rows <- list()
  add <- function(h, ref, stat, df, p, note = "") {
    rows[[length(rows) + 1L]] <<- data.frame(
      hypothesis = h, reference = ref, statistic = stat,
      df = df, p = p, note = note, stringsAsFactors = FALSE)
  }
  fd <- fits[[spec_dyn]]
  V <- if (spec_dyn %in% names(an$coef)) an$coef[[spec_dyn]]$V else NULL

  if (!is.null(V)) {
    drop_f <- c("(Intercept)", "lag_f")
    drop_u <- c("(Intercept)", "lag_u")
    wb <- cub_wald(fd, V, paste0("xi:", setdiff(colnames(fd$co$X), drop_f)))
    wg <- cub_wald(fd, V, paste0("ups:", setdiff(colnames(fd$co$W), drop_u)))
    wa <- cub_wald(fd, V, paste0("del:", setdiff(colnames(fd$co$Z),
                                                "(Intercept)")))
    if (!is.null(wb)) add("beta_{-0} = 0", "chi^2, Wald, clustered",
                          wb["W"], wb["df"], wb["p"])
    if (isTRUE(an$collapsed)) {
      add("gamma_{-0} = 0", "WITHHELD", NA_real_, NA, NA_real_,
          "mixture collapsed: no uncertainty component to test")
      add("omega_{-0} = 0", "WITHHELD", NA_real_, NA, NA_real_,
          "mixture collapsed: no shelter component to test")
    } else {
      if (!is.null(wg)) add("gamma_{-0} = 0", "chi^2, Wald, clustered",
                            wg["W"], wg["df"], wg["p"])
      if (!is.null(wa)) add("omega_{-0} = 0", "chi^2, Wald, clustered",
                            wa["W"], wa["df"], wa["p"])
    }
  }

  if (D$info$lag_ok && all(c("RE", "RE-LAG") %in% names(fits))) {
    lr <- max(2 * (fits[["RE-LAG"]]$ll - fits[["RE"]]$ll), 0)
    add("rho_f = rho_u = 0", "chi^2, LR", lr, 2,
        stats::pchisq(lr, 2, lower.tail = FALSE))
    jf <- which(fits[["RE-LAG"]]$co$nms == "xi:lag_f")
    ju <- which(fits[["RE-LAG"]]$co$nms == "ups:lag_u")
    if (length(jf) && length(ju)) {
      fe <- try(cub_fit(D, "RE-LAG", TRUE, Q = ct$Q, nstart = 1L,
                        tmap = cub_map_equal(fits[["RE-LAG"]], jf, ju),
                        label = "rho_f = rho_u", gtol = ct$gtol,
                        deadline = if (is.finite(ct$fit_budget))
                          Sys.time() + ct$fit_budget),
                silent = TRUE)
      if (!inherits(fe, "try-error") && !isTRUE(fe$timed_out)) {
        lre <- max(2 * (fits[["RE-LAG"]]$ll - fe$ll), 0)
        add("rho_f = rho_u", "chi^2, LR", lre, 1,
            stats::pchisq(lre, 1, lower.tail = FALSE),
            sprintf("rho_f = %+.3f, rho_u = %+.3f",
                    fits[["RE-LAG"]]$th["xi:lag_f"],
                    fits[["RE-LAG"]]$th["ups:lag_u"]))
      }
    }
  }

  lr_re <- max(2 * (fits[["RE"]]$ll - fits[["0"]]$ll), 0)
  if (!fits[["RE"]]$co$re2) {
    add("sigma^2_1 = 0", "50:50 chi^2_0 : chi^2_1", lr_re, 1,
        if (length(fits[["RE"]]$boundary_nat)) NA_real_ else cub_chibar1(lr_re),
        if (length(fits[["RE"]]$boundary_nat))
          paste("withheld:", paste(fits[["RE"]]$boundary_nat, collapse = ", "))
        else "one variance on its boundary")
  } else {
    if (!length(fits[["RE"]]$boundary_nat)) {
      VR <- try(cub_vcov(fits[["RE"]]), silent = TRUE)
      pcb <- if (inherits(VR, "try-error")) c(p = NA_real_, B = ct$chibar_B)
      else cub_chibar(cub_vc_natural(fits[["RE"]], VR)$V12, lr_re,
                      B = ct$chibar_B)
      add("Sigma = 0", sprintf("chi-bar^2, simulated, B = %d", ct$chibar_B),
          lr_re, NA, pcb[["p"]], "exact projection onto the psd cone")
    } else {
      add("Sigma = 0", "chi-bar^2 WITHHELD", lr_re, NA, NA_real_,
          sprintf("plug-in information at the frontier: %s",
                  paste(fits[["RE"]]$boundary_nat, collapse = ", ")))
    }
    add("Sigma = 0", "chi^2_3, conservative companion", lr_re, 3,
        stats::pchisq(lr_re, 3, lower.tail = FALSE))
  }

  if (!is.null(an$rho))
    add("rho_12 = 0", "chi^2_1, LR, interior point", an$rho$lr, 1, an$rho$p,
        if (an$rho$informative) "informative" else
          "uninformative corner: Sigma diagonal is implied")

  if ("CRE-LAG" %in% names(fits)) {
    fC <- fits[["CRE-LAG"]]
    lrm <- max(2 * (fC$ll - fits[["RE-LAG"]]$ll), 0)
    dfm <- fC$p - fits[["RE-LAG"]]$p
    add("CRE block = 0, jointly", "chi^2, LR", lrm, dfm,
        stats::pchisq(lrm, dfm, lower.tail = FALSE))
    VC <- if ("CRE-LAG" %in% names(an$coef)) an$coef[["CRE-LAG"]]$V else NULL
    if (!is.null(VC)) {
      wbar <- cub_wald(fC, VC, c(paste0("xi:", D$cre$xbar),
                                 paste0("ups:", D$cre$wbar)))
      wini <- cub_wald(fC, VC, c(paste0("xi:", D$cre$xinit),
                                 paste0("ups:", D$cre$winit)))
      if (!is.null(wbar))
        add("  (a) Mundlak means = 0", "chi^2, Wald, clustered",
            wbar["W"], wbar["df"], wbar["p"],
            "tests random-effects exogeneity")
      if (!is.null(wini))
        add("  (b) initial conditions = 0", "chi^2, Wald, clustered",
            wini["W"], wini["df"], wini["p"],
            "tests the conditioning on the first wave")
    }
  }

  lr_sb <- max(2 * (fits[["0"]]$ll - fits[["SB"]]$ll), 0)
  df_sb <- fits[["0"]]$p - fits[["SB"]]$p
  add("Shifted binomial vs CUBpanel(0)", "nominal only", lr_sb, df_sb,
      stats::pchisq(lr_sb, df_sb, lower.tail = FALSE),
      "both mixing intercepts diverge under H0; slopes unidentified")

  do.call(rbind, rows)
}

## ---------------------------------------------------------------------
## collapse audit
## ---------------------------------------------------------------------

cubpanel_verify <- function(an, ct) {
  fits <- an$fits; D <- an$D
  f0 <- fits[["0"]]
  p0 <- f0$co$ev(f0$th, 1L, grad = FALSE, post = TRUE)$post
  V1 <- f0$ll - an$floor[["ll_sb_glm"]]
  V2 <- max(p0$del); V3 <- mean((1 - p0$del) * p0$ups / D$m)
  gsel <- an$stats[[an$selected$bicN]]
  V4 <- (gsel$EV + gsel$VE) / gsel$var_obs
  cold <- an$cold; richest <- cold$rung
  V5 <- if (!isTRUE(cold$done)) NA else cold$replaced
  tab <- data.frame(
    id = c("V1", "V2", "V3", "V4", "V5"),
    verification = c(
      "loglik CUBpanel(0) less shifted-binomial loglik from glm.fit",
      "largest fitted shelter weight over all rows",
      "mean uniform mass delivered per category",
      "model-implied variance over observed variance",
      sprintf("cold start improved on the warm-start %s fit", richest)),
    value = c(sprintf("%.3e", V1), sprintf("%.3e", V2), sprintf("%.3e", V3),
              sprintf("%.4f", V4),
              if (isTRUE(V5)) "yes" else if (isFALSE(V5)) "no" else "n/a"),
    reference = c("0 if the collapse is exact", "0 if there is no shelter",
                  sprintf("1/m = %.4f if upsilon > 0", 1 / D$m),
                  "1 under correct dispersion (REPORTED, not tested)",
                  "if yes, the cold-start fit is the one reported"),
    stringsAsFactors = FALSE)
  list(table = tab, V1 = V1, V2 = V2, V3 = V3, V4 = V4, V5 = V5,
       sd_ratio = sqrt(V4),
       implied_total = gsel$EV + gsel$VE,
       mean_ups = mean(p0$ups), max_ups = max(p0$ups),
       mean_del = mean(p0$del), max_del = max(p0$del),
       post0 = p0, cold = cold, collapsed = isTRUE(an$collapsed))
}
