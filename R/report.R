## Report layer.  Every function returns a character vector, so the same
## text appears in the console, in the shiny panels and in the
## downloadable log.  No estimation happens here.

.rule <- function(title, ch = "=") {
  paste0(ch, ch, " ", title, " ", strrep(ch, max(3, 66 - nchar(title))))
}
.pr <- function(x, digits = 4, row.names = TRUE) {
  y <- format(x, digits = digits)
  if (is.matrix(y) || is.table(y))
    return(utils::capture.output(print(noquote(y), right = TRUE)))
  utils::capture.output(print(y, row.names = row.names))
}
.kv <- function(k, v, w = 44) sprintf("%-*s %s", w, paste0(k, ":"), v)

cub_report_data <- function(an) {
  D <- an$D; i <- D$info; dd <- an$decomp
  c(.rule("Data as detected"),
    .kv("Respondent / wave / response columns",
        paste(D$roles, collapse = ", ")),
    .kv("Raw records", i$n_raw),
    .kv("Removed by listwise deletion", i$n_del),
    .kv("Interior gaps in the wave sequence",
        sprintf("%d%s", i$n_gap, if (i$n_gap) " (dropped)" else "")),
    .kv("Estimation rows (first wave reserved)", i$rows_est),
    .kv("Respondents N", D$N),
    .kv("Waves per respondent",
        sprintf("%d..%d  (%s)", i$minT, i$maxT,
                if (i$balanced) "balanced" else "unbalanced")),
    .kv("Respondents with ONE estimation row",
        sprintf("%.1f%%%s", 100 * i$single_row_share,
                if (i$single_row_share > 0.25)
                  "  (respondent effects weakly identified)" else "")),
    .kv("Respondent effects",
        if (identical(D$re_dims, 1L)) "feeling only (univariate quadrature)"
        else "feeling and uncertainty, correlated (bivariate quadrature)"),
    .kv("Scale m (declared)", D$m),
    .kv("Scale m resolved from max(response)", D$m_resolved),
    .kv("Observed support",
        sprintf("{%s}%s", paste(i$support, collapse = ","),
                if (length(i$unused))
                  sprintf("   categories never chosen: {%s}",
                          paste(i$unused, collapse = ",")) else "")),
    .kv("Declared shelter category c",
        sprintf("%d  (%s of the scale)", D$cs,
                if (D$cs == (D$m + 1) / 2) "midpoint"
                else if (D$cs %in% c(1L, D$m)) "endpoint" else "interior")),
    .kv("Lagged specifications available",
        if (i$lag_ok) "yes (max T_i >= 3)" else "NO: max T_i < 3"),
    "",
    "Additive between-within decomposition on the estimation rows:",
    sprintf("  total %.3f = between %.3f + within %.3f   (between share %.3f)",
            dd[["total"]], dd[["between"]], dd[["within"]],
            dd[["between_share"]]),
    sprintf("  moment-based intraclass correlation %.3f  (descriptive only)",
            dd[["icc"]]),
    "",
    "Formulas:",
    sprintf("  feeling     %s", deparse1(D$formulas$feeling)),
    sprintf("  uncertainty %s", deparse1(D$formulas$uncertainty)),
    sprintf("  shelter     %s", deparse1(D$formulas$shelter)),
    "",
    "Lag centring constants (the estimator targets the CENTRED intercepts):",
    sprintf("  mean(lag_f) = %.4f   mean(lag_u) = %.4f",
            D$ctr[["lag_f"]], D$ctr[["lag_u"]]),
    "",
    sprintf("Correlated-random-effects block (%s):", D$cre$mode),
    sprintf("  feeling     -> {%s}", paste(colnames(D$Xm), collapse = ", ")),
    sprintf("  uncertainty -> {%s}", paste(colnames(D$Wm), collapse = ", ")),
    "  (a covariate with within-share below 0.01 contributes no mean,",
    "   because that mean would be collinear with the covariate itself)",
    "",
    "Within-respondent share of variation by covariate:",
    .pr(data.frame(within_share = round(D$wsh, 4))),
    "",
    "Relative frequencies by wave and category:",
    .pr(round(D$tab_wave, 4)),
    "",
    "Wave-to-wave transition counts (pooled):",
    utils::capture.output(print(D$tab_trans)))
}

cub_report_dispersion <- function(an) {
  f <- an$floor; D <- an$D
  verdict <- if (f[["R"]] < 1)
    "R < 1: NO member of the family with positive mixing weights can be optimal."
  else "R >= 1: the family has room to work."
  c(.rule("Pre-fit dispersion diagnostic"),
    "At a fixed conditional mean the Uniform component, and a shelter at an",
    "endpoint, can only ADD dispersion, so the kernel variance",
    "(mu-1)(m-mu)/(m-1) is a FLOOR for the family when c = 1 or c = m.  A",
    "shelter at an interior category can lower the variance below the floor;",
    "then R < 1 predicts that upsilon, not delta, is driven to zero.",
    "",
    .kv("Mean dispersion floor  E[V_SB(mu_hat)]", sprintf("%.4f", f[["floor"]])),
    .kv("Conditional residual variance", sprintf("%.4f", f[["resid_var"]])),
    .kv("Dispersion ratio R", sprintf("%.4f", f[["R"]])),
    .kv("E|c - mu_hat|",
        sprintf("%.4f   (c = %d)", f[["dist_cs"]], D$cs)),
    "",
    paste0("VERDICT: ", verdict),
    if (f[["dist_cs"]] > (D$m - 1) / 3 && f[["R"]] < 1)
      paste0("A shelter declared far from the fitted mean compounds this: it ",
             "contributes (c - mu)^2 to the mixture variance.") else "")
}

cub_report_checks <- function(an) {
  if (is.null(an$checks)) return(c(.rule("Self-checks"), "not run"))
  k <- an$checks
  tb <- k$table
  tb$value <- sprintf("%10.3e", tb$value)
  tb$tolerance <- sprintf("%7.1e", tb$tolerance)
  tb$verdict <- ifelse(tb$pass, "OK",
                       ifelse(tb$gate, "** FAIL **", "see verdict below"))
  tb$gate <- ifelse(tb$gate, "gate", "diagnostic")
  tb$pass <- NULL
  c(.rule("Self-checks"),
    "Each row compares two computations of the same quantity that agree only",
    "if the implementation is correct.  C1-C6 and C8 are gates; C7 is a",
    "reported diagnostic whose verdict is anchored to the scale of the",
    "inference the quadrature supports.",
    "",
    .pr(tb, row.names = FALSE),
    "",
    "C7: per-respondent error of GH(Q) against a deterministic 301 x 301 product",
    .pr(data.frame(Q = k$quad$Q,
                   err_per_subject = signif(k$quad$err_per_subject, 3),
                   implied_aggregate = signif(k$quad$implied_aggregate, 3)),
        row.names = FALSE),
    sprintf("  monotone in Q: %s", if (k$monotone) "yes" else "NO - INVESTIGATE"),
    sprintf("  N * err(Q = %d) = %.2e against a tolerance of %.0e",
            an$control$Q, k$implied_aggregate, k$Qtol),
    sprintf("  VERDICT: %s%s",
            if (k$Q_adequate) "Q is adequate"
            else sprintf("Q is NOT adequate; Q = %d is the smallest certified order",
                         k$Q_recommended),
            if (!k$Q_adequate)
              "   (the pessimistic bound; see the Quadrature block for the realised effect)"
            else ""),
    sprintf("  Gates passed: %s", if (k$ok) "all" else "NOT ALL"))
}

cub_report_ladder <- function(an) {
  L <- an$ladder
  out <- c(.rule("Specification ladder"),
           sprintf("All rungs fitted to an identical estimation sample (%d rows, N = %d): %s",
                   an$D$n, an$D$N,
                   if (L$same_sample) "verified by hash" else "** MISMATCH **"),
           "",
           .pr(L$table, digits = 6),
           "",
           .kv("BIC_N selects", an$fits[[L$best_bicN]]$label),
           .kv("AIC selects", an$fits[[L$best_aic]]$label),
           sprintf("Convergence certificate: per-respondent projected gradient < %.0e.",
                   an$control$gtol))
  if (any(L$table$KKT %in% c("NO", "TIMEOUT")))
    out <- c(out, "",
             "At least one rung is NOT certified (NO or TIMEOUT).  Its",
             "log-likelihood is a lower bound; do not base a test on it.")
  if (any(L$table$KKT == "FRONTIER"))
    out <- c(out, "",
             "FRONTIER: the optimiser stopped on a variance boundary (for example",
             "sigma_1 -> 0).  The log-likelihood is the maximum on that boundary",
             "and the regression coefficients are reported as usual; only the",
             "first-order certificate is not informative there.")
  fr <- L$table$frontier != "-"
  if (any(fr))
    out <- c(out, "",
             "Where a frontier flag is raised, boundary tests use the appropriate",
             "chi-bar-squared reference or are withheld, and the delta-method",
             "standard errors of the variance components are suppressed.")
  gains <- c()
  if (all(c("0", "RE") %in% names(an$fits)))
    gains <- c(gains, sprintf("  heterogeneity over the pooled rung: %+.1f log-likelihood units",
                              an$fits[["RE"]]$ll - an$fits[["0"]]$ll))
  if (all(c("RE", "RE-LAG") %in% names(an$fits)))
    gains <- c(gains, sprintf("  dynamics over the RE rung:          %+.1f",
                              an$fits[["RE-LAG"]]$ll - an$fits[["RE"]]$ll))
  if (all(c("RE-LAG", "CRE-LAG") %in% names(an$fits)))
    gains <- c(gains, sprintf("  CRE block over RE-LAG:              %+.1f",
                              an$fits[["CRE-LAG"]]$ll - an$fits[["RE-LAG"]]$ll))
  if (length(gains)) out <- c(out, "", "Increments:", gains)
  out
}

cub_report_chains <- function(an) {
  one <- function(ch, ttl) {
    c(ttl, .pr(ch$table, digits = 6),
      sprintf("  smallest step %+.2e | audit at 1e-6: %s | audit at %.1e: %s",
              ch$min_step,
              if (ch$audit_strict) "pass" else "FLAGGED",
              ch$nest_tol,
              if (ch$audit_lr) "pass" else "FLAGGED"), "")
  }
  out <- c(.rule("Nested chains and the nesting audit"),
           "A nested model attaining a higher log-likelihood than the model",
           "nesting it is an optimisation failure.  The audit is reported at a",
           "strict tolerance of 1e-6 and at one anchored to the scale of the",
           "inference, max(1e-2, N * err(Q)).", "",
           one(an$chain1, "Chain I: heterogeneity before dynamics"))
  if (!is.null(an$chain2)) {
    out <- c(out, one(an$chain2, "Chain II: dynamics before heterogeneity"))
    d1 <- diff(an$chain1$table$loglik); d2 <- diff(an$chain2$table$loglik)
    out <- c(out,
             "The two chains decompose the SAME total differently.  Observed",
             "persistence and permanent heterogeneity are confounded at short",
             "panel lengths; the branch makes the size of the confounding visible:",
             sprintf("  chain I  increments: %s",
                     paste(sprintf("%+.1f", d1), collapse = "  ")),
             sprintf("  chain II increments: %s",
                     paste(sprintf("%+.1f", d2), collapse = "  ")))
  }
  out
}

cub_report_rho <- function(an) {
  if (identical(an$D$re_dims, 1L))
    return(c(.rule("Correlation audit"),
             "not applicable: respondent effects in the feeling equation only,",
             "so there is no correlation rho_12 to test."))
  if (is.null(an$rho)) return(c(.rule("Correlation audit"),
                                "not run (switched off in the controls)"))
  r <- an$rho
  out <- c(.rule("Correlation audit: H0 rho_12 = 0"),
           "Because Sigma is parameterised through its Cholesky factor,",
           "rho_12 = 0 is equivalent to L21 = 0, an INTERIOR point.  The",
           "restriction is therefore an ordinary chi^2_1 likelihood ratio.",
           "",
           .kv("rho_12 estimate", sprintf("%+.4f", r$rho)),
           .kv("LR against the diagonal restriction",
               sprintf("%.4f on 1 df, p = %s", r$lr, cub_pfmt(r$p))))
  if (!is.null(r$prof)) {
    out <- c(out, "", "Profile (every other parameter re-optimised):",
             .pr(r$prof, digits = 5, row.names = FALSE),
             sprintf("  95%% profile set on the evaluated grid: [%s, %s]",
                     cub_num(r$ci[1], 2), cub_num(r$ci[2], 2)))
  }
  if (isTRUE(r$truncated))
    out <- c(out,
             sprintf("  the grid was truncated by the time budget: %d of %d nodes evaluated",
                     if (is.null(r$prof)) 0L else nrow(r$prof), length(r$grid)))
  c(out, "",
    paste0("VERDICT: ", if (r$informative)
      "rho_12 is informative; the unrestricted Sigma is reported."
      else paste0("UNINFORMATIVE CORNER.  The diagonal specification is ",
                  "implied, not because the correlation is zero but because ",
                  "nothing has been learned about it.")))
}

cub_report_coef <- function(an, which = NULL) {
  if (!length(an$coef)) return(c(.rule("Coefficients"), "not computed"))
  if (is.null(which)) which <- names(an$coef)
  out <- c(.rule("Coefficients, respondent-clustered standard errors"),
           "A positive coefficient means more of the quantity named in its own",
           "equation.  AME is the average derivative of that quantity on the",
           "(0,1) scale; AME_ER is the average derivative of E(R_it) on the",
           "category scale.  Both are reported because they can disagree in",
           "sign.  Cholesky coordinates (log.L11, log.L22, L21) are listed for",
           "completeness and never tested.", "")
  for (nm in which) {
    cc <- an$coef[[nm]]
    out <- c(out, sprintf("-- %s --", cc$label),
             .pr(cc$tab, digits = 4),
             sprintf("  cond(H) = %.4g | H positive definite: %s | max|sum_i score_i| = %.2e | KKT informative: %s",
                     cc$kappa, cc$pd, cc$score_sum, cc$kkt_informative))
    if (isTRUE(cc$collapsed))
      out <- c(out,
               "  NOTE: the mixture has COLLAPSED (see the collapse audit).  The",
               "  uncertainty and shelter rows are slopes on components of",
               "  negligible weight; their tests and marginal effects are withheld.")
    if (!is.null(cc$vcn) && isTRUE(cc$vcn$boundary)) {
      flags <- an$fits[[nm]]$boundary_nat
      out <- c(out, sprintf("  NOTE: frontier (%s).  The variance components are on a",
                            paste(flags, collapse = "; ")),
               "  boundary and their standard errors are withheld; the regression",
               "  coefficients above are unaffected.")
      if (any(grepl("sigma_1 -> 0", flags)))
        out <- c(out, "  sigma_1 -> 0: no permanent heterogeneity in feeling remains",
                 "  once the other terms are in the model.")
      if (any(grepl("sigma_2 -> infinity", flags)))
        out <- c(out, "  sigma_2 -> infinity: the uncertainty effect behaves as a latent",
                 "  class; refit with cub_prepare(..., random = \"feeling\").")
    }
    if (is.finite(cc$cover))
      out <- c(out, sprintf(
        "  %d of %d comparable parameters have nominal 95%% intervals containing the generating value.",
        cc$cover, cc$ncomparable),
        "  This is a COUNT ON ONE REALISATION, not coverage.")
    if (nm == "CRE-LAG")
      out <- c(out,
               "  NOTE: in this rung the variance components are CONDITIONAL on",
               "  (y_i1, xbar) and are not comparable with marginal values.")
    out <- c(out, "")
  }
  out
}

cub_report_profile <- function(an) {
  if (is.null(an$profile_s1))
    return(c(.rule("Profile interval"), "not computed"))
  p <- an$profile_s1
  out <- c(.rule("Profile interval for sigma^2_1"),
           sprintf("  %s   (%.0f s)", cub_fmt_profile(p), p$secs))
  if (!p$hi_ok || !p$lo_ok)
    out <- c(out,
             "  A limit that could not be bracketed within the time budget is",
             "  reported as a one-sided bound rather than closed by extrapolation.")
  if (!is.null(an$profile_s1_grid))
    out <- c(out, "", "Profile grid:",
             .pr(an$profile_s1_grid, digits = 5, row.names = FALSE))
  out
}

cub_report_tests <- function(an) {
  tb <- an$tests
  pr <- data.frame(
    hypothesis = tb$hypothesis, reference = tb$reference,
    statistic = ifelse(is.finite(tb$statistic),
                       sprintf("%.3f", tb$statistic), "---"),
    df = ifelse(is.finite(tb$df), as.character(tb$df), "---"),
    p = vapply(seq_len(nrow(tb)), function(i)
      if (grepl("WITHHELD", tb$reference[i])) "withheld"
      else cub_pfmt(tb$p[i],
                    if (grepl("B = ", tb$reference[i]))
                      an$control$chibar_B else NA_integer_), ""),
    note = tb$note, stringsAsFactors = FALSE)
  c(.rule("Test battery"),
    .pr(pr, row.names = FALSE),
    "",
    "Reading notes.",
    "  Wald statistics use the respondent-clustered covariance; no Wald",
    "  statistic is ever applied to a variance component.",
    "  H0: Sigma = 0 lies on the boundary of the cone of positive",
    "  semi-definite matrices.  The simulated chi-bar-squared reference is",
    "  WITHHELD when the plug-in information comes from a boundary solution.",
    "  H0: rho_f = rho_u is not scale-free in magnitude; a rejection with",
    "  estimates of OPPOSITE SIGNS is.",
    "  The CRE block is tested jointly AND in halves: the Mundlak means test",
    "  random-effects exogeneity, the initial-condition terms test the",
    "  conditioning on the first wave.")
}

cub_report_fit <- function(an) {
  g <- an$stats_selected; D <- an$D
  tab <- rbind(observed = g$obs, fitted = g$fit, difference = g$obs - g$fit)
  colnames(tab) <- seq_len(D$m)
  c(.rule("Fit of the selected rung"),
    .kv("Rung", an$fit_selected$label),
    .kv("Predictive quadrature order", g$Qpred),
    .kv("max |sum_r p_itr - 1|", sprintf("%.1e", g$rowsum)),
    .kv("Pooled normalised dissimilarity", sprintf("%.4f", g$diss)),
    .kv("Mean log-score", sprintf("%.4f", g$logscore)),
    "",
    .pr(round(tab, 4)),
    "",
    "Dissimilarity by wave:",
    paste0("  ", paste(sprintf("wave %s: %.4f", names(g$diss_wave),
                               g$diss_wave), collapse = "   ")),
    "",
    sprintf("Variance account: observed %.3f vs implied %.3f = E[Var] %.3f + Var[E] %.3f (ratio %.3f)",
            g$var_obs, g$EV + g$VE, g$EV, g$VE, (g$EV + g$VE) / g$var_obs),
    "",
    "Binned residuals over bins of the fitted conditional mean:",
    .pr(g$binres, digits = 3, row.names = FALSE),
    sprintf("  %d of %d bins outside +-2/sqrt(n_b)", g$out_band, g$nbins))
}

cub_report_quad <- function(an) {
  q <- an$quad
  out <- c(.rule("Quadrature order"),
           "The integral is evaluated on a FIXED Cholesky-scaled Gauss-Hermite",
           "product grid, so log-likelihoods along the ladder are comparable.",
           "",
           "Log-likelihood at the retained parameter vector, over Q:",
           .pr(q$table, digits = 7, row.names = FALSE),
           sprintf("  |ll(Q = %d) - ll(Q = %d)| = %.2e against a tolerance of %.0e",
                   an$control$Q, max(q$table$Q), q$drift, q$tol),
           sprintf("  VERDICT: %s", if (!isTRUE(q$re)) "no integral in this rung"
                   else if (q$adequate) "Q is sufficient" else "Q is insufficient"))
  if (isTRUE(q$frontier) && !q$adequate)
    out <- c(out, "  The selected rung is at a frontier, so it was not refitted at a higher",
             "  order; read its log-likelihood as a lower bound.")
  if (isTRUE(q$refitted))
    out <- c(out,
             sprintf("  The selected rung was REFITTED at Q = %d: log-likelihood moved from %.4f to %.4f (%+.4f).",
                     q$Q_used, q$ll_before, q$ll_after, q$ll_change))
  out
}

cub_report_eb <- function(an) {
  e <- an$eb
  rows <- rbind(`theta estimated` = e$estimated)
  if (!is.null(e$oracle)) rows <- rbind(rows, `theta ORACLE` = e$oracle)
  out <- c(.rule("Subject effects (empirical Bayes)"),
           .pr(round(rows, 3)),
           "",
           sprintf("sigma_1 estimated %.3f%s | sigma_2 estimated %.3f%s",
                   e$sigma[["sigma_1"]],
                   if (!is.null(e$sigma_true))
                     sprintf(" vs true %.3f", e$sigma_true[["sigma_1"]]) else "",
                   e$sigma[["sigma_2"]],
                   if (!is.null(e$sigma_true))
                     sprintf(" vs true %.3f", e$sigma_true[["sigma_2"]]) else ""),
           "",
           "  sd(posterior means) < sigma is SHRINKAGE, not error.  The posterior",
           "  means are an ORDERING device; no p-value is attached to them.")
  if (!is.null(e$ll_oracle))
    out <- c(out, sprintf(
      "  ll(oracle) = %.2f vs ll(ML) = %.2f: the ML value must be the larger (%s).",
      e$ll_oracle, e$ll_ml, e$ll_ml >= e$ll_oracle))
  out
}

cub_report_oos <- function(an) {
  if (is.null(an[["oos"]]))
    return(c(.rule("Out-of-sample"),
             paste0("not reported: ",
                    if (!is.null(an$note_oos)) an$note_oos else "disabled")))
  o <- an$oos
  c(.rule("Out-of-sample: held-out final wave"),
    "Each respondent's final wave is held out and every model is refitted on",
    "the remainder.  Constructed features are recentred on the TRAINING rows",
    "only, and the benchmarks receive the mixture's full information set.",
    "",
    sprintf("Test rows: %d.  Common information set (%d regressors):",
            o$n_test, length(o$regressors)),
    paste0("  ", paste(o$regressors, collapse = ", ")),
    "",
    .pr(round(o$scores, 4)),
    "",
    sprintf("Training log-likelihoods: %s",
            paste(sprintf("%s %.2f (p = %d)", names(o$ll), o$ll, o$p),
                  collapse = " | ")),
    sprintf("Metric winners against the proportional-odds benchmark: %s",
            paste(sprintf("%s = %s", names(o$winner), o$winner),
                  collapse = " | ")),
    sprintf("VERDICT: %s (%d of 4 metrics; the designated arbiter, RPS, favours %s)",
            o$verdict, o$n_win, o$arbiter))
}

cub_report_memory <- function(an) {
  if (is.null(an$memory))
    return(c(.rule("Memory profile"),
             "unavailable: the fitted rung carries no lagged features"))
  fd <- an$fits[[an$spec_dyn]]
  rf <- if ("xi:lag_f" %in% names(fd$th)) unname(fd$th["xi:lag_f"]) else NA_real_
  ru <- if ("ups:lag_u" %in% names(fd$th)) unname(fd$th["ups:lag_u"]) else NA_real_
  c(.rule("Memory profile"),
    "The feeling feature is the logit of the plotting position (r - 0.5)/m and is",
    "monotone in the previous rating.  The uncertainty feature is",
    "ECCENTRICITY, V-shaped in the previous rating, so a single coefficient",
    "cannot summarise the uncertainty dynamics; rho_u < 0 means that a",
    "CENTRAL previous answer predicts higher uncertainty now.",
    "",
    .pr(an$memory, digits = 4, row.names = FALSE),
    "",
    sprintf("Logit shift from the lowest to the highest previous rating, feeling:      %+.3f",
            rf * diff(.feat_f(c(1, an$D$m), an$D$m))),
    sprintf("Logit shift from a midpoint to an endpoint previous rating, uncertainty: %+.3f",
            ru))
}

cub_report_verify <- function(an) {
  v <- an$verif
  out <- c(.rule("Collapse audit"),
           "V1 is computed by stats::glm.fit and uses nothing from the mixture",
           "code, so it is an independent confirmation.",
           "",
           .pr(v$table, row.names = FALSE),
           "",
           sprintf("From CUBpanel(0): mean upsilon %.3e (max %.3e) | mean delta %.3e (max %.3e)",
                   v$mean_ups, v$max_ups, v$mean_del, v$max_del),
           sprintf("Model-implied total variance %.3f against an observed %.3f (ratio %.3f, sd ratio %.3f)",
                   v$implied_total, v$implied_total / v$V4, v$V4, v$sd_ratio))
  if (isTRUE(v$collapsed))
    out <- c(out, "",
             "VERDICT: the mixture has COLLAPSED onto the boundary of the family.",
             "The fitted model is a shifted-binomial regression; do not report the",
             "uncertainty or shelter coefficients of a collapsed rung.")
  else
    out <- c(out, "", "VERDICT: no collapse.  All three components carry weight.")
  if (isTRUE(v$cold$done))
    out <- c(out, "",
             sprintf("Cold-start audit of %s: warm start %.4f, cold start %.4f.%s",
                     v$cold$rung, v$cold$ll_warm, v$cold$ll_cold,
                     if (v$cold$replaced)
                       "  The cold-start fit was HIGHER and is the one reported in the ladder."
                     else "  The warm-start fit stands."))
  out
}

cub_report_timing <- function(an) {
  t <- unlist(an$timing)
  if (!length(t)) return(c(.rule("Computing time"), "not recorded"))
  c(.rule("Computing time"),
    sprintf("  %-14s %8.1f s", names(t), t),
    sprintf("  %-14s %8.1f s", "total", an$secs))
}

#' Every reported scalar as a key-value list
#'
#' @param an an object returned by \code{\link{cubpanel_analyse}}.
#' @param prefix key prefix.
#' @return A named list of character strings, ready for a manuscript.
#' @export
cubpanel_export <- function(an, prefix = "X") {
  D <- an$D; dd <- an$decomp; f <- an$floor; v <- an$verif
  P <- list()
  put <- function(k, val) P[[paste0(prefix, ":", k)]] <<- as.character(val)
  put("N", D$N); put("T", D$info$maxT); put("rows", D$n)
  put("m", D$m); put("cs", D$cs)
  put("support", sprintf("$\\{%s\\}$", paste(range(D$info$support),
                                             collapse = ",\\dots,")))
  put("ndel", D$info$n_del); put("ngap", D$info$n_gap)
  put("vtot", cub_num(dd[["total"]])); put("vb", cub_num(dd[["between"]]))
  put("vw", cub_num(dd[["within"]]))
  put("bshare", cub_num(dd[["between_share"]]))
  put("icc", cub_num(dd[["icc"]]))
  put("R", cub_num(f[["R"]])); put("floor", cub_num(f[["floor"]]))
  put("residvar", cub_num(f[["resid_var"]]))
  put("distcs", cub_num(f[["dist_cs"]]))
  put("ctrf", cub_num(D$ctr[["lag_f"]], 4))
  put("ctru", cub_num(D$ctr[["lag_u"]], 4))
  for (nm in names(an$fits)) {
    sfx <- tolower(gsub("[^A-Za-z0-9]", "", nm))
    put(paste0("ll", sfx), cub_num(an$fits[[nm]]$ll, 2))
    put(paste0("aic", sfx), cub_num(an$fits[[nm]]$aic, 2))
    put(paste0("bic", sfx), cub_num(an$fits[[nm]]$bicN, 2))
    put(paste0("diss", sfx), cub_num(an$diss[[nm]], 4))
    put(paste0("p", sfx), an$fits[[nm]]$p)
  }
  put("selbicN", an$fits[[an$selected$bicN]]$label)
  put("selaic", an$fits[[an$selected$aic]]$label)
  if (!is.null(an$rho)) {
    put("rhohat", cub_num(an$rho$rho, 3)); put("rholr", cub_num(an$rho$lr, 3))
    put("rhop", cub_ptex(an$rho$p))
    put("rhoverdict", if (an$rho$informative) "informative"
        else "uninformative corner")
  }
  if (length(an$coef)) {
    cc <- an$coef[[an$primary_coef]]
    put("cond", sprintf("$%.3g$", cc$kappa))
    tb <- cc$tab
    for (j in seq_len(nrow(tb))) {
      key <- gsub("[^A-Za-z0-9]", "", rownames(tb)[j])
      if ("True" %in% names(tb))
        put(paste0("t", key), if (is.finite(tb$True[j]))
          sprintf("$%.3f$", tb$True[j]) else "---")
      put(paste0("e", key), sprintf("$%.3f$", tb$est[j]))
      put(paste0("s", key), if (is.finite(tb$se[j]))
        sprintf("$%.3f$", tb$se[j]) else "$\\dagger$")
      if ("AME" %in% names(tb)) {
        put(paste0("a", key), if (is.finite(tb$AME[j]))
          sprintf("$%.4f$", tb$AME[j]) else "---")
        put(paste0("q", key), if (is.finite(tb$p_AME[j]))
          cub_ptex(tb$p_AME[j]) else "---")
        put(paste0("y", key), if (is.finite(tb$AME_ER[j]))
          sprintf("$%.4f$", tb$AME_ER[j]) else "---")
      }
    }
  }
  tt <- an$tests
  for (j in seq_len(nrow(tt))) {
    key <- gsub("[^A-Za-z0-9]", "", tt$hypothesis[j])
    put(paste0("w", key), cub_num(tt$statistic[j], 3))
    put(paste0("qq", key), cub_ptex(tt$p[j]))
  }
  g <- an$stats_selected
  put("dissfit", cub_num(g$diss, 4)); put("nbins", g$nbins)
  put("outband", g$out_band); put("logscore", cub_num(g$logscore, 4))
  put("impliedtot", cub_num(g$EV + g$VE))
  put("varratio", cub_num(v$V4)); put("sdratio", cub_num(v$sd_ratio))
  put("V1", sprintf("%.1e", v$V1)); put("V2", sprintf("%.0e", v$V2))
  put("V3", sprintf("%.0e", v$V3))
  put("V5", if (isTRUE(v$V5)) "yes" else if (isFALSE(v$V5)) "no" else "n/a")
  if (!is.null(an$oos)) {
    put("rps", cub_num(an$oos$scores[1, "RPS"], 4))
    put("rpspo", cub_num(an$oos$scores[2, "RPS"], 4))
    put("rpssb", cub_num(an$oos$scores[3, "RPS"], 4))
    put("oosverdict", an$oos$verdict)
  }
  if (!is.null(an$profile_s1)) {
    put("s1est", cub_num(an$profile_s1$est, 4))
    put("s1lo", cub_num(an$profile_s1$lo, 4))
    put("s1hi", sprintf("%s%s", if (an$profile_s1$hi_ok) "" else ">",
                        cub_num(an$profile_s1$hi, 4)))
  }
  P
}

cub_report_export <- function(an, prefix = "X") {
  P <- cubpanel_export(an, prefix)
  c(.rule("Export: every reported scalar as a key-value list"),
    sprintf("  %-28s = %s", names(P), unlist(P)))
}

#' LaTeX table bodies
#'
#' @param an an object returned by \code{\link{cubpanel_analyse}}.
#' @param which rung for the coefficient table.
#' @return Character vectors of LaTeX rows.
#' @name cub_latex
NULL

#' @rdname cub_latex
#' @export
cub_latex_ladder <- function(an) {
  tb <- an$ladder$table
  c("% ladder body",
    vapply(seq_len(nrow(tb)), function(i) sprintf(
      "%-34s & %2d & $%.2f$ & $%.2f$ & $%.2f$ & $%.4f$ \\\\",
      tb$spec[i], tb$p[i], tb$loglik[i], tb$AIC[i], tb$BIC_N[i], tb$Diss[i]),
      ""))
}

#' @rdname cub_latex
#' @export
cub_latex_coef <- function(an, which = NULL) {
  if (is.null(which)) which <- an$primary_coef
  tb <- an$coef[[which]]$tab
  has_true <- "True" %in% names(tb)
  c(sprintf("%% coefficient body for %s", an$coef[[which]]$label),
    vapply(seq_len(nrow(tb)), function(i) sprintf(
      "%-26s &%s $%.3f$ & %s & %s & %s & %s \\\\",
      rownames(tb)[i],
      if (has_true) paste0(" ", if (is.finite(tb$True[i]))
        sprintf("$%.3f$", tb$True[i]) else "---", " &") else "",
      tb$est[i],
      if (is.finite(tb$se[i])) sprintf("$%.3f$", tb$se[i]) else "$\\dagger$",
      if (!is.null(tb$AME) && is.finite(tb$AME[i]))
        sprintf("$%.4f$", tb$AME[i]) else "---",
      if (!is.null(tb$p_AME) && is.finite(tb$p_AME[i]))
        cub_ptex(tb$p_AME[i]) else "---",
      if (!is.null(tb$AME_ER) && is.finite(tb$AME_ER[i]))
        sprintf("$%.4f$", tb$AME_ER[i]) else "---"), ""))
}

#' @rdname cub_latex
#' @export
cub_latex_tests <- function(an) {
  tb <- an$tests
  c("% test battery body",
    vapply(seq_len(nrow(tb)), function(i) sprintf(
      "%-34s & %s & %s & %s & %s \\\\",
      tb$hypothesis[i], tb$reference[i],
      if (is.finite(tb$statistic[i])) sprintf("$%.3f$", tb$statistic[i]) else "---",
      if (is.finite(tb$df[i])) sprintf("$%d$", as.integer(tb$df[i])) else "---",
      cub_ptex(tb$p[i])), ""))
}

#' The full text report
#'
#' @param an an object returned by \code{\link{cubpanel_analyse}}.
#' @param blocks subset of blocks to print (all when \code{NULL}).
#' @param prefix key prefix for the export block.
#' @return A character vector.
#' @export
cubpanel_report <- function(an, blocks = NULL, prefix = "X") {
  all_blocks <- c(
    data = "cub_report_data", dispersion = "cub_report_dispersion",
    checks = "cub_report_checks", ladder = "cub_report_ladder",
    chains = "cub_report_chains", rho = "cub_report_rho",
    coef = "cub_report_coef", profile = "cub_report_profile",
    tests = "cub_report_tests", fit = "cub_report_fit",
    quad = "cub_report_quad", eb = "cub_report_eb",
    oos = "cub_report_oos", memory = "cub_report_memory",
    verify = "cub_report_verify", timing = "cub_report_timing")
  if (is.null(blocks)) blocks <- names(all_blocks)
  out <- c(
    .rule("CUBpanel analysis report", "#"),
    sprintf("  CUBpanel %s | %s | R %s | %s", an$stamp$version,
            format(an$stamp$when, "%Y-%m-%d %H:%M:%S"),
            an$stamp$R, an$stamp$platform),
    sprintf("  elapsed %.1f s | estimation quadrature Q = %d | predictive Q = %d",
            an$secs, an$control$Q, an$control$Qpred),
    "")
  for (b in blocks)
    out <- c(out, do.call(all_blocks[[b]], list(an)), "")
  out
}

cub_report_mc <- function(mcraw) {
  if (is.null(mcraw))
    return(c(.rule("Replication study"), "no usable replications"))
  s <- cub_mc_summary(mcraw)
  ach <- max(s$param$R_ok)
  secs <- attr(mcraw, "secs"); nc <- attr(mcraw, "ncores")
  per <- secs / max(ach, 1) * nc
  Rmin <- attr(mcraw, "R_min")
  if (ach < Rmin)
    return(c(.rule("Replication study: NOT REPORTED"),
             sprintf("%d usable replications against a floor of %d.", ach, Rmin),
             sprintf("Observed cost: %.0f s per replication per core, %d cores.",
                     per, nc),
             sprintf("  R = 500: %.1f core-hours, %.1f h wall-clock.",
                     per * 500 / 3600, per * 500 / nc / 3600)))
  pa <- s$param
  for (cc in c("bias", "rmse", "sd_est", "mean_se", "mean_est"))
    pa[[cc]] <- round(pa[[cc]], 4)
  pa$cover95 <- round(pa$cover95, 3)
  c(.rule("Replication study"),
    sprintf("%d usable replications in %.0f s (%.0f s per replication per core).",
            ach, secs, per),
    "", .pr(pa, row.names = FALSE), "",
    "Diagnostics:", .pr(s$diag, row.names = FALSE))
}
