## Replication (Monte Carlo) driver.

CUB_MC_PARS <- c("xi:GenderMale", "xi:Experience", "xi:Inflation", "xi:lag_f",
                 "ups:EducationHigh", "ups:Delivery_Speed",
                 "ups:Customer_Service", "ups:lag_u", "del:Inflation",
                 "sigma2_1", "sigma2_2", "rho_12")

cub_mc_one <- function(r, N = 300L, Tn = 7L, specs = c("RE-LAG", "CRE-LAG"),
                       Q = 11L, truth = CUB_TRUTH_B, seed0 = 7e5,
                       seed_cov = 20240101L, fixed_design = TRUE,
                       tests = TRUE, gtol = 1e-4) {
  sc <- if (fixed_design) seed_cov else as.integer(seed0 + 5e5 + r)
  dat <- try(cub_sim_panelB(N = N, Tn = Tn, seed = as.integer(seed0 + r),
                            seed_cov = sc, truth = truth), silent = TRUE)
  if (inherits(dat, "try-error")) return(NULL)
  D <- try(.prepare_sim(dat, attr(dat, "shelter_cat")), silent = TRUE)
  if (inherits(D, "try-error")) return(NULL)
  tv <- cub_truth_vector(D, truth); fits <- list()
  for (sp in c("0", "RE", "RE-LAG", if ("CRE-LAG" %in% specs) "CRE-LAG")) {
    par <- switch(sp, "0" = character(0), "RE" = "0",
                  "RE-LAG" = "RE", "CRE-LAG" = "RE-LAG")
    f <- try(cub_fit_rung(D, sp, sp, fits, par, TRUE, Q = Q, nstart = 1L,
                          gtol = gtol), silent = TRUE)
    if (inherits(f, "try-error")) return(NULL)
    fits[[sp]] <- f
  }
  lr_sig <- max(2 * (fits[["RE"]]$ll - fits[["0"]]$ll), 0)
  lr_rho <- NA_real_
  if (tests) {
    fd <- try(cub_fit(D, "RE-LAG", FALSE, Q = Q, nstart = 1L, gtol = gtol,
                      start = cub_pad_start(fits[["RE-LAG"]], D,
                                            "RE-LAG", FALSE)), silent = TRUE)
    if (!inherits(fd, "try-error"))
      lr_rho <- max(2 * (fits[["RE-LAG"]]$ll - fd$ll), 0)
  }
  rows <- list()
  for (sp in specs) {
    f <- fits[[sp]]; if (is.null(f)) next
    V <- try(cub_vcov(f), silent = TRUE); if (inherits(V, "try-error")) next
    cc <- try(cub_coeftab(f, V), silent = TRUE)
    if (inherits(cc, "try-error")) next
    tb <- cc$tab; nb <- length(f$boundary_nat) > 0L
    for (pp in CUB_MC_PARS) {
      if (!(pp %in% rownames(tb))) next
      est <- tb[pp, "est"]; se <- tb[pp, "se"]
      ## in the CRE rung the variance components are CONDITIONAL on
      ## (y_i1, xbar) and are not comparable with the marginal truth
      cond <- sp == "CRE-LAG" &&
        pp %in% c("sigma2_1", "sigma2_2", "rho_12")
      true <- if (cond) NA_real_ else unname(tv[pp])
      rows[[length(rows) + 1L]] <- data.frame(
        rep = r, N = N, Tn = Tn, spec = sp, par = pp, est = est, se = se,
        true = true, comparable = !cond,
        cover = if (cond || !is.finite(se) || !is.finite(est)) NA_integer_
        else as.integer(abs(est - true) / se < 1.96),
        frontier = as.integer(nb), kkt = as.integer(f$ok),
        lr_sigma = lr_sig, lr_rho = lr_rho, stringsAsFactors = FALSE)
    }
  }
  if (!length(rows)) return(NULL)
  do.call(rbind, rows)
}

#' Replication study on simulated panel B
#'
#' @param R number of replications.
#' @param N,Tn panel dimensions.
#' @param specs rungs whose estimates are recorded.
#' @param Q quadrature order.
#' @param ncores cores (forked; Unix only, sequential elsewhere).
#' @param budget seconds.
#' @param cache optional \code{.rds} file used to resume.
#' @param R_min replications below which no table is reported.
#' @param fixed_design hold the covariates fixed across replications.
#' @param tests compute the likelihood-ratio statistics.
#' @return A long data frame of estimates, or \code{NULL}.
#' @export
cubpanel_mc <- function(R, N = 300L, Tn = 7L, specs = c("RE-LAG", "CRE-LAG"),
                        Q = 11L, ncores = 1L, budget = Inf, cache = NULL,
                        R_min = 100L, fixed_design = TRUE, tests = TRUE) {
  if (!is.null(cache) && file.exists(cache)) {
    old <- readRDS(cache); done <- max(old$rep, 0L)
    message(sprintf("resuming from cache: %d replications already complete",
                    length(unique(old$rep))))
  } else { old <- NULL; done <- 0L }
  par_ok <- ncores > 1L && .Platform$OS.type == "unix"
  t0 <- Sys.time()
  out <- if (is.null(old)) list() else list(old)
  nok <- if (is.null(old)) 0L else length(unique(old$rep))
  while (nok < R && .el(t0) < budget) {
    idx <- (done + 1L):min(done + ncores, R); done <- max(idx)
    res <- if (par_ok)
      parallel::mclapply(idx, cub_mc_one, N = N, Tn = Tn, specs = specs,
                         Q = Q, fixed_design = fixed_design, tests = tests,
                         mc.cores = ncores)
    else lapply(idx, cub_mc_one, N = N, Tn = Tn, specs = specs, Q = Q,
                fixed_design = fixed_design, tests = tests)
    res <- res[!vapply(res, function(z)
      is.null(z) || inherits(z, "try-error"), TRUE)]
    if (length(res)) {
      out[[length(out) + 1L]] <- do.call(rbind, res)
      nok <- nok + length(res)
      if (!is.null(cache)) saveRDS(do.call(rbind, out), cache)
    }
    if (done >= R) break
  }
  if (!nok) return(NULL)
  df <- do.call(rbind, out)
  attr(df, "secs") <- .el(t0); attr(df, "R_target") <- R
  attr(df, "R_min") <- R_min; attr(df, "ncores") <- ncores
  attr(df, "fixed_design") <- fixed_design
  df
}

cub_mc_summary <- function(df) {
  if (is.null(df)) return(NULL)
  key <- interaction(df$N, df$Tn, df$spec, df$par, drop = TRUE, sep = "|")
  agg <- do.call(rbind, lapply(split(df, key), function(z) {
    cmp <- z$comparable & is.finite(z$est)
    data.frame(N = z$N[1], Tn = z$Tn[1], spec = z$spec[1], par = z$par[1],
               R_ok = sum(is.finite(z$est)),
               true = if (any(cmp)) z$true[cmp][1] else NA_real_,
               mean_est = mean(z$est[is.finite(z$est)]),
               bias = if (any(cmp)) mean(z$est[cmp] - z$true[cmp]) else NA_real_,
               rmse = if (any(cmp))
                 sqrt(mean((z$est[cmp] - z$true[cmp])^2)) else NA_real_,
               sd_est = stats::sd(z$est[is.finite(z$est)]),
               mean_se = mean(z$se[is.finite(z$se)]),
               cover95 = if (any(!is.na(z$cover)))
                 mean(z$cover, na.rm = TRUE) else NA_real_,
               stringsAsFactors = FALSE)
  }))
  agg <- agg[order(agg$N, agg$Tn, agg$spec, match(agg$par, CUB_MC_PARS)), ]
  rownames(agg) <- NULL
  u <- unique(df[, c("rep", "N", "Tn", "spec", "frontier", "kkt",
                     "lr_sigma", "lr_rho")])
  dg <- do.call(rbind, lapply(
    split(u, interaction(u$N, u$Tn, u$spec, drop = TRUE, sep = "|")),
    function(z) data.frame(
      N = z$N[1], Tn = z$Tn[1], spec = z$spec[1], R = nrow(z),
      KKT_rate = mean(z$kkt), frontier_rate = mean(z$frontier),
      reject_Sigma0_5pct =
        mean(stats::pchisq(z$lr_sigma, 3, lower.tail = FALSE) < 0.05),
      reject_rho12_5pct =
        mean(stats::pchisq(z$lr_rho, 1, lower.tail = FALSE) < 0.05,
             na.rm = TRUE),
      stringsAsFactors = FALSE)))
  rownames(dg) <- NULL
  list(param = agg, diag = dg)
}
