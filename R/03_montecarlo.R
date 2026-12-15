## 03_montecarlo.R
## Monte Carlo study of Section 6 (Table 4): N = 300, T = 3, 100 replications per design.
##   design 1 (s1): RE-LAG data, lambda_phi = 0.5, lambda_ups = -0.4, rho = 0.3
##   design 2 (s0): lambda_phi = lambda_ups = 0.3, rho = 0 (size of the tests)
##   design 3 (s2): under-dispersed data, endpoint shelter (collapse)
## Each replication fits the full ladder and saves the full CUBpanel report in
## results/mc/, so the script can be interrupted and restarted.
## About 134 minutes on three cores in parallel (30-150 s per replication).

library(CUBpanel)
library(parallel)

R_REPS  <- 100
N_CORES <- max(1, detectCores() - 1)
OUT_DIR <- "results/mc"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
M <- 7; C_SHELTER <- 4

TRUTH <- list(
  s1 = list(beta = 0.5, gamma = 0.8, alpha = 0.7, lam_f = 0.5, lam_u = -0.4,
            s2_1 = 0.5, s2_2 = 0.8, rho = 0.3, b0 = 0.0, g0 = -1.6, a0 = -1.9),
  s0 = list(beta = 0.5, gamma = 0.8, alpha = 0.7, lam_f = 0.3, lam_u = 0.3,
            s2_1 = 0.5, s2_2 = 0.8, rho = 0.0, b0 = 0.0, g0 = -1.6, a0 = -1.9))

## ---- data generating processes ---------------------------------------
g_phi <- function(y, m = M) qlogis((y - 0.5) / m)
g_ups <- function(y, m = M) abs(y - (m + 1) / 2) / ((m - 1) / 2)
r_cub <- function(phi, ups, del, m = M, c = C_SHELTER) {
  n <- length(phi); u <- runif(n)
  as.integer(ifelse(u < del, c,
             ifelse(u < del + (1 - del) * ups, sample.int(m, n, replace = TRUE),
                    1 + rbinom(n, m - 1, phi))))
}
simulate_panel <- function(N, T, tr, c = C_SHELTER) {
  S  <- matrix(c(tr$s2_1, tr$rho * sqrt(tr$s2_1 * tr$s2_2),
                 tr$rho * sqrt(tr$s2_1 * tr$s2_2), tr$s2_2), 2)
  Z  <- matrix(rnorm(2 * N), N) %*% chol(S)
  xi <- rnorm(N, 0, 0.7)
  out <- vector("list", T); yprev <- NULL
  for (t in seq_len(T)) {
    x <- xi + rnorm(N, 0, 0.7); w <- rbinom(N, 1, 0.4); z <- rbinom(N, 1, 0.3)
    lf <- if (t == 1) 0 else tr$lam_f * g_phi(yprev)
    lu <- if (t == 1) 0 else tr$lam_u * g_ups(yprev)
    y <- r_cub(plogis(tr$b0 + tr$beta * x + lf + Z[, 1]),
               plogis(tr$g0 + tr$gamma * w + lu + Z[, 2]),
               plogis(tr$a0 + tr$alpha * z), c = c)
    out[[t]] <- data.frame(id = seq_len(N), wave = t, Y = y, x1 = x, w1 = w, z1 = z)
    yprev <- y
  }
  do.call(rbind, out)
}
simulate_under <- function(N, T) {
  u <- rnorm(N, 0, 0.5)
  do.call(rbind, lapply(seq_len(T), function(t) {
    x <- rnorm(N)
    data.frame(id = seq_len(N), wave = t,
               Y = as.integer(pmin(M, pmax(1, round(4 + 0.6 * x + u + rnorm(N, 0, 0.5))))),
               x1 = x, w1 = rbinom(N, 1, 0.4), z1 = rbinom(N, 1, 0.3))
  }))
}
disp_ratio <- function(d, m = M) {
  e <- d[d$wave > 1, ]
  f <- glm(cbind(Y - 1, m - Y) ~ x1, family = binomial, data = e)
  mu <- 1 + (m - 1) * fitted(f)
  (var(e$Y) - var(mu)) / mean((mu - 1) * (m - mu) / (m - 1))
}

## ---- one replication ---------------------------------------------------
one_rep <- function(scen, N, T, r) {
  f <- file.path(OUT_DIR, sprintf("%s_N%d_T%d_r%03d.rds", scen, N, T, r))
  if (file.exists(f)) return(invisible(NULL))
  set.seed(1e6 * (scen == "s1") + 1e4 * N + 100 * T + r)
  cs <- if (scen == "s2") 1L else C_SHELTER
  d  <- if (scen == "s2") simulate_under(N, T) else simulate_panel(N, T, TRUTH[[scen]])
  t0 <- Sys.time()
  an <- tryCatch({
    D <- cub_prepare(d, id = "id", time = "wave", response = "Y", m = M,
                     feeling = ~ x1, uncertainty = ~ w1, shelter = ~ z1,
                     shelter_cat = cs, random = "both")
    cubpanel_analyse(D, cubpanel_control(
      Q = 15L, Qpred = 21L, Qtol = 0.01, refit_if_Q_inadequate = FALSE, selfcheck = FALSE,
      rho_audit = TRUE, rho_budget = 1, profile = FALSE, profile_grid = FALSE,
      chibar_B = 1000L, cold_start_audit = FALSE, oos = FALSE, fit_budget = 900))
  }, error = function(e) e)
  if (inherits(an, "error")) {
    saveRDS(list(scen = scen, r = r, err = conditionMessage(an), report = NULL), f)
  } else {
    saveRDS(list(scen = scen, r = r, err = NA_character_, report = cubpanel_report(an),
                 collapsed = isTRUE(an$verif$collapsed), R_disp = disp_ratio(d),
                 secs = as.numeric(difftime(Sys.time(), t0, units = "secs"))), f)
  }
  invisible(NULL)
}

## ---- run ----------------------------------------------------------------
jobs <- expand.grid(scen = c("s1", "s0", "s2"), r = seq_len(R_REPS), stringsAsFactors = FALSE)
job_list <- split(jobs, seq_len(nrow(jobs)))
cl <- makeCluster(N_CORES)
clusterEvalQ(cl, library(CUBpanel))
clusterExport(cl, c("M", "C_SHELTER", "TRUTH", "OUT_DIR", "g_phi", "g_ups", "r_cub",
                    "simulate_panel", "simulate_under", "disp_ratio", "one_rep"))
invisible(parLapply(cl, job_list, function(j) one_rep(j$scen, 300, 3, j$r)))
stopCluster(cl)
cat("Monte Carlo fits done. Run R/04_tables_mc.R for Table 4.\n")
