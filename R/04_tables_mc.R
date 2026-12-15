## 04_tables_mc.R -- Table 4 from the saved Monte Carlo reports (results/mc)
source("R/utils_parse.R")
fs <- list.files("results/mc", "\\.rds$", full.names = TRUE)
L  <- lapply(fs, readRDS)
L  <- L[vapply(L, function(o) !is.null(o$report), TRUE)]
cat("usable replications:", length(L), "\n")

row_of <- function(o) {
  RL <- coef_block(o$report, "CUBpanel(RE-LAG)"); CR <- coef_block(o$report, "CUBpanel(CRE-LAG)")
  g  <- function(cb, k, w = "est") if (!is.null(cb[[k]])) cb[[k]][[w]] else NA_real_
  tb <- parse_battery(o$report)
  gp <- function(h, k = 1) { r <- which(tb$hyp == h); if (length(r) >= k) tb$p[r[k]] else NA_real_ }
  data.frame(scen = o$scen, r = o$r,
    beta = g(RL, "xi:x1"), beta_se = g(RL, "xi:x1", "se"),
    gamma = g(RL, "ups:w1"), gamma_se = g(RL, "ups:w1", "se"),
    alpha = g(RL, "del:z1"), alpha_se = g(RL, "del:z1", "se"),
    lamf = g(RL, "xi:lag_f"), lamf_se = g(RL, "xi:lag_f", "se"),
    lamu = g(RL, "ups:lag_u"), lamu_se = g(RL, "ups:lag_u", "se"),
    s2_1 = g(RL, "sigma2_1"), s2_2 = g(RL, "sigma2_2"), rho = g(RL, "rho_12"),
    cre_lamf = g(CR, "xi:lag_f"), cre_lamf_se = g(CR, "xi:lag_f", "se"),
    cre_beta = g(CR, "xi:x1"), cre_beta_se = g(CR, "xi:x1", "se"),
    p_eq = gp("rho_f = rho_u"), p_lam0 = gp("rho_f = rho_u = 0"), p_rho = gp("rho_12 = 0"),
    p_sig_chi = gp("Sigma = 0", 2), p_mund = gp("(a) Mundlak means = 0"),
    p_ic = gp("(b) initial conditions = 0"),
    frontier = as.numeric(any(grepl("FRONTIER", o$report))),
    collapsed = if (is.null(o$collapsed)) NA else as.numeric(o$collapsed),
    R_disp = if (is.null(o$R_disp)) NA else o$R_disp)
}
d <- do.call(rbind, lapply(L, row_of))
write.csv(d, "results/mc_replications.csv", row.names = FALSE)

st <- function(e, se, t) c(truth = t, mean = mean(e), bias = mean(e) - t, median = median(e),
  q25 = unname(quantile(e, .25)), q75 = unname(quantile(e, .75)), rmse = sqrt(mean((e - t)^2)),
  cov = if (is.null(se)) NA else mean(abs(e - t) <= 1.96 * se))
d1 <- d[d$scen == "s1", ]; d0 <- d[d$scen == "s0", ]; d2 <- d[d$scen == "s2", ]
tab <- rbind(
  d1_beta = st(d1$beta, d1$beta_se, .5),   d1_alpha = st(d1$alpha, d1$alpha_se, .7),
  d1_gamma = st(d1$gamma, d1$gamma_se, .8), d1_lamf = st(d1$lamf, d1$lamf_se, .5),
  d1_lamu = st(d1$lamu, d1$lamu_se, -.4),  d1_s2_1 = st(d1$s2_1, NULL, .5),
  d1_s2_2 = st(d1$s2_2, NULL, .8),          d1_rho = st(d1$rho, NULL, .3),
  d1_cre_lamf = st(d1$cre_lamf, d1$cre_lamf_se, .5), d1_cre_beta = st(d1$cre_beta, d1$cre_beta_se, .5),
  d0_beta = st(d0$beta, d0$beta_se, .5),   d0_lamf = st(d0$lamf, d0$lamf_se, .3),
  d0_lamu = st(d0$lamu, d0$lamu_se, .3),   d0_s2_1 = st(d0$s2_1, NULL, .5),
  d0_cre_lamf = st(d0$cre_lamf, d0$cre_lamf_se, .3))
print(round(tab, 3))
rej <- function(p) mean(p < 0.05, na.rm = TRUE)
tests <- c(size_eq = rej(d0$p_eq), power_eq = rej(d1$p_eq), size_rho = rej(d0$p_rho),
           power_lam0_d1 = rej(d1$p_lam0), power_lam0_d2 = rej(d0$p_lam0),
           sigma_chi_d1 = rej(d1$p_sig_chi), sigma_chi_d2 = rej(d0$p_sig_chi),
           mundlak_size_d1 = rej(d1$p_mund), mundlak_size_d2 = rej(d0$p_mund),
           ic_power_d1 = rej(d1$p_ic), ic_power_d2 = rej(d0$p_ic),
           frontier_d1 = mean(d1$frontier), frontier_d2 = mean(d0$frontier))
print(round(tests, 2))
if (nrow(d2)) cat("design 3: R range", round(range(d2$R_disp), 2), " R<1:", mean(d2$R_disp < 1),
                  " collapsed:", mean(d2$collapsed), "\n")
write.csv(round(tab, 4), "results/table4_estimates.csv")
write.csv(t(round(tests, 4)), "results/table4_tests.csv", row.names = FALSE)
