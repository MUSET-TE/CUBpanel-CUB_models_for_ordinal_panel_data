## =====================================================================
## CUBpanel: An R and shiny Application for Ordinal Panel Data
## Replication script for Section 4.2 and Table 9 (repeated sampling)
##
## Requires: CUBpanel (>= 0.9.2). Results are deterministic: replication r
## uses seed 700000 + r for the responses, and the covariates are held fixed
## (seed_cov = 20240101), so the same R and N reproduce Table 9 exactly.
##
## Run time (one core, Q = 11): about 15 s per replication for N = 300 and
## 30-55 s for N = 600, i.e. about 50 + 75 minutes. On Linux or macOS set
## NCORES > 1 to run replications in parallel. The cache files allow an
## interrupted run to resume where it stopped.
## =====================================================================

library("CUBpanel")
NCORES <- 1L

## ---- Simulation -----------------------------------------------------
mc300 <- cubpanel_mc(R = 200, N = 300L, Tn = 7L, specs = "RE-LAG", Q = 11L,
                     ncores = NCORES, cache = "mc300.rds")
mc600 <- cubpanel_mc(R = 100, N = 600L, Tn = 7L, specs = "RE-LAG", Q = 11L,
                     ncores = NCORES, cache = "mc600.rds")

## ---- Summary: bias, Monte Carlo SD, mean clustered SE, coverage ------
mc_table <- function(df) {
  df <- df[df$spec == "RE-LAG", ]
  out <- do.call(rbind, lapply(split(df, df$par), function(z) data.frame(
    parameter = z$par[1],
    true      = z$true[1],
    bias      = mean(z$est) - z$true[1],
    sd        = sd(z$est),
    se        = mean(z$se, na.rm = TRUE),
    coverage  = mean(z$cover, na.rm = TRUE))))
  out <- out[match(CUBpanel:::CUB_MC_PARS, out$parameter), ]
  rownames(out) <- NULL
  out
}
mc_extra <- function(df) {
  df <- df[df$spec == "RE-LAG", ]
  lr <- tapply(df$lr_rho, df$rep, `[`, 1)
  c(replications = length(unique(df$rep)),
    frontier_share = mean(tapply(df$frontier, df$rep, max)),
    power_rho12 = mean(lr > qchisq(0.95, 1), na.rm = TRUE))
}

tab300 <- mc_table(mc300); tab600 <- mc_table(mc600)
cat("\n== N = 300 ==\n"); print(tab300, digits = 3); print(round(mc_extra(mc300), 3))
cat("\n== N = 600 ==\n"); print(tab600, digits = 3); print(round(mc_extra(mc600), 3))

write.csv(tab300, "table9_N300.csv", row.names = FALSE)
write.csv(tab600, "table9_N600.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "sessionInfo_monte_carlo.txt")
