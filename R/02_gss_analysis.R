## 02_gss_analysis.R
## GSS case study (Section 7): full specification ladder, tests, response budget,
## memory profile. Settings are those of the run reported in the article
## (CUBpanel 0.9.2, about 72 minutes on three cores).
## Output: results/gss_report.txt, results/gss_analysis.rds

library(CUBpanel)
dir.create("results", showWarnings = FALSE)

gss <- read.csv("data/gss_eqwlth_panel.csv")

D <- cub_prepare(
  gss, id = "Respondent", time = "Period", response = "Y", m = 7L,
  feeling     = ~ LogIncome + Unemployed + Educ + Cohort + Female + Black + OtherR +
                  P08 + P10 + Yr2010 + Yr2012 + Yr2014,
  uncertainty = ~ LowEduc + Cohort + Female,
  shelter     = ~ Phone + LowEduc,
  shelter_cat = 4L, random = "both")

ctl <- cubpanel_control(
  Q = 15L, Qpred = 31L, Qtol = 0.01, refit_if_Q_inadequate = TRUE,
  selfcheck = TRUE, rho_audit = TRUE, rho_budget = 150,
  profile = TRUE, profile_budget = 150, profile_grid = FALSE, profile_grid_budget = 150,
  chibar_B = 5000L, cold_start_audit = TRUE, oos = TRUE, fit_budget = 1800,
  progress = function(frac, msg) message(sprintf("[%3.0f%%] %s", 100 * frac, msg)))

set.seed(20261205)
an <- cubpanel_analyse(D, ctl)
writeLines(cubpanel_report(an), "results/gss_report.txt")
saveRDS(an, "results/gss_analysis.rds")
cat("Dispersion ratio R =", an$floor[["R"]], "\n")
