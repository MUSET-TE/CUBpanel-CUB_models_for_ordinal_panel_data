## =====================================================================
##  Replication script for the manuscript.
##
##    Rscript replication.R              simulated panels + GSS application
##    Rscript replication.R mc 500       adds the 500-replication study
##
##  Every number, table and figure in the paper is written to ./output.
##  Computing times on the reference machine are written to
##  output/timing.txt so that readers can judge what to expect.
## =====================================================================

library(CUBpanel)
options(digits = 6, width = 135, warn = 1)
T0 <- Sys.time()
tic <- function(...) cat(sprintf("[%7.1fs] %s\n",
                                 as.numeric(difftime(Sys.time(), T0, units = "secs")),
                                 paste0(...)))
OUT <- "output"; dir.create(OUT, showWarnings = FALSE)
args <- commandArgs(trailingOnly = TRUE)
RUN_MC <- length(args) && args[1] == "mc"
R_MC   <- if (RUN_MC && length(args) > 1) as.integer(args[2]) else 500L
NCORES <- max(1L, min(parallel::detectCores(), 4L))
progress <- function(frac, msg) tic(sprintf("  [%3.0f%%] %s", 100 * frac, msg))

prep_sim <- function(d) cub_prepare(
  d, feeling = CUB_SIM_FORMULAS$feeling,
  uncertainty = CUB_SIM_FORMULAS$uncertainty,
  shelter = CUB_SIM_FORMULAS$shelter, shelter_cat = attr(d, "shelter_cat"),
  m = 7)

CTL <- cubpanel_control(
  Q = 15L, Qpred = 31L, Qcheck = c(9L, 15L, 21L, 27L),
  nstart_pool = 3L, rho_budget = 600, profile_budget = 600,
  profile_grid = TRUE, profile_grid_budget = 600, profile_grid_n = 7L,
  chibar_B = 5000L, progress = progress)

## ---- Section 5: simulated panel A (collapse) ------------------------
tic("panel A")
datA <- cub_sim_panelA()
DA <- prep_sim(datA)
anA <- cubpanel_analyse(DA, CTL)
writeLines(cubpanel_report(anA, prefix = "A"),
           file.path(OUT, "report-panelA.txt"))

## ---- Section 5: simulated panel B (all three components) ------------
tic("panel B")
datB <- cub_sim_panelB()
DB <- prep_sim(datB)
truthB <- CUBpanel:::cub_truth_vector(DB, attr(datB, "truth"))
attr(truthB, "truth_list") <- attr(datB, "truth")
anB <- cubpanel_analyse(DB, CTL, truth = truthB,
                        re_true = attr(datB, "re")[DB$subj, , drop = FALSE])
writeLines(cubpanel_report(anB, prefix = "B"),
           file.path(OUT, "report-panelB.txt"))

## ---- Section 6: GSS application ------------------------------------
## Fitted twice.  With correlated effects in both equations the
## uncertainty effect runs to the frontier (sigma_2 -> infinity: with one
## or two estimation rows per respondent it behaves as a latent class) and
## the package stops and flags it; the feeling-only specification is the
## one whose inference is reported.
tic("GSS application")
gss <- read.csv(system.file("extdata", "gss_panel.csv", package = "CUBpanel"))
prep_gss <- function(random) cub_prepare(
  gss, id = "Respondent", time = "Period", response = "Response", m = 7,
  feeling     = ~ Female + Black + OtherR + Educ + Birth + South + Church + P08 + P10,
  uncertainty = ~ Female + Educ + Birth + Church + P08 + P10,
  shelter     = ~ Female + Educ + Church + P08 + P10,
  shelter_cat = 4, random = random)
anG2 <- cubpanel_analyse(prep_gss("both"), CTL)
writeLines(cubpanel_report(anG2, prefix = "G2"),
           file.path(OUT, "report-gss-both.txt"))
anG <- cubpanel_analyse(prep_gss("feeling"), CTL)
writeLines(cubpanel_report(anG, prefix = "G"),
           file.path(OUT, "report-gss.txt"))
DG <- anG$D
saveRDS(list(A = anA, B = anB, G = anG, G2 = anG2),
        file.path(OUT, "analyses.rds"))

## ---- figures ---------------------------------------------------------
tic("figures")
RA <- anA$floor[["R"]]; RB <- anB$floor[["R"]]
cub_png(cub_plot_waves_pair(DA, RA, "Panel A", DB, RB, "Panel B"),
        file.path(OUT, "fig1-data.png"), 2200, 1100)
cub_png(cub_plot_dispersion(list(
  list(label = "panel B", D = DB, mu = anB$stats_selected$mu, R = RB,
       pch_obs = 16, pch_floor = 1, col = grey(0.10)),
  list(label = "panel A", D = DA, mu = anA$stats_selected$mu, R = RA,
       pch_obs = 17, pch_floor = 2, col = grey(0.42)))),
  file.path(OUT, "fig2-dispersion.png"), 1700, 1250)
cub_png(cub_plot_weights(DA, anA$verif$post0,
                         "Panel A: CUBpanel(0) mixing weights at the numerical floor"),
        file.path(OUT, "fig3-collapse.png"), 1700, 1150)
cub_png(cub_plot_profiles(anB$rho, anB$profile_s1_grid, anB$profile_s1),
        file.path(OUT, "fig4-profiles.png"), 2200, 1100)
cub_png(cub_plot_diagnostics(DB, anB$stats_selected, anB$fit_selected$label),
        file.path(OUT, "fig5-diagnostics.png"), 2200, 1700)
cub_png(cub_draw(anB, "memory"), file.path(OUT, "fig6-memory.png"), 2200, 1100)
for (w in c("waves", "ladder", "diagnostics", "memory"))
  cub_png(cub_draw(anG, w), file.path(OUT, sprintf("fig-gss-%s.png", w)),
          2200, if (w == "diagnostics") 1700 else 1100)

## ---- LaTeX bodies and pending values ---------------------------------
tic("tables")
writeLines(c("%% ===== panel A =====", cub_latex_ladder(anA), "",
             cub_latex_coef(anA), "", cub_latex_tests(anA), "",
             "%% ===== panel B =====", cub_latex_ladder(anB), "",
             cub_latex_coef(anB), "", cub_latex_tests(anB), "",
             "%% ===== GSS =====", cub_latex_ladder(anG), "",
             cub_latex_coef(anG), "", cub_latex_tests(anG)),
           file.path(OUT, "tables.tex"))
P <- c(cubpanel_export(anA, "A"), cubpanel_export(anB, "B"),
       cubpanel_export(anG, "G"), cubpanel_export(anG2, "G2"))
writeLines(sprintf("%-34s = %s", names(P), unlist(P)),
           file.path(OUT, "pending.txt"))

## ---- replication study -----------------------------------------------
if (RUN_MC) {
  tic(sprintf("replication study: R = %d, %d cores", R_MC, NCORES))
  mc <- cubpanel_mc(R = R_MC, ncores = NCORES,
                    cache = file.path(OUT, "mc-cache.rds"))
  writeLines(CUBpanel:::cub_report_mc(mc), file.path(OUT, "montecarlo.txt"))
}

## ---- computing time --------------------------------------------------
tm <- c(sprintf("CUBpanel %s, R %s, %s, %d cores detected",
                packageVersion("CUBpanel"), getRversion(),
                R.version$platform, parallel::detectCores()),
        sprintf("panel A %.0f s | panel B %.0f s | GSS %.0f s + %.0f s | total %.0f s",
                anA$secs, anB$secs, anG2$secs, anG$secs,
                as.numeric(difftime(Sys.time(), T0, units = "secs"))))
writeLines(tm, file.path(OUT, "timing.txt"))
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
tic("done")
