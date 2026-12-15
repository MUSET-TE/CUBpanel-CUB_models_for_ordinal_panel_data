## reproduce_all.R -- reproduces every number, table and figure of the article.
## Run from this folder:  source("reproduce_all.R")
## Steps 1 and 3 are long; set the flags to FALSE to reuse the shipped results.

RUN_BUILD_DATA  <- FALSE   # 1. rebuild data/gss_eqwlth_panel.csv from GSS (needs internet, ~10 min)
RUN_GSS         <- TRUE    # 2. GSS analysis (~75 min on 3 cores)
RUN_MONTECARLO  <- TRUE    # 3. Monte Carlo study (~134 min on 3 cores)

if (!requireNamespace("CUBpanel", quietly = TRUE))
  install.packages("pkg/CUBpanel_0.9.2.tar.gz", repos = NULL, type = "source")

if (RUN_BUILD_DATA) source("R/01_build_gss_panel.R")
stopifnot(file.exists("data/gss_eqwlth_panel.csv"))
if (RUN_GSS)        source("R/02_gss_analysis.R")       # Tables 5-7, Section 7
if (RUN_MONTECARLO) source("R/03_montecarlo.R")         # Monte Carlo fits
source("R/04_tables_mc.R")                              # Table 4
source("R/05_figures.R")                                # Figures 1-4
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
cat("Done. Results in results/, figures in figures/.\n")
