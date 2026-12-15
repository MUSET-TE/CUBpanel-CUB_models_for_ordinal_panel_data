# CUBpanel: methodology and replication archive (branch `CUBpanel_methodology`)

This branch contains the replication archive of the methodological article
submitted to the *Journal of Business & Economic Statistics*. The R/Shiny
application described in the software article is on the branch
`CUBpanel_R_Shiny_application`.

Install the package from this branch:

```r
remotes::install_github("MUSET-TE/CUBpanel-CUB_models_for_ordinal_panel_data",
                        ref = "CUBpanel_methodology", subdir = "pkg/CUBpanel")
```

or from the source archive shipped here:
`install.packages("pkg/CUBpanel_0.9.2.tar.gz", repos = NULL, type = "source")`.

**Evaluation, Indecision or Refuge? A Dynamic Panel Mixture Model for Ordinal Survey Ratings**

This archive reproduces every number, table and figure of the article and its Supplementary
Material.

## Contents

| Path | Content |
|---|---|
| `pkg/CUBpanel/`, `pkg/CUBpanel_0.9.2.tar.gz` | source of the R package **CUBpanel** (version 0.9.2, GPL-3), as folder and as source archive |
| `data/gss_eqwlth_panel.csv` | derived GSS panel used in Section 7 (10,114 rows, 4,465 respondents) |
| `R/01_build_gss_panel.R` | rebuilds the data file from the GSS panels 2006-2014 via **gssr** |
| `R/02_gss_analysis.R` | GSS case study: specification ladder, estimates, tests, response budget |
| `R/03_montecarlo.R` | Monte Carlo study of Section 6 (designs 1-3, 100 replications each) |
| `R/04_tables_mc.R` | Table 4 from the saved Monte Carlo reports |
| `R/05_figures.R` | Figures 1-4 from the GSS report |
| `R/utils_parse.R` | functions that read estimates and tests from a CUBpanel report |
| `app/app.R` | Shiny interface of CUBpanel (`shiny::runApp("app")`); every number comes from `cubpanel_analyse()` |
| `reproduce_all.R` | runs all steps in order |
| `results/` | outputs of the runs reported in the article (see below) |

## Data

The General Social Survey panel data are public and distributed by NORC at the University of
Chicago (https://gss.norc.org/). The panels 2006-2010, 2008-2012 and 2010-2014 were obtained
through the R package **gssr**, installed from https://kjhealy.r-universe.dev. The outcome is
`Y = 8 - EQWLTH`, so that 7 is the strongest support for government reduction of income
differences. `R/01_build_gss_panel.R` documents every recoding and stops if a coding is
implausible. MD5 of the shipped file: `bf9c3a14244b8701483f0f484c2ad7d2`.

Variables: `Respondent`, `Panel`, `Period` (wave 1-3), `Year`, `Y`, `LogIncome` (log REALINC,
constant 1986 dollars), `Unemployed`, `Educ` (degree 0-4), `LowEduc` (high school or less),
`Female`, `Black`, `OtherR`, `Cohort` (decades from 1950), `Phone` (telephone interview),
`P08`, `P10` (panel indicators), `Yr2010`, `Yr2012`, `Yr2014` (wave-year indicators).

## How to reproduce

1. Install R (the article used R 4.0.3 on Windows 10). CUBpanel itself needs only base R;
   `shiny` is needed for the graphical interface, and step 1 also needs `dplyr`, `haven`, `gssr`.
2. Open R in this folder and run `source("reproduce_all.R")`. CUBpanel is installed from
   `pkg/CUBpanel_0.9.2.tar.gz` if needed.

| Step | Output | Time (3 cores, laptop) |
|---|---|---|
| GSS analysis | `results/gss_report.txt`, `results/gss_analysis.rds` | about 72 minutes |
| Monte Carlo | `results/mc/*.rds` (300 replications, each with its full report) | about 134 minutes (30-150 s per replication, three in parallel) |
| Table 4 | `results/table4_estimates.csv`, `results/table4_tests.csv` | seconds |
| Figures | `figures/fig1_data.pdf` ... `fig4_memory.pdf` | seconds |

The Monte Carlo script saves each replication as soon as it is finished and skips finished
replications when restarted. Seeds are fixed per replication, so results do not depend on the
number of cores.

## Mapping to the article

| Article | Source |
|---|---|
| Section 7, Tables 5-7, Supplementary Tables S.1-S.3 | `results/gss_report.txt` |
| Figures 1-4 | `R/05_figures.R` |
| Table 4, Section 6 | `R/04_tables_mc.R` |

Printed labels of CUBpanel map to the notation of the article as follows: `xi:`, `ups:`,
`del:` = coefficients of the feeling, uncertainty and shelter equations; `rho_f`, `rho_u`,
`rho_12` = lambda_phi, lambda_upsilon, rho; `lag_f`, `lag_u` = lagged features; `y1_f`, `y1_u` =
initial-answer features.

## Interactive use

The analyses can also be run through the Shiny interface: `shiny::runApp("app")`, then
*Upload a file* with `data/gss_eqwlth_panel.csv`, roles Respondent / Period / Y, m = 7, c = 4,
and the equations listed in `R/02_gss_analysis.R`. The interface and the scripts call the same
functions and produce identical reports.

## Shipped results

`results/gss_report_CUBpanel_0.9.2.txt` is the report of the GSS run reported in the article.
`results/mc_designs12_replications.csv` contains the estimates and test p-values of designs 1-2
extracted from the saved reports.

## License

The code is distributed under the GNU General Public License, version 3
(see `LICENSE`). The GSS data remain subject to the terms of NORC at the
University of Chicago.

## Acknowledgment

This work was supported by a grant of the Ministry of Research, Innovation and
Digitization, CNCS - UEFISCDI, project number PN-IV-P2-2.1-TE-2023-1317, within
PNCDI IV.

## How to cite

Mare, C., & Stanca, L. Evaluation, indecision or refuge? A dynamic panel mixture
model for ordinal survey ratings. Manuscript submitted for publication.
Please also cite this archive through its Zenodo DOI (see `CITATION.cff`).
