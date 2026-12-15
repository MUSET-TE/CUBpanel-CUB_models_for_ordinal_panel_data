# CUBpanel: a Shiny application for ordinal panel data

**Branch `CUBpanel_R_Shiny_application`** — the CUBpanel Shiny application and the R
package behind it. The methodology article and its replication archive are on the
branch `CUBpanel_methodology`.

CUBpanel fits panel CUB models with a shelter component to repeated ordinal ratings
(for example, Likert-type survey answers collected over several waves). Each answer is
modelled as a mixture of a graded evaluation (shifted binomial), indecision (discrete
uniform) and retreat to a refuge category (point mass), each with its own covariates,
together with respondent effects and persistence of the previous answer.

A step-by-step user's guide is in [`docs/CUBpanel_user_guide.pdf`](docs/CUBpanel_user_guide.pdf).

## Run the application

The application needs only R (>= 4.0.0) and the `shiny` package. One line starts it
directly from GitHub; the first time, it also installs the CUBpanel package:

```r
install.packages("shiny")
shiny::runGitHub("CUBpanel-CUB_models_for_ordinal_panel_data", "MUSET-TE",
                 ref = "CUBpanel_R_Shiny_application")
```

In the application: upload a long-format file (.csv, .txt, .rds; .xlsx with the
optional `readxl` package), assign the respondent, wave and response columns, declare
the number of categories and the shelter category, choose the covariates of the three
equations, and run. The application fits the full ladder of specifications and
exports the report, an R script that reproduces it, and the figures. It contains no
statistics of its own: every number comes from the package functions, so the
application and the command line give identical results.

## The R package

```r
# install.packages("remotes")
remotes::install_github("MUSET-TE/CUBpanel-CUB_models_for_ordinal_panel_data",
                        ref = "CUBpanel_R_Shiny_application")
library(CUBpanel)
cubpanel_app()            # the same application, from the installed package

## command-line use, GSS example shipped with the package
d <- read.csv(system.file("extdata", "gss_eqwlth_panel.csv", package = "CUBpanel"))
D <- cub_prepare(d, id = "Respondent", time = "Period", response = "Y",
                 m = 7, shelter_cat = 4,
                 feeling     = ~ LogIncome + Unemployed + Educ + Cohort + Female + Black +
                                 OtherR + P08 + P10 + Yr2010 + Yr2012 + Yr2014,
                 uncertainty = ~ LowEduc + Cohort + Female,
                 shelter     = ~ Phone + LowEduc)
an <- cubpanel_analyse(D)
summary(an)
plot(an, "ladder")
```

The package depends only on base R (`stats`, `graphics`, `grDevices`, `utils`,
`parallel`) and is prepared for submission to CRAN (`R CMD check --as-cran` passes).
The file `inst/extdata/gss_panel.csv` (outcome POLVIEWS) is a second example.

## Replication of the software article

* `inst/replication/replication.R` (also installed with the package:
  `system.file("replication", "replication.R", package = "CUBpanel")`): simulated
  panels and the GSS application.
* `replication/monte_carlo.R`: the repeated-sampling study (Section 4.2, Table 9).
* `replication/compare_with_CUB.R`: the comparison with the CRAN package **CUB** (Section 3.2,
  Table 4); needs the packages `CUB` and `Formula`.

## Repository layout

| Path | Content |
|---|---|
| `app.R` | entry point used by `shiny::runGitHub()` |
| `inst/shiny/app.R` | the application itself |
| `R/`, `man/`, `tests/`, `DESCRIPTION`, `NAMESPACE` | the R package |
| `inst/extdata/` | example data |
| `inst/replication/`, `replication/` | replication scripts |
| `docs/CUBpanel_user_guide.pdf` | step-by-step user's guide for the application |

## How to cite

The version described in the software article is archived at
https://doi.org/10.5281/zenodo.25259047 (see also `CITATION.cff`).

## License

GNU General Public License, version 3 (see `LICENSE`).

## Acknowledgment

This work was supported by a grant of the Ministry of Research, Innovation and
Digitization, CNCS - UEFISCDI, project number PN-IV-P2-2.1-TE-2023-1317, within PNCDI IV.
