# CUBpanel: an R package and Shiny application for ordinal panel data (branch `CUBpanel_R_Shiny_application`)

Panel CUB models with a shelter component for repeated ordinal ratings. This branch
contains the R package **CUBpanel** (version 0.9.2) described in the software article.
The methodology article and its replication archive are on the branch
`CUBpanel_methodology`.

## Installation

```r
# install.packages("remotes")
remotes::install_github("MUSET-TE/CUBpanel-CUB_models_for_ordinal_panel_data",
                        ref = "CUBpanel_R_Shiny_application")
```

Suggested packages: `shiny` (graphical interface), `readxl` (.xlsx upload), `testthat`.

## Example

```r
library(CUBpanel)

## GSS case study of the article (outcome Y = 8 - EQWLTH, shelter at the midpoint)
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
cubpanel_app()          # graphical interface
```

## Replication

* `inst/replication/replication.R` (installed with the package, see
  `system.file("replication", "replication.R", package = "CUBpanel")`): simulated panels
  and the GSS application of the software article.
* `replication/monte_carlo.R`: the repeated-sampling study (Section 4.2, Table 9).

The file `inst/extdata/gss_panel.csv` (outcome POLVIEWS) is kept as an additional example.

## License

GNU General Public License, version 3 (see `LICENSE`).

## Acknowledgment

This work was supported by a grant of the Ministry of Research, Innovation and
Digitization, CNCS - UEFISCDI, project number PN-IV-P2-2.1-TE-2023-1317, within PNCDI IV.
