# CUBpanel – CUB models for ordinal panel data

Panel CUB models for repeated ordinal ratings with a free shelter effect: a shifted
binomial for evaluation, a discrete uniform for indecision and a point mass at an
analyst-declared category for refuge, each with its own logistic predictor, together
with correlated respondent effects and observation-driven persistence.

## Branches

| Branch | Content |
|---|---|
| `CUBpanel_methodology` | replication archive of the methodological article (R package source, derived GSS data, scripts, saved results, figures) |
| `CUBpanel_R_Shiny_application` | the R package **CUBpanel** and its Shiny interface, as described in the software article |

Start the Shiny application directly from GitHub (needs R and the `shiny` package):

```r
shiny::runGitHub("CUBpanel-CUB_models_for_ordinal_panel_data", "MUSET-TE",
                 ref = "CUBpanel_R_Shiny_application")
```

or install the R package:

```r
remotes::install_github("MUSET-TE/CUBpanel-CUB_models_for_ordinal_panel_data",
                        ref = "CUBpanel_R_Shiny_application")
```

## License

GNU General Public License, version 3 (see `LICENSE`).

## Acknowledgment

This work was supported by a grant of the Ministry of Research, Innovation and
Digitization, CNCS - UEFISCDI, project number PN-IV-P2-2.1-TE-2023-1317, within PNCDI IV.

## How to cite

Please cite the articles (references will be added upon publication) and the
Zenodo record of the version you use.
