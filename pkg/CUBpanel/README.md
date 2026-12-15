# CUBpanel

Panel CUB models with a shelter component for repeated ordinal ratings.

```r
install.packages("CUBpanel_0.9.2.tar.gz", repos = NULL, type = "source")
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

The replication archive of the article (scripts for the GSS case study, the Monte Carlo
study and the figures) is distributed separately with the article. The file
`inst/extdata/gss_panel.csv` (outcome POLVIEWS) is kept as an additional example.
