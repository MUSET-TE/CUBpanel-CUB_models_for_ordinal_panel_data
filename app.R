## CUBpanel -- Shiny application (entry point of this repository branch).
##
## Run it directly from GitHub, without downloading anything by hand:
##   shiny::runGitHub("CUBpanel-CUB_models_for_ordinal_panel_data", "MUSET-TE",
##                    ref = "CUBpanel_R_Shiny_application")
## or, after installing the package, with CUBpanel::cubpanel_app().
##
## This file installs the CUBpanel package from the folder it is run from
## (the root of this branch) if needed, then starts the application shipped
## in inst/shiny. It is excluded from the package build (.Rbuildignore).

if (!requireNamespace("CUBpanel", quietly = TRUE) ||
    utils::packageVersion("CUBpanel") < "0.9.2") {
  message("Installing the CUBpanel package from this folder ...")
  utils::install.packages(".", repos = NULL, type = "source")
}
shiny::shinyAppDir(system.file("shiny", package = "CUBpanel"))
