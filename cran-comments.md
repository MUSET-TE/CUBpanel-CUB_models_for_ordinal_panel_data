## Submission

This is a new submission: CUBpanel 0.9.2.

## Test environments

* GitHub Actions, R CMD check --as-cran:
  - Windows (windows-latest): R release and R devel
  - macOS (macos-latest): R release
  - Ubuntu (ubuntu-latest): R release and R devel
* Local: Ubuntu 24.04, R 4.3.3

## R CMD check results

There were no ERRORs or WARNINGs.

## Notes for the reviewers

The example of cubpanel_analyse() takes more than 5 seconds and is
therefore wrapped in \donttest{}. The Shiny interface (cubpanel_app())
requires the suggested package 'shiny' and checks for it with
requireNamespace() before starting.
