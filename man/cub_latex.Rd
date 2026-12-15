%  
% Please edit documentation in R/report.R
\name{cub_latex}
\alias{cub_latex}
\alias{cub_latex_ladder}
\alias{cub_latex_coef}
\alias{cub_latex_tests}
\title{LaTeX table bodies}
\usage{
cub_latex_ladder(an)

cub_latex_coef(an, which = NULL)

cub_latex_tests(an)
}
\arguments{
\item{an}{an object returned by \code{\link{cubpanel_analyse}}.}

\item{which}{rung for the coefficient table.}
}
\value{
Character vectors of LaTeX rows.
}
\description{
LaTeX table bodies
}
