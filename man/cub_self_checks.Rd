%  
% Please edit documentation in R/checks.R
\name{cub_self_checks}
\alias{cub_self_checks}
\title{Self-checks of the implementation on the data at hand}
\usage{
cub_self_checks(
  D,
  spec = NULL,
  Q = 15L,
  Qtol = 0.01,
  Qcheck = c(9L, 15L, 21L, 31L),
  nref = 60L
)
}
\arguments{
\item{D}{an object returned by \code{\link{cub_prepare}}.}

\item{spec}{rung on which to check (the richest dynamic rung when NULL).}

\item{Q}{estimation quadrature order.}

\item{Qtol}{tolerance, in log-likelihood units, for the C7 verdict.}

\item{Qcheck}{orders compared in C7.}

\item{nref}{respondents used by the looped reference C5.}
}
\value{
A list with the table of checks and the C7 quadrature table.
}
\description{
Each check compares two computations of the same quantity that agree
only if the implementation is correct: quadrature moments, row sums of
the predicted probabilities, the Sigma -> 0 limit, the analytic
gradient against central differences, the vectorised likelihood
against a looped reference (on a subset of respondents), score
additivity, node covariance, and quadrature accuracy against a
deterministic 301 x 301 product rule.
}
