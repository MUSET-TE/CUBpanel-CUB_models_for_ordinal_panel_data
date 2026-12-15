%  
% Please edit documentation in R/profile.R
\name{cub_rho_audit}
\alias{cub_rho_audit}
\title{Correlation audit: chi-squared(1) test and profile for rho_12}
\usage{
cub_rho_audit(
  f_free,
  f_diag,
  grid = c(-0.3, 0, 0.3, 0.5, 0.7, 0.9),
  budget = 160
)
}
\arguments{
\item{f_free}{the rung with a free correlation.}

\item{f_diag}{the same rung with a diagonal covariance.}

\item{grid}{values of \eqn{\rho_{12}} at which to profile.}

\item{budget}{seconds; a hard limit on the profile.}
}
\value{
A list with the LR statistic, p-value, estimate, the profile
  table and the 95 per cent set on the grid.
}
\description{
Because the covariance is parameterised through its Cholesky factor,
\eqn{\rho_{12}=0} is an interior point and the restriction is an
ordinary likelihood ratio on one degree of freedom.
}
