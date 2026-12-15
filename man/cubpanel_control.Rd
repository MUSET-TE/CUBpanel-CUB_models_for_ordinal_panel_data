% 
% Please edit documentation in R/analyse.R
\name{cubpanel_control}
\alias{cubpanel_control}
\title{Control parameters for cubpanel_analyse}
\usage{
cubpanel_control(
  Q = 15L,
  Qpred = 31L,
  Qcheck = c(9L, 15L, 21L, 27L),
  Qtol = 0.01,
  gtol = 1e-04,
  fit_budget = 1800,
  nstart_pool = 3L,
  nstart_re = 1L,
  selfcheck = TRUE,
  refit_if_Q_inadequate = TRUE,
  rho_audit = TRUE,
  rho_grid = c(-0.3, 0, 0.3, 0.5, 0.7, 0.9),
  rho_budget = 160,
  profile = TRUE,
  profile_budget = 150,
  profile_grid = FALSE,
  profile_grid_budget = 180,
  profile_grid_n = 7L,
  chibar_B = 5000L,
  oos = TRUE,
  cold_start_audit = TRUE,
  nest_tol = NULL,
  progress = NULL
)
}
\arguments{
\item{Q, Qpred}{quadrature orders for estimation and prediction.}

\item{Qcheck}{orders compared in the quadrature certification.}

\item{Qtol}{tolerance, in log-likelihood units, for the quadrature
verdicts.}

\item{gtol}{tolerance on the per-respondent projected gradient.}

\item{fit_budget}{seconds allowed to each rung of the ladder (a hard
limit; a rung that hits it is reported as TIMEOUT, never as
converged).}

\item{nstart_pool, nstart_re}{starts for the pooled and random-effects
rungs.}

\item{selfcheck}{run \code{\link{cub_self_checks}} first.}

\item{refit_if_Q_inadequate}{refit the selected rung at the highest
order when the quadrature drift exceeds \code{Qtol}.}

\item{rho_audit, rho_grid, rho_budget}{correlation audit and its budget
(seconds, a hard limit).}

\item{profile, profile_budget}{profile interval for sigma^2_1.}

\item{profile_grid, profile_grid_budget, profile_grid_n}{profile grid.}

\item{chibar_B}{draws for the chi-bar-squared reference.}

\item{oos}{out-of-sample block (needs at least three waves for every
respondent).}

\item{cold_start_audit}{refit the richest rung from cold starts.}

\item{nest_tol}{nesting-audit tolerance (derived from the quadrature
error when \code{NULL}).}

\item{progress}{optional function \code{(fraction, message)}.}
}
\value{
A list of control values.
}
\description{
Control parameters for cubpanel_analyse
}
