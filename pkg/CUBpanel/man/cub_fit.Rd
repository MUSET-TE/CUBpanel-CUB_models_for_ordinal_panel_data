%  
% Please edit documentation in R/fit.R
\name{cub_fit}
\alias{cub_fit}
\title{Fit one specification by maximum marginal likelihood}
\usage{
cub_fit(
  D,
  spec,
  rho_free = TRUE,
  Q = 15L,
  nstart = 1L,
  start = NULL,
  tmap = NULL,
  label = NULL,
  seed = 11L,
  gtol = 1e-04,
  maxit = 600L,
  deadline = NULL
)
}
\arguments{
\item{D}{an object returned by \code{\link{cub_prepare}}.}

\item{spec}{specification rung, see \code{\link{cub_core}}.}

\item{rho_free}{estimate the correlation of the respondent effects.}

\item{Q}{Gauss-Hermite nodes per dimension.}

\item{nstart}{number of starts (the first is the supplied or EM start,
the rest are random perturbations of it).}

\item{start}{optional starting vector on the full parameter scale.}

\item{tmap}{optional restriction map (internal).}

\item{label}{label used in reports.}

\item{seed}{seed for the random starts; the caller's RNG state is
restored on exit.}

\item{gtol}{tolerance on the per-respondent projected gradient.}

\item{maxit}{maximum L-BFGS-B iterations per run.}

\item{deadline}{optional \code{POSIXct}; when it passes, the optimiser
stops at the best point reached and the fit is flagged
\code{timed_out}.  A timed-out fit is never certified.}
}
\value{
An object of class \code{"cub_fit"}.
}
\description{
Maximises the marginal log-likelihood with L-BFGS-B on box constraints,
from EM starting values or a supplied start.  The objective handed to
the optimiser is the negative log-likelihood PER RESPONDENT, so that the
convergence tolerances mean the same thing at every sample size, and
the likelihood and gradient are computed once per point.  Convergence
is certified by the projected gradient, again per respondent.
}
