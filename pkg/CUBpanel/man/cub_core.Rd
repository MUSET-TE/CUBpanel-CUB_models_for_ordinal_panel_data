%  
% Please edit documentation in R/likelihood.R
\name{cub_core}
\alias{cub_core}
\title{Likelihood closure for one specification rung}
\usage{
cub_core(D, spec, rho_free = TRUE)
}
\arguments{
\item{D}{an object returned by \code{\link{cub_prepare}}.}

\item{spec}{one of \code{"SB"}, \code{"0"}, \code{"LAG"}, \code{"RE"},
\code{"RE-LAG"}, \code{"CRE-LAG"}.}

\item{rho_free}{estimate the correlation of the two respondent effects
(\code{FALSE} gives a diagonal covariance).}
}
\value{
A list with the closure \code{ev(th, Q, grad, scores, post,
  pred, quant)}, a looped reference implementation \code{ev_ref},
  parameter names and index vectors.
}
\description{
Builds the design of one rung and returns a closure \code{ev} that
evaluates the marginal log-likelihood, its analytic gradient, the
respondent score contributions, posterior quantities and predicted
category probabilities on a fixed Gauss-Hermite product grid.
}
