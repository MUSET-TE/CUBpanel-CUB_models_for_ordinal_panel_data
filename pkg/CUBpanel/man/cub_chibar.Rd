% 
% Please edit documentation in R/inference.R
\name{cub_chibar}
\alias{cub_chibar}
\title{Chi-bar-squared p-value for H0: Sigma = 0}
\usage{
cub_chibar(V12, lr, B = 5000L, seed = 5L, ngrid = 721L)
}
\arguments{
\item{V12}{covariance of the three natural variance components.}

\item{lr}{observed likelihood-ratio statistic.}

\item{B}{number of simulation draws.}

\item{seed}{seed; the caller's RNG state is restored.}

\item{ngrid}{angular resolution of the projection.}
}
\value{
A named vector with the p-value, the mean of the simulated
  statistic and \code{B}.
}
\description{
The reference law is obtained by exact projection of draws from the
estimated sampling distribution of \eqn{(\sigma^2_1,\sigma^2_2,\sigma_{12})}
onto the cone of positive semi-definite 2 x 2 matrices, in the metric
of the estimated information.
}
