%  
% Please edit documentation in R/inference.R
\name{cub_vcov}
\alias{cub_vcov}
\title{Covariance matrix of the estimates}
\usage{
cub_vcov(f, cluster = TRUE, rel = 1e-04)
}
\arguments{
\item{f}{a fitted rung (\code{\link{cub_fit}}), unrestricted.}

\item{cluster}{use the respondent-clustered sandwich.}

\item{rel}{relative step of the central differences.}
}
\value{
A matrix with attributes \code{kappa} (condition number of the
  information), \code{pd} and \code{score_sum}.
}
\description{
Inverse observed information, optionally sandwiched with the
respondent-clustered outer product of scores (the default).
}
