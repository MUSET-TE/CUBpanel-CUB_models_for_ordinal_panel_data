% 
% Please edit documentation in R/inference.R
\name{cub_coeftab}
\alias{cub_coeftab}
\title{Coefficient table with clustered standard errors}
\usage{
cub_coeftab(f, V = NULL, A = NULL, truth = NULL)
}
\arguments{
\item{f}{a fitted rung.}

\item{V}{covariance matrix (computed when \code{NULL}).}

\item{A}{marginal effects from \code{\link{cub_ame}}, optional.}

\item{truth}{optional named vector of generating values (simulation).}
}
\value{
A list with the table \code{tab}, the covariance, natural
  variance components and conditioning diagnostics.
}
\description{
Coefficient table with clustered standard errors
}
