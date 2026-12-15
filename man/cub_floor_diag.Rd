% 
% Please edit documentation in R/data.R
\name{cub_floor_diag}
\alias{cub_floor_diag}
\title{Pre-fit dispersion diagnostic}
\usage{
cub_floor_diag(D)
}
\arguments{
\item{D}{an object returned by \code{\link{cub_prepare}}.}
}
\value{
A named numeric vector with the mean floor, the residual
  variance, their ratio \code{R} and companion quantities.
}
\description{
Both components that distinguish the mixture from its shifted-binomial
kernel can only add dispersion at a fixed conditional mean, so the
kernel variance \eqn{(\mu-1)(m-\mu)/(m-1)} is a floor on what the family
can represent.  The function compares the conditional residual variance
with that floor at the cost of one weighted least-squares solve.
\code{R < 1} predicts that no member of the family with positive mixing
weights can be optimal.
}
