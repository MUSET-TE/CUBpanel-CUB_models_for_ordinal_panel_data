% 
% Please edit documentation in R/inference.R
\name{cub_ame}
\alias{cub_ame}
\title{Two average marginal effects per coefficient}
\usage{
cub_ame(f, V = NULL, Q = f$Q)
}
\arguments{
\item{f}{a fitted rung.}

\item{V}{optional covariance matrix, for delta-method standard errors.}

\item{Q}{quadrature order.}
}
\value{
A data frame with one row per coefficient.
}
\description{
\code{AME} is the average derivative of the quantity named in the
coefficient's own equation, on the (0,1) scale.  \code{AME_ER} is the
average derivative of \eqn{E(R_{it})} on the category scale.  They can
disagree in sign: raising the uncertainty weight pulls the conditional
mean towards \eqn{(m+1)/2}.
}
