% 
% Please edit documentation in R/utils.R
\name{cub_gh1}
\alias{cub_gh1}
\alias{cub_gh2}
\title{Gauss-Hermite quadrature rules}
\usage{
cub_gh1(Q)

cub_gh2(Q)
}
\arguments{
\item{Q}{number of nodes per dimension.}
}
\value{
\code{cub_gh1}: a list with nodes \code{z} and weights \code{w}
  summing to one.  \code{cub_gh2}: a list with \code{z1}, \code{z2},
  \code{w}, \code{lw} (log weights) and \code{Q}.
}
\description{
\code{cub_gh1} builds the \code{Q}-point rule for a standard normal
weight by the Golub-Welsch construction (eigen-decomposition of the
Jacobi matrix of the Hermite recursion; no tabulated values).
\code{cub_gh2} returns the \code{Q x Q} product rule for two independent
standard normals, cached by order.
}
\examples{
g <- cub_gh1(9)
sum(g$w * g$z^2)   # 1
}
