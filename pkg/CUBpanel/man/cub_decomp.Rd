%  
% Please edit documentation in R/data.R
\name{cub_decomp}
\alias{cub_decomp}
\title{Additive between-within variance decomposition}
\usage{
cub_decomp(y, gi)
}
\arguments{
\item{y}{numeric response.}

\item{gi}{respondent identifier.}
}
\value{
A named numeric vector: total, between and within variance
  (summing exactly), the two mean squares, moment estimates of the
  variance components, a descriptive intraclass correlation and the
  between and within shares.
}
\description{
Additive between-within variance decomposition
}
