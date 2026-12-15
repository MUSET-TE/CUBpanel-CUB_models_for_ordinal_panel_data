% 
% Please edit documentation in R/mc.R
\name{cubpanel_mc}
\alias{cubpanel_mc}
\title{Replication study on simulated panel B}
\usage{
cubpanel_mc(
  R,
  N = 300L,
  Tn = 7L,
  specs = c("RE-LAG", "CRE-LAG"),
  Q = 11L,
  ncores = 1L,
  budget = Inf,
  cache = NULL,
  R_min = 100L,
  fixed_design = TRUE,
  tests = TRUE
)
}
\arguments{
\item{R}{number of replications.}

\item{N, Tn}{panel dimensions.}

\item{specs}{rungs whose estimates are recorded.}

\item{Q}{quadrature order.}

\item{ncores}{cores (forked; Unix only, sequential elsewhere).}

\item{budget}{seconds.}

\item{cache}{optional \code{.rds} file used to resume.}

\item{R_min}{replications below which no table is reported.}

\item{fixed_design}{hold the covariates fixed across replications.}

\item{tests}{compute the likelihood-ratio statistics.}
}
\value{
A long data frame of estimates, or \code{NULL}.
}
\description{
Replication study on simulated panel B
}
