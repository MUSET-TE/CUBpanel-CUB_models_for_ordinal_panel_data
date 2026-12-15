%  
% Please edit documentation in R/profile.R
\name{cub_profile_s1}
\alias{cub_profile_s1}
\title{Profile interval for sigma^2_1}
\usage{
cub_profile_s1(f, lev = 0.95, nexp = 6L, maxit = 7L, budget = 150)
}
\arguments{
\item{f}{a fitted random-effects rung (\code{\link{cub_fit}}).}

\item{lev}{confidence level.}

\item{nexp, maxit}{bracketing expansions and bisection steps per side.}

\item{budget}{seconds; a hard limit on the whole profile.}
}
\value{
A list with the estimate and limits; a limit that could not be
  bracketed within the budget is flagged and reported as an inequality.
}
\description{
Profile interval for sigma^2_1
}
