% 
% Please edit documentation in R/simulate.R
\name{cub_sim_panelB}
\alias{cub_sim_panelB}
\alias{cub_sim_panelA}
\title{Simulated panels}
\usage{
cub_sim_panelB(
  N = 300L,
  Tn = 7L,
  m = 7L,
  cs = 4L,
  seed = 20240701L,
  seed_cov = 20240101L,
  truth = CUB_TRUTH_B
)

cub_sim_panelA(
  N = 50L,
  Tn = 4L,
  m = 7L,
  cs = 7L,
  seed_cov = 20240108L,
  nstart_pool = 3L,
  target_R = 0.55
)
}
\arguments{
\item{N, Tn}{respondents and waves.}

\item{m}{scale categories.}

\item{cs}{shelter category.}

\item{seed, seed_cov}{seeds for the responses and for the covariates;
the caller's RNG state is restored.}

\item{truth}{generating values (panel B).}

\item{nstart_pool, target_R}{calibration controls (panel A).}
}
\value{
A long data frame with attributes \code{shelter_cat},
  \code{panel}, \code{formulas} and, for panel B, \code{truth} and the
  realised respondent effects \code{re}.
}
\description{
Panel B: all three components carry weight, the shelter sits at the
scale midpoint, the respondent effects are correlated and both lag
coefficients are non-zero.  Panel A: a conditionally under-dispersed
panel on which the mixture collapses onto the shifted binomial; the
calibration verifies the collapse rather than assuming it.
}
\examples{
d <- cub_sim_panelB(N = 50, Tn = 4)
head(d)
}
