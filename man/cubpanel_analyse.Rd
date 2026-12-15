% 
% Please edit documentation in R/analyse.R
\name{cubpanel_analyse}
\alias{cubpanel_analyse}
\title{Fit the specification ladder and every report block}
\usage{
cubpanel_analyse(D, control = cubpanel_control(), truth = NULL, re_true = NULL)
}
\arguments{
\item{D}{an object returned by \code{\link{cub_prepare}}.}

\item{control}{a list from \code{\link{cubpanel_control}}.}

\item{truth, re_true}{generating values and realised respondent effects
(simulation studies only).}
}
\value{
An object of class \code{"cubpanel_analysis"}.
}
\description{
Fits the shifted-binomial boundary, the pooled mixture, the dynamic,
random-effects and correlated-random-effects rungs and a
diagonal-covariance variant, then computes the dispersion diagnostic,
self-checks, nested chains, correlation audit, clustered coefficient
tables with two marginal effects, a profile interval, the test battery,
quadrature certification, empirical Bayes summaries, out-of-sample
scores, the memory profile and the collapse audit.
}
\details{
All printing lives in \code{\link{cubpanel_report}} and all plotting in
\code{\link{cub_draw}}, so every interface produces identical numbers.
}
\examples{
\donttest{
d <- cub_sim_panelB(N = 80, Tn = 4)
D <- cub_prepare(d, feeling = CUB_SIM_FORMULAS$feeling,
                 uncertainty = CUB_SIM_FORMULAS$uncertainty,
                 shelter = CUB_SIM_FORMULAS$shelter, shelter_cat = 4)
an <- cubpanel_analyse(D, cubpanel_control(Q = 9, Qpred = 15,
                       rho_audit = FALSE, profile = FALSE,
                       cold_start_audit = FALSE, chibar_B = 500))
an
}
}
