% 
% Please edit documentation in R/data.R
\name{cub_prepare}
\alias{cub_prepare}
\title{Prepare a panel of ordinal ratings for estimation}
\usage{
cub_prepare(
  data,
  id = "Respondent",
  time = "Period",
  response = "Response",
  m = NULL,
  feeling = ~1,
  uncertainty = ~1,
  shelter = ~1,
  shelter_cat = NULL,
  cre = c("wooldridge", "mundlak"),
  random = c("both", "feeling"),
  drop_gaps = TRUE
)
}
\arguments{
\item{data}{a data frame in long format, one row per respondent-wave.}

\item{id, time, response}{names of the respondent, wave and rating columns.}

\item{m}{number of scale categories.  Resolved from \code{max(response)}
when \code{NULL}, with a warning naming the resolved value and the
observed support, because the two can differ.}

\item{feeling, uncertainty, shelter}{one-sided formulas for the three
logistic predictors.  \code{~ 1} gives an intercept-only equation.}

\item{shelter_cat}{the refuge category, declared by the analyst.  There
is no default: choosing it by maximising the likelihood over the
\code{m} candidates leaves no admissible reference distribution for
the tests that follow.}

\item{cre}{construction of the correlated-random-effects block:
\code{"wooldridge"} (Mundlak means plus the initial rating) or
\code{"mundlak"} (means of the lagged features).}

\item{random}{respondent effects in \code{"both"} the feeling and the
uncertainty equations (correlated, bivariate quadrature) or in the
\code{"feeling"} equation only (univariate quadrature).  With one or
two estimation rows per respondent the uncertainty effect is often not
identified; see the frontier flags of \code{\link{cubpanel_analyse}}.}

\item{drop_gaps}{drop rows whose previous observation is not from the
immediately preceding wave.}
}
\value{
An object of class \code{"cub_data"}: a list holding the
  response, design matrices, panel bookkeeping and descriptive tables.
}
\description{
Sorts by respondent and wave, applies listwise deletion, reserves each
respondent's first observation as the initial condition, builds the two
lagged features from the previously OBSERVED rating, centres them and
stores the centring constants, and assembles the three design matrices
and the correlated-random-effects block.
}
\examples{
d <- cub_sim_panelB(N = 60, Tn = 4)
D <- cub_prepare(d, shelter_cat = 4)
D
}
