% Please edit documentation in R/predict_profile.R
\name{predict_profile}
\alias{predict_profile}
\title{Predicted values for profiles of predictor values}
\usage{
predict_profile(fit, at = list(), at2 = NULL, conf = 0.95, robust = FALSE)
}
\arguments{
\item{fit}{a two- or three-level fit from \code{\link{run_model}} with a normal,
Bernoulli, binomial or Poisson outcome.}

\item{at, at2}{named lists or vectors of predictor values (names in any case);
\code{at2} optional.}

\item{conf}{the confidence level.}

\item{robust}{use the robust covariance matrix of the fixed effects.}
}
\value{
An object of class \code{hlm_prediction}.
}
\description{
The linear predictor \eqn{\eta} of the fixed effects for given predictor values, with
its standard error and interval, on the outcome's scale too (a probability for
Bernoulli and binomial outcomes, a rate for Poisson outcomes), for one profile or two,
and the difference between two profiles (with the odds ratio or rate ratio). These are
unit-specific predictions: the random effects at zero, a typical unit. The
population-average model's predictions are given too where the fit has one. Only
\eqn{\eta} combines additively: a profile's probability or rate comes from its whole
\eqn{\eta}, not from transformed coefficients added up.
}
\details{
Values are on the scale the model uses: a centered predictor's value is its distance
from its centering mean (0 at the mean); a predictor not given is 0. Intervals use the
normal approximation.
}
\examples{
x <- function(f) system.file("extdata", f, package = "hlmsteps")
d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
f <- run_model(hlm_model(d, "mathach") |> level1("ses") |>
  level2("intercept", "sector", random = TRUE))
predict_profile(f, list(ses = 1, sector = 1), list(ses = 1, sector = 0))
}
