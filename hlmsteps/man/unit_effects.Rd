% Please edit documentation in R/unit_effects.R
\name{unit_effects}
\alias{unit_effects}
\title{Unit-specific effects: estimates, uncertainty and rankings}
\usage{
unit_effects(
  fit,
  coef = "intercept",
  scale = c("coefficient", "random effect"),
  threshold = NULL,
  conf = 0.95
)
}
\arguments{
\item{fit}{a two-level fit from \code{\link{run_model}}.}

\item{coef}{the random coefficient: \code{"intercept"} or a level-1 predictor.}

\item{scale}{\code{"coefficient"}: each unit's coefficient, its fitted value from the
level-2 model plus its random effect; \code{"random effect"}: the random effect alone,
the unit compared with units that have the same level-2 predictors (risk-adjusted, or
value-added).}

\item{threshold}{the value to exceed (default: the mean of the EB estimates).}

\item{conf}{the confidence level of the intervals.}
}
\value{
A data frame with one row per unit, in decreasing order of the EB estimate, with
attributes \code{threshold} and \code{spread} (the SDs of the OLS, EB and constrained
Bayes estimates).
}
\description{
Each level-2 unit's empirical Bayes estimate of a random coefficient with its posterior
SD (the square root of the residual file's PVC for the coefficient, PV for the random effect, or PV where the file has no PVC, as under ML) and interval; the posterior expected rank
(Laird & Louis, 1989; 1 is the highest), so that a unit whose estimate is high but
uncertain does not rank as if it were sure; the percentile of that rank; the probability
that the unit's true value exceeds a threshold; and the constrained Bayes estimate (Louis,
1984), which stretches the random effects about their mean so that their spread matches
the estimated spread of the true effects, since EB estimates are shrunk too far for
ranking or for a histogram of the units. The unit's own OLS estimate is given beside them
(Gelman's "secret weapon": the units fitted one by one, before pooling).
}
\details{
The ranks and probabilities treat the units' posteriors as independent normals, as Laird
and Louis do.
}
\examples{
x <- function(f) system.file("extdata", f, package = "hlmsteps")
d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
f <- run_model(hlm_model(d, "mathach") |> level1("ses", center = "group") |>
  level2("intercept", c("sector", "meanses"), random = TRUE))
head(unit_effects(f, scale = "random effect"))
}
\references{
Laird, N. M., & Louis, T. A. (1989). Empirical Bayes ranking methods. Journal of
Educational Statistics, 14(1), 29-46.

Louis, T. A. (1984). Estimating a population of parameter values using Bayes and
empirical Bayes methods. Journal of the American Statistical Association, 79(386),
393-398.
}
