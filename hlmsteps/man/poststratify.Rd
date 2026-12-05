% Please edit documentation in R/poststratify.R
\name{poststratify}
\alias{poststratify}
\title{Multilevel regression and poststratification (MRP)}
\usage{
poststratify(fit, cells, unit = NULL, count = "N", conf = 0.95)
}
\arguments{
\item{fit}{a two-level fit from \code{\link{run_model}} (linear, or Bernoulli, binomial or
Poisson by PQL).}

\item{cells}{a data frame: the level-2 unit's ID, the model's level-1 predictors, the
population count, and for units not in the sample the level-2 predictors.}

\item{unit}{the name of the unit ID column in \code{cells} (default: the data's level-2
ID).}

\item{count}{the name of the population count column.}

\item{conf}{confidence level.}
}
\value{
A data frame with one row per unit: \code{unit}, \code{population} (the count), \code{n}
(the sample size), \code{sample_mean} (the outcome's mean in the sample),
\code{estimate}, \code{se}, \code{lower}, \code{upper} and \code{sampled}; with attribute
\code{overall}, the population estimate over all the units.
}
\description{
Estimates for each level-2 unit (a state, a district, a school) of the population mean of
the outcome (or the proportion, or the rate), from a two-level model fitted to a sample
and a table of the population's cells: each row a level-2 unit and a combination of the
level-1 predictors' values, with its population count (Park, Gelman & Bafumi, 2004).
Each cell's prediction is the unit's EB coefficients (fitted value plus random effect)
times the cell's predictor values, through the link's inverse; the unit's estimate is
the count-weighted mean of its cells. Units in the table but not in the sample get their
level-2 model's fitted values, so their level-2 predictors must be in the table too
(uncentered). The level-1 predictors must be uncentered (dummy codes, typically), since
the cells hold their raw values.
}
\details{
The standard errors are approximate (the delta method, with each unit's EB coefficients'
posterior covariance from the residual file, PVC where it has it and PV otherwise, and
the fixed effects' covariance for coefficients that aren't random, taken as
independent); the intervals are formed on the link's scale. HLMSteps' built-in engine
computes the same table.
}
\examples{
x <- function(f) system.file("extdata", f, package = "hlmsteps")
h1 <- read.csv(x("hsb1.csv")); h2 <- read.csv(x("hsb2.csv"))
d <- hlm_data(h1, h2, id2 = "id")
f <- run_model(hlm_model(d, "mathach") |> level1("female") |>
  level2("intercept", "sector", random = TRUE))
# the population: here, each school's students by sex
cells <- aggregate(list(N = h1$mathach), list(id = h1$id, female = h1$female), length)
head(poststratify(f, cells))
}
\references{
Park, D. K., Gelman, A., & Bafumi, J. (2004). Bayesian multilevel estimation with
poststratification: State-level estimates from national polls. Political Analysis,
12(4), 375-385.
}
