% Please edit documentation in R/prior_check.R
\name{prior_check}
\alias{prior_check}
\title{Prior predictive checks}
\usage{
prior_check(
  spec,
  priors = bayes_priors(sigma = c(1, 1), tau = "huangwand"),
  ndraws = 200,
  seed = 1
)
}
\arguments{
\item{spec}{a two-level specification from \code{\link{hlm_model}} (linear or Bernoulli
outcome).}

\item{priors}{priors from \code{\link{bayes_priors}}.}

\item{ndraws}{number of simulated data sets.}

\item{seed}{the random number seed.}
}
\value{
An object of class \code{hlm_priorcheck}: \code{table} (per statistic: the observed
value, the simulated data sets' median and 2.5\% and 97.5\% quantiles, and the share at or
above the observed value) and \code{replicated} (the simulated statistics).
}
\description{
Simulates data sets from the priors of a Bayesian fit (\code{\link{bayesian}},
\code{\link{bayes_priors}}) on the model's units and predictors, before any data are
used, and compares their statistics with the data's. A prior that makes the observed
data look extreme, or that mostly generates impossible data, is a poor description of
what is known before seeing the data (Gabry et al., 2019). The priors must be proper: the
flat priors on \eqn{\sigma} and on a single random effect's SD can't be simulated from,
so choose an inverse-gamma prior on \eqn{\sigma^2} (\code{sigma = c(shape, rate)}) and a
Huang-Wand (\code{tau = "huangwand"}, half-Cauchy for one random effect) or
inverse-Wishart prior on \eqn{T}.
}
\details{
The draws for each data set, after \code{set.seed(seed)}: the fixed effects, \eqn{\sigma^2},
the level-2 covariance matrix (Huang-Wand: the auxiliary scales, then an inverse-Wishart
draw), the random effects unit by unit, then the level-1 residuals (linear models) or
uniforms (Bernoulli models) record by record in unit order. HLMSteps' built-in engine
draws the same numbers.
}
\examples{
x <- function(f) system.file("extdata", f, package = "hlmsteps")
d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
s <- hlm_model(d, "mathach") |> level1("ses", center = "group") |>
  level2("intercept", "sector", random = TRUE)
# the default N(0, 1000^2) prior on the fixed effects makes math scores in the thousands
prior_check(s, ndraws = 50)
prior_check(s, bayes_priors(gamma_sd = 10, sigma = c(2, 50), tau = "huangwand"), ndraws = 50)
}
\references{
Gabry, J., Simpson, D., Vehtari, A., Betancourt, M., & Gelman, A. (2019). Visualization in
Bayesian workflow. Journal of the Royal Statistical Society: Series A, 182(2), 389-402.
}
