% Please edit documentation in R/simulate.R
\name{simulate_model}
\alias{simulate_model}
\title{Fake-data simulation: recovery of known values and simulation-based power}
\usage{
simulate_model(
  fit,
  nsim = 100,
  gamma = NULL,
  tau = NULL,
  sigma2 = NULL,
  alpha = 0.05,
  seed = 1
)
}
\arguments{
\item{fit}{a two-level linear model, or a Bernoulli model fitted by PQL, from
\code{\link{run_model}}.}

\item{nsim}{number of simulated data sets.}

\item{gamma}{values of the fixed effects: all of them in order, or some of them named as
in \code{names(coef(fit))} (e.g. \code{c("01" = 0.2)}); the rest are the fit's estimates.}

\item{tau}{the level-2 covariance matrix \eqn{T}, or its variances alone (the fit's
correlations kept); default the fit's.}

\item{sigma2}{the level-1 variance (linear models); default the fit's.}

\item{alpha}{the significance level of the tests and 1 - the confidence level of the
intervals.}

\item{seed}{the random number seed.}
}
\value{
an object of class \code{hlm_simulation}: \code{fixed} (per fixed effect: the true
value, the mean estimate, bias, SD of the estimates, mean SE, coverage and power),
\code{variance} (per variance component: the true value, the mean and median estimate),
\code{estimates} (one row per replicate), \code{nsim}, \code{failed} (refits that failed)
and \code{not_converged}.
}
\description{
Simulates data from a two-level model on the units and predictors of a fit, with the
fit's estimates or other values of the fixed effects, \eqn{T} and \eqn{\sigma^2}; refits
the model to each simulated data set; and compares the estimates with the values that
made the data: their average (bias), their spread against the average standard error,
the coverage of the confidence intervals, and the power (the share of replicates whose
test of each fixed effect is significant). With the fit's own estimates it checks that
the model recovers what it claims to; with a smaller effect it gives the power to detect
that effect with these units, for models Optimal Design's formulas don't cover
(Bernoulli outcomes, random slopes, unbalanced data). A linear model fitted with
\code{estimation(df = "Satterthwaite")} or \code{"Kenward-Roger"} uses those d.f. (and
Kenward and Roger's SEs) in each replicate's tests and intervals, so their coverage with
few units can be checked against HLM's d.f.
}
\details{
Each replicate draws, after \code{set.seed(seed)}, the random effects unit by unit
(\eqn{u_j = L z_j}, \eqn{z_j} standard normal, \eqn{L} the lower Cholesky factor of
\eqn{T}, with a zero column where \eqn{T} is singular), then the level-1 residuals (linear
models) or uniforms (Bernoulli models: \eqn{y = 1} when the uniform is below the
probability) record by record, in unit order. HLMSteps' built-in engine draws the same
numbers, so the two give the same results.
}
\examples{
x <- function(f) system.file("extdata", f, package = "hlmsteps")
d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
f <- run_model(hlm_model(d, "mathach") |> level1("ses", center = "group") |>
  level2("intercept", "sector", random = TRUE))
# how often would a sector difference of 0.5 points be detected with these schools?
simulate_model(f, nsim = 20, gamma = c("01" = 0.5))
}
\references{
Gelman, A., Hill, J., & Vehtari, A. (2020). Regression and other stories. Cambridge
University Press.

Kumle, L., Vo, M. L.-H., & Draschkow, D. (2021). Estimating power in (generalized) linear
mixed models: An open introduction and tutorial in R. Behavior Research Methods, 53(6),
2528-2543.
}
