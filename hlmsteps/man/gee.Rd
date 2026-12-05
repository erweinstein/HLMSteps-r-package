% Please edit documentation in R/gee.R
\name{gee}
\alias{gee}
\title{Generalized estimating equations (GEE)}
\usage{
gee(spec, corstr = c("exchangeable", "independence"))
}
\arguments{
\item{spec}{a two-level specification from \code{\link{hlm_model}} (or a fit from
\code{\link{run_model}}): a linear, Bernoulli or Poisson outcome.}

\item{corstr}{the working correlation: \code{"exchangeable"} or \code{"independence"}.}
}
\value{
An object of class \code{hlm_gee}: \code{fixed} (estimates, model-based and robust SEs,
z and p from the robust SE), \code{phi} (the scale), \code{alpha} (the working
correlation), \code{iterations}, \code{converged}, \code{n}, \code{J}.
}
\description{
The population-average model (Liang & Zeger, 1986; Zeger, Liang & Albert, 1988) for a
two-level specification's fixed effects: the level-2 units as clusters, an exchangeable
(or independence) working correlation, and sandwich standard errors, which stay valid
when the working correlation is wrong. For a linear outcome the estimates are close to
the mixed model's; for a Bernoulli or Poisson outcome they estimate the
population-average effects, which are smaller than the mixed model's unit-specific ones
(compare HLM's population-average model). The model's random effects are ignored: GEE
models only the mean.
}
\details{
The scale and the exchangeable correlation are Liang and Zeger's moment estimators,
\eqn{\phi = \sum e^2/(N - p)} and \eqn{\alpha = \sum_j \sum_{i<k} e_{ij}e_{ik} / (\phi (M - p))},
with \eqn{e} the Pearson residuals and \eqn{M} the number of within-cluster pairs; geepack
divides by \eqn{N} and \eqn{M} instead, so its scale and correlation differ in the third
or fourth digit, and its estimates and robust SEs agree to about four. HLMSteps'
built-in engine takes the same steps.
}
\examples{
x <- function(f) system.file("extdata", f, package = "hlmsteps")
d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
gee(hlm_model(d, "minority") |> level1("ses") |> level2("intercept", "sector", random = TRUE) |>
  outcome_distribution("bernoulli"))
}
\references{
Liang, K.-Y., & Zeger, S. L. (1986). Longitudinal data analysis using generalized linear
models. Biometrika, 73(1), 13-22.

Zeger, S. L., Liang, K.-Y., & Albert, P. S. (1988). Models for longitudinal data: A
generalized estimating equation approach. Biometrics, 44(4), 1049-1060.
}
