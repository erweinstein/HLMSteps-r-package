% Please edit documentation in R/melsm.R
\name{location_scale}
\alias{location_scale}
\title{The mixed-effects location-scale model}
\usage{
location_scale(
  spec,
  between = NULL,
  within = NULL,
  random_scale = TRUE,
  association = TRUE,
  points = 11
)
}
\arguments{
\item{spec}{a two-level specification from \code{\link{hlm_model}} (or a fit from
\code{\link{run_model}}): a linear outcome, a random intercept and fixed slopes.}

\item{between}{level-2 variables for the between-unit variance (\eqn{u_j}, after an
intercept).}

\item{within}{level-1 or level-2 variables for the within-unit variance (\eqn{w_{ij}},
after an intercept).}

\item{random_scale}{include the random scale effect \eqn{\omega_j}.}

\item{association}{let the random scale depend on the random location (\eqn{\tau_l});
with \code{random_scale = TRUE} only.}

\item{points}{quadrature points per dimension.}
}
\value{
An object of class \code{hlm_melsm}: \code{mean}, \code{between}, \code{within} and
\code{scale} (tables of estimates, SEs from the observed information, z and p),
\code{deviance}, \code{npar}, \code{standard} (the deviance and parameter count of the
ordinary random-intercept model fitted by ML, and the likelihood-ratio test against it),
and \code{units} (each unit's posterior mean location and scale effects).
}
\description{
Who is more variable, and why: a two-level linear model with a random intercept whose
between-unit variance depends on level-2 variables, and whose within-unit variance
depends on level-1 or level-2 variables and on a random scale effect, which may be
associated with the random location effect (Hedeker, Mermelstein & Demirtas, 2008;
MIXREGLS, Hedeker & Nordgren, 2013). For intensive longitudinal data (daily diaries,
ecological momentary assessment), where the within-person variance is itself of
interest. The mean model is the specification's: its level-1 predictors and the
intercept's level-2 predictors, with their centering; its slopes must be fixed.
}
\details{
\deqn{y_{ij} = x_{ij}'\beta + \upsilon_j + \varepsilon_{ij},\quad
  \log \sigma^2_{\upsilon j} = u_j'\alpha,\quad
  \log \sigma^2_{\varepsilon ij} = w_{ij}'\tau + \omega_j,}{y_ij = x_ij' beta + v_j + e_ij, log var(v_j) = u_j' alpha, log var(e_ij) = w_ij' tau + omega_j,}
with \eqn{\omega_j = \tau_l \theta_{1j} + \sigma_\omega \theta_{2j}} and
\eqn{\upsilon_j = \sigma_{\upsilon j}\theta_{1j}}, the \eqn{\theta} independent standard
normals: \eqn{\tau_l} is the association of a unit's scale with its location (its random
intercept, in SD units) and \eqn{\sigma_\omega} the SD of the random scale. Fitted by full
maximum likelihood with adaptive Gauss-Hermite quadrature (each unit's integrand centred
at its mode and scaled by its curvature), from the ordinary model's ML estimates; SEs from
the observed information (central differences). HLMSteps' built-in engine computes the
same likelihood. In R the fit takes a minute or two for a few thousand records; the
built-in engine is much faster.
}
\examples{
x <- function(f) system.file("extdata", f, package = "hlmsteps")
d <- hlm_data(read.csv(x("ema1.csv")), read.csv(x("ema2.csv")), id2 = "id")
s <- hlm_model(d, "mood") |> level1("alone") |> level2("intercept", "female", random = TRUE)
\donttest{location_scale(s, between = "female", within = c("alone", "female"))}
}
\references{
Hedeker, D., Mermelstein, R. J., & Demirtas, H. (2008). An application of a mixed-effects
location scale model for analysis of ecological momentary assessment (EMA) data.
Biometrics, 64(2), 627-634.

Hedeker, D., & Nordgren, R. (2013). MIXREGLS: A program for mixed-effects location scale
analysis. Journal of Statistical Software, 52(12), 1-38.
}
