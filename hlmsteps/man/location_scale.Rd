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
  association = "linear",
  points = 11,
  stages = FALSE
)
}
\arguments{
\item{spec}{a two-level specification from \code{\link{hlm_model}} (or a fit from
\code{\link{run_model}}): a linear outcome, a random intercept and fixed slopes.}

\item{between}{level-1 or level-2 variables for the between-unit variance
(\eqn{u_{ij}}, after an intercept).}

\item{within}{level-1 or level-2 variables for the within-unit variance (\eqn{w_{ij}},
after an intercept).}

\item{random_scale}{include the random scale effect \eqn{\omega_j}.}

\item{association}{the random scale's dependence on the random location: \code{"linear"}
(\eqn{\tau_l}; \code{TRUE} means this), \code{"quadratic"} (\eqn{\tau_l} and
\eqn{\tau_q}; MIXREGLS's NCOV = 2) or \code{"none"} (\code{FALSE}); with
\code{random_scale = TRUE} only.}

\item{points}{quadrature points per dimension.}

\item{stages}{also fit MIXREGLS's first two stages (no within-unit covariates and no
random scale; the within-unit covariates but no random scale) and test each stage
against the one before.}
}
\value{
An object of class \code{hlm_melsm}: \code{mean}, \code{between}, \code{within} and
\code{scale} (tables of estimates, SEs from the observed information, z and p),
\code{deviance}, \code{npar}, \code{standard} (the deviance and parameter count of the
ordinary random-intercept model fitted by ML, and the likelihood-ratio test against it),
\code{stages} (with \code{stages = TRUE}), and \code{units} (each unit's posterior mean
location and scale effects, \eqn{\hat\upsilon_j} at the unit's mean between-unit
covariates and \eqn{\hat\omega_j}, and the standardized \eqn{\hat\theta_{1j}},
\eqn{\hat\theta_{2j}}).
}
\description{
Who is more variable, and why: a two-level linear model with a random intercept whose
between-unit variance depends on level-1 or level-2 variables, and whose within-unit
variance depends on level-1 or level-2 variables and on a random scale effect, which may
be associated with the random location effect, linearly or quadratically (Hedeker,
Mermelstein & Demirtas, 2008; MIXREGLS, Hedeker & Nordgren, 2013). For intensive
longitudinal data (daily diaries, ecological momentary assessment), where the
within-person variance is itself of interest. The mean model is the specification's: its
level-1 predictors and the intercept's level-2 predictors, with their centering; its
slopes must be fixed.
}
\details{
\deqn{y_{ij} = x_{ij}'\beta + \upsilon_{ij} + \varepsilon_{ij},\quad
  \log \sigma^2_{\upsilon ij} = u_{ij}'\alpha,\quad
  \log \sigma^2_{\varepsilon ij} = w_{ij}'\tau + \omega_j,}{y_ij = x_ij' beta + v_ij + e_ij, log var(v_ij) = u_ij' alpha, log var(e_ij) = w_ij' tau + omega_j,}
with \eqn{\omega_j = \tau_l \theta_{1j} + \tau_q \theta_{1j}^2 + \sigma_\omega \theta_{2j}}
and \eqn{\upsilon_{ij} = \sigma_{\upsilon ij}\theta_{1j}}, the \eqn{\theta} independent
standard normals: \eqn{\tau_l} and \eqn{\tau_q} are the association of a unit's scale with
its location (its random intercept, in SD units), \eqn{\sigma_\omega} the SD of the random
scale. A level-1 variable in the between-unit variance lets the random intercept's
variance change from occasion to occasion (in MIXREGLS's EMA example, whether the person
is alone).

Fitted by full maximum likelihood with adaptive Gauss-Hermite quadrature (each unit's
integrand centred at its mode and scaled by its curvature), from the ordinary model's ML
estimates; SEs from the observed information (central differences). HLMSteps' built-in
engine computes the same likelihood. In R the fit takes a minute or two for a few
thousand records; the built-in engine is much faster.

This is MIXREGLS's model. Run with the program's own settings (11 points, adaptive
quadrature), it gives MIXREGLS's estimates on both of the article's examples (the Riesby
depression data and the positive-mood EMA data), and \code{stages = TRUE} adds MIXREGLS's
sequence of models: without within-unit covariates or a random scale, with the
within-unit covariates, and the model asked for, with likelihood-ratio tests between
them.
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
