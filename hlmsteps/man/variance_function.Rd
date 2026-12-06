% Please edit documentation in R/varfun.R
\name{variance_function}
\alias{variance_function}
\title{Variance as a function of a predictor}
\usage{
variance_function(fit, x, values = NULL, at = NULL, n = 25, sum_w2 = 1)
}
\arguments{
\item{fit}{a fit from \code{\link{run_model}()} (two- or three-level), \code{\link{run_crossed}()} (HCM2) or \code{\link{run_mm}()}.}

\item{x}{a level-1 predictor in the model (or a predictor of the level-1 variance).}

\item{values}{values of \code{x} on the model's scale (centred as in the model); by default \code{n}
values over its range in the data.}

\item{at}{values of the model's other predictors (on the model's scale), by name; 0 by default.}

\item{n}{the number of values of \code{x} by default.}

\item{sum_w2}{multiple-membership models: the sum of a level-1 unit's squared weights over
its member units (1: a single member unit; 1/m: m equally weighted ones).}
}
\value{
a data frame of \code{x}, each level's variance, the total and each level's share
(class \code{hlm_varfun}).
}
\description{
Each level's variance, and its share of the total, as a function of one predictor: with
random slopes the variance of a level's random effects is a quadratic function of the
predictor whose coefficient varies, var(u0 + u1 x) = tau00 + 2 tau01 x + tau11 x^2; with a
model for the level-1 variance (\code{\link{level1_variance}()}) the level-1 variance is log-linear in
its predictors. For multiple-membership models the member units' variance is multiplied by
the sum of a level-1 unit's squared weights (\code{sum_w2}; 1 for a single member unit) and
further classifications' by this sample's mean sum of squared weights. For logit models the
level-1 variance is that of the latent scale, pi^2 / 3.
}
\examples{
f <- function(n) utils::read.csv(system.file("extdata", n, package = "hlmsteps"))
d <- hlm_data(f("hsb1.csv"), f("hsb2.csv"), id2 = "id")
s <- level2(level1(hlm_model(d, "mathach"), "ses", "group"), "ses", random = TRUE)
variance_function(run_model(s), "ses")
}
\references{
Goldstein, H. (2011). Multilevel statistical models (4th ed.). Wiley.

Leckie, G., French, R., Charlton, C., & Browne, W. (2014). Modeling heterogeneous
variance-covariance components in two-level models. Journal of Educational and Behavioral
Statistics, 39(5), 307-332.
}
