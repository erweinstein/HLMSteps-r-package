% Please edit documentation in R/propensity.R
\name{propensity_weights}
\alias{propensity_weights}
\title{Propensity scores and MMW-S weights for multilevel data}
\usage{
propensity_weights(
  data,
  treatment,
  covariates,
  random = FALSE,
  k = 5,
  estimand = c("ATE", "ATT"),
  prefix = "PS"
)
}
\arguments{
\item{data}{data from \code{\link{hlm_data}} (two levels).}

\item{treatment}{a 0/1 variable at level 1 or level 2.}

\item{covariates}{the propensity model's covariates: for a level-1 treatment,
level-1 and level-2 variables; for a level-2 treatment, level-2 variables.}

\item{random}{for a level-1 treatment, TRUE for a two-level logistic model with a
random intercept for the level-2 units (fitted by PQL, as HLM's default; the scores
include each unit's EB intercept).}

\item{k}{the number of strata.}

\item{estimand}{"ATE" or "ATT".}

\item{prefix}{the new variables' names: \code{<prefix>_LOGIT}, \code{<prefix>_STRATUM},
\code{<prefix>_W}.}
}
\value{
\code{data} with the new variables and, as attribute \code{"propensity"}, a list with the
model's coefficients, the strata table, the balance table and the printed text.
}
\description{
The steps of Hong & Raudenbush's (2005, 2006) analyses of kindergarten retention: a
propensity model for a treatment assigned to level-1 units (persons) or level-2 units
(e.g. schools), strata of the logit of the propensity score, and marginal mean
weights through stratification (Hong, 2010) for the outcome model, with the
covariates' balance before and after weighting. The new variables (the logit of the
propensity score, the stratum and the weight) are added to the data at the
treatment's level, so the weight can be used in \code{\link{sampling_weights}}.
}
\details{
The strata are formed as MMWS forms them: the units sorted by the logit of the score
and cut into blocks of ceiling(n / k). In stratum s, a unit with treatment z gets the
ATE weight n_s Pr(Z = z) / n_zs; for the ATT, treated units get 1 and controls
n_1s Pr(Z = 0) / (n_0s Pr(Z = 1)). A stratum without one of the groups gives its units
weight 0. Balance is the treated-minus-control difference in means, unweighted and
weighted, standardized by the pooled within-group standard deviation.
}
\examples{
x <- function(f) system.file("extdata", f, package = "hlmsteps")
d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
d <- propensity_weights(d, "sector", c("meanses", "size", "himinty"))
cat(attr(d, "propensity")$text, sep = "\n")
}
\references{
Hong, G. (2010). Marginal mean weighting through stratification:
Adjustment for selection bias in multilevel data. Journal of Educational and
Behavioral Statistics, 35(5), 499-531.

Hong, G., & Raudenbush, S. W. (2006). Evaluating kindergarten retention policy: A
case study of causal inference for multilevel observational data. Journal of the
American Statistical Association, 101(475), 901-910.
}
