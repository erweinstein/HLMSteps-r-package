% Please edit documentation in R/bayes_tools.R
\name{posterior_predict}
\alias{posterior_predict}
\title{Draws from the posterior predictive distribution}
\usage{
posterior_predict(fit, ndraws = 200, type = c("conditional", "new_units"), seed = NULL)
}
\arguments{
\item{fit}{a fit from \code{\link{bayesian}()}.}

\item{ndraws}{number of replicated data sets (at most the number of kept
random-effect draws).}

\item{type}{"conditional" (new level-1 outcomes for the same units, given their
random effects) or "new_units" (random effects drawn afresh from tau, as for
new units of the same kind: at every level, or every classification of a crossed or
multiple-membership model; in HMLM fits new persons' effects with their level-1 errors).
Linear models with sampling weights are replicated on the data's own scale.}

\item{seed}{seed for the random numbers (NULL: the current state).}
}
\value{
a matrix, one replicated outcome vector per row.
}
\description{
Draws from the posterior predictive distribution
}
\details{
The outcomes are drawn record by record from uniform or normal random numbers, so that the
app's built-in engine replicates them: a Bernoulli outcome is 1 when a uniform number is below
the probability, a binomial one counts such trials, and a Poisson count is found by inversion
(a normal approximation above a mean of 500). HMLM fits draw each person's level-1 errors from
the level-1 covariance structure of each draw (unrestricted, heterogeneous, homogeneous,
log-linear or AR(1)).
}
