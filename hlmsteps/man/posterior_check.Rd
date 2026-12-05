% Please edit documentation in R/bayes_tools.R
\name{posterior_check}
\alias{posterior_check}
\title{Posterior predictive checks}
\usage{
posterior_check(
  fit,
  stats = NULL,
  ndraws = 200,
  type = c("conditional", "new_units"),
  plot = FALSE,
  seed = 1
)
}
\arguments{
\item{fit}{a fit from \code{\link{bayesian}()}.}

\item{stats}{a named list of functions f(y, unit) returning one number; by default the mean,
the SD, the minimum and maximum, the SD of the units' means and the range of the units'
means (for 0/1 outcomes the mean, the SD, the SD of the units' means and the proportion of
units with all outcomes equal). The units are the level-2 units (the rows of a
cross-classified model; the second classification of a multiple-membership model, or else
each record's member unit of largest weight).}

\item{ndraws}{number of replicated data sets.}

\item{type}{passed to \code{\link{posterior_predict}()}.}

\item{plot}{draw a histogram of each replicated statistic with the observed value.}

\item{seed}{seed for the random numbers (NULL: the current state).}
}
\value{
an object of class \code{hlm_ppcheck}: \code{table} (each statistic's observed value, the
mean and middle 95\% of its replicated values, and \code{ppp}, the share of replicated values
at or above the observed one, comparing to 12 significant digits), \code{details},
\code{replicated} (one column per statistic), \code{type}, \code{ndraws}, \code{seed} and
\code{units}.
}
\description{
Compares statistics of the observed outcome with their distribution over data
sets replicated from the posterior (\code{\link{posterior_predict}()}). A posterior
predictive p-value near 0 or 1 points to an aspect of the data the model
doesn't reproduce (Gelman, Meng & Stern, 1996).
}
\references{
Gelman, A., Meng, X.-L., & Stern, H. (1996). Posterior predictive assessment of model
fitness via realized discrepancies. Statistica Sinica, 6(4), 733-807 (with discussion).
}
