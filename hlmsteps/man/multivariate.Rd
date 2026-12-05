% Please edit documentation in R/mhlm.R
\name{multivariate}
\alias{multivariate}
\title{Several outcomes at once (HLM2's multivariate model, \code{mhlm:y})}
\usage{
multivariate(spec, outcomes, random = NULL, compat = FALSE)
}
\arguments{
\item{spec}{a two-level linear model from \code{\link{hlm_model}} and
\code{\link{level1}}/\code{\link{level2}}; its outcome is the first outcome.}

\item{outcomes}{the outcomes (level-1 variables), the spec's outcome first.}

\item{random}{optional named list: for each outcome, the level-1 coefficients with a
random effect (\code{"intercept"} and/or level-1 predictors). By default every outcome
gets the spec's random effects.}

\item{compat}{\code{TRUE} to follow HLM2: level-2 predictors are not centered (HLM says
they are), grand-mean centering uses HLM's stored means, and the d.f. use every level-2
unit in the data. \code{estimation(compat = TRUE)} (set for models read from HLM command
files) does the same.}
}
\value{
the spec, for \code{\link{run_model}}.
}
\description{
Fits the model to every outcome in \code{outcomes} jointly: the same level-1 and level-2
predictors for each outcome, correlated level-1 errors (Sigma) and correlated random
effects across outcomes (T), by full maximum likelihood on the level-1 records where every
outcome is observed. With \code{\link{hlm_impute}} (or \code{autoimpute:} in an HLM command
file) the missing values are imputed first and the fits combined.
}
