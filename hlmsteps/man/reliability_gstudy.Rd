% Please edit documentation in R/reliability.R
\name{reliability_gstudy}
\alias{reliability_gstudy}
\title{Reliability of a setting-level measure from a G study}
\usage{
reliability_gstudy(
  data,
  score,
  setting = NULL,
  rater,
  block = NULL,
  lambda0 = 0.5,
  conf = 0.95,
  alpha = 0.05,
  n_d = c(5, 10, 15),
  K_d = c(1, 2, 3, 4, 8)
)
}
\arguments{
\item{data}{a data frame with one row per item rating, or data from
\code{\link{hlm_data}} (its level-1 records, with the level-2 units as the settings
unless \code{setting} names a variable).}

\item{score, setting, rater, block}{the columns: the item score, the setting, the rater,
and (optional) the block. Raters and settings are taken within blocks.}

\item{lambda0}{the minimum reliability to test against.}

\item{conf}{the confidence level of the (two-sided) interval.}

\item{alpha}{the level of the one-sided test.}

\item{n_d, K_d}{items and raters for the measurement designs to compare (all pairs).}
}
\value{
An object of class \code{hlm_reliability}.
}
\description{
The analysis of variance of a balanced G study in which raters rate settings (e.g.
classrooms) on items, as Shin and Raudenbush (2012) set it out: each block's \code{K}
raters rate each of its \code{J} settings on the same number of items, \code{n}. Gives
the mean squares and variance components, the reliability of a setting's mean rating
(\eqn{1 - MS_{AB}/MS_A}), its confidence interval (Theorem 3.2), the one-sided test that
it exceeds \code{lambda0}, and, for other measurement designs (\code{n_d} items and
\code{K_d} raters), the reliability, the power of that test and its expected interval
with the G study's degrees of freedom (their Section 4).
}
\examples{
g <- read.csv(system.file("extdata", "rel_gstudy.csv", package = "hlmsteps"))
reliability_gstudy(g, "score", "setting", "rater", "block")
}
\references{
Shin, Y., & Raudenbush, S. W. (2012). Confidence bounds and power for the reliability
of observational measures on the quality of a social setting. Psychometrika, 77(3),
543-560.
}
