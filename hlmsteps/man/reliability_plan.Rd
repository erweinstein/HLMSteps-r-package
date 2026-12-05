% Please edit documentation in R/reliability.R
\name{reliability_plan}
\alias{reliability_plan}
\title{Reliability, its expected confidence interval and power for a study design}
\usage{
reliability_plan(
  sa2,
  sab2,
  s2,
  n,
  K,
  J,
  B = 1,
  K_test = NULL,
  lambda0 = 0.5,
  alpha = 0.05,
  conf = 0.95,
  power = 0.8
)
}
\arguments{
\item{sa2, sab2, s2}{the variance components: settings, settings by raters, and items
within ratings. The raters' and blocks' variances don't enter the reliability.}

\item{n, K}{items per rating and raters per setting.}

\item{J, B}{settings per block and blocks in the study the interval and test come from.}

\item{K_test}{raters per block in that study (default \code{K}).}

\item{lambda0}{the minimum reliability to test against.}

\item{alpha}{the level of the one-sided test.}

\item{conf}{the confidence level of the (two-sided) interval.}

\item{power}{the power for the detectable reliability, and, when one of \code{n},
\code{K}, \code{J} or \code{B} is \code{NULL}, the power to reach: that size is then
the smallest that reaches it.}
}
\value{
An object of class \code{hlm_reliability_plan}.
}
\description{
Shin and Raudenbush's (2012) planning results for a setting-level measure (e.g. the
quality of teaching in a classroom) made by averaging \code{n} items over \code{K}
raters: the reliability (their Equation 2), the power of the one-sided test that the
reliability exceeds a minimum \code{lambda0} (Theorem 3.1), the reliability that test
detects with the power asked for (Equation 19), and the expected confidence interval
for the reliability (Equation 22).
}
\details{
The reliability is
\deqn{\lambda(n, K) = \sigma^2_\alpha / (\sigma^2_\alpha + \sigma^2_{\alpha\beta}/K + \sigma^2/(nK)),}
and \eqn{(1 - \lambda)/(1 - \hat\lambda)} has an F distribution with \eqn{(J - 1)B} and
\eqn{(J - 1)(K - 1)B} d.f. The interval and the test come from a study with \code{J}
settings in each of \code{B} blocks and \code{K_test} raters per block: the design itself
(their Section 3) or a G study planned or already run (their Section 4).
}
\examples{
# the variance components of the paper's example (CLASS in the MSSPK)
reliability_plan(0.11, 0.11, 0.39, n = 5, K = 4, J = 20, B = 3)
# the number of blocks of 20 classrooms for power 0.9
reliability_plan(0.11, 0.11, 0.39, n = 10, K = 4, J = 20, B = NULL, power = 0.9)
}
\references{
Shin, Y., & Raudenbush, S. W. (2012). Confidence bounds and power for the reliability
of observational measures on the quality of a social setting. Psychometrika, 77(3),
543-560.
}
