% Please edit documentation in R/mmem.R
\name{mm_results}
\alias{mm_results}
\title{Results of a multiple-membership fit as plain lists}
\usage{
mm_results(fit)
}
\arguments{
\item{fit}{a fit from \code{\link{run_mm}()}.}
}
\value{
a list: the equations (as text lines), the fixed effects (each with its coefficient, term and
type), \eqn{\sigma^2}{sigma^2}, the two classifications' tau matrices and variance components,
deviance, counts and the printed output.
}
\description{
Results of a multiple-membership fit as plain lists
}
