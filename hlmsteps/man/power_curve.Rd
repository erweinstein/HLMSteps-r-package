% Please edit documentation in R/power.R
\name{power_curve}
\alias{power_curve}
\title{Power over a range of one design parameter}
\usage{
power_curve(x, vary, values)
}
\arguments{
\item{x}{an \code{hlm_power} result from \code{\link{design_power}}.}

\item{vary}{the parameter to vary: a sample size, \code{delta} (or \code{phi_e} for
binary designs), or another numeric parameter of the design (e.g. \code{rho}, \code{R2}).}

\item{values}{the values to use.}
}
\value{
a data frame with \code{vary}'s values and the power at each (NA where the design isn't
valid).
}
\description{
The power of the design in \code{x} as one parameter varies, the others held, as in
Optimal Design's graphs of power against the number of clusters or the cluster size.
}
\examples{
x <- design_power("crt2", J = 40, n = 20, rho = 0.15, delta = 0.3)
power_curve(x, "J", seq(20, 100, by = 20))
}
