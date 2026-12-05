% Please edit documentation in R/compute.R
\name{add_variable}
\alias{add_variable}
\title{Add a variable computed from others at the same level}
\usage{
add_variable(data, level, name, expr)
}
\arguments{
\item{data}{data from \code{\link{hlm_data}} (two to four levels).}

\item{level}{the level (1 to 4) whose data get the variable.}

\item{name}{the new variable's name: letters, digits and underscores, starting with a
letter, not already a variable at any level.}

\item{expr}{the formula, a character string: + - * / ^, parentheses, numbers, the
level's variables (in any case) and \code{log()} (natural), \code{log10()}, \code{exp()},
\code{sqrt()}, \code{abs()}.}
}
\value{
\code{data} with the new variable.
}
\description{
HLMSteps' Compute variable step: for example \code{age - 19} and \code{(age - 19)^2} for a
growth model centered at 19 months, or \code{log(momspeak)}.
}
\examples{
x <- function(f) system.file("extdata", f, package = "hlmsteps")
d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
d <- add_variable(d, 1, "ses2", "ses^2")
}
