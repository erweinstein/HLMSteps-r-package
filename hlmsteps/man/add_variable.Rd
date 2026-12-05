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
\code{sqrt()}, \code{abs()}; at level 2 and above also \code{mean()}, \code{sum()},
\code{sd()}, \code{min()}, \code{max()} and \code{count()} of a formula in the level
below's variables; below the top level also \code{lag()}.}
}
\value{
\code{data} with the new variable.
}
\description{
HLMSteps' Compute variable step: for example \code{age - 19} and \code{(age - 19)^2} for a
growth model centered at 19 months, or \code{log(momspeak)}. At level 2 and above a
formula may also summarize the level below within each unit: \code{mean(ses)} (a school's
mean SES, for within- and between-school effects), \code{mean(treat)} (the share treated,
T-bar), \code{sd()}, \code{sum()}, \code{min()}, \code{max()} and \code{count()}
(records with a value), missing values left out. Below the top level, \code{lag(y)} is the
value of \code{y} (or of a formula) on the record before within the same unit of the level
above, and \code{lag(y, k)} the value k records back, with the records in the order of the
data file (so sort a longitudinal file by occasion within person): \code{y - lag(y)} is the
change since the last occasion, and \code{lag(y)} a lagged outcome. A unit's first k
records get a missing value.
}
\examples{
x <- function(f) system.file("extdata", f, package = "hlmsteps")
d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
d <- add_variable(d, 1, "ses2", "ses^2")
d <- add_variable(d, 2, "mses", "mean(ses)")
}
