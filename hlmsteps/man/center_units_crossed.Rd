\name{center_units_crossed}
\alias{center_units_crossed}
\title{Center row, column or cluster predictors around their grand mean (cross-classified models)}
\usage{
center_units_crossed(spec, vars)
}
\arguments{
\item{spec}{a cross-classified specification.}
\item{vars}{row, column or cluster variables.}
}
\value{The specification, with the variables marked for centering.}
\description{
As HCM2, HCM3 and HLMHCM do with a \code{,2} after a row, column or cluster predictor in a
command file: the predictor is centered around its mean over the row (column, cluster) units
in the analysis sample, each unit counted once (SSI's Scotland example: DEPRIVE centered at its
mean over the 524 neighbourhoods that have pupils, 0.03715). \code{\link{run_crossed}} applies it.
}
