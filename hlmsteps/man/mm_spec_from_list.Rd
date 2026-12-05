% Please edit documentation in R/mmem.R
\name{mm_spec_from_list}
\alias{mm_spec_from_list}
\alias{mm_spec_to_list}
\alias{mm_equations}
\title{Multiple-membership model specification from a plain list}
\usage{
mm_spec_from_list(x, data)

mm_spec_to_list(spec)

mm_equations(spec)
}
\arguments{
\item{x}{list (for example from \code{jsonlite::fromJSON(..., simplifyVector = FALSE)}).}

\item{data}{data from \code{\link{hlm_data_mm}()}.}

\item{spec}{a multiple-membership specification.}
}
\value{
a specification for \code{\link{run_mm}()}; \code{mm_spec_to_list()} turns one back into a
list; \code{mm_equations()}: the level-1, level-2 and combined equations as MathML (and as text).
}
\description{
\code{outcome}; optional \code{distribution} (\code{family}, \code{trials}); \code{level1} (a
list of \code{var}, \code{center}); \code{equations} (one per coefficient: \code{coef},
\code{members} and \code{clusters} predictors, \code{members_random}, \code{clusters_random};
\code{row}, \code{col}, \code{row_random} and \code{col_random}, as the app's cross-classified
pane writes them, mean the same). Without a second classification its random effects are left
out.
}
