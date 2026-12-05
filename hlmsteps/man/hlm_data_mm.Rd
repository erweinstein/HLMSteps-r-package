% Please edit documentation in R/mmem.R
\name{hlm_data_mm}
\alias{hlm_data_mm}
\title{Multiple-membership data}
\usage{
hlm_data_mm(
  level1,
  members,
  weights = NULL,
  member_data = NULL,
  member_id = NULL,
  level2 = NULL,
  id2 = NULL
)
}
\arguments{
\item{level1}{data frame of level-1 records.}

\item{members}{the columns of \code{level1} holding each record's member-unit IDs, one column
per membership (blank or NA where a record has fewer).}

\item{weights}{the columns of \code{level1} holding the matching weights, or NULL for equal
weights (1 / the number of members). Weights that don't sum to 1 within a record are rescaled
so that they do.}

\item{member_data}{data frame of the member units' characteristics (one row per unit), or NULL.}

\item{member_id}{the ID column of \code{member_data}; also names the classification in the output.}

\item{level2}{data frame of the second classification's units (one row per unit), or NULL.}

\item{id2}{the second classification's ID column (in \code{level1}, and in \code{level2} if given).}
}
\value{
data for \code{\link{hlm_model_mm}()}.
}
\description{
Data for a multiple-membership model (\code{\link{hlm_model_mm}()}): each level-1 record (a
patient, say) belongs to one or more units of one classification (the nurses who saw the
patient), given in \code{members}, with weights that sum to 1 within each record. Records can
also belong to one unit of a second, ordinary classification (\code{id2}: the patient's clinic
or hospital).
}
\examples{
x <- function(k) read.csv(system.file("extdata", paste0("mm_", k, ".csv"), package = "hlmsteps"))
d <- hlm_data_mm(x("patients"), paste0("nurse", 1:4), paste0("w", 1:4), member_data = x("nurses"),
                 member_id = "nurse", level2 = x("clinics"), id2 = "clinic")
d
}
\references{
Hill, P. W., & Goldstein, H. (1998). Multilevel modeling of educational data with
cross-classification and missing identification for units. Journal of Educational and
Behavioral Statistics, 23(2), 117-128.

Browne, W. J., Goldstein, H., & Rasbash, J. (2001). Multiple membership multiple
classification (MMMC) models. Statistical Modelling, 1(2), 103-124.

Leckie, G. (2019). Multiple membership multilevel models. arXiv:1907.04148.
}
