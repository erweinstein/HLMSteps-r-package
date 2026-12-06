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
  id2 = NULL,
  format = c("compact", "wide", "long"),
  links = NULL,
  id1 = NULL,
  weighting = c("given", "equal", "first", "largest"),
  absent = 0,
  more = NULL
)
}
\arguments{
\item{level1}{data frame of level-1 records.}

\item{members}{the member columns: the compact layout's ID columns, the wide layout's weight
columns (one per unit), or the long layout's member ID column (in \code{links}).}

\item{weights}{the compact layout's weight columns (one per member column) or the long layout's
weight column, or NULL for equal weights (1 / the number of members).}

\item{member_data}{data frame of the member units' characteristics (one row per unit), or NULL.}

\item{member_id}{the ID column of \code{member_data}; also names the classification in the output.}

\item{level2}{data frame of the second classification's units (one row per unit), or NULL.}

\item{id2}{the second classification's ID column (in \code{level1}, and in \code{level2} if given).}

\item{format}{"compact", "wide" or "long".}

\item{links}{for the long layout, the membership file.}

\item{id1}{for the long layout, the record ID column of \code{level1} and \code{links}.}

\item{weighting}{how to weight each record's members: "given" (the data's weights, rescaled to
sum to 1 if they don't), "equal" (1 / the number of members), "first" (all weight on the first
member listed: the naive two-level model) or "largest" (all weight on the member with the
largest given weight, the first of any ties). Weightings aren't nested, so compare their fits
by AIC or BIC rather than likelihood-ratio tests (Leckie, 2013).}

\item{absent}{member IDs that mean "no member" (default 0).}

\item{more}{further classifications, each from \code{\link{mm_classification}()}: another
multiple-membership classification, or an ordinary one, crossed with the others or nested
in them (Leckie's three-way multiple-membership multiple-classification model).}
}
\value{
data for \code{\link{hlm_model_mm}()}.
}
\description{
Data for a multiple-membership model (\code{\link{hlm_model_mm}()}): each level-1 record (a
patient, say) belongs to one or more units of one classification (the nurses who saw the
patient), with weights that sum to 1 within each record. Records can also belong to one unit of
a second, ordinary classification (\code{id2}: the patient's clinic or hospital).
}
\details{
The memberships can come in three layouts:
\describe{
  \item{compact}{(the default) one ID column per membership in the level-1 file
    (\code{members}: nurse1, nurse2, ...), blank, missing or \code{absent} (0) where a record
    has fewer members, with matching weight columns (\code{weights}).}
  \item{wide}{one column per member unit (\code{members}: p1, p2, ..., p25), holding the
    record's weight for that unit (0 or blank when the record doesn't belong to it). The unit
    IDs are the digits after the columns' common prefix (1, 2, ..., 25), otherwise the column
    names.}
  \item{long}{a separate membership file (\code{links}) with one row per record and member
    unit: the record ID (\code{id1}, also in the level-1 file), the member ID (\code{members})
    and, optionally, a weight (\code{weights}), such as days of care. Rows for the same record
    and unit are added up.}
}
Members with weight 0 count as absent.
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

Leckie, G. (2013). Multiple membership multilevel models. LEMMA VLE Module 13. Centre for
Multilevel Modelling, University of Bristol.

Leckie, G. (2019). Multiple membership multilevel models. arXiv:1907.04148.
}
