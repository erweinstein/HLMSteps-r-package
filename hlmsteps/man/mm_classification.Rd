% Please edit documentation in R/mmem.R
\name{mm_classification}
\alias{mm_classification}
\title{A further classification for a multiple-membership model}
\usage{
mm_classification(
  members,
  weights = NULL,
  data = NULL,
  id = NULL,
  label = NULL,
  format = c("compact", "wide", "long"),
  links = NULL,
  id1 = NULL,
  weighting = c("given", "equal", "first", "largest"),
  absent = 0
)
}
\arguments{
\item{members}{the classification's member columns, in any of \code{\link{hlm_data_mm}()}'s layouts
(one ID column for an ordinary classification).}

\item{weights}{weight columns, or NULL for equal weights.}

\item{data}{a data frame of the units' characteristics (one row per unit), or NULL.}

\item{id}{the ID column of \code{data}.}

\item{label}{the classification's name in the output (by default \code{id}, or the first member
column, in capitals).}

\item{format, links, id1, weighting, absent}{as in \code{\link{hlm_data_mm}()}.}
}
\value{
a description for \code{hlm_data_mm(more = list(...))}.
}
\description{
Describes one more classification of the level-1 records for \code{\link{hlm_data_mm}()}'s \code{more}
argument: another multiple-membership classification (the local authorities or
neighbourhoods a student belonged to, with weights), or an ordinary one (give one ID column
as \code{members}). Several such classifications, crossed or nested, make a multiple-membership
multiple-classification model (Browne, Goldstein & Rasbash, 2001; Leckie, 2013, C13.6).
}
\examples{
f <- function(n) utils::read.csv(system.file("extdata", n, package = "hlmsteps"))
d <- hlm_data_mm(f("mmmc_students.csv"), c("school1", "school2"), c("wsch1", "wsch2"),
                 member_data = f("mmmc_schools.csv"), member_id = "school",
                 more = list(mm_classification(c("la1", "la2"), c("wla1", "wla2"),
                                               data = f("mmmc_las.csv"), id = "la"),
                             mm_classification(paste0("nbhd", 1:3), paste0("wnb", 1:3),
                                               data = f("mmmc_neighbourhoods.csv"), id = "nbhd")))
s <- hlm_model_mm(d, "score")
s <- level1_mm(s, "ks2", "grand")
s <- level2_mm(s, "intercept", members = "selective",
               more = list(LA = list(predictors = "urban"), NBHD = list(predictors = "deprive")))
\donttest{run_mm(s)}
}
