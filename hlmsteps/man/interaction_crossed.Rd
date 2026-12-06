% Please edit documentation in R/crossed.R
\name{interaction_crossed}
\alias{interaction_crossed}
\title{Random interaction classification for a cross-classified model}
\usage{
interaction_crossed(spec, random = TRUE)
}
\arguments{
\item{spec}{a two-way model from \code{\link{hlm_model_crossed}()}.}

\item{random}{TRUE to add the cells' effects, FALSE to drop them.}
}
\value{
the model, for \code{\link{run_crossed}()}.
}
\description{
Adds a random effect for each row-by-column cell to the intercept of a two-way
cross-classified model: pi_0jk = theta_0 + b_00j + c_00k + d_0jk, d_0jk ~ N(0, tau_d).
The cells' variance can be estimated only when some cells hold several level-1 units.
Linear models (full ML or REML).
}
\examples{
d <- hlm_data_crossed(data.frame(y = c(1, 2, 2, 3, 3, 4, 5, 4, 2, 3, 4, 5),
                                 r = rep(1:3, each = 4), c = rep(1:2, 6)), row_id = "r", col_id = "c")
s <- interaction_crossed(hlm_model_crossed(d, "y"))
s$settings$cells
}
\references{
Leckie, G. (2013). Cross-classified multilevel models. LEMMA VLE Module 12. Centre for
Multilevel Modelling, University of Bristol.
}
