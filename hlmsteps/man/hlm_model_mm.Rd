% Please edit documentation in R/mmem.R
\name{hlm_model_mm}
\alias{hlm_model_mm}
\alias{level1_mm}
\alias{level2_mm}
\alias{run_mm}
\title{Multiple-membership model}
\usage{
hlm_model_mm(data, outcome, family = "normal", trials = NULL)

level1_mm(spec, var, center = c("none", "grand"))

level2_mm(
  spec,
  coef = "intercept",
  members = character(0),
  clusters = character(0),
  members_random = NULL,
  clusters_random = NULL,
  more = NULL
)

run_mm(spec, method = NULL, lrt = TRUE, df = NULL)
}
\arguments{
\item{data}{data from \code{\link{hlm_data_mm}()}.}

\item{outcome}{the level-1 outcome.}

\item{family}{"normal" (default), "bernoulli", "binomial" (with \code{trials}) or "poisson"
(PQL by default, or full ML by \code{run_mm(method = "Laplace")}), or, by full ML with the
sparse Laplace approximation, "ordinal", "multinomial", "negbin", "zip" or "zinb" (see
\code{\link[=zero_inflation]{zero_inflation()}} for the model of the excess zeros).}

\item{trials}{for binomial outcomes, the level-1 variable holding the number of trials.}

\item{spec}{the model so far.}

\item{var}{a level-1 predictor.}

\item{center}{"none" or "grand".}

\item{coef}{"intercept" or a level-1 predictor in the model.}

\item{members}{member-unit characteristics (each enters as its weighted mean over the record's members).}

\item{clusters}{characteristics of the second classification's units.}

\item{members_random, clusters_random}{whether the coefficient varies randomly over the
member units and over the second classification's units (NULL: unchanged).}

\item{more}{for further classifications (\code{\link{mm_classification}()}), a list named by their
labels, each a list of \code{predictors} (the units' characteristics, as weighted means) and
\code{random} (whether the coefficient varies over them); classifications left out are unchanged.}

\item{method}{"ML" (the only method for linear models), "PQL" (Bernoulli, binomial and Poisson
outcomes; their default), "Laplace" (full ML by the sparse Laplace approximation, the method
for ordinal, multinomial and count outcomes) or "SNUTS" (Bayesian: the Laplace fit, then
\code{\link[=snuts]{snuts()}}); by default the first the outcome can use.}

\item{lrt}{for linear models, also test each classification's random effects by likelihood
ratio (the model refitted without them; a 50:50 mixture of chi-squares with 0 and 1 d.f. when
one variance is dropped, otherwise a conservative chi-square). The printout then adds 95\%
coverage intervals, variance partition coefficients for level-1 units with 1 to 4 equally
weighted member units, and intraclass correlations for pairs of level-1 units that share all
or part of their member units (Leckie, 2013).}

\item{df}{linear models: \code{"Satterthwaite"} for the fixed effects' d.f. in place of the
approximate ones (see \code{\link{small_sample}()}; Kenward and Roger's method needs REML,
and these models are fitted by full ML).}
}
\value{
\code{run_mm()}: a fitted model; \code{residuals()} gives the empirical Bayes estimates of each
member unit's (\code{level = "members"}) or cluster's (\code{"clusters"}) random effects, with
their posterior SDs.
}
\description{
Starts a multiple-membership model for data from \code{\link{hlm_data_mm}()}: by default the
intercept varies randomly over the member units (and over the units of the second
classification, if the data have one). Add level-1 predictors with \code{level1_mm()} and set
each coefficient's predictors and random effects with \code{level2_mm()}; fit with
\code{run_mm()} (full ML, or PQL for non-normal outcomes), or with \code{\link{bayesian}()}
and \code{run_mm()}.
}
\details{
Level by level, with i the level-1 unit, N(i) its member units with weights \eqn{w_{ij}}
(summing to 1) and k its unit of the second classification:
\deqn{Y_{ik} = \pi_{0ik} + \sum_p \pi_{pik} a_{pik} + e_{ik}}{Y_ik = pi_0ik + sum_p pi_pik a_pik + e_ik}
\deqn{\pi_{pik} = \theta_p + \sum_q \beta_{pq} W_{q,N(i)} + \sum_r \gamma_{pr} X_{rk} + \sum_{j \in N(i)} w_{ij} b_{pj} + c_{pk}}{pi_pik = theta_p + sum_q beta_pq W_q,N(i) + sum_r gamma_pr X_rk + sum_{j in N(i)} w_ij b_pj + c_pk}
with \eqn{W_{q,N(i)} = \sum_{j \in N(i)} w_{ij} W_{qj}}{W_q,N(i) = sum_j w_ij W_qj}, the weighted mean of a member
characteristic, \eqn{b_j \sim N(0, T_b)}{b_j ~ N(0, T_b)} and \eqn{c_k \sim N(0, T_c)}{c_k ~ N(0, T_c)}. The ML fit
profiles out \eqn{\sigma^2}{sigma^2} and the fixed effects and uses a sparse Cholesky factor (as
\code{\link{run_crossed}()} for HCM3); its estimates agree with lme4's for the same weighted
design. The d.f. of the t-tests are approximate.
}
\references{
Leckie, G. (2013). Multiple membership multilevel models. LEMMA VLE Module 13. Centre for
Multilevel Modelling, University of Bristol.
}
\examples{
x <- function(k) read.csv(system.file("extdata", paste0("mm_", k, ".csv"), package = "hlmsteps"))
d <- hlm_data_mm(x("patients"), paste0("nurse", 1:4), paste0("w", 1:4), member_data = x("nurses"),
                 member_id = "nurse", level2 = x("clinics"), id2 = "clinic")
s <- hlm_model_mm(d, "satisfy")
s <- level1_mm(s, "severity", center = "grand")
s <- level2_mm(s, "intercept", members = "exper", clusters = "urban")
f <- run_mm(s)
f
head(residuals(f, "members"))
}
