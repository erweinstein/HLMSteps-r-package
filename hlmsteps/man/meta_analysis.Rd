% Please edit documentation in R/meta3.R
\name{meta_analysis}
\alias{meta_analysis}
\title{Three-level meta-analysis}
\usage{
meta_analysis(spec, variance, method = c("REML", "ML"))
}
\arguments{
\item{spec}{a two-level specification from \code{\link{hlm_model}}: effect sizes in
studies, a random intercept, fixed slopes.}

\item{variance}{the effect sizes' known sampling variances (a level-1 variable; default
the specification's \code{\link{known_variance}}).}

\item{method}{\code{"REML"} or \code{"ML"}.}
}
\value{
An object of class \code{hlm_meta3}: \code{fixed} (estimates, SEs, z and p), \code{tau},
\code{sigma2_w}, their shares of the total variance (\code{i2}; Cheung, 2014, with the
typical sampling variance of Higgins & Thompson, 2002), \code{deviance}, and
likelihood-ratio tests that each variance component is 0 (\code{tests}; p from the 50:50
mixture of chi-squares with 0 and 1 d.f.).
}
\description{
Effect sizes with known sampling variances (level 1) within studies (level 2): the true
effects vary within studies (\eqn{\sigma^2_w}) and between them (\eqn{\tau}), as in
Konstantopoulos (2011) and Cheung (2014). The specification gives the effect size as the
outcome, the moderators (effect-size-level ones at level 1, study-level ones in the
intercept's level-2 equation) and the study as the level-2 unit; its slopes must be
fixed. Without within-study heterogeneity it is HLM's V-known model
(\code{\link{known_variance}}).
}
\details{
\deqn{d_{ij} = x_{ij}'\gamma + u_j + w_{ij} + e_{ij},\quad u_j \sim N(0, \tau),\
  w_{ij} \sim N(0, \sigma^2_w),\ e_{ij} \sim N(0, v_{ij}).}{d_ij = x_ij' gamma + u_j + w_ij + e_ij.}
The deviance is computed in closed form (\eqn{V_j = \tau 11' + diag(v + \sigma^2_w)}), the
fixed effects by GLS, the variance components by a search over their square roots.
Estimates agree with metafor's \code{rma.mv(yi, vi, random = ~ 1 | study/es)}.
HLMSteps' built-in engine computes the same.
}
\examples{
x <- function(f) system.file("extdata", f, package = "hlmsteps")
d <- hlm_data(read.csv(x("meta1.csv")), read.csv(x("meta2.csv")), id2 = "study")
meta_analysis(hlm_model(d, "es") |> level1("reading") |>
  level2("intercept", "randomized", random = TRUE), "v")
}
\references{
Cheung, M. W.-L. (2014). Modeling dependent effect sizes with three-level meta-analyses:
A structural equation modeling approach. Psychological Methods, 19(2), 211-229.

Higgins, J. P. T., & Thompson, S. G. (2002). Quantifying heterogeneity in a
meta-analysis. Statistics in Medicine, 21(11), 1539-1558.

Konstantopoulos, S. (2011). Fixed effects and variance components estimation in
three-level meta-analysis. Research Synthesis Methods, 2(1), 61-76.
}
