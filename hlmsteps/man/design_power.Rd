% Please edit documentation in R/power.R
\name{design_power}
\alias{design_power}
\title{Power and minimum detectable effect for planning a multilevel trial}
\usage{
design_power(design, ..., delta = NULL, power = NULL, alpha = 0.05, P = 0.5)
}
\arguments{
\item{design}{\code{"single"}, \code{"mst"}, \code{"growth"}, \code{"crt2"}, \code{"crt3"},
\code{"mscrt"}, \code{"crt2b"} or \code{"crt3b"}.}

\item{...}{the design's parameters: \code{N} (persons), \code{n} (persons per cluster or
site), \code{J} (clusters, or sites in \code{"mst"}; clusters per site or per level-3
unit in \code{"crt3"}, \code{"mscrt"} and \code{"crt3b"}), \code{K} (level-3 units or
sites), \code{rho} (intraclass correlation), \code{rho2}, \code{rho3} (\code{"crt3"}: the
proportions of variance between level-2 units within level-3 units and between level-3
units), \code{sd2} (variance of the standardized effect across sites), \code{B}
(proportion of the outcome's variance explained by the blocking), \code{R2} (proportion
explained by a covariate), \code{covariates} (their number; one when \code{R2 > 0}),
\code{sites} (\code{"random"} or \code{"fixed"}); for \code{"growth"} \code{occasions},
\code{duration}, \code{tau} (variance of the true growth rates) and \code{sigma2}
(level-1 variance); for the binary designs \code{phi_c} (the control group's
probability), \code{phi_e} (the treatment group's), \code{tau} (variance of the
clusters' log odds) or \code{tau_range} (a range of plausible control-cluster
probabilities, taken as a 95\% interval), and for \code{"crt3b"} \code{share} (the part
of \code{tau} between level-2 units). Leave out the sample size to solve for.}

\item{delta}{standardized effect size (in SDs of the outcome; for \code{"growth"}, in
SDs of the true growth rates; for the binary designs, the log odds ratio, or give
\code{phi_e}).}

\item{power}{the power wanted, or NULL to compute it.}

\item{alpha}{significance level (two-sided).}

\item{P}{proportion of units (persons, clusters) assigned to treatment.}
}
\value{
an object of class \code{hlm_power}: the design, every parameter, \code{power},
\code{delta}, \code{lambda}, \code{df}, \code{se} (the SE of the estimated effect), the
minimum detectable effect \code{mdes} at the target power (0.80 unless \code{power} was
given; for binary designs also \code{mdes_phi_e}), \code{reliability} for
\code{"growth"}, \code{type_s} and \code{exaggeration} (Gelman & Carlin's type S and
type M errors: if the true effect is \code{delta}, the probability that a statistically
significant estimate has the wrong sign, and the factor by which significant estimates
exceed the true effect on average, with the estimate taken as \code{delta + se * T},
T ~ t(df)), and for multisite designs with random sites \code{variance_test} (the power of
the test that the effect varies over sites).
}
\description{
The designs of Raudenbush's Optimal Design software (Spybrook et al., 2011):
person-randomized trials (single-level, \code{"single"}; multisite or blocked,
\code{"mst"}; repeated measures comparing two groups' growth rates, \code{"growth"}) and
cluster-randomized trials (two levels, \code{"crt2"}; three levels with the treatment at
level 3, \code{"crt3"}; multisite, with clusters randomized within sites,
\code{"mscrt"}; and two- and three-level trials with a binary outcome, \code{"crt2b"},
\code{"crt3b"}). Give every quantity but one of \code{power}, the effect and a sample
size: the missing one is solved for (the power, the minimum detectable effect, or the
smallest sample size that reaches the power).
}
\details{
The test of the average effect is two-sided: F(1, df), equivalently a t test, with
noncentrality lambda = delta^2 / Var(delta-hat). With 4 standing for 1 / (P (1 - P))
and g the number of covariates:
\itemize{
\item single: Var = 4 (1 - R2) / N, df = N - 2 - g;
\item mst: random sites Var = [sd2 + 4 (1 - B)(1 - R2) / n] / J, df = J - 1; fixed
sites Var = 4 (1 - B)(1 - R2) / (n J), df = J (n - 2) - g;
\item growth: Var = 4 (tau + sigma2 / SST) / (tau N), SST the occasions' sum of squares
about their mean (equally spaced over \code{duration}), df = N - 2;
\item crt2: Var = 4 [rho (1 - R2) + (1 - rho) / n] / J, df = J - 2 - g;
\item crt3: Var = 4 [rho3 (1 - R2) + rho2 / J + (1 - rho2 - rho3) / (J n)] / K,
df = K - 2 - g;
\item mscrt: random sites Var = \{sd2 + 4 (1 - B) [rho (1 - R2) + (1 - rho) / n] / J\} / K,
df = K - 1; fixed sites Var = 4 (1 - B) [rho (1 - R2) + (1 - rho) / n] / (J K),
df = K (J - 2) - g;
\item crt2b: Var = 4 (tau + sigma2 / n) / J, df = J - 2, and crt3b:
Var = 4 [tau3 + (tau2 + sigma2 / n) / J] / K, df = K - 2, with
sigma2 = [1 / (phi_e (1 - phi_e)) + 1 / (phi_c (1 - phi_c))] / 2.
}
R2 is the proportion of the level-1 variance explained by a person-level covariate
(single, mst) or of the between-cluster variance explained by a cluster-level covariate
(crt2, mscrt; level 3 in crt3). In multisite designs delta and sd2 are standardized by
the outcome's total SD, of which the blocking explains B. With random sites the test that
the effect varies over sites, F(J - 1, J (n - 2)) or F(K - 1, K (J - 2)), is reported
too: its statistic is omega = 1 + sd2 / V times a central F, V the sampling variance of
one site's effect estimate.

The worked examples in the Optimal Design manual are reproduced to the precision of its
graphs (e.g. 21 and 13 sites for its multisite trial, 72 and 40 schools for its
three-level trial), except its multisite cluster-randomized examples, which correspond to
K - 2 rather than K - 1 degrees of freedom (12 sites where K - 1 d.f. give 11). Checked
by simulation for the two- and three-level, multisite and repeated-measures designs.
}
\examples{
design_power("crt2", J = 60, n = 20, rho = 0.2, delta = 0.25)
design_power("crt2", n = 20, rho = 0.2, delta = 0.25, power = 0.8)   # J needed
design_power("mst", J = 20, n = 20, sd2 = 0.01, B = 0.3, power = 0.8)  # MDES
design_power("crt2b", n = 200, phi_c = 0.6, phi_e = 0.75, tau_range = c(0.2, 0.8), power = 0.8)
}
\references{
Gelman, A., & Carlin, J. (2014). Beyond power calculations: Assessing type S (sign) and
type M (magnitude) errors. Perspectives on Psychological Science, 9(6), 641-651.

Spybrook, J., Bloom, H., Congdon, R., Hill, C., Martinez, A., & Raudenbush, S. W.
(2011). Optimal Design Plus Empirical Evidence: Documentation for the "Optimal Design"
software, version 3.0. William T. Grant Foundation.

Raudenbush, S. W. (1997). Statistical analysis and optimal design for cluster randomized
trials. Psychological Methods, 2(2), 173-185.

Raudenbush, S. W., & Liu, X. (2000). Statistical power and optimal design for multisite
randomized trials. Psychological Methods, 5(2), 199-213.
}
