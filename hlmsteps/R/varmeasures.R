# Interpretable variance measures for Bernoulli, binomial and Poisson models (Dec 8,
# 2026): the latent-scale intraclass correlation, the median odds ratio (or median rate
# ratio), and Nakagawa's R-squared, as the performance package computes them
# (performance::r2_nakagawa() and icc(), through insight::get_variance(); Nakagawa &
# Schielzeth, 2013; Johnson, 2014; Nakagawa, Johnson & Schielzeth, 2017).
#
# On the linear predictor's scale, with the unit-specific estimates:
#   fixed       var(X gamma) over the records (divisor n - 1)
#   random      for each level, the mean over records of z'T z (Johnson, 2014), z the
#               record's values of the random coefficients' level-1 predictors
#   residual    logit link: pi^2 / 3, the variance of the standard logistic distribution;
#               log link: log(1 + 1 / mu), mu = exp(b0 + tau0 / 2) from the null model
#               (the intercept and the random intercepts only, refitted by the same method),
#               the lognormal approximation (Nakagawa et al., 2017)
#   R2 marginal = fixed / (fixed + random + residual), conditional = (fixed + random) / total
#   ICC (adjusted) = random / (random + residual), as performance::icc() gives it
# and, from each level's intercept variance tau0 alone:
#   latent ICC  tau0 / (sum of the intercept variances + residual) (Snijders & Bosker, 2012)
#   MOR / MRR   exp(sqrt(2 tau0) qnorm(0.75)): the median odds (or rate) ratio between two
#               units with the same predictors, the one with the larger effect over the other
#               (Larsen & Merlo, 2005; Merlo et al., 2006; Austin et al., 2018)
# performance divides pi^2 / 3 by the mean number of trials for a binomial outcome given as
# counts of successes and trials; here the latent scale is that of one trial, so pi^2 / 3 is
# used for binomial outcomes as for Bernoulli ones.

.vm_refuse <- paste("variance measures (latent ICC, median odds or rate ratio, Nakagawa's R-squared) are computed for",
                    "Bernoulli, binomial and Poisson models at two and three levels, by PQL, AGQ, Laplace or Laplace-6,",
                    "without sampling weights, FIRC, constraints, over-dispersion or plausible values, as yet")

.vm_check <- function(fit) {
  st <- fit$spec$settings
  if (!inherits(fit, "hlm_fit") || inherits(fit, c("hlm4_fit", "hlm_crossed_fit")) || !is.null(fit$pv) ||
      !isTRUE(st$family %in% c("bernoulli", "binomial", "poisson")) || !fit$spec$levels %in% 2:3 ||
      !is.null(st$weights) || isTRUE(st[["firc"]]) || length(st$constraints) || isTRUE(st$overdispersion) ||
      !is.null(st$bayes) || !is.null(st$autoimpute) || !is.null(st$spatial))
    stop(.vm_refuse, call. = FALSE)
}

# the null model: the intercept and the random intercepts, by the same method
.vm_null <- function(fit) {
  sp <- fit$spec
  s0 <- hlm_model(sp$data, sp$outcome)
  s0$settings <- sp$settings
  s0 <- level2(s0, "intercept", random = TRUE)
  if (sp$levels == 3) s0 <- level3(s0, "intercept", "intercept", random = TRUE)
  run_model(s0)
}

.vm_rand <- function(Z, T) if (is.null(Z) || !ncol(Z)) 0 else mean(rowSums((Z %*% T) * Z))

#' Variance measures for Bernoulli, binomial and Poisson models
#'
#' For a model with a binary or count outcome, the variance components are on the scale
#' of the log-odds or log-rate, which makes them hard to read. `variance_measures()`
#' translates them:
#' \itemize{
#'   \item the latent-scale intraclass correlation: the share of the variance of an
#'     underlying continuous propensity that lies between units, with the level-1 variance
#'     \eqn{\pi^2/3} of the logistic distribution (Bernoulli and binomial outcomes) or the
#'     lognormal approximation (Poisson outcomes);
#'   \item the median odds ratio (Bernoulli, binomial) or median rate ratio (Poisson),
#'     \eqn{\exp(\sqrt{2\tau_{00}}\,\Phi^{-1}(0.75))}: comparing two units with the same
#'     predictors, the median ratio of the higher unit's odds (or rate) to the lower one's,
#'     directly comparable with the odds or rate ratios of the fixed effects;
#'   \item Nakagawa's marginal and conditional R-squared and the adjusted ICC, as
#'     `performance::r2_nakagawa()` and `performance::icc()` compute them.
#' }
#' With random slopes the latent ICC and the median ratio describe the units at
#' predictor values of 0 (the intercept's variance), while the R-squared and adjusted ICC
#' average the random effects' variance over the records.
#' @param fit a two- or three-level Bernoulli, binomial or Poisson model from [run_model()].
#' @return an object of class `hlm_variance_measures`: `components` (the fixed, random,
#'   residual and total variances on the link scale), `r2_marginal`, `r2_conditional`,
#'   `icc_adjusted`, `icc_unadjusted`, and `levels` (per level: the intercept variance,
#'   the latent ICC and the median ratio).
#' @examples
#' x <- function(f) system.file("extdata", f, package = "hlmsteps")
#' h1 <- read.csv(x("hsb1.csv")); h1$high <- as.numeric(h1$mathach > 15)
#' d <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
#' f <- run_model(hlm_model(d, "high") |> outcome_distribution("bernoulli") |>
#'   level1("ses", center = "group") |> level2("intercept", "sector", random = TRUE) |>
#'   estimation(method = "AGQ"))
#' variance_measures(f)
#' @references
#' Austin, P. C., Stryhn, H., Leckie, G., & Merlo, J. (2018). Measures of clustering and
#' heterogeneity in multilevel Poisson regression analyses of rates/count data.
#' *Statistics in Medicine, 37*(4), 572-589.
#'
#' Johnson, P. C. D. (2014). Extension of Nakagawa & Schielzeth's R2GLMM to random slopes
#' models. *Methods in Ecology and Evolution, 5*(9), 944-946.
#'
#' Merlo, J., Chaix, B., Ohlsson, H., Beckman, A., Johnell, K., Hjerpe, P., Rastam, L., &
#' Larsen, K. (2006). A brief conceptual tutorial of multilevel analysis in social
#' epidemiology: using measures of clustering in multilevel logistic regression to
#' investigate contextual phenomena. *Journal of Epidemiology and Community Health, 60*(4),
#' 290-297.
#'
#' Nakagawa, S., Johnson, P. C. D., & Schielzeth, H. (2017). The coefficient of
#' determination R2 and intra-class correlation coefficient from generalized linear
#' mixed-effects models revisited and expanded. *Journal of the Royal Society Interface,
#' 14*(134), 20170213.
#' @export
variance_measures <- function(fit) {
  .vm_check(fit)
  b <- fit$build; three <- fit$spec$levels == 3
  fam <- fit$spec$settings$family
  T2 <- as.matrix(fit$tau2); T3 <- if (three) as.matrix(fit$tau3) else NULL
  if (!is.null(fit$constraint)) stop(.vm_refuse, call. = FALSE)
  xb <- drop(b$X %*% unname(fit$gamma))
  # (a Poisson model's offset, the log exposure, isn't part of the fixed effects' variance)
  vf <- stats::var(xb)
  r2 <- .vm_rand(b$Z2, T2); r3 <- if (three) .vm_rand(b$Z3, T3) else 0
  vr <- r2 + r3
  i2 <- match("INTRCPT", colnames(b$Z2)); i3 <- if (three) match(TRUE, grepl("^INTRCPT", colnames(b$Z3)) & seq_len(ncol(b$Z3)) == 1)
  t0 <- c(if (!is.na(i2)) T2[i2, i2] else NA, if (three) (if (!is.na(i3)) T3[i3, i3] else NA))
  null <- NULL
  if (fam == "poisson") {
    f0 <- .vm_null(fit)
    tn <- sum(c(as.matrix(f0$tau2)[1, 1], if (three) as.matrix(f0$tau3)[1, 1]))
    mu <- exp(unname(f0$gamma[1]) + 0.5 * tn)
    ve <- log1p(1 / mu)
    null <- list(intercept = unname(f0$gamma[1]), tau = tn, mu = mu)
  } else ve <- pi^2 / 3
  tot <- vf + vr + ve
  lev <- data.frame(level = if (three) 2:3 else 2, intercept_variance = t0,
                    latent_icc = t0 / (sum(t0, na.rm = TRUE) + ve),
                    median_ratio = exp(sqrt(2 * pmax(t0, 0)) * stats::qnorm(0.75)))
  structure(list(components = c(fixed = vf, random = vr, random2 = r2, random3 = if (three) r3, residual = ve, total = tot),
                 r2_marginal = vf / tot, r2_conditional = (vf + vr) / tot, icc_adjusted = vr / (vr + ve), icc_unadjusted = vr / tot,
                 levels = lev, family = fam, method = fit$method, null = null, slopes = ncol(b$Z2) > 1 || (three && ncol(b$Z3) > 1)),
            class = "hlm_variance_measures")
}

.vm_lines <- function(x) {
  ratio <- if (x$family == "poisson") "Median rate ratio" else "Median odds ratio"
  scale <- if (x$family == "poisson") "log-rate" else "log-odds"
  resid <- if (x$family == "poisson") sprintf("log(1 + 1/mu), mu = %.5f (the lognormal approximation)", x$null$mu) else "pi^2/3 (the standard logistic distribution)"
  c(sprintf("Variance measures on the latent (%s) scale (%s fit, unit-specific estimates)", scale, x$method), "",
    sprintf("%-46s %12s", "Variance", "Value"),
    sprintf("%-46s %12.5f", "Fixed effects (variance of X gamma)", x$components[["fixed"]]),
    sprintf("%-46s %12.5f", "Random effects, level 2 (mean z'Tz)", x$components[["random2"]]),
    if (!is.null(x$components["random3"]) && !is.na(x$components["random3"])) sprintf("%-46s %12.5f", "Random effects, level 3 (mean z'Tz)", x$components[["random3"]]),
    sprintf("%-46s %12.5f", "Level 1 (residual)", x$components[["residual"]]),
    sprintf("%-46s %12.5f", "Total", x$components[["total"]]),
    sprintf("  (level-1 variance: %s)", resid), "",
    sprintf("%-6s %16s %12s %20s", "Level", "Intercept var.", "Latent ICC", ratio),
    sprintf("%-6d %16.5f %12.5f %20.5f", x$levels$level, x$levels$intercept_variance, x$levels$latent_icc, x$levels$median_ratio), "",
    sprintf("Nakagawa's R-squared: marginal (fixed effects) %.5f, conditional (fixed and random) %.5f", x$r2_marginal, x$r2_conditional),
    sprintf("ICC (random effects' share of the random and residual variance): adjusted %.5f, unadjusted %.5f", x$icc_adjusted, x$icc_unadjusted),
    "",
    sprintf("%s: comparing two units with the same predictors, the median ratio of the higher unit's %s to the lower", ratio, if (x$family == "poisson") "rate" else "odds"),
    sprintf("unit's; compare it with the fixed effects' %s ratios. Latent ICC: the share of the variance of an underlying", if (x$family == "poisson") "rate" else "odds"),
    "continuous propensity that lies between units (at each level, that level's intercept variance).",
    if (isTRUE(x$slopes)) "With random slopes, the latent ICC and median ratio refer to records whose predictors are 0; the R-squared and ICC average over the records.")
}

#' @export
print.hlm_variance_measures <- function(x, ...) { cat(.vm_lines(x), sep = "\n"); invisible(x) }
