#' Combine results over plausible values or multiply imputed data sets
#'
#' Fits the same model to each of several outcomes (plausible values), or takes
#' a list of fits to multiply imputed data sets, and averages the results as
#' HLM does for a plausible-value or multiple-imputation run:
#'
#' * fixed effects: the average over the M fits;
#' * standard errors: Rubin's rules, sqrt(W + (1 + 1/M) B), where W is the
#'   average sampling variance and B the variance of the estimates between fits
#'   (for both the model-based and the robust standard errors);
#' * degrees of freedom: those of a single fit (HLM does not use Rubin's or
#'   Barnard and Rubin's d.f.);
#' * sigma^2, tau, reliabilities and variance-component chi-squares: averages.
#'
#' The fraction of missing information for each fixed effect is
#' (1 + 1/M) B / (W + (1 + 1/M) B). Checked against HLM2's averaged output for
#' five plausible values (`plausvals:`): the combined estimates and standard
#' errors are those of the individual fits combined by these rules.
#' @param x either a model specification (from [hlm_model()] and the level
#'   functions) or a list of fitted models.
#' @param outcomes with a specification: the level-1 variables holding the
#'   plausible values; the model is fitted to each in turn.
#' @return a fitted-model object (printed like any other) with the combined
#'   results, the individual fits in `$fits` and the fraction of missing
#'   information in `$fmi`.
#' @export
hlm_combine <- function(x, outcomes = NULL) {
  fits <- if (inherits(x, "hlm_spec")) {
    if (length(outcomes) < 2) stop("give two or more outcome variables (plausible values)")
    lapply(outcomes, function(v) { s <- x; s$outcome <- v; run_model(s) })
  } else x
  if (!all(vapply(fits, inherits, TRUE, "hlm_fit"))) stop("x must be a specification or a list of fitted models")
  M <- length(fits)
  G <- sapply(fits, `[[`, "gamma"); if (is.null(dim(G))) G <- matrix(G, nrow = 1)
  B <- if (nrow(G) == 1) matrix(stats::var(G[1, ])) else stats::cov(t(G))
  W <- Reduce(`+`, lapply(fits, `[[`, "vcov")) / M
  Wr <- Reduce(`+`, lapply(fits, `[[`, "vcov_robust")) / M
  out <- fits[[1]]
  out$gamma <- stats::setNames(rowMeans(G), names(fits[[1]]$gamma))
  out$vcov <- W + (1 + 1 / M) * B; out$vcov_robust <- Wr + (1 + 1 / M) * B
  dimnames(out$vcov) <- dimnames(out$vcov_robust) <- dimnames(fits[[1]]$vcov)
  out$fmi <- stats::setNames((1 + 1 / M) * diag(B) / diag(out$vcov), names(out$gamma))
  avg <- function(get) Reduce(`+`, lapply(fits, get)) / M
  out$sigma2 <- avg(function(f) f$sigma2)
  out$tau2 <- avg(function(f) f$tau2)
  if (!is.null(fits[[1]]$tau3)) out$tau3 <- avg(function(f) f$tau3)
  if (!is.null(fits[[1]]$unit_ols)) {
    u <- fits[[1]]$unit_ols
    for (nm in intersect(names(u), c("reliability", "chisq", "reliability2", "reliability3", "chisq2", "chisq3")))
      u[[nm]] <- avg(function(f) f$unit_ols[[nm]])
    out$unit_ols <- u
  }
  out$deviance <- NA; out$se_tau <- NULL; out$population_average <- NULL
  out$combined <- list(M = M, outcomes = vapply(fits, function(f) f$spec$outcome, ""))
  out$fits <- fits
  out
}
