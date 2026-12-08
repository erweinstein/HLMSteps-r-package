# Hypothesis tests: general linear hypotheses about fixed effects, and
# likelihood-ratio (deviance) comparisons of two models.

#' General linear hypothesis test for fixed effects (HLM's "multivariate hypothesis")
#'
#' Tests H0: C g = 0 with the Wald statistic g'C'(C Var(g) C')^-1 C g, which is
#' compared to a chi-square distribution with (number of rows of C) degrees of
#' freedom. Done with the model-based and the robust variance, as HLM does. When the fit
#' was run with `estimation(df = "Satterthwaite")` or `"Kenward-Roger"`, an F test with
#' that method's denominator d.f. is added (lmerTest's and pbkrtest's F tests; for
#' Kenward-Roger, its adjusted covariance matrix and scaled F). With
#' `estimation(robust = "CR2")` the robust line uses the CR2 covariance matrix and the
#' HTZ F test (Tipton & Pustejovsky, 2015) is added.
#' @param fit fitted model.
#' @param contrasts a contrast matrix with one column per fixed effect (in the
#'   order printed), or a character vector of fixed-effect labels, e.g.
#'   c("02", "12", "22") to test that those gammas are all 0.
#' @export
test_fixed <- function(fit, contrasts) {
  g <- fit$gamma
  # (CR2: the robust line uses its covariance matrix)
  if (!is.null(fit$cr2)) fit$vcov_robust <- fit$cr2$vcov
  if (is.character(contrasts)) {
    lab <- sub("^\\D+", "", contrasts)
    C <- matrix(0, length(lab), length(g)); colnames(C) <- names(g)
    for (i in seq_along(lab)) {
      if (!lab[i] %in% names(g)) stop("no fixed effect labelled ", contrasts[i])
      C[i, lab[i]] <- 1
    }
  } else C <- rbind(contrasts)
  stopifnot(ncol(C) == length(g))
  colnames(C) <- names(g)
  compat <- fit$spec$settings$compat
  # cross-classified fits keep it on the fit (HLMHCM) or not at all: HLM's approximation, as their other chi-squares
  if (!is.logical(compat) || length(compat) != 1) compat <- if (is.logical(fit$compat) && length(fit$compat) == 1) fit$compat else TRUE
  w <- function(V) { cg <- C %*% g; drop(t(cg) %*% solve(C %*% V %*% t(C), cg)) }
  # (no robust variance in four-level models or PQL fits without one: model-based only, as HLM4)
  rob <- !is.null(fit$vcov_robust)
  stat <- c(model = w(fit$vcov), robust = if (rob) w(fit$vcov_robust) else NA_real_)
  df <- nrow(C)
  ft <- if (!is.null(fit$small_sample)) c(.ss_ftest(fit$small_sample, C, g), method = fit$small_sample$method)
  htz <- if (!is.null(fit$cr2)) c(.cr2_htz(fit$cr2, C, g), method = "CR2 (HTZ)")
  structure(list(C = C, estimate = drop(C %*% g), ftest = ft, htz = htz,
                 se = sqrt(diag(C %*% fit$vcov %*% t(C))),
                 se_robust = if (rob) sqrt(diag(C %*% fit$vcov_robust %*% t(C))) else rep(NA_real_, nrow(C)),
                 chisq = stat, df = df, p = p_chisq(stat, df, compat), compat = compat),
            class = "hlm_hypothesis")
}

#' @export
print.hlm_hypothesis <- function(x, ...) {
  cat("General linear hypothesis test: C gamma = 0\n\n")
  G <- .greek()
  tab <- data.frame(contrast = apply(x$C, 1, function(r) paste0(ifelse(r[r != 0] == 1, "", paste0(r[r != 0], "*")), G$g, names(r)[r != 0], collapse = " + ")),
                    estimate = x$estimate, se = x$se, se_robust = x$se_robust)
  print(tab, row.names = FALSE, digits = 6)
  cat(sprintf("\nModel-based:  chi-square = %.6f, d.f. = %d, p-value = %s\n", x$chisq[1], x$df, .fmt_p(x$p[1], x$chisq[1], x$df, x$compat)))
  cat(sprintf("Robust:       chi-square = %.6f, d.f. = %d, p-value = %s\n", x$chisq[2], x$df, .fmt_p(x$p[2], x$chisq[2], x$df, x$compat)))
  if (!is.null(f <- x$htz))
    cat(sprintf("%-13s F = %.6f, d.f. = %d and %.2f, p-value = %s\n", "CR2 (HTZ):", f$F, as.integer(f$ndf), f$ddf, .fmt_p(f$p)))
  if (!is.null(f <- x$ftest))
    cat(sprintf("%-13s F = %.6f, d.f. = %d and %.2f, p-value = %s\n", paste0(if (f$method == "Satterthwaite") "Satterthwaite" else "Kenward-Roger", ":"),
                f$F, as.integer(f$ndf), f$ddf, .fmt_p(f$p)))
  invisible(x)
}

#' Compare two nested models by their deviances (likelihood-ratio test)
#'
#' Under REML, only models with the same fixed effects can be compared (they
#' differ only in their variance components); use full ML to compare models
#' with different fixed effects, as HLM requires.
#' @param fit1,fit0 the larger and the smaller model.
#' @export
compare_models <- function(fit1, fit0) {
  if (fit1$npar < fit0$npar) { tmp <- fit1; fit1 <- fit0; fit0 <- tmp }
  if (fit1$method != fit0$method) stop("both models must use the same estimation method")
  if (fit1$n != fit0$n) stop("the models use different numbers of level-1 units")
  if (fit1$method == "REML" && !identical(colnames(fit1$build$X), colnames(fit0$build$X)))
    stop("under REML the two models must have the same fixed effects; use estimation(method = \"ML\")")
  compat <- fit1$spec$settings$compat
  d1 <- deviance(fit1); d0 <- deviance(fit0)
  stat <- d0 - d1; df <- fit1$npar - fit0$npar
  structure(list(deviance = c(d0, d1), npar = c(fit0$npar, fit1$npar), chisq = stat, df = df,
                 p = p_chisq(stat, df, compat), compat = compat), class = "hlm_comparison")
}

#' @export
print.hlm_comparison <- function(x, ...) {
  cat(sprintf("%-16s %12s %22s\n", "Model", "Deviance", "Estimated parameters"))
  cat(sprintf("%-16s %12.6f %22d\n", "Smaller model", x$deviance[1], as.integer(x$npar[1])))
  cat(sprintf("%-16s %12.6f %22d\n", "Larger model", x$deviance[2], as.integer(x$npar[2])))
  cat(sprintf("\nchi-square = %.5f, d.f. = %d, p-value = %s\n", x$chisq, as.integer(x$df), .fmt_p(x$p, x$chisq, x$df, x$compat)))
  if (x$df >= 1 && FALSE) NULL
  invisible(x)
}
