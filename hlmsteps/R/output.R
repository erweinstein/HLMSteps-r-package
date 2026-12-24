# HLM-style output.

.lvl1name <- function(k, three) if (k == "INTRCPT") "INTRCPT1" else paste(k, "slope")
.lvl2name <- function(k) if (k == "INTRCPT") "INTRCPT2" else k
.lvl3name <- function(k) if (k == "INTRCPT") "INTRCPT3" else k

#' Deviance as reported (exact, or HLM's value when compat = TRUE)
#' @param object fitted model.
#' @param compat TRUE for HLM's printed value (see [estimation()]).
#' @param ... unused.
#' @export
deviance.hlm_fit <- function(object, compat = object$spec$settings$compat, ...) {
  d <- object$deviance
  if (compat && isTRUE(object$family %in% c("bernoulli", "binomial", "poisson"))) {
    # HLM adds a normal-likelihood constant and, for binomial outcomes, leaves out log C(n, y)
    extra <- if (identical(object$family, "binomial")) 2 * sum(lchoose(.trials(object$spec, object$build), object$build$y)) else 0
    return(d + 2 * floor(object$n / 2) * log(2 * pi) + extra)
  }
  # HMLM, HMLM2 and HLM4 print the exact deviance (no parity shortfall; HLM4 checked Nov 30 with
  # odd N, sigma^2 estimated and fixed)
  if (compat && !inherits(object, "hmlm_fit") && !inherits(object, "hlm4_fit")) {
    if (!is.null(object$vknown_logdet)) d <- d - object$vknown_logdet
    p <- if (!is.null(object$constraint)) ncol(object$constraint) else length(object$gamma)
    nn <- if (object$method == "REML") object$n - p else object$n
    if (nn %% 2 == 1) d <- d - log(2 * pi)
    # weighted FIRC (HLM2, checked Dec 3 on HSB to 1e-5): HLM's value also takes off sum_j log w2j
    # (the deviance already has q sum log w2 off, as in other weighted runs; HLM's q counts the
    # unit intercept)
    if (isTRUE(object$build$firc) && !is.null(object$weights) && identical(object$spec$levels, 2)) d <- d - sum(log(object$build$weights$w2))
  }
  d
}

#' @export
logLik.hlm_fit <- function(object, ...) {
  structure(-object$deviance / 2, df = object$npar, nobs = object$n, class = "logLik")
}

#' Fixed-effects table
#' @param fit fitted model.
#' @param robust TRUE for robust (sandwich) standard errors.
#' @export
fixed_effects <- function(fit, robust = FALSE) {
  V <- if (robust) fit$vcov_robust else fit$vcov
  ss <- if (!robust) fit$small_sample else fit$cr2
  if (!is.null(ss)) V <- ss$vcov
  se <- sqrt(diag(V)); t <- fit$gamma / se
  df <- if (robust && !is.null(fit$df_robust)) fit$df_robust else if (!is.null(ss)) ss$df else fit$df
  st <- fit$build$st; G <- .greek()
  h4 <- inherits(fit, "hlm4_fit")
  out <- data.frame(l1 = st$l1, l2 = st$l2, l3 = st$l3,
             effect = paste0(if (h4) "\u03b4" else G$g, st$label),
             coefficient = unname(fit$gamma), se = unname(se), t = unname(t), df = unname(df),
             p = p_t(unname(t), unname(df)), stringsAsFactors = FALSE)
  if (h4) out <- cbind(out[, 1:3], l4 = st$l4, out[, -(1:3)])
  if (!is.null(ss)) { attr(out, "df_method") <- if (robust) "CR2" else ss$method; attr(out, "boundary") <- isTRUE(ss$boundary) }
  if (!is.null(fit$constraint)) {
    # as in HLM: each set of equal effects once, under its first member, marked "*"
    C <- fit$constraint; inset <- rowSums(C[, colSums(C) > 1, drop = FALSE]) > 0
    out$effect[inset] <- paste0(out$effect[inset], " *")
    out <- out[.shown(fit), , drop = FALSE]
  }
  out
}

# Fixed effects shown in the output: all, or with constraints the first member of each set
.shown <- function(fit) {
  C <- fit$constraint
  if (is.null(C)) return(rep(TRUE, nrow(fit$build$st)))
  rownames(C) %in% colnames(C)
}

#' @export
coef.hlm_fit <- function(object, ...) object$gamma
#' @export
vcov.hlm_fit <- function(object, robust = FALSE, ...) if (robust) object$vcov_robust else object$vcov

#' Variance-component estimates and tests
#' @param fit fitted model.
#' @export
variance_components <- function(fit) {
  compat <- fit$spec$settings$compat
  G <- .greek()
  nonnormal <- isTRUE(fit$family %in% c("bernoulli", "binomial", "poisson", "negbin", "zip", "zinb"))
  if (inherits(fit, "hlm4_fit")) return(.h4_vc_table(fit))
  if (fit$spec$levels == 2) {
    u <- fit$unit_ols; rand <- colnames(fit$build$Z2)
    if (inherits(fit, "hmlm_fit")) rand <- colnames(fit$tau2)   # (an unrestricted HMLM model has no tau)
    tau <- diag(fit$tau2)
    out <- if (!length(rand)) data.frame(effect = character(0), sd = numeric(0), variance = numeric(0), df = numeric(0), chisq = numeric(0)) else
      data.frame(effect = paste0(vapply(rand, .lvl1name, "", FALSE), ", u", match(rand, c("INTRCPT", toupper(fit$spec$l1$var))) - 1),
                      sd = sqrt(tau), variance = tau, df = if (!is.null(u)) u$chisq_df else NA,
                      chisq = if (!is.null(u)) u$chisq else NA, stringsAsFactors = FALSE)
    out$p <- ifelse(is.na(out$chisq), NA, p_chisq(out$chisq, out$df, compat))
    if (!nonnormal) out <- rbind(out, data.frame(effect = "level-1, r", sd = sqrt(fit$sigma2), variance = fit$sigma2,
                                 df = NA, chisq = NA, p = NA))
  } else {
    t2 <- diag(fit$tau2); t3 <- diag(fit$tau3)
    P <- c("INTRCPT", toupper(fit$spec$l1$var))
    lab2 <- colnames(fit$build$Z2); lab3 <- colnames(fit$build$Z3)
    if (inherits(fit, "hmlm_fit")) lab2 <- colnames(fit$tau2)
    u <- fit$unit_ols
    out <- if (!length(lab2)) data.frame(level = numeric(0), effect = character(0), sd = numeric(0), variance = numeric(0), df = numeric(0), chisq = numeric(0)) else
      data.frame(level = 2, effect = paste0(vapply(lab2, .lvl1name, "", TRUE), ", r", match(lab2, P) - 1),
                      sd = sqrt(t2), variance = t2,
                      df = if (!is.null(u)) u$chisq_df2 else NA, chisq = if (!is.null(u)) u$chisq2 else NA,
                      stringsAsFactors = FALSE)
    if (!nonnormal) out <- rbind(out, data.frame(level = 1, effect = "level-1, e", sd = sqrt(fit$sigma2), variance = fit$sigma2, df = NA, chisq = NA))
    if (length(lab3)) {
      lab <- vapply(strsplit(lab3, "/"), function(z) paste0(if (z[1] == "INTRCPT") "INTRCPT1" else z[1], "/", if (z[2] == "INTRCPT") "INTRCPT2" else z[2]), "")
      idx <- vapply(strsplit(lab3, "/"), function(z) {
        p <- match(z[1], P) - 1; eq <- fit$spec$l2[[z[1]]]
        q <- if (z[2] == "INTRCPT") 0 else match(z[2], toupper(eq$preds)); paste0(p, q) }, "")
      out <- rbind(out, data.frame(level = 3, effect = paste0(lab, ", u", idx), sd = sqrt(t3), variance = t3,
                                   df = if (!is.null(u)) u$chisq_df3 else NA, chisq = if (!is.null(u)) u$chisq3 else NA))
    }
    out$p <- ifelse(is.na(out$chisq), NA, p_chisq(out$chisq, out$df, compat))
  }
  rownames(out) <- NULL
  out
}

#' @export
summary.hlm_fit <- function(object, full = FALSE, ...) {
  two_lin <- object$spec$levels == 2 && identical(object$spec$settings$family, "normal") && is.null(object$hetero) && is.null(object$weights)
  ex <- if (object$spec$levels == 2 && any(vapply(object$spec$l2, function(eq) length(eq$explore) > 0, TRUE)))
    tryCatch(exploratory(object), error = function(e) NULL)
  structure(list(fit = object, fixed = fixed_effects(object), robust = if (!is.null(object$vcov_robust)) fixed_effects(object, TRUE),
                 vc = variance_components(object), deviance = deviance(object),
                 least_squares = if (full && two_lin) least_squares(object), exploratory = ex, full = full), class = "summary_hlm_fit")
}

#' Print a fitted model in HLM's layout
#' @param x fitted model.
#' @param full TRUE to add what HLM prints with full output: the first units'
#'   OLS regressions and the least-squares tables (two-level linear models).
#' @param ... unused.
#' @export
print.hlm_fit <- function(x, full = FALSE, ...) { print(summary(x, full = full), ...); .print_boundary(x); invisible(x) }

.print_fixed <- function(tab, three, title, compat) {
  G <- .greek()
  cat("\n", title, "\n\n", sep = "")
  dfm <- attr(tab, "df_method")
  hdr <- sprintf("%-34s %12s %12s %9s %8s %8s", "Fixed Effect", "Coefficient", "Standard", "t-ratio", switch(.or(dfm, ""), Satterthwaite = , CR2 = "Satt.", "Kenward-Roger" = "K-R", "Approx."), "p-value")
  cat(hdr, "\n", sprintf("%-34s %12s %12s %9s %8s %8s", "", "", "error", "", "d.f.", ""), "\n", sep = "")
  prev1 <- ""; prev2 <- ""
  for (i in seq_len(nrow(tab))) {
    star <- endsWith(tab$effect[i], " *"); eff <- sub(" \\*$", "", tab$effect[i])
    p <- as.integer(substr(sub(".*?(\\d+)$", "\\1", eff), 1, 1))
    if (tab$l1[i] != prev1) {
      cat(sprintf("For %s, %s%d\n", .lvl1name(tab$l1[i], three), if (three) G$p else G$b, p)); prev1 <- tab$l1[i]; prev2 <- ""
    }
    lab <- paste0(substr(sub(".*?(\\d+)$", "\\1", eff), 1, 10), if (star) " *" else "")
    if (three && tab$l2[i] != prev2) {
      cat(sprintf("    For %s, %s%s\n", .lvl2name(tab$l2[i]), G$b, substr(lab, 1, 2))); prev2 <- tab$l2[i]
    }
    name <- if (three) .lvl3name(tab$l3[i]) else .lvl2name(tab$l2[i])
    left <- sprintf("%s%s, %s%s", if (three) "        " else "    ", name, G$g, lab)
    cat(sprintf("%s %12s %12s %9s %8s %8s\n", format(left, width = 34), .fmt(tab$coefficient[i]), .fmt(tab$se[i]),
                formatC(tab$t[i], format = "f", digits = 3), if (is.null(dfm)) as.character(as.integer(tab$df[i])) else formatC(tab$df[i], format = "f", digits = 2),
                .fmt_p(tab$p[i])))
  }
  if (identical(dfm, "Satterthwaite")) cat("Satterthwaite's d.f. (Satterthwaite, 1946; as lmerTest computes them), in place of HLM's approximate d.f.\n")
  if (identical(dfm, "Kenward-Roger")) cat("Kenward and Roger's (1997) adjusted standard errors and d.f. (as pbkrtest computes them), in place of HLM's approximate d.f.\n")
  if (identical(dfm, "CR2")) cat("Bias-reduced (CR2) robust standard errors with Satterthwaite d.f. (Bell & McCaffrey, 2002; as clubSandwich computes them),\nin place of HLM's robust standard errors and approximate d.f.\n")
  if (isTRUE(attr(tab, "boundary")))
    cat("Tau is singular (a variance at zero or a correlation at +-1), so these d.f. are rough: on the boundary they depend on\nhow the variance components are parameterized (here, their variances and covariances, as Kenward and Roger's).\n")
  if (any(endsWith(tab$effect, " *"))) cat('The "*" gammas have been constrained (each set is shown under its first member).\n')
}

#' @export
print.summary_hlm_fit <- function(x, ...) {
  fit <- x$fit; spec <- fit$spec; three <- spec$levels == 3; G <- .greek()
  compat <- spec$settings$compat
  cat("Method of estimation:", .method_label(if (!is.null(fit$settings)) fit$settings else spec$settings), "\n")
  cat("Level-1 units:", fit$n, "   Level-2 units:", fit$J, if (three) paste("   Level-3 units:", fit$K), "\n")
  if (fit$build$n_dropped) cat(fit$build$n_dropped, "level-1 records with missing values were left out of this analysis.\n")
  if (!is.null(fit$weights)) {
    w <- fit$weights
    cat("Weighting: level 1:", if (is.null(w$level1)) "none" else toupper(w$level1),
        "  level 2:", if (is.null(w$level2)) "none" else toupper(w$level2),
        if (three) paste("  level 3:", if (is.null(w$level3)) "none" else toupper(w$level3)),
        "  normalized:", if (w$normalize) "yes" else "no",
        if (three) "\n" else "\n(HLM prints only the robust standard errors for weighted runs.)\n")
  }
  cat("\n"); cat(.equations(spec), sep = "\n")
  if (!is.null(x$least_squares)) {
    u <- fit$unit_ols; n10 <- min(10, nrow(u$beta))
    cat("\nLevel-1 OLS regressions (first ", n10, " level-2 units)\n", sprintf("%-14s", "Level-2 Unit"),
        paste(sprintf("%14s", vapply(colnames(u$beta), .lvl1name, "", FALSE)), collapse = ""), "\n", sep = "")
    ids <- fit$build$u2[[spec$data$id2]]
    for (j in seq_len(n10)) cat(sprintf("%-14s", ids[j]), paste(sprintf("%14.5f", u$beta[j, ]), collapse = ""), "\n", sep = "")
    cat("\n"); print(x$least_squares)
  }
  if (!is.na(fit$sigma2)) cat("\n", G$s, " = ", formatC(fit$sigma2, format = "f", digits = 5), "\n", sep = "")
  se <- fit$se_tau
  if (!is.null(se) && isTRUE(!is.na(se$sigma2))) cat("Standard error of ", G$s, " = ", formatC(se$sigma2, format = "f", digits = 5), "\n", sep = "")
  pt <- function(Tm, name) {
    if (!length(Tm)) return()
    cat("\n", name, "\n", sep = "")
    lab <- rownames(Tm)
    for (i in seq_len(nrow(Tm))) cat(sprintf("  %-22s", lab[i]), paste(formatC(Tm[i, ], format = "f", digits = 5, width = 11), collapse = ""), "\n", sep = "")
    if (nrow(Tm) > 1) {
      cat("\n", name, " (as correlations)\n", sep = "")
      Cm <- suppressWarnings(stats::cov2cor(Tm))
      for (i in seq_len(nrow(Cm))) cat(sprintf("  %-22s", lab[i]), paste(formatC(Cm[i, ], format = "f", digits = 3, width = 8), collapse = ""), "\n", sep = "")
    }
  }
  nm2 <- function(v) vapply(v, function(k) .lvl1name(k, three), "")
  T2 <- fit$tau2; rownames(T2) <- colnames(T2) <- nm2(rownames(T2))
  pt(T2, if (three) paste(G$t, G$p) else G$t)
  # (no heading without a tau, e.g. FIRC with no random slope; printed empty until Dec 3, 2026)
  if (!is.null(se) && length(se$tau2)) { S <- se$tau2; dimnames(S) <- dimnames(T2); cat("\nStandard errors of ", if (three) paste(G$t, G$p) else G$t, "\n", sep = "")
    for (i in seq_len(nrow(S))) cat(sprintf("  %-22s", rownames(S)[i]), paste(formatC(S[i, ], format = "f", digits = 5, width = 11), collapse = ""), "\n", sep = "") }
  gsr <- isTRUE(spec$settings$ci_gridsearch) && !three && nrow(fit$tau2) == 1
  ci <- if (!three) tryCatch(.tau_ci(fit, isTRUE(spec$settings$compat), ns_rule = isTRUE(spec$settings$compat) && !gsr), error = function(e) NULL) else NULL
  if (!is.null(ci)) {
    cat("\nApproximate confidence intervals of tau variances\n")
    v <- ci$variance
    for (i in seq_len(nrow(v))) {
      nm <- if (v$effect[i] == "INTRCPT") "INTRCPT1" else v$effect[i]
      if (v$ns[i]) cat(" ", nm, ": NS\n", sep = "") else if (!is.na(v$lower[i])) cat(sprintf(" %s: (%.3f,%.3f)\n", nm, v$lower[i], v$upper[i]))
    }
    if (nrow(v) > 1) {
      cat("\nConfidence intervals of ", G$t, " correlations\n", sep = "")
      for (i in seq_len(nrow(v))) cat(sprintf("  %-22s", nm2(v$effect[i])),
        paste(sprintf("(%6.3f,%6.3f)", ci$cor_lower[i, ], ci$cor_upper[i, ]), collapse = " "), "\n", sep = "")
    }
  }
  if (isTRUE(spec$settings$ci_gridsearch) && !three) {
    g <- tryCatch(.tau_gridsearch(fit, isTRUE(spec$settings$compat)), error = function(e) NULL)
    cat("\nGrid search confidence intervals of tau variances\n")
    if (is.null(g)) cat(" (computed for a two-level linear model with one random coefficient only)\n")
    else cat(sprintf(" %s: (%.3f,%.3f)\n", if (g$effect == "INTRCPT") "INTRCPT1" else g$effect, g$lower, g$upper))
  }
  lab3 <- function(v) vapply(strsplit(as.character(v), "/"), function(z) paste0(if (z[1] == "INTRCPT") "INTRCPT1" else z[1], "/", if (z[2] == "INTRCPT") "INTRCPT2" else z[2]), "")
  # (three-level FIRC with no other level-3 random effect: no tau beta to print)
  if (three && length(fit$tau3)) { T3 <- fit$tau3; rownames(T3) <- colnames(T3) <- lab3(rownames(T3)); pt(T3, paste(G$t, G$b))
    if (!is.null(se) && length(se$tau3)) { S <- se$tau3; dimnames(S) <- dimnames(T3); cat("\nStandard errors of ", G$t, " ", G$b, "\n", sep = "")
      for (i in seq_len(nrow(S))) cat(sprintf("  %-22s", rownames(S)[i]), paste(formatC(S[i, ], format = "f", digits = 5, width = 11), collapse = ""), "\n", sep = "") } }
  u <- fit$unit_ols
  if (three && !is.null(u)) {
    cat("\nRandom level-1 coefficient   Reliability estimate\n")
    for (k in names(u$reliability2)) cat(sprintf("  %-28s %8.3f\n", nm2(k), u$reliability2[[k]]))
    if (length(u$reliability3)) {
      cat("\nRandom level-2 coefficient   Reliability estimate\n")
      for (k in names(u$reliability3)) cat(sprintf("  %-28s %8.3f\n", lab3(k), u$reliability3[[k]]))
    }
  }
  if (!three && !is.null(u)) {
    cat("\nRandom level-1 coefficient   Reliability estimate\n")
    for (k in names(u$reliability)) cat(sprintf("  %-28s %8.3f\n", nm2(k), u$reliability[[k]]))
    if (u$n_suff < fit$J) cat("  (based on the", u$n_suff, "of", fit$J, "units that had sufficient data for computation)\n")
  }
  if (!is.na(x$deviance)) {
    if (!is.null(fit$hetero)) {
    h <- fit$hetero
    # (both deviances as printed: with compat = TRUE, HLM's parity shortfall on both; until
    # Dec 4, 2026 only the heterogeneous model's had it)
    cat("\nModel for level-1 variance: log(", G$s, ") = ", paste0("a", seq_along(h$coef) - 1, c("", paste0("*", names(h$coef)[-1])), collapse = " + "), "\n", sep = "")
    for (k in seq_along(h$coef)) cat(sprintf("  %-12s a%d  %10.5f  SE %9.6f  z %8.3f  p %s\n", names(h$coef)[k], k - 1, h$coef[k], h$se[k], h$z[k], .fmt_p(h$p[k])))
    cat(sprintf("\nTest of homogeneity of level-1 variance\n  Homogeneous %s: deviance %.5f (%d parameters)\n  Heterogeneous %s: deviance %.5f (%d parameters)\n  chi-square = %.5f, d.f. = %d, p-value = %s\n",
                G$s, h$deviance_hom - (fit$deviance - x$deviance), as.integer(h$npar_hom), G$s, x$deviance, as.integer(fit$npar), h$chisq, as.integer(h$df), .fmt_p(h$p_hom)))
  }
  cat("\nDeviance =", formatC(x$deviance, format = "f", digits = 6), "\n")
    cat("Number of estimated parameters =", fit$npar, "\n")
  } else if (!is.null(fit$combined)) {
    if (!is.null(fit$hetero)) {
      # averaged coefficients (hlm_combine()); no test of homogeneity
      h <- fit$hetero
      cat("\nModel for level-1 variance: log(", G$s, ") = ", paste0("a", seq_along(h$coef) - 1, c("", paste0("*", names(h$coef)[-1])), collapse = " + "), "\n", sep = "")
      for (k in seq_along(h$coef)) cat(sprintf("  %-12s a%d  %10.5f  SE %9.6f  z %8.3f  p %s\n", names(h$coef)[k], k - 1, h$coef[k], h$se[k], h$z[k], .fmt_p(h$p[k])))
    }
    if (isTRUE(fit$combined$imputed_data)) cat("\nThe averaged results for this run over", fit$combined$M, "imputed data sets\n")
    else cat("\nThe averaged results for this run over", fit$combined$M, "data sets or plausible values (",
        paste(toupper(fit$combined$outcomes), collapse = ", "), ")\n")
    cat("(Standard errors by Rubin's rules; no deviance is given for averaged results.)\n")
  } else cat("\n(PQL gives no deviance: its likelihood is only approximate. Use estimation(method = \"AGQ\") for deviance tests.)\n")
  .print_fixed(x$fixed, three, "Final estimation of fixed effects:", compat)
  if (!is.null(x$robust)) {
    .print_fixed(x$robust, three, "Final estimation of fixed effects (with robust standard errors):", compat)
    # HLM 8.2 adds this when any d.f. is below 20 (checked Nov 29: 19 gives it, 20 doesn't)
    if (is.null(fit$cr2) && any(x$robust$df < 20, na.rm = TRUE))
      cat("\nThe robust standard errors are appropriate for datasets having a moderate to large number\nof level-2 units. These data do not meet this criterion.\n")
  }
  if (!is.null(fit$fmi)) {
    cat("\nFraction of missing information", if (!is.null(fit$fmi_robust)) "(model-based, robust)", "\n")
    for (k in seq_along(fit$fmi)) cat(sprintf("    %s %10.5f%s\n", format(x$fixed$effect[k], width = 10), fit$fmi[k],
                                              if (!is.null(fit$fmi_robust)) sprintf(" %10.5f", fit$fmi_robust[k]) else ""))
    fv <- fit$fmi_vc
    if (!is.null(fv$sigma2)) cat(sprintf("    %s %10.5f\n", format(G$s, width = 10), fv$sigma2))
    if (!is.null(fv$tau2)) for (i in seq_len(nrow(fv$tau2))) cat(sprintf("    %s %10.5f\n", format(paste0(G$t, "(", rownames(fit$tau2)[i], ")"), width = 10), fv$tau2[i, i]))
  }
  if (!is.null(fit$population_average)) {
    pa <- fit$population_average; tmp <- fit; tmp$gamma <- pa$gamma; tmp$vcov <- pa$vcov; tmp$vcov_robust <- pa$vcov_robust
    if (isTRUE(pa$marginal)) {
      .print_fixed(fixed_effects(tmp), three, "Population-average model, marginalized from the unit-specific estimates (Hedeker et al., 2018):", compat)
      cat("Each case's mean over the random effects (", pa$points, "-point Gauss-Hermite quadrature per random effect), its ",
          if (isTRUE(fit$family %in% c("bernoulli", "binomial"))) "logit" else "log", " regressed on the predictors;\ndelta-method standard errors.\n", sep = "")
    } else {
      if (!is.null(pa$sigma2)) cat("\nPopulation-average model: sigma^2 = ", formatC(pa$sigma2, format = "f", digits = 5), "\n", sep = "")
      .print_fixed(fixed_effects(tmp), three, "Population-average model: final estimation of fixed effects", compat)
      .print_fixed(fixed_effects(tmp, TRUE), three, "Population-average model (with robust standard errors)", compat)
    }
  }
  if (isTRUE(fit$family %in% c("bernoulli", "binomial", "poisson", "negbin", "zip", "zinb"))) {
    cat(if (fit$family %in% c("poisson", "negbin", "zip", "zinb")) "\nEvent-rate ratios" else "\nOdds ratios", "(unit-specific model): exp(coefficient)\n")
    or <- data.frame(effect = x$fixed$effect, odds_ratio = exp(x$fixed$coefficient),
                     lower95 = exp(x$fixed$coefficient - stats::qt(0.975, x$fixed$df) * x$fixed$se),
                     upper95 = exp(x$fixed$coefficient + stats::qt(0.975, x$fixed$df) * x$fixed$se))
    for (i in seq_len(nrow(or))) cat(sprintf("    %s %10.6f   (%.3f, %.3f)\n", format(or$effect[i], width = 10), or$odds_ratio[i], or$lower95[i], or$upper95[i]))
  }
  if (inherits(fit, "hlm_count_fit")) .count_print(fit)
  vc <- x$vc
  cat("\nFinal estimation of variance components\n\n")
  cat(sprintf("%-28s %10s %12s %7s %12s %8s\n", "Random Effect", "Standard", "Variance", "d.f.", "chi-square", "p-value"))
  cat(sprintf("%-28s %10s %12s\n", "", "Deviation", "Component"))
  for (i in seq_len(nrow(vc))) {
    cat(sprintf("%-28s %10s %12s", vc$effect[i], formatC(vc$sd[i], format = "f", digits = 5), formatC(vc$variance[i], format = "f", digits = 5)))
    if (!is.na(vc$chisq[i])) cat(sprintf(" %7d %12s %8s", as.integer(vc$df[i]), formatC(vc$chisq[i], format = "f", digits = 5),
                                         .fmt_p(vc$p[i], vc$chisq[i], vc$df[i], compat)))
    cat("\n")
  }
  if (isTRUE(fit$build$firc3)) cat("The fixed level-3 intercepts are not tabulated here.\n")
  else if (isTRUE(fit$build$firc)) cat("The fixed level-2 intercepts are not tabulated here.\n")
  if (!is.null(fit$spatial)) {
    spf <- fit$spatial; tmp <- fit; tmp$gamma <- spf$gamma; tmp$vcov <- spf$vcov; tmp$constraint <- NULL
    cat("\nHLM with spatial dependence (b0 = rho W b0 + u, W row-standardized)\n\n")
    cat(G$s, " = ", formatC(spf$sigma2, format = "f", digits = 5), "\n", G$t, " (INTRCPT1) = ", formatC(spf$tau, format = "f", digits = 5),
        "\nrho (INTRCPT1) = ", formatC(spf$rho, format = "f", digits = 5), "\n", sep = "")
    .print_fixed(fixed_effects(tmp), FALSE, "Final estimation of fixed effects (spatial model):", compat)
    dsp <- spf$deviance; if (compat && fit$n %% 2 == 1) dsp <- dsp - log(2 * pi)
    cat("\nDeviance = ", formatC(dsp, format = "f", digits = 6), "\nNumber of estimated parameters = ", spf$npar, "\n", sep = "")
    cat("\nRegular HLM vs. HLM with spatial dependence: chi-square = ", formatC(spf$chisq, format = "f", digits = 5),
        ", d.f. = 1, p = ", .fmt_p(spf$p, spf$chisq, 1, compat), "\n", sep = "")
    cat("Average level-2 variance = ", formatC(spf$avg_var, format = "f", digits = 6), "\nAverage level-2 covariance = ",
        formatC(if (compat) spf$avg_cov_hlm else spf$avg_cov, format = "f", digits = 6),
        if (!compat) " (HLM prints twice this)" else "", "\n", sep = "")
  }
  if (!is.null(x$exploratory)) print(x$exploratory)
  ii <- iteration_info(fit); if (!is.null(ii)) cat("\n", ii$text, "\n", sep = "")
  if (!fit$converged) cat("\nWARNING: the optimizer reported a convergence problem.\n")
  invisible(x)
}
