# Latent variable regression (HLM2's "LVR:"; manual section 11.1): regress
# one randomly varying level-1 coefficient on others, using the estimated
# tau, and compare each fixed effect in its level-2 equation before and
# after adjusting for them.

#' Latent variable regression among random coefficients
#'
#' With pi = Gamma W + u and Cov(u) = T, the regression of the outcome
#' coefficient on the predictor coefficient(s), given the level-2 predictors,
#' has slope(s) alpha = T_op T_pp^-1, adjusted fixed effects
#' gamma*_o = gamma_o - alpha gamma_p (a level-2 predictor missing from the
#' predictor's equation counts as 0 there), and residual variance
#' T_oo - T_op T_pp^-1 T_po. Standard errors by the delta method from the
#' covariance of the fixed effects and the inverse information for the
#' variance components (full ML, as HLM requires). Matches HLM2's and HLM3's
#' "Latent Variable Regression Results" (see the package tests). For the
#' intercept's "difference" HLM prints the SE of gamma_o0 + alpha gamma_p0
#' rather than of alpha gamma_p0; that value is in `se_difference_hlm` and is
#' printed when the model was set up with `compat = TRUE`. p-values use the outcome
#' equation's d.f., as HLM's do.
#' @param fit a two-level linear model fitted by full ML.
#' @param predictor random coefficient(s) used as predictors ("intercept" or
#'   level-1 names). In three-level models these are level-2 coefficients that
#'   vary randomly at level 3, as in HLM3's LVR-BETA: "year" or "year/intercept"
#'   for beta_10, "intercept/lowinc" for a level-2 predictor's coefficient.
#' @param outcome the random coefficient used as the outcome (same form).
#' @return a list with `coefficients` (estimate, SE, t, p), `comparison`
#'   (original, adjusted, difference and its SE) and `residual_variance`.
#' @export
latent_regression <- function(fit, predictor = "intercept", outcome) {
  spec <- fit$spec; three <- isTRUE(spec$levels == 3)
  # (until Dec 4, 2026 a four-level fit was refused as not fitted by full ML)
  if (inherits(fit, "hlm4_fit")) stop("latent variable regression is available for two- and three-level models (as in HLM2 and HLM3)")
  if (fit$method != "ML" || is.null(fit$se_tau$cov)) stop("latent variable regression needs a linear model fitted by full ML (as in HLM)")
  # three-level models: HLM3 regresses level-2 coefficients (beta's, random at level 3) on each other
  key3 <- function(z) { pz <- strsplit(z, "/")[[1]]; k1 <- .coef_key(spec, pz[1])
    k2 <- if (length(pz) < 2 || tolower(pz[2]) %in% c("intercept", "intrcpt", "intrcpt2")) "INTRCPT" else toupper(pz[2]); paste0(k1, "/", k2) }
  key <- if (three) key3 else function(z) .coef_key(spec, z)
  pk <- vapply(predictor, key, ""); ok <- key(outcome)
  Tfit <- if (three) fit$tau3 else fit$tau2; ttype <- if (three) "t3" else "t2"
  rand <- colnames(Tfit)
  if (!all(c(pk, ok) %in% rand)) stop("predictor and outcome must be randomly varying coefficients", if (three) " at level 3 (HLM3's LVR-BETA)" else "")
  st <- fit$build$st; g <- fit$gamma; pars <- fit$se_tau$pars; q <- length(rand)
  stkey <- if (three) paste0(st$l1, "/", st$l2) else st$l1
  ocols <- which(stkey == ok); terms <- if (three) st$l3[ocols] else st$l2[ocols]
  h <- function(gv, th) {
    Tm <- matrix(0, q, q); k <- 0
    for (pp in pars) { k <- k + 1; if (identical(pp$type, ttype)) { Tm[pp$a, pp$c] <- th[k]; Tm[pp$c, pp$a] <- th[k] } }
    io <- match(ok, rand); ip <- match(pk, rand)
    alpha <- drop(Tm[io, ip, drop = FALSE] %*% solve(Tm[ip, ip, drop = FALSE]))
    gp <- vapply(terms, function(t) vapply(pk, function(p) { c <- which(stkey == p & (if (three) st$l3 else st$l2) == t); if (length(c)) gv[c] else 0 }, 1), numeric(length(pk)))
    gp <- matrix(gp, nrow = length(pk))
    diff <- drop(alpha %*% gp)
    c(alpha, gv[ocols] - diff, diff, Tm[io, io] - drop(Tm[io, ip, drop = FALSE] %*% solve(Tm[ip, ip, drop = FALSE], Tm[ip, io])))
  }
  th <- if (!is.null(fit$se_tau$values)) fit$se_tau$values else   # HMLM: its natural parameters
    vapply(pars, function(pp) switch(pp$type, s2 = fit$sigma2, t2 = fit$tau2[pp$a, pp$c], t3 = fit$tau3[pp$a, pp$c]), 1)
  est <- h(g, th)
  Vfull <- rbind(cbind(fit$vcov, matrix(0, length(g), length(th))), cbind(matrix(0, length(th), length(g)), fit$se_tau$cov))
  x0 <- c(g, th); eps <- 1e-6 * pmax(1, abs(x0))
  Jm <- vapply(seq_along(x0), function(k) { e <- replace(numeric(length(x0)), k, eps[k])
    (h((x0 + e)[seq_along(g)], (x0 + e)[-seq_along(g)]) - h((x0 - e)[seq_along(g)], (x0 - e)[-seq_along(g)])) / (2 * eps[k]) }, numeric(length(est)))
  se <- sqrt(pmax(diag(Jm %*% Vfull %*% t(Jm)), 0))
  na <- length(pk); nt <- length(terms)
  nm1 <- function(k) if (three) { z <- strsplit(k, "/")[[1]]; paste0(.lvl1name(z[1], TRUE), "/", .lvl2name(z[2])) } else .lvl1name(k, FALSE)
  lab_p <- vapply(pk, nm1, "")
  lab_t <- vapply(terms, if (three) .lvl3name else .lvl2name, "")
  coefs <- data.frame(predictor = c(lab_t, lab_p), estimate = c(est[na + seq_len(nt)], est[seq_len(na)]),
                      se = c(se[na + seq_len(nt)], se[seq_len(na)]), stringsAsFactors = FALSE)
  coefs$t <- coefs$estimate / coefs$se; coefs$df <- unname(fit$df[ocols[1]]); coefs$p <- p_t(coefs$t, coefs$df)
  # HLM's SE for the intercept's difference is that of gamma_o0 + alpha gamma_p0, i.e. it adds
  # Var(gamma_o0) + 2 alpha Cov(gamma_p0, gamma_o0) (reproduced on HLM2 and HLM3 runs)
  se_hlm <- se[na + nt + seq_len(nt)]
  i0 <- which(terms == "INTRCPT")
  # (HMLM prints the exact SE: checked on its heterogeneous model, Nov 15)
  if (length(i0) && length(pk) == 1 && !inherits(fit, "hmlm_fit")) {
    c0 <- which(stkey == pk & (if (three) st$l3 else st$l2) == "INTRCPT"); co <- ocols[i0]
    if (length(c0)) se_hlm[i0] <- sqrt(se_hlm[i0]^2 + fit$vcov[co, co] + 2 * est[1] * fit$vcov[c0, co])
  }
  comp <- data.frame(predictor = lab_t, original = unname(g[ocols]), adjusted = est[na + seq_len(nt)],
                     difference = est[na + nt + seq_len(nt)], se_difference = se[na + nt + seq_len(nt)],
                     se_difference_hlm = se_hlm, stringsAsFactors = FALSE)
  structure(list(outcome = ok, outcome_label = nm1(ok), predictor = pk, compat = isTRUE(spec$settings$compat), coefficients = coefs, comparison = comp, residual_variance = est[length(est)]),
            class = "hlm_lvr")
}

#' @export
print.hlm_lvr <- function(x, ...) {
  cat("\nLatent Variable Regression Results (outcome:", x$outcome_label, ")\n\n")
  cf <- x$coefficients
  cat(sprintf("  %-22s %12s %12s %9s %9s\n", "Predictor", "Coefficient", "Std. error", "t-ratio", "p-value"))
  for (i in seq_len(nrow(cf))) cat(sprintf("  %-22s %12.6f %12.6f %9.3f %9.3f\n", cf$predictor[i], cf$estimate[i], cf$se[i], cf$t[i], cf$p[i]))
  cat("\nComparison of original and adjusted coefficients\n")
  cm <- x$comparison
  cat(sprintf("  %-22s %10s %10s %11s %11s\n", "Predictor", "Original", "Adjusted", "Difference", "SE (diff.)"))
  compat <- isTRUE(x$compat)
  for (i in seq_len(nrow(cm))) cat(sprintf("  %-22s %10.5f %10.5f %11.5f %11.6f\n", cm$predictor[i], cm$original[i], cm$adjusted[i], cm$difference[i],
                                           if (compat) cm$se_difference_hlm[i] else cm$se_difference[i]))
  if (!compat && any(abs(cm$se_difference_hlm - cm$se_difference) > 1e-12))
    cat("  (HLM prints a larger SE for the intercept's difference: that of gamma_o0 + alpha*gamma_p0; see se_difference_hlm.)\n")
  cat(sprintf("\nVar(u*) = %.5f\n", x$residual_variance))
  invisible(x)
}
