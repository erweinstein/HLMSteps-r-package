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
#' variance components (full ML, as HLM requires). Matches HLM2's
#' "Latent Variable Regression Results" (HSB; see the package tests), except
#' that HLM's SE of the intercept's "difference" is not reproduced (the
#' difference for a level-2 predictor is). p-values use the outcome
#' equation's d.f., as HLM's do.
#' @param fit a two-level linear model fitted by full ML.
#' @param predictor random coefficient(s) used as predictors ("intercept" or level-1 names).
#' @param outcome the random coefficient used as the outcome.
#' @return a list with `coefficients` (estimate, SE, t, p), `comparison`
#'   (original, adjusted, difference and its SE) and `residual_variance`.
#' @export
latent_regression <- function(fit, predictor = "intercept", outcome) {
  spec <- fit$spec
  if (spec$levels != 2 || fit$method != "ML" || is.null(fit$se_tau$cov)) stop("latent variable regression needs a two-level linear model fitted by full ML (as in HLM)")
  pk <- vapply(predictor, function(k) .coef_key(spec, k), ""); ok <- .coef_key(spec, outcome)
  rand <- colnames(fit$tau2)
  if (!all(c(pk, ok) %in% rand)) stop("predictor and outcome must be randomly varying coefficients")
  st <- fit$build$st; g <- fit$gamma; pars <- fit$se_tau$pars; q <- length(rand)
  ocols <- which(st$l1 == ok); terms <- st$l2[ocols]
  h <- function(gv, th) {
    Tm <- matrix(0, q, q); k <- 0
    for (pp in pars) { k <- k + 1; if (!identical(pp$type, "s2")) { Tm[pp$a, pp$c] <- th[k]; Tm[pp$c, pp$a] <- th[k] } }
    io <- match(ok, rand); ip <- match(pk, rand)
    alpha <- drop(Tm[io, ip, drop = FALSE] %*% solve(Tm[ip, ip, drop = FALSE]))
    gp <- vapply(terms, function(t) vapply(pk, function(p) { c <- which(st$l1 == p & st$l2 == t); if (length(c)) gv[c] else 0 }, 1), numeric(length(pk)))
    gp <- matrix(gp, nrow = length(pk))
    diff <- drop(alpha %*% gp)
    c(alpha, gv[ocols] - diff, diff, Tm[io, io] - drop(Tm[io, ip, drop = FALSE] %*% solve(Tm[ip, ip, drop = FALSE], Tm[ip, io])))
  }
  th <- vapply(pars, function(pp) if (identical(pp$type, "s2")) fit$sigma2 else fit$tau2[pp$a, pp$c], 1)
  est <- h(g, th)
  Vfull <- rbind(cbind(fit$vcov, matrix(0, length(g), length(th))), cbind(matrix(0, length(th), length(g)), fit$se_tau$cov))
  x0 <- c(g, th); eps <- 1e-6 * pmax(1, abs(x0))
  Jm <- vapply(seq_along(x0), function(k) { e <- replace(numeric(length(x0)), k, eps[k])
    (h((x0 + e)[seq_along(g)], (x0 + e)[-seq_along(g)]) - h((x0 - e)[seq_along(g)], (x0 - e)[-seq_along(g)])) / (2 * eps[k]) }, numeric(length(est)))
  se <- sqrt(pmax(diag(Jm %*% Vfull %*% t(Jm)), 0))
  na <- length(pk); nt <- length(terms)
  lab_p <- vapply(pk, function(k) .lvl1name(k, FALSE), "")
  coefs <- data.frame(predictor = c(vapply(terms, .lvl2name, ""), lab_p), estimate = c(est[na + seq_len(nt)], est[seq_len(na)]),
                      se = c(se[na + seq_len(nt)], se[seq_len(na)]), stringsAsFactors = FALSE)
  coefs$t <- coefs$estimate / coefs$se; coefs$df <- unname(fit$df[ocols[1]]); coefs$p <- p_t(coefs$t, coefs$df)
  comp <- data.frame(predictor = vapply(terms, .lvl2name, ""), original = unname(g[ocols]), adjusted = est[na + seq_len(nt)],
                     difference = est[na + nt + seq_len(nt)], se_difference = se[na + nt + seq_len(nt)], stringsAsFactors = FALSE)
  structure(list(outcome = ok, predictor = pk, coefficients = coefs, comparison = comp, residual_variance = est[length(est)]),
            class = "hlm_lvr")
}

#' @export
print.hlm_lvr <- function(x, ...) {
  cat("\nLatent Variable Regression Results (outcome:", .lvl1name(x$outcome, FALSE), ")\n\n")
  cf <- x$coefficients
  cat(sprintf("  %-22s %12s %12s %9s %9s\n", "Predictor", "Coefficient", "Std. error", "t-ratio", "p-value"))
  for (i in seq_len(nrow(cf))) cat(sprintf("  %-22s %12.6f %12.6f %9.3f %9.3f\n", cf$predictor[i], cf$estimate[i], cf$se[i], cf$t[i], cf$p[i]))
  cat("\nComparison of original and adjusted coefficients\n")
  cm <- x$comparison
  cat(sprintf("  %-22s %10s %10s %11s %11s\n", "Predictor", "Original", "Adjusted", "Difference", "SE (diff.)"))
  for (i in seq_len(nrow(cm))) cat(sprintf("  %-22s %10.5f %10.5f %11.5f %11.6f\n", cm$predictor[i], cm$original[i], cm$adjusted[i], cm$difference[i], cm$se_difference[i]))
  cat(sprintf("\nVar(u*) = %.5f\n", x$residual_variance))
  invisible(x)
}
