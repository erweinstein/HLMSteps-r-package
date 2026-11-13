# Confidence intervals for the level-2 variances and correlations, as HLM2 prints
# them under full ML ("Approximate confidence intervals of tau variances" and
# "Confidence intervals of tau correlations"). Decompiled from hlm2.exe (functions
# 0x140079a60 and 0x14007a0d4) and checked against HLM2 8.2 output.
#
# Default (exact) versions:
#   variance:     tau * exp(-/+ t * SE(tau) / tau), a log-scale interval
#   correlation:  Fisher z = atanh(r) -/+ t * SE(z), SE(z) by the delta method,
#                 Var(z) = g' S g / (1 - r^2)^2, g = dr/d(tau_ii, tau_ij, tau_jj)
# with t the 0.975 quantile of t on J - (number of gammas in the equation) d.f.
# (the smaller of the two for a correlation), S the covariance of the tau estimates.
#
# HLM 8.2 (compat = TRUE) differs:
#   - t is the smallest value on a 0.001 grid from 1.960 to 2.500 whose two-sided
#     p-value is below 0.05 (tables for d.f. <= 5, 1.96 above 2,500 d.f.);
#   - the variance's upper limit is capped at tau_1 + 2 SE(tau_1) of the FIRST random
#     coefficient (or tau_1 / reliability when tau_1 < 2 SE(tau_1)), for every
#     coefficient;
#   - "NS" is printed instead of an interval when the variance's chi-square test is
#     not significant at 0.05 (or the statistic is below its d.f.);
#   - the correlation's gradient swaps the two diagonal terms, leaves out the square
#     root in d r / d tau_ij, and Var(z) = g' S g r^2 / (1 - r)^4. The intervals are
#     therefore far too narrow for small correlations and (-1, 1) for large ones.

.t_hlm <- function(df) {
  tab <- c(12.7062, 4.303, 3.182, 2.776, 2.571)
  if (df <= 0) return(NA_real_)
  if (df <= 5) return(tab[df])
  if (df > 2500) return(1.96)
  g <- seq(1960, 2499) / 1000; p <- 2 * stats::pt(-g, df); i <- which(p < 0.05)
  if (length(i)) g[i[1]] else 1.96
}

.tau_ci <- function(fit, compat = FALSE) {
  se <- fit$se_tau; T <- fit$tau2
  if (is.null(se) || is.null(T) || !length(T) || !is.null(fit$build$g3)) return(NULL)
  q <- nrow(T); S <- se$tau2; st <- fit$build$st; J <- max(fit$build$g2)
  keys <- rownames(T)
  ncoef <- vapply(keys, function(k) sum(st$l1 == k), 1)
  df <- J - ncoef
  tq <- function(d) if (compat) .t_hlm(d) else if (d > 0) stats::qt(0.975, d) else NA_real_
  u <- fit$unit_ols
  chi <- if (!is.null(u)) u$chisq[keys] else rep(NA_real_, q)
  rel <- if (!is.null(u)) u$reliability[keys] else rep(NA_real_, q)
  lo <- up <- rep(NA_real_, q); ns <- rep(FALSE, q)
  cap <- function(i) { B <- T[1, 1]; A <- S[1, 1]; if (B - 2 * A > 0) B + 2 * A else B / rel[i] }
  for (i in seq_len(q)) {
    if (compat) {
      if (df[i] == 0 || (!is.na(chi[i]) && (chi[i] < df[i] || p_chisq(chi[i], df[i], TRUE) >= 0.05))) { ns[i] <- TRUE; next }
    }
    if (!is.finite(T[i, i]) || T[i, i] <= 0 || !is.finite(S[i, i])) next
    d <- tq(df[i]) * S[i, i] / T[i, i]
    lo[i] <- exp(max(-100, log(T[i, i]) - d)); up[i] <- exp(min(100, log(T[i, i]) + d))
    if (compat) { cp <- cap(i); if (is.finite(cp) && up[i] > cp) up[i] <- cp }
  }
  var <- data.frame(effect = keys, tau = diag(T), lower = lo, upper = up, ns = ns, df = df, stringsAsFactors = FALSE)
  # correlations
  idx <- function(a, c) { a2 <- max(a, c); c2 <- min(a, c)
    which(vapply(se$pars, function(p) identical(p$type, "t2") && p$a == a2 && p$c == c2, TRUE)) }
  L <- U <- diag(1, q)
  for (i in seq_len(q)) for (j in seq_len(q)) if (i < j) {
    r <- T[i, j] / sqrt(T[i, i] * T[j, j]); k <- c(idx(i, i), idx(j, i), idx(j, j))
    Sg <- se$cov[k, k, drop = FALSE]; tv <- tq(min(df[i], df[j]))
    if (compat) { g <- c(-r / (2 * T[j, j]), 1 / (T[i, i] * T[j, j]), -r / (2 * T[i, i])); v <- drop(t(g) %*% Sg %*% g) * r^2 / (1 - r)^4 }
    else { g <- c(-r / (2 * T[i, i]), 1 / sqrt(T[i, i] * T[j, j]), -r / (2 * T[j, j])); v <- drop(t(g) %*% Sg %*% g) / (1 - r^2)^2 }
    sz <- sqrt(max(v, 0)); z <- 0.5 * log((1 + r) / (1 - r))
    L[i, j] <- L[j, i] <- tanh(z - tv * sz); U[i, j] <- U[j, i] <- tanh(z + tv * sz)
  }
  dimnames(L) <- dimnames(U) <- list(keys, keys)
  list(variance = var, cor_lower = L, cor_upper = U)
}

#' Confidence intervals for the level-2 variance components
#'
#' The intervals HLM2 prints under full ML: for each variance, a log-scale interval
#' tau * exp(-/+ t SE/tau); for each correlation, a Fisher-z interval by the delta
#' method. `compat = TRUE` reproduces HLM 8.2's printed intervals, which cap every
#' upper limit at the first variance plus twice its SE, print "NS" for variances whose
#' chi-square test is not significant, and use a faulty delta method for correlations
#' (see the HLM internals notes).
#' @param fit a two-level fit estimated by full ML.
#' @param compat reproduce HLM 8.2's printed intervals.
#' @return list with `variance` (data frame) and the matrices `cor_lower`, `cor_upper`.
#' @export
tau_confint <- function(fit, compat = isTRUE(fit$spec$settings$compat)) .tau_ci(fit, compat)
