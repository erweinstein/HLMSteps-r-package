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
#     not significant at 0.05 (or the statistic is below its d.f.), except when the
#     grid search runs (one random coefficient with CI_GRIDSEARCH:y);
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

.tau_ci <- function(fit, compat = FALSE, ns_rule = compat) {
  se <- fit$se_tau; T <- fit$tau2
  if (is.null(se) || is.null(T) || !length(T) || !is.null(fit$build$g3)) return(NULL)
  q <- nrow(T); S <- se$tau2; st <- fit$build$st; J <- max(fit$build$g2)
  keys <- rownames(T)
  ncoef <- vapply(keys, function(k) sum(st$l1 == k), 1)
  df <- J - ncoef
  tq <- function(d) if (compat) .t_hlm(d) else if (d > 0) stats::qt(0.975, d) else NA_real_
  u <- fit$unit_ols
  chi <- if (!is.null(u)) u$chisq[keys] else rep(NA_real_, q)
  chidf <- if (!is.null(u)) u$chisq_df[keys] else df
  rel <- if (!is.null(u)) u$reliability[keys] else rep(NA_real_, q)
  lo <- up <- rep(NA_real_, q); ns <- rep(FALSE, q)
  cap <- function(i) { B <- T[1, 1]; A <- S[1, 1]; if (B - 2 * A > 0) B + 2 * A else B / rel[i] }
  for (i in seq_len(q)) {
    if (ns_rule) {
      if (df[i] == 0 || (!is.na(chi[i]) && (chi[i] < chidf[i] || p_chisq(chi[i], chidf[i], TRUE) >= 0.05))) { ns[i] <- TRUE; next }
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

# ---------------------------------------------------------------------------
# Grid-search ("exact") confidence interval for a level-2 variance, as HLM2 prints
# it with CI_GRIDSEARCH:y ("Grid search confidence intervals of tau variances").
# Decompiled from hlm2.exe (0x140037700, the statistic in 0x140070f50 with flag 1,
# the acceptance test in 0x1400750c0) and checked against HLM2 8.2 (Nov 14).
#
# For a trial value t of the variance, HLM re-runs the model with tau fixed at t
# (gammas and sigma^2 re-estimated) and computes the homogeneity statistic
#   Q(t) = sum_j (b_j - W_j g(t))^2 / (sigma^2(t) V_j + t)
# over the units with sufficient data (b_j their OLS estimates, V_j = (X_j'X_j)^-1,
# non-random level-1 coefficients taken as known). The interval is the set of t
# for which Q(t) lies between the 2.5th and 97.5th percentiles of chi-square on the
# usual d.f. (units with sufficient data minus the level-2 coefficients): the
# "Q-profile" interval of meta-analysis (Viechtbauer 2007).
#
# HLM's run with t held (HOLDTAU:, t written with 6 decimals) usually stops at the
# converged fit, which hlmsteps reproduces exactly (HSB runs). When it stops right
# after one of its acceleration steps (every 5th iteration, ACCEL:5), sigma^2 is that
# Fisher-scoring step's value instead (radon runs: one step on (sigma^2, tau) from the
# converged fit, tau then reset), which shifts Q slightly; and near the upper limit a
# held run can alternate and never converge (5000 iterations), in which case HLM's
# search stops at the previous trial value. compat = TRUE does not model these two.
#
# HLM computes it only when the model has a single random coefficient (otherwise
# it prints (0.000,0.000) for every coefficient). It finds each limit by halving
# steps from its approximate limit (HLM 8.2's, see .tau_ci), with the percentile
# taken from the Wilson-Hilferty approximation (with the cube root as ^0.3333) and Abramowitz & Stegun's 26.2.18
# normal approximation, stopping when that percentile is within 0.0001 of 0.025 or
# 0.975 (or after 100 steps); a limit at or below 0 is set to 0.00001.
# compat = TRUE follows those steps; the default solves Q(t) = chi-square
# percentile exactly (lower limit 0 when Q(0) is already below the 97.5th).

.fixed_tau_fit <- function(fit, t) {
  pr <- fit$prep; reml <- fit$method == "REML"
  dev <- function(ls2) {
    s2 <- exp(ls2); d <- .deviance(sqrt(t / s2), pr, reml, TRUE, detail = TRUE)
    if (is.null(d)) return(1e100)
    qf <- d$yMy - sum(d$gamma * d$XMy)
    d$nn * log(2 * pi * s2) + d$ld + qf / s2 + if (reml) 2 * sum(log(diag(d$Rx))) else 0
  }
  o <- stats::optimize(dev, log(fit$sigma2) + c(-3, 3), tol = 1e-12)
  s2 <- exp(o$minimum); d <- .deviance(sqrt(t / s2), pr, reml, TRUE, detail = TRUE)
  g <- d$gamma; names(g) <- names(fit$gamma)
  list(sigma2 = s2, gamma = g)
}

.q_stat <- function(fit, t, compat = FALSE) {
  ft <- .fixed_tau_fit(fit, t)
  f2 <- fit; f2$gamma <- ft$gamma; f2$sigma2 <- ft$sigma2; f2$tau2[] <- t
  u <- .unit_ols(f2); k <- u$suff
  # HLM's test takes d.f. = all units - level-2 coefficients, even when some units
  # lack sufficient data (and so do not enter Q)
  df <- if (compat) length(u$suff) - (sum(k) - unname(u$chisq_df[1])) else unname(u$chisq_df[1])
  c(Q = sum((u$beta[k, 1] - u$fitted[k, 1])^2 / (u$Vdiag[k, 1] + t)), df = df)
}


.pnorm_as <- function(z) { a <- abs(z)
  p <- 1 - 0.5 * (1 + 0.196854 * a + 0.115194 * a^2 + 0.000344 * a^3 + 0.019527 * a^4)^-4
  if (z < 0) 1 - p else p }

.tau_gridsearch <- function(fit, compat = FALSE) {
  if (!is.null(fit$build$g3) || is.null(fit$tau2) || nrow(fit$tau2) != 1 || fit$spec$settings$family != "normal" ||
      !is.null(fit$build$weights) || !is.null(fit$spec$settings$hetero) || !is.null(fit$constraint) || isTRUE(fit$build$firc)) return(NULL)
  that <- fit$tau2[1, 1]; df <- .q_stat(fit, that, compat)[["df"]]
  Q <- function(t) .q_stat(fit, t, compat)[["Q"]]
  if (!compat) {
    r <- function(t, p) Q(t) - stats::qchisq(p, df)
    # the searches double or halve from the estimate; with an estimate of 0 (REML at the
    # boundary) they start from sigma^2 / 100 instead, which used to make them loop forever
    t0 <- if (that > 1e-8 * fit$sigma2) that else fit$sigma2 / 100
    lo <- if (r(1e-10 * t0, 0.975) <= 0) 0 else {
      a <- t0; k <- 0; while (r(a, 0.975) > 0 && k < 200) { a <- 2 * a; k <- k + 1 }        # Q decreases in t
      b <- t0 / 2; while (r(b, 0.975) < 0 && b > 1e-12 * t0) b <- b / 2
      stats::uniroot(r, c(b, a), p = 0.975, tol = 1e-10 * t0)$root }
    b <- t0; k <- 0; while (r(b, 0.025) > 0 && k < 200) { b <- 2 * b; k <- k + 1 }
    up <- if (r(1e-12, 0.025) <= 0) 0 else stats::uniroot(r, c(if (r(t0, 0.025) < 0) 1e-12 else t0, b), p = 0.025, tol = 1e-10 * t0)$root
    return(data.frame(effect = rownames(fit$tau2), tau = that, lower = lo, upper = up, df = df, stringsAsFactors = FALSE))
  }
  ap <- .tau_ci(fit, TRUE, ns_rule = FALSE)$variance   # HLM: no "NS" when the grid search runs
  test <- function(t) {
    P <- .pnorm_as(((Q(t) / df)^0.3333 - 1 + 2 / (9 * df)) * sqrt(9 * df / 2))
    v <- as.integer(P >= 0.025 && P <= 0.975)
    if ((P < 0.5 && abs(P - 0.025) < 1e-4) || (P > 0.5 && abs(P - 0.975) < 1e-4)) v <- 2L
    v
  }
  search <- function(A, lower) {
    if (!is.finite(A)) return(NA_real_)
    t <- round(A, 6); d <- abs(that - t); prev <- 0L; last <- NA_real_; prevt <- t
    for (it in 0:100) {
      cur <- test(t)
      if (cur && prev == 2L) break
      d <- d / 2; t <- if (xor(cur > 0, lower)) t + d else t - d
      if (t <= 0) { t <- 1e-5; if (identical(last, 1e-5)) break }
      last <- t; t0 <- t; t <- round(t, 6)
      if (it > 0 && identical(t, prevt)) break     # HLM: the held value did not change
      prevt <- t
      if (!lower && d < 1e-8) break
      prev <- test(t)
    }
    t
  }
  data.frame(effect = rownames(fit$tau2), tau = that, lower = search(ap$lower, TRUE), upper = search(ap$upper, FALSE), df = df,
             stringsAsFactors = FALSE)
}

#' Grid-search confidence interval for a level-2 variance
#'
#' The interval HLM2 prints with `CI_GRIDSEARCH:y` for a two-level linear model with
#' one random coefficient: the values t of the variance for which the homogeneity
#' statistic, recomputed with the variance fixed at t, lies between the 2.5th and
#' 97.5th percentiles of its chi-square distribution (a "Q-profile" interval).
#' `compat = TRUE` follows HLM 8.2's search, which approximates the percentiles
#' and stops within about 0.0001 of them.
#' @param fit a two-level linear fit with a single random coefficient.
#' @param compat reproduce HLM 8.2's printed limits.
#' @return a data frame with the estimate, the limits and the d.f., or NULL when the
#'   model has more than one random coefficient (HLM then prints zeros).
#' @export
tau_gridsearch <- function(fit, compat = isTRUE(fit$spec$settings$compat)) .tau_gridsearch(fit, compat)
