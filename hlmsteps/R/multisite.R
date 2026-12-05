# Multisite trials: HLM 8.2's "ITT effects for multi-site trials" and "Instrument Variable
# Effects" options (whlm.exe dialogs; batch keywords ITTMST_TREATMENT/ITTMST_OUTCOME and
# IVEFF_INSTRUMENTAL/IVEFF_CAUSAL/IVEFF_OUTCOME). Both fit one random slope with the site
# means removed; see the package notes on HLM (section 16 of the internals doc).

# ML for y_ij - ybar_j = (gamma + b_j)(x_ij - xbar_j) + e_ij, b_j ~ N(0, tau), from per-site
# sufficient statistics. m = n_j - 1 (the site means projected out: the FIRC likelihood) or,
# with naive = TRUE, m = n_j (an ordinary model fitted to the centered data, as HLM does).
# gamma held if given; sigma^2 and tau held if s2t is given.
.ms_fit <- function(y, x, g, naive = FALSE, gamma = NULL, s2t = NULL) {
  J <- max(g); n <- tabulate(g, J); m <- if (naive) n else n - 1
  Sx <- as.vector(tapply(x^2, factor(g, levels = seq_len(J)), sum)); bx <- as.vector(tapply(x * y, factor(g, levels = seq_len(J)), sum))
  q <- as.vector(tapply(y^2, factor(g, levels = seq_len(J)), sum))
  gg <- function(s2, ta) if (is.null(gamma)) sum(bx / (s2 + ta * Sx)) / sum(Sx / (s2 + ta * Sx)) else gamma
  dev <- function(s2, ta, ga) sum(m * log(2 * pi * s2) + log1p(ta * Sx / s2) + (q - 2 * ga * bx + ga^2 * Sx) / s2 -
                                    ta * (bx - ga * Sx)^2 / (s2 * (s2 + ta * Sx)))
  if (is.null(s2t)) {
    f <- function(p) dev(exp(p[1]), exp(p[2]), gg(exp(p[1]), exp(p[2])))
    s0 <- max(sum(q - bx^2 / pmax(Sx, 1e-300)) / sum(m), 1e-8)
    best <- NULL
    for (lt in log(s0) + c(-6, -2, 0)) {
      o <- stats::optim(c(log(s0), lt), f, control = list(reltol = 1e-15, maxit = 10000))
      if (is.null(best) || o$value < best$value) best <- o
    }
    # Nelder-Mead stops a little short (about 1e-7 in tau): finish with Newton steps
    for (it in 1:20) {
      h <- 1e-4; p0 <- best$par; e <- diag(2) * h
      g <- vapply(1:2, function(i) (f(p0 + e[, i]) - f(p0 - e[, i])) / (2 * h), 1)
      H <- matrix(0, 2, 2)
      for (i in 1:2) for (k in 1:2) H[i, k] <- (f(p0 + e[, i] + e[, k]) - f(p0 + e[, i] - e[, k]) - f(p0 - e[, i] + e[, k]) + f(p0 - e[, i] - e[, k])) / (4 * h^2)
      st <- tryCatch(solve(H, g), error = function(e) NULL); if (is.null(st) || any(eigen(H, TRUE, TRUE)$values <= 0)) break
      v <- f(p0 - st); if (!is.finite(v) || v > best$value) break
      best$par <- p0 - st; done <- best$value - v < 1e-13 * abs(v); best$value <- v; if (done) break
    }
    s2t <- exp(best$par)
  }
  s2 <- s2t[1]; ta <- s2t[2]; ga <- gg(s2, ta); v <- s2 + ta * Sx
  w <- Sx / v; se <- 1 / sqrt(sum(w)); rob <- sqrt(sum(((bx - ga * Sx) / v)^2)) / sum(w)
  # expected information for (sigma^2, tau)
  I <- 0.5 * matrix(c(sum((m - 1) / s2^2 + 1 / v^2), sum(Sx / v^2), sum(Sx / v^2), sum(Sx^2 / v^2)), 2)
  sev <- tryCatch(sqrt(diag(solve(I))), error = function(e) c(NA, NA))
  ok <- Sx > 0; bj <- bx[ok] / Sx[ok]
  list(gamma = ga, se = se, se_robust = rob, sigma2 = s2, tau = ta, se_sigma2 = sev[1], se_tau = sev[2],
       deviance = dev(s2, ta, ga), chisq = sum((bj - ga)^2 / (s2 / Sx[ok])), chisq_df = sum(ok) - 1,
       reliability = mean(ta / (ta + s2 / Sx[ok])), J = J)
}

.ms_prep <- function(data, vars) {
  if (!inherits(data, "hlm_data") || !identical(data$levels, 2)) stop("data must be two-level hlm_data")
  l1 <- data$l1; id <- data$id2
  miss <- setdiff(vars, names(l1)); if (length(miss)) stop("not level-1 variables: ", paste(miss, collapse = ", "))
  keep <- stats::complete.cases(l1[, vars, drop = FALSE]); l1 <- l1[keep, , drop = FALSE]
  g <- match(l1[[id]], unique(l1[[id]]))
  list(l1 = l1, g = g, cen = function(v) v - stats::ave(v, g))
}

# HLM 8.2's CENTEROUTCOME slip: after centering, each case's outcome also has m_j subtracted, the
# site mean of the previous record's last column, where the first record of a site looks back to
# the previous site's last (adjusted) outcome and the very first record to leftover memory (0 here).
.ms_slip <- function(y, last, g) {
  out <- y; u <- 0
  for (j in seq_len(max(g))) { k <- which(g == j); mj <- (u + sum(utils::head(last[k], -1))) / length(k); out[k] <- y[k] - mj; u <- out[k][length(k)] }
  out
}

#' Intent-to-treat effects in a multisite trial
#'
#' HLM 8.2's "ITT effects for multi-site trials": the effect of assignment varies over sites,
#' with each site's own mean removed (fixed site intercepts).
#'
#' Level 1: Y_ij = alpha_j + B_j T_ij + r_ij, r_ij ~ N(0, sigma^2)
#'
#' Level 2: B_j = gamma + b_j, b_j ~ N(0, tau), alpha_j fixed
#'
#' Combined: Y_ij = alpha_j + gamma T_ij + b_j T_ij + r_ij
#'
#' By default the site intercepts are projected out (the FIRC likelihood, n_j - 1 degrees of
#' freedom per site). HLM instead fits an ordinary random-slope model to Y and T centered at
#' their site means, as if the centered data had n_j degrees of freedom, so its sigma^2 is low by
#' about (n - 1)/n; `compat = TRUE` does that (gamma, sigma^2, tau and their standard errors then
#' match HLM's run; its model-based SE and deviance differ slightly).
#' @param data two-level `hlm_data`.
#' @param outcome,treatment level-1 variable names (treatment: the assignment indicator).
#' @param compat `TRUE` for HLM's computation.
#' @return an object of class `hlm_multisite`.
#' @export
multisite_itt <- function(data, outcome, treatment, compat = FALSE) {
  p <- .ms_prep(data, c(outcome, treatment))
  f <- .ms_fit(p$cen(p$l1[[outcome]]), p$cen(p$l1[[treatment]]), p$g, naive = compat)
  structure(list(type = "ITT", outcome = outcome, treatment = treatment, final = f, compat = compat),
            class = "hlm_multisite")
}

#' Instrumental-variable effects in a multisite trial
#'
#' HLM 8.2's "Instrument Variable Effects": the average and the across-site variance of the
#' effect of treatment received (D), with random assignment (Z) as the instrument and site
#' means removed. The steps, as `hlm2.exe` runs them:
#'
#' 1. Each site's compliance, the OLS slope of D on Z within the site, gives
#'    ZHAT_ij = Dbar_j + pi_j (Z_ij - Zbar_j).
#' 2. Y on ZHAT with a random slope (the starting IV estimate).
#' 3. Y on D with the slope's mean held at the current estimate: sigma^2 and tau of the effect of D.
#' 4. Y on ZHAT with those sigma^2 and tau held: the new estimate. Steps 3 and 4 alternate until
#'    the estimate settles.
#'
#' Each step's model: Y_ij - Ybar_j = (gamma + b_j)(X_ij - Xbar_j) + r_ij, b_j ~ N(0, tau).
#'
#' By default every step uses the FIRC likelihood (n_j - 1 degrees of freedom per site) and the
#' outcome centered at its site mean. `compat = TRUE` reproduces HLM: an ordinary fit to the
#' centered data (n_j degrees of freedom), and HLM 8.2's slip in centering the outcome (each
#' step's outcome also has the site mean of the previous record's last column subtracted). On
#' the test data that reproduces HLM's estimate, both SEs, sigma^2, tau and the chi-square to
#' 4-5 digits; HLM's own runs vary in the last digits, because the slip starts from leftover memory.
#' @param data two-level `hlm_data`.
#' @param outcome,instrument,treatment level-1 variable names: Y, the assignment Z and the
#'   treatment received D.
#' @param compat `TRUE` for HLM's computation.
#' @param tol,maxit convergence of the step-3/step-4 cycle.
#' @return an object of class `hlm_multisite` with the final results and each step's.
#' @references Raudenbush, S. W., Reardon, S. F., & Nomi, T. (2012). Statistical analysis for
#'   multisite trials using instrumental variables with random coefficients. *Journal of
#'   Research on Educational Effectiveness, 5*(3), 303-332. \doi{10.1080/19345747.2012.689610}
#' @export
multisite_iv <- function(data, outcome, instrument, treatment, compat = FALSE, tol = 1e-9, maxit = 500) {
  p <- .ms_prep(data, c(outcome, instrument, treatment)); g <- p$g
  y <- p$cen(p$l1[[outcome]]); zc <- p$cen(p$l1[[instrument]]); d <- p$l1[[treatment]]; dc <- p$cen(d)
  Sz <- as.vector(tapply(zc^2, g, sum)); if (any(Sz <= 0)) stop("the instrument must vary within every site")
  pij <- as.vector(tapply(zc * dc, g, sum)) / Sz
  zh <- stats::ave(d, g) + pij[g] * zc; zhc <- p$cen(zh)
  adj <- if (compat) function(last) .ms_slip(y, last, g) else function(last) y
  s1 <- .ms_fit(dc, zc, g, naive = compat)
  s2 <- .ms_fit(adj(zhc), zhc, g, naive = compat); ga <- s2$gamma
  for (it in seq_len(maxit)) {
    s3 <- .ms_fit(adj(zh), dc, g, naive = compat, gamma = ga)
    s4 <- .ms_fit(adj(zhc), zhc, g, naive = compat, s2t = c(s3$sigma2, s3$tau))
    done <- abs(s4$gamma - ga) < tol; ga <- s4$gamma; if (done) break
  }
  fin <- s4; fin$sigma2 <- s3$sigma2; fin$tau <- s3$tau
  structure(list(type = "IV", outcome = outcome, instrument = instrument, treatment = treatment,
                 compliance = stats::setNames(pij, unique(p$l1[[data$id2]])),
                 step1 = s1, step2 = s2, step3 = s3, final = fin, cycles = it, converged = it < maxit, compat = compat),
            class = "hlm_multisite")
}

#' @export
print.hlm_multisite <- function(x, ...) {
  f <- x$final; G <- .greek(); df <- f$J - 1
  if (x$type == "ITT") {
    cat("ITT effects for multi-site trials\n")
    cat("Level 1: ", x$outcome, "_ij = alpha_j + B_j*", x$treatment, "_ij + r_ij\n", sep = "")
    cat("Level 2: B_j = ", G$g, " + b_j\n", sep = "")
    cat("Combined: ", x$outcome, "_ij = alpha_j + ", G$g, "*", x$treatment, "_ij + b_j*", x$treatment, "_ij + r_ij\n", sep = "")
    lab <- paste(x$treatment, "slope")
  } else {
    cat("Instrumental variable effects for multi-site trials\n")
    cat("Instrument:", x$instrument, "  Treatment received:", x$treatment, "  Outcome:", x$outcome, "\n")
    cat("Level 1: ", x$outcome, "_ij = alpha_j + B_j*", x$treatment, "_ij + r_ij\n", sep = "")
    cat("Level 2: B_j = ", G$g, " + b_j\n", sep = "")
    cat("Combined: ", x$outcome, "_ij = alpha_j + ", G$g, "*", x$treatment, "_ij + b_j*", x$treatment, "_ij + r_ij\n", sep = "")
    cat("First stage: mean compliance", formatC(x$step1$gamma, format = "f", digits = 6),
        sprintf("(sites' OLS compliance from %.3f to %.3f)\n", min(x$compliance), max(x$compliance)))
    cat("Estimated by ZHAT (the instrument times each site's compliance);", x$cycles, "cycles of steps 3-4\n")
    lab <- paste(x$treatment, "slope")
  }
  cat("\n", G$s, " = ", formatC(f$sigma2, format = "f", digits = 5), "\n", sep = "")
  cat(G$t, " (", lab, ") = ", formatC(f$tau, format = "f", digits = 5), "\n", sep = "")
  cat("Reliability = ", formatC(f$reliability, format = "f", digits = 3), "\n\n", sep = "")
  tab <- function(se, title) {
    t <- f$gamma / se
    cat(title, "\n"); cat(sprintf("  %-20s %12s %10s %8s %6s %8s\n", "", "Coefficient", "SE", "t-ratio", "d.f.", "p-value"))
    pv <- 2 * stats::pt(-abs(t), df); pv <- if (pv < 0.001) "<0.001" else sprintf("%.3f", pv)
    cat(sprintf("  %s %12.6f %10.6f %8.3f %6d %8s\n", format(paste0(lab, ", ", G$g), width = 20), f$gamma, se, t, df, pv))
  }
  tab(f$se, "Final estimation of fixed effects:"); tab(f$se_robust, "With robust standard errors:")
  cat(sprintf("\nVariance component: chi-square %.5f on %d d.f., p %.3f\n", f$chisq, f$chisq_df, stats::pchisq(f$chisq, f$chisq_df, lower.tail = FALSE)))
  # the distribution of the sites' impacts (Raudenbush & Bloom, 2015)
  cat("\nDistribution of the sites' impacts (Raudenbush & Bloom, 2015)\n")
  if (f$tau > 0) {
    sd <- sqrt(f$tau)
    cat(sprintf("  Mean impact %.5f; standard deviation across sites %.5f (the square root of %s)\n", f$gamma, sd, G$t))
    cat(sprintf("  Middle 95%% of the sites' impacts, if normal: %.5f to %.5f (mean %s 1.96 SD)\n", f$gamma - 1.96 * sd, f$gamma + 1.96 * sd, if (isTRUE(getOption("hlmsteps.ascii"))) "+/-" else "\u00b1"))
    cat(sprintf("  Share of sites with an impact above zero, if normal: %.3f\n", stats::pnorm(f$gamma / sd)))
  } else cat("  ", G$t, " = 0: the impacts don't vary across the sites in this fit\n", sep = "")
  if (isTRUE(x$compat)) cat("(compat = TRUE: HLM 8.2's computation)\n")
  invisible(x)
}
