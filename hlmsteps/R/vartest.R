# Tests of variance components that respect the boundary (Dec 8, 2026).
#
# HLM compares two models' deviances with a chi-square on the difference in their numbers
# of parameters. When the smaller model sets a variance to zero, that value is on the
# boundary of the parameter space and the chi-square is conservative (Self & Liang, 1987;
# Stram & Lee, 1994). test_variance() gives, beside HLM's p-value:
#
# - the mixture of chi-squares for adding one random effect at a level that already has
#   q0 (correlated) random effects: 0.5 chi2(q0) + 0.5 chi2(q0 + 1) (Stram & Lee, 1994);
#   with a diagonal tau, 0.5 chi2(0) + 0.5 chi2(1);
# - the exact finite-sample null distribution of the restricted likelihood-ratio statistic
#   for one variance component (Crainiceanu & Ruppert, 2004), simulated as RLRsim's
#   exactRLRT() and RLRTSim() do (Scheipl, Greven & Kuechenhoff, 2008), draw for draw: the
#   eigenvalues mu of Z'(I - H)Z for the tested effect's columns Z alone, a grid of 200
#   values of lambda = tau / sigma^2 (0 and exp(seq(-10, 8, length = 199))), and for each
#   simulated value chi-square draws rchisq(1, n - p - K) then rchisq(K, 1), the statistic
#   being the restricted likelihood ratio at the first local maximum along the grid; the
#   p-value is the share of simulated values above the observed one. When other random
#   effects are in the model, the distribution comes from the model with the tested effect
#   alone, as exactRLRT(m, mA, m0) does; it needs the tested variance to have no
#   covariances (a diagonal tau, or the only random effect at its level) and REML fits;
# - a parametric bootstrap (pbkrtest's PBmodcomp(); Halekoh & Hojsgaard, 2014): data sets
#   simulated from the smaller model's estimates, both models refitted to each, and
#   p = (1 + #{simulated statistics above the observed}) / (1 + #{positive simulated
#   statistics}), a statistic within 1e-6 of 0 counting as 0. The refits use the fits' own likelihood (REML or ML); pbkrtest refits
#   by ML. Each data set draws, after set.seed(seed), the level-3 effects school by
#   school, the level-2 effects unit by unit (u = L z, z standard normal), and the level-1
#   residuals record by record, the records in unit order; HLMSteps' built-in engine draws
#   the same numbers.

.vt_refuse <- paste("tests of variance components are computed for linear two- and three-level models by REML or full ML,",
                    "without sampling weights, a level-1 variance model, known variances, FIRC, constraints, Bayes modal",
                    "estimation, plausible values or imputation, as yet")

.vt_check <- function(fit, msg = .vt_refuse) {
  if (!inherits(fit, "hlm_fit") || inherits(fit, c("hlm4_fit", "hlm_crossed_fit", "hmlm_fit", "hlm_combined")) ||
      !is.null(fit$pv) || !.ss_supported(fit$spec)) stop(msg, call. = FALSE)
}

# the deviance of a model without random effects (ordinary least squares), REML as RLRsim's
.vt_ols_dev <- function(y, X, reml) {
  n <- length(y); p <- ncol(X); qx <- qr(X); rss <- sum(qr.resid(qx, y)^2)
  if (reml) (n - p) * log(2 * pi * rss / (n - p)) + 2 * sum(log(abs(diag(qr.R(qx))))) + (n - p)
  else n * log(2 * pi * rss / n) + n
}

# refit a build b (its y replaced) by REML or ML, from the fit's own estimates and from the
# default start; the smaller deviance
.vt_refit <- function(b, reml, diag_only, th0) {
  pr <- .prep(b)
  obj <- function(th) .deviance(th, pr, reml, diag_only)
  best <- NULL
  for (s0 in list(th0, .start_theta(b, pr, diag_only))) {
    r <- .nlminb_guarded(s0, obj, control = list(rel.tol = 1e-12, x.tol = 1e-12, eval.max = 5000, iter.max = 2000))
    r2 <- stats::optim(r$par, obj, method = "BFGS", control = list(reltol = 1e-14, maxit = 2000))
    v <- min(r$objective, r2$value); par <- if (r2$value < r$objective) r2$par else r$par
    if (is.null(best) || v < best$value - 1e-9) best <- list(value = v, par = par)
  }
  best
}

.vt_names <- function(fit) {
  b <- fit$build
  list(x = colnames(b$X), z2 = colnames(b$Z2), z3 = if (fit$spec$levels == 3) colnames(b$Z3) else character(0))
}

# the comparison: which random effects the larger model adds, and what each test needs
.vt_compare <- function(fit1, fit0) {
  .vt_check(fit1)
  diag1 <- identical(fit1$spec$settings$tau, "diagonal")
  n1 <- .vt_names(fit1)
  if (is.null(fit0)) {
    # against the model without random effects: only for a model with one variance component
    if (fit1$spec$levels != 2 || length(n1$z2) != 1)
      stop("give the smaller model; without it the test is of a model's only random effect against none (a two-level model with one random effect)", call. = FALSE)
    return(list(fit1 = fit1, fit0 = NULL, level = 2, effect = n1$z2, q0 = 0L, df = 1L, diag = diag1,
                dev0 = .vt_ols_dev(fit1$build$y, fit1$build$X, fit1$method == "REML"), npar0 = fit1$npar - 1))
  }
  .vt_check(fit0)
  if (fit1$npar < fit0$npar) { tmp <- fit1; fit1 <- fit0; fit0 <- tmp; n1 <- .vt_names(fit1); diag1 <- identical(fit1$spec$settings$tau, "diagonal") }
  n0 <- .vt_names(fit0)
  if (fit1$method != fit0$method) stop("both models must use the same estimation method", call. = FALSE)
  if (fit1$spec$levels != fit0$spec$levels) stop("both models must have the same number of levels", call. = FALSE)
  if (!identical(diag1, identical(fit0$spec$settings$tau, "diagonal"))) stop("both models must have the same form of tau (diagonal or not)", call. = FALSE)
  if (length(fit1$build$y) != length(fit0$build$y) || any(fit1$build$y != fit0$build$y) || any(fit1$build$g2 != fit0$build$g2))
    stop("the models use different level-1 records (compare models fitted to the same cases)", call. = FALSE)
  if (!identical(n1$x, n0$x) || max(abs(fit1$build$X - fit0$build$X)) > 1e-12)
    stop("the models have different fixed effects; a test of variance components compares models that differ only in their random effects", call. = FALSE)
  a2 <- setdiff(n1$z2, n0$z2); a3 <- setdiff(n1$z3, n0$z3)
  if (length(setdiff(n0$z2, n1$z2)) || length(setdiff(n0$z3, n1$z3)) || !length(c(a2, a3)))
    stop("the smaller model's random effects must be a subset of the larger model's", call. = FALSE)
  one <- length(a2) + length(a3) == 1
  level <- if (one) (if (length(a2)) 2 else 3) else NA
  q0 <- if (one) length(if (level == 2) n0$z2 else n0$z3) else NA
  list(fit1 = fit1, fit0 = fit0, level = level, effect = if (one) c(a2, a3) else c(a2, a3), q0 = q0,
       df = fit1$npar - fit0$npar, diag = diag1, dev0 = fit0$deviance, npar0 = fit0$npar)
}

# the mixture p-value, when one random effect is added
.vt_mixture <- function(stat, q0, diag) {
  a <- if (diag) 0 else q0
  # (chi-square with 0 d.f.: all its mass at 0)
  pa <- if (a == 0) as.numeric(stat <= 0) else stats::pchisq(stat, a, lower.tail = FALSE)
  list(p = 0.5 * pa + 0.5 * stats::pchisq(stat, a + 1, lower.tail = FALSE), df = c(a, a + 1))
}

# the tested effect's columns: one per unit of its level, the effect's values in that unit's rows
.vt_eigen <- function(fit, level, effect) {
  b <- fit$build; X <- b$X; n <- nrow(X)
  g <- if (level == 2) b$g2 else b$g3
  z <- (if (level == 2) b$Z2 else b$Z3)[, effect]
  J <- max(g)
  # Z'(I - H)Z = Z'Z - Z'X (X'X)^-1 X'Z, Z'Z diagonal
  A <- rowsum(X * z, g, reorder = TRUE)
  R <- qr.R(qr(X))
  W <- t(backsolve(R, t(A), transpose = TRUE))
  M <- diag(as.vector(rowsum(z^2, g, reorder = TRUE)), J) - tcrossprod(W)
  mu <- pmax(eigen(M, symmetric = TRUE, only.values = TRUE)$values, 0)
  list(mu = mu / max(mu), n = n, p = ncol(X), K = min(n, J))
}

# RLRsim's RLRTSim (REML, lambda0 = 0), draw for draw
.vt_rlrt_sim <- function(mu, n, p, K, nsim, seed, gridlength = 200, lo = -10, hi = 8) {
  grid <- c(0, exp(seq(lo, hi, length.out = gridlength - 1)))
  lm <- outer(grid, mu); fN <- lm / (lm + 1); fD <- 1 / (lm + 1)
  slog <- rowSums(log1p(lm)); n0 <- n - p; dfK <- max(n - p - K, 0)
  set.seed(seed)
  out <- numeric(nsim); chunk <- 1000L
  for (s0 in seq(1L, nsim, by = chunk)) {
    m <- min(chunk, nsim - s0 + 1L)
    ChiK <- numeric(m); Chi1 <- matrix(0, K, m)
    for (i in seq_len(m)) { ChiK[i] <- stats::rchisq(1, dfK); Chi1[, i] <- stats::rchisq(K, 1) }
    N <- fN %*% Chi1; D <- fD %*% Chi1 + rep(ChiK, each = gridlength)
    LR <- n0 * log1p(N / D) - slog
    # the running maximum stops at the first decrease
    dec <- LR[-1, , drop = FALSE] < LR[-gridlength, , drop = FALSE]
    first <- apply(dec, 2, function(v) match(TRUE, v))
    first[is.na(first)] <- gridlength
    out[s0 - 1L + seq_len(m)] <- pmax(LR[cbind(first, seq_len(m))], 0)
  }
  out
}

# one simulated outcome from a fit's estimates (or, with fit = NULL, from least squares)
.vt_draws <- function(fit, b, ols = NULL) {
  n <- length(b$y)
  three <- !is.null(b$g3)
  ord <- if (three) order(b$g3, b$g2, seq_len(n)) else order(b$g2, seq_len(n))
  if (!is.null(ols)) return(function() { e <- numeric(n); e[ord] <- stats::rnorm(n); ols$xb + sqrt(ols$s2) * e })
  xb <- drop(b$X %*% fit$gamma); s2 <- fit$sigma2
  L2 <- .sim_chol(as.matrix(fit$tau2)); q2 <- ncol(b$Z2); J <- max(b$g2)
  L3 <- if (three) .sim_chol(as.matrix(fit$tau3)); q3 <- if (three) ncol(b$Z3) else 0; K <- if (three) max(b$g3) else 0
  function() {
    eta <- xb
    if (three && q3) { U3 <- matrix(stats::rnorm(K * q3), K, q3, byrow = TRUE) %*% t(L3); eta <- eta + rowSums(b$Z3 * U3[b$g3, , drop = FALSE]) }
    if (q2) { U2 <- matrix(stats::rnorm(J * q2), J, q2, byrow = TRUE) %*% t(L2); eta <- eta + rowSums(b$Z2 * U2[b$g2, , drop = FALSE]) }
    e <- numeric(n); e[ord] <- stats::rnorm(n)
    eta + sqrt(s2) * e
  }
}

#' Tests of variance components that respect the boundary
#'
#' HLM compares two models' deviances with a chi-square whose degrees of freedom are the
#' difference in their numbers of parameters. When the smaller model sets a variance to
#' zero, that value sits on the edge of the parameter space and the chi-square's p-value
#' is too large (conservative; Self & Liang, 1987; Stram & Lee, 1994). `test_variance()`
#' compares two linear models that differ only in their random effects and gives, beside
#' HLM's p-value:
#' \itemize{
#'   \item the 50:50 mixture of chi-squares with q0 and q0 + 1 d.f. for adding one random
#'     effect at a level that already has q0 correlated random effects (Stram & Lee,
#'     1994); with a diagonal \eqn{T}, of chi-squares with 0 and 1 d.f.;
#'   \item the exact restricted likelihood-ratio test of one variance component (Crainiceanu
#'     & Ruppert, 2004), whose null distribution is simulated as RLRsim's `exactRLRT()`
#'     simulates it (the same draws for the same seed); it needs REML fits and a tested
#'     variance without covariances (a diagonal \eqn{T}, or the only random effect at its
#'     level). With other random effects in the model, the distribution is that of the
#'     model with the tested effect alone, as in `exactRLRT(m, mA, m0)`;
#'   \item a parametric bootstrap (as pbkrtest's `PBmodcomp()`): `bootstrap` data sets
#'     simulated from the smaller model's estimates, both models refitted to each, and the
#'     share of simulated statistics at least as large as the observed one.
#' }
#' Without `fit0`, a two-level model with one random effect is tested against the model
#' without random effects (least squares).
#' @param fit1,fit0 the two models (either order), linear two- or three-level fits from
#'   [run_model()] on the same records, with the same fixed effects and estimation method,
#'   the smaller model's random effects a subset of the larger's.
#' @param bootstrap number of parametric bootstrap data sets (0 for none).
#' @param nsim number of values simulated for the exact test's null distribution.
#' @param seed random number seed (for both simulations).
#' @return an object of class `hlm_vartest`: `statistic` (the deviance difference), `df`,
#'   `p_chisq` (HLM's), `p_mixture`, `mixture_df`, `p_exact`, `p_boot`, `boot` (the
#'   simulated statistics), `exact_sample`, and notes.
#' @examples
#' x <- function(f) system.file("extdata", f, package = "hlmsteps")
#' d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
#' m <- hlm_model(d, "mathach") |> level1("ses", center = "group")
#' f0 <- run_model(m |> level2("intercept", "meanses", random = TRUE) |> level2("ses", "sector", random = FALSE))
#' f1 <- run_model(m |> level2("intercept", "meanses", random = TRUE) |> level2("ses", "sector", random = TRUE))
#' test_variance(f1, f0)
#' @references
#' Crainiceanu, C. M., & Ruppert, D. (2004). Likelihood ratio tests in linear mixed models
#' with one variance component. *Journal of the Royal Statistical Society: Series B, 66*(1),
#' 165-185.
#'
#' Halekoh, U., & Hojsgaard, S. (2014). A Kenward-Roger approximation and parametric
#' bootstrap methods for tests in linear mixed models: The R package pbkrtest. *Journal of
#' Statistical Software, 59*(9), 1-32.
#'
#' Scheipl, F., Greven, S., & Kuechenhoff, H. (2008). Size and power of tests for a zero
#' random effect variance or polynomial regression in additive and linear mixed models.
#' *Computational Statistics & Data Analysis, 52*(7), 3283-3299.
#'
#' Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of maximum likelihood estimators
#' and likelihood ratio tests under nonstandard conditions. *Journal of the American
#' Statistical Association, 82*(398), 605-610.
#'
#' Stram, D. O., & Lee, J. W. (1994). Variance components testing in the longitudinal mixed
#' effects model. *Biometrics, 50*(4), 1171-1177.
#' @export
test_variance <- function(fit1, fit0 = NULL, bootstrap = 0, nsim = 10000, seed = 1) {
  cm <- .vt_compare(fit1, fit0)
  fit1 <- cm$fit1; fit0 <- cm$fit0
  reml <- fit1$method == "REML"
  stat <- cm$dev0 - fit1$deviance
  st0 <- max(stat, 0)
  notes <- character(0)
  # the deviances as the runs print them (deviance(): HLM's constant when compat is on, the same
  # on both models, whose fixed effects are the same)
  shift <- fit1$deviance - deviance(fit1)
  out <- list(statistic = stat, df = cm$df, deviance = c(cm$dev0 - shift, deviance(fit1)), npar = c(cm$npar0, fit1$npar),
              method = fit1$method, level = cm$level, effect = cm$effect, against_ols = is.null(fit0),
              p_chisq = stats::pchisq(st0, cm$df, lower.tail = FALSE))
  if (!is.na(cm$level)) {
    mx <- .vt_mixture(st0, cm$q0, cm$diag); out$p_mixture <- mx$p; out$mixture_df <- mx$df
  } else notes <- c(notes, "The larger model adds more than one random effect, so no simple mixture of chi-squares applies; the bootstrap does.")
  # the exact restricted LRT: one variance, no covariances, REML
  one_var <- !is.na(cm$level) && (cm$diag || cm$q0 == 0)
  if (one_var && reml) {
    if (st0 > 0) {
      ev <- .vt_eigen(fit1, cm$level, cm$effect)
      smp <- .vt_rlrt_sim(ev$mu, ev$n, ev$p, ev$K, nsim, seed)
      out$p_exact <- mean(st0 < smp); out$exact_sample <- smp
    } else out$p_exact <- 1
    out$nsim <- nsim
    if (!is.null(fit0) && (length(.vt_names(fit1)$z2) + length(.vt_names(fit1)$z3) > 1))
      notes <- c(notes, "The exact test's null distribution is that of the model with the tested random effect alone (as RLRsim's exactRLRT(m, mA, m0)); with other random effects in the model it is an approximation.")
  } else if (!is.na(cm$level)) {
    notes <- c(notes, if (!reml) "The exact restricted likelihood-ratio test needs REML fits." else
      "The exact test applies to one variance without covariances (a diagonal tau, or the only random effect at its level); here the larger model adds covariances too.")
  }
  if (bootstrap > 0) {
    b1 <- fit1$build; diag_only <- cm$diag
    b0 <- if (!is.null(fit0)) fit0$build
    ols <- if (is.null(fit0)) { qx <- qr(b1$X); r <- qr.resid(qx, b1$y); n <- length(r); p <- ncol(b1$X)
             list(xb = drop(b1$y - r), s2 = sum(r^2) / (if (reml) n - p else n)) }
    draw <- .vt_draws(fit0, if (is.null(fit0)) b1 else b0, ols)
    set.seed(seed)
    ref <- rep(NA_real_, bootstrap); failed <- 0L
    for (r in seq_len(bootstrap)) {
      y <- draw()
      b1$y <- y
      d1 <- tryCatch(.vt_refit(b1, reml, diag_only, fit1$theta)$value, error = function(e) NA_real_)
      d0 <- if (is.null(fit0)) .vt_ols_dev(y, b1$X, reml) else { b0$y <- y; tryCatch(.vt_refit(b0, reml, diag_only, fit0$theta)$value, error = function(e) NA_real_) }
      if (!is.finite(d1) || !is.finite(d0) || d1 >= 1e99 || d0 >= 1e99) { failed <- failed + 1L; next }
      ref[r] <- d0 - d1
    }
    ref <- ref[!is.na(ref)]
    # (a statistic within 1e-6 of 0 is a refit on the boundary, its sign rounding noise: it
    # counts as 0, not as positive)
    pos <- ref[ref > 1e-6]
    out$boot <- ref; out$bootstrap <- bootstrap; out$boot_failed <- failed
    out$boot_extreme <- sum(stat < pos); out$boot_positive <- length(pos)
    out$p_boot <- (1 + out$boot_extreme) / (1 + length(pos))
  }
  out$seed <- seed; out$notes <- notes
  structure(out, class = "hlm_vartest")
}

# the printout, line by line (the built-in engine writes the same lines)
.vt_lines <- function(x) {
  fp <- function(p) if (is.null(p) || is.na(p)) "" else if (p < 0.001) "<0.001" else sprintf("%.3f", p)
  what <- if (x$against_ols) "the model without random effects (least squares)" else "the smaller model"
  lab <- if (identical(x$method, "REML")) "Deviance (REML)" else "Deviance"
  c(paste0("Test of variance components: the larger model against ", what),
    "",
    sprintf("%-16s %16s %12s", "Model", lab, "Parameters"),
    sprintf("%-16s %16.6f %12d", "Smaller model", x$deviance[1], as.integer(x$npar[1])),
    sprintf("%-16s %16.6f %12d", "Larger model", x$deviance[2], as.integer(x$npar[2])),
    "",
    sprintf("Likelihood-ratio statistic (deviance difference) = %.5f", x$statistic),
    "",
    sprintf("%-62s %s", "Reference distribution", "p-value"),
    sprintf("%-62s %s", sprintf("chi-square with %d d.f. (HLM's)", as.integer(x$df)), fp(x$p_chisq)),
    if (!is.null(x$p_mixture)) sprintf("%-62s %s", sprintf("50:50 mixture of chi-squares with %d and %d d.f.", as.integer(x$mixture_df[1]), as.integer(x$mixture_df[2])), fp(x$p_mixture)),
    if (!is.null(x$p_exact)) sprintf("%-62s %s", sprintf("exact restricted LRT (%s simulated values, seed %s)", format(x$nsim, big.mark = ","), format(x$seed)), fp(x$p_exact)),
    if (!is.null(x$p_boot)) sprintf("%-62s %s", sprintf("parametric bootstrap (%s data sets, seed %s)", format(x$bootstrap, big.mark = ","), format(x$seed)), fp(x$p_boot)),
    if (!is.null(x$p_boot)) sprintf("  %d of the %d positive bootstrap statistics exceed the observed one%s", as.integer(x$boot_extreme), as.integer(x$boot_positive),
                                    if (x$boot_failed) sprintf("; %d refit%s failed", x$boot_failed, if (x$boot_failed > 1) "s" else "") else ""),
    "",
    "A variance can't be below zero, so under the smaller model the statistic is often exactly 0 and HLM's",
    "chi-square p-value is too large; the mixture, exact and bootstrap p-values allow for that.",
    if (length(x$notes)) c("", x$notes))
}

#' @export
print.hlm_vartest <- function(x, ...) {
  cat(.vt_lines(x), sep = "\n")
  invisible(x)
}
