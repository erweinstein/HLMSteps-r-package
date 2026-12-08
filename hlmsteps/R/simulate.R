# Fake-data simulation (Gelman, Hill & Vehtari, 2020, ch. 5; Gelman et al., 2020, "Bayesian
# workflow"): data simulated from a fitted two-level model, or from the same model with
# other values of its parameters, on the same units and predictors; the model refitted to
# each simulated data set; and the estimates compared with the values that made the data.
# It checks that the model recovers known values, and gives simulation-based power for
# designs the formulas of Optimal Design don't cover (binary outcomes, random slopes,
# unbalanced data; Kumle, Vo & Draschkow, 2021).
#
# Each replicate draws, after set.seed(seed), the random effects unit by unit (u_j = L z_j,
# z_j standard normal, L the lower Cholesky factor of T, with a zero column where T is
# singular), then the level-1 residuals (normal outcomes) or uniforms (Bernoulli
# outcomes: y = 1 when the uniform is below the probability) record by record, the
# records in unit order. HLMSteps' built-in engine draws the same numbers.

.sim_refuse <- "fake-data simulation is available for two-level linear models and Bernoulli models estimated by PQL, without weights, FIRC, known variances, constraints, a level-1 variance model, imputation or spatial dependence, as yet"

# the lower Cholesky factor of a covariance matrix, with a zero column where it is
# singular (a variance of zero, or a correlation of 1)
.sim_chol <- function(T) {
  q <- nrow(T); L <- matrix(0, q, q)
  for (j in seq_len(q)) {
    d <- T[j, j] - sum(L[j, seq_len(j - 1)]^2)
    if (!(d > 1e-12 * max(T[j, j], 1e-300))) next
    L[j, j] <- sqrt(d)
    if (j < q) for (i in (j + 1):q) L[i, j] <- (T[i, j] - sum(L[i, seq_len(j - 1)] * L[j, seq_len(j - 1)])) / L[j, j]
  }
  L
}

.sim_tau_msg <- function(q) paste0("tau must be a ", q, " x ", q, " matrix or ", if (q == 1) "1 variance" else paste(q, "variances"))

.sim_check <- function(fit) {
  st <- fit$spec$settings
  if (!inherits(fit, "hlm_fit") || inherits(fit, c("hlm4_fit", "hlm_crossed_fit")) || fit$spec$levels != 2 ||
      !st$family %in% c("normal", "bernoulli") || (st$family == "bernoulli" && st$method != "PQL") ||
      !is.null(st$weights) || !is.null(st$hetero) || isTRUE(st[["firc"]]) || !is.null(st$vknown) || length(st$constraints) ||
      !is.null(st$autoimpute) || !is.null(st$bayes) || !is.null(st$hmlm) || !is.null(st$mhlm) || !is.null(st$spatial) ||
      !is.null(fit$pv) || !is.null(st$trials) || !is.null(st$exposure) || isTRUE(st$overdispersion) || is.null(fit$build$Z2))
    stop(.sim_refuse, call. = FALSE)
}

#' Fake-data simulation: recovery of known values and simulation-based power
#'
#' Simulates data from a two-level model on the units and predictors of a fit, with the
#' fit's estimates or other values of the fixed effects, \eqn{T} and \eqn{\sigma^2};
#' refits the model to each simulated data set; and compares the estimates with the
#' values that made the data: their average (bias), their spread against the average
#' standard error, the coverage of the confidence intervals, and the power (the share of
#' replicates whose test of each fixed effect is significant). With the fit's own
#' estimates it checks that the model recovers what it claims to; with a smaller effect
#' it gives the power to detect that effect with these units, for models Optimal Design's
#' formulas don't cover (Bernoulli outcomes, random slopes, unbalanced data). A linear model
#' fitted with `estimation(df = "Satterthwaite")` or `"Kenward-Roger"` uses those d.f. (and
#' Kenward and Roger's SEs) in each replicate's tests and intervals, so their coverage with
#' few units can be checked against HLM's d.f.
#'
#' @param fit a two-level linear model, or a Bernoulli model fitted by PQL, from
#'   [run_model()].
#' @param nsim number of simulated data sets.
#' @param gamma values of the fixed effects: all of them in order, or some of them named as
#'   in `names(coef(fit))` (e.g. `c("01" = 0.2)`); the rest are the fit's estimates.
#' @param tau the level-2 covariance matrix \eqn{T}, or its variances alone (the fit's
#'   correlations kept); default the fit's.
#' @param sigma2 the level-1 variance (linear models); default the fit's.
#' @param alpha the significance level of the tests and 1 - the confidence level of the
#'   intervals.
#' @param seed the random number seed.
#' @return an object of class `hlm_simulation`: `fixed` (per fixed effect: the true value,
#'   the mean estimate, bias, SD of the estimates, mean SE, coverage and power),
#'   `variance` (per variance component: the true value, the mean and median estimate),
#'   `estimates` (one row per replicate), `nsim`, `failed` (refits that failed) and
#'   `not_converged`.
#' @examples
#' x <- function(f) system.file("extdata", f, package = "hlmsteps")
#' d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
#' f <- run_model(hlm_model(d, "mathach") |> level1("ses", center = "group") |>
#'   level2("intercept", "sector", random = TRUE))
#' # how often would a sector difference of 0.5 points be detected with these schools?
#' simulate_model(f, nsim = 20, gamma = c("01" = 0.5))
#' @references
#' Gelman, A., Hill, J., & Vehtari, A. (2020). Regression and other stories. Cambridge
#' University Press.
#'
#' Kumle, L., Vo, M. L.-H., & Draschkow, D. (2021). Estimating power in (generalized)
#' linear mixed models: An open introduction and tutorial in R. Behavior Research Methods,
#' 53(6), 2528-2543.
#' @export
simulate_model <- function(fit, nsim = 100, gamma = NULL, tau = NULL, sigma2 = NULL, alpha = 0.05, seed = 1) {
  .sim_check(fit)
  if (!is.numeric(nsim) || length(nsim) != 1 || nsim < 1 || nsim != round(nsim) || nsim > 10000) stop("nsim must be a whole number from 1 to 10,000")
  if (!is.numeric(alpha) || length(alpha) != 1 || alpha <= 0 || alpha >= 1) stop("alpha must be between 0 and 1")
  b <- fit$build; bern <- fit$spec$settings$family == "bernoulli"
  g0 <- fit$gamma; p <- length(g0)
  if (!is.null(gamma)) {
    if (!is.numeric(gamma) || any(!is.finite(gamma))) stop("gamma must be numbers")
    if (is.null(names(gamma))) {
      if (length(gamma) != p) stop("gamma must give all ", p, " fixed effects, or name the ones it changes")
      g0[] <- gamma
    } else {
      bad <- setdiff(names(gamma), names(g0))
      if (length(bad)) stop("no fixed effect named ", bad[1], " (the names are ", paste(names(g0), collapse = ", "), ")")
      g0[names(gamma)] <- gamma
    }
  }
  T0 <- fit$tau2; q <- ncol(b$Z2)
  if (!is.null(tau)) {
    if (!is.matrix(tau)) {
      # the variances, with the fit's correlations
      if (length(tau) != q || !is.numeric(tau) || any(!is.finite(tau)) || any(tau < 0)) stop(.sim_tau_msg(q), " (at least 0)")
      sd0 <- sqrt(pmax(diag(as.matrix(T0)), 0)); R <- as.matrix(T0) / outer(sd0, sd0); R[!is.finite(R)] <- 0; diag(R) <- 1
      tau <- R * outer(sqrt(tau), sqrt(tau))
    }
    if (any(dim(tau) != q) || any(!is.finite(tau)) || any(abs(tau - t(tau)) > 1e-10 * max(1, abs(tau))) ||
        min(eigen(tau, symmetric = TRUE, only.values = TRUE)$values) < -1e-10 * max(1, abs(tau)))
      stop(.sim_tau_msg(q), ": a symmetric matrix must be positive semidefinite")
    T0[] <- tau
  }
  s20 <- if (bern) NA_real_ else fit$sigma2
  if (!bern && !is.null(sigma2)) {
    if (!is.numeric(sigma2) || length(sigma2) != 1 || !is.finite(sigma2) || sigma2 <= 0) stop("sigma2 must be a number above 0")
    s20 <- sigma2
  }
  L <- .sim_chol(T0)
  n <- nrow(b$X); J <- max(b$g2); ord <- order(b$g2, seq_len(n))
  xb <- drop(b$X %*% g0)
  spec <- fit$spec; out <- spec$outcome
  k1 <- match(tolower(out), tolower(names(spec$data$l1))); rows <- b$d$.row
  if (is.na(k1) || is.null(rows)) stop(.sim_refuse, call. = FALSE)
  set.seed(seed)
  res <- vector("list", nsim); failed <- 0L; nc <- 0L
  for (r in seq_len(nsim)) {
    U <- matrix(stats::rnorm(J * q), J, q, byrow = TRUE) %*% t(L)
    eta <- xb + rowSums(b$Z2 * U[b$g2, , drop = FALSE])
    e <- numeric(n)
    y <- if (bern) { e[ord] <- stats::runif(n); as.numeric(e < stats::plogis(eta)) }
         else { e[ord] <- stats::rnorm(n); eta + sqrt(s20) * e }
    s <- spec; s$data$l1[[k1]][rows] <- y
    f <- tryCatch(suppressWarnings(run_model(s)), error = function(err) NULL)
    if (is.null(f)) { failed <- failed + 1L; next }
    if (!isTRUE(f$converged)) nc <- nc + 1L
    # (with estimation(df = ), each refit's small-sample SEs and d.f.)
    ss <- f$small_sample
    se <- if (!is.null(ss)) ss$se else sqrt(diag(f$vcov)); dfr <- if (!is.null(ss)) ss$df else f$df; tt <- f$gamma / se
    res[[r]] <- list(gamma = unname(f$gamma), se = unname(se), df = unname(dfr), p = p_t(unname(tt), unname(dfr)),
                     tau = diag(as.matrix(f$tau2)), sigma2 = if (bern) NA_real_ else f$sigma2)
  }
  ok <- !vapply(res, is.null, TRUE)
  if (!any(ok)) stop("every refit failed")
  m <- function(k) do.call(rbind, lapply(res[ok], `[[`, k))
  G <- m("gamma"); S <- m("se"); D <- m("df"); P <- m("p")
  crit <- stats::qt(1 - alpha / 2, D)
  fx <- fixed_effects(fit)
  fixed <- data.frame(l1 = fx$l1, l2 = fx$l2, effect = fx$effect, true = unname(g0), mean = colMeans(G),
                      bias = colMeans(G) - unname(g0), sd = if (sum(ok) > 1) apply(G, 2, stats::sd) else NA_real_,
                      mean_se = colMeans(S), coverage = colMeans(abs(G - rep(unname(g0), each = nrow(G))) <= crit * S),
                      power = colMeans(P < alpha), stringsAsFactors = FALSE, row.names = NULL)
  Tm <- m("tau"); vn <- .or(colnames(fit$tau2), paste0("u", seq_len(q) - 1))
  variance <- data.frame(effect = c(paste0("tau(", vn, ")"), if (!bern) "sigma2"),
                         true = c(diag(T0), if (!bern) s20), mean = c(colMeans(Tm), if (!bern) mean(m("sigma2"))),
                         median = c(apply(Tm, 2, stats::median), if (!bern) stats::median(m("sigma2"))), stringsAsFactors = FALSE, row.names = NULL)
  est <- data.frame(replicate = which(ok), G, Tm, check.names = FALSE)
  names(est) <- c("replicate", names(g0), paste0("tau_", vn))
  if (!bern) est$sigma2 <- m("sigma2")
  structure(list(fixed = fixed, variance = variance, estimates = est, nsim = nsim, failed = failed, not_converged = nc,
                 alpha = alpha, seed = seed, family = fit$spec$settings$family, J = J, n = n, outcome = out),
            class = "hlm_simulation")
}


# the tables of the printout, line by line (the built-in engine writes the same lines)
.sim_table <- function(x) {
  lab <- paste(x$fixed$l1, x$fixed$l2, sep = ", ")
  w <- max(nchar(c(lab, x$variance$effect)), 10)
  num <- function(v, d) ifelse(is.finite(v), formatC(v, format = "f", digits = d, width = 10), formatC("", width = 10))
  c("", "Fixed effects",
    paste0(strrep(" ", w), " ", paste0(formatC(c("true", "mean", "bias", "SD", "mean SE", "coverage", "power"), width = 10), collapse = "")),
    vapply(seq_along(lab), function(i) with(x$fixed[i, ], paste0(formatC(lab[i], width = -w), " ",
      paste0(num(c(true, mean, bias, sd, mean_se), 4), collapse = ""), paste0(num(c(coverage, power), 3), collapse = ""))), ""),
    "", "Variance components", paste0(strrep(" ", w), " ", paste0(formatC(c("true", "mean", "median"), width = 10), collapse = "")),
    vapply(seq_len(nrow(x$variance)), function(i) with(x$variance[i, ], paste0(formatC(effect, width = -w), " ",
      paste0(num(c(true, mean, median), 4), collapse = ""))), ""))
}

#' @export
print.hlm_simulation <- function(x, ...) {
  cat("Fake-data simulation: ", x$nsim, " data sets simulated from the model (", x$J, " units, ", x$n,
      " records, ", if (x$family == "bernoulli") "Bernoulli" else "normal", " outcome; seed ", x$seed, ") and refitted\n", sep = "")
  if (x$failed) cat("  ", x$failed, " refit", if (x$failed > 1) "s" else "", " failed and ", if (x$failed > 1) "are" else "is", " left out\n", sep = "")
  if (x$not_converged) cat("  ", x$not_converged, " refit", if (x$not_converged > 1) "s" else "", " didn't converge\n", sep = "")
  cat(.sim_table(x), sep = "\n")
  cat("", paste0("Mean: of the estimates; SD: their standard deviation over the data sets, to compare with the mean SE; coverage: of the ",
      format(100 * (1 - x$alpha)), "% intervals; power: the share of data sets whose test of the effect has p < ", format(x$alpha)), sep = "\n")
  invisible(x)
}
