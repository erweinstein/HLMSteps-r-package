# Prior predictive checks (Gabry, Simpson, Vehtari, Betancourt & Gelman, 2019; Gelman et
# al., 2020, "Bayesian workflow"): data sets simulated from the priors alone, on the
# model's units and predictors, compared with the data. Priors that put most of their
# weight on impossible data (math scores of 10,000, every school all 0 or all 1) show up
# before any fitting. The draws for each data set, after set.seed(seed): the fixed effects
# (rnorm), sigma^2 (1 / rgamma), the level-2 covariance matrix (Huang-Wand: the a_k by
# 1 / rgamma, then an inverse-Wishart draw; or an inverse-Wishart draw), the random effects
# unit by unit (u_j = L z_j), then the level-1 residuals (normal outcomes) or uniforms
# (Bernoulli outcomes) record by record in unit order. HLMSteps' built-in engine draws the
# same numbers.

.pc_refuse <- "the prior predictive check is for two-level linear or Bernoulli models, without weights, FIRC, known variances, constraints or a level-1 variance model, as yet"

.pc_stats <- function(binary) {
  s <- list(mean = function(y, g) mean(y), sd = function(y, g) stats::sd(y), min = function(y, g) min(y), max = function(y, g) max(y),
            sd_unit_means = function(y, g) stats::sd(tapply(y, g, mean)))
  if (binary) { s$min <- NULL; s$max <- NULL; s$prop_units_constant <- function(y, g) mean(tapply(y, g, function(z) length(unique(z)) == 1)) }
  s
}

#' Prior predictive checks
#'
#' Simulates data sets from the priors of a Bayesian fit ([bayesian()], [bayes_priors()])
#' on the model's units and predictors, before any data are used, and compares their
#' statistics with the data's. A prior that makes the observed data look extreme, or that
#' mostly generates impossible data, is a poor description of what is known before seeing
#' the data (Gabry et al., 2019). The priors must be proper: the flat priors on
#' \eqn{\sigma} and on a single random effect's SD can't be simulated from, so choose an
#' inverse-gamma prior on \eqn{\sigma^2} (`sigma = c(shape, rate)`) and a Huang-Wand
#' (`tau = "huangwand"`, half-Cauchy for one random effect) or inverse-Wishart prior on
#' \eqn{T}.
#'
#' @param spec a two-level specification from [hlm_model()] (linear or Bernoulli outcome).
#' @param priors priors from [bayes_priors()].
#' @param ndraws number of simulated data sets.
#' @param seed the random number seed.
#' @return An object of class `hlm_priorcheck`: `table` (per statistic: the observed value,
#'   the simulated data sets' median and 2.5% and 97.5% quantiles, and the share at or
#'   above the observed value) and `replicated` (the simulated statistics).
#' @references
#' Gabry, J., Simpson, D., Vehtari, A., Betancourt, M., & Gelman, A. (2019). Visualization
#' in Bayesian workflow. Journal of the Royal Statistical Society: Series A, 182(2),
#' 389-402.
#' @export
prior_check <- function(spec, priors = bayes_priors(sigma = c(1, 1), tau = "huangwand"), ndraws = 200, seed = 1) {
  if (inherits(spec, "hlm_fit")) spec <- spec$spec
  st <- spec$settings; fam <- .or(st$family, "normal")
  if (!inherits(spec, "hlm_spec") || inherits(spec, "hlm4_spec") || spec$levels != 2 || !fam %in% c("normal", "bernoulli") ||
      !is.null(st$weights) || !is.null(st$hetero) || isTRUE(st[["firc"]]) || !is.null(st$vknown) || length(st$constraints) ||
      !is.null(st$autoimpute) || !is.null(st$hmlm) || !is.null(st$mhlm) || !is.null(st$spatial))
    stop(.pc_refuse, call. = FALSE)
  if (!is.numeric(ndraws) || length(ndraws) != 1 || ndraws < 2 || ndraws > 5000 || ndraws != round(ndraws)) stop("ndraws must be a whole number from 2 to 5,000")
  if (fam == "normal" && !is.numeric(priors$sigma))
    stop("the flat prior on sigma is improper, so data can't be simulated from it: give an inverse-gamma prior on sigma^2, sigma = c(shape, rate)", call. = FALSE)
  if (!is.numeric(priors$gamma_sd) || priors$gamma_sd <= 0) stop("gamma_sd must be a positive number", call. = FALSE)
  b <- .build(spec); y <- b$y; X <- b$X; Z <- b$Z2; g <- b$g2; q <- ncol(Z); n <- length(y); J <- max(g); p <- ncol(X)
  tp <- .tau_prior(priors, q, Z, y, fam)
  if (q && tp$type %in% c("uniform", "uniform_var"))
    stop("the flat prior on the random effect's SD (or variance) is improper, so data can't be simulated from it: use tau = \"huangwand\" (half-Cauchy for one random effect) or \"invwishart\"", call. = FALSE)
  S <- NULL
  if (q && tp$type == "invwishart") S <- .prior_scale(spec, list(Z2 = Z, Z3 = matrix(0, n, 0), y = y), priors)$S2
  ord <- order(g, seq_len(n))
  stats_ <- .pc_stats(fam == "bernoulli")
  set.seed(seed)
  rep <- matrix(NA_real_, ndraws, length(stats_), dimnames = list(NULL, names(stats_)))
  for (s in seq_len(ndraws)) {
    gam <- stats::rnorm(p) * priors$gamma_sd
    s2 <- if (fam == "normal") 1 / stats::rgamma(1, priors$sigma[1], priors$sigma[2]) else NA
    eta <- drop(X %*% gam)
    if (q) {
      Tm <- if (tp$type == "huangwand") { a <- 1 / stats::rgamma(q, 0.5, 1 / tp$A^2); .riwish(tp$nu + q - 1, 2 * tp$nu * diag(1 / a, q)) }
            else .riwish(q + 1, S)
      U <- matrix(stats::rnorm(J * q), J, q, byrow = TRUE) %*% t(.sim_chol(Tm))
      eta <- eta + rowSums(Z * U[g, , drop = FALSE])
    }
    e <- numeric(n)
    yr <- if (fam == "bernoulli") { e[ord] <- stats::runif(n); as.numeric(e < stats::plogis(eta)) } else { e[ord] <- stats::rnorm(n); eta + sqrt(s2) * e }
    rep[s, ] <- vapply(stats_, function(f) f(yr, g), 0)
  }
  obs <- vapply(stats_, function(f) f(y, g), 0)
  q7 <- function(v, pr) stats::quantile(v, pr, names = FALSE, type = 7)
  tab <- data.frame(statistic = names(stats_), observed = obs, median = apply(rep, 2, q7, 0.5), lower = apply(rep, 2, q7, 0.025),
                    upper = apply(rep, 2, q7, 0.975), share_above = colMeans(rep >= rep(obs, each = ndraws)), stringsAsFactors = FALSE, row.names = NULL)
  structure(list(table = tab, replicated = rep, ndraws = ndraws, seed = seed, family = fam, gamma_sd = priors$gamma_sd,
                 sigma = if (fam == "normal") priors$sigma, tau = if (q) tp$type, nu = tp$nu, A = tp$A),
            class = "hlm_priorcheck")
}

# the printout, line by line (the built-in engine writes the same lines)
.pc_lines <- function(x) {
  f <- function(v) ifelse(is.finite(v), formatC(v, format = "g", digits = 5, width = 13), formatC(as.character(v), width = 13))
  t <- x$table; w <- max(nchar(t$statistic), 10)
  c(paste0("Prior predictive check: ", x$ndraws, " data sets simulated from the priors (seed ", x$seed, ")"),
    paste0("Priors: each fixed effect N(0, ", format(x$gamma_sd), "^2)",
           if (!is.null(x$sigma)) paste0("; sigma^2 inverse-gamma(", format(x$sigma[1]), ", ", format(x$sigma[2]), ")"),
           if (identical(x$tau, "huangwand")) paste0("; T Huang-Wand with ", format(x$nu), " d.f., scale(s) ", paste(vapply(x$A, function(a) format(signif(a, 4)), ""), collapse = ", "))
           else if (identical(x$tau, "invwishart")) "; T inverse-Wishart (the ML variances as its scale)"),
    "", paste0(formatC("", width = -w), "     observed       median         2.5%        97.5%   share >= obs"),
    vapply(seq_len(nrow(t)), function(i) paste0(formatC(t$statistic[i], width = -w), f(t$observed[i]), f(t$median[i]), f(t$lower[i]), f(t$upper[i]),
                                                formatC(t$share_above[i], format = "f", digits = 3, width = 15)), ""),
    "", "The simulated data should cover the plausible range of the outcome without piling up on impossible values.")
}

#' @export
print.hlm_priorcheck <- function(x, ...) {
  cat(.pc_lines(x), sep = "\n")
  invisible(x)
}
