# The cluster bootstrap for linear two- and three-level models (Dec 8, 2026): the top-level
# units (schools) are drawn with replacement, keeping each one's records together, and the
# model is refitted to each such data set; the spread of the estimates across the data sets
# estimates their sampling variability without relying on the model's assumptions about
# the distributions of the random effects and residuals (Davison & Hinkley, 1997, sec. 3.8;
# Field & Welsh, 2007; Van der Leeden, Meijer & Busing, 2008). A parametric bootstrap
# (data simulated from the fitted model, as simulate_model() does) is offered beside it.
#
# Each data set draws, after set.seed(seed), sample.int(K, K, replace = TRUE) top-level
# units (lmeresampler's case bootstrap draws the same indices, sample(seq_along(groups),
# replace = TRUE), for groups in the same order); a unit drawn twice enters as two units
# (lmeresampler keeps the duplicate's ID, so lme4 merges the copies into one unit; the
# copies are separate draws, so here they are separate units, as in Field & Welsh). The
# predictors keep their values (centered as in the data). The intervals are lmeresampler's
# (and the boot package's): the percentile interval (the bootstrap estimates' quantiles,
# type 7), the basic interval (2 * estimate - those quantiles, reversed) and the normal
# interval (estimate - bias -+ z * bootstrap SE).

.boot_refuse <- paste("the cluster bootstrap is computed for linear two- and three-level models by REML or full ML, without sampling weights,",
                       "a level-1 variance model, known variances, FIRC, constraints, Bayes modal estimation, plausible values or imputation, as yet")

# the build of one cluster-bootstrap data set: the drawn top-level units, in order, each
# a new unit
.boot_build <- function(b, idx) {
  three <- !is.null(b$g3); top <- if (three) b$g3 else b$g2
  rows <- split(seq_along(top), top)[idx]
  r <- unlist(rows, use.names = FALSE); k <- rep(seq_along(rows), lengths(rows))
  nb <- b
  nb$y <- b$y[r]; nb$X <- b$X[r, , drop = FALSE]; nb$Z2 <- b$Z2[r, , drop = FALSE]
  if (!is.null(b$Z3)) nb$Z3 <- b$Z3[r, , drop = FALSE]
  if (three) { nb$g3 <- k; key <- paste(k, b$g2[r]); nb$g2 <- match(key, unique(key)) } else nb$g2 <- k
  nb
}

# a fit's estimates: the fixed effects, sigma^2, each T on and below the diagonal
.boot_stats <- function(gamma, s2, T2, T3, z2, z3, xn) {
  lt <- function(T, z, lev) { if (!length(T)) return(NULL); i <- which(lower.tri(T, diag = TRUE), arr.ind = TRUE); i <- i[order(i[, 2], i[, 1]), , drop = FALSE]
    stats::setNames(T[i], ifelse(i[, 1] == i[, 2], sprintf("Var(%s), level %d", z[i[, 1]], lev), sprintf("Cov(%s, %s), level %d", z[i[, 2]], z[i[, 1]], lev))) }
  c(stats::setNames(gamma, xn), sigma2 = s2, lt(T2, z2, 2), lt(T3, z3, 3))
}

#' The cluster bootstrap: how much would the estimates vary across samples of units?
#'
#' Draws the top-level units (schools, say) with replacement, keeping each unit's records
#' together, refits the model to each such data set, and summarizes how the estimates
#' vary across the data sets: their standard deviation (the bootstrap standard error),
#' their bias, and three intervals (percentile, basic and normal; as lmeresampler's
#' `confint()` and the boot package give them). Because the units are the independent
#' pieces of a multilevel data set, resampling them mimics drawing a new sample of units
#' from the same population, without relying on the model's normality assumptions; a
#' bootstrap SE close to the model-based SE supports the model's SE, and one much larger
#' (as with the robust SE) suggests the model understates the uncertainty.
#' `type = "parametric"` instead simulates each data set from the fitted model, which
#' relies on its assumptions.
#'
#' A unit drawn twice enters the bootstrap data set as two units. lmeresampler's case
#' bootstrap draws the same units for the same seed but keeps a duplicate's ID, so that
#' lme4 treats the copies as one larger unit.
#' @param fit a two- or three-level linear, Bernoulli, binomial or Poisson model from
#'   [run_model()]. For binary and count outcomes each data set is refitted by the fit's own
#'   method (PQL, AGQ, Laplace or Laplace-6), with its predictors centred anew, and only the
#'   cluster bootstrap is offered.
#' @param B number of bootstrap data sets.
#' @param type "cluster" (resample the top-level units) or "parametric" (simulate from the
#'   fit).
#' @param level the confidence level of the intervals.
#' @param seed random number seed.
#' @param keep how many of the drawn data sets' units to keep (for showing what a
#'   bootstrap sample looks like).
#' @return an object of class `hlm_bootstrap`: `table` (per parameter: the estimate, the
#'   bootstrap mean, bias and SE, the model-based SE, and the intervals), `replicates`
#'   (one row per data set), `draws` (the units drawn for the first `keep` data sets),
#'   `units` (the top-level units' IDs and sizes) and the settings.
#' @examples
#' x <- function(f) system.file("extdata", f, package = "hlmsteps")
#' d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
#' f <- run_model(hlm_model(d, "mathach") |> level1("ses", center = "group") |>
#'   level2("intercept", "sector", random = TRUE) |> level2("ses", random = FALSE))
#' cluster_bootstrap(f, B = 50)
#' @references
#' Davison, A. C., & Hinkley, D. V. (1997). *Bootstrap methods and their application*.
#' Cambridge University Press.
#'
#' Field, C. A., & Welsh, A. H. (2007). Bootstrapping clustered data. *Journal of the Royal
#' Statistical Society: Series B, 69*(3), 369-390.
#'
#' Loy, A., & Korobova, J. (2022). Bootstrapping clustered data in R using lmeresampler.
#' *The R Journal, 14*(4), 103-120. https://doi.org/10.32614/RJ-2023-015
#'
#' Van der Leeden, R., Meijer, E., & Busing, F. M. T. A. (2008). Resampling multilevel
#' models. In J. de Leeuw & E. Meijer (Eds.), *Handbook of multilevel analysis* (pp.
#' 401-433). Springer.
#' @export
cluster_bootstrap <- function(fit, B = 1000, type = c("cluster", "parametric"), level = 0.95, seed = 1, keep = 20) {
  type <- match.arg(type)
  if (!is.numeric(B) || length(B) != 1 || B < 2) stop("B must be at least 2")
  if (!is.numeric(level) || length(level) != 1 || !(level > 0 && level < 1)) stop("level must be between 0 and 1")
  # Bernoulli, binomial and Poisson models: each data set refitted by run_model() (R/resample_glmm.R)
  if (.glmm_is(fit)) return(.boot_glmm(fit, B, type, level, seed, keep))
  .vt_check(fit, .boot_refuse)
  b <- fit$build; three <- !is.null(b$g3); top <- if (three) b$g3 else b$g2; K <- max(top)
  reml <- fit$method == "REML"; diag_only <- identical(fit$spec$settings$tau, "diagonal")
  z2 <- colnames(b$Z2); z3 <- if (three) colnames(b$Z3) else character(0); xn <- names(fit$gamma)
  t0 <- .boot_stats(unname(fit$gamma), fit$sigma2, as.matrix(fit$tau2), if (three) as.matrix(fit$tau3), z2, z3, xn)
  draw <- if (type == "parametric") .vt_draws(fit, b)
  set.seed(seed)
  rep <- matrix(NA_real_, B, length(t0), dimnames = list(NULL, names(t0)))
  draws <- vector("list", min(keep, B)); failed <- 0L
  for (r in seq_len(B)) {
    if (type == "cluster") {
      idx <- sample.int(K, K, replace = TRUE)
      if (r <= keep) draws[[r]] <- idx
      bb <- .boot_build(b, idx)
    } else { bb <- b; bb$y <- draw() }
    o <- tryCatch({
      pr <- .prep(bb); rf <- .vt_refit(bb, reml, diag_only, fit$theta)
      .deviance(rf$par, pr, reml, diag_only, detail = TRUE)
    }, error = function(e) NULL)
    if (is.null(o) || is.null(o$Rx)) { failed <- failed + 1L; next }
    rep[r, ] <- .boot_stats(o$gamma, o$s2, o$s2 * tcrossprod(o$L2), if (three) o$s2 * tcrossprod(o$L3), z2, z3, xn)
  }
  .boot_finish(fit, t0, rep, draws, failed, B, type, level, seed)
}

# the summary of the replicates: the table, the draws kept, the units
.boot_finish <- function(fit, t0, rep, draws, failed, B, type, level, seed) {
  b <- fit$build; three <- !is.null(b$g3); top <- if (three) b$g3 else b$g2; K <- max(top); xn <- names(fit$gamma)
  ok <- stats::complete.cases(rep); R <- rep[ok, , drop = FALSE]
  if (nrow(R) < 2) stop("the model couldn't be refitted to the bootstrap data sets")
  a <- (1 + c(-level, level)) / 2
  q <- apply(R, 2, stats::quantile, probs = a, names = FALSE)
  bmean <- colMeans(R); bse <- apply(R, 2, stats::sd); bias <- bmean - t0; zq <- stats::qnorm((1 + level) / 2)
  p <- length(xn)
  mse <- c(sqrt(diag(as.matrix(fit$vcov))), rep(NA_real_, length(t0) - p))
  rse <- c(if (!is.null(fit$vcov_robust)) sqrt(diag(as.matrix(fit$vcov_robust))) else rep(NA_real_, p), rep(NA_real_, length(t0) - p))
  dfx <- c(fit$df, rep(NA_real_, length(t0) - p))
  wt <- stats::qt((1 + level) / 2, dfx)
  fx <- fixed_effects(fit)
  lab <- c(paste0(fx$l1, ", ", fx$l2, " ", fx$effect), names(t0)[-seq_len(p)])
  tab <- data.frame(parameter = lab, group = c(rep("fixed", p), rep("variance", length(t0) - p)), estimate = unname(t0),
                    boot_mean = unname(bmean), bias = unname(bias), boot_se = unname(bse), model_se = mse, robust_se = rse,
                    perc_lower = q[1, ], perc_upper = q[2, ], basic_lower = 2 * t0 - q[2, ], basic_upper = 2 * t0 - q[1, ],
                    norm_lower = t0 - bias - zq * bse, norm_upper = t0 - bias + zq * bse,
                    model_lower = t0 - wt * mse, model_upper = t0 + wt * mse, stringsAsFactors = FALSE, row.names = NULL)
  sizes <- as.vector(table(factor(top, levels = seq_len(K))))
  ids <- .inf_ids(fit, if (three) 3 else 2)
  structure(list(table = tab, replicates = R, draws = draws[!vapply(draws, is.null, TRUE)], units = data.frame(id = ids, n = sizes, stringsAsFactors = FALSE),
                 B = B, type = type, level = level, seed = seed, failed = failed, method = fit$method, levels = fit$spec$levels,
                 K = K, n = length(b$y), family = .or(fit$spec$settings$family, "normal")), class = "hlm_bootstrap")
}

.boot_lines <- function(x) {
  t <- x$table; L <- format(100 * x$level)
  w <- max(nchar(t$parameter), 24)
  f <- function(v, d = 5) ifelse(is.na(v), formatC("--", width = 11), formatC(v, format = "f", digits = d, width = 11))
  ci <- function(a, b) ifelse(is.na(a), formatC("--", width = 22), formatC(sprintf("(%.4f, %.4f)", a, b), width = 22))
  lev <- if (x$levels == 3) "level-3" else "level-2"
  head1 <- sprintf("%s %11s %11s %11s %11s %22s %22s", formatC("", width = -w), "Estimate", "Boot. SE", "Model SE", "Bias", paste0(L, "% percentile"), paste0(L, "% model-based"))
  fx <- t[t$group == "fixed", ]; vc <- t[t$group == "variance", ]
  glmm <- !is.null(x$family) && x$family != "normal"
  c(if (x$type == "cluster") sprintf("Cluster bootstrap: %s data sets, each drawing %d %s units with replacement (their %s records kept together); seed %s",
                                     format(x$B, big.mark = ","), x$K, lev, "level-1", format(x$seed)),
    if (glmm) sprintf("Each data set refitted by %s, its predictors centred anew", x$method)
    else sprintf("Parametric bootstrap: %s data sets simulated from the fitted model (%s); seed %s", format(x$B, big.mark = ","), x$method, format(x$seed)),
    if (x$failed) sprintf("%d refit%s failed and %s left out", x$failed, if (x$failed > 1) "s" else "", if (x$failed > 1) "are" else "is"),
    "", "Fixed effects", head1,
    sprintf("%s %s%s%s%s %s %s", formatC(fx$parameter, width = -w), f(fx$estimate), f(fx$boot_se), f(fx$model_se), f(fx$bias),
            ci(fx$perc_lower, fx$perc_upper), ci(fx$model_lower, fx$model_upper)),
    "", "Variance components",
    sprintf("%s %11s %11s %11s %22s %22s", formatC("", width = -w), "Estimate", "Boot. SE", "Bias", paste0(L, "% percentile"), paste0(L, "% basic")),
    sprintf("%s %s%s%s %s %s", formatC(vc$parameter, width = -w), f(vc$estimate), f(vc$boot_se), f(vc$bias), ci(vc$perc_lower, vc$perc_upper), ci(vc$basic_lower, vc$basic_upper)),
    "",
    "Boot. SE: the standard deviation of the estimates across the bootstrap data sets. Percentile interval: the middle",
    sprintf("%s%% of those estimates; basic interval: the estimate minus the bootstrap estimates' deviations from it; model-based:", L),
    "the estimate plus or minus t times the model-based SE (HLM's d.f.). Where the bootstrap SE is close to the model's,",
    "the model's SE is supported; where it is much larger, the model understates the uncertainty.")
}

#' @export
print.hlm_bootstrap <- function(x, ...) { cat(.boot_lines(x), sep = "\n"); invisible(x) }
