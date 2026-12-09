# Two teaching views (Dec 8, 2026, evening).
#
# centering_slopes(): what a level-1 predictor's coefficient means under each centering
# (Raudenbush & Bryk, 2002, ch. 5). For outcome y and level-1 predictor x it gives
#   - the total slope: least squares of y on x, ignoring the units;
#   - the within-unit slope: least squares of y - ybar_j on x - xbar_j (the pooled slope
#     inside the units);
#   - the between-unit slope: least squares of the unit means ybar_j on xbar_j;
# and three random-intercept models fitted by the fit's own method (REML or ML):
#   - x group-mean centered with its unit mean at level 2: gamma10 is the within-unit slope
#     and gamma01 the between-unit slope;
#   - x grand-mean centered alone: gamma10 is a blend of the within and between slopes;
#   - x grand-mean centered with its unit mean at level 2: gamma10 is the within-unit slope
#     and gamma01 the contextual effect (between minus within).
# Records with a missing outcome or x are left out; the unit mean of x is computed by
# add_variable() ("mean(x)" at level 2) and named <x>_mean (with a number added if taken).
#
# pa_curves(): for a two-level Bernoulli, binomial or Poisson fit and one of its
# predictors x (as it enters the model, centered as specified), the curves of the
# probability (or rate) against x:
#   - the typical unit's (every random effect 0): h(gamma00 + gamma_x x);
#   - n_units units' own, their random effects drawn from N(0, T) after set.seed(seed)
#     (u = L z, z standard normal, units by rows), adding u0 + u_x x;
#   - the population average: E[h(eta + z'u)] over u ~ N(0, T), by Gauss-Hermite
#     quadrature (30, 15 or 8 points per random effect for one, two or three or more);
# with h the inverse logit (Bernoulli, binomial: the probability per trial) or exp
# (Poisson). The other predictors are held at 0 (their centering point). The population-
# average slope is the least-squares slope of logit (or log) of the averaged curve on x
# over the grid: for a binary outcome it is smaller than gamma_x (Zeger, Liang & Albert,
# 1988); for a count with no random slope on x it equals gamma_x.

.cs_refuse <- paste("the centering view is computed for two-level linear models by REML or full ML,",
                    "without sampling weights, a level-1 variance model, known variances, FIRC, constraints,",
                    "Bayes modal estimation, plausible values or imputation, as yet")

#' Within-unit, between-unit and total slopes of a level-1 predictor
#'
#' What a level-1 predictor's coefficient estimates depends on how it is centered
#' (Raudenbush & Bryk, 2002, ch. 5). `centering_slopes()` gives, for the fit's outcome and
#' a level-1 predictor `x`, the total, within-unit and between-unit least-squares slopes,
#' and the coefficients of three random-intercept models: `x` group-mean centered with its
#' unit mean at level 2 (the within and between slopes), `x` grand-mean centered alone (a
#' blend of the two), and `x` grand-mean centered with its unit mean (the within slope and
#' the contextual effect). It also returns each unit's means and range of `x`, for the
#' app's picture.
#'
#' @param fit a two-level linear fit from [run_model()] (its data, outcome and method are used).
#' @param x the name of a level-1 variable.
#' @return an object of class `hlm_centering`: `slopes` (a data frame of each slope and what
#'   it is), `units` (each unit's ID, number of records, means of `x` and the outcome, and
#'   range of `x`), `grand` (the grand means), `total_intercept`, `between_intercept`, the
#'   names of `x` and the outcome, and the method.
#' @references
#' Raudenbush, S. W., & Bryk, A. S. (2002). *Hierarchical linear models: Applications and
#' data analysis methods* (2nd ed.). Sage.
#' @examples
#' x <- function(f) system.file("extdata", f, package = "hlmsteps")
#' d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
#' f <- run_model(hlm_model(d, "mathach") |> level1("ses", center = "group") |>
#'   level2("intercept", random = TRUE))
#' centering_slopes(f, "ses")
#' @export
centering_slopes <- function(fit, x) {
  .vt_check(fit, .cs_refuse)
  if (!identical(as.integer(fit$spec$levels), 2L)) stop(.cs_refuse, call. = FALSE)
  D <- fit$spec$data; out <- fit$spec$outcome; id <- D$id2
  nm1 <- names(D$l1)
  kx <- match(tolower(x), tolower(nm1)); ky <- match(tolower(out), tolower(nm1))
  if (is.na(kx) || tolower(x) == tolower(id)) stop("'", x, "' is not a level-1 variable", call. = FALSE)
  xv <- D$l1[[kx]]; yv <- D$l1[[ky]]; g <- D$l1[[id]]
  ok <- !is.na(xv) & !is.na(yv) & g %in% D$l2[[id]]
  xv <- xv[ok]; yv <- yv[ok]; g <- factor(as.character(g[ok]), levels = unique(as.character(g[ok])))
  xb <- stats::ave(xv, g); yb <- stats::ave(yv, g)
  within <- sum((xv - xb) * (yv - yb)) / sum((xv - xb)^2)
  n <- as.vector(table(g)); xm <- as.vector(tapply(xv, g, mean)); ym <- as.vector(tapply(yv, g, mean))
  bt <- stats::coef(stats::lm(ym ~ xm)); tt <- stats::coef(stats::lm(yv ~ xv))
  # the unit mean of x at level 2
  mn <- paste0(nm1[kx], "_mean"); k <- 1
  while (tolower(mn) %in% tolower(c(names(D$l2), nm1))) { k <- k + 1; mn <- paste0(nm1[kx], "_mean", k) }
  dm <- add_variable(D, 2, mn, paste0("mean(", nm1[kx], ")"))
  meth <- fit$method
  fit1 <- function(sp) run_model(sp |> estimation(method = meth))
  fg <- fit1(hlm_model(dm, out) |> level1(nm1[kx], center = "group") |> level2("intercept", mn, random = TRUE) |>
               level2(nm1[kx], random = FALSE))
  fb <- fit1(hlm_model(dm, out) |> level1(nm1[kx], center = "grand") |> level2("intercept", random = TRUE) |>
               level2(nm1[kx], random = FALSE))
  fc <- fit1(hlm_model(dm, out) |> level1(nm1[kx], center = "grand") |> level2("intercept", mn, random = TRUE) |>
               level2(nm1[kx], random = FALSE))
  gm <- function(f, l1, l2) { fx <- fixed_effects(f); unname(f$gamma[fx$l1 == l1 & fx$l2 == l2]) }
  X <- toupper(nm1[kx]); M <- toupper(mn)
  slopes <- data.frame(
    slope = c("total", "within", "between", "group_within", "group_between", "grand_blend", "grand_within", "grand_contextual"),
    value = c(unname(tt[2]), within, unname(bt[2]), gm(fg, X, "INTRCPT"), gm(fg, "INTRCPT", M), gm(fb, X, "INTRCPT"),
              gm(fc, X, "INTRCPT"), gm(fc, "INTRCPT", M)),
    what = c("Total: least squares of the outcome on x, ignoring the units",
             "Within units: least squares inside the units (pooled)",
             "Between units: least squares of the unit means",
             "Group-mean centered x, unit mean at level 2: gamma10 (within)",
             "Group-mean centered x, unit mean at level 2: gamma01 (between)",
             "Grand-mean centered x alone: gamma10 (a blend)",
             "Grand-mean centered x, unit mean at level 2: gamma10 (within)",
             "Grand-mean centered x, unit mean at level 2: gamma01 (contextual = between - within)"),
    stringsAsFactors = FALSE)
  units <- data.frame(id = levels(g), n = n, x_mean = xm, y_mean = ym,
                      x_min = as.vector(tapply(xv, g, min)), x_max = as.vector(tapply(xv, g, max)), stringsAsFactors = FALSE)
  structure(list(slopes = slopes, units = units, grand = c(x = mean(xv), y = mean(yv)), total_intercept = unname(tt[1]),
                 between_intercept = unname(bt[1]), x = nm1[kx], outcome = nm1[ky], method = meth), class = "hlm_centering")
}

.cs_lines <- function(x) {
  s <- x$slopes; v <- stats::setNames(s$value, s$slope)
  w <- max(nchar(s$what))
  c(sprintf("Slopes of %s on %s, and what each centering estimates (%d units; %s)", toupper(x$outcome), toupper(x$x), nrow(x$units), x$method),
    "",
    sprintf("%s %12s", formatC("", width = -w), "Slope"),
    sprintf("%s %12.5f", formatC(s$what, width = -w), s$value),
    "",
    sprintf("With x group-mean centered, its coefficient is the within-unit slope (%.5f) and the unit mean's is the", v[["group_within"]]),
    sprintf("between-unit slope (%.5f). With x grand-mean centered alone, its coefficient (%.5f) mixes the two;", v[["group_between"]], v[["grand_blend"]]),
    sprintf("adding the unit mean makes it the within-unit slope again, and the unit mean's coefficient the contextual"),
    sprintf("effect (%.5f), the between-unit slope minus the within-unit one.", v[["grand_contextual"]]))
}

#' @export
print.hlm_centering <- function(x, ...) { cat(.cs_lines(x), sep = "\n"); invisible(x) }

.pa_refuse <- paste("the unit-specific and population-average curves are computed for two-level Bernoulli, binomial and Poisson",
                    "models (by any method), without plausible values or imputation, as yet")

#' Unit-specific and population-average curves for a binary or count outcome
#'
#' In a model for a binary outcome the curve of a typical unit (every random effect 0) is
#' not the average of the units' curves: averaging over the units flattens it, so the
#' population-average effect of a predictor is smaller than the unit-specific one (Zeger,
#' Liang & Albert, 1988). `pa_curves()` gives, against one predictor, the typical unit's
#' curve, the curves of units drawn from the fitted distribution of the random effects, and
#' their average (by Gauss-Hermite quadrature), with the slope of the averaged curve on the
#' link scale.
#'
#' @param fit a two-level Bernoulli, binomial or Poisson fit from [run_model()].
#' @param x a predictor in the model (level 1, on the intercept, or level 2, on the
#'   intercept's equation), as it enters the model (centered as specified).
#' @param n_units the number of units' curves to draw.
#' @param points the number of values of `x` (an even grid from its 1st to 99th percentile).
#' @param seed random number seed for the units' random effects.
#' @return an object of class `hlm_pa_curves`: `x` (the grid), `typical`, `average`,
#'   `units` (one row per unit drawn), the slopes, and the settings.
#' @references
#' Zeger, S. L., Liang, K.-Y., & Albert, P. S. (1988). Models for longitudinal data: A
#' generalized estimating equation approach. *Biometrics, 44*(4), 1049-1060.
#' @examples
#' x <- function(f) system.file("extdata", f, package = "hlmsteps")
#' h1 <- read.csv(x("hsb1.csv")); h1$high <- as.numeric(h1$mathach > 15)
#' d <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
#' f <- run_model(hlm_model(d, "high") |> outcome_distribution("bernoulli") |>
#'   level1("ses", center = "group") |> level2("intercept", random = TRUE))
#' pa_curves(f, "ses")
#' @export
pa_curves <- function(fit, x, n_units = 25, points = 41, seed = 1) {
  st <- fit$spec$settings
  if (!inherits(fit, "hlm_fit") || inherits(fit, c("hlm4_fit", "hlm_crossed_fit", "hmlm_fit", "hlm_combined")) || !is.null(fit$pv) ||
      !isTRUE(st$family %in% c("bernoulli", "binomial", "poisson")) || !identical(as.integer(fit$spec$levels), 2L) ||
      !is.null(st$bayes) || !is.null(fit$imputations) || isTRUE(st[["firc"]]))
    stop(.pa_refuse, call. = FALSE)
  fx <- fixed_effects(fit); X <- toupper(x); b <- fit$build
  i0 <- which(fx$l1 == "INTRCPT" & fx$l2 == "INTRCPT")
  ix <- which(fx$l1 == X & fx$l2 == "INTRCPT")
  lev <- 1L
  if (!length(ix)) { ix <- which(fx$l1 == "INTRCPT" & fx$l2 == X); lev <- 2L }
  if (length(i0) != 1 || length(ix) != 1) stop("'", x, "' is not a predictor of the model's intercept (level 1) or of its intercept's equation (level 2)", call. = FALSE)
  xc <- b$X[, ix]
  rg <- stats::quantile(xc, c(0.01, 0.99), names = FALSE)
  if (!(rg[2] > rg[1])) rg <- range(xc) + c(-0.5, 0.5)
  grid <- seq(rg[1], rg[2], length.out = points)
  Z <- colnames(b$Z2); q <- length(Z); T <- as.matrix(fit$tau2)
  zi <- match("INTRCPT", Z); zx <- if (lev == 1L) match(X, Z) else NA_integer_
  # z at each grid value: the intercept and x's slope, if random
  zg <- matrix(0, points, q)
  if (!is.na(zi)) zg[, zi] <- 1
  if (!is.na(zx)) zg[, zx] <- grid
  eta <- fit$gamma[i0] + fit$gamma[ix] * grid
  fam <- st$family
  h <- if (fam == "poisson") exp else stats::plogis
  link <- if (fam == "poisson") log else stats::qlogis
  L <- .sim_chol(T)
  set.seed(seed)
  U <- matrix(stats::rnorm(n_units * q), n_units, q, byrow = TRUE) %*% t(L)
  units <- t(vapply(seq_len(n_units), function(j) h(eta + drop(zg %*% U[j, ])), numeric(points)))
  # the population average by Gauss-Hermite quadrature over u = sqrt(2) L v
  nq <- c(30, 15, 8)[min(q, 3)]
  gh <- .gh(nq)
  V <- as.matrix(expand.grid(rep(list(gh$x), q))); W <- apply(as.matrix(expand.grid(rep(list(gh$w), q))), 1, prod) / pi^(q / 2)
  Uq <- sqrt(2) * V %*% t(L)
  avg <- vapply(seq_len(points), function(k) sum(W * h(eta[k] + drop(Uq %*% zg[k, ]))), 0)
  typ <- h(eta)
  pa_slope <- unname(stats::coef(stats::lm(link(avg) ~ grid))[2])
  cen <- if (lev == 1L) { l1 <- fit$spec$l1; k <- match(X, toupper(l1$var)); if (is.na(k)) "none" else l1$center[k] }
         else { e <- fit$spec$l2[["INTRCPT"]]; k <- match(X, toupper(e$preds)); if (is.na(k)) "none" else unname(e$center[k]) }
  structure(list(x = grid, typical = typ, average = avg, units = units, var = x, level = lev, center = cen, family = fam,
                 gamma_x = unname(fit$gamma[ix]), gamma_0 = unname(fit$gamma[i0]), pa_slope = pa_slope,
                 random_slope = !is.na(zx), tau = T, method = fit$method, n_units = n_units, seed = seed), class = "hlm_pa_curves")
}

.pa_lines <- function(x) {
  cnt <- x$family == "poisson"
  sc <- if (cnt) "log-rate" else "log-odds"; what <- if (cnt) "rate" else "probability"
  mid <- which.min(abs(x$x))
  c(sprintf("Unit-specific and population-average curves of the %s against %s (%s, level %d, %s; %s fit)", what, toupper(x$var),
            if (x$center == "none") "uncentered" else paste0(x$center, "-mean centered"), x$level, x$family, x$method),
    "",
    sprintf("%-52s %12s", "", sc),
    sprintf("%-52s %12.5f", "Unit-specific slope (gamma)", x$gamma_x),
    sprintf("%-52s %12.5f", "Population-average slope (of the averaged curve)", x$pa_slope),
    sprintf("%-52s %12.5f", "Ratio, population-average to unit-specific", x$pa_slope / x$gamma_x),
    "",
    sprintf("At %s = %.3f: the typical unit's %s %.5f, the average over units %.5f.", toupper(x$var), x$x[mid], what, x$typical[mid], x$average[mid]),
    "",
    if (cnt && !x$random_slope)
      "For a count with no random slope on x, the averaged curve is the typical unit's times exp(tau00/2): the same slope on the log scale."
    else if (cnt) "With a random slope on x, the averaged log-rate curve bends upward: the units differ more at extreme values of x."
    else c("The typical unit's curve (every random effect 0) is steeper than the average of the units' curves: averaging",
           "probabilities over units that differ flattens the curve, so the population-average effect is smaller than the",
           "unit-specific one."),
    sprintf("(%d units' curves drawn from the fitted random effects, seed %s; the average by Gauss-Hermite quadrature.)", x$n_units, format(x$seed)))
}

#' @export
print.hlm_pa_curves <- function(x, ...) { cat(.pa_lines(x), sep = "\n"); invisible(x) }
