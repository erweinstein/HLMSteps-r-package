#' Unit-specific effects: estimates, uncertainty and rankings
#'
#' Each level-2 unit's empirical Bayes estimate of a random coefficient (the residual
#' file's EC column) with its posterior SD (the square root of PV) and interval; the
#' posterior expected rank (Laird & Louis, 1989; 1 is the highest), so that a unit whose
#' estimate is high but uncertain does not rank as if it were sure; the percentile of that
#' rank; the probability that the unit's true value exceeds a threshold; and the
#' constrained Bayes estimate (Louis, 1984), which stretches the EB estimates about their
#' mean so that their spread matches the estimated spread of the true values, since EB
#' estimates are shrunk too far for ranking or for a histogram of the units. The unit's
#' own OLS estimate is given beside them (Gelman's "secret weapon": the units fitted
#' one by one, before pooling).
#'
#' The ranks and probabilities treat the units' posteriors as independent normals, as
#' Laird and Louis do.
#'
#' @param fit a two-level fit from [run_model()].
#' @param coef the random coefficient: `"intercept"` or a level-1 predictor.
#' @param scale `"coefficient"`: each unit's coefficient, its fitted value from the
#'   level-2 model plus its random effect; `"random effect"`: the random effect alone, the
#'   unit compared with units that have the same level-2 predictors (risk-adjusted, or
#'   value-added). The residual file's OL, EB and FV columns are on the random-effect
#'   scale.
#' @param threshold the value to exceed (default: the mean of the EB estimates).
#' @param conf the confidence level of the intervals.
#' @return A data frame with one row per unit, in decreasing order of the EB estimate,
#'   with attributes `threshold` and `spread` (the SDs of the OLS, EB and constrained
#'   Bayes estimates).
#' @references
#' Laird, N. M., & Louis, T. A. (1989). Empirical Bayes ranking methods. Journal of
#' Educational Statistics, 14(1), 29-46.
#'
#' Louis, T. A. (1984). Estimating a population of parameter values using Bayes and
#' empirical Bayes methods. Journal of the American Statistical Association, 79(386),
#' 393-398.
#' @export
unit_effects <- function(fit, coef = "intercept", scale = c("coefficient", "random effect"), threshold = NULL, conf = 0.95) {
  scale <- match.arg(scale)
  r <- residuals(fit)
  ec <- grep("^EC", names(r), value = TRUE)
  nm <- if (tolower(coef) == "intercept") ec[1] else paste0("EC", toupper(coef))
  q <- match(nm, ec) - 1
  if (is.na(q)) stop("'", coef, "' is not a random coefficient", call. = FALSE)
  pv <- paste0("PV", q, q)
  if (!pv %in% names(r)) stop("no posterior variance for '", coef, "'", call. = FALSE)
  cn <- sub("^EC", "", nm)
  col <- function(p) if (paste0(p, cn) %in% names(r)) r[[paste0(p, cn)]] else rep(NA_real_, nrow(r))
  fv <- col("FV"); eb <- col("EB"); ol <- col("OL")
  # the unit's coefficient (its fitted value plus its random effect) or the random effect alone
  base <- if (scale == "coefficient") fv else 0
  th <- base + eb; v <- pmax(r[[pv]], 0); se <- sqrt(v)
  ok <- is.finite(th)
  m <- mean(th[ok]); c0 <- if (is.null(threshold)) m else threshold
  J <- sum(ok)
  rank <- vapply(seq_along(th), function(j) 1 + sum(stats::pnorm((th[ok] - th[j]) / sqrt(pmax(v[ok] + v[j], 1e-300)))) - 0.5, 0)
  # constrained Bayes (Louis, 1984): the random effects stretched about their mean so that
  # their spread matches the estimated spread of the true effects
  ub <- mean(eb[ok]); a <- sqrt(1 + sum(v[ok]) / sum((eb[ok] - ub)^2))
  z <- stats::qnorm(1 - (1 - conf) / 2)
  out <- data.frame(unit = r[[1]], n = if ("NJ" %in% names(r)) r$NJ else NA, ols = base + ol,
                    eb = th, sd = se, lower = th - z * se, upper = th + z * se, expected_rank = rank,
                    percentile = 100 * (J - rank) / (J - 1),
                    p_above = ifelse(v > 0, 1 - stats::pnorm((c0 - th) / se), as.numeric(th > c0)),
                    constrained_bayes = base + ub + a * (eb - ub))[ok, ]
  out <- out[order(-out$eb), ]; rownames(out) <- NULL
  sdv <- function(x) stats::sd(x[is.finite(x)])
  structure(out, threshold = c0, coef = cn, scale = scale,
            spread = c(ols = sdv(out$ols), eb = sdv(out$eb), constrained_bayes = sdv(out$constrained_bayes)))
}
