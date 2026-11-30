# Profile likelihood for a single variance component, as in HLM2's
# "Profile likelihood" option (window program: Other settings, Profile
# likelihood; command-file keywords RUNPROFILE:, PROFLIKEFILE:, DOPROFLIKE:,
# NOPROFHEAD:). Found Nov 26-27, 2026 from whlm.exe (functions 0x447030,
# 0x408b10, 0x436650) and hlm2.exe (0x140047740), and checked against HLM2 runs:
#
# 1. HLM2 fits the model with RUNPROFILE:y,N and writes tau-hat and its
#    approximate confidence limits (section 6.19 of the internals doc, with HLM's
#    cap) to proflike.dat: three doubles.
# 2. The window program then runs HLM2 N + 1 more times, holding tau at
#    t_k = lower + (k - 1)(upper - lower)/N, k = 1, ..., N + 1 (HOLDTAU:t_k,
#    DOPROFLIKE:k, NOPROFHEAD:y). lower and upper are those limits, unless the
#    user gave others; a lower limit outside (0, tau-hat) becomes 1e-6.
# 3. Each held run appends k, t_k, its log-likelihood (-deviance/2 of the fit
#    with tau held and the fixed effects and sigma^2 re-estimated) and every
#    unit's empirical Bayes intercept (the first run also writes J). The window
#    program graphs the log-likelihood, and the units' EB coefficients, against tau.
#
# Only models with one random coefficient (the window program writes a single
# HOLDTAU value).

#' Profile likelihood of a variance component, with the units' empirical Bayes estimates
#'
#' For a two-level linear model with one random coefficient, refits the model
#' with tau held at each point of a grid (the fixed effects and sigma^2
#' re-estimated each time) and returns the log-likelihood and every unit's
#' empirical Bayes coefficient at each point, as HLM2's "Profile likelihood"
#' option does. A flat profile means the data say little about tau; units whose
#' EB estimates move a lot along the grid are the ones most affected by it.
#'
#' @param fit a fitted two-level linear model with one random coefficient.
#' @param points the number of grid intervals (the grid has `points + 1` values),
#'   as in HLM's option.
#' @param lower,upper the grid's end points. By default they are the approximate
#'   95% confidence limits of tau ([tau_confint()]; HLM's version with
#'   `compat = TRUE`). A lower limit outside (0, tau-hat) becomes 1e-6, as in HLM.
#' @param compat use HLM's confidence limits (with its cap) for the default grid.
#' @return an object of class `hlm_profile`: `tau_hat`, `limits`, a data frame
#'   `profile` (tau, sigma2, deviance, loglik) and a matrix `eb` (units by grid
#'   points) of the empirical Bayes coefficients. `plot()` draws both.
#' @export
profile_likelihood <- function(fit, points = 20, lower = NULL, upper = NULL,
                               compat = isTRUE(fit$spec$settings$compat)) {
  if (!inherits(fit, "hlm_fit") || !is.null(fit$build$g3) || is.null(fit$tau2) || nrow(fit$tau2) != 1 ||
      .or(fit$spec$settings$family, "normal") != "normal" || !is.null(fit$build$weights) ||
      !is.null(fit$spec$settings$hetero) || isTRUE(fit$build$firc))
    stop("profile_likelihood() needs a two-level linear model with one random coefficient")
  that <- fit$tau2[1, 1]
  ci <- tryCatch(.tau_ci(fit, compat, ns_rule = FALSE)$var, error = function(e) NULL)
  lo <- if (!is.null(lower)) lower else if (!is.null(ci) && is.finite(ci$lower[1])) ci$lower[1] else that / 3
  up <- if (!is.null(upper)) upper else if (!is.null(ci) && is.finite(ci$upper[1])) ci$upper[1] else 3 * that
  if (is.null(lower) && (lo >= that || lo <= 0)) lo <- 1e-6
  points <- as.integer(points)
  if (points < 1) stop("points must be at least 1")
  grid <- lo + (0:points) * (up - lo) / points
  if (compat) grid <- round(grid, 6)   # HLM's window program writes HOLDTAU with %lf (6 decimals)
  pr <- fit$prep; reml <- fit$method == "REML"
  devfun <- function(t) {
    f <- function(ls2) {
      s2 <- exp(ls2); d <- .deviance(sqrt(t / s2), pr, reml, TRUE, detail = TRUE)
      if (is.null(d)) return(1e100)
      d$nn * log(2 * pi * s2) + d$ld + (d$yMy - sum(d$gamma * d$XMy)) / s2 + if (reml) 2 * sum(log(diag(d$Rx))) else 0
    }
    o <- stats::optimize(f, log(fit$sigma2) + c(-3, 3), tol = 1e-12)
    c(sigma2 = exp(o$minimum), dev = o$objective)
  }
  # the package's deviance (with its constants, and HLM's under compat) at tau-hat
  shift <- deviance(fit, compat = compat) - devfun(that)[["dev"]]
  prof <- t(vapply(grid, devfun, c(sigma2 = 0, dev = 0)))
  dev <- prof[, "dev"] + shift
  eb <- vapply(seq_along(grid), function(k) {
    ft <- .fixed_tau_fit(fit, grid[k])
    f2 <- fit; f2$gamma <- ft$gamma; f2$sigma2 <- ft$sigma2; f2$tau2[] <- grid[k]
    f2$unit_ols <- .unit_ols(f2)   # fitted values from the held fit's gamma
    .eb_coef1(f2)
  }, numeric(max(fit$build$g2)))
  colnames(eb) <- format(grid, digits = 6)
  structure(list(tau_hat = that, limits = c(lower = lo, upper = up), effect = rownames(fit$tau2)[1],
                 profile = data.frame(tau = grid, sigma2 = prof[, "sigma2"], deviance = dev, loglik = -dev / 2),
                 eb = eb, method = fit$method), class = "hlm_profile")
}

# each unit's empirical Bayes coefficient (fitted value + EB residual) for the random coefficient
.eb_coef1 <- function(fit) {
  r <- residuals(fit, compat = FALSE)
  ec <- grep("^EC", names(r), value = TRUE)[1]
  r[[ec]]
}

#' @export
print.hlm_profile <- function(x, ...) {
  cat("Profile likelihood for the variance of ", x$effect, " (", x$method, ")\n", sep = "")
  cat(sprintf("tau-hat = %.5f; grid from %.5f to %.5f (%d points)\n\n", x$tau_hat, x$limits[1], x$limits[2], nrow(x$profile)))
  p <- x$profile
  print(data.frame(tau = sprintf("%.6f", p$tau), sigma2 = sprintf("%.5f", p$sigma2),
                   deviance = sprintf("%.6f", p$deviance), loglik = sprintf("%.6f", p$loglik)), row.names = FALSE)
  invisible(x)
}

#' @export
plot.hlm_profile <- function(x, which = c("loglik", "eb"), ...) {
  which <- match.arg(which)
  p <- x$profile
  if (which == "loglik") {
    graphics::plot(p$tau, p$loglik, type = "l", xlab = expression(tau), ylab = "Log-likelihood",
                   main = paste("Profile likelihood:", x$effect), ...)
    graphics::abline(v = x$tau_hat, lty = 2)
  } else {
    graphics::matplot(p$tau, t(x$eb), type = "l", lty = 1, col = grDevices::gray(0.4, 0.5),
                      xlab = expression(tau), ylab = "Empirical Bayes coefficient",
                      main = paste("EB estimates along the profile:", x$effect), ...)
    graphics::abline(v = x$tau_hat, lty = 2)
  }
  invisible(x)
}
