# Two extra parts of HLM2's output, described in the HLM 8 manual (sections
# 1.9 and 2.12) and checked against HLM 8.2 (Nov 12, 2026):
#  - the least-squares (OLS) tables that HLM prints in its full output, for
#    comparison with the HLM estimates (OLS with OLS and with robust SEs);
#  - the exploratory analysis of potential level-2 predictors ("t-to-enter").

#' Least-squares estimates, as in HLM2's full output
#'
#' HLM2 prints these before iterating, for comparison with the multilevel
#' estimates (manual section 1.9): the fixed effects estimated by ordinary
#' least squares, with ordinary SEs and with robust (cluster) SEs, the
#' least-squares sigma^2 and deviance, and the average of the units' own OLS
#' coefficients. Reproduces HLM 8.2 exactly.
#'
#' Details: sigma^2 = SSR / (N - p) under REML and SSR / N under ML; robust SEs
#' are the CR0 sandwich clustered by level-2 unit; d.f. = N - p. The deviance
#' is the least-squares deviance, restricted (with log|X'X|) under REML, with
#' no parity adjustment.
#' @param fit a two-level linear model from [run_model()].
#' @return a list with `sigma2`, `fixed` and `robust` (tables like
#'   [fixed_effects()]), `deviance`, `npar` and `average_ols` (the mean of each
#'   random coefficient's unit-by-unit OLS estimates).
#' @export
least_squares <- function(fit) {
  if (fit$spec$levels != 2 || !identical(fit$spec$settings$family, "normal") || !is.null(fit$hetero))
    stop("least-squares tables are for two-level linear models (as in HLM2)")
  b <- fit$build; X <- b$X; y <- b$y; N <- length(y)
  C <- fit$constraint; Xf <- if (!is.null(C)) X %*% C else X
  p <- ncol(Xf)
  XtXi <- solve(crossprod(Xf)); g <- drop(XtXi %*% crossprod(Xf, y)); e <- drop(y - Xf %*% g)
  ssr <- sum(e^2); reml <- fit$method == "REML"
  s2 <- ssr / if (reml) N - p else N
  meat <- Reduce(`+`, lapply(split(seq_len(N), b$g2), function(i) tcrossprod(crossprod(Xf[i, , drop = FALSE], e[i]))))
  V <- s2 * XtXi; Vr <- XtXi %*% meat %*% XtXi
  if (!is.null(C)) { g <- drop(C %*% g); V <- C %*% V %*% t(C); Vr <- C %*% Vr %*% t(C) }
  tab <- function(Vm) {
    se <- sqrt(diag(Vm)); t <- g / se; G <- .greek()
    out <- data.frame(l1 = b$st$l1, l2 = b$st$l2, l3 = b$st$l3, effect = paste0(G$g, b$st$label), coefficient = unname(g),
                      se = unname(se), t = unname(t), df = N - p, p = p_t(unname(t), N - p), stringsAsFactors = FALSE)
    out[.shown(fit), , drop = FALSE]
  }
  dev <- if (reml) (N - p) * log(2 * pi * s2) + (N - p) + as.numeric(determinant(crossprod(Xf))$modulus)
         else N * log(2 * pi * s2) + N
  u <- fit$unit_ols
  avg <- if (!is.null(u) && u$n_suff) colMeans(u$beta[u$suff, , drop = FALSE]) else NULL
  structure(list(sigma2 = s2, fixed = tab(V), robust = tab(Vr), deviance = dev,
                 npar = if (reml) 1 else p + 1, average_ols = avg, fit = fit), class = "hlm_least_squares")
}

#' @export
print.hlm_least_squares <- function(x, ...) {
  G <- .greek()
  if (!is.null(x$average_ols)) for (k in names(x$average_ols))
    cat("The average OLS level-1 coefficient for ", .lvl1name(k, FALSE) |> sub(pattern = " slope$", replacement = ""),
        " = ", formatC(x$average_ols[[k]], format = "f", digits = 5), "\n", sep = "")
  cat("\nLeast Squares Estimates\n\n", G$s, " = ", formatC(x$sigma2, format = "f", digits = 5), "\n", sep = "")
  .print_fixed(x$fixed, FALSE, "Least-squares estimates of fixed effects", FALSE)
  .print_fixed(x$robust, FALSE, "Least-squares estimates of fixed effects (with robust standard errors)", FALSE)
  cat("\nDeviance = ", formatC(x$deviance, format = "f", digits = 5), "\nNumber of estimated parameters = ", x$npar, "\n", sep = "")
  invisible(x)
}

#' Exploratory analysis of potential level-2 predictors ("t-to-enter")
#'
#' HLM's exploratory analysis (HLM 8 manual, section 2.12; Raudenbush & Bryk,
#' 2002, p. 270, "approximate t-to-enter statistics"): for each randomly varying
#' level-1 coefficient and each candidate level-2 predictor not yet in its
#' equation, the slope, SE and t from a simple regression (with intercept) of
#' the coefficient's empirical Bayes residuals on the candidate. The t-values
#' approximate what the predictor would get if it were added to that equation
#' alone. Raudenbush & Bryk note that the EB-based slopes and SEs are both
#' underestimated by about the same proportion, so the t is a rough guide,
#' best used to add one predictor at a time. Reproduces HLM 8.2.
#' @param fit a two-level model from [run_model()].
#' @param predictors candidate level-2 variables: a character vector (used for
#'   every random coefficient) or a named list, one element per coefficient
#'   ("intercept" or a level-1 predictor's name). If NULL, the candidates given
#'   with `level2(..., explore = )`.
#' @return a data frame with one row per coefficient and candidate.
#' @export
exploratory <- function(fit, predictors = NULL) {
  spec <- fit$spec
  if (spec$levels != 2) stop("the exploratory analysis is for two-level models (as in HLM2)")
  rand <- colnames(fit$build$Z2)
  if (is.null(predictors)) predictors <- lapply(stats::setNames(rand, rand), function(k) spec$l2[[k]]$explore)
  if (!is.list(predictors)) predictors <- lapply(stats::setNames(rand, rand), function(k) predictors)
  else names(predictors) <- vapply(names(predictors), function(k) .coef_key(spec, k), "")
  r <- residuals(fit)
  u2 <- fit$build$u2; D <- spec$data
  W <- D$l2[match(u2[[D$id2]], D$l2[[D$id2]]), , drop = FALSE]
  out <- list()
  for (k in names(predictors)) {
    if (!k %in% rand) stop(.lvl1name(k, FALSE), " is not a randomly varying coefficient")
    eb <- r[[paste0("EB", if (k == "INTRCPT") "INTRCPT1" else k)]]
    for (v in predictors[[k]]) {
      if (!v %in% D$l2vars) stop("'", v, "' is not a level-2 variable")
      cs <- summary(stats::lm(eb ~ W[[v]]))$coefficients
      out[[length(out) + 1]] <- data.frame(coefficient = k, predictor = toupper(v), estimate = cs[2, 1], se = cs[2, 2],
                                           t = cs[2, 3], stringsAsFactors = FALSE)
    }
  }
  if (!length(out)) return(NULL)
  structure(do.call(rbind, out), class = c("hlm_exploratory", "data.frame"))
}

#' @export
print.hlm_exploratory <- function(x, ...) {
  cat("\nExploratory Analysis: estimated level-2 coefficients and their standard errors obtained by\n",
      "regressing EB residuals on level-2 predictors selected for possible inclusion in subsequent HLM runs\n", sep = "")
  for (k in unique(x$coefficient)) {
    d <- x[x$coefficient == k, ]
    cat("\n", .lvl1name(k, FALSE), "\n", sprintf("%-16s", ""), paste(sprintf("%10s", d$predictor), collapse = ""), "\n", sep = "")
    cat(sprintf("%-16s", "Coefficient"), paste(sprintf("%10.3f", d$estimate), collapse = ""), "\n", sep = "")
    cat(sprintf("%-16s", "Standard Error"), paste(sprintf("%10.3f", d$se), collapse = ""), "\n", sep = "")
    cat(sprintf("%-16s", "t-value"), paste(sprintf("%10.3f", d$t), collapse = ""), "\n", sep = "")
  }
  invisible(x)
}
