#' Predicted values for profiles of predictor values
#'
#' The linear predictor \eqn{\eta} of the fixed effects for given predictor values, with
#' its standard error and interval, on the outcome's scale too (a probability for
#' Bernoulli and binomial outcomes, a rate for Poisson outcomes), for one profile or two,
#' and the difference between two profiles (with the odds ratio or rate ratio). These are
#' unit-specific predictions: the random effects at zero, a typical unit. The
#' population-average model's predictions are given too where the fit has one. Only
#' \eqn{\eta} combines additively: a profile's probability or rate comes from its whole
#' \eqn{\eta}, not from transformed coefficients added up.
#'
#' Values are on the scale the model uses: a centered predictor's value is its distance
#' from its centering mean (0 at the mean); a predictor not given is 0.
#'
#' @param fit a two- or three-level fit from [run_model()] with a normal, Bernoulli,
#'   binomial or Poisson outcome.
#' @param at,at2 named lists or vectors of predictor values (names in any case); `at2`
#'   optional.
#' @param conf the confidence level.
#' @param robust use the robust covariance matrix of the fixed effects.
#' @return An object of class `hlm_prediction`.
#' @examples
#' x <- function(f) system.file("extdata", f, package = "hlmsteps")
#' d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
#' f <- run_model(hlm_model(d, "mathach") |> level1("ses") |> level2("intercept", "sector", random = TRUE))
#' predict_profile(f, list(ses = 1, sector = 1), list(ses = 1, sector = 0))
#' @export
predict_profile <- function(fit, at = list(), at2 = NULL, conf = 0.95, robust = FALSE) {
  st <- fit$build$st
  fam <- .or(fit$family, "normal")
  if (is.null(st) || is.null(fit$gamma) || is.null(fit$vcov) || !fam %in% c("normal", "bernoulli", "binomial", "poisson"))
    stop("predicted values are for two- and three-level models with a normal, Bernoulli, binomial or Poisson outcome, as yet", call. = FALSE)
  vars <- setdiff(unique(stats::na.omit(toupper(c(st$l1, st$l2, if (!is.null(st$l3)) st$l3)))), "INTRCPT")
  val <- function(a) {
    a <- as.list(a); nm <- toupper(names(a))
    bad <- setdiff(nm, vars)
    if (length(bad)) stop("not a predictor in the model: ", paste(bad, collapse = ", "), call. = FALSE)
    v <- setNames(rep(0, length(vars)), vars); v[nm] <- as.numeric(unlist(a)); v
  }
  cvec <- function(v) {
    one <- function(x) ifelse(is.na(x) | toupper(x) == "INTRCPT", 1, v[toupper(x)])
    unname(one(st$l1) * one(st$l2) * (if (!is.null(st$l3)) one(st$l3) else 1))
  }
  V <- if (robust && !is.null(fit$vcov_robust)) fit$vcov_robust else fit$vcov
  z <- stats::qnorm(1 - (1 - conf) / 2)
  inv <- switch(fam, bernoulli = , binomial = stats::plogis, poisson = exp, identity)
  pa <- fit$population_average
  row <- function(lab, v) {
    cc <- cvec(v); e <- sum(cc * fit$gamma); se <- sqrt(max(drop(cc %*% V %*% cc), 0))
    data.frame(profile = lab, eta = e, se = se, lower = e - z * se, upper = e + z * se,
               mean = inv(e), mean_lower = inv(e - z * se), mean_upper = inv(e + z * se),
               eta_pa = if (!is.null(pa$gamma)) sum(cc * pa$gamma) else NA_real_)
  }
  v1 <- val(at); out <- row("Profile 1", v1); diff <- NULL
  if (!is.null(at2)) {
    v2 <- val(at2); out <- rbind(out, row("Profile 2", v2))
    d <- cvec(v1) - cvec(v2); e <- sum(d * fit$gamma); se <- sqrt(max(drop(d %*% V %*% d), 0))
    diff <- data.frame(difference = e, se = se, lower = e - z * se, upper = e + z * se,
                       ratio = exp(e), ratio_lower = exp(e - z * se), ratio_upper = exp(e + z * se))
  }
  structure(list(family = fam, values = rbind(v1, if (!is.null(at2)) v2), table = out, difference = diff,
                 conf = conf, robust = robust), class = "hlm_prediction")
}

#' @export
print.hlm_prediction <- function(x, ...) {
  f4 <- function(v) formatC(v, format = "f", digits = 4)
  sc <- switch(x$family, bernoulli = , binomial = c("log odds", "probability", "odds ratio"), poisson = c("log rate", "rate", "rate ratio"),
               c("predicted value", "", ""))
  cat("Predicted values from the fixed effects (unit-specific: the random effects at zero)\n\n")
  vv <- x$values; if (is.null(dim(vv))) vv <- matrix(vv, 1, dimnames = list(NULL, names(vv)))
  for (i in seq_len(nrow(vv))) cat("  Profile ", i, ": ", paste0(colnames(vv), " = ", format(vv[i, ]), collapse = ", "), "\n", sep = "")
  cl <- paste0(format(100 * x$conf), "%")
  cat(sprintf("\n  %-10s %12s %8s %22s", "", sc[1], "SE", paste(cl, "interval")))
  if (nzchar(sc[2])) cat(sprintf(" %12s %22s", sc[2], paste(cl, "interval")))
  cat("\n")
  t <- x$table
  for (i in seq_len(nrow(t))) {
    cat(sprintf("  %-10s %12s %8s %22s", t$profile[i], f4(t$eta[i]), f4(t$se[i]), paste(f4(t$lower[i]), "to", f4(t$upper[i]))))
    if (nzchar(sc[2])) cat(sprintf(" %12s %22s", f4(t$mean[i]), paste(f4(t$mean_lower[i]), "to", f4(t$mean_upper[i]))))
    cat("\n")
  }
  if (!is.null(x$difference)) with(x$difference, {
    cat("\n  Profile 1 - profile 2: ", f4(difference), " (SE ", f4(se), ", ", cl, " interval ", f4(lower), " to ", f4(upper), ")", sep = "")
    if (nzchar(sc[3])) cat("; ", sc[3], " ", f4(ratio), " (", f4(ratio_lower), " to ", f4(ratio_upper), ")", sep = "")
    cat("\n")
  })
  if (any(!is.na(t$eta_pa)) && nzchar(sc[2]))
    cat("\n  Population-average model: ", paste0(t$profile, " ", sc[2], " ", f4(switch(x$family, poisson = exp(t$eta_pa), stats::plogis(t$eta_pa))), collapse = "; "), "\n", sep = "")
  invisible(x)
}
