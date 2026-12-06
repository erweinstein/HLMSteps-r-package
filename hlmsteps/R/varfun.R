# Variance as a function of a predictor (Dec 6, 2026). With random slopes the variance of a
# level's random effects is a quadratic function of the predictor whose coefficient varies,
#   var(u_0j + u_1j x) = tau_00 + 2 tau_01 x + tau_11 x^2,
# and with a model for the level-1 variance (HLM2's heterogeneous sigma^2) the level-1 variance
# is log-linear in its predictors, sigma^2(x) = exp(a_0 + a_1 x). Together they give each level's
# share of the variance (the variance partition coefficient) as a function of x (Goldstein, 2011;
# Leckie, French, Charlton & Browne, 2014).

# the multiplier of one part of a random effect's name (INTRCPT, a predictor, or a level-2 predictor)
.vf_mult <- function(nm, x, xv, at) {
  if (toupper(nm) %in% c("INTRCPT", "INTRCPT1", "INTRCPT2", "INTRCPT3", "ICPTROW", "ICPTCOL", "ICPTCELL")) return(rep(1, length(xv)))
  if (toupper(nm) == toupper(x)) return(xv)
  k <- match(toupper(nm), toupper(names(at)))
  rep(if (is.na(k)) 0 else at[[k]], length(xv))
}

# the variance of a level's random effects at each value of x: z(x)' T z(x)
.vf_level <- function(Tm, x, xv, at) {
  if (!length(Tm)) return(NULL)
  Z <- vapply(rownames(Tm), function(nm) Reduce(`*`, lapply(strsplit(nm, "/", fixed = TRUE)[[1]], .vf_mult, x = x, xv = xv, at = at)),
              numeric(length(xv)))
  Z <- matrix(Z, length(xv))
  rowSums((Z %*% Tm) * Z)
}

# the predictor's values in the model (centred as in the model)
.vf_values <- function(fit, x, n) {
  b <- fit$build
  v <- if (!is.null(b$x1) && !is.null(b$x1[[toupper(x)]])) b$x1[[toupper(x)]] else {
    d <- b$d; if (is.null(d) || is.null(d[[x]])) stop(x, " is not a variable of the model's data")
    z <- d[[x]]; l1 <- fit$spec$l1
    k <- if (is.data.frame(l1)) match(x, l1$var) else NA
    if (!is.na(k) && identical(l1$center[k], "grand")) z - mean(z) else z
  }
  r <- range(v, na.rm = TRUE)
  if (length(unique(v)) <= 2) sort(unique(v)) else seq(r[1], r[2], length.out = n)
}

#' Variance as a function of a predictor
#'
#' Each level's variance, and its share of the total, as a function of one predictor: with
#' random slopes the variance of a level's random effects is a quadratic function of the
#' predictor whose coefficient varies, var(u0 + u1 x) = tau00 + 2 tau01 x + tau11 x^2; with a
#' model for the level-1 variance ([level1_variance()]) the level-1 variance is log-linear in
#' its predictors. For multiple-membership models the member units' variance is multiplied by
#' the sum of a level-1 unit's squared weights (`sum_w2`; 1 for a single member unit) and
#' further classifications' by this sample's mean sum of squared weights. For logit models the
#' level-1 variance is that of the latent scale, pi^2 / 3.
#' @param fit a fit from [run_model()] (two- or three-level), [run_crossed()] (HCM2) or [run_mm()].
#' @param x a level-1 predictor in the model (or a predictor of the level-1 variance).
#' @param values values of `x` on the model's scale (centred as in the model); by default `n`
#'   values over its range in the data.
#' @param at values of the model's other predictors (on the model's scale), by name; 0 by default.
#' @param n the number of values of `x` by default.
#' @param sum_w2 multiple-membership models: the sum of a level-1 unit's squared weights over
#'   its member units (1: a single member unit; 1/m: m equally weighted ones).
#' @return a data frame of `x`, each level's variance, the total and each level's share
#'   (class `hlm_varfun`).
#' @references Goldstein, H. (2011). Multilevel statistical models (4th ed.). Wiley.
#'
#'   Leckie, G., French, R., Charlton, C., & Browne, W. (2014). Modeling heterogeneous
#'   variance-covariance components in two-level models. Journal of Educational and Behavioral
#'   Statistics, 39(5), 307-332.
#' @export
variance_function <- function(fit, x, values = NULL, at = NULL, n = 25, sum_w2 = 1) {
  xv <- if (is.null(values)) .vf_values(fit, x, n) else as.numeric(values)
  fam <- .or(fit$family, .or(fit$spec$settings$family, "normal"))
  link <- .or(fit$spec$settings$link, "logit")
  parts <- list()
  if (inherits(fit, "hlm_mm_fit")) {
    D <- fit$spec$data
    parts[[D$label]] <- sum_w2 * .vf_level(fit$tau_members, x, xv, at)
    if (length(fit$tau_clusters)) parts[[toupper(D$id2)]] <- .vf_level(fit$tau_clusters, x, xv, at)
    for (lb in names(fit$tau_more)) if (length(fit$tau_more[[lb]]))
      parts[[lb]] <- mean(rowSums(fit$build$more[[lb]]$W^2, na.rm = TRUE)) * .vf_level(fit$tau_more[[lb]], x, xv, at)
  } else if (inherits(fit, "hlm_crossed_fit")) {
    parts$rows <- .vf_level(fit$tau_row, x, xv, at); parts$columns <- .vf_level(fit$tau_col, x, xv, at)
    if (length(fit$tau_cell)) parts$cells <- .vf_level(fit$tau_cell, x, xv, at)
  } else if (inherits(fit, "hlm_fit")) {
    parts$level2 <- .vf_level(fit$tau2, x, xv, at)
    if (length(fit$tau3)) parts$level3 <- .vf_level(fit$tau3, x, xv, at)
  } else stop("give a fit from run_model(), run_crossed() or run_mm()")
  parts <- Filter(Negate(is.null), parts)
  s2 <- if (!is.null(fit$hetero)) {
    a <- fit$hetero$coef; exp(Reduce(`+`, lapply(names(a), function(nm) a[[nm]] * .vf_mult(nm, x, xv, at))))
  } else if (fam == "normal") rep(fit$sigma2, length(xv))
  else if (fam %in% c("bernoulli", "binomial")) rep(if (identical(link, "probit")) 1 else pi^2 / 3, length(xv))
  else rep(NA_real_, length(xv))
  out <- data.frame(x = xv)
  for (nm in names(parts)) out[[nm]] <- parts[[nm]]
  out$level1 <- s2
  tot <- Reduce(`+`, parts) + s2
  out$total <- tot
  for (nm in c(names(parts), "level1")) out[[paste0("share_", nm)]] <- out[[nm]] / tot
  structure(out, class = c("hlm_varfun", "data.frame"), x = x, levels = c(names(parts), "level1"),
            latent = fam %in% c("bernoulli", "binomial"))
}

#' @export
print.hlm_varfun <- function(x, digits = 4, ...) {
  lv <- attr(x, "levels")
  cat("Variance as a function of ", toupper(attr(x, "x")), if (isTRUE(attr(x, "latent"))) " (level 1 on the latent scale)", "\n\n", sep = "")
  k <- if (nrow(x) > 11) unique(round(seq(1, nrow(x), length.out = 9))) else seq_len(nrow(x))
  y <- as.data.frame(unclass(x))[k, c("x", lv, "total", paste0("share_", lv)), drop = FALSE]
  names(y)[1] <- toupper(attr(x, "x")); rownames(y) <- NULL
  print(format(y, digits = digits), row.names = FALSE)
  invisible(x)
}
