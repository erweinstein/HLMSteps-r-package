# Rights and Sterba's (2019) R-squared measures for two-level linear models: the outcome's
# model-implied total variance split into what the fixed effects of within-unit predictors
# explain (f1), what those of between-unit predictors explain (f2), the variation of the
# random slopes (v), the variation of the random intercepts (m) and the level-1 residual
# (sigma^2), as r2mlm's r2mlm_manual() computes them:
#   f1 = g_w' Phi_w g_w,  f2 = g_b' Phi_b g_b,  v = tr(T Sigma_z),  m = mbar' T mbar,
# Phi_w and Phi_b the covariance matrices of the within- and between-unit predictors (the
# fixed design's columns that vary within units and those that don't), Sigma_z and mbar
# the covariance matrix and means of the random effects' predictors (the intercept first),
# all over the level-1 records with n - 1 denominators. With every within-unit predictor
# centered at its unit's mean, the within-unit variance is f1 + v + sigma^2 and the
# between-unit variance f2 + tau00; otherwise only the total decomposition (f, v, m) is
# defined.

.r2_refuse <- "Rights and Sterba's R-squared measures are computed for two-level linear models with a random intercept, without sampling weights, a level-1 variance model, known variances, FIRC, spatial dependence, plausible values or imputation"

.r2_supported <- function(fit) {
  st <- fit$spec$settings
  inherits(fit, "hlm_fit") && !inherits(fit, "hlm4_fit") && identical(fit$spec$levels, 2) && identical(.or(st$family, "normal"), "normal") &&
    is.null(st$weights) && is.null(st$hetero) && is.null(st$vknown) && !isTRUE(st[["firc"]]) && is.null(st$hmlm) && is.null(st$mhlm) &&
    is.null(st$spatial) &&
    is.null(fit$combined) && is.null(st$bayes) && !is.null(fit$build$Z2) && ncol(fit$build$Z2) > 0 &&
    all(fit$build$Z2[, 1] == 1)
}

.r2_compute <- function(fit) {
  b <- fit$build; X <- b$X; Z <- b$Z2; g <- b$g2
  gam <- unname(fit$gamma); Tm <- unname(as.matrix(fit$tau2)); s2 <- fit$sigma2
  ones <- vapply(seq_len(ncol(X)), function(k) all(X[, k] == 1), TRUE)
  cols <- which(!ones)
  # within: varies within some unit
  sc <- function(v) max(1, max(abs(v)))
  within <- vapply(cols, function(k) { r <- tapply(X[, k], g, function(v) max(v) - min(v)); any(r > 1e-10 * sc(X[, k])) }, TRUE)
  wcols <- cols[within]; bcols <- cols[!within]
  cmc <- length(wcols) == 0 || all(vapply(wcols, function(k) all(abs(tapply(X[, k], g, mean)) < 1e-8 * sc(X[, k])), TRUE))
  qf <- function(cc) if (!length(cc)) 0 else { v <- gam[cc]; drop(crossprod(v, stats::var(X[, cc, drop = FALSE]) %*% v)) }
  f1 <- qf(wcols); f2 <- qf(bcols); f <- qf(cols)
  Zc <- Z; Sz <- stats::var(Zc); Sz[1, ] <- Sz[, 1] <- 0
  v <- sum(Tm * Sz)
  mb <- colMeans(Zc); m <- drop(crossprod(mb, Tm %*% mb))
  if (cmc) {
    tw <- f1 + v + s2; tb <- f2 + Tm[1, 1]; tot <- tw + tb
    dec <- rbind(c(f1, f1, NA), c(f2, NA, f2), c(v, v, NA), c(Tm[1, 1], NA, Tm[1, 1]), c(s2, s2, NA))
    dec <- sweep(dec, 2, c(tot, tw, tb), "/")
    r2 <- rbind(dec[1, ], dec[2, ], dec[3, ], dec[4, ],
                c(dec[1, 1] + dec[2, 1], NA, NA), c(dec[1, 1] + dec[2, 1] + dec[3, 1], dec[1, 2] + dec[3, 2], NA),
                c(dec[1, 1] + dec[2, 1] + dec[3, 1] + dec[4, 1], NA, NA))
    rownames(dec) <- c("fixed, within", "fixed, between", "slope variation", "mean variation", "sigma2")
  } else {
    tot <- f + v + m + s2
    dec <- cbind(c(f, v, m, s2) / tot, NA, NA)
    r2 <- rbind(c(NA, NA, NA), c(NA, NA, NA), c(dec[2, 1], NA, NA), c(dec[3, 1], NA, NA), c(dec[1, 1], NA, NA),
                c(dec[1, 1] + dec[2, 1], NA, NA), c(dec[1, 1] + dec[2, 1] + dec[3, 1], NA, NA))
    rownames(dec) <- c("fixed", "slope variation", "mean variation", "sigma2")
  }
  colnames(dec) <- colnames(r2) <- c("total", "within", "between")
  rownames(r2) <- c("f1", "f2", "v", "m", "f", "fv", "fvm")
  list(decomposition = dec, r2 = r2, centered = cmc, within = colnames(X)[wcols], between = colnames(X)[bcols],
       variances = c(fixed_within = f1, fixed_between = f2, fixed = f, slopes = v, means = m, sigma2 = s2))
}

#' Variance explained: Rights and Sterba's R-squared measures
#'
#' Splits the outcome's model-implied variance into the parts explained by the fixed
#' effects of within-unit predictors (f1) and of between-unit predictors (f2), by the
#' variation of the random slopes (v) and of the random intercepts (m), and the level-1
#' residual, and gives the R-squared measures built from them (Rights & Sterba, 2019):
#' over the total variance, and, when every level-1 predictor is centered at its unit's
#' mean (group-mean centering), over the within-unit and the between-unit variance too.
#' This is what r2mlm computes. A predictor is within-unit if it varies within some unit
#' (level-1 predictors and cross-level interactions) and between-unit otherwise (level-2
#' predictors of the intercept).
#'
#' @param fit a fit from [run_model()] of a two-level linear model with a random intercept.
#' @return An object of class `hlm_r2`: `decomposition` (the proportions of the total,
#'   within-unit and between-unit variance), `r2` (the measures f1, f2, v, m, f = f1 + f2,
#'   fv and fvm), `centered`, and the predictors classed `within` and `between`.
#' @references
#' Rights, J. D., & Sterba, S. K. (2019). Quantifying explained variance in multilevel
#' models: An integrative framework for defining R-squared measures. Psychological
#' Methods, 24(3), 309-338.
#'
#' Shaw, M., Rights, J. D., Sterba, S. K., & Flake, J. K. (2023). r2mlm: An R package
#' calculating R-squared measures for multilevel models. Behavior Research Methods, 55,
#' 1942-1964.
#' @examples
#' x <- function(f) system.file("extdata", f, package = "hlmsteps")
#' d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
#' s <- hlm_model(d, "mathach") |> level1("ses", "group") |>
#'   level2("intercept", c("sector", "meanses"), random = TRUE) |> level2("ses", "sector", random = TRUE)
#' r_squared(run_model(s))
#' @export
r_squared <- function(fit) {
  if (!.r2_supported(fit)) stop(.r2_refuse, call. = FALSE)
  structure(.r2_compute(fit), class = "hlm_r2")
}

#' @export
print.hlm_r2 <- function(x, ...) {
  cat("Variance explained (Rights & Sterba, 2019)\n\n")
  f <- function(v) ifelse(is.na(v), "", formatC(v, format = "f", digits = 4))
  if (x$centered) {
    cat(sprintf("%-28s %9s %9s %9s\n", "Proportion of variance", "total", "within", "between"))
    lab <- c("Fixed effects, within", "Fixed effects, between", "Random slopes", "Random intercepts", "Level-1 residual")
    for (i in seq_len(nrow(x$decomposition))) cat(sprintf("%-28s %9s %9s %9s\n", lab[i], f(x$decomposition[i, 1]), f(x$decomposition[i, 2]), f(x$decomposition[i, 3])))
    cat("\n")
    cat(sprintf("%-28s %9s %9s %9s\n", "R-squared", "total", "within", "between"))
    lab2 <- c("f1 (fixed, within)", "f2 (fixed, between)", "v (slopes)", "m (intercepts)", "f (all fixed)", "fv", "fvm")
    for (i in seq_len(nrow(x$r2))) cat(sprintf("%-28s %9s %9s %9s\n", lab2[i], f(x$r2[i, 1]), f(x$r2[i, 2]), f(x$r2[i, 3])))
  } else {
    cat(sprintf("%-28s %9s\n", "Proportion of variance", "total"))
    lab <- c("Fixed effects", "Random slopes", "Random intercepts", "Level-1 residual")
    for (i in seq_len(nrow(x$decomposition))) cat(sprintf("%-28s %9s\n", lab[i], f(x$decomposition[i, 1])))
    cat("\n")
    cat(sprintf("%-28s %9s\n", "R-squared", "total"))
    lab2 <- c("f (all fixed)", "v (slopes)", "m (intercepts)", "fv", "fvm")
    k <- c("f", "v", "m", "fv", "fvm")
    for (i in 1:5) cat(sprintf("%-28s %9s\n", lab2[i], f(x$r2[k[i], 1])))
    cat("\nSome level-1 predictors aren't centered at their units' means, so the fixed effects' part can't be split into\nwithin and between parts (center them within groups for that).\n")
  }
  invisible(x)
}

# for serve(): the run's R-squared measures, or NULL
.r2_json <- function(fit) {
  if (!isTRUE(tryCatch(.r2_supported(fit), error = function(e) FALSE))) return(NULL)
  r <- tryCatch(.r2_compute(fit), error = function(e) NULL)
  if (is.null(r)) return(NULL)
  num <- function(v) if (is.na(v)) NULL else unname(v)
  rows <- function(m, key) lapply(seq_len(nrow(m)), function(i) {
    z <- list(rownames(m)[i], total = num(m[i, 1]), within = num(m[i, 2]), between = num(m[i, 3])); names(z)[1] <- key; z })
  r2 <- if (r$centered) r$r2 else r$r2[c("f", "v", "m", "fv", "fvm"), , drop = FALSE]
  list(centered = r$centered, decomposition = rows(r$decomposition, "part"), r2 = rows(r2, "measure"))
}
