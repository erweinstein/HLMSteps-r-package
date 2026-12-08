# Automated multiple imputation (HLM 8's AUTOIMPUTE option imputes missing data
# from a multivariate multilevel model, after Shin & Raudenbush, 2013, the paper
# the HLM 8 manual cites in its chapter 20). Here: a
# two-level joint normal model for the variables with missing values, sampled by
# Gibbs, in the style of Schafer & Yucel (2002) and the jomo/pan programs:
#   level 1:  x_ij = mu1 + b_j + e_ij,          e_ij ~ N(0, Sigma1)   (level-1 variables)
#   level 2:  (b_j, w_j) ~ N((0, mu2), Psi)                             (w_j: level-2 variables)
# so level-2 variables are related to the units' means of the level-1 variables.
# Each draw of the missing values, given the current parameters, is one
# completed data set; m of them, `between` iterations apart, are kept.

.cond_draw <- function(X, mu, S, miss) {
  # draw the missing entries of each row of X (rows ~ N(mu_row, S)) given the observed ones;
  # rows are grouped by missingness pattern
  pat <- apply(miss, 1, function(r) paste(which(r), collapse = ","))
  for (pp in unique(pat[pat != ""])) {
    rows <- which(pat == pp); m <- as.integer(strsplit(pp, ",")[[1]]); o <- setdiff(seq_len(ncol(X)), m)
    M <- if (is.null(dim(mu))) matrix(mu, length(rows), ncol(X), byrow = TRUE) else mu[rows, , drop = FALSE]
    if (length(o)) {
      B <- S[m, o, drop = FALSE] %*% solve(S[o, o, drop = FALSE]); Cm <- S[m, m, drop = FALSE] - B %*% S[o, m, drop = FALSE]
      cm <- M[, m, drop = FALSE] + (X[rows, o, drop = FALSE] - M[, o, drop = FALSE]) %*% t(B)
    } else { Cm <- S[m, m, drop = FALSE]; cm <- M[, m, drop = FALSE] }
    R <- chol((Cm + t(Cm)) / 2 + diag(1e-12, length(m)))
    X[rows, m] <- cm + matrix(stats::rnorm(length(rows) * length(m)), length(rows)) %*% R
  }
  X
}

#' Multiply impute missing data from a two-level joint model
#'
#' @param data an `hlm_data` object made with `missing = "keep"` (two levels).
#' @param vars1 level-1 variables to impute (and to use as predictors of each
#'   other); by default every numeric level-1 variable with missing values plus
#'   the others used as auxiliaries.
#' @param vars2 level-2 variables, likewise.
#' @param m number of imputed data sets.
#' @param burnin iterations before the first data set is kept.
#' @param between iterations between kept data sets.
#' @param binary variables to round to 0/1 after imputation (by default, those
#'   whose observed values are all 0 or 1).
#' @param seed random seed.
#' @return a list of `m` completed `hlm_data` objects (attribute "info": the
#'   number of values imputed per variable).
#' @export
impute_data <- function(data, vars1 = NULL, vars2 = NULL, m = 5, burnin = 500, between = 200, binary = NULL, seed = 1) {
  if (!identical(data$levels, 2)) stop("automated imputation is implemented for two-level data")
  set.seed(seed)
  l1 <- data$l1; l2 <- data$l2; id <- data$id2
  num <- function(d, v) v[vapply(v, function(z) is.numeric(d[[z]]), TRUE)]
  if (is.null(vars1)) vars1 <- num(l1, data$l1vars)
  if (is.null(vars2)) vars2 <- num(l2, data$l2vars)
  if (!length(vars1)) stop("no level-1 variables to model")
  g <- match(l1[[id]], l2[[id]]); if (anyNA(g)) stop("level-1 records without a level-2 unit")
  Y <- as.matrix(l1[, vars1, drop = FALSE]); W <- as.matrix(l2[, vars2, drop = FALSE])
  m1 <- is.na(Y); m2 <- is.na(W); p1 <- ncol(Y); p2 <- ncol(W); J <- nrow(l2); N <- nrow(Y)
  if (!any(m1) && !any(m2)) stop("no missing values in these variables")
  if (is.null(binary)) binary <- c(vars1, vars2)[vapply(c(vars1, vars2), function(v) { z <- c(l1[[v]], l2[[v]]); z <- z[!is.na(z)]; length(z) && all(z %in% c(0, 1)) }, TRUE)]
  # starting values: column means
  for (k in seq_len(p1)) Y[m1[, k], k] <- mean(Y[, k], na.rm = TRUE)
  for (k in seq_len(p2)) W[m2[, k], k] <- mean(W[, k], na.rm = TRUE)
  mu1 <- colMeans(Y); S1 <- stats::cov(Y) + diag(1e-6, p1)
  b <- matrix(0, J, p1); mu2 <- if (p2) colMeans(W) else numeric(0)
  Psi <- diag(c(diag(S1) / 4, if (p2) apply(W, 2, stats::var)), p1 + p2) + diag(1e-6, p1 + p2)
  nj <- tabulate(g, J); out <- list(); keep_at <- burnin + between * (seq_len(m) - 1)
  S0_1 <- diag(diag(S1) * 1e-3, p1); S0_2 <- diag(diag(Psi) * 1e-3, p1 + p2)
  for (it in seq_len(max(keep_at))) {
    # 1. missing level-1 values | b, mu1, Sigma1
    Y <- .cond_draw(Y, sweep(b[g, , drop = FALSE], 2, mu1, "+"), S1, m1)
    # 2. missing level-2 values | b, mu2, Psi (joint normal of (b, w))
    if (p2 && any(m2)) { C <- cbind(b, W); Cm <- cbind(matrix(FALSE, J, p1), m2); C <- .cond_draw(C, c(rep(0, p1), mu2), Psi, Cm); W <- C[, p1 + seq_len(p2), drop = FALSE] }
    # 3. b_j | data: prior from Psi given w_j, likelihood from the unit's level-1 rows
    S1i <- solve(S1); bw <- seq_len(p1); ww <- p1 + seq_len(p2)
    if (p2) { Bp <- Psi[bw, ww, drop = FALSE] %*% solve(Psi[ww, ww, drop = FALSE]); Pc <- Psi[bw, bw, drop = FALSE] - Bp %*% Psi[ww, bw, drop = FALSE]
      pm <- sweep(W, 2, mu2) %*% t(Bp) } else { Pc <- Psi; pm <- matrix(0, J, p1) }
    Pci <- solve(Pc); sums <- rowsum(sweep(Y, 2, mu1), g, reorder = TRUE)
    for (n in unique(nj)) { js <- which(nj == n); V <- solve(Pci + n * S1i); R <- chol((V + t(V)) / 2)
      mn <- (pm[js, , drop = FALSE] %*% Pci + sums[js, , drop = FALSE] %*% S1i) %*% V
      b[js, ] <- mn + matrix(stats::rnorm(length(js) * p1), length(js)) %*% R }
    # 4. mu1, Sigma1 (flat prior on mu1, weak inverse-Wishart on Sigma1)
    E <- Y - b[g, , drop = FALSE]
    mu1 <- colMeans(E) + drop(stats::rnorm(p1) %*% chol(S1 / N))
    E <- sweep(E, 2, mu1); S1 <- .riwish(N + p1, S0_1 + crossprod(E))
    # 5. mu2, Psi
    if (p2) mu2 <- colMeans(W) + drop(stats::rnorm(p2) %*% chol(Psi[ww, ww, drop = FALSE] / J))
    Cc <- cbind(b, if (p2) sweep(W, 2, mu2)); Psi <- .riwish(J + p1 + p2, S0_2 + crossprod(Cc))
    if (it %in% keep_at) {
      d <- data; Yk <- Y; Wk <- W
      for (v in intersect(binary, vars1)) Yk[, v] <- pmin(pmax(round(Yk[, v]), 0), 1)
      for (v in intersect(binary, vars2)) Wk[, v] <- pmin(pmax(round(Wk[, v]), 0), 1)
      d$l1[, vars1] <- Yk; if (p2) d$l2[, vars2] <- Wk
      d$missing <- "imputed"; out[[length(out) + 1]] <- d
    }
  }
  attr(out, "info") <- c(colSums(m1), colSums(m2))
  out
}

#' Fit a model with automated multiple imputation of missing data
#'
#' Imputes the missing values of the model's variables (and any auxiliary
#' variables) `m` times, fits the model to each completed data set and combines
#' the results with Rubin's rules ([hlm_combine()]), as HLM's automatic imputation
#' does.
#' @param spec a two-level model whose data were made with `missing = "keep"`.
#' @param m number of imputations.
#' @param aux other variables to include in the imputation model (level-1 or level-2).
#' @param method "jm" (a joint normal model for all the variables, sampled by
#'   Gibbs; [impute_data()]), "ml" (HLM's imputation model fitted by ML, with the
#'   parameters drawn from their large-sample distribution for each imputation, as
#'   in Shin & Raudenbush, 2013; [impute_ml()]; incomplete level-1 variables only)
#'   or "smc" (model-based imputation whose
#'   first factor is the analysis model itself, [impute_smc()]: respects random
#'   slopes, cross-level interactions and group-mean centering of incomplete
#'   predictors, which the joint model distorts; linear models).
#' @param ... passed to [impute_data()] or [impute_smc()].
#' @return the combined fit (see [hlm_combine()]), with the imputed data sets in
#'   `$imputed`.
#' @export
hlm_impute <- function(spec, m = 5, aux = character(0), method = c("jm", "ml", "smc"), ...) {
  method <- match.arg(method)
  if (!is.null(spec$settings$df_method)) stop(.ss_refuse, call. = FALSE)
  if (!is.null(spec$settings$robust)) stop(.cr2_refuse, call. = FALSE)
  # (a model read from a command file with autoimpute: is imputed here, once)
  spec$settings$autoimpute <- NULL
  D <- spec$data; if (!identical(D$levels, 2)) stop("automatic imputation is for two-level models, as in HLM2")
  if (!is.null(spec$settings$mhlm) && method == "smc") stop("model-based imputation (method = \"smc\") is for one outcome; use method = \"jm\" or \"ml\" for the multivariate model")
  imp <- if (method == "smc") impute_smc(spec, m = m, aux = aux, ...) else if (method == "ml") {
    used1 <- unique(c(spec$outcome, spec$settings$mhlm$outcomes, spec$l1$var, intersect(aux, D$l1vars)))
    used2 <- unique(c(unlist(lapply(spec$l2, `[[`, "preds")), intersect(aux, D$l2vars)))
    if (anyNA(D$l2[, used2, drop = FALSE])) stop("method = \"ml\" needs complete level-2 variables; use method = \"jm\"")
    inc <- used1[vapply(used1, function(v) anyNA(D$l1[[v]]), TRUE)]
    if (!length(inc)) stop("no missing values in the model's level-1 variables")
    impute_ml(D, vars = inc, preds1 = setdiff(used1, inc), preds2 = used2, m = m, ...)
  } else {
    used1 <- unique(c(spec$outcome, spec$settings$mhlm$outcomes, spec$l1$var, intersect(aux, D$l1vars)))
    used2 <- unique(c(unlist(lapply(spec$l2, `[[`, "preds")), intersect(aux, D$l2vars)))
    impute_data(D, vars1 = used1, vars2 = used2, m = m, ...)
  }
  fits <- lapply(imp, function(d) { s <- spec; s$data <- d; run_model(s) })
  out <- hlm_combine(fits); out$imputed <- imp; out$imputation_info <- attr(imp, "info"); out$imputation_method <- method
  out$imputation_trace <- attr(imp, "trace")
  out
}
