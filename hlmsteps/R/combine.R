#' Combine results over plausible values or multiply imputed data sets
#'
#' Fits the same model to each of several outcomes (plausible values), or takes
#' a list of fits to multiply imputed data sets, and averages the results as
#' HLM does for a plausible-value or multiple-imputation run:
#'
#' * fixed effects: the average over the M fits;
#' * standard errors: Rubin's rules, sqrt(W + (1 + 1/M) B), where W is the
#'   average sampling variance and B the variance of the estimates between fits
#'   (for both the model-based and the robust standard errors);
#' * degrees of freedom: Rubin's nu = (M - 1)(1 + 1/r)^2, with
#'   r = (1 + 1/M) B / W, truncated to an integer and capped at the d.f. of a
#'   single fit (so with little missing information, the single fit's d.f.);
#'   separately for the model-based and robust standard errors;
#' * sigma^2 and tau: averages, with standard errors by Rubin's rules (fits by
#'   full ML);
#' * reliabilities and variance-component chi-squares: averages;
#' * a model for the level-1 variance (level1_variance()): its coefficients
#'   averaged, with standard errors by Rubin's rules, and no test of
#'   homogeneity (the residual files keep the first fit's level-1 variances).
#' 
#' Fits by full ML (AGQ, Laplace, Laplace-6, EM-Laplace-2) have no robust standard
#' errors, so only the model-based ones are combined. Ordinal and multinomial fits
#' combine the same way (thresholds included), with their tau, reliabilities and
#' chi-squares averaged.
#'
#' The fraction of missing information for each fixed effect is Rubin's
#' (r + 2/(nu + 3)) / (r + 1). HLM 8.2 prints a different number: it puts
#' lambda = (1 + 1/M) B / T (T the total variance) where Rubin has r, giving
#' (lambda + 2/(nu + 3)) / (lambda + 1); for sigma^2 it prints
#' (1 + 1/M) B / sqrt(T) (divided by the standard error rather than the
#' variance), and for tau it prints lambda. With `compat = TRUE` these are the
#' numbers reported. Checked against HLM2's averaged output for five plausible
#' values (`plausvals:`) and for five imputations (`autoimpute:`): estimates,
#' standard errors, d.f. and fractions of missing information agree.
#' @param x either a model specification (from [hlm_model()] and the level
#'   functions) or a list of fitted models.
#' @param outcomes with a specification: the level-1 variables holding the
#'   plausible values; the model is fitted to each in turn. In a multivariate model
#'   ([multivariate()]) each takes the place of the first outcome. Not with automatic
#'   imputation (`autoimpute:`), nor with `data`.
#' @param compat TRUE for HLM's fractions of missing information (see
#'   above); by default, the `compat` setting of the model.
#' @param data with a specification: a list of two or more data sets (from
#'   [hlm_data()] or [hlm_data_mdm()]), the multiply imputed versions of the
#'   data (HLM's multiply imputed MDM files); the model is fitted to each and the
#'   results combined. See [hlm_data_imputed()] for data sets that differ only in
#'   their level-1 file.
#' @return a fitted-model object (printed like any other) with the combined
#'   results, the individual fits in `$fits` and the fractions of missing
#'   information in `$fmi` (fixed effects, model-based), `$fmi_robust` and
#'   `$fmi_vc` (sigma^2 and tau).
#' @export
hlm_combine <- function(x, outcomes = NULL, compat = NULL, data = NULL) {
  if (inherits(x, "hlm_spec") && !is.null(x$settings$spatial)) stop(.spatial_settings_msg)
  if (inherits(x, "hlm_spec") && !is.null(x$settings$df_method)) stop(.ss_refuse, call. = FALSE)
  if (inherits(x, "hlm_spec") && !is.null(x$settings$robust)) stop(.cr2_refuse, call. = FALSE)
  if (inherits(x, "hlm_spec")) .no_combine_ml(x)
  if (inherits(x, "hlm_spec") && !is.null(x$settings$autoimpute) && (!is.null(data) || length(outcomes)))
    stop("automatic imputation can't be combined with plausible values or multiply imputed data files")
  fits <- if (inherits(x, "hlm_spec") && !is.null(data)) {
    # multiply imputed data files (HLM's "#MULTIPLE IMPUTATION MDM:" runs): the same model on each data set
    if (!is.list(data) || inherits(data, "hlm_data")) stop("data must be a list of data sets from hlm_data() or hlm_data_mdm()")
    if (length(data) < 2) stop("give two or more imputed data sets")
    lst <- hlm_spec_to_list(x)
    lapply(data, function(d) run_model(hlm_spec_from_list(lst, d)))
  } else if (inherits(x, "hlm_spec")) {
    if (length(outcomes) < 2) stop("give two or more outcome variables (plausible values)")
    # (the multivariate model: each plausible value takes the place of the first outcome; until
    # Dec 4, 2026 the fits all used the first outcome. HLM 8.2 runs only the first plausible
    # value of a multivariate model and writes an averaged file without results.)
    mh <- x$settings$mhlm
    if (!is.null(mh) && length(clash <- intersect(toupper(outcomes), toupper(mh$outcomes[-1]))))
      stop("the plausible values take the place of the first outcome, ", mh$outcomes[1], "; ", paste(clash, collapse = ", "), " is another outcome of the model")
    lapply(outcomes, function(v) {
      s <- x; s$outcome <- v
      if (!is.null(mh)) { s$settings$mhlm$outcomes[1] <- v; names(s$settings$mhlm$random)[1] <- v }
      run_model(s)
    })
  } else x
  if (length(fits) && all(vapply(fits, inherits, TRUE, "mhlm_fit"))) return(.combine_mhlm(fits, compat = isTRUE(compat) || isTRUE(fits[[1]]$spec$settings$mhlm$compat)))
  # (ordinal and multinomial fits combine the same way: γ, thresholds included, τ, and the
  # chi-squares and reliabilities)
  cat_fits <- all(vapply(fits, inherits, TRUE, "hlm_cat_fit"))
  if (!cat_fits && !all(vapply(fits, inherits, TRUE, "hlm_fit"))) stop("x must be a specification or a list of fitted models")
  M <- length(fits)
  G <- sapply(fits, `[[`, "gamma"); if (is.null(dim(G))) G <- matrix(G, nrow = 1)
  B <- if (nrow(G) == 1) matrix(stats::var(G[1, ])) else stats::cov(t(G))
  W <- Reduce(`+`, lapply(fits, `[[`, "vcov")) / M
  # (fits by full ML, AGQ or a Laplace method, have no robust SEs)
  robust <- all(vapply(fits, function(f) !is.null(f$vcov_robust), TRUE))
  Wr <- if (robust) Reduce(`+`, lapply(fits, `[[`, "vcov_robust")) / M
  out <- fits[[1]]
  out$gamma <- stats::setNames(rowMeans(G), names(fits[[1]]$gamma))
  out$vcov <- W + (1 + 1 / M) * B; dimnames(out$vcov) <- dimnames(fits[[1]]$vcov)
  if (robust) { out$vcov_robust <- Wr + (1 + 1 / M) * B; dimnames(out$vcov_robust) <- dimnames(fits[[1]]$vcov) }
  if (is.null(compat)) compat <- isTRUE(fits[[1]]$spec$settings$compat)
  df1 <- fits[[1]]$df
  rub <- function(Wd) {
    Bd <- (1 + 1 / M) * diag(B); r <- Bd / Wd; lam <- Bd / (Wd + Bd)
    nu <- suppressWarnings(as.integer(pmin((M - 1) * (1 + 1 / r)^2, .Machine$integer.max)))
    nu <- ifelse(is.na(nu) | nu <= 0 | nu > df1, df1, nu)
    list(df = nu, fmi = stats::setNames(if (compat) (lam + 2 / (nu + 3)) / (lam + 1) else (r + 2 / (nu + 3)) / (r + 1), names(out$gamma)))
  }
  a <- rub(diag(W)); ar <- if (robust) rub(diag(Wr))
  out$df <- a$df; out$df_robust <- ar$df; out$fmi <- a$fmi; out$fmi_robust <- ar$fmi
  avg <- function(get) Reduce(`+`, lapply(fits, get)) / M
  if (!cat_fits) out$sigma2 <- avg(function(f) f$sigma2)
  out$tau2 <- avg(function(f) f$tau2)
  if (!is.null(fits[[1]]$tau3)) out$tau3 <- avg(function(f) f$tau3)
  if (!is.null(fits[[1]]$unit_ols)) {
    u <- fits[[1]]$unit_ols
    for (nm in intersect(names(u), c("reliability", "chisq", "reliability2", "reliability3", "chisq2", "chisq3")))
      u[[nm]] <- avg(function(f) f$unit_ols[[nm]])
    # the random coefficients' fitted values from the averaged fixed effects (two levels), so
    # the residual files' FV, OL and EC agree with the averaged EB estimates
    b1 <- fits[[1]]$build
    if (is.matrix(u$fitted) && fits[[1]]$spec$levels == 2 && !is.null(b1$W2))
      for (k in colnames(u$fitted)) u$fitted[, k] <- drop(as.matrix(b1$W2[[k]]) %*% out$gamma[b1$st$l1 == k])
    out$unit_ols <- u
  }
  # sigma^2 and tau: Rubin's rules elementwise, from fits by full ML
  se_list <- lapply(fits, `[[`, "se_tau"); out$se_tau <- NULL; out$fmi_vc <- NULL
  if (all(vapply(se_list, function(z) !is.null(z) && is.matrix(z$tau2), TRUE))) {
    pool <- function(est, se) {
      d <- dim(as.matrix(est[[1]])); Bv <- (1 + 1 / M) * apply(array(unlist(est), c(d, M)), 1:2, stats::var)
      Wv <- Reduce(`+`, lapply(se, function(z) z^2)) / M; Tv <- Wv + Bv
      list(se = sqrt(Tv), B = Bv, T = Tv)
    }
    pt <- pool(lapply(fits, function(f) f$tau2), lapply(se_list, `[[`, "tau2"))
    S2 <- pt$se; dimnames(S2) <- dimnames(out$tau2)
    se_out <- list(sigma2 = NA, tau2 = S2); fv <- list(tau2 = pt$B / pt$T)
    if (!anyNA(vapply(se_list, function(z) z$sigma2, 0))) {
      ps <- pool(lapply(fits, function(f) matrix(f$sigma2)), lapply(se_list, function(z) matrix(z$sigma2)))
      se_out$sigma2 <- ps$se[1, 1]; fv$sigma2 <- if (compat) ps$B[1, 1] / ps$se[1, 1] else ps$B[1, 1] / ps$T[1, 1]
    }
    dimnames(fv$tau2) <- dimnames(out$tau2)
    out$se_tau <- se_out; out$fmi_vc <- fv
  }
  # a model for the level-1 variance: its coefficients averaged, their SEs by Rubin's rules,
  # and no test of homogeneity (the residual files keep the first fit's variances)
  if (all(vapply(fits, function(f) !is.null(f$hetero), TRUE))) {
    h <- fits[[1]]$hetero; k <- length(h$coef)
    A <- matrix(unlist(lapply(fits, function(f) f$hetero$coef)), k)
    Wa <- rowMeans(matrix(unlist(lapply(fits, function(f) f$hetero$se^2)), k))
    h$coef[] <- rowMeans(A); h$se[] <- sqrt(Wa + (1 + 1 / M) * apply(A, 1, stats::var))
    h$z <- h$coef / h$se; h$p <- 2 * stats::pnorm(-abs(h$z))
    h$deviance_hom <- h$npar_hom <- h$chisq <- h$df <- h$p_hom <- NA
    out$hetero <- h
  }
  # HMLM and HMLM2 (Dec 4, 2026; until then the level-1 structure, Delta and their SEs were the
  # first fit's, with its model comparison): the structure's parameters, tau and Delta averaged
  # elementwise, their SEs by Rubin's rules; no comparison of structures (it needs deviances)
  if (all(vapply(fits, inherits, TRUE, "hmlm_fit"))) {
    h <- fits[[1]]$hmlm
    for (nm in c("sig", "tau", "T3", "Delta")) if (length(h$u[[nm]])) {
      E <- lapply(fits, function(f) as.matrix(f$hmlm$u[[nm]])); d <- dim(E[[1]]); A <- array(unlist(E), c(d, M))
      h$u[[nm]][] <- apply(A, 1:2, mean)
      S <- lapply(fits, function(f) f$hmlm$u_se[[nm]])
      if (all(vapply(S, function(z) length(z) > 0, TRUE)))
        h$u_se[[nm]][] <- sqrt(Reduce(`+`, lapply(S, function(z) as.matrix(z)^2)) / M + (1 + 1 / M) * apply(A, 1:2, stats::var))
    }
    h$gamma[] <- out$gamma
    out$hmlm <- h; out$hmlm_others <- list(); out$se_tau <- NULL
  }
  out$deviance <- NA; out$population_average <- NULL
  out$combined <- list(M = M, outcomes = vapply(fits, function(f) f$spec$outcome, ""), imputed_data = !is.null(data) && inherits(x, "hlm_spec"))
  out$fits <- fits
  out
}

#' Multiply imputed versions of a data set
#'
#' Makes one data set per imputed level-1 file, each with the level-2 (and
#' level-3) files of `data`, for [hlm_combine()]'s `data` argument. HLM itself
#' takes one MDM file per imputation; for those, use [hlm_data_mdm()] on each.
#' @param data the data the model was set up with (its level-1 file is the
#'   first imputation, or one of them).
#' @param level1 a list of data frames, the other imputations' level-1 files, with
#'   the same IDs and variables as `data`'s.
#' @param include whether `data` itself is the first imputation (default `TRUE`).
#' @return a list of data sets.
#' @export
hlm_data_imputed <- function(data, level1, include = TRUE) {
  if (is.data.frame(level1)) level1 <- list(level1)
  ids <- c(data$id2, data$id3, data$id4)
  out <- lapply(seq_along(level1), function(i) {
    l1 <- as.data.frame(level1[[i]])
    miss <- setdiff(c(ids, data$l1vars), names(l1))
    if (length(miss)) stop("imputed level-1 file ", i, " lacks ", paste(miss, collapse = ", "))
    hlm_data(l1[, c(ids[ids %in% names(l1)], data$l1vars), drop = FALSE], data$l2, data$l3, id2 = data$id2, id3 = data$id3,
             missing = .or(data$missing, "delete now"))
  })
  if (include) c(list(data), out) else out
}
