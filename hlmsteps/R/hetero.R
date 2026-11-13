# Heterogeneous level-1 variance (HLM2's "heterol1var"): log(sigma^2_ij) =
# a0 + a1*C1_ij + ..., estimated by full ML together with the rest of the model.

#' Model the level-1 variance (heterogeneous sigma^2)
#'
#' @param spec model so far (two-level, normal outcome).
#' @param predictors level-1 (or level-2) variables in the model for
#'   log(sigma^2). Estimation is by full ML, as in HLM.
#' @export
level1_variance <- function(spec, predictors) {
  if (spec$levels != 2 || !identical(spec$settings$family, "normal")) stop("for two-level linear models")
  for (v in predictors) if (!v %in% c(spec$data$l1vars, spec$data$l2vars)) stop("'", v, "' is not in the data")
  spec$settings$hetero <- predictors; spec$settings$method <- "ML"
  spec
}

.run_hetero <- function(spec) {
  hv <- spec$settings$hetero
  spec0 <- spec; spec0$settings$hetero <- NULL
  fit0 <- run_model(spec0)                         # homogeneous model, for the comparison
  b <- .build(spec); q <- ncol(b$Z2); p <- ncol(b$X); diag_only <- spec$settings$tau == "diagonal"
  if (length(b$y) != fit0$n) stop("missing values in the variance predictors: delete those cases first so both models use the same data")
  C <- cbind(1, as.matrix(b$d[, hv, drop = FALSE]))
  colnames(C) <- c("INTRCPT1", toupper(hv))
  na <- ncol(C); nth <- .ntheta(q, diag_only)
  dev <- function(par, detail = FALSE) {
    a <- par[seq_len(na)]; L <- .theta_to_L(par[na + seq_len(nth)], q, diag_only)
    d <- exp(drop(C %*% a)); s <- 1 / sqrt(d)
    bb <- list(X = b$X * s, Z2 = b$Z2 * s, Z3 = matrix(0, length(b$y), 0), y = b$y * s, g2 = b$g2, g3 = NULL)
    pr <- .prep(bb)
    f <- tryCatch(.profile(pr, L, matrix(0, 0, 0), per_top = detail), error = function(e) NULL)
    if (is.null(f)) return(1e100)
    R <- tryCatch(chol(f$XMX), error = function(e) NULL); if (is.null(R)) return(1e100)
    g <- backsolve(R, backsolve(R, f$XMy, transpose = TRUE))
    D <- sum(log(d)) + f$ld + f$yMy - sum(g * f$XMy) + length(b$y) * log(2 * pi)
    if (detail) return(list(dev = D, gamma = g, R = R, f = f, L = L)) else D
  }
  L0 <- t(chol(fit0$tau2 / fit0$sigma2 + diag(1e-10, q)))
  start <- c(log(fit0$sigma2), rep(0, na - 1), (L0 * sqrt(fit0$sigma2))[if (diag_only) cbind(seq_len(q), seq_len(q)) else lower.tri(L0, diag = TRUE)])
  r <- nlminb(start, dev, control = list(rel.tol = 1e-12, eval.max = 5000, iter.max = 2000))
  r2 <- optim(r$par, dev, method = "BFGS", control = list(reltol = 1e-14, maxit = 2000))
  if (r2$value < r$objective) r$par <- r2$par
  fin <- dev(r$par, detail = TRUE)
  a <- r$par[seq_len(na)]
  # standard errors of the alphas: expected information for (alpha, tau), as HLM
  s2i <- exp(drop(C %*% a)); Tm0 <- tcrossprod(fin$L)
  tp <- which(lower.tri(Tm0, diag = TRUE), arr.ind = TRUE)
  np <- na + nrow(tp); I <- matrix(0, np, np)
  for (i in split(seq_along(b$y), b$g2)) {
    n <- length(i); Z <- b$Z2[i, , drop = FALSE]
    Vi <- solve(diag(s2i[i], n) + Z %*% Tm0 %*% t(Z))
    dV <- c(lapply(seq_len(na), function(k) Vi * rep(s2i[i] * C[i, k], each = n)),
            lapply(seq_len(nrow(tp)), function(k) { E <- matrix(0, q, q); E[tp[k, 1], tp[k, 2]] <- E[tp[k, 2], tp[k, 1]] <- 1
              Vi %*% (Z %*% E %*% t(Z)) }))
    for (u in seq_len(np)) for (v in seq_len(u)) { val <- 0.5 * sum(dV[[u]] * t(dV[[v]])); I[u, v] <- I[u, v] + val; I[v, u] <- I[u, v] }
  }
  se_a <- sqrt(diag(solve(I)))[seq_len(na)]
  XMXi <- chol2inv(fin$R)
  meat <- Reduce(`+`, lapply(fin$f$tops, function(t) tcrossprod(t$XMy - t$XMX %*% fin$gamma)))
  Tm <- tcrossprod(fin$L); dimnames(Tm) <- list(colnames(b$Z2), colnames(b$Z2))
  g <- stats::setNames(fin$gamma, colnames(b$X))
  fit <- fit0; fit$build <- b
  fit$spec <- spec; fit$gamma <- g; fit$vcov <- XMXi; fit$vcov_robust <- XMXi %*% meat %*% XMXi
  dimnames(fit$vcov) <- dimnames(fit$vcov_robust) <- list(names(g), names(g))
  fit$tau2 <- Tm; fit$deviance <- fin$dev; fit$npar <- fit0$npar + na - 1
  fit$sigma2 <- NA; fit$se_tau <- NULL
  fit$hetero <- list(coef = stats::setNames(a, colnames(C)), se = stats::setNames(se_a, colnames(C)),
                     z = a / se_a, p = 2 * stats::pnorm(-abs(a / se_a)),
                     deviance_hom = fit0$deviance, npar_hom = fit0$npar,
                     chisq = fit0$deviance - fin$dev, df = na - 1, sigma2_i = exp(drop(C %*% a)))
  fit$hetero$p_hom <- stats::pchisq(fit$hetero$chisq, fit$hetero$df, lower.tail = FALSE)
  # unit OLS with known level-1 variances (for reliabilities and chi-square tests)
  fit$unit_ols <- .unit_ols(fit)
  fit
}
