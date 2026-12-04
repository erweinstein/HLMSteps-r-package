# Heterogeneous level-1 variance (HLM2's "heterol1var"): log(sigma^2_ij) =
# a0 + a1*C1_ij + ..., estimated by full ML together with the rest of the model.

#' Model the level-1 variance (heterogeneous sigma^2)
#'
#' @param spec model so far (two-level, normal outcome).
#' @param predictors level-1 (or level-2) variables in the model for
#'   log(sigma^2). Estimation is by full ML, as in HLM. A diagonal tau is allowed.
#'   With sampling weights ([sampling_weights()]) the model is fitted by ML on the
#'   weighted data; with `estimation(compat = TRUE)` as HLM 8.2 does (its variance
#'   model's equation takes the residuals on the original scale; checked on HLM runs
#'   taken to convergence, which its default iteration limits stop well short of).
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
  r <- .nlminb_guarded(start, dev, control = list(rel.tol = 1e-12, eval.max = 5000, iter.max = 2000))
  r2 <- optim(r$par, dev, method = "BFGS", control = list(reltol = 1e-14, maxit = 2000))
  if (r2$value < r$objective) r$par <- r2$par
  # (a saddle point: with a random slope's Cholesky element at 0, tau is singular and the
  # deviance is symmetric in that element's sign, so the searches can stop there with a
  # zero gradient and a negative curvature; step along that direction and search again.
  # Dec 4: 5e-4 above the minimum on an imputed HSB data set)
  H <- tryCatch(stats::optimHess(r$par, dev), error = function(e) NULL)
  if (!is.null(H) && all(is.finite(H))) {
    ev <- eigen((H + t(H)) / 2, symmetric = TRUE)
    if (min(ev$values) < 0) {
      v <- ev$vectors[, which.min(ev$values)]; f0 <- dev(r$par); best <- NULL
      for (h in c(0.1, 0.03, 0.01)) for (sg in c(1, -1)) { pp <- r$par + sg * h * v; fp <- dev(pp); if (is.finite(fp) && fp < f0 && (is.null(best) || fp < best$f)) best <- list(par = pp, f = fp) }
      if (!is.null(best)) {
        r3 <- .nlminb_guarded(best$par, dev, control = list(rel.tol = 1e-12, eval.max = 5000, iter.max = 2000))
        if (r3$objective < f0) r$par <- r3$par
      }
    }
  }
  # polish: Newton steps with central-difference gradients (the searches can stop where the
  # deviance is flat to their tolerance; Dec 4, 5e-4 short on an imputed HSB data set)
  n_newton <- 0
  H <- tryCatch(stats::optimHess(r$par, dev), error = function(e) NULL)
  if (!is.null(H) && all(is.finite(H))) for (it in 1:5) {
    par <- r$par; h <- 1e-5 * pmax(1, abs(par)); fv <- dev(par)
    gr <- vapply(seq_along(par), function(k) { e <- replace(numeric(length(par)), k, h[k]); (dev(par + e) - dev(par - e)) / (2 * h[k]) }, 1)
    st <- tryCatch(-solve(H, gr), error = function(e) NULL)
    if (is.null(st) || !all(is.finite(st))) break
    lam <- 1; repeat { np <- par + lam * st; nf <- dev(np); if (is.finite(nf) && nf <= fv + 1e-10) break; lam <- lam / 2; if (lam < 1e-3) break }
    if (!is.finite(nf) || nf > fv + 1e-10) break
    r$par <- np; n_newton <- n_newton + 1
    if (fv - nf < 1e-9 || max(abs(lam * st)) < 1e-8) break
    H <- tryCatch(stats::optimHess(r$par, dev), error = function(e) NULL); if (is.null(H) || !all(is.finite(H))) break
  }
  # sampling weights with compat = TRUE: HLM2's estimates. Found Dec 4, 2026 from HLM 8.2 runs
  # taken to convergence (microit:3000, stopmicro:1e-8, stopmacro:1e-7; with its defaults,
  # microit:20 and stopmacro:1e-4, HLM stops well short) on HSB with level-1, level-2 and
  # both weights: gamma and tau are the weighted model's ML estimates given alpha, but
  # alpha solves sum_ij c_ij (E_ij / exp(c_ij'alpha) - 1) = 0 with E_ij the expected squared
  # residual on the original scale, y - x'gamma - z'u*, using the transformed model's EB
  # estimates u* (sqrt(w2) times u, as in HLM2's PQL) and their posterior variance; not the
  # weighted likelihood's equation, whose residuals are on the weighted scale. Without
  # weights both are the likelihood equation.
  hlm_w <- !is.null(b$weights) && isTRUE(spec$settings$compat)
  if (hlm_w) {
    idx <- split(seq_along(b$y), b$g2); w1 <- b$weights$w1; sw2 <- sqrt(b$weights$w2)
    th_of <- function(a, th0) {
      ft <- function(t) dev(c(a, t))
      rt <- .nlminb_guarded(th0, ft, control = list(rel.tol = 1e-14, eval.max = 5000, iter.max = 2000))
      .newton_polish(rt$par, ft)$par
    }
    score <- function(a, th) {
      fo <- dev(c(a, th), detail = TRUE); Tm <- tcrossprod(fo$L); d <- exp(drop(C %*% a))
      e <- b$y - drop(b$X %*% fo$gamma); E <- numeric(length(e))
      for (i in idx) {
        Z <- b$Z2[i, , drop = FALSE]; n <- length(i); j <- b$g2[i[1]]
        Vi <- solve(Z %*% Tm %*% t(Z) + diag(d[i], n)); u <- Tm %*% t(Z) %*% Vi %*% e[i]
        PV <- Tm - Tm %*% t(Z) %*% Vi %*% Z %*% Tm
        E[i] <- ((e[i] - sw2[j] * drop(Z %*% u))^2 + sw2[j]^2 * rowSums((Z %*% PV) * Z)) / w1[i]
      }
      drop(crossprod(C, E / d - 1))
    }
    a <- r$par[seq_len(na)]; th <- r$par[na + seq_len(nth)]
    th <- th_of(a, th); sc <- score(a, th)
    for (k in 1:50) {
      # Newton steps on alpha, the Jacobian by central differences (tau re-estimated each time)
      J <- vapply(seq_len(na), function(m) { h <- 1e-5 * max(1, abs(a[m])); ep <- replace(numeric(na), m, h)
        (score(a + ep, th_of(a + ep, th)) - score(a - ep, th_of(a - ep, th))) / (2 * h) }, numeric(na))
      st <- -solve(J, sc); a <- a + st; th <- th_of(a, th); sc <- score(a, th)
      if (max(abs(st)) < 1e-10) break
    }
    r$par <- c(a, th)
  }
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
  # (sampling weights: HLM2's deviance for weighted data, minus q sum(log w2), as for the
  # homogeneous model)
  dw <- if (!is.null(b$weights)) -q * sum(log(b$weights$w2)) else 0
  fit$tau2 <- Tm; fit$deviance <- fin$dev + dw; fit$npar <- fit0$npar + na - 1
  fit$sigma2 <- NA; fit$se_tau <- NULL
  fit$iter_info <- .iter_opt(r, r2, newton = n_newton, what = "likelihood (level-1 variance model)")
  fit$converged <- r$convergence == 0 || r2$convergence == 0
  fit$hetero <- list(coef = stats::setNames(a, colnames(C)), se = stats::setNames(se_a, colnames(C)),
                     z = a / se_a, p = 2 * stats::pnorm(-abs(a / se_a)),
                     deviance_hom = fit0$deviance, npar_hom = fit0$npar,
                     chisq = fit0$deviance - fin$dev - dw, df = na - 1, sigma2_i = exp(drop(C %*% a)))
  fit$hetero$p_hom <- stats::pchisq(fit$hetero$chisq, fit$hetero$df, lower.tail = FALSE)
  # unit OLS with known level-1 variances (for reliabilities and chi-square tests)
  fit$unit_ols <- .unit_ols(fit)
  fit
}

#' Known level-1 variances ("V-known", e.g. meta-analysis)
#'
#' HLM's `varianceknown:` option (manual sections 11.3 and 11.3.4): instead of
#' estimating sigma^2, each level-1 record's error variance is taken as known,
#' from a level-1 variable. The usual use is a meta-analysis with one record
#' per study: the outcome is the study's effect size, the variable holds its
#' squared standard error, and the level-2 equation models the true effects.
#' Two-level linear models, REML or ML. Reproduces HLM 8.2's estimates,
#' standard errors, chi-square test and reliability. HLM's printed deviance
#' leaves out the known variances' sum(log v) (and has its usual parity
#' offset); `deviance(fit, compat = TRUE)` gives HLM's number. Not combined with
#' sampling weights, constraints or FIRC, as yet.
#' @param spec model so far.
#' @param variable name of the level-1 variable holding the known variances.
#' @export
known_variance <- function(spec, variable) {
  if (spec$levels != 2 || !identical(spec$settings$family, "normal")) stop("for two-level linear models")
  if (!variable %in% spec$data$l1vars) stop("'", variable, "' is not a level-1 variable")
  spec$settings$vknown <- variable
  spec
}

.run_vknown <- function(spec) {
  b <- .build(spec); q <- ncol(b$Z2); p <- ncol(b$X); diag_only <- spec$settings$tau == "diagonal"
  v <- b$d[[spec$settings$vknown]]
  if (any(!is.finite(v)) || any(v <= 0)) stop("the known variances must be positive")
  reml <- spec$settings$method == "REML"; s <- 1 / sqrt(v)
  bb <- list(X = b$X * s, Z2 = b$Z2 * s, Z3 = matrix(0, length(b$y), 0), y = b$y * s, g2 = b$g2, g3 = NULL)
  pr <- .prep(bb); nth <- .ntheta(q, diag_only)
  dev <- function(th, detail = FALSE) {
    L <- .theta_to_L(th, q, diag_only)
    f <- tryCatch(.profile(pr, L, matrix(0, 0, 0), per_top = detail), error = function(e) NULL)
    if (is.null(f)) return(1e100)
    R <- tryCatch(chol(f$XMX), error = function(e) NULL); if (is.null(R)) return(1e100)
    g <- backsolve(R, backsolve(R, f$XMy, transpose = TRUE))
    D <- sum(log(v)) + f$ld + f$yMy - sum(g * f$XMy) + length(b$y) * log(2 * pi)
    if (reml) D <- D + 2 * sum(log(diag(R))) - p * log(2 * pi)
    if (detail) list(dev = D, gamma = g, R = R, f = f, L = L) else D
  }
  best <- NULL
  for (s0 in c(0.1, 1, 10) * sqrt(stats::var(b$y))) {
    st <- if (diag_only) rep(s0, q) else { L <- diag(s0, q); L[lower.tri(L, diag = TRUE)] }
    r <- .nlminb_guarded(st, dev, control = list(rel.tol = 1e-12, eval.max = 5000, iter.max = 2000))
    if (is.null(best) || r$objective < best$objective) best <- r
  }
  fin <- dev(best$par, detail = TRUE)
  XMXi <- chol2inv(fin$R)
  meat <- Reduce(`+`, lapply(fin$f$tops, function(t) tcrossprod(t$XMy - t$XMX %*% fin$gamma)))
  Tm <- tcrossprod(fin$L); dimnames(Tm) <- list(colnames(b$Z2), colnames(b$Z2))
  g <- stats::setNames(fin$gamma, colnames(b$X))
  V <- XMXi; Vr <- XMXi %*% meat %*% XMXi; dimnames(V) <- dimnames(Vr) <- list(names(g), names(g))
  fit <- list(spec = spec, build = b, gamma = g, vcov = V, vcov_robust = Vr, sigma2 = NA, tau2 = Tm, tau3 = matrix(0, 0, 0),
              deviance = fin$dev, n = length(b$y), J = max(b$g2), K = NA, method = spec$settings$method, converged = best$convergence == 0,
              npar = (if (reml) 0 else p) + (if (diag_only) q else q * (q + 1) / 2), vknown = spec$settings$vknown,
              vknown_logdet = sum(log(v)))
  fit$iter_info <- .iter_opt(best, starts = 3, evaluations = NA, what = if (reml) "restricted likelihood" else "likelihood")
  fit$df <- .fixed_df(fit)
  # the unit regressions use the known variances (sigma^2 = 1 after scaling)
  f2 <- fit; f2$hetero <- list(sigma2_i = v); fit$unit_ols <- .unit_ols(f2)
  if (!reml) {
    # SEs of tau: expected information, as for other ML fits
    fit$se_tau <- tryCatch({ f3 <- fit; f3$build <- list(Z2 = bb$Z2, Z3 = bb$Z3, y = bb$y, g2 = b$g2, g3 = NULL); f3$sigma2 <- 1
      se <- .se_varcomp_known(f3); se }, error = function(e) NULL)
  }
  class(fit) <- "hlm_fit"
  fit
}

# Expected-information SEs of tau when the level-1 variances are known (data scaled to unit variance)
.se_varcomp_known <- function(fit) {
  b <- fit$build; T2 <- fit$tau2; q2 <- ncol(b$Z2)
  idx <- which(lower.tri(T2, diag = TRUE), arr.ind = TRUE); np <- nrow(idx); I <- matrix(0, np, np)
  for (i in split(seq_along(b$y), b$g2)) {
    n <- length(i); Z <- b$Z2[i, , drop = FALSE]; Vi <- solve(diag(1, n) + Z %*% T2 %*% t(Z))
    A <- lapply(seq_len(np), function(k) { E <- matrix(0, q2, q2); E[idx[k, 1], idx[k, 2]] <- E[idx[k, 2], idx[k, 1]] <- 1; Vi %*% (Z %*% E %*% t(Z)) })
    for (u in seq_len(np)) for (w in seq_len(u)) { val <- 0.5 * sum(A[[u]] * t(A[[w]])); I[u, w] <- I[u, w] + val; if (u != w) I[w, u] <- I[w, u] + val }
  }
  se <- sqrt(diag(solve(I))); S <- matrix(0, q2, q2, dimnames = dimnames(T2))
  S[idx] <- se; S[idx[, 2:1, drop = FALSE]] <- se
  list(sigma2 = NA, tau2 = S, tau3 = matrix(0, 0, 0))
}

#' Test of homogeneity of the level-1 variance (HLM2's "Test homogeneity of level-1 variance")
#'
#' The statistic that HLM2 prints when the option
#' is set (batch keyword \code{homvar:y}; SSI's FAQ "Level-1 variance: homogeneous or
#' heterogeneous?" cites Bryk and Raudenbush's text, pp. 207-211, for it): for each level-2 unit with sufficient data and
#' \eqn{n_j > q} (\eqn{q} random level-1 coefficients), \eqn{S_j^2} is its residual variance
#' from its own OLS regression on the random coefficients (fixed slopes treated as known),
#' \eqn{d_j = (\ln S_j^2 - \sum f_j \ln S_j^2 / \sum f_j) / \sqrt{2 / f_j}} with
#' \eqn{f_j = n_j - q}, and \eqn{H = \sum d_j^2} is referred to a chi-square on (units - 1)
#' d.f. As in HLM 8.2 (and its residual file's OLSRSVAR), \eqn{S_j^2 = (SSR_j + 1)/f_j};
#' checked against HLM2 on HSB (245.76576 on 159 d.f.) and radon (63.83435 on 56 d.f.;
#' 57 of the 85 counties used).
#' @param fit a two-level linear fit (\code{run_model()}), without weights.
#' @param compat \code{TRUE} for HLM's p-value approximation.
#' @return a list: \code{chisq}, \code{df}, \code{p}, \code{units}.
#' @export
homogeneity_test <- function(fit, compat = isTRUE(fit$spec$settings$compat)) {
  if (!isTRUE(fit$spec$levels == 2) || !identical(.or(fit$family, "normal"), "normal") || !is.null(fit$weights) ||
      !is.null(fit$hetero) || is.null(fit$unit_ols))
    stop("the homogeneity test is for two-level linear models without weights or a level-1 variance model")
  u <- fit$unit_ols; q <- ncol(fit$build$Z2); nj <- as.numeric(lengths(split(seq_along(fit$build$y), fit$build$g2)))
  ok <- u$suff & nj > q
  ssr <- u$ssr
  if (!is.null(vk <- fit$spec$settings$vknown)) {
    # known level-1 variances (HLM2 8.2 with homvar:y, checked Dec 4): each unit's residual
    # sum of squares weighted by 1/v, i.e. on the data scaled to unit level-1 variance
    b <- fit$build; v <- b$d[[vk]]; rand <- colnames(b$Z2); nonr <- !(b$st$l1 %in% rand)
    ys <- b$y - if (any(nonr)) drop(b$X[, nonr, drop = FALSE] %*% fit$gamma[nonr]) else 0
    idx <- split(seq_along(b$y), b$g2)
    ssr <- vapply(seq_along(idx), function(j) {
      if (!u$suff[j]) return(NA_real_)
      i <- idx[[j]]; r <- ys[i] - drop(b$Z2[i, , drop = FALSE] %*% u$beta[j, ]); sum(r^2 / v[i])
    }, 1)
  }
  f <- nj[ok] - q; ls2 <- log((ssr[ok] + 1) / f)
  d <- (ls2 - sum(f * ls2) / sum(f)) / sqrt(2 / f)
  H <- sum(d^2); df <- sum(ok) - 1
  list(chisq = H, df = df, p = p_chisq(H, df, compat), units = sum(ok))
}
