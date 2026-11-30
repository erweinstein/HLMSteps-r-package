# Model-based ("substantive-model-compatible") multiple imputation for two-level
# linear models. The joint normal imputation model of impute_data() treats the
# variables symmetrically, so it can't reproduce random slopes, cross-level
# interactions or group-mean centering of an incomplete predictor: imputations from
# it understate those effects (Enders, Mistler & Keller, 2016; Grund, Ludtke &
# Robitzsch, 2016, 2018). Here the imputation model is factored instead, the
# sequential modeling approach (Ludtke, Robitzsch & West, 2020; Grund, Ludtke &
# Robitzsch, 2021, R package mdmb); see also Erler et al. (2016) and Enders, Du &
# Keller (2020, Blimp):
#   p(y | x, w) [the analysis model itself]  x  p(x | w)  x  p(w),
# with each incomplete level-1 predictor x_k given a linear (or, for 0/1 variables,
# probit) model with a random intercept on the predictors before it and the
# level-2 variables, and each incomplete level-2 predictor a regression on the
# level-2 variables before it. Everything is sampled by Gibbs. Because the analysis
# model is linear in each predictor (even with random slopes, interactions and
# group-mean centering), each missing value's full conditional is normal; it is
# found exactly by evaluating the log density at three points. Missing outcomes are
# drawn from the analysis model.

.smc_design <- function(spec, L1, W, g, gm1 = NULL, gm2 = NULL) {
  st <- .structure(spec); x1 <- list(INTRCPT = rep(1, nrow(L1)))
  for (i in seq_len(nrow(spec$l1))) {
    v <- spec$l1$var[i]; z <- L1[, v]
    x1[[toupper(v)]] <- switch(spec$l1$center[i], none = z, grand = z - gm1[[v]], group = z - stats::ave(z, g))
  }
  c2 <- function(v, center) { val <- W[, v]; (if (center == "grand") val - gm2[[v]] else val)[g] }
  X <- matrix(0, nrow(L1), nrow(st))
  for (k in seq_len(nrow(st))) {
    eq2 <- spec$l2[[st$l1[k]]]; col <- x1[[st$l1[k]]]
    if (st$q[k] > 0) { v <- eq2$preds[st$q[k]]; col <- col * c2(v, eq2$center[[v]]) }
    X[, k] <- col
  }
  P <- .P(spec); rk <- P[vapply(P, function(p) isTRUE(spec$l2[[p]]$random), TRUE)]
  Z <- if (length(rk)) do.call(cbind, x1[rk]) else matrix(0, nrow(L1), 0)
  list(X = X, Z = Z)
}

# probit latent variables: z ~ N(mu, 1) truncated to z > 0 if x = 1, z < 0 if x = 0
.rtnorm_sign <- function(mu, x) {
  lo <- ifelse(x == 1, stats::pnorm(-mu), 0); hi <- ifelse(x == 1, 1, stats::pnorm(-mu))
  u <- stats::runif(length(mu), lo, hi); u <- pmin(pmax(u, 1e-12), 1 - 1e-12)
  mu + stats::qnorm(u)
}

#' Model-based multiple imputation for a two-level linear model
#'
#' Imputes the missing values of the outcome and of level-1 and level-2 predictors
#' from a factored model whose first factor is the analysis model itself
#' (substantive-model-compatible imputation), so random slopes, cross-level
#' interactions and group-mean centering of incomplete predictors are respected.
#' See [hlm_impute()] for fitting and combining.
#' @param spec a two-level linear model whose data were made with `missing = "keep"`.
#' @param m number of imputed data sets.
#' @param aux other level-1 or level-2 variables to use as auxiliary predictors in
#'   the covariate models (imputed too if incomplete).
#' @param burnin iterations before the first data set is kept.
#' @param between iterations between kept data sets.
#' @param seed random seed.
#' @return a list of `m` completed `hlm_data` objects (attributes "info": values
#'   imputed per variable; "trace": the analysis model's fixed effects at each
#'   iteration, for checking convergence).
#' @details Covariate models: each incomplete level-1 variable is regressed (normal,
#'   or probit for 0/1 variables) on an intercept, the complete level-1 variables,
#'   the incomplete ones earlier in the list and all the level-2 variables, with a
#'   random intercept per level-2 unit; each incomplete level-2 variable on the
#'   complete level-2 variables and the incomplete ones before it. Priors are flat
#'   for coefficients and uniform for standard deviations. Grand-mean centering
#'   constants are recomputed from the completed data at each iteration.
#' @export
impute_smc <- function(spec, m = 5, aux = character(0), burnin = 300, between = 100, seed = 1) {
  keep_at <- burnin + between * (seq_len(m) - 1)
  core <- .smc_core(spec, aux, max(keep_at), seed, keep_at)
  res <- core$data
  attr(res, "info") <- core$info; attr(res, "trace") <- core$trace
  res
}

# The sampler behind impute_smc() and bayesian(missing = "model") (Nov 22): n_iter sweeps; the completed data
# kept at the sweeps in keep_at. With pr (bayes_priors()) and ps (.prior_scale()) the analysis model gets
# bayesian()'s priors (normal fixed effects, the sigma prior, tau's uniform / Huang-Wand / inverse-Wishart prior),
# and record = TRUE returns every sweep's gamma, sigma^2 and tau (lower triangle); without them, the flat
# priors impute_smc() has always used (same draws as before).
.smc_core <- function(spec, aux, n_iter, seed, keep_at = integer(0), pr = NULL, ps = NULL, record = FALSE) {
  m <- length(keep_at)
  D <- spec$data
  if (!identical(D$levels, 2) || spec$levels != 2) stop("model-based imputation is implemented for two-level models")
  if (!identical(spec$settings$family, "normal")) stop("model-based imputation is implemented for linear models (normal outcome)")
  set.seed(seed)
  l1 <- D$l1; l2 <- D$l2; id <- D$id2; g <- match(l1[[id]], l2[[id]]); if (anyNA(g)) stop("level-1 records without a level-2 unit")
  J <- nrow(l2); N <- nrow(l1); nj <- tabulate(g, J)
  yv <- spec$outcome; x1v <- spec$l1$var; x2v <- unique(unlist(lapply(spec$l2, `[[`, "preds")))
  a1 <- setdiff(intersect(aux, D$l1vars), c(yv, x1v)); a2 <- setdiff(intersect(aux, D$l2vars), x2v)
  v1 <- c(x1v, a1); v2 <- c(x2v, a2)
  L1 <- as.matrix(l1[, c(yv, v1), drop = FALSE]); W <- as.matrix(l2[, v2, drop = FALSE]); storage.mode(L1) <- "double"; storage.mode(W) <- "double"
  M1 <- is.na(L1); M2 <- is.na(W)
  if (!any(M1) && !any(M2)) stop("no missing values in the model's variables")
  inc1 <- v1[colSums(M1[, v1, drop = FALSE]) > 0]; inc2 <- v2[colSums(M2) > 0]
  com1 <- setdiff(v1, inc1); com2 <- setdiff(v2, inc2)
  isbin <- function(z) { z <- z[!is.na(z)]; length(z) > 0 && all(z %in% c(0, 1)) }
  bin1 <- inc1[vapply(inc1, function(v) isbin(L1[, v]), TRUE)]; bin2 <- inc2[vapply(inc2, function(v) isbin(W[, v]), TRUE)]
  # binary variables first, so that fewer continuous variables are predictors in probit models
  inc1 <- c(bin1, setdiff(inc1, bin1)); inc2 <- c(bin2, setdiff(inc2, bin2))
  # starting values
  for (v in c(yv, v1)) { mi <- M1[, v]; if (any(mi)) L1[mi, v] <- if (v %in% bin1) stats::rbinom(sum(mi), 1, mean(L1[, v], na.rm = TRUE)) else mean(L1[, v], na.rm = TRUE) }
  for (v in v2) { mi <- M2[, v]; if (any(mi)) W[mi, v] <- if (v %in% bin2) stats::rbinom(sum(mi), 1, mean(W[, v], na.rm = TRUE)) else mean(W[, v], na.rm = TRUE) }
  # covariate models: predictors (names) and parameters
  cm1 <- lapply(seq_along(inc1), function(k) list(var = inc1[k], pred1 = c(com1, inc1[seq_len(k - 1)]), pred2 = v2,
                                                   bin = inc1[k] %in% bin1, a = NULL, b = rep(0, J), s2 = 1, psi = 1))
  cm2 <- lapply(seq_along(inc2), function(k) list(var = inc2[k], pred = c(com2, inc2[seq_len(k - 1)]), bin = inc2[k] %in% bin2, a = NULL, s2 = 1))
  V1 <- function(cm) cbind(1, L1[, cm$pred1, drop = FALSE], W[g, cm$pred2, drop = FALSE])
  V2 <- function(cm) cbind(1, W[, cm$pred, drop = FALSE])
  # analysis model state
  gm <- function() list(g1 = as.list(colMeans(L1[, x1v, drop = FALSE])), g2 = as.list(colMeans(W[, x2v, drop = FALSE])))
  G <- gm(); des <- .smc_design(spec, L1, W, g, G$g1, G$g2); p <- ncol(des$X); q <- ncol(des$Z)
  if (!q) stop("the model has no random effects")
  ga <- qr.solve(des$X, L1[, yv]); s2 <- stats::var(drop(L1[, yv] - des$X %*% ga)); Tm <- diag(s2 / 4, q); U <- matrix(0, J, q)
  ll_unit <- function(L1, W, G) {
    d <- .smc_design(spec, L1, W, g, G$g1, G$g2)
    eta <- drop(d$X %*% ga) + rowSums(d$Z * U[g, , drop = FALSE])
    ll <- stats::dnorm(L1[, yv], eta, sqrt(s2), log = TRUE)
    for (cm in cm1) { mu <- drop(V1e(cm, L1, W) %*% cm$a) + cm$b[g]; x <- L1[, cm$var]
      ll <- ll + if (cm$bin) stats::pnorm(ifelse(x == 1, mu, -mu), log.p = TRUE) else stats::dnorm(x, mu, sqrt(cm$s2), log = TRUE) }
    out <- rowsum(ll, g, reorder = TRUE)[, 1]
    for (cm in cm2) { mu <- drop(cbind(1, W[, cm$pred, drop = FALSE]) %*% cm$a); x <- W[, cm$var]
      out <- out + if (cm$bin) stats::pnorm(ifelse(x == 1, mu, -mu), log.p = TRUE) else stats::dnorm(x, mu, sqrt(cm$s2), log = TRUE) }
    out
  }
  V1e <- function(cm, L1, W) cbind(1, L1[, cm$pred1, drop = FALSE], W[g, cm$pred2, drop = FALSE])
  # initialize covariate models by least squares
  for (k in seq_along(cm1)) { V <- V1(cm1[[k]]); cm1[[k]]$a <- qr.solve(V, L1[, cm1[[k]]$var]) * (if (cm1[[k]]$bin) 0 else 1); cm1[[k]]$s2 <- if (cm1[[k]]$bin) 1 else stats::var(L1[, cm1[[k]]$var]) }
  for (k in seq_along(cm2)) { V <- V2(cm2[[k]]); cm2[[k]]$a <- qr.solve(V, W[, cm2[[k]]$var]) * (if (cm2[[k]]$bin) 0 else 1); cm2[[k]]$s2 <- if (cm2[[k]]$bin) 1 else stats::var(W[, cm2[[k]]$var]) }
  # a normal draw from the quadratic through the log density at cur - h, cur, cur + h
  # (exact when the full conditional is normal); with mh = TRUE (a probit covariate
  # model uses the variable as a predictor, so the conditional isn't exactly normal)
  # the draw is a proposal, accepted or rejected by Metropolis-Hastings
  quad <- function(cur, h, ev) { Lm <- ev(cur - h); L0 <- ev(cur); Lp <- ev(cur + h)
    a <- (Lp + Lm - 2 * L0) / (2 * h^2); b <- (Lp - Lm) / (2 * h); ok <- is.finite(a) & a < 0
    list(m = ifelse(ok, cur - b / (2 * a), cur), sd = ifelse(ok, 1 / sqrt(pmax(-2 * a, 1e-300)), h), L0 = L0, ok = ok) }
  draw_cont <- function(cur, h, ev, mh) {
    f <- quad(cur, h, ev); prop <- ifelse(f$ok, f$m + stats::rnorm(length(cur)) * f$sd, cur)
    if (!mh) return(prop)
    fb <- quad(prop, h, ev)
    lr <- fb$L0 - f$L0 + stats::dnorm(cur, fb$m, fb$sd, log = TRUE) - stats::dnorm(prop, f$m, f$sd, log = TRUE)
    acc <- f$ok & fb$ok & is.finite(lr) & log(stats::runif(length(cur))) < lr
    ifelse(acc, prop, cur) }
  mh1 <- function(v) any(vapply(cm1, function(cm) cm$bin && v %in% cm$pred1, TRUE))
  mh2 <- function(v) any(vapply(cm1, function(cm) cm$bin, TRUE)) || any(vapply(cm2, function(cm) cm$bin && v %in% cm$pred, TRUE))
  res <- list(); tr <- matrix(NA_real_, n_iter, p)
  rec <- if (record) matrix(NA_real_, n_iter, p + 1 + q * (q + 1) / 2) else NULL
  if (!is.null(pr)) {
    tp <- .tau_prior(pr, q, des$Z, L1[, yv], "normal"); aT <- if (tp$type == "huangwand") tp$A^2
    S2 <- if (!is.null(ps$S2) && length(ps$S2)) ps$S2 else diag(stats::var(L1[, yv], na.rm = TRUE) / 4, q)
    s2 <- stats::var(L1[, yv]) * stats::runif(1, 0.3, 1); Tm <- diag(stats::runif(q, 0.2, 2), q) * diag(S2)
  }
  Sg <- Matrix::sparseMatrix(seq_len(N), g, x = 1, dims = c(N, J))
  for (it in seq_len(n_iter)) {
    G <- gm()
    # 1. missing level-1 predictors (one record per unit at a time, all units at once)
    for (v in inc1) {
      mi <- which(M1[, v]); rk <- stats::ave(mi, g[mi], FUN = seq_along)
      h <- stats::sd(L1[, v]); if (!is.finite(h) || h <= 0) h <- 1
      for (r in seq_len(max(rk))) {
        rows <- mi[rk == r]; un <- g[rows]; cur <- L1[rows, v]
        ev <- function(val) { L <- L1; L[rows, v] <- val; ll_unit(L, W, G)[un] }
        if (v %in% bin1) { l0 <- ev(0); l1v <- ev(1); L1[rows, v] <- stats::rbinom(length(rows), 1, stats::plogis(l1v - l0)) }
        else L1[rows, v] <- draw_cont(cur, h, ev, mh1(v))
      }
    }
    # 2. missing level-2 predictors (all units at once)
    for (v in inc2) {
      un <- which(M2[, v]); cur <- W[un, v]; h <- stats::sd(W[, v]); if (!is.finite(h) || h <= 0) h <- 1
      ev <- function(val) { Wn <- W; Wn[un, v] <- val; ll_unit(L1, Wn, G)[un] }
      W[un, v] <- if (v %in% bin2) stats::rbinom(length(un), 1, stats::plogis(ev(1) - ev(0))) else draw_cont(cur, h, ev, mh2(v))
    }
    # 3. analysis model: (gamma, u) jointly, then sigma^2 and T
    G <- gm(); des <- .smc_design(spec, L1, W, g, G$g1, G$g2)
    eta_u <- rowSums(des$Z * U[g, , drop = FALSE])
    my <- M1[, yv]; if (any(my)) L1[my, yv] <- drop(des$X[my, , drop = FALSE] %*% ga) + eta_u[my] + stats::rnorm(sum(my), 0, sqrt(s2))
    C <- cbind(Matrix::Matrix(des$X, sparse = TRUE), do.call(cbind, lapply(seq_len(q), function(a) Sg * des$Z[, a])))
    Pm <- Matrix::bdiag(Matrix::Diagonal(p, if (is.null(pr)) 1e-8 else 1 / pr$gamma_sd^2), kronecker(Matrix::Matrix(solve(Tm)), Matrix::Diagonal(J)))
    Q <- Matrix::forceSymmetric(Matrix::crossprod(C) / s2 + Pm); Lc <- Matrix::Cholesky(Q, LDL = FALSE, perm = TRUE)
    mu <- Matrix::solve(Lc, Matrix::crossprod(C, L1[, yv]) / s2, system = "A")
    th <- as.numeric(mu) + as.numeric(Matrix::solve(Lc, Matrix::solve(Lc, stats::rnorm(p + q * J), system = "Lt"), system = "Pt"))
    ga <- th[seq_len(p)]; U <- matrix(th[-seq_len(p)], J, q)
    e <- L1[, yv] - as.numeric(C %*% th)
    if (is.null(pr)) {
      s2 <- 1 / stats::rgamma(1, (N - 1) / 2, sum(e^2) / 2)
      Tm <- if (q == 1) matrix(1 / stats::rgamma(1, (J - 1) / 2, sum(U^2) / 2)) else .riwish(J + q + 1, diag(1e-3 * pmax(diag(Tm), 1e-8), q) + crossprod(U))
    } else {
      ss <- sum(e^2)
      s2 <- if (identical(pr$sigma, "uniform")) 1 / stats::rgamma(1, (N - 1) / 2, ss / 2)
            else if (identical(pr$sigma, "uniform_var")) 1 / stats::rgamma(1, (N - 2) / 2, ss / 2) else 1 / stats::rgamma(1, pr$sigma[1] + N / 2, pr$sigma[2] + ss / 2)
      Tm <- switch(tp$type, uniform = matrix(1 / stats::rgamma(1, (J - 1) / 2, sum(U^2) / 2)), uniform_var = matrix(1 / stats::rgamma(1, (J - 2) / 2, sum(U^2) / 2)),
                   huangwand = .riwish(tp$nu + q - 1 + J, 2 * tp$nu * diag(1 / aT, q) + crossprod(U)), .riwish(q + 1 + J, S2 + crossprod(U)))
      if (tp$type == "huangwand") aT <- 1 / stats::rgamma(q, (tp$nu + q) / 2, tp$nu * diag(chol2inv(chol(Tm))) + 1 / tp$A^2)
    }
    tr[it, ] <- ga
    if (record) rec[it, ] <- c(ga, s2, Tm[lower.tri(Tm, TRUE)])
    # 4. covariate models
    for (k in seq_along(cm1)) {
      cm <- cm1[[k]]; V <- V1(cm); x <- L1[, cm$var]
      if (cm$bin) x <- .rtnorm_sign(drop(V %*% cm$a) + cm$b[g], x)
      VtV <- crossprod(V); a <- solve(VtV, crossprod(V, x - cm$b[g])); cm$a <- drop(a + t(chol(solve(VtV) * cm$s2)) %*% stats::rnorm(ncol(V)))
      r <- x - drop(V %*% cm$a); prec <- nj / cm$s2 + 1 / cm$psi; mb <- (rowsum(r, g, reorder = TRUE)[, 1] / cm$s2) / prec
      cm$b <- mb + stats::rnorm(J) / sqrt(prec)
      if (!cm$bin) cm$s2 <- 1 / stats::rgamma(1, (N - 1) / 2, sum((r - cm$b[g])^2) / 2)
      cm$psi <- 1 / stats::rgamma(1, (J - 1) / 2, sum(cm$b^2) / 2); cm1[[k]] <- cm
    }
    for (k in seq_along(cm2)) {
      cm <- cm2[[k]]; V <- V2(cm); x <- W[, cm$var]
      if (cm$bin) x <- .rtnorm_sign(drop(V %*% cm$a), x)
      VtV <- crossprod(V); a <- solve(VtV, crossprod(V, x)); cm$a <- drop(a + t(chol(solve(VtV) * cm$s2)) %*% stats::rnorm(ncol(V)))
      if (!cm$bin) cm$s2 <- 1 / stats::rgamma(1, (J - ncol(V)) / 2, sum((x - V %*% cm$a)^2) / 2); cm2[[k]] <- cm
    }
    if (it %in% keep_at) {
      d <- D; d$l1[, c(yv, v1)] <- L1[, c(yv, v1)]; d$l2[, v2] <- W; d$missing <- "imputed"; res[[length(res) + 1]] <- d
    }
  }
  colnames(tr) <- .structure(spec)$label
  list(data = res, trace = tr, info = c(colSums(M1), colSums(M2)), draws = rec, zlab = colnames(des$Z), p = p, q = q, N = N, J = J)
}

# bayesian(spec, missing = "model") (Nov 22): the analysis model's posterior with the missing outcomes and
# predictors drawn inside the sampler, from the same factored model as impute_smc() (the analysis model times a
# model for each incomplete predictor), with bayesian()'s priors on the analysis model. One fit, no imputed data
# sets to combine. The priors' scales come from the complete-case ML fit.
.run_bayes_missing <- function(spec) {
  st <- spec$settings$bayes; pr <- st$priors; t0 <- Sys.time()
  d <- .bayes_design(spec); ps <- .prior_scale(spec, d, pr)
  if (!anyNA(spec$data$l1[, c(spec$outcome, spec$l1$var, st$aux[st$aux %in% spec$data$l1vars]), drop = FALSE]) &&
      !anyNA(spec$data$l2[, unique(c(unlist(lapply(spec$l2, `[[`, "preds")), st$aux[st$aux %in% spec$data$l2vars])), drop = FALSE])) {
    message("no missing values in the model's variables: fitting as usual")
    spec$settings$bayes$missing <- "drop"; return(.run_bayes(spec))
  }
  draws <- vector("list", st$chains); core <- NULL
  for (ch in seq_len(st$chains)) {
    core <- .smc_core(spec, st$aux, st$warmup + st$iter, st$seed + ch, pr = pr, ps = ps, record = TRUE)
    draws[[ch]] <- core$draws[st$warmup + seq(st$thin, st$iter, by = st$thin), , drop = FALSE]
  }
  p <- core$p; lab <- colnames(d$X); zl <- core$zlab
  ij <- which(lower.tri(diag(length(zl)), TRUE), arr.ind = TRUE)
  nm <- c(lab, "sigma2", paste0("tau2[", zl[ij[, 1]], ",", zl[ij[, 2]], "]"))
  draws <- lapply(draws, function(x) { colnames(x) <- nm; x })
  all <- do.call(rbind, draws)
  summ <- data.frame(parameter = nm, mean = colMeans(all), sd = apply(all, 2, stats::sd),
                     lower = apply(all, 2, stats::quantile, 0.025), median = apply(all, 2, stats::median), upper = apply(all, 2, stats::quantile, 0.975),
                     rhat = vapply(seq_along(nm), function(k) .rhat(lapply(draws, function(x) x[, k])), 1),
                     ess = vapply(seq_along(nm), function(k) .ess(lapply(draws, function(x) x[, k])), 1),
                     ess_tail = vapply(seq_along(nm), function(k) .ess_tail(lapply(draws, function(x) x[, k])), 1), row.names = NULL)
  fx <- summ[seq_len(p), ]; st_ <- d$b$st; G <- .greek(); nm1 <- function(z) ifelse(z == "INTRCPT", "INTRCPT1", z)
  fx$label <- paste0(nm1(st_$l1), " / ", ifelse(st_$l2 == "INTRCPT", "INTRCPT2", st_$l2), ", ", G$g, st_$label)
  fx$p_sign <- vapply(seq_len(p), function(k) { v <- all[, k]; min(mean(v > 0), mean(v < 0)) }, 1)
  q <- length(zl); Tm <- matrix(0, q, q, dimnames = list(zl, zl)); Tm[ij] <- summ$mean[p + 1 + seq_len(nrow(ij))]; Tm[ij[, 2:1, drop = FALSE]] <- Tm[ij]
  fit <- list(spec = spec, build = d$b, gamma = stats::setNames(fx$mean, lab), vcov = stats::cov(all[, seq_len(p), drop = FALSE]),
              sigma2 = summ$mean[p + 1], tau2 = Tm, tau3 = matrix(0, 0, 0), method = "Bayes", engine = "gibbs", family = "normal",
              n = core$N, J = core$J, K = NA, summary = summ, fixed = fx, draws = draws, priors = pr, prior_scale = ps[c("S2", "S3")], ml = ps$fit,
              settings = st, seconds = as.numeric(Sys.time() - t0, units = "secs"), u_draws = NULL, u_every = NA,
              missing = list(values = core$info[core$info > 0], aux = st$aux, complete_case_n = length(d$y)))
  fit$df <- tryCatch(ps$fit$df, error = function(e) rep(NA, p))
  class(fit) <- "hlm_bayes_fit"
  fit
}
