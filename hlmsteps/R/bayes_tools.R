# Tools for Bayesian fits: posterior summaries of each unit's random effects, model
# comparison by WAIC and Pareto-smoothed importance-sampling leave-one-out
# cross-validation (PSIS-LOO; Vehtari, Gelman & Gabry, 2017), posterior predictive
# checks and trace/density plots. They use the kept draws of the parameters and of
# the random effects (a thinned set; see bayesian(keep_u = )).

# paired draws: for each kept random-effects draw, the parameter draw of the same
# iteration
.bayes_pairs <- function(fit) {
  out <- list()
  for (ch in seq_along(fit$draws)) {
    U <- fit$u_draws[[ch]]; if (is.null(U) || !nrow(U)) next
    rows <- seq_len(nrow(U)) * fit$u_every
    out[[ch]] <- list(par = fit$draws[[ch]][rows, , drop = FALSE], u = U)
  }
  list(par = do.call(rbind, lapply(out, `[[`, "par")), u = do.call(rbind, lapply(out, `[[`, "u")))
}

# linear predictor for each paired draw (S x N)
.bayes_eta <- function(fit, pp) {
  d <- fit$design; p <- ncol(d$X); q2 <- ncol(d$Z2); q3 <- ncol(d$Z3); J <- d$J; K <- d$K
  E <- pp$par[, seq_len(p), drop = FALSE] %*% t(d$X)
  if (!is.null(d$Zall)) E <- E + t(as.matrix(d$Zall %*% t(pp$u)))   # HCM3 and HLMHCM: every classification
  if (q2) for (a in seq_len(q2)) E <- E + sweep(pp$u[, (a - 1) * J + d$g2, drop = FALSE], 2, d$Z2[, a], `*`)
  if (q3) for (a in seq_len(q3)) E <- E + sweep(pp$u[, q2 * J + (a - 1) * K + d$g3, drop = FALSE], 2, d$Z3[, a], `*`)
  if (!is.null(fit$offset)) E <- sweep(E, 2, fit$offset, `+`)
  E
}

.bayes_s2 <- function(fit, pp) if (fit$family == "normal") pp$par[, "sigma2"] else NULL

# pointwise log-likelihood matrix: conditional (each level-1 case, given the random
# effects) or marginal (each level-2 unit, random effects integrated out; linear
# two-level models)
.bayes_loglik <- function(fit, type = c("conditional", "marginal"), max_draws = 1000) {
  type <- match.arg(type); d <- fit$design; y <- d$y
  if (!is.null(fit$missing)) stop("WAIC and PSIS-LOO aren't available for fits with the missing data drawn in the sampler, as yet")
  if (!is.null(fit$hmlm)) return(.bayes_loglik_hmlm(fit, max_draws))   # unit-level only: the level-1 residuals are correlated
  if (type == "conditional") {
    pp <- .bayes_pairs(fit); if (is.null(pp$u)) stop("no random-effect draws were kept (bayesian(keep_u = ))")
    E <- .bayes_eta(fit, pp)
    LL <- switch(fit$family,
      normal = { s <- sqrt(.bayes_s2(fit, pp)); stats::dnorm(matrix(y, nrow(E), length(y), byrow = TRUE), E, s, log = TRUE) },
      bernoulli = { yy <- matrix(y, nrow(E), length(y), byrow = TRUE); yy * stats::plogis(E, log.p = TRUE) + (1 - yy) * stats::plogis(-E, log.p = TRUE) },
      binomial = { nt <- fit$trials; t(apply(E, 1, function(e) stats::dbinom(y, nt, stats::plogis(e), log = TRUE))) },
      poisson = t(apply(E, 1, function(e) stats::dpois(y, exp(e), log = TRUE))))
    return(LL)
  }
  if (!is.null(fit$lambda)) stop("the marginal (unit-level) log-likelihood isn't implemented for t-distributed random effects; use type = \"conditional\"")
  if (isTRUE(fit$crossed)) stop("the marginal (unit-level) log-likelihood isn't defined for cross-classified models: with crossed random effects the likelihood doesn't split into independent units; use type = \"conditional\"")
  if (fit$family != "normal" || ncol(d$Z3) > 0) {
    if (!.use_rust()) stop("the marginal (unit-level) log-likelihood of three-level and non-normal models needs the package's compiled core")
    return(.bayes_marginal_rs(fit, max_draws = if (ncol(d$Z3) > 0 && fit$family != "normal") min(max_draws, 400) else max_draws))
  }
  all <- do.call(rbind, fit$draws); S <- nrow(all); sel <- unique(round(seq(1, S, length.out = min(S, max_draws))))
  p <- ncol(d$X); q <- ncol(d$Z2); idx <- split(seq_along(y), d$g2)
  pre <- lapply(idx, function(i) { Z <- d$Z2[i, , drop = FALSE]; X <- d$X[i, , drop = FALSE]
    list(n = length(i), ZZ = crossprod(Z), ZX = crossprod(Z, X), XX = crossprod(X), Zy = crossprod(Z, y[i]), Xy = crossprod(X, y[i]), yy = sum(y[i]^2)) })
  tcols <- grep("^tau2\\[", colnames(all))
  t(vapply(sel, function(s) {
    g <- all[s, seq_len(p)]; s2 <- all[s, "sigma2"]; Tm <- matrix(0, q, q); Tm[lower.tri(Tm, TRUE)] <- all[s, tcols]; Tm[upper.tri(Tm)] <- t(Tm)[upper.tri(Tm)]
    Ti <- solve(Tm)
    vapply(pre, function(u) {
      M <- u$ZZ + s2 * Ti; Zr <- u$Zy - u$ZX %*% g; rr <- u$yy - 2 * sum(g * u$Xy) + drop(t(g) %*% u$XX %*% g)
      qf <- (rr - drop(t(Zr) %*% solve(M, Zr))) / s2
      ld <- u$n * log(s2) + as.numeric(determinant(M)$modulus) - as.numeric(determinant(s2 * Ti)$modulus)
      -0.5 * (u$n * log(2 * pi) + ld + qf) }, 1)
  }, numeric(length(pre))))
}

# Marginal (unit-level) log-likelihood with the Rust quadrature kernels (src/rust/src/agq_v2.rs):
# for each draw of (gamma, sigma^2, T), each highest-level unit's likelihood with all its random
# effects integrated out (level-2 units in two-level models, level-3 units in three-level ones),
# by adaptive Gauss-Hermite quadrature: 20, 8, 5, 3 points per dimension for q = 1-4 (two
# levels), and HLM3's rule as in run_model() (three levels). For linear models the integrand is
# Gaussian, so a single mode-centred node (two levels) or three (three levels) are exact. Returns a draws x units matrix.
.bayes_marginal_rs <- function(fit, max_draws = 1000) {
  d <- fit$design; y <- as.numeric(d$y); N <- length(y); p <- ncol(d$X); q2 <- ncol(d$Z2); q3 <- ncol(d$Z3)
  fam <- fit$family; normal <- fam == "normal"
  all <- do.call(rbind, fit$draws); S <- nrow(all); sel <- unique(round(seq(1, S, length.out = min(S, max_draws))))
  nt <- if (fam == "binomial") as.numeric(rep_len(fit$trials, N)) else rep(1, N)
  off <- if (is.null(fit$offset)) rep(0, N) else rep_len(fit$offset, N)
  famc <- if (normal) 3L else match(fam, c("bernoulli", "binomial", "poisson")) - 1L
  llc0 <- switch(fam, normal = 0, bernoulli = rep(0, N), binomial = lchoose(nt, y), poisson = -lgamma(y + 1))
  tmat <- function(row, pre, q) { cols <- grep(pre, colnames(all), fixed = TRUE); Tm <- matrix(0, q, q); Tm[lower.tri(Tm, TRUE)] <- all[row, cols]
    Tm[upper.tri(Tm)] <- t(Tm)[upper.tri(Tm)]; Tm }
  grid <- function(n, q) { g <- if (n == 1) list(x = 0, w = sqrt(pi)) else .gh(n)
    list(x = as.matrix(expand.grid(rep(list(g$x), q))), w = apply(as.matrix(expand.grid(rep(list(g$w), q))), 1, prod)) }
  # per draw: the case-level inputs of the kernel (normal: y/s2, 1/s2 and the constant)
  cases <- function(s, ix) {
    if (!normal) return(list(y = y[ix], nt = nt[ix], llc = llc0[ix]))
    s2 <- all[s, "sigma2"]; list(y = y[ix] / s2, nt = rep(1 / s2, length(ix)), llc = -y[ix]^2 / (2 * s2) - 0.5 * log(2 * pi * s2))
  }
  if (q3 == 0) {
    idx <- split(seq_len(N), d$g2); u <- .units0(idx); ix <- seq_len(N)
    gr <- grid(if (normal) 1 else c(20, 8, 5, 3, 3, 3)[min(q2, 6)], q2)
    out <- vapply(sel, function(s) {
      Tm <- tmat(s, "tau2[", q2); Ti <- solve(Tm); ldT <- as.numeric(determinant(Tm)$modulus)
      cs <- cases(s, ix); eta0 <- drop(d$X %*% all[s, seq_len(p)]) + off
      .Call("wrap__rs_agq2", eta0, cs$y, cs$nt, cs$llc, as.numeric(d$Z2), as.integer(q2), u$ord, u$ptr, as.numeric(Ti), ldT,
            as.numeric(gr$x), as.numeric(gr$w), famc, FALSE, .cores(), PACKAGE = "hlmsteps")
    }, numeric(length(idx)))
    return(t(out))
  }
  # three levels: sort by level-3 unit, then level-2 unit (as .run_agq3)
  o <- order(d$g3, d$g2); g2s <- match(d$g2[o], unique(d$g2[o])); g3s <- match(d$g3[o], unique(d$g3[o]))
  kid <- as.integer(c(0L, .grp(g2s)$ends)); sch <- as.integer(c(0L, .grp(g3s[!duplicated(g2s)])$ends))
  # the three-level kernel re-centres at the nodes' weighted mean and covariance, which needs
  # more than one node; three are exact for a Gaussian integrand
  n3 <- if (normal) 3 else c(20, 10, 6)[min(q3, 3)]
  gh3 <- grid(n3, q3); gh2 <- grid(if (normal) 3 else c(30, 8, 5)[min(q2, 3)], q2)
  Xo <- d$X[o, , drop = FALSE]; Z2o <- as.numeric(d$Z2[o, , drop = FALSE]); Z3o <- as.numeric(d$Z3[o, , drop = FALSE])
  out <- vapply(sel, function(s) {
    T2 <- tmat(s, "tau2[", q2); T3 <- tmat(s, "tau3[", q3)
    cs <- cases(s, o); eta0 <- drop(Xo %*% all[s, seq_len(p)]) + off[o]
    .Call("wrap__rs_agq3", eta0, cs$y, cs$nt, cs$llc, Z2o, Z3o, as.integer(q2), as.integer(q3), kid, sch,
          as.numeric(solve(T2)), as.numeric(determinant(T2)$modulus), as.numeric(solve(T3)), as.numeric(determinant(T3)$modulus),
          as.numeric(gh2$x), as.numeric(gh2$w), as.numeric(gh3$x), as.numeric(gh3$w), famc, .cores(), PACKAGE = "hlmsteps")
  }, numeric(max(g3s)))
  t(out)
}

.lse <- function(x) { m <- max(x); m + log(sum(exp(x - m))) }

#' WAIC for a Bayesian fit
#'
#' The widely applicable information criterion (Watanabe, 2010), computed from the
#' kept draws.
#' @param fit a fit from [bayesian()].
#' @param type "conditional" (each level-1 case given the random effects: compares
#'   models for the same units) or "marginal" (each highest-level unit, a level-2
#'   unit in two-level models and a level-3 unit in three-level ones, with all its
#'   random effects integrated out: the better choice for comparing random-effects
#'   structures). Marginal values for three-level and non-normal models come from
#'   adaptive Gauss-Hermite quadrature at each draw (exact for linear models) and
#'   need the compiled core. HMLM fits ([level1_covariance()]) always use
#'   "marginal" values, in closed form (each person's, or each level-3 unit's,
#'   observed outcomes), so WAIC and PSIS-LOO can compare level-1 covariance
#'   structures. Cross-classified fits have conditional values only.
#' @return a list with elpd_waic, p_waic, waic (= -2 elpd_waic) and their SEs, and
#'   the pointwise values.
#' @export
waic <- function(fit, type = c("conditional", "marginal")) {
  stopifnot(inherits(fit, "hlm_bayes_fit")); type <- match.arg(type)
  if (!is.null(fit$hmlm)) type <- "marginal"   # HMLM fits: each person (or level-3 unit), random effects integrated out
  LL <- .bayes_loglik(fit, type)
  lppd <- apply(LL, 2, .lse) - log(nrow(LL)); pw <- apply(LL, 2, stats::var); e <- lppd - pw; n <- length(e)
  structure(list(type = type, elpd_waic = sum(e), p_waic = sum(pw), waic = -2 * sum(e), se_elpd = sqrt(n * stats::var(e)),
                 pointwise = e, n = n, draws = nrow(LL)), class = "hlm_ic")
}

# generalized Pareto fit by the method of Zhang & Stephens (2009), with the
# regularization of k described in Vehtari, Simpson, Gelman, Yao & Gabry (2024,
# JMLR 25(72), Appendix G); tail size min(0.2 S, 3 sqrt(S)) as in that paper
.gpdfit <- function(x) {
  x <- sort(x); N <- length(x); prior <- 3; M <- 30 + floor(sqrt(N)); jj <- seq_len(M)
  xstar <- x[floor(N / 4 + 0.5)]
  theta <- 1 / x[N] + (1 - sqrt(M / (jj - 0.5))) / prior / xstar
  lx <- vapply(theta, function(t) { a <- -t; k <- mean(log1p(a * x)); log(a / k) - k - 1 }, 1)
  lt <- N * lx; w <- exp(lt - .lse(lt)); th <- sum(theta * w)
  k <- mean(log1p(-th * x)); sigma <- -k / th
  k <- (k * N + 0.5 * 10) / (N + 10)
  list(k = k, sigma = sigma)
}

.psis <- function(lw) {
  S <- length(lw); lw <- lw - max(lw); M <- ceiling(min(0.2 * S, 3 * sqrt(S)))
  o <- order(lw); tail <- o[(S - M + 1):S]; cut <- lw[o[S - M]]
  x <- exp(lw[tail]) - exp(cut); k <- Inf
  if (M >= 5 && all(is.finite(x)) && stats::var(x) > 0) {
    f <- .gpdfit(x); k <- f$k
    if (is.finite(k)) {
      pq <- (seq_len(M) - 0.5) / M
      qv <- if (abs(k) < 1e-10) -f$sigma * log1p(-pq) else f$sigma * expm1(-k * log1p(-pq)) / k
      lw[tail] <- log(qv + exp(cut))
    }
  }
  lw[lw > 0] <- 0
  list(lw = lw, k = k)
}

#' Leave-one-out cross-validation by Pareto-smoothed importance sampling
#'
#' PSIS-LOO (Vehtari, Gelman & Gabry, 2017) from the kept draws: the expected log
#' predictive density for each case (or each level-2 unit) left out, without
#' refitting. Pareto k values above min(1 - 1/log10(S), 0.7), with S the number of
#' draws (0.7 once S > 2000), flag cases whose estimate is unreliable (Vehtari,
#' Simpson, Gelman, Yao & Gabry, 2024).
#' @inheritParams waic
#' @return a list with elpd_loo, p_loo, looic and their SEs, the pointwise values
#'   and the Pareto k diagnostics.
#' @export
psis_loo <- function(fit, type = c("conditional", "marginal")) {
  stopifnot(inherits(fit, "hlm_bayes_fit")); type <- match.arg(type)
  if (!is.null(fit$hmlm)) type <- "marginal"   # HMLM fits: each person (or level-3 unit), random effects integrated out
  LL <- .bayes_loglik(fit, type); S <- nrow(LL)
  r <- lapply(seq_len(ncol(LL)), function(i) { ps <- .psis(-LL[, i]); c(.lse(ps$lw + LL[, i]) - .lse(ps$lw), ps$k) })
  r <- do.call(rbind, r); e <- r[, 1]; k <- r[, 2]; n <- length(e)
  lppd <- sum(apply(LL, 2, .lse) - log(S))
  structure(list(type = type, elpd_loo = sum(e), p_loo = lppd - sum(e), looic = -2 * sum(e), se_elpd = sqrt(n * stats::var(e)),
                 pointwise = e, pareto_k = k, k_threshold = min(1 - 1 / log10(S), 0.7), n = n, draws = S), class = "hlm_ic")
}

#' @export
print.hlm_ic <- function(x, ...) {
  what <- if (!is.null(x$elpd_waic)) "WAIC" else "PSIS-LOO"
  cat(sprintf("%s (%s, %d %s, %d draws)\n", what, x$type, x$n, if (x$type == "marginal") "highest-level units" else "cases", x$draws))
  if (what == "WAIC") cat(sprintf("  elpd_waic %12.2f  (SE %.2f)\n  p_waic    %12.2f\n  waic      %12.2f\n", x$elpd_waic, x$se_elpd, x$p_waic, x$waic))
  else {
    cat(sprintf("  elpd_loo  %12.2f  (SE %.2f)\n  p_loo     %12.2f\n  looic     %12.2f\n", x$elpd_loo, x$se_elpd, x$p_loo, x$looic))
    kk <- x$pareto_k; kt <- if (is.null(x$k_threshold)) 0.7 else x$k_threshold
    cat(sprintf("  Pareto k: %d at or below %.2f (reliable), %d above it\n", sum(kk <= kt), kt, sum(kk > kt)))
  }
  invisible(x)
}

#' Compare Bayesian fits by expected predictive accuracy
#'
#' @param ... two or more results of [waic()] or [psis_loo()] (same type, same data),
#'   named or not.
#' @return a data frame: elpd of each model and its difference from the best, with
#'   the standard error of the difference (from the pointwise values).
#' @export
compare_bayes <- function(...) {
  ics <- list(...); nm <- names(ics); if (is.null(nm) || any(nm == "")) nm <- paste0("model", seq_along(ics))
  el <- vapply(ics, function(z) if (!is.null(z$elpd_waic)) z$elpd_waic else z$elpd_loo, 1)
  best <- which.max(el); pb <- ics[[best]]$pointwise
  out <- data.frame(model = nm, elpd = el, elpd_diff = el - el[best],
                    se_diff = vapply(ics, function(z) { if (length(z$pointwise) != length(pb)) return(NA_real_); dd <- z$pointwise - pb; sqrt(length(dd) * stats::var(dd)) }, 1),
                    row.names = NULL)
  out[order(-out$elpd), ]
}

#' Posterior summaries of each unit's random effects
#'
#' The Bayesian counterpart of HLM's residual files: for each level-2 (or level-3)
#' unit, the posterior mean, standard deviation and 95\% interval of each random
#' effect, from the kept draws (they reflect the uncertainty in all the
#' parameters, not only in the unit's own effects).
#' @param object a fit from [bayesian()].
#' @param level 2 or 3; for HCM3 fits "row", "col" or "clus", for HLMHCM fits "level2", "row" or "col".
#' @param ... unused.
#' @export
residuals.hlm_bayes_fit <- function(object, level = 2, ...) {
  if (!is.null(object$missing)) stop("residuals() isn't available for fits with the missing data drawn in the sampler, as yet")
  if (!is.null(object$xc)) return(.bayes_xc_resid(object, level))
  d <- object$design; b <- object$build; q2 <- ncol(d$Z2); q3 <- ncol(d$Z3)
  U <- do.call(rbind, object$u_draws); if (is.null(U)) stop("no random-effect draws were kept")
  cr <- isTRUE(object$crossed); idn <- if (cr) c("ROWID", "COLID") else c("L2ID", "L3ID")
  if (level == 2) { q <- q2; n <- d$J; off <- 0; lab <- colnames(d$Z2) }
  else { q <- q3; n <- d$K; off <- q2 * d$J; lab <- colnames(d$Z3) }
  if (q) { ids <- data.frame(.bayes_unit_ids(object, level)); names(ids) <- idn[level - 1] }
  if (!q) stop("no random effects at level ", level)
  for (a in seq_len(q)) {
    M <- U[, off + (a - 1) * n + seq_len(n), drop = FALSE]; nm <- toupper(gsub("[^A-Za-z0-9]", "", lab[a]))
    wt <- b$weights; if (!is.null(wt)) M <- sweep(M, 2, sqrt(if (level == 2) wt$w2 else wt$w3), "/")   # sampled on the weighted scale, sqrt(w) u
    ids[[paste0("EB", nm)]] <- colMeans(M); ids[[paste0("SD", nm)]] <- apply(M, 2, stats::sd)
    ids[[paste0("LO", nm)]] <- apply(M, 2, stats::quantile, 0.025); ids[[paste0("HI", nm)]] <- apply(M, 2, stats::quantile, 0.975)
  }
  ids
}

#' Draws from the posterior predictive distribution
#'
#' @param fit a fit from [bayesian()].
#' @param ndraws number of replicated data sets (at most the number of kept
#'   random-effect draws).
#' @param type "conditional" (new level-1 outcomes for the same units, given their
#'   random effects) or "new_units" (random effects drawn afresh from tau, as for
#'   new units of the same kind: at every level, or every classification of a crossed or
#'   multiple-membership model; in HMLM fits new persons' effects with their level-1 errors).
#'   Linear models with sampling weights are replicated on the data's own scale.
#' @param seed seed for the random numbers (NULL: the current state).
#' @return a matrix, one replicated outcome vector per row.
#' @details (Dec 5, 2026) The outcomes are drawn record by record from uniform or
#'   normal random numbers, so that the app's built-in engine replicates them: a
#'   Bernoulli outcome is 1 when a uniform number is below the probability, a binomial
#'   one counts such trials, and a Poisson count is found by inversion (normal
#'   approximation above a mean of 500). HMLM fits draw each person's level-1 errors
#'   from the level-1 covariance structure (unrestricted, heterogeneous, AR(1), ...).
#' @export
posterior_predict <- function(fit, ndraws = 200, type = c("conditional", "new_units"), seed = NULL) {
  type <- match.arg(type)
  if (!is.null(fit$missing)) stop("posterior_predict() isn't available for fits with the missing data drawn in the sampler, as yet")
  if (!is.numeric(ndraws) || length(ndraws) != 1 || ndraws < 2 || ndraws != round(ndraws)) stop("ndraws must be a whole number, at least 2")
  if (!is.null(seed)) set.seed(seed)
  pp <- .bayes_pairs(fit); if (is.null(pp$par) || !nrow(pp$par)) stop("no random-effect draws were kept")
  S <- nrow(pp$par); sel <- unique(round(seq(1, S, length.out = min(S, ndraws))))
  pp <- list(par = pp$par[sel, , drop = FALSE], u = pp$u[sel, , drop = FALSE]); d <- fit$design
  if (type == "new_units") {
    q2 <- ncol(d$Z2); q3 <- ncol(d$Z3)
    for (s in seq_along(sel)) {
      drawU <- function(prefix, q, n) { cols <- which(startsWith(colnames(pp$par), prefix)); Tm <- matrix(0, q, q); Tm[lower.tri(Tm, TRUE)] <- pp$par[s, cols]
        Tm[upper.tri(Tm)] <- t(Tm)[upper.tri(Tm)]; R <- chol(Tm + diag(1e-12, q)); U <- matrix(stats::rnorm(n * q), n) %*% R
        if (!is.null(fit$lambda)) { nu <- fit$settings$t_df; U <- U / sqrt(stats::rgamma(n, nu / 2, nu / 2)) }   # t random effects
        as.vector(U) }
      pf <- .tau_prefix(fit)
      pp$u[s, ] <- if (!is.null(fit$xc))   # HCM3, HLMHCM and multiple membership: each classification in turn (Dec 5)
        unlist(lapply(seq_along(fit$xc_facs), function(k) drawU(pf[k], fit$xc_facs[[k]]$q, fit$xc_facs[[k]]$U)))
        else c(if (q2) drawU(pf[1], q2, d$J), if (q3) drawU(pf[2], q3, d$K))
    }
  }
  E <- .bayes_eta(fit, pp)
  if (!is.null(fit$hmlm)) return(.ppc_hmlm(fit, pp$par, E))
  ns <- nrow(E)
  if (!is.null(fit$build$weights) && fit$family == "normal") {   # the weighted model was sampled on the transformed scale (rows x sqrt(w1))
    s1 <- sqrt(fit$build$weights$w1)
    return(sweep(E + matrix(stats::rnorm(length(E)), ns) * sqrt(pp$par[, "sigma2"]), 2, s1, "/"))
  }
  switch(fit$family,
    normal = E + matrix(stats::rnorm(length(E)), ns) * sqrt(pp$par[, "sigma2"]),
    bernoulli = matrix((stats::runif(length(E)) < stats::plogis(E)) * 1, ns),
    binomial = { tr <- rep(fit$trials, each = ns); u <- stats::runif(sum(tr)); hit <- u < rep(as.vector(stats::plogis(E)), tr)
                 matrix(tabulate(rep(seq_along(tr), tr)[hit], nbins = length(tr)), ns) },
    poisson = matrix(.rpois_inv(stats::runif(length(E)), as.vector(exp(E))), ns))
}

# Poisson counts by inversion of uniform numbers u (a normal approximation above a mean of 500)
.rpois_inv <- function(u, lam) {
  k <- numeric(length(u)); big <- lam > 500
  p <- exp(-lam); Fc <- p; act <- !big & u > Fc; it <- 0
  while (any(act) && it < 100000) { it <- it + 1
    k[act] <- k[act] + 1; p[act] <- p[act] * lam[act] / k[act]; Fc[act] <- Fc[act] + p[act]; act <- act & u > Fc }
  k[big] <- pmax(0, round(lam[big] + sqrt(lam[big]) * stats::qnorm(u[big])))
  k
}

# HMLM: each person's level-1 errors from the level-1 covariance of each draw (persons in order,
# records by occasion; one normal number per record, drawn person by person)
.ppc_hmlm <- function(fit, par, E) {
  hm <- fit$hmlm; occ <- hm$occ; g <- fit$design$g2; Tn <- length(hm$occasion_labels); ns <- nrow(E); N <- ncol(E)
  rec <- order(g, occ)                      # records person by person, by occasion
  pat <- vapply(split(occ[rec], g[rec]), paste, "", collapse = ",")
  first <- !duplicated(g[rec]); pid <- cumsum(first)   # each ordered record's person
  ij <- which(lower.tri(diag(Tn), TRUE), arr.ind = TRUE); nm <- colnames(par); tt <- abs(outer(seq_len(Tn), seq_len(Tn), "-"))
  R1 <- function(v) switch(hm$structure,
    unrestricted = { D <- matrix(0, Tn, Tn); D[ij] <- v[startsWith(nm, "delta[")]; D[ij[, 2:1, drop = FALSE]] <- D[ij]; D },
    heterogeneous = diag(v[startsWith(nm, "sigma2[")], Tn),
    homogeneous = diag(v[["sigma2"]], Tn),
    ar1 = v[["sigma2"]] * v[["rho"]]^tt,
    loglinear = diag(exp(drop(hm$C %*% v[startsWith(nm, "alpha[")])), Tn))
  Y <- E
  for (s in seq_len(ns)) {
    z <- stats::rnorm(N); R <- R1(par[s, ]); e <- numeric(N)
    for (pt in unique(pat)) {
      js <- which(pat == pt); o <- as.integer(strsplit(pt, ",")[[1]]); L <- t(chol(R[o, o, drop = FALSE]))
      pos <- matrix(which(pid %in% js), length(o))      # each person's ordered records, one column per person
      e[rec[pos]] <- L %*% matrix(z[pos], length(o))
    }
    Y[s, ] <- E[s, ] + e
  }
  Y
}

# the units whose outcome means the default statistics use
.ppc_groups <- function(fit) {
  b <- fit$build
  if (identical(fit$xc, "mm")) {
    if (b$K) return(list(g = b$cluster, units = paste(toupper(fit$spec$data$id2), "units")))
    w <- b$W; w[is.na(b$unit)] <- -1
    return(list(g = b$unit[cbind(seq_len(nrow(w)), max.col(w, ties.method = "first"))], units = paste(fit$spec$data$label, "units (each record's largest weight)")))
  }
  if (identical(fit$xc, "hcm3")) return(list(g = b$rid, units = "row units"))
  if (identical(fit$xc, "hlmhcm")) return(list(g = b$g2, units = "level-2 units"))
  if (isTRUE(fit$crossed)) return(list(g = fit$design$g2, units = "row units"))
  list(g = fit$design$g2, units = if (!is.null(fit$hmlm)) "persons (level-2 units)" else "level-2 units")
}

#' Posterior predictive checks
#'
#' Compares statistics of the observed outcome with their distribution over data
#' sets replicated from the posterior ([posterior_predict()]). A posterior
#' predictive p-value near 0 or 1 points to an aspect of the data the model
#' doesn't reproduce.
#' @param fit a fit from [bayesian()].
#' @param stats a named list of functions f(y, unit) returning one number; by
#'   default the mean, the SD, the minimum and maximum, the SD of the units' means
#'   and the range of the units' means (for 0/1 outcomes the mean, the SD, the SD
#'   of the units' means and the proportion of units with all outcomes equal). The
#'   units are the level-2 units (rows of a cross-classified model; the second
#'   classification of a multiple-membership model, or else each record's member
#'   unit of largest weight).
#' @param ndraws number of replicated data sets.
#' @param type passed to [posterior_predict()].
#' @param plot draw a histogram of each replicated statistic with the observed value.
#' @param seed seed for the random numbers (NULL: the current state).
#' @export
posterior_check <- function(fit, stats = NULL, ndraws = 200, type = c("conditional", "new_units"), plot = FALSE, seed = 1) {
  type <- match.arg(type); d <- fit$design; y <- d$y; gg <- .ppc_groups(fit); g <- gg$g
  if (!is.null(fit$build$weights) && identical(fit$family, "normal")) y <- y / sqrt(fit$build$weights$w1)   # the data's own scale (the fit's design is weighted)
  binary <- all(y %in% c(0, 1))
  if (is.null(stats)) {
    um <- function(y, g) vapply(split(y, g), mean, 0)
    stats <- if (binary) list(mean = function(y, g) mean(y), sd = function(y, g) stats::sd(y), sd_unit_means = function(y, g) stats::sd(um(y, g)),
                              prop_units_constant = function(y, g) mean(vapply(split(y, g), function(z) all(z == z[1]), TRUE)))
             else list(mean = function(y, g) mean(y), sd = function(y, g) stats::sd(y), min = function(y, g) min(y), max = function(y, g) max(y),
                       sd_unit_means = function(y, g) stats::sd(um(y, g)), range_unit_means = function(y, g) diff(range(um(y, g))))
  }
  Yr <- posterior_predict(fit, ndraws, type, seed = seed)
  rep <- matrix(vapply(seq_len(nrow(Yr)), function(s) vapply(stats, function(f) f(Yr[s, ], g), 0), numeric(length(stats))), ncol = length(stats), byrow = TRUE,
                dimnames = list(NULL, names(stats)))
  obs <- vapply(stats, function(f) f(y, g), 0)
  q7 <- function(v, pr) stats::quantile(v, pr, names = FALSE, type = 7)
  tab <- data.frame(statistic = names(stats), observed = unname(obs), rep_mean = colMeans(rep), rep_lower = apply(rep, 2, q7, 0.025),
                    rep_upper = apply(rep, 2, q7, 0.975), ppp = colMeans(signif(rep, 12) >= rep(signif(obs, 12), each = nrow(rep))), row.names = NULL, stringsAsFactors = FALSE)
  # (ppp compares the statistics to 12 significant digits: a replicated statistic that equals the observed one
  # but for rounding, as the SD of 0/1 data with as many 1s, counts as equal)
  res <- lapply(seq_along(stats), function(k) list(stat = names(stats)[k], observed = unname(obs[k]), replicated = unname(rep[, k]), ppp = tab$ppp[k]))
  if (plot) {
    op <- graphics::par(mfrow = c(1, length(res))); on.exit(graphics::par(op))
    for (r in res) { graphics::hist(r$replicated, main = r$stat, xlab = sprintf("ppp = %.2f", r$ppp), col = "grey85", border = "white",
                                     xlim = range(c(r$replicated, r$observed))); graphics::abline(v = r$observed, lwd = 2) }
  }
  structure(list(table = tab, details = res, replicated = rep, type = type, ndraws = nrow(Yr), seed = seed, units = gg$units), class = "hlm_ppcheck")
}

# the printout, line by line (the built-in engine writes the same lines)
.ppc_lines <- function(x) {
  f <- function(v) ifelse(is.finite(v), formatC(v, format = "g", digits = 5, width = 13), formatC(as.character(v), width = 13))
  t <- x$table; w <- max(nchar(t$statistic), 10)
  c(paste0("Posterior predictive check: ", x$ndraws, " data sets replicated from the posterior (",
           if (x$type == "conditional") "the same units' random effects" else "new units' random effects", if (!is.null(x$seed)) paste0("; seed ", x$seed), ")"),
    paste0("Unit means: over the ", x$units),
    "", paste0(formatC("", width = -w), "     observed    replicated         2.5%        97.5%     ppp"),
    vapply(seq_len(nrow(t)), function(i) paste0(formatC(t$statistic[i], width = -w), f(t$observed[i]), f(t$rep_mean[i]), f(t$rep_lower[i]), f(t$rep_upper[i]),
                                                formatC(t$ppp[i], format = "f", digits = 3, width = 8)), ""),
    "", "ppp: the share of replicated data sets whose statistic is at or above the observed one; near 0 or 1, the model misses that feature of the data.")
}

#' @export
print.hlm_ppcheck <- function(x, ...) {
  cat(.ppc_lines(x), sep = "\n")
  invisible(x)
}

#' Trace and density plots of a Bayesian fit
#' @param x a fit from [bayesian()].
#' @param type "trace" or "density".
#' @param pars parameter names (default: all fixed effects and variance components).
#' @param ... passed to plot().
#' @export
plot.hlm_bayes_fit <- function(x, type = c("trace", "density"), pars = NULL, ...) {
  type <- match.arg(type); nm <- colnames(x$draws[[1]]); if (is.null(pars)) pars <- nm
  pars <- intersect(pars, nm); k <- length(pars); nc <- min(3, k)
  op <- graphics::par(mfrow = c(ceiling(k / nc), nc), mar = c(3, 3, 2, 1)); on.exit(graphics::par(op))
  cols <- grDevices::hcl.colors(length(x$draws), "Dark 3")
  for (p in pars) {
    if (type == "trace") {
      r <- range(vapply(x$draws, function(z) range(z[, p]), c(0, 0)))
      graphics::plot(NA, xlim = c(1, nrow(x$draws[[1]])), ylim = r, main = p, xlab = "", ylab = "", ...)
      for (ch in seq_along(x$draws)) graphics::lines(x$draws[[ch]][, p], col = cols[ch])
    } else {
      v <- unlist(lapply(x$draws, function(z) z[, p])); dd <- stats::density(v)
      graphics::plot(dd, main = p, xlab = "", ylab = "", ...); graphics::abline(v = mean(v), lty = 2)
    }
  }
  invisible(x)
}

#' Prior-sensitivity report for a Bayesian fit
#'
#' Refits the model under each of several priors and shows, parameter by parameter,
#' how the posterior means and 95% intervals change, next to the ML (or REML or
#' PQL) estimates. With few level-2 (or level-3) units the variance components
#' can depend noticeably on the prior, and this report shows by how much.
#' @param spec a model specification (as for [bayesian()]).
#' @param priors NULL (the built-in set: the default prior; flat priors on the
#'   variances, as in Seltzer (1993), when each level has one random effect; the
#'   inverse-Wishart prior scaled by the ML estimates; and the Huang-Wand prior) or a
#'   named list of [bayes_priors()] results.
#' @param ... passed to [bayesian()] (chains, iter, warmup, seed, engine, ...).
#' @return an object of class "hlm_prior_sensitivity": `table` (one row per
#'   parameter and prior: mean, SD, interval, R-hat, ESS), `shift` (for each
#'   parameter, the largest difference between the priors' posterior means divided
#'   by the default prior's posterior SD), the ML estimates and the fits.
#' @export
prior_sensitivity <- function(spec, priors = NULL, ...) {
  if (is.null(priors)) {
    d <- .bayes_design(spec); one <- ncol(d$Z2) <= 1 && ncol(d$Z3) <= 1
    priors <- if (one) list(default = bayes_priors(), uniform_variance = bayes_priors(sigma = "uniform_var", tau = "uniform_var"),
                            inverse_wishart = bayes_priors(tau = "invwishart"), huang_wand = bayes_priors(tau = "huangwand"))
              else list(`huang_wand (default)` = bayes_priors(), inverse_wishart = bayes_priors(tau = "invwishart"))
  }
  if (is.null(names(priors)) || any(names(priors) == "")) stop("priors must be a named list of bayes_priors() results")
  fits <- lapply(priors, function(pr) run_model(bayesian(spec, priors = pr, ...)))
  tab <- do.call(rbind, lapply(names(fits), function(nm) { s <- fits[[nm]]$summary
    data.frame(parameter = s$parameter, prior = nm, mean = s$mean, sd = s$sd, lower = s$lower, upper = s$upper, rhat = s$rhat, ess = s$ess) }))
  tab$parameter <- factor(tab$parameter, levels = unique(fits[[1]]$summary$parameter))
  tab <- tab[order(tab$parameter), ]; rownames(tab) <- NULL
  ml <- tryCatch(suppressWarnings(if (inherits(spec, "hlm_spec_crossed")) run_crossed(spec, "ML") else run_model(spec)), error = function(e) NULL)
  mle <- if (is.null(ml)) NULL else {
    v <- c(ml$gamma, if (fits[[1]]$family == "normal") c(sigma2 = ml$sigma2))
    lt <- function(Tm) if (is.null(Tm) || !length(Tm)) numeric(0) else as.matrix(Tm)[lower.tri(as.matrix(Tm), diag = TRUE)]
    if (!is.null(ml$tau_row)) { ml$tau2 <- ml$tau_row; ml$tau3 <- ml$tau_col }
    v <- c(v, lt(ml$tau2), lt(ml$tau3)); if (length(v) == nlevels(tab$parameter)) stats::setNames(v, levels(tab$parameter)) else NULL
  }
  ref <- fits[[1]]$summary
  shift <- vapply(levels(tab$parameter), function(p) { m <- tab$mean[tab$parameter == p]; (max(m) - min(m)) / ref$sd[ref$parameter == p] }, 1)
  structure(list(table = tab, shift = shift, ml = mle, ml_method = if (!is.null(ml)) .method_label(ml$spec$settings) else NULL, fits = fits),
            class = "hlm_prior_sensitivity")
}

#' @export
print.hlm_prior_sensitivity <- function(x, digits = 4, ...) {
  cat("Prior sensitivity: posterior mean (95% credible interval) under each prior\n")
  if (!is.null(x$ml)) cat("ML column:", x$ml_method, "estimates\n")
  cat("Shift: largest difference between the priors' posterior means, in posterior SDs (first prior)\n\n")
  pr <- unique(x$table$prior); w <- max(nchar(pr), 8)
  for (p in levels(x$table$parameter)) {
    t <- x$table[x$table$parameter == p, ]
    cat(sprintf("%s%s   shift %.2f%s\n", p, if (!is.null(x$ml)) sprintf("   ML %s", formatC(x$ml[[p]], digits = digits, format = "fg")) else "",
                x$shift[[p]], if (x$shift[[p]] > 0.5) "  <-- depends on the prior" else ""))
    f <- function(v) formatC(v, digits = digits, format = "fg", width = 10)
    for (i in seq_len(nrow(t))) cat(sprintf("  %-*s %s  (%s, %s)\n", w, t$prior[i], f(t$mean[i]), f(t$lower[i]), f(t$upper[i])))
  }
  if (any(x$table$rhat > 1.01, na.rm = TRUE)) cat("\nSome R-hat values exceed 1.01: run longer chains before reading small shifts.\n")
  invisible(x)
}

#' Derived quantities, unit rankings and trace draws from a Bayesian fit
#'
#' Posterior summaries of quantities computed draw by draw from a [bayesian()] fit of a
#' two- or three-level, cross-classified (HCM2, HCM3, HLMHCM) or multiple-membership
#' model, level by level (classification by classification):
#' \itemize{
#'   \item each random coefficient's standard deviation and the correlations among the
#'     random coefficients at each level;
#'   \item intraclass correlations: each level's intercept variance over all the levels'
#'     intercept variances and the level-1 variance (\eqn{\pi^2/3} on the latent scale of a logistic
#'     model; none for Poisson outcomes), as at predictors of 0;
#'   \item \eqn{R^2} as Nakagawa, Johnson & Schielzeth (2017) define it, with Johnson's
#'     (2014) extension to random slopes: the variance of the fixed part
#'     \eqn{X\gamma} (marginal \eqn{R^2}), or of the fixed part and the random effects
#'     (conditional), over the total with the level-1 variance (\eqn{\pi^2/3} for logistic
#'     models); the random effects' variance is the mean over records of
#'     \eqn{z_i' T z_i}, at each level (with multiple membership or HCM3's cumulative
#'     effects, summed over the units a record belongs to);
#'   \item the units' ranks at each level with a random intercept, by that random effect (Laird & Louis,
#'     1989; Goldstein & Spiegelhalter, 1996): each kept draw's ranks (1 for the largest),
#'     with each unit's mean rank, 95\% interval of ranks and the probability of being in
#'     the top tenth.
#' }
#' @param fit a fit from [bayesian()].
#' @param trace_max at most this many draws per chain for `trace` (evenly thinned).
#' @return a list: `table` (parameter, mean, sd, lower, median, upper, rhat, ess,
#'   ess_tail), `ranks` (a list of data frames named by level or classification, such as
#'   "level 2" or "rows", with attributes `draws` and `top`; or NULL), `trace` (the thinned draws of each parameter, chain by
#'   chain) and `notes`.
#' @details Not given for HMLM fits, t-distributed random effects (ICCs and \eqn{R^2}),
#'   sampling weights or missing data drawn in the sampler (\eqn{R^2} and ranks), or
#'   Poisson outcomes (ICCs and \eqn{R^2}). The engine's Rust twin is
#'   `native::bayes_derived`.
#' @references
#' Goldstein, H., & Spiegelhalter, D. J. (1996). League tables and their limitations:
#' Statistical issues in comparisons of institutional performance. *Journal of the Royal
#' Statistical Society: Series A, 159*(3), 385--443.
#'
#' Johnson, P. C. D. (2014). Extension of Nakagawa & Schielzeth's R2GLMM to random slopes
#' models. *Methods in Ecology and Evolution, 5*(9), 944--946.
#'
#' Laird, N. M., & Louis, T. A. (1989). Empirical Bayes ranking methods. *Journal of
#' Educational Statistics, 14*(1), 29--46.
#'
#' Nakagawa, S., Johnson, P. C. D., & Schielzeth, H. (2017). The coefficient of
#' determination R2 and intra-class correlation coefficient from generalized linear
#' mixed-effects models revisited and expanded. *Journal of the Royal Society Interface,
#' 14*(134), 20170213.
#' @export
bayes_derived <- function(fit, trace_max = 1000) {
  draws <- fit$draws; nm <- colnames(draws[[1]]); all <- do.call(rbind, draws)
  rows <- list(); notes <- character()
  summ1 <- function(name, chs) {
    v <- unlist(chs)
    data.frame(parameter = name, mean = mean(v), sd = stats::sd(v), lower = unname(stats::quantile(v, 0.025)), median = stats::median(v),
               upper = unname(stats::quantile(v, 0.975)), rhat = .rhat(chs), ess = .ess(chs), ess_tail = .ess_tail(chs))
  }
  add <- function(name, f) rows[[length(rows) + 1]] <<- summ1(name, lapply(draws, f))
  hm <- !is.null(fit$hmlm); xc <- !is.null(fit$xc); tdist <- !is.null(fit$lambda)
  weighted <- !is.null(fit$build$weights) || isTRUE(fit$weighted_nonnormal); miss <- !is.null(fit$missing)
  fam <- fit$family
  # the variance components, level by level
  pfx <- if (isTRUE(fit$crossed)) c(tau_row = "rows", tau_col = "columns") else c(tau2 = "level 2", tau3 = "level 3")
  if (xc) {
    # HCM3, HLMHCM and multiple membership: each tau...[ prefix among the draws, in order
    pres <- unique(sub("\\[.*$", "", grep("^tau[^\\[]*\\[", nm, value = TRUE)))
    pfx <- vapply(pres, function(p) switch(p, tau2 = "level 2", tau3 = "level 3", tau_row = "rows", tau_col = "columns", tau_clus = "clusters", sub("^tau_", "", p)), "")
  }
  lev <- list()
  if (!hm) for (pre in names(pfx)) {
    cols <- grep(paste0("^", pre, "\\["), nm); if (!length(cols)) next
    ab <- strsplit(sub("\\]$", "", sub(paste0("^", pre, "\\["), "", nm[cols])), ",")
    lab <- unique(vapply(ab, `[`, "", 2)); q <- length(lab)
    key <- local({ cols <- cols; ab <- ab; function(a, b) cols[vapply(ab, function(x) identical(x, c(a, b)), TRUE)] })
    lev[[pre]] <- list(label = pfx[[pre]], lab = lab, key = key)
    for (a in lab) { k <- key(a, a); add(sprintf("SD(%s), %s", a, pfx[[pre]]), function(x) sqrt(x[, k])) }
    if (q > 1) for (i in seq_along(ab)) { a <- ab[[i]][1]; b <- ab[[i]][2]; if (a == b) next
      k <- cols[i]; ka <- key(a, a); kb <- key(b, b)
      add(sprintf("corr(%s, %s), %s", a, b, pfx[[pre]]), function(x) x[, k] / sqrt(x[, ka] * x[, kb])) }
  }
  resid <- if (fam == "normal" && "sigma2" %in% nm) "sigma2" else if (fam %in% c("bernoulli", "binomial")) pi^2 / 3
  # an intercept's name: INTRCPT at level 2, INTRCPT/INTRCPT at level 3, INTRCPT/THETA (HCM3),
  # INTRCPT/INTRCPT2/ICPTROW (HLMHCM), INTRCPT1 (multiple membership), and so on
  is_int <- function(a) vapply(strsplit(a, "/", fixed = TRUE), function(p) all(grepl("^(INTRCPT[0-9]?|THETA|ICPTROW|ICPTCOL)$", p)), TRUE)
  int_of <- function(l) { i <- is_int(l$lab); if (any(i)) l$lab[i][1] else NA_character_ }
  if (!hm && !tdist && !is.null(resid) && length(lev)) {
    # each level's (classification's) intercept variance
    ic <- Filter(function(l) !is.na(int_of(l)), lev)
    if (length(ic)) {
      ks <- vapply(ic, function(l) l$key(int_of(l), int_of(l)), 1L)
      ivar <- function(x) Reduce(`+`, lapply(ks, function(k) x[, k]))
      r1 <- function(x) if (is.character(resid)) x[, resid] else resid
      for (i in seq_along(ic)) local({ k <- ks[i]; add(sprintf("ICC, %s", ic[[i]]$label), function(x) x[, k] / (ivar(x) + r1(x))) })
      notes <- c(notes, sprintf("ICC: each level's intercept variance over the intercept variances and %s, as at predictors of 0%s.",
                                if (is.character(resid)) "the level-1 variance" else "pi^2/3 (the logistic model's latent scale)",
                                if (xc) " (and a record in one unit of each classification, with a weight of 1)" else ""))
    }
  }
  d <- fit$design
  # HCM3, HLMHCM and multiple membership: each classification's place among the columns of
  # Zall (coefficient-major), its units and their IDs
  xf <- NULL
  if (xc) { off <- 0
    xf <- lapply(seq_along(fit$xc_facs), function(i) { f <- fit$xc_facs[[i]]
      r <- list(pre = sub("\\[$", "", fit$tau_prefix[i]), q = f$q, U = f$U, off = off, ids = f$ids); off <<- off + f$q * f$U; r }) }
  if (!hm && !tdist && !weighted && !miss && !is.null(resid) && !is.null(d$X) && (!xc || !is.null(d$Zall))) {
    p <- ncol(d$X); n <- nrow(d$X)
    M <- if (!xc) lapply(list(tau2 = d$Z2, tau_row = d$Z2, tau3 = d$Z3, tau_col = d$Z3), function(Z) if (!is.null(Z) && ncol(Z)) crossprod(Z) / n)
         else stats::setNames(lapply(xf, function(f) {
           # the mean over records of the sum over units of z z' (a record's weights and cumulative terms included)
           blk <- function(a) d$Zall[, f$off + (a - 1) * f$U + seq_len(f$U), drop = FALSE]
           outer(seq_len(f$q), seq_len(f$q), Vectorize(function(a, b) sum(blk(a) * blk(b)) / n)) }), vapply(xf, `[[`, "", "pre"))
    vr <- function(x) {
      out <- 0
      for (pre in names(lev)) { l <- lev[[pre]]; Mz <- M[[pre]]; q <- length(l$lab)
        for (a in seq_len(q)) for (b in seq_len(q)) { ka <- l$lab[max(a, b)]; kb <- l$lab[min(a, b)]
          out <- out + x[, l$key(ka, kb)] * Mz[a, b] } }
      out
    }
    vf <- function(x) { F <- d$X %*% t(x[, seq_len(p), drop = FALSE]); apply(F, 2, stats::var) }
    r1 <- function(x) if (is.character(resid)) x[, resid] else resid
    add("R2, marginal (fixed effects)", function(x) { f <- vf(x); f / (f + vr(x) + r1(x)) })
    add("R2, conditional (fixed and random effects)", function(x) { f <- vf(x); r <- vr(x); (f + r) / (f + r + r1(x)) })
    notes <- c(notes, "R2: Nakagawa, Johnson & Schielzeth (2017), with Johnson's (2014) random slopes: var(X gamma) and the mean of z'Tz over records at each level, over the total with the level-1 variance.")
  }
  # each classification's units ranked by their intercept's random effect (1 for the largest):
  # where the intercepts start in a draw of the random effects, the number of units, their IDs
  ranks <- list()
  if (!hm && !weighted && !miss && length(fit$u_draws)) {
    rk <- list()
    if (!xc) {
      J <- d$J; K <- d$K; q2 <- if (is.null(d$Z2)) 0 else ncol(d$Z2)
      a2 <- if (q2) which(is_int(colnames(d$Z2)))[1] else NA
      if (!is.na(a2) && J > 0) rk[[pfx[[1]]]] <- list(start = (a2 - 1) * J, U = J, ids = .bayes_unit_ids(fit, 2))
      a3 <- if (!is.null(d$Z3) && ncol(d$Z3)) which(is_int(colnames(d$Z3)))[1] else NA
      if (!is.na(a3) && K > 0) rk[[pfx[[2]]]] <- list(start = q2 * J + (a3 - 1) * K, U = K, ids = .bayes_unit_ids(fit, 3))
    } else for (f in xf) { l <- lev[[f$pre]]; if (is.null(l)) next
      a <- which(is_int(l$lab))[1]
      if (!is.na(a)) rk[[l$label]] <- list(start = f$off + (a - 1) * f$U, U = f$U, ids = f$ids) }
    Uall <- do.call(rbind, fit$u_draws)
    for (nmr in names(rk)) { r <- rk[[nmr]]
      if (ncol(Uall) < r$start + r$U) next
      U <- Uall[, r$start + seq_len(r$U), drop = FALSE]
      R <- t(apply(-U, 1, rank, ties.method = "average"))
      top <- ceiling(0.1 * r$U)
      ids <- if (is.null(r$ids)) seq_len(r$U) else r$ids
      tab <- data.frame(unit = as.character(ids), effect = colMeans(U), mean_rank = colMeans(R),
                        lower = apply(R, 2, stats::quantile, 0.025), upper = apply(R, 2, stats::quantile, 0.975),
                        p_top = colMeans(R <= top), stringsAsFactors = FALSE)
      tab <- tab[order(tab$mean_rank, seq_len(nrow(tab))), , drop = FALSE]; rownames(tab) <- NULL
      attr(tab, "draws") <- nrow(U); attr(tab, "top") <- top
      ranks[[nmr]] <- tab }
  }
  # the draws for trace and rank plots, evenly thinned
  nk <- nrow(draws[[1]]); every <- max(1L, ceiling(nk / trace_max)); keep <- seq(1L, nk, by = every)
  lab <- nm; if (!is.null(fit$fixed$label)) lab[seq_len(nrow(fit$fixed))] <- fit$fixed$label
  trace <- list(every = every, params = lapply(seq_along(nm), function(k) {
    v <- unlist(lapply(draws, function(x) unname(x[, k])))
    list(name = nm[k], label = lab[k], chains = lapply(draws, function(x) unname(x[keep, k])), density = .ls_posterior(v, nm[k]))
  }))
  list(table = if (length(rows)) do.call(rbind, rows) else NULL, ranks = if (length(ranks)) ranks, trace = trace, notes = notes)
}

#' Bayes factors for the fixed effects of a Bayesian fit
#'
#' For each fixed effect, the Bayes factor for H1: gamma ~ N(0, s^2) against
#' H0: gamma = 0, by the Savage-Dickey density ratio (Dickey, 1971; Wagenmakers,
#' Lodewyckx, Kuriyal & Grasman, 2010): the posterior density of gamma at 0 under H1
#' over its prior density there. Two estimates:
#' \describe{
#'   \item{Rao-Blackwellized (`bf10_rb`; Gelfand & Smith, 1990; Morey, Rouder,
#'     Pratte & Speckman, 2011)}{the posterior density at 0 is the average over the
#'     kept draws of gamma's conditional posterior density at 0 given the sampler's
#'     other blocks (the variance components, sigma^2 or the Polya-Gamma variables),
#'     with the random effects integrated out. The Gibbs sampler keeps that conditional
#'     (normal) mean and variance at each kept draw, from the same sparse factor as its
#'     joint draw. A test prior other than the fit's own N(0, gamma_sd^2) is reached by
#'     reweighting the draws by the ratio of the two priors' conditional marginal
#'     likelihoods, both in closed form. Exact up to Monte Carlo error. `ess_rb` is the
#'     effective number of draws behind the estimate (the smaller of the weights' and
#'     the density terms' effective sample sizes): when 0 is far in the posterior's tail
#'     a few draws dominate, and the value is only an order of magnitude (the evidence
#'     is then extreme either way). Normal, Bernoulli and binomial outcomes fitted by
#'     the Gibbs samplers (not Poisson or JAGS).}
#'   \item{logspline (`bf10_ls`; Kooperberg & Stone, 1992; the estimate Wagenmakers et
#'     al., 2010, use)}{the posterior density at 0 estimated from the draws by
#'     [logspline_fit()], the test prior reached by reweighting the draws by the ratio of
#'     the two priors' densities. Given only when 0 lies between the smallest and the
#'     largest draw: beyond them a density estimate extrapolates. A cross-check, not the
#'     estimate to report: in Morey et al.'s (2011) simulations it was biased toward H0 as
#'     the evidence for H1 grew, by up to a factor of 10,000, even with 10,000 draws, where
#'     the Rao-Blackwellized estimate stayed accurate. Any model with draws of the fixed
#'     effects.}
#'   \item{normal approximation (`bf10`; Dienes, 2014)}{gamma's likelihood taken as
#'     normal: the posterior mean and variance with the fit's own prior taken out.
#'     Quick, for any model, and close when the posterior is near normal.}
#' }
#' By default s = r times the outcome's scale over the predictor's SD, that is, a
#' normal prior with SD r on the standardized effect (the change in the outcome, in its
#' SDs, for a 1-SD change in the predictor; on the logit scale the outcome's SD is
#' pi/sqrt(3), on the log scale 1). Bayes factors depend on that choice: a wider prior
#' favours H0 more.
#'
#' @param fit a fit from [bayesian()].
#' @param r the prior SD of the standardized effect (default 0.5).
#' @param prior_sd the prior SD of each fixed effect, in its own units (recycled),
#'   in place of the default.
#' @param rb compute the Rao-Blackwellized Bayes factors (when the fit allows).
#' @param ls compute the logspline Bayes factors.
#' @return a data frame: `parameter`, the posterior `mean` and `sd`, the predictor's
#'   SD `sd_x`, the test prior's SD `prior_sd`; `bf10` (H1 against H0), `log_bf10`,
#'   `bf_plus` and `bf_minus` (H1 restricted to positive or negative values, against
#'   H0) and `p_h1` (the posterior probability of H1 at prior odds of 1) by the normal
#'   approximation; and `bf10_rb`, `log_bf10_rb`, `bf_plus_rb`, `bf_minus_rb`,
#'   `p_h1_rb` and `ess_rb` by Rao-Blackwellization, and `bf10_ls` and `log_bf10_ls` by
#'   logspline (NA where not available). Constant
#'   columns (intercepts) get NA. The attribute `n_rb` is the number of draws averaged.
#'   NULL for HMLM, weighted and missing-data fits.
#' @references
#' Dickey, J. M. (1971). The weighted likelihood ratio, linear hypotheses on normal
#' location parameters. *The Annals of Mathematical Statistics, 42*(1), 204--223.
#' \doi{10.1214/aoms/1177693507}
#'
#' Dienes, Z. (2014). Using Bayes to get the most out of non-significant results.
#' *Frontiers in Psychology, 5*, 781. \doi{10.3389/fpsyg.2014.00781}
#'
#' Gelfand, A. E., & Smith, A. F. M. (1990). Sampling-based approaches to calculating
#' marginal densities. *Journal of the American Statistical Association, 85*(410),
#' 398--409. \doi{10.1080/01621459.1990.10476213}
#'
#' Kooperberg, C., & Stone, C. J. (1992). Logspline density estimation for censored data.
#' *Journal of Computational and Graphical Statistics, 1*(4), 301--328. \doi{10.2307/1390786}
#'
#' Morey, R. D., Rouder, J. N., Pratte, M. S., & Speckman, P. L. (2011). Using MCMC
#' chain outputs to efficiently estimate Bayes factors. *Journal of Mathematical
#' Psychology, 55*(5), 368--378. \doi{10.1016/j.jmp.2011.06.004} (Corrigendum, 2017,
#' *79*, 131, \doi{10.1016/j.jmp.2017.03.001})
#'
#' Wagenmakers, E.-J., Lodewyckx, T., Kuriyal, H., & Grasman, R. (2010). Bayesian
#' hypothesis testing for psychologists: A tutorial on the Savage--Dickey method.
#' *Cognitive Psychology, 60*(3), 158--189. \doi{10.1016/j.cogpsych.2009.12.001}
#' @export
bayes_factors <- function(fit, r = 0.5, prior_sd = NULL, rb = TRUE, ls = TRUE) {
  d <- fit$design; X <- d$X
  weighted <- !is.null(fit$build$weights) || isTRUE(fit$weighted_nonnormal)
  if (!is.null(fit$hmlm) || weighted || !is.null(fit$missing) || is.null(X) || nrow(X) < 2) return(NULL)
  p <- ncol(X); all <- do.call(rbind, fit$draws)[, seq_len(p), drop = FALSE]
  m <- colMeans(all); v <- apply(all, 2, stats::var)
  g <- .or(fit$priors$gamma_sd, 1000)
  fam <- fit$family
  sy <- if (fam %in% c("bernoulli", "binomial")) pi / sqrt(3) else if (fam == "poisson") 1 else stats::sd(d$y)
  sx <- apply(X, 2, stats::sd)
  s <- if (!is.null(prior_sd)) rep_len(prior_sd, p) else r * sy / sx
  s[!(sx > 0)] <- NA
  # the likelihood of gamma: the posterior with the N(0, g^2) prior taken out
  vl <- 1 / (1 / v - 1 / g^2); vl[!(vl > 0)] <- NA; ml <- vl * m / v
  lbf <- 0.5 * log(vl / (vl + s^2)) + 0.5 * ml^2 * (1 / vl - 1 / (vl + s^2))
  # H1's posterior (normal), for the one-sided Bayes factors
  v1 <- 1 / (1 / vl + 1 / s^2); m1 <- v1 * ml / vl; pp <- stats::pnorm(m1 / sqrt(v1))
  lab <- if (!is.null(fit$fixed$label)) fit$fixed$label else colnames(X)
  out <- data.frame(parameter = lab, mean = unname(m), sd = unname(sqrt(v)), sd_x = unname(sx), prior_sd = unname(s), bf10 = unname(exp(lbf)),
                    log_bf10 = unname(lbf), bf_plus = unname(exp(lbf) * 2 * pp), bf_minus = unname(exp(lbf) * 2 * (1 - pp)),
                    p_h1 = unname(stats::plogis(lbf)), stringsAsFactors = FALSE)
  na <- rep(NA_real_, p)
  out$bf10_rb <- na; out$log_bf10_rb <- na; out$bf_plus_rb <- na; out$bf_minus_rb <- na; out$p_h1_rb <- na; out$ess_rb <- na
  n_rb <- 0L
  if (isTRUE(rb)) {
    st <- .bf_rb_stats(fit)
    if (!is.null(st)) {
      n_rb <- nrow(st$c)
      for (k in which(is.finite(s))) { z <- .bf_rb_one(st, k, unname(s[k]), g)
        out$log_bf10_rb[k] <- z[["lbf"]]; out$bf10_rb[k] <- exp(z[["lbf"]]); out$bf_plus_rb[k] <- exp(z[["lbf"]]) * 2 * z[["pplus"]]
        out$bf_minus_rb[k] <- exp(z[["lbf"]]) * 2 * (1 - z[["pplus"]]); out$p_h1_rb[k] <- stats::plogis(z[["lbf"]]); out$ess_rb[k] <- z[["ess"]] }
    }
  }
  # logspline: the posterior density at 0 from the draws (when 0 lies between the smallest
  # and largest draw), the test prior reached by reweighting the draws by the priors' ratio
  out$bf10_ls <- na; out$log_bf10_ls <- na
  if (isTRUE(ls)) for (k in which(is.finite(s))) {
    pr <- .bf_ls_prep(unname(all[, k]))
    if (!is.null(pr)) { out$log_bf10_ls[k] <- .bf_ls_at(pr, unname(s[k]), g); out$bf10_ls[k] <- exp(out$log_bf10_ls[k]) }
  }
  attr(out, "r") <- if (is.null(prior_sd)) r else NA_real_; attr(out, "outcome_scale") <- sy; attr(out, "gamma_sd") <- g; attr(out, "n_rb") <- n_rb
  out
}

# For the Rao-Blackwellized Savage-Dickey ratio: the samplers keep, at each kept draw, the
# fixed effects' conditional posterior means and covariance matrix given the Polya-Gamma
# variables (logistic models) or sigma^2 (normal) and the variance components, with the random
# effects integrated out (the fixed-effect block of Q^-1 C'W r and of Q^-1 from the same sparse
# factor as the joint draw). fit$rb holds them per chain, draws x p(p+3)/2: the means, the
# variances, then the covariances (l, k), l < k, column by column (.rb_row()); fits from before
# Dec 19, 2026 have the means and variances only (2p). NULL where the sampler doesn't keep
# them (Poisson, JAGS, older fits). The built-in engine reads the same values in
# bayes_derived.rs.
.bf_rb_stats <- function(fit) {
  p <- ncol(fit$design$X)
  rb <- Filter(function(z) length(z) && nrow(z) > 0, fit$rb)
  if (!length(rb) || fit$family == "poisson") return(NULL)
  R <- do.call(rbind, rb)
  if (!(ncol(R) %in% c(2 * p, p * (p + 3) / 2)) || anyNA(R) || nrow(R) != sum(vapply(fit$draws, nrow, 1))) return(NULL)
  list(c = R[, seq_len(p), drop = FALSE], v = R[, p + seq_len(p), drop = FALSE],
       o = if (p > 1 && ncol(R) == p * (p + 3) / 2) R[, -seq_len(2 * p), drop = FALSE])
}

# one kept draw's row of fit$rb: the conditional means mu[1:p], then the fixed-effect block Vb
# of Q^-1 (from the first p columns of Q^-1) as its diagonal and upper triangle by columns
.rb_row <- function(mu, Qi, p) {
  Vb <- as.matrix(Qi[seq_len(p), , drop = FALSE])
  c(mu[seq_len(p)], diag(Vb), Vb[upper.tri(Vb)])
}

# one fixed effect's Savage-Dickey Bayes factor with the posterior density at 0 by logspline
# (fitted to the draws under the fit's own N(0, g^2) prior): BF10 = phi(0; 0, g^2) E[w] / p(0)
# with w the ratio N(gamma; 0, s^2) / N(gamma; 0, g^2) over the draws. NULL when 0 is outside
# the draws or logspline fails. (The density by logspline_fit() of the thinned draws, as
# posterior_density(); the average of w over all of them.)
.bf_ls_prep <- function(v) {
  v <- v[is.finite(v)]
  if (!(min(v) < 0 && max(v) > 0)) return(NULL)
  ld <- .ls_fit_std(.ls_draws(v))
  if (is.null(ld)) return(NULL)
  list(v = v, lp0 = ld(0))
}
.bf_ls_at <- function(pr, s, g) {
  v <- pr$v
  lw <- log(g) - log(s) - v^2 / (2 * s^2) + v^2 / (2 * g^2)
  mx <- max(lw); le <- mx + log(sum(exp(lw - mx))) - log(length(v))
  -0.5 * log(2 * pi * g^2) + le - pr$lp0
}

# one fixed effect's Rao-Blackwellized Savage-Dickey Bayes factor for a N(0, s^2) test prior,
# with the draws reweighted from the fit's N(0, g^2) prior (rank-one updates of A)
.bf_rb_one <- function(st, k, s, g) {
  ck <- unname(st$c[, k]); vk <- unname(st$v[, k]); dl <- 1 / s^2 - 1 / g^2
  den <- 1 + dl * vk
  lw <- -0.5 * log(den) - 0.5 * dl * ck^2 / den
  m1 <- ck / den; v1 <- vk / den
  lphi <- -0.5 * log(2 * pi * v1) - 0.5 * m1^2 / v1
  lse <- function(x) { mx <- max(x); mx + log(sum(exp(x - mx))) }
  ld0 <- lse(lw + lphi) - lse(lw)
  w <- exp(lw - max(lw))
  # the effective number of draws behind the estimate: the smaller of the weights' and the
  # density terms' (Kish) effective sample sizes; few when the density at 0 is far in the tail
  kish <- function(l) { e <- exp(l - max(l)); sum(e)^2 / sum(e^2) }
  c(lbf = -0.5 * log(2 * pi * s^2) - ld0, pplus = sum(w * stats::pnorm(m1 / sqrt(v1))) / sum(w), ess = min(kish(lw), kish(lw + lphi)))
}

# several fixed effects' Rao-Blackwellized Savage-Dickey Bayes factor, H1: gamma_S ~ N(0, diag(s^2))
# against gamma_S = 0, with the draws reweighted from the fit's N(0, g^2 I) prior. At each draw
# gamma_S | rest ~ N(c, V); with Delta = diag(1/s^2 - 1/g^2) and P = V^-1 + Delta, the weight is
# |I + V Delta|^-1/2 exp(-(c'V^-1 c - c'V^-1 P^-1 V^-1 c)/2) and the density at 0 under the test
# prior N(0; P^-1 V^-1 c, P^-1). One effect: .bf_rb_one().
.bf_rb_joint <- function(st, idx, s, g) {
  k <- length(idx); p <- ncol(st$c)
  if (k == 1) return(.bf_rb_one(st, idx, s, g)[c("lbf", "ess")])
  if (is.null(st$o)) return(c(lbf = NA_real_, ess = NA_real_))
  oi <- matrix(0L, p, p); oi[upper.tri(oi)] <- seq_len(p * (p - 1) / 2); oi <- oi + t(oi)
  dl <- 1 / s^2 - 1 / g^2
  n <- nrow(st$c); lw <- lt <- numeric(n)
  for (t in seq_len(n)) {
    V <- diag(st$v[t, idx], k)
    for (a in 2:k) for (b in seq_len(a - 1)) V[a, b] <- V[b, a] <- st$o[t, oi[idx[a], idx[b]]]
    cc <- st$c[t, idx]
    Lv <- chol(V); A <- chol2inv(Lv)
    P <- A + diag(dl, k); Lp <- chol(P)
    Ac <- drop(A %*% cc); h <- backsolve(Lp, Ac, transpose = TRUE)   # h'h = c'A P^-1 A c
    ldv <- 2 * sum(log(diag(Lv))); ldp <- 2 * sum(log(diag(Lp)))
    lw[t] <- -0.5 * (ldv + ldp) - 0.5 * (sum(cc * Ac) - sum(h^2))
    lt[t] <- lw[t] - 0.5 * k * log(2 * pi) + 0.5 * ldp - 0.5 * sum(h^2)
  }
  lse <- function(x) { mx <- max(x); mx + log(sum(exp(x - mx))) }
  kish <- function(l) { e <- exp(l - max(l)); sum(e)^2 / sum(e^2) }
  c(lbf = -0.5 * k * log(2 * pi) - sum(log(s)) - (lse(lt) - lse(lw)), ess = min(kish(lw), kish(lt)))
}

# the same by the normal approximation: the effects' likelihood normal, its precision the
# posterior's (from the draws) less the fit's prior precision 1/g^2 (Dienes, 2014, for one effect)
.bf_norm_joint <- function(m, S, s, g) {
  k <- length(m)
  Lam <- tryCatch(solve(S), error = function(e) NULL)
  if (is.null(Lam)) return(NA_real_)
  Lam <- Lam - diag(1 / g^2, k)
  Vl <- tryCatch(solve(Lam), error = function(e) NULL)
  if (is.null(Vl) || any(eigen(Vl, symmetric = TRUE, only.values = TRUE)$values <= 0)) return(NA_real_)
  ml <- drop(Vl %*% solve(S, m))
  ldn <- function(x, V) { L <- chol(V); z <- backsolve(L, x, transpose = TRUE); -sum(log(diag(L))) - 0.5 * sum(z^2) }
  ldn(ml, Vl + diag(s^2, k)) - ldn(ml, Vl)
}

# The sets of fixed effects tested together by default: for each level-1 coefficient but the
# intercept, all of its effects (main effect and cross-level interactions); for the intercept,
# its predictors at the higher levels (every effect in its equations but the first); and every
# effect but the first (the overall intercept). Sets with fewer than two effects, and repeats,
# are left out. A coefficient's equation is its label up to the first "/" or ",".
.bf_default_sets <- function(labels) {
  p <- length(labels)
  eq <- trimws(sub("[/,].*$", "", labels))
  out <- list()
  for (e in unique(eq)) {
    ix <- which(eq == e); ix <- setdiff(ix, 1L)
    if (length(ix) < 2) next
    nm <- if (1L %in% which(eq == e)) paste0("Predictors of ", e) else paste0(e, ": all of its effects")
    out[[nm]] <- ix
  }
  if (p >= 3) out[["All effects but the intercept"]] <- 2:p
  out[!duplicated(lapply(out, sort))]
}

# the joint Bayes factors' rows for the app (the bayes request's defaults and bayes_joint):
# each set's normal approximation and Rao-Blackwellized estimate at r, the latter at each r of
# the grid, and the draws' means and covariance matrix for the normal approximation at any r
# (the built-in engine's joint_rows())
.bf_joint_rows <- function(fit, sets, r, grid) {
  bf <- bayes_factors(fit, r = r, rb = FALSE, ls = FALSE)
  p <- nrow(bf); g <- attr(bf, "gamma_sd"); sy <- attr(bf, "outcome_scale")
  all <- do.call(rbind, fit$draws)[, seq_len(p), drop = FALSE]
  st <- .bf_rb_stats(fit)
  if (!is.null(st) && p > 1 && is.null(st$o)) st <- NULL
  num <- function(x) if (is.finite(x)) x else NULL
  unname(lapply(seq_along(sets), function(j) {
    k <- sets[[j]]; sx <- bf$sd_x[k]
    sv <- function(rr) { s <- ifelse(sx > 0, rr * sy / sx, NA_real_); if (all(is.finite(s))) s }
    m <- colMeans(all[, k, drop = FALSE]); S <- stats::cov(all[, k, drop = FALSE])
    s <- sv(r)
    ln <- if (!is.null(s)) .bf_norm_joint(unname(m), unname(S), s, g) else NA_real_
    row <- list(set = names(sets)[j], parameters = as.list(bf$parameter[k]), idx = as.list(k - 1L), k = length(k),
                mean = as.list(unname(m)), cov = as.list(as.numeric(t(S))), sd_x = as.list(sx),
                log_bf10 = num(ln), p_h1 = num(stats::plogis(ln)), log_bf10_rb = NULL, p_h1_rb = NULL, ess_rb = NULL)
    if (!is.null(st)) {
      if (!is.null(s)) { z <- .bf_rb_joint(st, k, s, g)
        row$log_bf10_rb <- num(z[["lbf"]]); row$p_h1_rb <- num(stats::plogis(z[["lbf"]])); row$ess_rb <- num(z[["ess"]]) }
      gz <- lapply(grid, function(rr) { s <- sv(rr); if (is.null(s)) c(lbf = NA, ess = NA) else .bf_rb_joint(st, k, s, g) })
      row$grid_log_bf10_rb <- lapply(gz, function(z) num(z[["lbf"]]))
      row$grid_ess_rb <- lapply(gz, function(z) num(z[["ess"]]))
    }
    row
  }))
}

#' Bayes factors for several fixed effects together
#'
#' Tests whether a set of fixed effects is needed: H1, under which the effects are independent
#' N(0, s_k^2) (s_k from `r` as in [bayes_factors()]), against H0, under which they are all 0,
#' by the Savage--Dickey density ratio for the set. The posterior density of the set at 0 is
#' estimated two ways: by the normal approximation (the effects' likelihood normal, from the
#' draws' means and covariance matrix with the fit's prior taken out) and Rao-Blackwellized,
#' from the samplers' conditional means and covariance matrices of the fixed effects at each
#' draw (Gelfand & Smith, 1990; Morey, Rouder, Pratte & Speckman, 2011, who note that the
#' approach extends to several effects). A density estimate from the draws themselves, such as
#' logspline, isn't given: it doesn't extend well to several dimensions (Morey et al., 2011).
#' @param fit a Bayesian fit ([bayesian()]).
#' @param sets a list of sets, each a vector of fixed effects' positions, names (as in
#'   `fit$fixed$parameter`) or labels; by default, for each level-1 coefficient but the
#'   intercept, all of its effects, the intercept's predictors, and all effects but the first.
#'   Sets may be named.
#' @param r,prior_sd the test prior, as in [bayes_factors()].
#' @return a data frame with a row per set: its name, effects and size, `log_bf10` and `bf10`
#'   (normal approximation), `log_bf10_rb`, `bf10_rb` and `ess_rb` (Rao-Blackwellized; NA where
#'   the sampler keeps no conditional moments, as for Poisson outcomes and JAGS), and P(H1 |
#'   data) at prior odds of 1 by each.
#' @references Gelfand, A. E., & Smith, A. F. M. (1990). Sampling-based approaches to calculating
#' marginal densities. *Journal of the American Statistical Association, 85*(410), 398--409.
#' \doi{10.1080/01621459.1990.10476213}
#'
#' Morey, R. D., Rouder, J. N., Pratte, M. S., & Speckman, P. L. (2011). Using MCMC chain
#' outputs to efficiently estimate Bayes factors. *Journal of Mathematical Psychology,
#' 55*(5), 368--378. \doi{10.1016/j.jmp.2011.06.004}
#' @export
bayes_factors_joint <- function(fit, sets = NULL, r = 0.5, prior_sd = NULL) {
  bf <- bayes_factors(fit, r = r, prior_sd = prior_sd, rb = FALSE, ls = FALSE)
  if (is.null(bf)) return(NULL)
  p <- nrow(bf); lab <- bf$parameter; pn <- fit$fixed$parameter
  if (is.null(sets)) sets <- .bf_default_sets(lab)
  if (!is.list(sets)) sets <- list(sets)
  ix <- lapply(sets, function(z) {
    k <- if (is.numeric(z)) as.integer(z) else { a <- match(z, pn); ifelse(is.na(a), match(z, lab), a) }
    if (!length(k) || any(is.na(k) | k < 1L | k > p) || anyDuplicated(k)) stop("each set must name distinct fixed effects of the fit")
    k
  })
  nm <- names(sets); if (is.null(nm)) nm <- rep("", length(sets))
  nm[!nzchar(nm)] <- vapply(ix[!nzchar(nm)], function(k) paste(lab[k], collapse = "; "), "")
  all <- do.call(rbind, fit$draws)[, seq_len(p), drop = FALSE]
  g <- attr(bf, "gamma_sd"); st <- .bf_rb_stats(fit)
  rows <- lapply(seq_along(ix), function(j) {
    k <- ix[[j]]; s <- bf$prior_sd[k]
    ln <- if (all(is.finite(s))) .bf_norm_joint(colMeans(all[, k, drop = FALSE]), stats::cov(all[, k, drop = FALSE]), s, g) else NA_real_
    z <- if (!is.null(st) && all(is.finite(s))) .bf_rb_joint(st, k, s, g) else c(lbf = NA_real_, ess = NA_real_)
    data.frame(set = nm[j], parameters = paste(lab[k], collapse = "; "), k = length(k), log_bf10 = ln, bf10 = exp(ln),
               p_h1 = stats::plogis(ln), log_bf10_rb = unname(z[["lbf"]]), bf10_rb = exp(unname(z[["lbf"]])),
               p_h1_rb = stats::plogis(unname(z[["lbf"]])), ess_rb = unname(z[["ess"]]), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  attr(out, "sets") <- ix; attr(out, "r") <- attr(bf, "r"); attr(out, "n_rb") <- if (is.null(st)) 0L else nrow(st$c)
  out
}

# A parameter's posterior density by logspline (logspline_fit()) from its pooled draws (chain
# by chain, evenly thinned to at most 4,000), on 101 points from the smallest draw to the
# largest; variances (sigma2 and the diagonal of each T) get a lower bound of 0. NULL when the
# fit fails. The built-in engine's twin is in bayes_derived.rs.
.ls_draws <- function(v) { n <- length(v); every <- max(1L, ceiling(n / 4000)); v[seq(1L, n, by = every)] }
.ls_is_var <- function(name) name == "sigma2" || grepl("^[^[]+\\[([^,]+),\\1\\]$", name)
# logspline on the draws centred at their median and scaled by their interquartile range
# (order statistics, so both engines get the same numbers): its cubic basis loses precision,
# and its knot search fails, on draws far from 0 relative to their spread (an intercept near
# 12 with SD 0.2). Returns a function giving the log density on the draws' own scale.
.ls_fit_std <- function(v, lbound = NULL) {
  n <- length(v); srt <- sort(v)
  cen <- srt[(n + 1L) %/% 2L]; sc <- srt[ceiling(3 * n / 4)] - srt[ceiling(n / 4)]
  if (!(sc > 0)) sc <- srt[n] - srt[1]
  if (!(sc > 0)) return(NULL)
  f <- tryCatch(logspline_fit((v - cen) / sc, lbound = if (!is.null(lbound)) (lbound - cen) / sc), error = function(e) NULL)
  if (is.null(f)) return(NULL)
  function(q) logspline_density((q - cen) / sc, f, log = TRUE) - log(sc)
}
# A variance's density is fitted on the log scale and transformed back (f(t) = g(log t) / t):
# its posterior piles up against 0, where a fit bounded at 0 is fragile (the knot search's
# choices then turn on the last bits of the draws).
.ls_logdens <- function(v, name) {
  if (.ls_is_var(name) && min(v) > 0) {
    ld <- .ls_fit_std(.ls_draws(log(v)))
    if (is.null(ld)) return(NULL)
    return(function(q) ld(log(q)) - log(q))
  }
  .ls_fit_std(.ls_draws(v))
}
.ls_posterior <- function(v, name) {
  v <- v[is.finite(v)]
  if (length(v) < 10) return(NULL)
  ld <- .ls_logdens(v, name)
  if (is.null(ld)) return(NULL)
  x <- seq(min(v), max(v), length.out = 101)
  list(x = x, y = exp(ld(x)))
}

#' Posterior densities by logspline
#'
#' Each parameter's marginal posterior density, estimated from its draws by logspline
#' ([logspline_fit()]; Kooperberg & Stone, 1992; Stone et al., 1997): a smooth density whose
#' log is a cubic spline with knots chosen by the data, the estimator Wagenmakers,
#' Lodewyckx, Kuriyal & Grasman (2010) use for Savage--Dickey Bayes factors. The draws of all chains are
#' pooled (evenly thinned to at most 4,000), centred at their median and scaled by their
#' interquartile range before the fit (logspline's cubic basis loses precision on values far
#' from 0 relative to their spread); a variance's density is fitted to the log of its draws
#' and transformed back, since its posterior piles up against 0.
#'
#' @param fit a fit from [bayesian()].
#' @param parameter parameter names (default: all of them).
#' @param n the number of grid points, from the smallest draw to the largest.
#' @return a data frame with `parameter`, `x` and `density` (parameters whose fit fails are
#'   left out, with a warning).
#' @references
#' Kooperberg, C., & Stone, C. J. (1992). Logspline density estimation for censored data.
#' *Journal of Computational and Graphical Statistics, 1*(4), 301--328. \doi{10.2307/1390786}
#'
#' Stone, C. J., Hansen, M. H., Kooperberg, C., & Truong, Y. K. (1997). Polynomial splines
#' and their tensor products in extended linear modeling. *The Annals of Statistics, 25*(4),
#' 1371--1470. \doi{10.1214/aos/1031594728}
#'
#' Wagenmakers, E.-J., Lodewyckx, T., Kuriyal, H., & Grasman, R. (2010). Bayesian
#' hypothesis testing for psychologists: A tutorial on the Savage--Dickey method.
#' *Cognitive Psychology, 60*(3), 158--189. \doi{10.1016/j.cogpsych.2009.12.001}
#' @export
posterior_density <- function(fit, parameter = NULL, n = 101) {
  nm <- colnames(fit$draws[[1]]); if (is.null(parameter)) parameter <- nm
  out <- list()
  for (p in parameter) {
    k <- match(p, nm); if (is.na(k)) stop("no parameter ", p)
    v <- unlist(lapply(fit$draws, function(x) unname(x[, k]))); v <- v[is.finite(v)]
    ld <- .ls_logdens(v, p)
    if (is.null(ld)) { warning(p, ": the logspline fit failed"); next }
    x <- seq(min(v), max(v), length.out = n)
    out[[length(out) + 1]] <- data.frame(parameter = p, x = x, density = exp(ld(x)), stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}
