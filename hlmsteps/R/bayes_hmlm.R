# Bayesian HMLM and HMLM2 (repeated measures with incomplete data; level1_covariance()).
# (Log-linear and AR(1) structures added later the same day: their level-1 parameters are updated by
# random-walk Metropolis with the level-2 random effects integrated out; alpha ~ N(0, alpha_sd^2) with
# alpha_sd = 10 by default, rho uniform on (-1, 1), sigma^2 as bayes_priors(sigma =).)
#
# The level-1 structures with a sampler of their own:
#   unrestricted:  each person's complete T x 1 vector of residuals e_j ~ N(0, Delta), Delta
#                  arbitrary (no level-2 random effects), observed for the occasions o_j only;
#   heterogeneous: random effects at level 2 plus level-1 errors with one variance per occasion,
#                  sigma_t^2;
#   homogeneous:   one level-1 variance (the ordinary two- or three-level model).
# A blocked Gibbs sampler, in R (sparse Cholesky factor of a fixed pattern, updated each draw):
#  1. the fixed effects and the random effects (level 2 for the random-effects structures, level 3
#     in HMLM2) jointly, given the variances: precision C' D C + P, with D block-diagonal by
#     person (D_j = Delta[o_j, o_j]^-1, or diagonal 1 / sigma_t^2);
#  2. unrestricted: the residuals at each person's missing occasions, from their conditional
#     normal distribution given the observed residuals (data augmentation of the residuals,
#     which needs no covariate values at the missing occasions), and then Delta from its
#     inverse-Wishart full conditional given the J complete residual vectors;
#     heterogeneous: each sigma_t^2 given the residuals at occasion t;
#  3. tau (level 2) and T3 (level 3) as in the ordinary models.
# Delta's prior: inverse-Wishart(T + 1, diagonal of the ML Delta) (each correlation uniform), or
# Huang-Wand (tau = "huangwand"; scales sd(y)). sigma_t: as the sigma prior of bayes_priors().
.run_gibbs_hmlm <- function(spec, d, st, pr, ps) {
  s <- .hm_setup(spec); struct <- s$structure; b <- d$b
  y <- d$y; X <- d$X; N <- length(y); p <- ncol(X); Tn <- s$Tn; occ <- s$occ
  q2 <- ncol(d$Z2); q3 <- ncol(d$Z3); J <- d$J; K <- d$K
  C <- cbind(Matrix::Matrix(X, sparse = TRUE), if (!is.null(d$S2)) d$S2, if (!is.null(d$S3)) d$S3)
  m <- ncol(C); n2 <- q2 * J; n3 <- q3 * K; i2 <- p + seq_len(n2); i3 <- p + n2 + seq_len(n3)
  # each person's records (by occasion) and missing-data pattern
  rec <- lapply(split(seq_len(N), b$g2), function(i) i[order(occ[i])])
  key <- vapply(rec, function(i) paste(occ[i], collapse = ","), "")
  pats <- lapply(split(seq_len(J), key), function(js) { o <- occ[rec[[js[1]]]]; list(js = js, o = o, m = setdiff(seq_len(Tn), o),
                                                                                    R = do.call(rbind, rec[js])) })
  if (struct %in% c("unrestricted", "ar1")) {
    # D's pattern: one dense block per person, filled pattern by pattern
    ii <- unlist(lapply(pats, function(P) apply(P$R, 1, function(r) rep(r, length(r)))))
    jj <- unlist(lapply(pats, function(P) apply(P$R, 1, function(r) rep(r, each = length(r)))))
    Dm <- Matrix::sparseMatrix(ii, jj, x = seq_along(ii), dims = c(N, N), repr = "C")
    ord <- Dm@x; Dm@x <- numeric(length(ord))
    setD <- function(Delta) {
      v <- unlist(lapply(pats, function(P) rep(as.vector(chol2inv(chol(Delta[P$o, P$o, drop = FALSE]))), length(P$js))))
      Dm@x <- v[ord]; Dm }
  }
  Ct <- Matrix::t(C)
  tp2 <- if (q2) .tau_prior(pr, q2, d$Z2, y, "normal"); tp3 <- if (q3) .tau_prior(pr, q3, d$Z3, y, "normal")
  dtype <- if (pr$tau == "huangwand") "huangwand" else "invwishart"
  dnu <- if (!is.null(pr$hw_df)) pr$hw_df else 2; dA <- rep(if (!is.null(pr$hw_scale)) pr$hw_scale else stats::sd(y), Tn)
  draw_T <- function(U, q, nU, tp, S, a) {
    if (tp$type == "uniform") return(matrix(1 / stats::rgamma(1, (nU - 1) / 2, sum(U^2) / 2), 1, 1))
    if (tp$type == "uniform_var") return(matrix(1 / stats::rgamma(1, (nU - 2) / 2, sum(U^2) / 2), 1, 1))
    if (tp$type == "huangwand") return(.riwish(tp$nu + q - 1 + nU, 2 * tp$nu * diag(1 / a, q) + crossprod(U)))
    .riwish(q + 1 + nU, S + crossprod(U))
  }
  draw_a <- function(Tm, nu, A) 1 / stats::rgamma(length(A), (nu + nrow(Tm)) / 2, nu * diag(chol2inv(chol(Tm))) + 1 / A^2)
  sig_draw <- function(ss, n) if (identical(pr$sigma, "uniform")) 1 / stats::rgamma(1, (n - 1) / 2, ss / 2)
    else if (identical(pr$sigma, "uniform_var")) 1 / stats::rgamma(1, (n - 2) / 2, ss / 2) else 1 / stats::rgamma(1, pr$sigma[1] + n / 2, pr$sigma[2] + ss / 2)
  # log-linear and AR(1) level-1 structures: Metropolis steps on an unconstrained vector v (alpha; log sigma^2
  # and atanh rho), with R1(v) the T x T level-1 covariance and lp1(v) the log prior density of v
  Cv <- s$C; tt <- abs(outer(seq_len(Tn), seq_len(Tn), "-"))
  lpr <- function(v) if (identical(pr$sigma, "uniform")) 0.5 * log(v) else if (identical(pr$sigma, "uniform_var")) log(v) else -pr$sigma[1] * log(v) - pr$sigma[2] / v
  asd <- if (!is.null(pr$alpha_sd)) pr$alpha_sd else 10
  R1 <- switch(struct, loglinear = function(v) diag(exp(drop(Cv %*% v)), Tn), ar1 = function(v) exp(v[1]) * tanh(v[2])^tt,
               heterogeneous = function(v) diag(exp(v), Tn), NULL)
  lp1 <- switch(struct, loglinear = function(v) -0.5 * sum(v^2) / asd^2, ar1 = function(v) lpr(exp(v[1])) + log1p(-tanh(v[2])^2),
                heterogeneous = function(v) sum(vapply(exp(v), lpr, 1)), NULL)
  nv <- switch(struct, loglinear = ncol(Cv), ar1 = 2L, heterogeneous = Tn, 0L)
  # tau of level 2 in log-Cholesky coordinates (log of the factor's diagonal, then its lower triangle), and its
  # log prior density in those coordinates (with the Jacobian, prod_i L_ii^(q - i + 2))
  T_of <- function(l) { Lm <- diag(exp(l[seq_len(q2)]), q2); if (q2 > 1) Lm[lower.tri(Lm)] <- l[-seq_len(q2)]; tcrossprod(Lm) }
  tl_of <- function(Tm) { Lm <- t(chol(Tm)); c(log(diag(Lm)), Lm[lower.tri(Lm)]) }
  lpT2 <- function(l, a) {
    ld <- l[seq_len(q2)]; Tm <- T_of(l); ldet <- 2 * sum(ld)
    if (tp2$type == "uniform") return(ld[1])
    if (tp2$type == "uniform_var") return(2 * ld[1])
    df <- if (tp2$type == "huangwand") tp2$nu + q2 - 1 else q2 + 1; S <- if (tp2$type == "huangwand") 2 * tp2$nu * diag(1 / a, q2) else ps$S2
    -(df + q2 + 1) / 2 * ldet - 0.5 * sum(diag(S %*% chol2inv(chol(Tm)))) + sum((q2 - seq_len(q2) + 2) * ld) }
  npar1 <- switch(struct, unrestricted = Tn * (Tn + 1) / 2, heterogeneous = Tn, homogeneous = 1, loglinear = ncol(Cv), ar1 = 2)
  nkeep <- floor(st$iter / st$thin); out <- vector("list", st$chains); uout <- vector("list", st$chains)
  ukeep_every <- max(1L, ceiling(nkeep * st$chains / max(1, st$keep_u)))
  P0 <- Matrix::Diagonal(p, 1 / pr$gamma_sd^2)
  nocc <- tabulate(occ, Tn)
  for (ch in seq_len(st$chains)) {
    set.seed(st$seed + ch)
    sc <- stats::runif(1, 0.5, 1.5)
    Delta <- if (struct == "unrestricted") ps$Delta * sc else NULL
    s2t <- if (struct %in% c("heterogeneous", "homogeneous")) rep(stats::var(y) * stats::runif(1, 0.3, 1), if (struct == "heterogeneous") Tn else 1) else NULL
    vv <- switch(struct, loglinear = c(log(stats::var(y) * stats::runif(1, 0.3, 1)), rep(0, ncol(Cv) - 1)),
                 ar1 = c(log(stats::var(y) * stats::runif(1, 0.3, 1)), atanh(0.2)), NULL)
    T2 <- if (q2) diag(stats::runif(q2, 0.2, 2), q2) * diag(ps$S2) else NULL
    T3 <- if (q3) diag(stats::runif(q3, 0.2, 2), q3) * diag(ps$S3) else NULL
    a2 <- if (q2 && tp2$type == "huangwand") tp2$A^2; a3 <- if (q3 && tp3$type == "huangwand") tp3$A^2
    ad <- if (struct == "unrestricted" && dtype == "huangwand") dA^2
    keep <- matrix(NA_real_, nkeep, p + npar1 + q2 * (q2 + 1) / 2 + q3 * (q3 + 1) / 2); ukeep <- matrix(NA_real_, 0, n2 + n3)
    L <- NULL; k <- 0; th <- NULL; step <- rep(0.3, max(nv, 1)); acc <- numeric(max(nv, 1)); nprop <- 0
    jcov <- NULL; jsc <- 2.38 / sqrt(nv + q2 * (q2 + 1) / 2); jacc <- 0; hist_w <- list()
    for (it in seq_len(st$warmup + st$iter)) {
      if (!is.null(th) && (struct %in% c("loglinear", "ar1") || (struct == "heterogeneous" && q2))) {
        # the level-1 variance parameters by random-walk Metropolis, one at a time, with the level-2 random
        # effects integrated out (given the fixed effects, tau and the level-3 effects). For the heterogeneous
        # structure this comes on top of the Gibbs draw below: sigma_t^2 and the level-2 variances trade off,
        # which the Gibbs draw given the random effects explores slowly
        r <- y - as.numeric(C[, c(seq_len(p), i3), drop = FALSE] %*% th[c(seq_len(p), i3)])
        SP <- lapply(pats, function(P) { E <- matrix(r[P$R], nrow(P$R)); crossprod(E) })
        AT <- if (q2) s$A %*% T2 %*% t(s$A) else 0
        mll <- function(v) { V <- AT + R1(v); sum(vapply(seq_along(pats), function(k) { o <- pats[[k]]$o
          R <- tryCatch(chol(V[o, o, drop = FALSE]), error = function(e) NULL); if (is.null(R)) return(-Inf)
          -0.5 * (length(pats[[k]]$js) * 2 * sum(log(diag(R))) + sum(chol2inv(R) * SP[[k]])) }, 1)) }
        if (struct == "heterogeneous") vv <- log(s2t)
        cur <- mll(vv) + lp1(vv); nprop <- nprop + 1
        for (t in seq_len(nv)) {
          v <- vv; v[t] <- vv[t] + step[t] * stats::rnorm(1); new <- mll(v) + lp1(v)
          if (is.finite(new) && log(stats::runif(1)) < new - cur) { vv <- v; cur <- new; acc[t] <- acc[t] + 1 }
        }
        if (struct == "heterogeneous") s2t <- exp(vv)
        if (it <= st$warmup && it %% 50 == 0) { step <- step * exp(acc / nprop - 0.44); acc[] <- 0; nprop <- 0 }
        if (q2) {
          # a joint move of the level-1 parameters and tau (log-Cholesky coordinates), still with the level-2
          # effects integrated out: the level-1 covariance and tau can trade off along a ridge (AR(1) errors
          # and a random intercept, say) that one-at-a-time moves cross slowly. Adaptive Metropolis during
          # warm-up (Haario, Saksman & Tamminen, 2001), then a fixed proposal.
          w0 <- c(vv, tl_of(T2)); lpT <- function(w) lpT2(w[nv + seq_along(w0[-seq_len(nv)])], a2)
          tgt <- function(w) { T2w <- T_of(w[-seq_len(nv)]); AT <<- s$A %*% T2w %*% t(s$A); mll(w[seq_len(nv)]) + lp1(w[seq_len(nv)]) + lpT(w) }
          cw <- tgt(w0)
          if (is.null(jcov)) jcov <- diag(0.01, length(w0))
          Rj <- chol(jcov)
          for (rep_ in 1:5) {   # five joint proposals a sweep: each costs one small factorization per missing-data pattern
            prop <- w0 + jsc * drop(stats::rnorm(length(w0)) %*% Rj)
            nw <- tgt(prop)
            if (is.finite(nw) && log(stats::runif(1)) < nw - cw) { w0 <- prop; cw <- nw; jacc <- jacc + 0.2 }
          }
          vv <- w0[seq_len(nv)]; T2 <- T_of(w0[-seq_len(nv)]); if (struct == "heterogeneous") s2t <- exp(vv)
          if (it <= st$warmup) { hist_w[[length(hist_w) + 1]] <- w0
            if (it %% 100 == 0 && length(hist_w) >= 100) { H <- do.call(rbind, hist_w); jcov <- stats::cov(H) + diag(1e-6, ncol(H))
              jsc <- jsc * exp(jacc / 100 - 0.25) }
            if (it %% 100 == 0) jacc <- 0 }
        }
      }
      D <- switch(struct, unrestricted = setD(Delta), ar1 = setD(R1(vv)), loglinear = Matrix::Diagonal(x = 1 / exp(drop(Cv %*% vv))[occ]),
                  Matrix::Diagonal(x = 1 / (if (struct == "heterogeneous") s2t[occ] else rep(s2t, N))))
      DC <- D %*% C
      Pm <- Matrix::bdiag(c(list(P0), if (q2) list(kronecker(Matrix::Matrix(solve(T2)), Matrix::Diagonal(J))),
                            if (q3) list(kronecker(Matrix::Matrix(solve(T3)), Matrix::Diagonal(K)))))
      Q <- Matrix::forceSymmetric(Matrix::crossprod(C, DC) + Pm)
      rhs <- drop(as.matrix(Matrix::crossprod(DC, y)))
      L <- if (is.null(L)) Matrix::Cholesky(Q, LDL = FALSE, perm = TRUE) else Matrix::update(L, Q)
      mu <- as.numeric(Matrix::solve(L, rhs, system = "A"))
      th <- mu + as.numeric(Matrix::solve(L, Matrix::solve(L, stats::rnorm(m), system = "Lt"), system = "Pt"))
      e <- y - as.numeric(C %*% th)
      if (struct == "unrestricted") {
        E <- matrix(0, J, Tn)
        for (P in pats) {
          Eo <- matrix(e[P$R], nrow(P$R)); E[P$js, P$o] <- Eo
          if (length(P$m)) {
            Doo <- Delta[P$o, P$o, drop = FALSE]; Dmo <- Delta[P$m, P$o, drop = FALSE]
            B <- Dmo %*% chol2inv(chol(Doo)); Vc <- Delta[P$m, P$m, drop = FALSE] - B %*% t(Dmo)
            Rc <- chol((Vc + t(Vc)) / 2)
            E[P$js, P$m] <- Eo %*% t(B) + matrix(stats::rnorm(length(P$js) * length(P$m)), length(P$js)) %*% Rc
          }
        }
        S <- crossprod(E)
        Delta <- if (dtype == "huangwand") .riwish(dnu + Tn - 1 + J, 2 * dnu * diag(1 / ad, Tn) + S) else .riwish(Tn + 1 + J, ps$Delta + S)
        if (dtype == "huangwand") ad <- draw_a(Delta, dnu, dA)
      } else if (struct == "heterogeneous") {
        ss <- vapply(seq_len(Tn), function(t) sum(e[occ == t]^2), 1)
        s2t <- vapply(seq_len(Tn), function(t) sig_draw(ss[t], nocc[t]), 1)
      } else if (struct == "homogeneous") s2t <- sig_draw(sum(e^2), N)
      if (q2) { T2 <- draw_T(matrix(th[i2], J, q2), q2, J, tp2, ps$S2, a2); if (tp2$type == "huangwand") a2 <- draw_a(T2, tp2$nu, tp2$A) }
      if (q3) { T3 <- draw_T(matrix(th[i3], K, q3), q3, K, tp3, ps$S3, a3); if (tp3$type == "huangwand") a3 <- draw_a(T3, tp3$nu, tp3$A) }
      if (it > st$warmup && (it - st$warmup) %% st$thin == 0) {
        k <- k + 1
        keep[k, ] <- c(th[seq_len(p)], switch(struct, unrestricted = Delta[lower.tri(Delta, TRUE)], loglinear = vv, ar1 = c(exp(vv[1]), tanh(vv[2])), s2t),
                       if (q2) T2[lower.tri(T2, TRUE)], if (q3) T3[lower.tri(T3, TRUE)])
        if (k %% ukeep_every == 0) ukeep <- rbind(ukeep, th[c(i2, i3)])
      }
    }
    out[[ch]] <- keep; uout[[ch]] <- ukeep
  }
  lab <- if (length(spec$settings$hmlm$occasion) > 1) toupper(spec$settings$hmlm$occasion) else paste0("T", seq_len(Tn))
  ij <- which(lower.tri(diag(Tn), TRUE), arr.ind = TRUE)
  l1 <- switch(struct, unrestricted = paste0("delta[", lab[ij[, 1]], ",", lab[ij[, 2]], "]"), heterogeneous = paste0("sigma2[", lab, "]"), homogeneous = "sigma2",
               loglinear = paste0("alpha[", colnames(Cv), "]"), ar1 = c("sigma2", "rho"))
  list(draws = out, u = uout, u_every = ukeep_every, l1_names = l1, occasion_labels = lab, occ = occ, A = s$A, C = Cv)
}

# Unit-level (marginal) log-likelihood of a Bayesian HMLM fit: each person's (HMLM) or each level-3
# unit's (HMLM2) observed outcomes, with all random effects integrated out, at each of up to
# max_draws kept draws: y ~ N(X gamma, V) with V = Delta[o, o] (unrestricted) or
# A_o T A_o' + diag(sigma_t^2) (heterogeneous; sigma^2 I when homogeneous) for each person, plus
# Z3 T3 Z3' across the persons of a level-3 unit. Closed form, so exact.
.bayes_loglik_hmlm <- function(fit, max_draws = 1000) {
  d <- fit$design; hm <- fit$hmlm; y <- d$y; X <- d$X; p <- ncol(X); occ <- hm$occ; Tn <- length(hm$occasion_labels)
  q2 <- ncol(d$Z2); q3 <- ncol(d$Z3); three <- q3 > 0
  all <- do.call(rbind, fit$draws); S <- nrow(all); sel <- unique(round(seq(1, S, length.out = min(S, max_draws))))
  sym <- function(v, q) { M <- matrix(0, q, q); M[lower.tri(M, TRUE)] <- v; M + t(M) - diag(diag(M), q) }
  cn <- colnames(all); ic <- function(pre) which(startsWith(cn, pre))
  top <- if (three) d$g3 else d$g2; units <- split(seq_along(y), top)
  # persons of each top unit, with their records in occasion order
  t(vapply(sel, function(s) {
    g <- all[s, seq_len(p)]
    Dl <- switch(hm$structure, unrestricted = sym(all[s, ic("delta[")], Tn),
                 { R1 <- switch(hm$structure, heterogeneous = diag(all[s, ic("sigma2[")], Tn), homogeneous = diag(all[s, "sigma2"], Tn),
                                loglinear = diag(exp(drop(hm$C %*% all[s, ic("alpha[")])), Tn),
                                ar1 = all[s, "sigma2"] * all[s, "rho"]^abs(outer(seq_len(Tn), seq_len(Tn), "-")))
                   T2 <- if (q2) sym(all[s, ic("tau2[")], q2) else matrix(0, 0, 0)
                   R1 + if (q2) hm$A %*% T2 %*% t(hm$A) else 0 })
    T3 <- if (three) sym(all[s, ic("tau3[")], q3) else NULL
    e <- y - drop(X %*% g)
    vapply(units, function(i) {
      V <- Dl[occ[i], occ[i], drop = FALSE] * outer(d$g2[i], d$g2[i], "==")
      if (three) V <- V + d$Z3[i, , drop = FALSE] %*% T3 %*% t(d$Z3[i, , drop = FALSE])
      R <- chol(V); z <- backsolve(R, e[i], transpose = TRUE)
      -0.5 * (length(i) * log(2 * pi) + 2 * sum(log(diag(R))) + sum(z^2)) }, 1)
  }, numeric(length(units))))
}

# engine = "rust": the same sampler in Rust (src/rust/src/hmlm.rs), one chain per thread. Given the
# variances, the fixed effects and the level-3 effects are drawn with the level-2 effects integrated out
# (persons are independent given the level-1 covariance), and then each person's level-2 effects: the
# same joint distribution as the R version's single sparse draw. Starting values are drawn as in R.
.run_gibbs_hmlm_rs <- function(spec, d, st, pr, ps) {
  s <- .hm_setup(spec); struct <- s$structure
  y <- d$y; X <- d$X; N <- length(y); p <- ncol(X); Tn <- s$Tn; occ <- s$occ
  q2 <- ncol(d$Z2); q3 <- ncol(d$Z3); J <- d$J; K <- d$K
  tp2 <- if (q2) .tau_prior(pr, q2, d$Z2, y, "normal"); tp3 <- if (q3) .tau_prior(pr, q3, d$Z3, y, "normal")
  dhw <- pr$tau == "huangwand"
  dnu <- if (!is.null(pr$hw_df)) pr$hw_df else 2; dA <- rep(if (!is.null(pr$hw_scale)) pr$hw_scale else stats::sd(y), Tn)
  Cv <- s$C; if (is.null(Cv)) Cv <- matrix(0, Tn, 0)
  asd <- if (!is.null(pr$alpha_sd)) pr$alpha_sd else 10
  npar1 <- switch(struct, unrestricted = Tn * (Tn + 1) / 2, heterogeneous = Tn, homogeneous = 1, loglinear = ncol(Cv), ar1 = 2)
  nkeep <- floor(st$iter / st$thin); ukeep_every <- max(1L, ceiling(nkeep * st$chains / max(1, st$keep_u)))
  ini <- lapply(seq_len(st$chains), function(ch) {
    set.seed(st$seed + ch)
    sc <- stats::runif(1, 0.5, 1.5)
    Delta <- if (struct == "unrestricted") ps$Delta * sc else numeric(0)
    s2t <- if (struct %in% c("heterogeneous", "homogeneous")) rep(stats::var(y) * stats::runif(1, 0.3, 1), if (struct == "heterogeneous") Tn else 1) else numeric(0)
    vv <- switch(struct, loglinear = c(log(stats::var(y) * stats::runif(1, 0.3, 1)), rep(0, ncol(Cv) - 1)),
                 ar1 = c(log(stats::var(y) * stats::runif(1, 0.3, 1)), atanh(0.2)), heterogeneous = log(s2t), numeric(0))
    T2 <- if (q2) diag(stats::runif(q2, 0.2, 2), q2) * diag(ps$S2) else numeric(0)
    T3 <- if (q3) diag(stats::runif(q3, 0.2, 2), q3) * diag(ps$S3) else numeric(0)
    list(seed = floor(stats::runif(2) * 2^32), Delta = as.numeric(Delta), s2t = s2t, vv = vv, T2 = as.numeric(T2), T3 = as.numeric(T3))
  })
  cat_ <- function(nm) as.numeric(unlist(lapply(ini, `[[`, nm)))
  code <- function(tp) if (is.null(tp)) -1L else match(tp$type, c("uniform", "uniform_var", "invwishart", "huangwand")) - 1L
  tpa <- function(tp, S) list(s = if (!is.null(tp) && tp$type == "invwishart") as.numeric(S) else numeric(0),
                              nu = if (!is.null(tp) && tp$type == "huangwand") as.numeric(tp$nu) else 0,
                              a2 = if (!is.null(tp) && tp$type == "huangwand") as.numeric(tp$A^2) else numeric(0))
  t2a <- tpa(tp2, ps$S2); t3a <- tpa(tp3, ps$S3)
  sig <- if (identical(pr$sigma, "uniform")) 0L else if (identical(pr$sigma, "uniform_var")) 1L else 2L
  sab <- if (sig == 2L) as.numeric(pr$sigma) else numeric(0)
  sc_ <- match(struct, c("unrestricted", "heterogeneous", "homogeneous", "loglinear", "ar1")) - 1L
  r <- .Call("wrap__rs_hmlm_run", sc_, as.numeric(y), as.numeric(X), as.integer(p), as.numeric(d$Z2), as.integer(q2),
             as.numeric(if (q3) d$Z3 else numeric(0)), as.integer(q3), as.integer(occ - 1L), as.integer(Tn),
             as.integer(d$g2 - 1L), as.integer(J), if (q3) as.integer(d$g3 - 1L) else integer(0), as.integer(if (q3) K else 0L),
             as.numeric(Cv), as.integer(ncol(Cv)), 1 / pr$gamma_sd^2, sig, sab,
             code(tp2), t2a$s, t2a$nu, t2a$a2, code(tp3), t3a$s, t3a$nu, t3a$a2,
             dhw, dnu, if (dhw) dA^2 else numeric(0), if (struct == "unrestricted" && !dhw) as.numeric(ps$Delta) else numeric(0), asd,
             as.integer(st$warmup), as.integer(st$iter), as.integer(st$thin), as.integer(ukeep_every),
             cat_("seed"), cat_("Delta"), cat_("s2t"), cat_("vv"), cat_("T2"), cat_("T3"), .cores(), PACKAGE = "hlmsteps")
  lab <- if (length(spec$settings$hmlm$occasion) > 1) toupper(spec$settings$hmlm$occasion) else paste0("T", seq_len(Tn))
  ij <- which(lower.tri(diag(Tn), TRUE), arr.ind = TRUE)
  l1 <- switch(struct, unrestricted = paste0("delta[", lab[ij[, 1]], ",", lab[ij[, 2]], "]"), heterogeneous = paste0("sigma2[", lab, "]"), homogeneous = "sigma2",
               loglinear = paste0("alpha[", colnames(Cv), "]"), ar1 = c("sigma2", "rho"))
  acc <- do.call(rbind, lapply(r$accept, function(a) stats::setNames(a, c("level1", "joint"))))
  list(draws = r$draws, u = r$u, u_every = ukeep_every, l1_names = l1, occasion_labels = lab, occ = occ, A = s$A, C = s$C,
       chain_seconds = r$seconds, accept = acc)
}
