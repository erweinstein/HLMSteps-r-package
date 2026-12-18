# Bayesian HCM3 and HLMHCM models (Nov 22): three classifications of random effects.
#
#   HCM3:   row effects, column effects (which can carry over, "cumulative"), cluster effects;
#   HLMHCM: level-2 effects (e.g. students), row effects, column effects.
#
# The same factor list as the ML fits (.xc_fit): y = X gamma + sum_f Z_f u_f + e, with
# u_f ~ N(0, T_f (x) I_Uf) and the Z_f sparse (any pattern of nesting or crossing). A blocked Gibbs
# sampler in R:
#  1. gamma and every u_f jointly, given the variances: precision C' W C + bdiag(P0, T_f^-1 (x) I_Uf),
#     C = [X, Z_1, ..., Z_F], W = I / sigma^2 (normal) or the Polya-Gamma draws (Bernoulli, binomial),
#     one sparse Cholesky factor, its pattern found once;
#  2. sigma^2 (normal);
#  3. each T_f (and its Huang-Wand auxiliaries) as in the two- and three-level models.
# Priors as bayes_priors(), with each T_f's inverse-Wishart scale the diagonal of its ML (PQL) estimate.
.run_bayes_xc <- function(spec, cumulative = FALSE, time = NULL) {
  st <- spec$settings$bayes; pr <- st$priors; fam <- spec$settings$family; if (is.null(fam)) fam <- "normal"
  logit <- fam %in% c("bernoulli", "binomial")
  hh <- identical(spec$data$levels, "hlmhcm"); is_mm <- identical(spec$data$levels, "mm")
  t0 <- Sys.time()
  b <- if (is_mm) .mm_build(spec) else if (hh) .hh_build(spec) else .h3_build(spec)
  ord <- if (is.null(time) || hh || is_mm) seq_len(b$n) else b$d[[time]]
  m <- function(z) if (length(z)) do.call(cbind, z) else matrix(0, b$n, 0)
  fz <- function(z, u, U, cum) list(Z = .h3_zfac(m(z), u, U, b$rid, ord, cum), q = length(z), U = U, cov = m(z), names = names(z))
  # (multiple-membership models, Dec 5: the member units and the second classification)
  facs <- if (is_mm) b$facs else if (hh) list(level2 = fz(b$ze, b$g2, b$J2, FALSE), row = fz(b$zb, b$rid, b$R, FALSE), col = fz(b$zc, b$cid, b$C, FALSE))
          else list(row = fz(b$zr, b$rid, b$R, FALSE), col = fz(b$zc, b$cid, b$C, cumulative), clus = fz(b$zd, b$lid, b$L, cumulative))
  pfx <- if (is_mm) c(members = paste0("tau_", tolower(spec$data$label), "["), clusters = paste0("tau_", tolower(.or(spec$data$id2, "c")), "["),
                      stats::setNames(paste0("tau_", tolower(names(spec$data$more)), "["), names(spec$data$more)))[names(facs)]
         else if (hh) c(level2 = "tau2[", row = "tau_row[", col = "tau_col[") else c(row = "tau_row[", col = "tau_col[", clus = "tau_clus[")
  keepf <- vapply(facs, `[[`, 1, "q") > 0
  if (!any(keepf)) stop("the model has no random effects")
  facs <- facs[keepf]; pfx <- pfx[keepf]
  y <- b$y; X <- b$X; N <- length(y); p <- ncol(X)
  nt <- if (fam == "binomial") { if (is.null(spec$settings$trials)) stop("binomial outcomes need trials") ; b$d[[spec$settings$trials]] } else rep(1, N)
  kap <- if (logit) y - nt / 2 else numeric(N)
  # prior scales from the ML (PQL) fit
  ml <- NULL
  if (is.null(pr$tau_scale)) {
    sp <- spec; sp$settings$bayes <- NULL; if (identical(sp$settings$family, "normal")) sp$settings$family <- NULL
    ml <- tryCatch(if (is_mm) run_mm(sp, lrt = FALSE) else run_crossed(sp, "ML", cumulative = cumulative, time = time), error = function(e) NULL)
  }
  mlT <- if (is.null(ml)) NULL else if (is_mm) c(list(members = ml$tau_members, clusters = ml$tau_clusters), ml$tau_more) else if (hh) list(level2 = ml$tau, row = ml$omega, col = ml$delta) else list(row = ml$tau_row, col = ml$tau_col, clus = ml$tau_clus)
  S <- lapply(names(facs), function(f) { q <- facs[[f]]$q
    v <- if (!is.null(pr$tau_scale)) rep(pr$tau_scale, q) else if (!is.null(mlT[[f]]) && length(mlT[[f]])) pmax(diag(as.matrix(mlT[[f]])), 1e-4 * stats::var(y)) else rep(stats::var(y) / 4, q)
    diag(v, q) }); names(S) <- names(facs)
  tps <- lapply(facs, function(f) .tau_prior(pr, f$q, f$cov, y, fam))
  draw_T <- function(U, q, nU, tp, S, a) {
    if (tp$type == "uniform") return(matrix(1 / stats::rgamma(1, (nU - 1) / 2, sum(U^2) / 2), 1, 1))
    if (tp$type == "uniform_var") return(matrix(1 / stats::rgamma(1, (nU - 2) / 2, sum(U^2) / 2), 1, 1))
    if (tp$type == "huangwand") return(.riwish(tp$nu + q - 1 + nU, 2 * tp$nu * diag(1 / a, q) + crossprod(U)))
    .riwish(q + 1 + nU, S + crossprod(U))
  }
  draw_a <- function(Tm, tp) { if (tp$type != "huangwand") return(NULL)
    1 / stats::rgamma(length(tp$A), (tp$nu + nrow(Tm)) / 2, tp$nu * diag(chol2inv(chol(Tm))) + 1 / tp$A^2) }
  Zall <- do.call(cbind, lapply(facs, `[[`, "Z"))
  C <- cbind(Matrix::Matrix(X, sparse = TRUE), Zall); Ct <- Matrix::t(C); mm <- ncol(C)
  nf <- vapply(facs, function(f) f$q * f$U, 1); idx <- split(p + seq_len(sum(nf)), rep(seq_along(facs), nf))
  if (!logit) { CtC <- Matrix::crossprod(C); Cty <- drop(as.matrix(Matrix::crossprod(C, y))) } else Ctk <- drop(as.matrix(Ct %*% kap))
  nkeep <- floor(st$iter / st$thin); ukeep_every <- max(1L, ceiling(nkeep * st$chains / max(1, st$keep_u)))
  ntau <- sum(vapply(facs, function(f) f$q * (f$q + 1) / 2, 1))
  g0 <- if (logit) tryCatch(stats::glm.fit(X, cbind(y, nt - y), family = stats::binomial())$coefficients, error = function(e) rep(0, p)) else rep(0, p)
  g0[!is.finite(g0)] <- 0
  out <- vector("list", st$chains); uout <- vector("list", st$chains); accl <- vector("list", st$chains); rbout <- vector("list", st$chains)
  engine <- if (identical(st$engine, "gibbs") || (identical(st$engine, "auto") && !.use_rust())) "gibbs" else "rust"
  if (engine == "rust") {
    # the same sampler in Rust (src/rust/src/xc.rs); starting values drawn as below
    ini <- lapply(seq_len(st$chains), function(ch) {
      set.seed(st$seed + ch)
      s2 <- if (logit) 1 else stats::var(y) * stats::runif(1, 0.3, 1)
      Ts <- lapply(names(facs), function(f) diag(stats::runif(facs[[f]]$q, 0.2, 2), facs[[f]]$q) * diag(S[[f]]))
      list(seed = floor(stats::runif(2) * 2^32), s2 = s2, T = unlist(lapply(Ts, as.numeric)),
           a = unlist(lapply(tps, function(tp) if (tp$type == "huangwand") tp$A^2)))
    })
    cat_ <- function(nm) as.numeric(unlist(lapply(ini, `[[`, nm)))
    code <- vapply(tps, function(tp) match(tp$type, c("uniform", "uniform_var", "invwishart", "huangwand")) - 1L, 1L)
    sig <- if (logit || identical(pr$sigma, "uniform")) 0L else if (identical(pr$sigma, "uniform_var")) 1L else 2L
    tr <- Matrix::mat2triplet(C, uniqT = TRUE)
    r <- .Call("wrap__rs_xc_run", logit, as.numeric(y), as.integer(nt), as.numeric(kap), as.integer(p),
               as.integer(tr$i - 1L), as.integer(tr$j - 1L), as.numeric(tr$x), as.integer(mm), rep_len(1 / pr$gamma_sd^2, p),
               as.integer(vapply(facs, `[[`, 1, "q")), as.integer(vapply(facs, `[[`, 1, "U")), sig, if (sig == 2L) as.numeric(pr$sigma) else numeric(0),
               as.integer(code), as.numeric(unlist(lapply(seq_along(facs), function(f) if (code[f] == 2L) as.numeric(S[[f]])))),
               as.numeric(vapply(tps, function(tp) if (tp$type == "huangwand") as.numeric(tp$nu) else 0, 1)),
               as.numeric(unlist(lapply(tps, function(tp) if (tp$type == "huangwand") tp$A^2))),
               isTRUE(st$interweave), as.integer(st$warmup), as.integer(st$iter), as.integer(st$thin), as.integer(ukeep_every),
               cat_("seed"), cat_("s2"), cat_("T"), cat_("a"), rep(drop(X %*% g0), st$chains), .cores(), PACKAGE = "hlmsteps")
    out <- r$draws; uout <- r$u; rbout <- r$rb; accl <- lapply(r$accept, function(a) stats::setNames(a, names(facs)))
  } else for (ch in seq_len(st$chains)) {
    set.seed(st$seed + ch)
    s2 <- if (logit) 1 else stats::var(y) * stats::runif(1, 0.3, 1)
    Ts <- lapply(names(facs), function(f) diag(stats::runif(facs[[f]]$q, 0.2, 2), facs[[f]]$q) * diag(S[[f]]))
    as_ <- lapply(tps, function(tp) if (tp$type == "huangwand") tp$A^2)
    keep <- matrix(NA_real_, nkeep, p + (!logit) + ntau); ukeep <- matrix(NA_real_, 0, sum(nf))
    L <- NULL; k <- 0; eta <- drop(X %*% g0); nacc_ <- nprop_ <- numeric(length(facs))
    rbk <- matrix(NA_real_, nkeep, 2 * p); Ep <- Matrix::sparseMatrix(i = seq_len(p), j = seq_len(p), x = 1, dims = c(mm, p))
    for (it in seq_len(st$warmup + st$iter)) {
      keepit <- it > st$warmup && (it - st$warmup) %% st$thin == 0
      P <- Matrix::bdiag(c(list(Matrix::Diagonal(p, 1 / pr$gamma_sd^2)),
                           lapply(seq_along(facs), function(f) kronecker(Matrix::Matrix(solve(Ts[[f]])), Matrix::Diagonal(facs[[f]]$U)))))
      if (logit) { om <- rpolyagamma(nt, eta); Q <- Matrix::forceSymmetric(Ct %*% (Matrix::Diagonal(x = om) %*% C) + P); rhs <- Ctk }
      else { Q <- Matrix::forceSymmetric(CtC / s2 + P); rhs <- Cty / s2 }
      L <- if (is.null(L)) Matrix::Cholesky(Q, LDL = FALSE, perm = TRUE) else Matrix::update(L, Q)
      mu <- as.numeric(Matrix::solve(L, rhs, system = "A"))
      # the fixed effects' conditional moments with the random effects integrated out (bayes_factors())
      if (keepit) rbk[k + 1L, ] <- c(mu[seq_len(p)], diag(as.matrix(Matrix::solve(L, Ep, system = "A"))[seq_len(p), , drop = FALSE]))
      th <- mu + as.numeric(Matrix::solve(L, Matrix::solve(L, stats::rnorm(mm), system = "Lt"), system = "Pt"))
      eta <- as.numeric(C %*% th)
      if (!logit) { ss <- sum((y - eta)^2)
        s2 <- if (identical(pr$sigma, "uniform")) 1 / stats::rgamma(1, (N - 1) / 2, ss / 2)
              else if (identical(pr$sigma, "uniform_var")) 1 / stats::rgamma(1, (N - 2) / 2, ss / 2) else 1 / stats::rgamma(1, pr$sigma[1] + N / 2, pr$sigma[2] + ss / 2) }
      if (isTRUE(st$interweave)) for (f in seq_along(facs)) {
        # ancillary (non-centered) update of T_f: with u_f = eta_f L_f' held at its standardized
        # value eta_f, the data are a linear regression on the entries of L_f (Gaussian given the
        # Polya-Gamma weights for a binary outcome), so propose L_f from that regression and accept by
        # the prior ratio (Yu & Meng, 2011, interweaving). Mixes the variance components across the
        # crossed classifications far better than the Gibbs draws alone.
        q <- facs[[f]]$q; U <- facs[[f]]$U; Zf <- facs[[f]]$Z; ii <- idx[[f]]
        L0 <- t(chol(Ts[[f]])); Uf <- matrix(th[ii], U, q); E <- Uf %*% t(solve(L0))
        lt <- which(lower.tri(diag(q), TRUE), arr.ind = TRUE)
        M <- vapply(seq_len(nrow(lt)), function(k) as.numeric(Zf[, (lt[k, 1] - 1) * U + seq_len(U), drop = FALSE] %*% E[, lt[k, 2]]), numeric(N))
        if (N == 1) M <- matrix(M, 1)
        rest <- eta - as.numeric(Zf %*% th[ii])
        if (logit) { w <- om; r <- kap / om - rest } else { w <- rep(1 / s2, N); r <- y - rest }
        Pm <- crossprod(M, M * w); Rp <- tryCatch(chol(Pm), error = function(e) NULL)
        if (!is.null(Rp)) {
          mu <- backsolve(Rp, backsolve(Rp, crossprod(M, w * r), transpose = TRUE))
          l1 <- drop(mu + backsolve(Rp, stats::rnorm(nrow(lt))))
          L1 <- matrix(0, q, q); L1[lt] <- l1
          lpT <- function(L) { Tm <- tcrossprod(L); tp <- tps[[f]]; ld <- 2 * sum(log(abs(diag(L))))
            jac <- sum((q - seq_len(q) + 1) * log(abs(diag(L))))
            if (tp$type == "uniform") return(-0.5 * ld + jac)
            if (tp$type == "uniform_var") return(jac)
            df <- if (tp$type == "huangwand") tp$nu + q - 1 else q + 1; Sc <- if (tp$type == "huangwand") 2 * tp$nu * diag(1 / as_[[f]], q) else S[[f]]
            Ti <- tryCatch(chol2inv(chol(Tm)), error = function(e) NULL); if (is.null(Ti)) return(-Inf)
            -(df + q + 1) / 2 * ld - 0.5 * sum(Sc * Ti) + jac }
          nprop_[f] <- nprop_[f] + 1
          if (all(abs(diag(L1)) > 1e-12) && log(stats::runif(1)) < lpT(L1) - lpT(L0)) {
            nacc_[f] <- nacc_[f] + 1; Ts[[f]] <- tcrossprod(L1); th[ii] <- as.numeric(E %*% t(L1)); eta <- rest + as.numeric(Zf %*% th[ii])
          }
        }
      }
      if (logit && isTRUE(st$interweave)) {
        # scale move (parameter expansion; as in the Rust sampler's scale_move): (theta, T_f) -> (c theta, c^2 T_f),
        # s = log c drawn by slice sampling from the posterior with the Polya-Gamma weights integrated out, times
        # the Jacobian c^(p + sum_f q_f (q_f + 1)) (the random effects' densities cancel the rest). For binary
        # outcomes with large random-effect variances the linear predictor's scale is weakly identified, and the
        # Gibbs draws move along it slowly.
        gg <- sum(th[seq_len(p)]^2) / pr$gamma_sd^2; jac <- p + sum(vapply(facs, function(f) f$q * (f$q + 1), 1))
        lpTT <- lapply(seq_along(facs), function(f) { tp <- tps[[f]]; q <- facs[[f]]$q; Tm <- Ts[[f]]
          ld <- as.numeric(determinant(Tm)$modulus); Ti <- chol2inv(chol(Tm))
          df <- if (tp$type == "huangwand") tp$nu + q - 1 else q + 1; Sc <- if (tp$type == "huangwand") 2 * tp$nu * diag(1 / as_[[f]], q) else S[[f]]
          function(s) { c2 <- exp(2 * s); l <- ld + q * 2 * s
            switch(tp$type, uniform = -0.5 * l, uniform_var = 0, -(df + q + 1) / 2 * l - 0.5 * sum(Sc * Ti) / c2) } })
        tgt <- function(sv) { e <- exp(sv) * eta; sum(y * e - nt * (pmax(e, 0) + log1p(exp(-abs(e))))) - 0.5 * exp(2 * sv) * gg + jac * sv +
          sum(vapply(lpTT, function(fn) fn(sv), 1)) }
        s0 <- 0; f0 <- tgt(s0); lev <- f0 - stats::rexp(1); wd <- 0.05; lo <- s0 - wd * stats::runif(1); hi <- lo + wd
        k_ <- 0; while (tgt(lo) > lev && k_ < 50) { lo <- lo - wd; k_ <- k_ + 1 }
        k_ <- 0; while (tgt(hi) > lev && k_ < 50) { hi <- hi + wd; k_ <- k_ + 1 }
        s1 <- s0; for (k_ in 1:100) { sv <- stats::runif(1, lo, hi); fv <- tgt(sv); if (is.finite(fv) && fv > lev) { s1 <- sv; break }; if (sv < s0) lo <- sv else hi <- sv }
        cc <- exp(s1); th <- th * cc; eta <- eta * cc; Ts <- lapply(Ts, function(Tm) Tm * cc^2)
      }
      for (f in seq_along(facs)) {
        Ts[[f]] <- draw_T(matrix(th[idx[[f]]], facs[[f]]$U, facs[[f]]$q), facs[[f]]$q, facs[[f]]$U, tps[[f]], S[[f]], as_[[f]])
        as_[[f]] <- draw_a(Ts[[f]], tps[[f]])
      }
      if (keepit) {
        k <- k + 1
        keep[k, ] <- c(th[seq_len(p)], if (!logit) s2, unlist(lapply(Ts, function(Tm) Tm[lower.tri(Tm, TRUE)])))
        if (k %% ukeep_every == 0) ukeep <- rbind(ukeep, th[-seq_len(p)])
      }
    }
    out[[ch]] <- keep; uout[[ch]] <- ukeep; rbout[[ch]] <- rbk; accl[[ch]] <- stats::setNames(nacc_ / pmax(nprop_, 1), names(facs))
  }
  ltlab <- function(lab) { q <- length(lab); ij <- which(lower.tri(diag(q), TRUE), arr.ind = TRUE); paste0(lab[ij[, 1]], ",", lab[ij[, 2]]) }
  nm <- c(colnames(X), if (!logit) "sigma2", unlist(lapply(names(facs), function(f) paste0(pfx[[f]], ltlab(facs[[f]]$names), "]"))))
  draws <- lapply(out, function(x) { colnames(x) <- nm; x })
  all <- do.call(rbind, draws)
  summ <- data.frame(parameter = nm, mean = colMeans(all), sd = apply(all, 2, stats::sd),
                     lower = apply(all, 2, stats::quantile, 0.025), median = apply(all, 2, stats::median), upper = apply(all, 2, stats::quantile, 0.975),
                     rhat = vapply(seq_along(nm), function(k) .rhat(lapply(draws, function(x) x[, k])), 1),
                     ess = vapply(seq_along(nm), function(k) .ess(lapply(draws, function(x) x[, k])), 1),
                     ess_tail = vapply(seq_along(nm), function(k) .ess_tail(lapply(draws, function(x) x[, k])), 1), row.names = NULL)
  fx <- summ[seq_len(p), ]; fx$label <- colnames(X)
  fx$p_sign <- vapply(seq_len(p), function(k) { v <- all[, k]; min(mean(v > 0), mean(v < 0)) }, 1)
  mkT <- function(prefix, lab) { q <- length(lab); Tm <- matrix(0, q, q, dimnames = list(lab, lab)); r <- summ[startsWith(summ$parameter, prefix), ]
    ij <- which(lower.tri(Tm, TRUE), arr.ind = TRUE); Tm[ij] <- r$mean; Tm[ij[, 2:1, drop = FALSE]] <- r$mean; Tm }
  Tm <- lapply(names(facs), function(f) mkT(pfx[[f]], facs[[f]]$names)); names(Tm) <- names(facs)
  e0 <- matrix(0, 0, 0)
  fit <- list(spec = spec, build = b, gamma = stats::setNames(fx$mean, colnames(X)), vcov = stats::cov(all[, seq_len(p), drop = FALSE]),
              sigma2 = if (!logit) summ$mean[summ$parameter == "sigma2"] else NA, tau2 = e0, tau3 = e0,
              method = "Bayes", engine = engine, family = fam, n = N, J = NA, K = NA,
              summary = summ, fixed = fx, draws = draws, priors = pr, prior_scale = S, ml = ml, settings = st,
              seconds = as.numeric(Sys.time() - t0, units = "secs"), u_draws = uout, u_every = ukeep_every, rb = rbout, accept = if (isTRUE(st$interweave)) do.call(rbind, accl),
              chain_seconds = if (engine == "rust") r$seconds,
              design = list(X = X, Z2 = matrix(0, N, 0), Z3 = matrix(0, N, 0), y = y, Zall = Zall, J = 0, K = 0),
              trials = if (fam == "binomial") nt else NULL, crossed = TRUE, xc = if (is_mm) "mm" else if (hh) "hlmhcm" else "hcm3", tau_prefix = unname(pfx),
              df = tryCatch(if (is_mm) b$df else if (hh) .hh_df(b) else .h3_df(b), error = function(e) rep(NA, p)), cumulative = cumulative)
  if (is_mm) { fit$tau_members <- Tm$members; fit$tau_clusters <- Tm$clusters; fit$members <- b$U; fit$clusters <- b$K
    XL <- names(spec$data$more); if (length(XL)) { fit$tau_more <- Tm[intersect(XL, names(Tm))]; fit$more_units <- vapply(b$more, `[[`, 1, "U") } }
  else if (hh) { fit$tau <- Tm$level2; fit$omega <- Tm$row; fit$delta <- Tm$col; fit$n2 <- b$J2; fit$rows <- b$R; fit$cols <- b$C }
  else { fit$tau_row <- Tm$row; fit$tau_col <- Tm$col; fit$tau_clus <- Tm$clus; fit$rows <- b$R; fit$cols <- b$C; fit$clusters <- b$L }
  D <- spec$data; uid <- function(v) unique(b$d[[v]])
  ids <- if (is_mm) c(list(members = b$member_ids, clusters = b$cluster_ids), lapply(b$more, `[[`, "ids")) else if (hh) list(level2 = uid(D$id2), row = uid(D$row_id), col = uid(D$col_id)) else list(row = uid(D$row_id), col = uid(D$col_id), clus = uid(D$clus_id))
  fit$xc_facs <- lapply(names(facs), function(f) list(q = facs[[f]]$q, U = facs[[f]]$U, names = facs[[f]]$names, ids = ids[[f]])); names(fit$xc_facs) <- names(facs)
  class(fit) <- "hlm_bayes_fit"
  fit
}

# posterior summaries of one classification's random effects (residuals() of an HCM3 or HLMHCM fit)
.bayes_xc_resid <- function(object, level) {
  fs <- object$xc_facs
  if (!is.character(level) || !level %in% names(fs)) stop("level: one of ", paste0('"', names(fs), '"', collapse = ", "), " for this model")
  U <- do.call(rbind, object$u_draws); if (is.null(U) || !nrow(U)) stop("no random-effect draws were kept")
  off <- sum(vapply(fs[seq_len(match(level, names(fs)) - 1)], function(f) f$q * f$U, 1)); f <- fs[[level]]
  out <- data.frame(ID = f$ids)
  for (a in seq_len(f$q)) {
    M <- U[, off + (a - 1) * f$U + seq_len(f$U), drop = FALSE]; nm <- toupper(gsub("[^A-Za-z0-9]", "", f$names[a]))
    out[[paste0("EB", nm)]] <- colMeans(M); out[[paste0("SD", nm)]] <- apply(M, 2, stats::sd)
    out[[paste0("LO", nm)]] <- apply(M, 2, stats::quantile, 0.025); out[[paste0("HI", nm)]] <- apply(M, 2, stats::quantile, 0.975)
  }
  out
}
