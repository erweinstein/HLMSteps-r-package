# Unit-by-unit OLS regressions: used for reliabilities, variance-component
# chi-square tests and the OLS columns of the residual file (two-level models).
#
# For each level-2 unit with "sufficient data" (its level-1 regression on the
# randomly varying coefficients can be estimated, i.e. full rank), HLM regresses
# the outcome, minus the contributions of the non-random coefficients (taken as
# known), on the randomly varying level-1 predictors.

.unit_ols <- function(fit) {
  b <- fit$build; spec <- fit$spec; st <- b$st
  P <- .P(spec)
  rand <- colnames(b$Z2)
  nonr_cols <- st$l1 %in% setdiff(P, rand)
  ystar <- b$y - if (any(nonr_cols)) drop(b$X[, nonr_cols, drop = FALSE] %*% fit$gamma[nonr_cols]) else 0
  Z <- b$Z2; q <- ncol(Z)
  # with level-2 sampling weights Z was scaled by 1/sqrt(w2); the unit OLS
  # regressions use the unscaled Z, and reliabilities compare tau / w2 with V
  w2 <- if (!is.null(b$weights)) b$weights$w2 else rep(1, max(b$g2))
  if (!is.null(b$weights)) Z <- Z * sqrt(w2[b$g2])
  idx <- split(seq_along(b$y), b$g2)
  J <- length(idx)
  beta <- matrix(NA_real_, J, q, dimnames = list(NULL, rand))
  Vdiag <- matrix(NA_real_, J, q, dimnames = list(NULL, rand))
  Vfull <- vector("list", J)
  suff <- logical(J); nj <- integer(J); ssr <- rep(NA_real_, J)
  if (q && .use_rust()) {
    wv <- if (!is.null(fit$hetero)) 1 / fit$hetero$sigma2_i else rep(1 / fit$sigma2, length(b$y))
    rr <- .unit_wls_rs(Z, wv, ystar, idx); suff <- rr$suff; nj <- lengths(idx)
    beta[suff, ] <- rr$beta[suff, ]; Vdiag[suff, ] <- rr$Vdiag[suff, ]; ssr[suff] <- rr$ssr[suff]; Vfull[suff] <- rr$V[suff]
  } else for (j in seq_len(J)) {
    i <- idx[[j]]; Zj <- Z[i, , drop = FALSE]; nj[j] <- length(i)
    wj <- if (!is.null(fit$hetero)) 1 / fit$hetero$sigma2_i[i] else rep(1 / fit$sigma2, length(i))
    ZZ <- crossprod(Zj, Zj * wj)
    ok <- length(i) >= q && qr(Zj)$rank == q
    if (!ok) next
    suff[j] <- TRUE
    bj <- solve(ZZ, crossprod(Zj, wj * ystar[i]))
    beta[j, ] <- bj
    Vj <- solve(ZZ)
    Vfull[[j]] <- Vj; Vdiag[j, ] <- diag(Vj)
    ssr[j] <- sum((ystar[i] - Zj %*% bj)^2)
  }
  # fitted values of each random coefficient from its level-2 equation
  fitted <- sapply(rand, function(p) {
    W <- b$W2[[p]]; cols <- st$l1 == p
    drop(W %*% fit$gamma[cols])
  })
  if (is.null(dim(fitted))) fitted <- matrix(fitted, nrow = J, dimnames = list(NULL, rand))
  tau <- diag(fit$tau2)
  rel <- vapply(seq_len(q), function(k) mean(tau[k] / (tau[k] + w2[suff] * Vdiag[suff, k])), 1)
  chi <- vapply(seq_len(q), function(k) sum((beta[suff, k] - fitted[suff, k])^2 / Vdiag[suff, k]), 1)
  chidf <- vapply(rand, function(p) sum(suff) - length(spec$l2[[p]]$preds) - .has_int(spec$l2[[p]]), 1)
  list(beta = beta, fitted = fitted, V = Vfull, Vdiag = Vdiag, suff = suff, nj = nj, ssr = ssr,
       reliability = stats::setNames(rel, rand), chisq = stats::setNames(chi, rand),
       chisq_df = stats::setNames(chidf, rand), n_suff = sum(suff))
}

# Three-level models. For each level-2 unit with sufficient data, OLS estimates
# of its randomly varying level-1 coefficients (non-random ones taken as known).
# For each level-3 unit, a GLS estimate of its level-2 coefficients from those
# OLS estimates, with covariance T_pi + V_jk. Chi-square tests compare the OLS
# estimates with the level-3 unit's GLS fit (level 2), and the GLS estimates
# with the level-3 model's fitted values (level 3). These reproduce HLM3's
# reliabilities and chi-squares exactly (to its convergence).
.unit_ols3 <- function(fit) {
  b <- fit$build; spec <- fit$spec; st <- b$st
  rand2 <- colnames(b$Z2); q2 <- length(rand2)
  # a coefficient random at level 3 but not at level 2 is estimated in each
  # level-2 unit's regression too, with no level-2 variance (HLM3, checked on a
  # multinomial model Nov 14)
  l3only <- setdiff(unique(sub("/.*", "", colnames(b$Z3))), rand2)
  l3only <- l3only[vapply(l3only, function(p) any(st$l1 == p & st$l2 == "INTRCPT"), TRUE)]
  rand <- c(rand2, l3only); q <- length(rand)
  if (!q) return(NULL)
  Zx <- b$Z2
  # (with sampling weights its column is put on Z2's scale, X / sqrt(w2): it had been left
  # on X's, which rescaled each unit's estimate by sqrt(w2) and put the level-3 GLS
  # estimates, OL columns and reliabilities off HLM3's; found Dec 19, 2026 on EG)
  for (p in l3only) { cc <- which(st$l1 == p & st$l2 == "INTRCPT")[1]
    Zx <- cbind(Zx, b$X[, cc] / if (!is.null(b$weights)) sqrt(b$weights$w2[b$g2]) else 1) }
  colnames(Zx) <- rand
  nonr_cols <- !(st$l1 %in% rand)
  ystar <- b$y - if (any(nonr_cols)) drop(b$X[, nonr_cols, drop = FALSE] %*% fit$gamma[nonr_cols]) else 0
  kids <- split(seq_along(b$y), b$g2); J <- length(kids)
  sch <- b$g3[!duplicated(b$g2)]; K <- max(sch)
  s2 <- fit$sigma2; Tp <- matrix(0, q, q); Tp[seq_len(q2), seq_len(q2)] <- fit$tau2
  pih <- matrix(NA, J, q); V <- vector("list", J); suff <- logical(J)
  # with sampling weights (HLM3's rule, checked Nov 14): the unit regressions are
  # weighted by the level-1 weights only, each level-2 unit enters its level-3
  # unit's GLS fit with covariance T/w2 + V, and the reliabilities are means of
  # tau / (tau + w V) at each level
  w2 <- if (!is.null(b$weights)) b$weights$w2 else rep(1, J)
  w3 <- if (!is.null(b$weights)) b$weights$w3 else rep(1, K)
  Z2u <- if (!is.null(b$weights)) Zx * sqrt(w2[b$g2]) else Zx
  wall <- if (!is.null(fit$hetero)) 1 / fit$hetero$sigma2_i else rep(1 / s2, length(b$y))
  if (.use_rust()) {
    rr <- .unit_wls_rs(Z2u, wall, ystar, kids); suff <- rr$suff
    pih[suff, ] <- rr$beta[suff, ]; V[suff] <- rr$V[suff]
  } else for (j in seq_len(J)) {
    if (sch[j] %in% fit$firc_excluded3) next
    Zj <- Z2u[kids[[j]], , drop = FALSE]
    if (length(kids[[j]]) < q || qr(Zj)$rank < q) next
    suff[j] <- TRUE
    wj <- if (!is.null(fit$hetero)) 1 / fit$hetero$sigma2_i[kids[[j]]] else rep(1 / s2, length(kids[[j]]))
    ZZ <- crossprod(Zj, Zj * wj)
    pih[j, ] <- solve(ZZ, crossprod(Zj, wj * ystar[kids[[j]]])); V[[j]] <- solve(ZZ)
  }
  # FIRC with a non-normal outcome: HLM3 leaves out the level-3 units whose outcome
  # never varies (their fixed intercepts drift without limit) and their level-2 units
  # (EG, Bernoulli: 1,702 of 1,721 children and 58 of 60 schools; Nov 24, 2026)
  if (length(fit$firc_excluded3)) suff[sch %in% fit$firc_excluded3] <- FALSE
  # level-2 design for each child: rows = random pi's, columns = their beta's
  u2 <- b$u2
  cen2 <- function(v, center) {
    val <- u2[[v]]
    m <- switch(center, none = 0, grand = mean(val), group = stats::ave(val, sch, FUN = mean))
    val - m
  }
  blabs <- character(0); Xrow <- list()
  for (p in rand) {
    eq <- spec$l2[[p]]
    cols <- matrix(1, J, 1 + length(eq$preds))
    for (s in seq_along(eq$preds)) cols[, s + 1] <- cen2(eq$preds[s], eq$center[[eq$preds[s]]])
    Xrow[[p]] <- cols[, c(.has_int(eq), rep(TRUE, length(eq$preds))), drop = FALSE]
    blabs <- c(blabs, .slash(p, names(.eq_terms(eq))))
  }
  nb <- length(blabs)
  Dj <- function(j) {
    D <- matrix(0, q, nb); off <- 0
    for (k in seq_len(q)) { x <- Xrow[[rand[k]]][j, ]; D[k, off + seq_along(x)] <- x; off <- off + length(x) }
    D
  }
  bk <- matrix(NA, K, nb, dimnames = list(NULL, blabs)); Vk <- vector("list", K); fit2 <- matrix(NA, J, q)
  if (!nb) fit2[suff, ] <- 0
  # a level-2 coefficient with no level-3 random effect is held at its level-3
  # fitted value; each level-3 unit's GLS fit estimates only the coefficients that
  # are random at level 3 (HLM3's OL and level-3 chi-squares, checked Nov 28, 2026,
  # on EG: YEAR random at level 2, fixed at level 3)
  # (FIRC at level 3: the schools' fixed intercepts are estimated in each school's fit)
  # (in a PQL fit the intercepts are level-3 indicator predictors, .firc01, ...)
  firc_lab <- names(spec$l3)[vapply(spec$l3, function(e) length(e$preds) > 0 && all(startsWith(e$preds, ".firc")), TRUE)]
  z3n <- c(colnames(b$Z3), if (isTRUE(b$firc3) || (isTRUE(spec$settings[["firc"]]) && spec$levels == 3)) "INTRCPT/INTRCPT", firc_lab)
  r3b <- blabs %in% z3n; fixb <- which(!r3b); rb <- which(r3b)
  fvb <- matrix(0, K, nb)
  for (a in fixb) {
    parts <- strsplit(blabs[a], "/")[[1]]; eq3 <- spec$l3[[blabs[a]]]; if (is.null(eq3)) next
    cols <- which(st$l1 == parts[1] & st$l2 == parts[2])
    Wk <- matrix(1, K, 1 + length(eq3$preds))
    for (s in seq_along(eq3$preds)) { w <- b$u3[[eq3$preds[s]]]; Wk[, s + 1] <- if (eq3$center[[eq3$preds[s]]] == "grand") w - mean(w) else w }
    Wk <- Wk[, c(.has_int(eq3), rep(TRUE, length(eq3$preds))), drop = FALSE]
    if (ncol(Wk)) fvb[, a] <- drop(Wk %*% fit$gamma[cols])
  }
  for (k in seq_len(K)) {
    if (!nb) break
    js <- which(sch == k & suff); if (!length(js)) next
    bkk <- fvb[k, ]; Ai <- matrix(0, nb, nb)
    if (length(rb)) {
      A <- matrix(0, length(rb), length(rb)); r <- numeric(length(rb))
      for (j in js) { D <- Dj(j); W <- solve(Tp / w2[j] + V[[j]]); Dr <- D[, rb, drop = FALSE]
        A <- A + t(Dr) %*% W %*% Dr; r <- r + t(Dr) %*% W %*% (pih[j, ] - D[, fixb, drop = FALSE] %*% bkk[fixb]) }
      Ar <- tryCatch(solve(A), error = function(e) NULL); if (is.null(Ar)) next
      bkk[rb] <- Ar %*% r; Ai[rb, rb] <- Ar
    }
    bk[k, ] <- bkk; Vk[[k]] <- Ai
    for (j in js) fit2[j, ] <- Dj(j) %*% bk[k, ]
  }
  vdiag <- t(vapply(seq_len(J), function(j) if (suff[j]) diag(V[[j]]) else rep(NA_real_, q), numeric(q)))
  if (q == 1) vdiag <- matrix(vdiag, ncol = 1)
  k2 <- seq_len(q2)
  chi2 <- colSums((pih[, k2, drop = FALSE] - fit2[, k2, drop = FALSE])^2 / vdiag[, k2, drop = FALSE], na.rm = TRUE)
  if (length(l3only) && q2) {   # (no level-2 random effects: no level-2 statistics; fixed Nov 22)
    # HLM3 (checked on a multinomial model, Nov 14): the level-2 statistics come from
    # each unit's regression on its level-2 random coefficients only, with a
    # coefficient random at level 3 only taken as known at its level-3 unit's
    # estimate; the level-3 statistics from the regression on both
    pih2 <- matrix(NA, J, q2); V2 <- vector("list", J); ys2 <- ystar
    for (p in l3only) {
      cb <- which(startsWith(blabs, paste0(p, "/")))
      val <- vapply(seq_len(J), function(j) if (is.na(bk[sch[j], cb[1]])) NA_real_ else sum(Xrow[[p]][j, ] * bk[sch[j], cb]), 1)
      ys2 <- ys2 - Z2u[, p] * val[b$g2]
    }
    if (q2 && .use_rust()) {
      rr <- .unit_wls_rs(Z2u[, k2, drop = FALSE], wall, ys2, kids)
      pih2[suff, ] <- rr$beta[suff, ]; V2[suff] <- rr$V[suff]
    } else for (j in which(suff)) { Zj <- Z2u[kids[[j]], k2, drop = FALSE]
      wj <- if (!is.null(fit$hetero)) 1 / fit$hetero$sigma2_i[kids[[j]]] else rep(1 / s2, length(kids[[j]]))
      ZZ <- crossprod(Zj, Zj * wj); pih2[j, ] <- solve(ZZ, crossprod(Zj, wj * ys2[kids[[j]]])); V2[[j]] <- solve(ZZ) }
    vd2 <- t(vapply(seq_len(J), function(j) if (suff[j]) diag(V2[[j]]) else rep(NA_real_, q2), numeric(q2))); if (q2 == 1) vd2 <- matrix(vd2, ncol = 1)
    chi2 <- colSums((pih2 - fit2[, k2, drop = FALSE])^2 / vd2, na.rm = TRUE)
    vdiag[, k2] <- vd2
  }
  # df: a coefficient random at level 3 costs one df per level-3 unit, one held at
  # its level-3 fitted value costs one df whatever its level-3 equation (HLM3 on EG,
  # checked Nov 28, 2026: 1720 = 1721 - 1 with YEAR fixed at level 3; 1660 =
  # 1721 - 60 - 1 with YEAR = B10 + B11 FEMALE, B10 random and B11 = G110 + G111 SIZE)
  nK <- if (length(fit$firc_excluded3)) length(unique(sch[suff])) else K
  df2 <- vapply(rand2, function(p) {
    lb <- .slash(p, names(.eq_terms(spec$l2[[p]])))
    sum(suff) - sum(ifelse(lb %in% z3n, nK, 1))
  }, 1)
  rel2 <- vapply(k2, function(k) mean(Tp[k, k] / (Tp[k, k] + w2[suff] * vdiag[suff, k])), 1)
  # level 3
  r3 <- colnames(b$Z3); chi3 <- df3 <- rel3 <- stats::setNames(rep(NA_real_, length(r3)), r3)
  okk <- if (nb) !is.na(bk[, 1]) else rep(FALSE, K)
  for (nm in r3) {
    k <- match(nm, blabs); if (is.na(k)) next
    parts <- strsplit(nm, "/")[[1]]; eq3 <- spec$l3[[nm]]
    cols <- which(st$l1 == parts[1] & st$l2 == parts[2])
    W <- matrix(1, K, 1 + length(eq3$preds))
    for (s in seq_along(eq3$preds)) { w <- b$u3[[eq3$preds[s]]]; W[, s + 1] <- if (eq3$center[[eq3$preds[s]]] == "grand") w - mean(w) else w }
    W <- W[, c(.has_int(eq3), rep(TRUE, length(eq3$preds))), drop = FALSE]
    fv <- drop(W %*% fit$gamma[cols])
    vk <- vapply(seq_len(K), function(i) if (okk[i]) Vk[[i]][k, k] else NA_real_, 1)
    chi3[nm] <- sum((bk[okk, k] - fv[okk])^2 / vk[okk]); df3[nm] <- sum(okk) - length(eq3$preds) - .has_int(eq3)
    t3 <- fit$tau3[nm, nm]; rel3[nm] <- mean(t3 / (t3 + w3[okk] * vk[okk]))
  }
  list(bk = bk, chisq2 = stats::setNames(chi2, rand2), chisq_df2 = stats::setNames(df2, rand2), reliability2 = stats::setNames(rel2, rand2),
       chisq3 = chi3, chisq_df3 = df3, reliability3 = rel3, n_suff2 = sum(suff), n_suff3 = sum(okk))
}

# Rust version of the unit regressions (src/rust/src/units.rs): for each unit with
# sufficient data (n_j >= q, Z_j of full rank as qr() finds it), b_j = (Z'WZ)^-1 Z'W y*,
# V_j = (Z'WZ)^-1 and the unweighted SSR
.unit_wls_rs <- function(Z, w, ys, idx) {
  u <- .units0(idx); q <- ncol(Z); J <- length(idx)
  rr <- .Call("wrap__rs_unit_wls", as.numeric(Z), as.integer(q), as.numeric(w), as.numeric(ys), u$ord, u$ptr, PACKAGE = "hlmsteps")
  Vm <- matrix(rr$V, J)
  list(suff = rr$suff, beta = matrix(rr$beta, J), ssr = rr$ssr, Vdiag = Vm[, (seq_len(q) - 1) * (q + 1) + 1, drop = FALSE],
       V = lapply(seq_len(J), function(j) if (rr$suff[j]) matrix(Vm[j, ], q, q) else NULL))
}

# Standard errors of sigma^2 and the tau elements from the inverse of the
# expected (Fisher) information, 1/2 tr(V^-1 dV_a V^-1 dV_b) summed over the
# highest-level units. HLM prints these for full-ML fits.
.se_varcomp <- function(fit) {
  if (fit$method != "ML") return(NULL)
  b <- fit$build; three <- !is.null(b$g3)
  T2 <- fit$tau2; T3 <- fit$tau3; q2 <- ncol(b$Z2); q3 <- ncol(b$Z3)
  pars <- list(list(type = "s2"))
  for (a in seq_len(q2)) for (c in seq_len(a)) pars[[length(pars) + 1]] <- list(type = "t2", a = a, c = c)
  for (a in seq_len(q3)) for (c in seq_len(a)) pars[[length(pars) + 1]] <- list(type = "t3", a = a, c = c)
  np <- length(pars); I <- matrix(0, np, np)
  tops <- if (three) split(seq_along(b$y), b$g3) else split(seq_along(b$y), b$g2)
  for (i in tops) {
    n <- length(i); Z2 <- b$Z2[i, , drop = FALSE]; Z3 <- b$Z3[i, , drop = FALSE]
    kid <- if (three) b$g2[i] else rep(1, n)
    same <- outer(kid, kid, "==")
    V <- diag(fit$sigma2, n) + (Z2 %*% T2 %*% t(Z2)) * same
    if (q3) V <- V + Z3 %*% T3 %*% t(Z3)
    Vi <- solve(V)
    dV <- lapply(pars, function(pp) {
      if (pp$type == "s2") return(diag(n))
      E <- matrix(0, if (pp$type == "t2") q2 else q3, if (pp$type == "t2") q2 else q3)
      E[pp$a, pp$c] <- 1; E[pp$c, pp$a] <- 1
      if (pp$type == "t2") (Z2 %*% E %*% t(Z2)) * same else Z3 %*% E %*% t(Z3)
    })
    A <- lapply(dV, function(d) Vi %*% d)
    for (u in seq_len(np)) for (v in seq_len(u)) {
      val <- 0.5 * sum(A[[u]] * t(A[[v]])); I[u, v] <- I[u, v] + val; if (u != v) I[v, u] <- I[v, u] + val
    }
  }
  se <- sqrt(diag(solve(I)))
  S2 <- matrix(0, q2, q2, dimnames = dimnames(T2)); S3 <- matrix(0, q3, q3, dimnames = dimnames(T3))
  for (k in seq_along(pars)) { pp <- pars[[k]]
    if (pp$type == "t2") S2[pp$a, pp$c] <- S2[pp$c, pp$a] <- se[k]
    if (pp$type == "t3") S3[pp$a, pp$c] <- S3[pp$c, pp$a] <- se[k] }
  list(sigma2 = se[1], tau2 = S2, tau3 = S3, cov = solve(I), pars = pars)
}

# For PQL fits, HLM's chi-square tests and reliabilities come from the same
# unit-by-unit regressions, run on the final working variate with level-1
# weights mu(1 - mu) (or the family's variance function) and sigma^2 = 1.
.pql_unit_ols <- function(fit, z, w, s2 = 1) {
  f2 <- fit; f2$build$y <- z; f2$hetero <- list(sigma2_i = s2 / w); f2$sigma2 <- s2
  if (fit$spec$levels == 3) .unit_ols3(f2) else .unit_ols(f2)
}
