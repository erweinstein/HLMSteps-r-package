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
  rand <- P[vapply(P, function(p) spec$l2[[p]]$random, TRUE)]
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
  for (j in seq_len(J)) {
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
# reliabilities exactly and its chi-square statistics to within about 0.1%.
.unit_ols3 <- function(fit) {
  b <- fit$build; spec <- fit$spec; st <- b$st
  rand <- colnames(b$Z2); q <- length(rand)
  if (!q) return(NULL)
  nonr_cols <- !(st$l1 %in% rand)
  ystar <- b$y - if (any(nonr_cols)) drop(b$X[, nonr_cols, drop = FALSE] %*% fit$gamma[nonr_cols]) else 0
  kids <- split(seq_along(b$y), b$g2); J <- length(kids)
  sch <- b$g3[!duplicated(b$g2)]; K <- max(sch)
  s2 <- fit$sigma2; Tp <- fit$tau2
  pih <- matrix(NA, J, q); V <- vector("list", J); suff <- logical(J)
  for (j in seq_len(J)) {
    Zj <- b$Z2[kids[[j]], , drop = FALSE]
    if (length(kids[[j]]) < q || qr(Zj)$rank < q) next
    suff[j] <- TRUE
    wj <- if (!is.null(fit$hetero)) 1 / fit$hetero$sigma2_i[kids[[j]]] else rep(1 / s2, length(kids[[j]]))
    ZZ <- crossprod(Zj, Zj * wj)
    pih[j, ] <- solve(ZZ, crossprod(Zj, wj * ystar[kids[[j]]])); V[[j]] <- solve(ZZ)
  }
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
  for (k in seq_len(K)) {
    if (!nb) break
    js <- which(sch == k & suff); if (!length(js)) next
    A <- matrix(0, nb, nb); r <- numeric(nb)
    for (j in js) { D <- Dj(j); W <- solve(Tp + V[[j]]); A <- A + t(D) %*% W %*% D; r <- r + t(D) %*% W %*% pih[j, ] }
    Ai <- tryCatch(solve(A), error = function(e) NULL); if (is.null(Ai)) next
    bk[k, ] <- Ai %*% r; Vk[[k]] <- Ai
    for (j in js) fit2[j, ] <- Dj(j) %*% bk[k, ]
  }
  vdiag <- t(vapply(seq_len(J), function(j) if (suff[j]) diag(V[[j]]) else rep(NA_real_, q), numeric(q)))
  if (q == 1) vdiag <- matrix(vdiag, ncol = 1)
  chi2 <- colSums((pih - fit2)^2 / vdiag, na.rm = TRUE)
  npred2 <- vapply(rand, function(p) .has_int(spec$l2[[p]]) + length(spec$l2[[p]]$preds), 1)
  df2 <- sum(suff) - K * npred2
  rel2 <- vapply(seq_len(q), function(k) mean(Tp[k, k] / (Tp[k, k] + vdiag[suff, k])), 1)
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
    t3 <- fit$tau3[nm, nm]; rel3[nm] <- mean(t3 / (t3 + vk[okk]))
  }
  list(bk = bk, chisq2 = stats::setNames(chi2, rand), chisq_df2 = stats::setNames(df2, rand), reliability2 = stats::setNames(rel2, rand),
       chisq3 = chi3, chisq_df3 = df3, reliability3 = rel3, n_suff2 = sum(suff), n_suff3 = sum(okk))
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
  list(sigma2 = se[1], tau2 = S2, tau3 = S3)
}

# For PQL fits, HLM's chi-square tests and reliabilities come from the same
# unit-by-unit regressions, run on the final working variate with level-1
# weights mu(1 - mu) (or the family's variance function) and sigma^2 = 1.
.pql_unit_ols <- function(fit, z, w) {
  f2 <- fit; f2$build$y <- z; f2$hetero <- list(sigma2_i = 1 / w); f2$sigma2 <- 1
  if (fit$spec$levels == 3) .unit_ols3(f2) else .unit_ols(f2)
}
