# Multinomial and ordinal outcomes (HLM2's nonlin:multinomial,M and
# nonlin:ordinal,M), estimated by PQL as HLM does.
#
# The outcome takes the values 0, 1, ..., M-1 (other codes are mapped to these
# in sorted order). Each case contributes M-1 rows to a "long" working model:
#
# * multinomial (baseline-category logits, last category = reference):
#     log(phi_m / phi_{M-1}) = eta_m,  m = 0, ..., M-2,
#   with its own copy of every coefficient and random effect for each m;
#   the random effects for different categories are correlated.
# * ordinal (cumulative logits, HLM's parametrization):
#     log(phi*_m / (1 - phi*_m)) = eta + delta_m,  phi*_m = Pr(R <= m),
#   with delta_0 = 0 and thresholds delta_1, ..., delta_{M-2} as fixed effects.
#
# PQL: at each macro iteration the working variate z = eta + D^-1 (y - mu) has
# level-1 covariance D^-1 V D^-1 (V = multinomial or cumulative-indicator
# covariance, D = d mu / d eta). Each case's M-1 rows are whitened by a matrix
# A with A'A = D V^-1 D, which turns the working model into an ordinary
# multilevel model with sigma^2 = 1, fitted by full ML as for Bernoulli PQL.

# Cholesky factors of many small symmetric matrices at once: S is n x C x C;
# returns upper-triangular U (n x C x C) with U'U = S for each case.
.vchol <- function(S) {
  n <- dim(S)[1]; C <- dim(S)[2]; U <- array(0, dim(S))
  for (j in seq_len(C)) {
    s <- S[, j, j] - (if (j > 1) rowSums(U[, seq_len(j - 1), j, drop = FALSE]^2) else 0)
    U[, j, j] <- sqrt(s)
    if (j < C) for (k in (j + 1):C) {
      s <- S[, j, k] - (if (j > 1) rowSums(U[, seq_len(j - 1), j, drop = FALSE] * U[, seq_len(j - 1), k, drop = FALSE]) else 0)
      U[, j, k] <- s / U[, j, j]
    }
  }
  U
}

# Solve U' x = b for each case (U upper triangular, so U' is lower): b is n x C.
.vfsolve <- function(U, b) {
  n <- dim(U)[1]; C <- dim(U)[2]; x <- matrix(0, n, C)
  for (j in seq_len(C)) {
    s <- b[, j] - (if (j > 1) rowSums(matrix(U[, seq_len(j - 1), j], n, j - 1) * x[, seq_len(j - 1), drop = FALSE]) else 0)
    x[, j] <- s / U[, j, j]
  }
  x
}

# Multiply each case's C x C matrix A (n x C x C) by its C-vector b (n x C).
.vmult <- function(A, b) {
  n <- dim(A)[1]; C <- dim(A)[2]; out <- matrix(0, n, C)
  for (j in seq_len(C)) out[, j] <- rowSums(matrix(A[, j, ], n, C) * b)
  out
}

# For each case, the whitening matrix A (n x C x C, A'A = W) and the working
# variate (n x C), given the linear predictors eta (n x C) and the outcome codes.
.cat_working <- function(eta, y, family) {
  n <- nrow(eta); C <- ncol(eta)
  if (family == "multinomial") {
    e <- exp(eta); mu <- e / (1 + rowSums(e))
    Y <- outer(y, 0:(C - 1), "==") * 1
    V <- array(0, c(n, C, C))
    for (j in seq_len(C)) for (k in seq_len(C)) V[, j, k] <- (j == k) * mu[, j] - mu[, j] * mu[, k]
    U <- .vchol(V)                       # W = V (canonical link), so A = U
    # z = eta + V^-1 (Y - mu); A z = U eta + U^-T (Y - mu)
    Az <- .vmult(U, eta) + .vfsolve(U, Y - mu)
    list(A = U, Az = Az, mu = mu)
  } else {
    phi <- stats::plogis(eta); d <- phi * (1 - phi)
    Y <- outer(y, 0:(C - 1), "<=") * 1
    V <- array(0, c(n, C, C))
    for (j in seq_len(C)) for (k in seq_len(C)) V[, j, k] <- phi[, min(j, k)] * (1 - phi[, max(j, k)])
    U <- .vchol(V)
    # W = D V^-1 D = (U^-T D)' (U^-T D): A = U^-T D, so A x = U^-T (d * x)
    A <- array(0, c(n, C, C))
    for (k in seq_len(C)) { E <- matrix(0, n, C); E[, k] <- d[, k]; A[, , k] <- .vfsolve(U, E) }
    # A z = U^-T (d * eta + (Y - phi))
    Az <- .vfsolve(U, d * eta + (Y - phi))
    list(A = A, Az = Az, mu = phi)
  }
}

# Apply each case's A to the C rows it owns in a long matrix M (rows ordered
# case by case, C rows per case).
.cat_apply <- function(A, M) {
  n <- dim(A)[1]; C <- dim(A)[2]
  if (ncol(M) == 0) return(M)
  out <- M
  for (j in seq_len(C)) {
    acc <- 0
    for (k in seq_len(C)) acc <- acc + A[, j, k] * M[seq(k, by = C, length.out = n), , drop = FALSE]
    out[seq(j, by = C, length.out = n), ] <- acc
  }
  out
}

.run_pql_cat <- function(spec) {
  b <- .build(spec); fam <- spec$settings$family; M <- spec$settings$categories; C <- M - 1
  lev <- sort(unique(b$y)); if (length(lev) != M) stop(sprintf("the outcome has %d categories, not %d", length(lev), M))
  y <- match(b$y, lev) - 1
  three <- !is.null(b$g3)
  n <- length(y); J <- max(b$g2); K <- if (three) max(b$g3) else NA; p <- ncol(b$X); q <- ncol(b$Z2)
  if (q + ncol(b$Z3) == 0) stop("the model has no random effects")
  diag_only <- spec$settings$tau == "diagonal"
  rows <- function(m) seq(m + 1, by = C, length.out = n)       # long rows for category m
  if (fam == "multinomial") {
    # each category has its own level-2 equations (set with level2(category = m))
    specs <- lapply(0:(C - 1), function(m) .cat_spec(spec, m))
    bs <- lapply(specs, .build)
    pm <- vapply(bs, function(z) ncol(z$X), 1); qm <- vapply(bs, function(z) ncol(z$Z2), 1); q3m <- vapply(bs, function(z) ncol(z$Z3), 1)
    X <- matrix(0, n * C, sum(pm)); Z <- matrix(0, n * C, sum(qm)); Z3 <- matrix(0, n * C, sum(q3m))
    for (m in 0:(C - 1)) {
      X[rows(m), sum(pm[seq_len(m)]) + seq_len(pm[m + 1])] <- bs[[m + 1]]$X
      if (qm[m + 1]) Z[rows(m), sum(qm[seq_len(m)]) + seq_len(qm[m + 1])] <- bs[[m + 1]]$Z2
      if (q3m[m + 1]) Z3[rows(m), sum(q3m[seq_len(m)]) + seq_len(q3m[m + 1])] <- bs[[m + 1]]$Z3
    }
    xlab <- unlist(lapply(0:(C - 1), function(m) paste0(colnames(bs[[m + 1]]$X), "(", m, ")")))
    zlab <- unlist(lapply(0:(C - 1), function(m) if (qm[m + 1]) paste0(colnames(bs[[m + 1]]$Z2), "(", m, ")") else character(0)))
    z3lab <- unlist(lapply(0:(C - 1), function(m) if (q3m[m + 1]) sub("/", paste0("(", m, ")/"), colnames(bs[[m + 1]]$Z3), fixed = TRUE) else character(0)))
  } else {
    if (!"INTRCPT" %in% b$st$l1) stop("ordinal models need the level-1 intercept")
    X <- matrix(0, n * C, p + C - 1); Z <- matrix(0, n * C, q); Z3 <- matrix(0, n * C, ncol(b$Z3))
    for (m in 0:(C - 1)) {
      X[rows(m), seq_len(p)] <- b$X; Z[rows(m), ] <- b$Z2; Z3[rows(m), ] <- b$Z3
      if (m > 0) X[rows(m), p + m] <- 1
    }
    xlab <- c(colnames(b$X), if (C > 1) paste0("THOLD", 2:C) else character(0))
    zlab <- colnames(b$Z2); z3lab <- colnames(b$Z3)
  }
  colnames(X) <- xlab; colnames(Z) <- zlab; colnames(Z3) <- z3lab
  gl <- rep(b$g2, each = C); gl3 <- if (three) rep(b$g3, each = C) else NULL
  qq <- ncol(Z); q3 <- ncol(Z3)
  n2 <- .ntheta(qq, diag_only); n3 <- .ntheta(q3, diag_only)
  # starting values: no random effects
  g <- rep(0, ncol(X)); if (fam == "ordinal" && C > 1) g[p + seq_len(C - 1)] <- seq_len(C - 1)
  th <- .start_theta(list(Z2 = Z, Z3 = Z3), NULL, diag_only)
  rp <- rep(0, n * C)
  idx <- split(seq_len(n * C), gl); tops <- if (three) split(seq_len(n * C), gl3) else idx
  Ls <- function(th) list(L2 = .theta_to_L(th[seq_len(n2)], qq, diag_only), L3 = .theta_to_L(th[n2 + seq_len(n3)], q3, diag_only))
  ch <- Inf
  micro <- 0
  for (it in 1:500) {
    eta <- matrix(drop(X %*% g) + rp, n, C, byrow = TRUE)
    wk <- .cat_working(eta, y, fam)
    Xt <- .cat_apply(wk$A, X); Zt <- .cat_apply(wk$A, Z); Z3t <- if (q3) .cat_apply(wk$A, Z3) else Z3
    zt <- as.vector(t(wk$Az)); yt <- zt
    pr <- .prep(list(X = Xt, Z2 = Zt, Z3 = Z3t, y = yt, g2 = gl, g3 = gl3))
    dev <- function(th) {
      l <- Ls(th)
      f <- tryCatch(.profile(pr, l$L2, l$L3), error = function(e) NULL); if (is.null(f)) return(1e100)
      R <- tryCatch(chol(f$XMX), error = function(e) NULL); if (is.null(R)) return(1e100)
      gg <- backsolve(R, backsolve(R, f$XMy, transpose = TRUE))
      f$ld + f$yMy - sum(gg * f$XMy)
    }
    # loose tolerance while the fixed effects are still moving, tight at the end
    if (it > 1 && ch < 1e-4) {
      # (Newton steps from the previous estimates once the fixed effects change by less than
      # 1e-4, as in .run_pql() and the HLMSteps engine; Dec 4, 2026)
      pn <- .newton_polish(th, dev, skip_tiny = TRUE); th <- pn$par; micro <- micro + pn$iterations
    } else {
      rn <- .nlminb_guarded(th, dev, control = list(rel.tol = if (it > 1 && ch < 1e-5) 1e-12 else 1e-6))
      micro <- micro + .or(rn$iterations, 0)
      # (Newton steps finish the search, as the HLMSteps engine's does)
      pn <- .newton_polish(rn$par, dev); th <- pn$par; micro <- micro + pn$iterations
    }
    l <- Ls(th); Tm <- tcrossprod(l$L2); T3 <- tcrossprod(l$L3)
    f <- .profile(pr, l$L2, l$L3, per_top = TRUE); R <- chol(f$XMX)
    gnew <- drop(backsolve(R, backsolve(R, f$XMy, transpose = TRUE)))
    # empirical Bayes estimates on the working scale, by highest-level unit
    e <- yt - drop(Xt %*% gnew); rpn <- numeric(n * C)
    for (i in tops) {
      Zj <- Zt[i, , drop = FALSE]; Z3j <- Z3t[i, , drop = FALSE]
      same <- if (three) outer(gl[i], gl[i], "==") else matrix(TRUE, length(i), length(i))
      G2 <- (Zj %*% Tm %*% t(Zj)) * same
      V <- diag(length(i)) + G2 + (if (q3) Z3j %*% T3 %*% t(Z3j) else 0)
      Ve <- tryCatch(solve(V, e[i]), error = function(err) stop("PQL estimation failed: the estimates diverged (try fewer random effects or a Bayesian fit)", call. = FALSE))
      part <- if (qq) ((Z[i, , drop = FALSE] %*% Tm %*% t(Zj)) * same) %*% Ve else 0
      if (q3) part <- part + Z3[i, , drop = FALSE] %*% T3 %*% t(Z3j) %*% Ve
      rpn[i] <- part
    }
    tight <- it > 1 && ch < 1e-5
    ch <- max(abs(gnew - g)); g <- gnew; rp <- rpn
    if (tight && ch < 1e-9) break
  }
  XMXi <- chol2inv(R)
  meat <- Reduce(`+`, lapply(f$tops, function(t) tcrossprod(t$XMy - t$XMX %*% g)))
  names(g) <- xlab; dimnames(Tm) <- list(zlab, zlab); dimnames(T3) <- list(z3lab, z3lab)
  V <- XMXi; Vr <- XMXi %*% meat %*% XMXi; dimnames(V) <- dimnames(Vr) <- list(xlab, xlab)

  # which level-1 coefficient each fixed effect belongs to, its category, and HLM's d.f.
  st <- b$st
  stc <- function(sm, m) data.frame(l1 = sm$l1, l2 = sm$l2, l3 = if (is.null(sm$l3)) NA else sm$l3, category = m,
                                     label = sm$label, stringsAsFactors = FALSE)
  info <- if (fam == "multinomial") do.call(rbind, lapply(0:(C - 1), function(m) stc(bs[[m + 1]]$st, m)))
          else rbind(stc(st, NA), if (C > 1) data.frame(l1 = NA, l2 = NA, l3 = NA, category = NA, label = NA)[rep(1, C - 1), ])
  rownames(info) <- NULL
  eqof <- function(k, cat) if (is.na(cat)) spec$l2[[k]] else specs[[cat + 1]]$l2[[k]]
  G <- .greek()
  info$effect <- ifelse(is.na(info$l1), paste0("THOLD", seq_len(nrow(info)) - p + 1, ", ", G$d, seq_len(nrow(info)) - p),
                        paste0(vapply(ifelse(is.na(info$l1), "INTRCPT", info$l1), .lvl1name, "", FALSE), " / ",
                               vapply(ifelse(is.na(info$l2), "INTRCPT", info$l2), .lvl2name, ""),
                               if (three) paste0(" / ", ifelse(is.na(info$l3) | info$l3 == "INTRCPT", "INTRCPT3", info$l3)) else "",
                               ", ", G$g, info$label, ifelse(is.na(info$category), "", paste0("(", info$category, ")"))))
  random_l1 <- vapply(seq_len(nrow(info)), function(r) !is.na(info$l1[r]) && eqof(info$l1[r], info$category[r])$random, TRUE)
  if (!three) {
    Rtot <- qq; Ftot <- sum(!random_l1)
    npred <- vapply(seq_len(nrow(info)), function(r) if (is.na(info$l1[r])) 0L else length(eqof(info$l1[r], info$category[r])$preds), 1L)
    df <- ifelse(random_l1, J - npred - 1, n - J * Rtot - Ftot)
  } else {
    eq3 <- lapply(seq_len(nrow(info)), function(r) if (is.na(info$l1[r])) NULL else
      (if (is.na(info$category[r])) spec else specs[[info$category[r] + 1]])$l3[[paste0(info$l1[r], "/", info$l2[r])]])
    rand3 <- vapply(eq3, function(e) !is.null(e) && isTRUE(e$random), TRUE)
    F3 <- sum(!rand3 & random_l1); F2 <- sum(!rand3 & !random_l1)
    # (HLM3's rule, as in .fixed_df(): the second class counts only the level-3 random effects
    # of coefficients random at level 2; they differ when one is random at level 3 only)
    q32 <- sum(sub("/.*", "", colnames(Z3)) %in% colnames(Z))
    df <- vapply(seq_len(nrow(info)), function(r)
      if (rand3[r]) K - length(eq3[[r]]$preds) - 1 else if (random_l1[r]) J - K * q32 - F3 else n - J * qq - K * q3 - F2, 1)
  }
  names(df) <- xlab
  rinfo <- if (fam == "multinomial") do.call(rbind, lapply(0:(C - 1), function(m)
             data.frame(l1 = colnames(bs[[m + 1]]$Z2), category = rep(m, qm[m + 1]), stringsAsFactors = FALSE)))
           else data.frame(l1 = colnames(b$Z2), category = rep(NA, q))
  nonr <- !random_l1
  if (!three) {
    # unit-by-unit OLS on the whitened working model: chi-squares and reliabilities
    ystar <- zt - (if (any(nonr)) drop(.cat_apply(wk$A, X[, nonr, drop = FALSE] %*% g[nonr])) else 0)
    beta <- matrix(NA, J, qq); Vd <- matrix(NA, J, qq); suff <- logical(J)
    for (j in seq_len(J)) {
      i <- idx[[j]]; Zj <- Zt[i, , drop = FALSE]
      if (length(i) < qq || qr(Zj)$rank < qq) next
      suff[j] <- TRUE; ZZi <- solve(crossprod(Zj))
      beta[j, ] <- ZZi %*% crossprod(Zj, ystar[i]); Vd[j, ] <- diag(ZZi)
    }
    fitted <- sapply(seq_len(qq), function(k) {
      cols <- which(info$l1 %in% rinfo$l1[k] & (is.na(info$category) | info$category %in% rinfo$category[k]))
      W2 <- if (is.na(rinfo$category[k])) b$W2 else bs[[rinfo$category[k] + 1]]$W2
      drop(W2[[rinfo$l1[k]]] %*% g[cols])
    })
    if (is.null(dim(fitted))) fitted <- matrix(fitted, nrow = J)
    tau <- diag(Tm)
    rel <- vapply(seq_len(qq), function(k) mean(tau[k] / (tau[k] + Vd[suff, k])), 1)
    chi <- vapply(seq_len(qq), function(k) sum((beta[suff, k] - fitted[suff, k])^2 / Vd[suff, k]), 1)
    chidf <- vapply(seq_len(qq), function(k) sum(suff) - length(eqof(rinfo$l1[k], rinfo$category[k])$preds) - 1, 1)
    uo <- list(reliability = stats::setNames(rel, zlab), chisq = stats::setNames(chi, zlab),
               chisq_df = stats::setNames(chidf, zlab), n_suff = sum(suff))
  } else {
    uo <- tryCatch(.cat_unit_ols3(spec, b, fam, C, X, Zt, Z3t, zt, wk, g, Tm, T3, gl, gl3, info, random_l1,
                                  if (fam == "multinomial") specs else NULL, rinfo), error = function(e) { if (isTRUE(getOption("hlmsteps.debug"))) print(e); NULL })
  }
  fit <- list(spec = spec, build = b, family = fam, categories = M, levels_y = lev,
              gamma = g, vcov = V, vcov_robust = Vr, df = df, tau2 = Tm, tau3 = T3, info = info,
              n = n, J = J, K = K, method = "PQL", iterations = it, converged = it < 500,
              unit_ols = uo, iter_info = .iter_pql(it, micro))
  class(fit) <- "hlm_cat_fit"
  fit
}

# Chi-squares and reliabilities for three-level ordinal/multinomial fits: HLM's
# usual three-level unit OLS/GLS procedure (see .unit_ols3) on the whitened
# working model, with each category's coefficients treated as separate coefficients.
.cat_unit_ols3 <- function(spec, b, fam, C, X, Zt, Z3t, zt, wk, g, Tm, T3, gl, gl3, info, random_l1, specs, rinfo) {
  suf <- function(k, cat) if (is.na(cat)) k else paste0(k, "(", cat, ")")
  key1 <- ifelse(is.na(info$l1), paste0("THOLD", seq_len(nrow(info))), mapply(suf, info$l1, info$category))
  st <- data.frame(l1 = key1, l2 = ifelse(is.na(info$l2), "INTRCPT", info$l2), l3 = ifelse(is.na(info$l3), "INTRCPT", info$l3),
                   label = names(g), stringsAsFactors = FALSE)
  sp <- spec; sp$l2 <- list(); sp$l3 <- list()
  for (r in seq_len(nrow(rinfo))) {
    k <- rinfo$l1[r]; cat <- rinfo$category[r]; nm <- suf(k, cat)
    eq <- if (is.na(cat)) spec$l2[[k]] else specs[[cat + 1]]$l2[[k]]; sp$l2[[nm]] <- eq
    for (k2 in c("INTRCPT", toupper(eq$preds))) { e3 <- spec$l3[[paste0(k, "/", k2)]]; if (!is.null(e3)) sp$l3[[paste0(nm, "/", k2)]] <- e3 }
  }
  # level-3 equations of coefficients that are random at level 3 only, and each category's own level-3 equations
  for (r in seq_len(nrow(info))) if (!is.na(info$l1[r])) {
    cat <- info$category[r]; nm <- suf(info$l1[r], cat); s3 <- if (is.na(cat)) spec else specs[[cat + 1]]
    if (is.null(sp$l2[[nm]])) sp$l2[[nm]] <- s3$l2[[info$l1[r]]]
    e3 <- s3$l3[[paste0(info$l1[r], "/", info$l2[r])]]; if (!is.null(e3)) sp$l3[[paste0(nm, "/", info$l2[r])]] <- e3
  }
  sp$l1 <- data.frame(var = character(0), center = character(0))
  nonr <- !random_l1
  ystar <- zt - (if (any(nonr)) drop(.cat_apply(wk$A, X[, nonr, drop = FALSE] %*% g[nonr])) else 0)
  u2 <- b$u2; u3 <- b$u3
  for (sm in specs) { bm <- .build(sm)
    for (v in setdiff(names(bm$u2), names(u2))) u2[[v]] <- bm$u2[[v]]
    for (v in setdiff(names(bm$u3), names(u3))) u3[[v]] <- bm$u3[[v]] }
  bb <- list(X = .cat_apply(wk$A, X), Z2 = Zt, Z3 = Z3t, y = zt, g2 = gl, g3 = gl3, st = st, u2 = u2, u3 = u3)
  colnames(bb$Z2) <- vapply(seq_len(nrow(rinfo)), function(r) suf(rinfo$l1[r], rinfo$category[r]), "")
  colnames(bb$Z3) <- colnames(Z3t)
  gg <- g; names(gg) <- NULL
  pf <- list(spec = sp, build = bb, gamma = gg, sigma2 = 1, tau2 = Tm, tau3 = T3)
  dimnames(pf$tau2) <- list(colnames(bb$Z2), colnames(bb$Z2)); dimnames(pf$tau3) <- list(colnames(Z3t), colnames(Z3t))
  u <- .unit_ols3(pf)
  list(reliability = stats::setNames(u$reliability2, colnames(Tm)), chisq = stats::setNames(u$chisq2, colnames(Tm)),
       chisq_df = stats::setNames(u$chisq_df2, colnames(Tm)), n_suff = u$n_suff2,
       reliability3 = u$reliability3, chisq3 = u$chisq3, chisq_df3 = u$chisq_df3)
}

#' @export
coef.hlm_cat_fit <- function(object, ...) object$gamma
#' @export
vcov.hlm_cat_fit <- function(object, robust = FALSE, ...) if (robust) object$vcov_robust else object$vcov

.cat_fixed <- function(fit, robust = FALSE) {
  V <- if (robust) fit$vcov_robust else fit$vcov
  se <- sqrt(diag(V)); t <- fit$gamma / se; info <- fit$info
  # (averaged results, hlm_combine(): Rubin's d.f. for the robust SEs)
  df <- unname(if (robust && !is.null(fit$df_robust)) fit$df_robust else fit$df)
  data.frame(category = info$category, l1 = info$l1, l2 = info$l2, effect = info$effect,
             coefficient = unname(fit$gamma), se = unname(se), t = unname(t), df = df,
             p = p_t(unname(t), df), odds_ratio = exp(unname(fit$gamma)), stringsAsFactors = FALSE)
}

.cat_varcomp <- function(fit) {
  u <- fit$unit_ols; tau <- diag(fit$tau2); na <- rep(NA_real_, length(tau))
  out <- data.frame(level = 2, effect = names(tau), sd = sqrt(tau), variance = tau,
             df = if (is.null(u)) na else u$chisq_df, chisq = if (is.null(u)) na else u$chisq,
             p = if (is.null(u)) na else p_chisq(u$chisq, u$chisq_df, fit$spec$settings$compat),
             reliability = if (is.null(u)) na else u$reliability, row.names = NULL, stringsAsFactors = FALSE)
  if (length(fit$tau3)) {
    t3 <- diag(fit$tau3); na <- rep(NA_real_, length(t3))
    out <- rbind(out, data.frame(level = 3, effect = names(t3), sd = sqrt(t3), variance = t3,
             df = if (is.null(u$chisq_df3)) na else unname(u$chisq_df3), chisq = if (is.null(u$chisq3)) na else unname(u$chisq3),
             p = if (is.null(u$chisq3)) na else p_chisq(unname(u$chisq3), unname(u$chisq_df3), fit$spec$settings$compat),
             reliability = if (is.null(u$reliability3)) na else unname(u$reliability3), row.names = NULL, stringsAsFactors = FALSE))
  }
  out
}

.cat_print_fixed <- function(x, robust) {
  G <- .greek(); fe <- .cat_fixed(x, robust); info <- x$info; P <- c("INTRCPT", toupper(x$spec$l1$var))
  cat("\nFinal estimation of fixed effects", if (robust) " (with robust standard errors)", ":\n\n", sep = "")
  cat(sprintf("%-34s %12s %12s %9s %8s %8s\n", "Fixed Effect", "Coefficient", "Standard", "t-ratio", "Approx.", "p-value"))
  cat(sprintf("%-34s %12s %12s %9s %8s %8s\n", "", "", "error", "", "d.f.", ""))
  prevc <- NA; prev1 <- ""
  for (i in seq_len(nrow(fe))) {
    cg <- if (is.na(info$category[i])) "" else paste0("(", info$category[i], ")")
    if (!is.na(info$category[i]) && !identical(info$category[i], prevc)) { cat("For Category", info$category[i], "\n"); prevc <- info$category[i]; prev1 <- "" }
    if (is.na(info$l1[i])) {
      left <- sub(",.*", "", fe$effect[i]); cat(sprintf("For %s,\n", left))
      left <- paste0("    ", G$d, i - sum(!is.na(info$l1)))
    } else {
      if (info$l1[i] != prev1) { cat(sprintf("For %s, %s%d%s\n", .lvl1name(info$l1[i], FALSE), G$b, match(info$l1[i], P) - 1, cg)); prev1 <- info$l1[i] }
      left <- if (!is.null(info$l3) && !is.na(info$l3[i]))
        paste0("    ", .lvl2name(info$l2[i]), "/", if (info$l3[i] == "INTRCPT") "INTRCPT3" else info$l3[i], ", ", G$g, info$label[i], cg)
      else paste0("    ", .lvl2name(info$l2[i]), ", ", G$g, info$label[i], cg)
    }
    cat(sprintf("%s %12s %12s %9s %8d %8s\n", format(left, width = 34), .fmt(fe$coefficient[i]), .fmt(fe$se[i]),
                formatC(fe$t[i], format = "f", digits = 3), as.integer(fe$df[i]), .fmt_p(fe$p[i])))
  }
}

#' @export
print.hlm_cat_fit <- function(x, ...) {
  G <- .greek(); M <- x$categories
  cat("Method of estimation:", .method_label(x$spec$settings), "\n")
  pql <- identical(x$method, "PQL")
  cat("Level-1 units:", x$n, "   Level-2 units:", x$J, if (!is.na(x$K)) paste("   Level-3 units:", x$K), if (pql) "   Macro iterations:" else "   Newton iterations:", x$iterations,
      if (!x$converged) "(NOT converged)" else "", "\n")
  cat("Outcome categories (values of ", toupper(x$spec$outcome), "): ", paste(x$levels_y, collapse = ", "),
      " are categories 0 to ", M - 1, "\n\n", sep = "")
  cat(.equations(x$spec), sep = "\n")
  cat("\n", G$s, " = 1.00000\n\n", G$t, "\n", sep = "")
  lab <- sub("^INTRCPT", "INTRCPT1", rownames(x$tau2))
  for (i in seq_len(nrow(x$tau2))) cat(sprintf("  %-22s", lab[i]), paste(formatC(x$tau2[i, ], format = "f", digits = 5, width = 11), collapse = ""), "\n", sep = "")
  if (nrow(x$tau2) > 1) {
    cat("\n", G$t, " (as correlations)\n", sep = ""); Cm <- stats::cov2cor(x$tau2)
    for (i in seq_len(nrow(Cm))) cat(sprintf("  %-22s", lab[i]), paste(formatC(Cm[i, ], format = "f", digits = 3, width = 8), collapse = ""), "\n", sep = "")
  }
  if (length(x$tau3)) {
    cat("\n", G$t, " (level 3)\n", sep = ""); l3 <- rownames(x$tau3)
    for (i in seq_len(nrow(x$tau3))) cat(sprintf("  %-22s", l3[i]), paste(formatC(x$tau3[i, ], format = "f", digits = 5, width = 11), collapse = ""), "\n", sep = "")
  }
  vc <- .cat_varcomp(x)
  if (!is.null(x$unit_ols)) {
    cat(sprintf("\n%-28s %s\n", "Random coefficient", "Reliability estimate"))
    for (i in seq_len(nrow(vc))) cat(sprintf("  %-28s %8.3f\n", if (vc$level[i] == 2) lab[i] else vc$effect[i], vc$reliability[i]))
  }
  cmb <- x$combined
  if (!is.null(cmb)) {
    if (isTRUE(cmb$imputed_data)) cat("\nThe averaged results for this run over", cmb$M, "imputed data sets\n")
    else cat("\nThe averaged results for this run over", cmb$M, "data sets or plausible values (", paste(toupper(cmb$outcomes), collapse = ", "), ")\n")
    cat("(Standard errors by Rubin's rules; no deviance is given for averaged results.)\n")
  }
  .cat_print_fixed(x, FALSE); .cat_print_fixed(x, TRUE)
  # (HLM's note under the robust table when any d.f. is below 20, as for other models)
  if (any(.cat_fixed(x, TRUE)$df < 20, na.rm = TRUE))
    cat("\nThe robust standard errors are appropriate for datasets having a moderate to large number\nof level-2 units. These data do not meet this criterion.\n")
  fe <- .cat_fixed(x); z <- stats::qt(0.975, fe$df)
  if (!is.null(x$fmi)) {
    cat("\nFraction of missing information (model-based, robust) \n")
    for (k in seq_along(x$fmi)) cat(sprintf("    %s %10.5f %10.5f\n", format(fe$effect[k], width = 30), x$fmi[k], x$fmi_robust[k]))
  }
  cat("\nOdds ratios: exp(coefficient), with 95% confidence intervals\n")
  for (i in seq_len(nrow(fe))) cat(sprintf("    %s %10.6f   (%.3f, %.3f)\n", format(fe$effect[i], width = 30), fe$odds_ratio[i],
                                         exp(fe$coefficient[i] - z[i] * fe$se[i]), exp(fe$coefficient[i] + z[i] * fe$se[i])))
  cat("\nFinal estimation of variance components\n\n")
  if (!pql && is.null(x$unit_ols)) {
    # (full ML by quadrature: the variances' standard errors in place of HLM's chi-squares)
    cat(sprintf("%-28s %10s %12s %12s\n", "Random Effect", "Standard", "Variance", "Standard"))
    cat(sprintf("%-28s %10s %12s %12s\n", "", "Deviation", "Component", "error"))
    tse <- if (length(x$tau_se)) sqrt(pmax(0, diag(x$tau_se)))[.vech_pairs(nrow(x$tau2))[, 1] == .vech_pairs(nrow(x$tau2))[, 2]] else rep(NA, nrow(vc))
    for (i in seq_len(nrow(vc))) {
      k <- sub("\\(.*", "", vc$effect[i]); cat_ <- regmatches(vc$effect[i], regexpr("\\(.*\\)", vc$effect[i]))
      nm <- paste0(.lvl1name(k, FALSE), cat_, ", u", match(k, c("INTRCPT", toupper(x$spec$l1$var))) - 1, cat_)
      cat(sprintf("%-28s %10s %12s %12s\n", nm, formatC(vc$sd[i], format = "f", digits = 5), formatC(vc$variance[i], format = "f", digits = 5),
                  if (is.na(tse[i])) "" else formatC(tse[i], format = "f", digits = 5)))
    }
    if (isTRUE(x$boundary)) cat(.boundary_note())
    cat(sprintf("\nDeviance = %s\nNumber of estimated parameters = %d\n", formatC(x$deviance, format = "f", digits = 6), as.integer(x$npar)))
    cat(sprintf("(%s, %d quadrature point%s per random effect%s)\n", if (x$points == 1) "Laplace approximation" else "adaptive Gauss-Hermite quadrature",
                as.integer(x$points), if (x$points == 1) "" else "s", if (isTRUE(x$spec$settings$agq_supermix)) "; SuperMix's estimates" else ""))
    return(invisible(x))
  }
  cat(sprintf("%-28s %10s %12s %7s %12s %8s\n", "Random Effect", "Standard", "Variance", "d.f.", "chi-square", "p-value"))
  cat(sprintf("%-28s %10s %12s\n", "", "Deviation", "Component"))
  ul <- sub("^INTRCPT", "INTRCPT1", vc$effect)
  q <- if (x$family == "multinomial") length(x$tau2) else 0
  for (i in seq_len(nrow(vc))) {
    if (vc$level[i] == 3) {
      if (i == 1 || vc$level[i - 1] != 3) cat("Level 3\n")
      cat(sprintf("%-28s %10s %12s %7s %12s %8s\n", vc$effect[i], formatC(vc$sd[i], format = "f", digits = 5), formatC(vc$variance[i], format = "f", digits = 5),
                  if (is.na(vc$df[i])) "" else as.integer(vc$df[i]), if (is.na(vc$chisq[i])) "" else formatC(vc$chisq[i], format = "f", digits = 5), if (is.na(vc$p[i])) "" else .fmt_p(vc$p[i])))
      next
    }
    k <- sub("\\(.*", "", vc$effect[i]); cat_ <- regmatches(vc$effect[i], regexpr("\\(.*\\)", vc$effect[i]))
    nm <- paste0(.lvl1name(k, FALSE), cat_, ", ", if (length(x$tau3)) "r" else "u", match(k, c("INTRCPT", toupper(x$spec$l1$var))) - 1, cat_)
    cat(sprintf("%-28s %10s %12s %7d %12s %8s\n", nm, formatC(vc$sd[i], format = "f", digits = 5), formatC(vc$variance[i], format = "f", digits = 5),
                as.integer(vc$df[i]), formatC(vc$chisq[i], format = "f", digits = 5), .fmt_p(vc$p[i])))
  }
  if (is.null(cmb)) cat("\n(PQL gives no deviance, as in HLM.)\n")
  .print_boundary(x)
  invisible(x)
}

# The specification for one category of a multinomial outcome: the shared
# level-2 equations, with any set for that category by level2(category = m).
.cat_spec <- function(spec, m) {
  ov <- spec$l2cat[[as.character(m)]]
  for (k in names(ov)) spec$l2[[k]] <- ov[[k]]
  if (spec$levels == 3) {
    for (k in names(ov)) {   # level-3 equations follow a category's own level-2 terms
      keep <- .slash(k, names(.eq_terms(spec$l2[[k]])))
      for (nm in names(spec$l3)) if (startsWith(nm, paste0(k, "/")) && !nm %in% keep) spec$l3[[nm]] <- NULL
      for (nm in keep) if (is.null(spec$l3[[nm]])) spec$l3[[nm]] <- list(preds = character(0), center = character(0), random = FALSE)
    }
    o3 <- spec$l3cat[[as.character(m)]]
    for (nm in names(o3)) spec$l3[[nm]] <- o3[[nm]]
  }
  spec$l2cat <- NULL; spec$l3cat <- NULL
  spec
}
