# Reliabilities and variance-component chi-squares for four-level models,
# as HLM4 prints them (worked out from HLM4 8.2 runs, Nov 14).
#
# For each unit at level l (2, 3 or 4), the GLS estimate of its random
# effects from its own data: the columns of Z_l regressed on the residuals
# from the fixed part (y - X delta), with the random effects of the levels
# below l integrated out (sigma^2 I at level 2). Its covariance is
# sigma^2 (Z' W Z)^-1.
#  - Level 4: chi-square = sum over schools of b^2 / Var(b).
#  - Levels 2 and 3: the same, after first subtracting the next level up's
#    estimate (Z_{l+1} b_{l+1}, itself from the residuals y - X delta).
#  - Reliability: mean over units of tau / (tau + Var(b)).
#  - d.f.: units with sufficient data - (level-3 units) x (random level-3
#    coefficients in the equation's chain) - (level-4 units) x (random
#    level-4 coefficients in it) - (coefficients in the equation).
.psd_root <- function(Tm, s2) {
  q <- nrow(Tm); if (!q) return(matrix(0, 0, 0))
  tryCatch(t(chol(Tm / s2)), error = function(e) {
    ev <- eigen(Tm / s2, symmetric = TRUE); ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), q) })
}

.h4_vc <- function(fit) {
  b <- fit$build; s2 <- fit$sigma2; spec <- fit$spec
  e <- b$y - drop(b$X %*% fit$gamma)
  L2 <- .psd_root(fit$tau2, s2); L3 <- .psd_root(fit$tau3, s2)
  Z2 <- b$Z2; Z3 <- b$Z3; Z4 <- b$Z4
  q2 <- ncol(Z2); q3 <- ncol(Z3); q4 <- ncol(Z4)
  # A' W A within one level-2 unit, W = (I + Z2 L2 L2' Z2')^-1
  w2 <- function(i, A) {
    S <- crossprod(A); if (!q2) return(S)
    ZL <- Z2[i, , drop = FALSE] %*% L2; ZA <- crossprod(ZL, A)
    S - crossprod(ZA, solve(diag(q2) + crossprod(ZL), ZA))
  }
  # ... within one level-3 unit (level-2 and level-3 effects integrated out)
  w3 <- function(i, A) {
    na <- ncol(A); B <- if (q3) cbind(A, Z3[i, , drop = FALSE] %*% L3) else A
    S <- Reduce(`+`, lapply(split(seq_along(i), b$g2[i]), function(r) w2(i[r], B[r, , drop = FALSE])))
    if (!q3) return(S)
    a <- seq_len(na); z <- na + seq_len(q3)
    S[a, a, drop = FALSE] - S[a, z, drop = FALSE] %*% solve(diag(q3) + S[z, z, drop = FALSE], S[z, a, drop = FALSE])
  }
  gls <- function(S, q) {
    A <- S[seq_len(q), seq_len(q), drop = FALSE]
    if (!q || rcond(A) < 1e-12) return(NULL)
    Ai <- solve(A); list(b = drop(Ai %*% S[seq_len(q), q + 1]), V = s2 * Ai)
  }
  idx2 <- split(seq_along(e), b$g2); idx3 <- split(seq_along(e), b$g3); idx4 <- split(seq_along(e), b$g4)
  b4 <- if (q4) lapply(idx4, function(i) gls(Reduce(`+`, lapply(split(seq_along(i), b$g3[i]), function(r)
    w3(i[r], cbind(Z4[i[r], , drop = FALSE], e[i[r]])))), q4)) else list()
  up <- function(i, Z, est) if (is.null(est)) NA else drop(Z[i, , drop = FALSE] %*% est$b)
  b3 <- if (q3) lapply(idx3, function(i) gls(Reduce(`+`, lapply(split(seq_along(i), b$g2[i]), function(r)
    w2(i[r], cbind(Z3[i[r], , drop = FALSE], e[i[r]])))), q3)) else list()
  sumup <- function(est, Tm, labs, dev) {
    ok <- !vapply(est, is.null, TRUE) & !is.na(dev)
    if (!any(ok)) return(list(chisq = stats::setNames(rep(NA_real_, length(labs)), labs), rel = NA, n = 0))
    vd <- t(vapply(est[ok], function(z) diag(z$V), numeric(length(labs)))); if (length(labs) == 1) vd <- matrix(vd, ncol = 1)
    bb <- t(vapply(est[ok], function(z) z$b, numeric(length(labs)))); if (length(labs) == 1) bb <- matrix(bb, ncol = 1)
    list(chisq = stats::setNames(colSums(bb^2 / vd), labs),
         rel = stats::setNames(vapply(seq_along(labs), function(k) mean(Tm[k, k] / (Tm[k, k] + vd[, k])), 1), labs), n = sum(ok))
  }
  out <- list()
  # level 4
  if (q4) { s4 <- sumup(b4, fit$tau4, colnames(Z4), rep(0, length(b4))); out$chisq4 <- s4$chisq; out$reliability4 <- s4$rel; out$n_suff4 <- s4$n }
  # level 3: residuals minus the level-4 unit's estimate
  if (q3) {
    l_of <- vapply(idx3, function(i) b$g4[i[1]], 1)
    r3 <- lapply(seq_along(idx3), function(k) { i <- idx3[[k]]
      o <- e[i] - if (q4) up(i, Z4, b4[[l_of[k]]]) else 0
      if (anyNA(o)) return(NULL)
      gls(Reduce(`+`, lapply(split(seq_along(i), b$g2[i]), function(r) w2(i[r], cbind(Z3[i[r], , drop = FALSE], o[r])))), q3) })
    s3 <- sumup(r3, fit$tau3, colnames(Z3), rep(0, length(r3))); out$chisq3 <- s3$chisq; out$reliability3 <- s3$rel; out$n_suff3 <- s3$n
  }
  # level 2: residuals minus the level-3 unit's estimate (or level 4's, with no level-3 random effects)
  if (q2) {
    r2 <- lapply(idx2, function(i) {
      o <- e[i] - if (q3) up(i, Z3, b3[[b$g3[i[1]]]]) else if (q4) up(i, Z4, b4[[b$g4[i[1]]]]) else 0
      Zj <- Z2[i, , drop = FALSE]
      if (anyNA(o) || length(i) < q2 || qr(Zj)$rank < q2) return(NULL)
      gls(crossprod(cbind(Zj, o)), q2) })
    s2_ <- sumup(r2, fit$tau2, colnames(Z2), rep(0, length(r2))); out$chisq2 <- s2_$chisq; out$reliability2 <- s2_$rel; out$n_suff2 <- s2_$n
  }
  # d.f.
  K <- fit$K; L <- fit$L
  r4of <- function(k3) { eq <- spec$l3[[k3]]; sum(vapply(names(.eq_terms(eq)), function(t) isTRUE(spec$l4[[paste(k3, t, sep = "/")]]$random), TRUE)) }
  if (q2) out$chisq_df2 <- stats::setNames(vapply(colnames(Z2), function(p) {
    eq <- spec$l2[[p]]; k3s <- paste(p, names(.eq_terms(eq)), sep = "/")
    out$n_suff2 - K * sum(vapply(k3s, function(k) isTRUE(spec$l3[[k]]$random), TRUE)) - L * sum(vapply(k3s, r4of, 1)) - length(.eq_terms(eq)) }, 1), colnames(Z2))
  if (q3) out$chisq_df3 <- stats::setNames(vapply(colnames(Z3), function(k3) out$n_suff3 - L * r4of(k3) - length(.eq_terms(spec$l3[[k3]])), 1), colnames(Z3))
  if (q4) out$chisq_df4 <- stats::setNames(vapply(colnames(Z4), function(k4) out$n_suff4 - length(.eq_terms(spec$l4[[k4]])), 1), colnames(Z4))
  out
}

# Variance-component table for a four-level fit, in HLM4's layout.
.h4_vc_table <- function(fit) {
  u <- fit$unit_ols; compat <- fit$spec$settings$compat
  P <- c("INTRCPT", toupper(fit$spec$l1$var))
  nm <- function(z, lev) c("INTRCPT1", "INTRCPT2", "INTRCPT3")[lev]
  lab <- function(k) { z <- strsplit(k, "/")[[1]]; paste(vapply(seq_along(z), function(i) if (z[i] == "INTRCPT") c("INTRCPT1", "INTRCPT2", "INTRCPT3")[i] else z[i], ""), collapse = "/") }
  idx <- function(k) { z <- strsplit(k, "/")[[1]]; p <- match(z[1], P) - 1
    s <- if (length(z) > 1) { eq <- fit$spec$l2[[z[1]]]; if (z[2] == "INTRCPT") 0 else match(z[2], toupper(eq$preds)) }
    t <- if (length(z) > 2) { eq <- fit$spec$l3[[paste(z[1], z[2], sep = "/")]]; if (z[3] == "INTRCPT") 0 else match(z[3], toupper(eq$preds)) }
    paste0(p, s, t) }
  g <- function(x, k) if (is.null(x)) NA_real_ else unname(x[k])
  mk <- function(level, Tm, sym, ch, df, rel) {
    if (!length(Tm)) return(NULL); k <- colnames(Tm)
    data.frame(level = level, effect = paste0(vapply(k, lab, ""), ", ", sym, vapply(k, idx, "")), sd = sqrt(diag(Tm)), variance = diag(Tm),
               df = vapply(k, function(z) g(df, z), 1), chisq = vapply(k, function(z) g(ch, z), 1),
               reliability = vapply(k, function(z) g(rel, z), 1), stringsAsFactors = FALSE)
  }
  # (no level-1 row for a PQL fit, whose level-1 variance is fixed by the outcome's distribution)
  e1 <- if (!identical(fit$method, "PQL") || isTRUE(is.finite(fit$sigma2)))
    data.frame(level = 1, effect = "level-1, e", sd = sqrt(fit$sigma2), variance = fit$sigma2, df = NA, chisq = NA, reliability = NA)
  out <- rbind(mk(2, fit$tau2, "r", u$chisq2, u$chisq_df2, u$reliability2), e1,
               mk(3, fit$tau3, "u", u$chisq3, u$chisq_df3, u$reliability3), mk(4, fit$tau4, "v", u$chisq4, u$chisq_df4, u$reliability4))
  out$p <- ifelse(is.na(out$chisq), NA, p_chisq(out$chisq, out$df, compat))
  rownames(out) <- NULL
  out
}
