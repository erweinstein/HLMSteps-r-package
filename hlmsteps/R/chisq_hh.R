# Variance-component chi-squares for HLMHCM models (decompiled from
# hlmhcm.exe 8.2, function 0x41aef0; exact on HLMHCM's runs, Nov 14).
#
# With V = sigma^2 I + Z_e T Z_e' (level-2 random effects integrated out)
# and e = y - X gamma:
#  1. Columns, jointly: c-hat = A^-1 c with
#       A = Zc'V^-1 Zc - sum_r Zc'V^-1 Zb_r M_r Zb_r'V^-1 Zc,
#       c = Zc'V^-1 e  - sum_r Zc'V^-1 Zb_r M_r Zb_r'V^-1 e,
#     M_r = (Zb_r'V^-1 Zb_r + Omega^-1)^-1 (row effects integrated out).
#     chi-square = sum over columns of c-hat^2 / Var, d.f. = C - 1.
#  2. Rows: b-hat_r = (Zb_r'V^-1 Zb_r)^-1 Zb_r'V^-1 (e - Zc c-hat), for rows whose
#     matrix has condition number at most 1e6 times its size; d.f. = rows used.
#  3. Level-2 units in those rows: OLS of e - Zc c-hat - Zb b-hat on Z_e,
#     divided by sigma^2 (Z_e'Z_e)^-1; d.f. = n2 - (rows used) - C - 1.
# HLMHCM 8.2 has three slips that compat = TRUE reproduces:
#  - when a row fails the check in step 2, HLMHCM doesn't move its pointer into
#    the list of level-2 units (sorted by row), so every later row is computed
#    with the level-2 units of the row before it (rows in order of their IDs);
#  - the column statistics are divided by the posterior variances,
#    diag((A + I (x) Delta^-1)^-1), instead of diag(A^-1);
#  - in step 3 every level-2 unit has the column estimate of the last
#    level-2 unit's column subtracted, instead of its own column's.
.hh_chisq <- function(fit, compat = FALSE) {
  b <- fit$build; s2 <- fit$sigma2
  m <- function(z) if (length(z)) do.call(cbind, z) else matrix(0, b$n, 0)
  Ze <- m(b$ze); Zb <- m(b$zb); Zc <- m(b$zc); e <- b$y - drop(b$X %*% fit$gamma)
  qe <- ncol(Ze); qb <- ncol(Zb); qc <- ncol(Zc); R <- b$R; C <- b$C
  good <- function(A) .spd_ok(A)
  stud <- split(seq_len(b$n), b$g2)
  Vi <- lapply(stud, function(i) { Zi <- Ze[i, , drop = FALSE]; solve(diag(s2, length(i)) + Zi %*% fit$tau %*% t(Zi)) })
  srow <- vapply(stud, function(i) b$rid[i[1]], 1); scol <- vapply(stud, function(i) b$cid[i[1]], 1)
  pos <- function(k) (k - 1) * qc + seq_len(qc)
  # per-student cross-products
  cp <- lapply(seq_along(stud), function(j) { i <- stud[[j]]; W <- Vi[[j]]
    zb <- Zb[i, , drop = FALSE]; zc <- Zc[i, , drop = FALSE]
    list(bb = crossprod(zb, W %*% zb), be = crossprod(zb, W %*% e[i]), cb = crossprod(zc, W %*% zb),
         rbb = crossprod(zb) / s2, rbe = crossprod(zb, e[i]) / s2,
         cc = crossprod(zc, W %*% zc), ce = crossprod(zc, W %*% e[i])) })
  out <- list()
  chat <- matrix(0, C, qc)
  if (qc) {
    A <- matrix(0, C * qc, C * qc); cv <- numeric(C * qc)
    for (j in seq_along(stud)) { p <- pos(scol[j]); A[p, p] <- A[p, p] + cp[[j]]$cc; cv[p] <- cv[p] + cp[[j]]$ce }
    if (qb) {
      Lo <- .psd_root(fit$omega, 1)
      for (r in seq_len(R)) { js <- which(srow == r); if (!length(js)) next
        G <- Reduce(`+`, lapply(js, function(j) cp[[j]]$bb)); h <- Reduce(`+`, lapply(js, function(j) cp[[j]]$be))
        B <- matrix(0, C * qc, qb); for (j in js) { p <- pos(scol[j]); B[p, ] <- B[p, ] + cp[[j]]$cb }
        Mr <- Lo %*% solve(diag(qb) + t(Lo) %*% G %*% Lo, t(Lo))
        A <- A - B %*% Mr %*% t(B); cv <- cv - drop(B %*% Mr %*% h) }
    }
    Ai <- tryCatch(solve(A), error = function(e) NULL)
    if (!is.null(Ai)) {
      chat <- matrix(drop(Ai %*% cv), C, qc, byrow = TRUE)
      Vc <- if (compat) { Ld <- .psd_root(fit$delta, 1); P <- kronecker(diag(C), Ld)
        P %*% solve(diag(C * qc) + t(P) %*% A %*% P, t(P)) } else Ai
      vd <- matrix(diag(Vc), C, qc, byrow = TRUE)
      out$col <- stats::setNames(colSums(chat^2 / vd), names(b$zc)); out$col_df <- C - 1
    }
  }
  bhat <- matrix(NA_real_, R, qb); used_r <- rep(qb == 0, R)
  if (qb) {
    ch <- numeric(qb)
    D <- fit$spec$data; rid_val <- b$d[[D$row_id]][!duplicated(b$rid)][order(unique(b$rid))]
    sid_val <- vapply(stud, function(i) b$d[[D$id2]][i[1]], b$d[[D$id2]][1])
    rows <- if (compat) order(rid_val) else seq_len(R)
    lst <- unlist(lapply(rows, function(r) { js <- which(srow == r); js[order(sid_val[js])] }))
    ptr <- 0
    for (r in rows) { js <- which(srow == r); if (!length(js)) next
      tk <- if (compat) lst[ptr + seq_along(js)] else js
      cor <- function(a, b2) Reduce(`+`, lapply(tk, function(j) cp[[j]][[a]] - cp[[j]][[b2]]))
      G <- Reduce(`+`, lapply(js, function(j) cp[[j]]$rbb)) - cor("rbb", "bb")
      if (!good(G)) next
      h <- Reduce(`+`, lapply(js, function(j) cp[[j]]$rbe - (if (qc) t(cp[[j]]$cb) %*% chat[scol[j], ] else 0))) - cor("rbe", "be")
      Gi <- solve(G)
      bhat[r, ] <- drop(Gi %*% h); used_r[r] <- TRUE; ch <- ch + bhat[r, ]^2 / diag(Gi); ptr <- ptr + length(js) }
    out$row <- stats::setNames(ch, names(b$zb)); out$row_df <- sum(used_r)
  }
  if (qe) {
    cstar <- scol[length(stud)]
    ch <- numeric(qe); nu <- 0
    for (j in seq_along(stud)) { i <- stud[[j]]; r <- srow[j]; if (!used_r[r]) next
      Zj <- Ze[i, , drop = FALSE]; ZZ <- crossprod(Zj); if (qr(ZZ)$rank < qe) next
      o <- e[i] - (if (qc) drop(Zc[i, , drop = FALSE] %*% chat[if (compat) cstar else scol[j], ]) else 0) -
        (if (qb) drop(Zb[i, , drop = FALSE] %*% bhat[r, ]) else 0)
      Zi <- solve(ZZ); ch <- ch + drop(Zi %*% crossprod(Zj, o))^2 / (s2 * diag(Zi)); nu <- nu + 1 }
    out$level2 <- stats::setNames(ch, names(b$ze)); out$level2_df <- b$J2 - sum(used_r) - C - 1
    out$n_used2 <- nu
  }
  out$n_used_rows <- sum(used_r)
  out
}

# HLM's check before inverting a unit's matrix: positive definite (its
# inverse routine is Cholesky-based), with 2-norm condition number at most
# 1e6 times its size.
.spd_ok <- function(A) {
  if (!all(is.finite(A)) || inherits(tryCatch(chol(A), error = function(e) e), "error")) return(FALSE)
  d <- svd(A, 0, 0)$d
  min(d) > 0 && max(d) / min(d) <= 1e6 * nrow(A)
}
