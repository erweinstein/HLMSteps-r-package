# Variance-component chi-squares for three-level cross-classified models (HCM3),
# worked out from hcm3.exe 8.2 (function 0x42edc0) and checked on HCM3's runs
# (exact at HCM3's own estimates, Nov 14). With e = y - X delta:
#  1. Clusters: the GLS estimate of each cluster's random effects from all the
#     data, with row and column effects integrated out; chi-square = sum of
#     d^2 / Var(d); d.f. = clusters used - p.
#  2. Columns, jointly: c-hat = A^-1 Zc'Vb^-1 (e - Zd d-hat), A = Zc'Vb^-1 Zc, with
#     row effects integrated out (Vb); d.f. = C - p (clusters used + 1).
#     If A can't be inverted, HCM3 reports the column and row chi-squares as
#     not computable.
#  3. Rows: OLS within each row of e - Zd d-hat - Zc c-hat, divided by
#     sigma^2 (Z'Z)^-1, over rows with sufficient data; d.f. = rows used - p.
# p = the number of fixed effects (delta's) in the equation of the coefficient
# that varies.
.h3_chisq <- function(fit) {
  b <- fit$build; f <- fit$fin; facs <- f$facs; s2 <- fit$sigma2
  e <- b$y - drop(b$X %*% fit$gamma)
  Zb <- facs[[1]]$Z; Zc <- facs[[2]]$Z; Zd <- facs[[3]]$Z
  qb <- facs[[1]]$q; qc <- facs[[2]]$q; qd <- facs[[3]]$q; R <- facs[[1]]$U; C <- facs[[2]]$U; L <- facs[[3]]$U
  lam <- function(Tm, U) if (nrow(Tm)) kronecker(Matrix::Matrix(.psd_root(Tm, s2), sparse = TRUE), Matrix::Diagonal(U)) else Matrix::Matrix(0, 0, 0, sparse = TRUE)
  # sigma^2 X'V^-1 Y with the random effects in Zr (factor Lr) integrated out
  vcross <- function(Zr, Lr, X, Y) {
    XY <- Matrix::crossprod(X, Y); if (!ncol(Zr)) return(as.matrix(XY))
    ZL <- Zr %*% Lr; A <- Matrix::forceSymmetric(Matrix::crossprod(ZL) + Matrix::Diagonal(ncol(ZL)))
    ch <- Matrix::Cholesky(A, LDL = FALSE, perm = TRUE)
    as.matrix(XY - Matrix::crossprod(Matrix::crossprod(ZL, X), Matrix::solve(ch, Matrix::crossprod(ZL, Y), system = "A")))
  }
  p_of <- function(nm) {   # number of delta's in the equation of random effect nm
    z <- strsplit(nm, "/")[[1]]; I <- b$info
    if (length(z) == 3) return(sum(I$p == z[1] & I$term == z[2] & I$l3pred == z[3]))
    sum(I$p == z[1] & I$term == z[2])
  }
  out <- list()
  # 1. clusters
  dhat <- numeric(ncol(Zd)); used_d <- rep(FALSE, L)
  if (qd) {
    Zbc <- cbind(Zb, Zc); Lbc <- Matrix::bdiag(lam(fit$tau_row, R), lam(fit$tau_col, C))
    S <- vcross(Zbc, Lbc, Zd, cbind(Zd, e)); ch <- numeric(qd)
    for (u in seq_len(L)) { k <- (seq_len(qd) - 1) * L + u; A <- S[k, k, drop = FALSE]
      if (!.spd_ok(A)) next
      Ai <- solve(A); dhat[k] <- drop(Ai %*% S[k, ncol(S)]); used_d[u] <- TRUE; ch <- ch + dhat[k]^2 / (s2 * diag(Ai)) }
    out$cluster <- stats::setNames(ch, names(b$zd))
    out$cluster_df <- stats::setNames(sum(used_d) - vapply(names(b$zd), p_of, 1), names(b$zd))
  }
  ed <- e - drop(as.matrix(Zd %*% dhat))
  # 2. columns
  chat <- numeric(ncol(Zc)); col_ok <- qc == 0
  if (qc) {
    S <- vcross(Zb, lam(fit$tau_row, R), Zc, cbind(Zc, ed)); A <- S[, seq_len(ncol(Zc)), drop = FALSE]
    Ai <- tryCatch({ chol(A); solve(A) }, error = function(e) NULL)
    if (!is.null(Ai)) {
      col_ok <- TRUE; chat <- drop(Ai %*% S[, ncol(S)])
      out$col <- stats::setNames(colSums(matrix(chat^2 / (s2 * diag(Ai)), C, qc)), names(b$zc))
      out$col_df <- stats::setNames(C - vapply(names(b$zc), p_of, 1) * (sum(used_d) + 1), names(b$zc))
    }
  }
  # 3. rows
  if (qb && col_ok) {
    ec <- ed - drop(as.matrix(Zc %*% chat)); ch <- numeric(qb); nu <- 0
    for (u in seq_len(R)) { k <- (seq_len(qb) - 1) * R + u; i <- which(b$rid == u)
      Zi <- as.matrix(Zb[i, k, drop = FALSE]); ZZ <- crossprod(Zi); if (!.spd_ok(ZZ)) next
      Zinv <- solve(ZZ); ch <- ch + drop(Zinv %*% crossprod(Zi, ec[i]))^2 / (s2 * diag(Zinv)); nu <- nu + 1 }
    out$row <- stats::setNames(ch, names(b$zr)); out$row_df <- stats::setNames(nu - vapply(names(b$zr), p_of, 1), names(b$zr))
    out$n_rows_used <- nu
  }
  out$n_clusters_used <- sum(used_d)
  out
}
