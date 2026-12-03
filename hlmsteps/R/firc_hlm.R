# HLM's own FIRC estimates (found Nov 24, 2026, in hlm2.exe and checked against
# HLM2 and HLM3 runs to all printed digits).
#
# FIRC:Y sets the same flag as VAGUEPRIOR:Y. HLM then runs its usual EM with the full
# covariance matrix T of the random effects, the fixed intercept included: each
# iteration estimates T from the units' posterior first and second moments, inverts
# it, and sets the intercept's row and column of T^-1 to zero before the E-step (a
# flat prior on the intercept; hlm2.exe, function 0x140037f70). So the slopes' prior
# precision is the slope block of T^-1, i.e. their covariance *conditional on the
# intercept*, T_ss - T_si T_ii^-1 T_is, while the printed tau is T_ss itself. T_si
# and T_ii come from the intercepts' posterior moments, which depend on where the
# slopes' predictors are centered, so the estimates do too; with the predictors
# centered so that T_si is near 0 they are close to the maximum of the FIRC
# likelihood. In HLM3 the same is done for the level-3 intercepts (T3).

# EM fixed point. Units are the level-2 units (two levels) or level-3 units (three
# levels: each unit's random effects are its level-3 effects followed by each
# child's level-2 effects). icol: the intercept column of the top-level Z.
# The level-2 effects are integrated out child by child (Woodbury), so every step
# works on per-child cross-products held in arrays [unit, row, col].
.bmm <- function(A, B) {               # batched A %*% B
  n <- dim(A)[1]; p <- dim(A)[2]; q <- dim(A)[3]; r <- dim(B)[3]
  out <- array(0, c(n, p, r))
  for (i in seq_len(p)) for (j in seq_len(r)) { s <- 0; for (k in seq_len(q)) s <- s + A[, i, k] * B[, k, j]; out[, i, j] <- s }
  out
}
.btr <- function(A) aperm(A, c(1, 3, 2))
.binv <- function(A) {                 # batched inverse (Gauss-Jordan; symmetric positive definite input)
  n <- dim(A)[1]; q <- dim(A)[2]; B <- array(0, dim(A)); for (i in seq_len(q)) B[, i, i] <- 1
  for (k in seq_len(q)) {
    pk <- A[, k, k]; A[, k, ] <- A[, k, ] / pk; B[, k, ] <- B[, k, ] / pk
    for (i in seq_len(q)[-k]) { f <- A[, i, k]; A[, i, ] <- A[, i, ] - f * A[, k, ]; B[, i, ] <- B[, i, ] - f * B[, k, ] }
  }
  B
}
.bsum <- function(A, g, ng) { d <- dim(A); out <- array(0, c(ng, d[2], d[3]))
  for (i in seq_len(d[2])) for (j in seq_len(d[3])) out[, i, j] <- rowsum(A[, i, j], g, reorder = FALSE)[, 1]; out }
.bcp <- function(A, B, g) {            # per-group crossprod(A, B): array [group, ncol(A), ncol(B)]
  out <- array(0, c(length(unique(g)), ncol(A), ncol(B)))
  for (i in seq_len(ncol(A))) for (j in seq_len(ncol(B))) out[, i, j] <- rowsum(A[, i] * B[, j], g, reorder = FALSE)[, 1]
  out
}
.brep <- function(M, n) array(rep(M, each = n), c(n, dim(M)))
.firc_hlm_em <- function(y, X, Zt, gt, icol, Z2 = NULL, g2 = NULL, start, maxit = 200000, tol = 1e-11, fix_s2 = NULL, accel = TRUE, conv_schur = FALSE,
                         s2_df = 0) {
  # s2_df: sigma^2 = (expected SS) / (N - s2_df); HLM2's weighted runs use N - q, q the
  # number of random effects, the unit intercept included (checked on HSB, Dec 3, 2026)
  # fix_s2: keep sigma^2 at this value (PQL working models). accel: SQUAREM extrapolation
  # (off in PQL runs, where an intercept can drift without limit). conv_schur: judge
  # convergence by the slopes' conditional covariance, T2 and sigma^2, leaving out the
  # intercepts' own variance (which grows without limit when a unit's outcome never varies). The result also holds the
  # posterior means of the random effects (u: top level, r: level 2) and, for each
  # case, the indices of its top-level unit (ku) and level-2 unit (kr).
  N <- length(y); qt <- ncol(Zt); p <- ncol(X); q2 <- if (is.null(Z2)) 0 else ncol(Z2)
  y <- matrix(y, ncol = 1)
  if (q2) { ch <- interaction(gt, g2, drop = TRUE, lex.order = TRUE); ch <- factor(ch, levels = unique(ch)) } else ch <- factor(gt, levels = unique(gt))
  cg <- as.integer(ch); kt <- factor(gt, levels = unique(gt)); kc <- as.integer(kt[!duplicated(cg)]); Kt <- nlevels(kt); Nc <- nlevels(ch)
  S33 <- .bcp(Zt, Zt, cg); S3x <- .bcp(Zt, X, cg); S3y <- .bcp(Zt, y, cg)
  Sxx <- .bcp(X, X, cg); Sxy <- .bcp(X, y, cg); Syy <- .bcp(y, y, cg)
  if (q2) { S22 <- .bcp(Z2, Z2, cg); S23 <- .bcp(Z2, Zt, cg); S2x <- .bcp(Z2, X, cg); S2y <- .bcp(Z2, y, cg) }
  # One EM step (HLM's iteration) from (T, T2, s2); SQUAREM (Varadhan & Roland, 2008)
  # extrapolates along successive steps, which changes the path but not the fixed point.
  step <- function(T, T2, s2) {
    # per child: a'V^-1 b = (a'b - (Z2'a)' W (Z2'b)) / s2, W = (Z2'Z2 + s2 T2^-1)^-1 = L (L'Z2'Z2 L + s2 I)^-1 L'
    if (q2) {
      e2 <- eigen(T2, symmetric = TRUE); L <- e2$vectors %*% diag(sqrt(pmax(e2$values, 0)), q2)
      Lr <- .brep(L, Nc); inner <- .bmm(.bmm(.btr(Lr), S22), Lr); for (i in seq_len(q2)) inner[, i, i] <- inner[, i, i] + s2
      W <- .bmm(.bmm(Lr, .binv(inner)), .btr(Lr))
      vq <- function(SA2, SB2, SAB) (SAB - .bmm(.bmm(.btr(SA2), W), SB2)) / s2
      H <- vq(S23, S23, S33); Hx <- vq(S23, S2x, S3x); hy <- vq(S23, S2y, S3y)
      XVX <- vq(S2x, S2x, Sxx); XVy <- vq(S2x, S2y, Sxy)
    } else { H <- S33 / s2; Hx <- S3x / s2; hy <- S3y / s2; XVX <- Sxx / s2; XVy <- Sxy / s2 }
    Hk <- .bsum(H, kc, Kt); Hxk <- .bsum(Hx, kc, Kt); hyk <- .bsum(hy, kc, Kt)
    P <- matrix(0, qt, qt); if (qt > 1) P[-icol, -icol] <- solve(.schur(T, icol))   # T^-1 with the intercept's row and column zeroed
    Qi <- .binv(Hk + .brep(P, Kt))
    QHx <- .bmm(Qi, Hxk); QHy <- .bmm(Qi, hyk)
    A <- colSums(XVX, dims = 1) - colSums(.bmm(.btr(Hxk), QHx), dims = 1)
    bb <- colSums(XVy, dims = 1) - colSums(.bmm(.btr(Hxk), QHy), dims = 1)
    g <- drop(solve(A, bb))
    gr <- .brep(matrix(g, ncol = 1), Kt); mk <- QHy - .bmm(QHx, gr)                   # E u_k, [K, qt, 1]
    Tn <- colMeans(.bmm(mk, .btr(mk)) + Qi, dims = 1)
    gc <- .brep(matrix(g, ncol = 1), Nc); mu <- mk[kc, , , drop = FALSE]; Vu <- Qi[kc, , , drop = FALSE]
    cc <- Syy[, 1, 1] - 2 * .bmm(.btr(gc), Sxy)[, 1, 1] + .bmm(.bmm(.btr(gc), Sxx), gc)[, 1, 1]
    c3 <- S3y - .bmm(S3x, gc)                                                          # Z3'c, c = y - X g
    ee <- cc - 2 * .bmm(.btr(mu), c3)[, 1, 1] + .bmm(.bmm(.btr(mu), S33), mu)[, 1, 1] + rowSums(S33 * Vu, dims = 1)
    if (q2) {
      T2r <- .brep(T2, Nc); Bm <- .bmm(T2r, (.brep(diag(q2), Nc) - .bmm(S22, W))) / s2  # E r = B Z2'(c - Z3 u)
      c2 <- S2y - .bmm(S2x, gc)
      mr <- .bmm(Bm, c2 - .bmm(S23, mu))
      BS <- .bmm(Bm, S23); Cru <- -.bmm(BS, Vu)                                          # Cov(r, u)
      Vr <- T2r - .bmm(.bmm(Bm, S22), T2r) + .bmm(.bmm(BS, Vu), .btr(BS))
      T2n <- colMeans(.bmm(mr, .btr(mr)) + Vr, dims = 1)
      ee <- ee - 2 * .bmm(.btr(mr), c2)[, 1, 1] + 2 * .bmm(.bmm(.btr(mu), .btr(S23)), mr)[, 1, 1] +
        .bmm(.bmm(.btr(mr), S22), mr)[, 1, 1] + rowSums(S22 * Vr, dims = 1) + 2 * rowSums(.btr(S23) * .btr(Cru), dims = 1)
    }
    s2n <- if (is.null(fix_s2)) sum(ee) / (N - s2_df) else fix_s2
    list(T = Tn, T2 = if (q2) T2n else NULL, s2 = s2n, g = g, mk = mk, mr = if (q2) mr else NULL)
  }
  pack <- function(e) c(e$T, if (q2) e$T2, e$s2)
  unpack <- function(v) list(T = matrix(v[seq_len(qt * qt)], qt), T2 = if (q2) matrix(v[qt * qt + seq_len(q2 * q2)], q2) else NULL, s2 = v[length(v)])
  pd <- function(e) all(is.finite(pack(e))) && e$s2 > 0 && !is.null(tryCatch(chol(e$T), error = function(z) NULL)) && (!q2 || !is.null(tryCatch(chol(e$T2), error = function(z) NULL)))
  reldif <- function(a, b) max(abs(a - b) / pmax(abs(b), 1e-8))
  cpack <- function(e) if (conv_schur) c(if (qt > 1) .schur(e$T, icol), e$T2, e$s2) else pack(e)
  cur <- list(T = start$T, T2 = start$T2, s2 = if (is.null(fix_s2)) start$s2 else fix_s2); it <- 0; dif <- Inf
  while (it < maxit) {
    e1 <- step(cur$T, cur$T2, cur$s2); e2 <- step(e1$T, e1$T2, e1$s2); it <- it + 2
    x0 <- pack(cur); x1 <- pack(e1); x2 <- pack(e2); r <- x1 - x0; v <- x2 - x1 - r
    nxt <- e2
    a <- -sqrt(sum(r^2) / sum(v^2))
    if (accel && is.finite(a) && all(is.finite(x2))) {
      if (a > -1) a <- -1
      ext <- unpack(x0 - 2 * a * r + a^2 * v)
      if (pd(ext)) { e3 <- tryCatch(step(ext$T, ext$T2, ext$s2), error = function(z) NULL); it <- it + 1
        if (!is.null(e3) && pd(e3)) nxt <- e3 }
    }
    dif <- reldif(cpack(nxt), cpack(cur)); cur <- nxt
    if (dif < tol) break
  }
  fin <- step(cur$T, cur$T2, cur$s2)            # one plain step at the fixed point: g and the posterior means
  T <- fin$T; T2 <- fin$T2; s2 <- fin$s2; g <- fin$g; mk <- fin$mk; mr <- fin$mr
  dif <- max(dif, reldif(cpack(fin), cpack(cur)))
  list(T = T, T2 = T2, s2 = s2, g = g, iterations = it, converged = dif < tol,
       u = matrix(mk, Kt, qt), r = if (q2) matrix(mr, Nc, q2) else NULL, ku = as.integer(kt), kr = cg)
}

# the slopes' covariance conditional on the intercept (what HLM's E-step uses)
.schur <- function(T, icol) T[-icol, -icol, drop = FALSE] - T[-icol, icol, drop = FALSE] %*% solve(T[icol, icol, drop = FALSE]) %*% T[icol, -icol, drop = FALSE]
.L_of <- function(T, s2) if (ncol(T)) t(chol(T / s2)) else matrix(0, 0, 0)
.th_of <- function(L) L[lower.tri(L, diag = TRUE)]
