# Adaptive Gauss-Hermite quadrature for three-level Bernoulli, binomial and
# Poisson models (HLM3's "agq:y,<iterations>,<points>").
#
# The likelihood of level-3 unit k is the nested integral
#   L_k = int phi(u; T3) prod_j [ int phi(r; tau2) prod_i f(y_ijk | eta) dr ] du,
#   eta = X g + Z3 u + Z2 r.
# Both integrals are done by adaptive quadrature: the inner one (one random
# effect per level-2 unit) centred at the mode of r given u and scaled by its
# curvature, for every outer node; the outer one centred at the joint mode
# of u and scaled by the curvature of the profile in u. Everything is
# vectorised over level-2 units, so a likelihood evaluation costs a few
# passes over the data per outer node.

# Sums over contiguous groups (the data are sorted by unit first): much faster
# than rowsum() inside the likelihood. 'g' is a list with the group ends.
.rs <- function(x, g, n) {
  if (is.null(dim(x))) { cs <- cumsum(x)[g$ends]; return(cs - c(0, cs[-length(cs)])) }
  as.matrix(g$S %*% x)    # sparse indicator matrix: much faster than column cumsums for wide matrices
}
.grp <- function(g) list(ends = c(which(diff(g) != 0), length(g)), g = g,
                         S = Matrix::sparseMatrix(i = g, j = seq_along(g), x = 1, dims = c(max(g), length(g))))

# One random effect per level-2 unit (the usual case): scalar, fully vectorised.
.rowmax <- function(a) { m <- a[, 1]; if (ncol(a) > 1) for (j in 2:ncol(a)) m <- pmax(m, a[, j]); m }
# the level-1 log-likelihood; for 0/1 outcomes -log(1 + exp(-s eta)), s = 2y - 1 (one exp, one log)
.fast_ll <- function(fam, y, E, nt) {
  if (fam$link == "logit" && length(nt) == 1 && nt == 1) { sE <- (2 * y - 1) * E; return(-log1p(exp(-sE))) }
  fam$ll(y, E, nt)
}
# inner modes r_j (q2 = 1) given eta0 (fixed part + level-3 part); vectorised
# Newton, plain for the first 5 iterations and then damped: each unit's step is halved
# until its log posterior doesn't decrease (the plain iteration can 2-cycle for units
# with few, extreme observations; the posterior is strictly concave). As in the Rust
# kernels (src/rust/src/agq_v2.rs), so the two stay in step.
.damp_from <- 5L
.damped_step <- function(r, st, fobj, fcur) {
  U <- NROW(st); tt <- rep(1, U); todo <- rep(TRUE, U); rn <- r; fn <- fcur
  for (h in 1:40) {
    cand <- r + tt * st; fc <- fobj(cand)
    ok <- todo & is.finite(fc) & fc >= fcur - 1e-12 * abs(fcur)
    if (is.matrix(rn)) rn[ok, ] <- cand[ok, , drop = FALSE] else rn[ok] <- cand[ok]
    fn[ok] <- fc[ok]; todo <- todo & !ok
    if (!any(todo)) break
    tt[todo] <- tt[todo] / 2
  }
  tt[todo] <- 0
  list(r = rn, f = fn, t = tt)
}
.inner_modes1 <- function(eta0, z2, y, g2, G2, J, t2, fam, nt, r0) {
  r <- r0; fcur <- NULL
  fobj <- function(r) .rs(fam$ll(y, eta0 + z2 * r[g2], nt), G2, J) - 0.5 * r^2 / t2
  for (it in 1:60) {
    mu <- fam$mu(eta0 + z2 * r[g2], nt); v <- fam$v(mu, nt)
    gr <- .rs(z2 * (y - mu), G2, J) - r / t2
    H <- .rs(z2^2 * v, G2, J) + 1 / t2
    st <- gr / H
    if (it <= .damp_from) { r <- r + st; tt <- 1 } else {
      if (is.null(fcur)) fcur <- fobj(r)
      d <- .damped_step(r, st, fobj, fcur); r <- d$r; fcur <- d$f; tt <- d$t
    }
    if (max(abs(tt * st)) < 1e-10) break
  }
  mu <- fam$mu(eta0 + z2 * r[g2], nt)
  list(r = r, H = .rs(z2^2 * fam$v(mu, nt), G2, J) + 1 / t2)
}

# log of the inner integral for every level-2 unit, given eta0
.inner_log1 <- function(eta0, z2, y, g2, G2, J, t2, fam, nt, gh2, r0, passes = 1) {
  m <- .inner_modes1(eta0, z2, y, g2, G2, J, t2, fam, nt, r0)
  ctr <- m$r; s <- 1 / sqrt(m$H)
  for (pass in seq_len(passes + 1)) {
    R <- outer(ctr, rep(1, length(gh2$x))) + sqrt(2) * outer(s, gh2$x)      # J x n2
    E <- eta0 + z2 * R[g2, , drop = FALSE]                                     # N x n2
    ll <- .rs(.fast_ll(fam, y, E, nt), G2, J) - 0.5 * R^2 / t2                 # J x n2
    a <- ll + rep(log(gh2$w) + gh2$x^2, each = J)
    mx <- .rowmax(a); w <- exp(a - mx); sw <- rowSums(w)
    lg <- mx + log(sw) + 0.5 * log(2) + log(s) - 0.5 * log(2 * pi * t2)
    if (pass > passes) break
    # re-centre at the posterior mean and scale by the posterior SD (Rabe-Hesketh, Skrondal & Pickles, 2002)
    ctr <- rowSums(w * R) / sw; s <- sqrt(pmax(rowSums(w * R^2) / sw - ctr^2, 1e-12))
  }
  list(lg = lg, r = m$r)
}

# Small per-unit matrix algebra, vectorised over units (arrays J x q x q).
# Solve U x = b for upper-triangular U (back substitution); b is J x q.
.vbsolve <- function(U, b) {
  n <- dim(U)[1]; q <- dim(U)[2]; x <- matrix(0, n, q)
  for (j in q:1) {
    s <- b[, j] - (if (j < q) rowSums(matrix(U[, j, (j + 1):q], n, q - j) * x[, (j + 1):q, drop = FALSE]) else 0)
    x[, j] <- s / U[, j, j]
  }
  x
}
# rows of Z (N x q) multiplied pairwise: N x q^2, column (a, b) at (b - 1) q + a
.zz <- function(Z, v = 1) { q <- ncol(Z); Z[, rep(seq_len(q), q), drop = FALSE] * Z[, rep(seq_len(q), each = q), drop = FALSE] * v }
.arr <- function(M, q) array(M, c(nrow(M), q, q))

# inner modes r_j (q2 random effects per level-2 unit) given eta0, by Newton;
# returns the modes (J x q2) and the Cholesky factors U (J x q2 x q2) of the
# negative Hessians (U'U = H)
.inner_modes <- function(eta0, Z2, y, g2, G2, J, T2i, fam, nt, r0) {
  q2 <- ncol(Z2); r <- r0; Ti <- matrix(rep(c(T2i), each = J), J); fcur <- NULL
  fobj <- function(r) .rs(fam$ll(y, eta0 + rowSums(Z2 * r[g2, , drop = FALSE]), nt), G2, J) - 0.5 * rowSums((r %*% T2i) * r)
  for (it in 1:60) {
    mu <- fam$mu(eta0 + rowSums(Z2 * r[g2, , drop = FALSE]), nt); v <- fam$v(mu, nt)
    gr <- .rs(Z2 * (y - mu), G2, J) - r %*% T2i
    U <- .vchol(.arr(.rs(.zz(Z2, v), G2, J) + Ti, q2))
    st <- .vbsolve(U, .vfsolve(U, gr))
    if (it <= .damp_from) { r <- r + st; tt <- 1 } else {
      if (is.null(fcur)) fcur <- fobj(r)
      d <- .damped_step(r, st, fobj, fcur); r <- d$r; fcur <- d$f; tt <- d$t
    }
    if (max(abs(tt * st)) < 1e-10) break
  }
  mu <- fam$mu(eta0 + rowSums(Z2 * r[g2, , drop = FALSE]), nt)
  list(r = r, U = .vchol(.arr(.rs(.zz(Z2, fam$v(mu, nt)), G2, J) + Ti, q2)))
}

# log of the inner integral for every level-2 unit, given eta0: product Gauss-Hermite
# rule centred at the mode and scaled by the curvature, then re-centred once at the
# posterior mean and scaled by the posterior covariance (Rabe-Hesketh, Skrondal & Pickles, 2002)
.inner_log <- function(eta0, Z2, y, g2, G2, J, T2i, ldT2, fam, nt, gh2, r0, passes = 1) {
  q2 <- ncol(Z2); m <- .inner_modes(eta0, Z2, y, g2, G2, J, T2i, fam, nt, r0)
  ctr <- m$r
  # scale L (J x q2 x q2, lower or upper) with L L' = H^-1: L = U^-1
  L <- array(0, c(J, q2, q2)); I <- diag(q2)
  for (a in seq_len(q2)) L[, , a] <- .vbsolve(m$U, matrix(rep(I[, a], each = J), J))
  ldL <- rowSums(log(abs(matrix(vapply(seq_len(q2), function(a) L[, a, a], numeric(J)), J))))
  X <- gh2$x; nn <- nrow(X)
  for (pass in seq_len(passes + 1)) {
    a <- matrix(0, J, nn); Rs <- vector("list", nn)
    for (mm in seq_len(nn)) {
      R <- ctr + sqrt(2) * .vmult(L, matrix(rep(X[mm, ], each = J), J))
      E <- eta0 + rowSums(Z2 * R[g2, , drop = FALSE])
      a[, mm] <- .rs(fam$ll(y, E, nt), G2, J) - 0.5 * rowSums((R %*% T2i) * R) + log(gh2$w[mm]) + sum(X[mm, ]^2)
      Rs[[mm]] <- R
    }
    mx <- apply(a, 1, max); w <- exp(a - mx); sw <- rowSums(w)
    lg <- mx + log(sw) + q2 / 2 * log(2) + ldL - q2 / 2 * log(2 * pi) - 0.5 * ldT2
    if (pass > passes) break
    wn <- w / sw
    ctr <- Reduce(`+`, lapply(seq_len(nn), function(mm) wn[, mm] * Rs[[mm]]))
    S <- array(0, c(J, q2, q2))
    for (mm in seq_len(nn)) { D <- Rs[[mm]] - ctr; S <- S + wn[, mm] * .arr(.zz(D), q2) }
    for (aa in seq_len(q2)) S[, aa, aa] <- pmax(S[, aa, aa], 1e-12)
    Us <- .vchol(S); L <- aperm(Us, c(1, 3, 2))                     # L = U' (lower), L L' = S
    ldL <- rowSums(log(matrix(vapply(seq_len(q2), function(aa) Us[, aa, aa], numeric(J)), J)))
  }
  list(lg = lg, r = m$r)
}

.agq3_loglik <- function(par, b, p, q2, q3, gh2, gh3, diag_only, fam, off, nt, state = NULL, per_unit = FALSE) {
  if (.use_rust()) {
    out <- .agq3_loglik_rs(par, b, p, q2, q3, gh2, gh3, diag_only, fam, off, nt, per_unit)
    if (!is.null(out)) return(out)
  }
  # a trial point where a level-3 unit's Newton system is singular (the optimizer has
  # stepped far out, e.g. to linear predictors so extreme that v(mu) underflows) can't be
  # evaluated: return a hopeless value, as for a non-positive-definite tau, so that the
  # search backs off (nlminb treats such points as +Inf) rather than stopping with an error
  tryCatch(.agq3_loglik_r(par, b, p, q2, q3, gh2, gh3, diag_only, fam, off, nt, state, per_unit),
           error = function(e) if (per_unit) stop(e) else -1e100)
}

# Rust version (src/rust/src/agq.rs): the same algorithm one level-3 unit at a
# time (each unit's joint mode is found by its own Newton iterations, to the same
# tolerances), the units spread over options(hlmsteps.cores) threads. NULL if a
# factorization failed, so that the R version handles it.
.agq3_loglik_rs <- function(par, b, p, q2, q3, gh2, gh3, diag_only, fam, off, nt, per_unit) {
  n2 <- .ntheta(q2, diag_only)
  L2 <- .theta_to_L(par[p + seq_len(n2)], q2, diag_only)
  T2 <- tcrossprod(L2) + diag(1e-12, q2); T2i <- tryCatch(solve(T2), error = function(e) NULL)
  L3 <- .theta_to_L(par[-seq_len(p + n2)], q3, diag_only)
  T3 <- tcrossprod(L3) + diag(1e-10, q3); T3i <- tryCatch(solve(T3), error = function(e) NULL)
  if (is.null(T3i) || is.null(T2i)) return(-1e100)
  ldT2 <- determinant(T2)$modulus[1]; ldT3 <- determinant(T3)$modulus[1]
  eta_f <- drop(b$X %*% par[seq_len(p)]) + rep_len(off, length(b$y))
  if (is.null(b$rs)) b$rs <- list(kid = as.integer(c(0L, b$G2$ends)), sch = as.integer(c(0L, b$S2$ends)))
  ntv <- as.numeric(rep_len(nt, length(b$y)))
  lk <- .Call("wrap__rs_agq3", eta_f, as.numeric(b$y), ntv, .fam_const(fam, b$y, ntv), as.numeric(b$Z2), as.numeric(b$Z3),
              as.integer(q2), as.integer(q3), b$rs$kid, b$rs$sch, as.numeric(T2i), ldT2, as.numeric(T3i), ldT3,
              as.numeric(gh2$x), as.numeric(gh2$w), as.numeric(gh3$x), as.numeric(gh3$w), .fam_code(fam), .cores(), PACKAGE = "hlmsteps")
  if (!all(is.finite(lk))) return(NULL)
  if (per_unit) lk else sum(lk)
}

.agq3_loglik_r <- function(par, b, p, q2, q3, gh2, gh3, diag_only, fam, off, nt, state = NULL, per_unit = FALSE) {
  g <- par[seq_len(p)]; n2 <- .ntheta(q2, diag_only)
  L2 <- .theta_to_L(par[p + seq_len(n2)], q2, diag_only)
  T2 <- tcrossprod(L2) + diag(1e-12, q2); T2i <- tryCatch(solve(T2), error = function(e) NULL)
  L3 <- .theta_to_L(par[-seq_len(p + n2)], q3, diag_only)
  T3 <- tcrossprod(L3) + diag(1e-10, q3); T3i <- tryCatch(solve(T3), error = function(e) NULL)
  if (is.null(T3i) || is.null(T2i)) return(-1e100)
  ldT2 <- determinant(T2)$modulus[1]; ldT3 <- determinant(T3)$modulus[1]
  y <- b$y; Z2 <- b$Z2; Z3 <- b$Z3; g2 <- b$g2; g3 <- b$g3
  J <- max(g2); K <- max(g3)
  G2 <- b$G2; G3 <- b$G3; S2 <- b$S2
  eta_f <- drop(b$X %*% g) + off
  # joint mode of (u, r): Newton on u with the inner modes profiled out
  # (always from zero: warm starts from other parameter values made the
  # function depend on the optimizer's path)
  U <- matrix(0, K, q3); r <- matrix(0, J, q2)
  for (it in 1:50) {
    eta0 <- eta_f + rowSums(Z3 * U[g3, , drop = FALSE])
    m <- if (q2 == 1) { m1 <- .inner_modes1(eta0, Z2[, 1], y, g2, G2, J, T2[1, 1], fam, nt, r[, 1]); list(r = matrix(m1$r), U = array(sqrt(m1$H), c(J, 1, 1))) } else
      .inner_modes(eta0, Z2, y, g2, G2, J, T2i, fam, nt, r)
    r <- m$r
    mu <- fam$mu(eta0 + rowSums(Z2 * r[g2, , drop = FALSE]), nt); v <- fam$v(mu, nt)
    G <- .rs(Z3 * (y - mu), G3, K) - U %*% T3i                                 # K x q3
    Huu <- .rs(.zz(Z3, v), G3, K)
    # Schur complement: sum over the level-2 units of Hur' H^-1 Hur, Hur = sum z2 z3' v
    Hur <- .rs(Z2[, rep(seq_len(q2), q3), drop = FALSE] * Z3[, rep(seq_len(q3), each = q2), drop = FALSE] * v, G2, J)   # J x (q2 q3)
    Wv <- matrix(0, J, q2 * q3)
    for (cc in seq_len(q3)) { hc <- Hur[, (cc - 1) * q2 + seq_len(q2), drop = FALSE]; Wv[, (cc - 1) * q2 + seq_len(q2)] <- .vbsolve(m$U, .vfsolve(m$U, hc)) }
    cr <- matrix(0, J, q3 * q3)
    for (cc in seq_len(q3)) for (dd in seq_len(q3))
      cr[, (dd - 1) * q3 + cc] <- rowSums(Hur[, (cc - 1) * q2 + seq_len(q2), drop = FALSE] * Wv[, (dd - 1) * q2 + seq_len(q2), drop = FALSE])
    corr <- .rs(cr, S2, K)
    step <- matrix(0, K, q3); Hs <- vector("list", K)
    for (k in seq_len(K)) {
      Hk <- matrix(Huu[k, ] - corr[k, ], q3, q3) + T3i; Hs[[k]] <- Hk
      step[k, ] <- solve(Hk, G[k, ])
    }
    U <- U + step
    if (max(abs(step)) < 1e-9) break
  }
  # outer quadrature
  Cs <- lapply(Hs, function(Hk) t(chol(solve(Hk))))
  nodes <- gh3$x; n3 <- nrow(nodes)
  node <- function(mm) {
    Um <- U + do.call(rbind, lapply(Cs, function(C) sqrt(2) * drop(C %*% nodes[mm, ])))
    eta0 <- eta_f + rowSums(Z3 * Um[g3, , drop = FALSE])
    inn <- if (q2 == 1) .inner_log1(eta0, Z2[, 1], y, g2, G2, J, T2[1, 1], fam, nt, list(x = gh2$x[, 1], w = gh2$w), r[, 1]) else
      .inner_log(eta0, Z2, y, g2, G2, J, T2i, ldT2, fam, nt, gh2, r)
    .rs(inn$lg, S2, K) - 0.5 * rowSums((Um %*% T3i) * Um) + log(gh3$w[mm]) + sum(nodes[mm, ]^2)
  }
  # outer nodes are independent: options(hlmsteps.cores = k) spreads them over k
  # forked processes (macOS and Linux; on Windows they run one after another)
  cores <- getOption("hlmsteps.cores", 1L)
  cols <- if (cores > 1 && .Platform$OS.type == "unix") parallel::mclapply(seq_len(n3), node, mc.cores = cores) else lapply(seq_len(n3), node)
  A <- do.call(cbind, cols)
  mx <- .rowmax(A)
  ldC <- vapply(Cs, function(C) sum(log(diag(C))), 1)
  lk <- mx + log(rowSums(exp(A - mx))) + q3 / 2 * log(2) + ldC - q3 / 2 * log(2 * pi) - ldT3 / 2
  if (per_unit) return(lk)
  out <- sum(lk); attr(out, "state") <- list(U = U, r = r); out
}

.run_agq3 <- function(spec, b) {
  diag_only <- spec$settings$tau == "diagonal"
  # sort by level-3 unit, then level-2 unit, so that unit sums are contiguous
  o <- order(b$g3, b$g2); bs <- b
  bs$y <- b$y[o]; bs$X <- b$X[o, , drop = FALSE]; bs$Z2 <- b$Z2[o, , drop = FALSE]; bs$Z3 <- b$Z3[o, , drop = FALSE]
  bs$g2 <- match(b$g2[o], unique(b$g2[o])); bs$g3 <- match(b$g3[o], unique(b$g3[o]))
  bs$G2 <- .grp(bs$g2); bs$G3 <- .grp(bs$g3); bs$S2 <- .grp(bs$g3[!duplicated(bs$g2)])
  p <- ncol(b$X); q2 <- ncol(b$Z2); q3 <- ncol(b$Z3)
  if (q2 < 1) stop("the model has no random effects at level 2")
  if (q3 < 1) stop("the model has no random effects at level 3")
  if (q2 > 3 || q3 > 3) stop("three-level adaptive quadrature is implemented for up to three random effects per level")
  .agq_nodes_check(spec, q2 + q3)
  # Points: the outer (level-3) integral converges quickly; the inner one can
  # be far from normal (binary outcomes, few level-1 units per level-2 unit,
  # large level-2 variance), so it gets at least 30 points, re-centred once at
  # the posterior mean. The outer integral gets 20 points by default with one
  # level-3 random effect (fewer gave the right deviance but inaccurate second
  # derivatives, i.e. SEs, on EG data), 10 per dimension with two, 6 with three.
  # With several level-2 random effects the inner rule is a product rule too: 30
  # points for one effect, 8 per dimension for two, 5 for three (re-centred; with two
  # effects 8 points give the deviance to about 0.002 on EG, 12 to 1e-4).
  n <- if (!is.null(spec$settings$agq_points)) spec$settings$agq_points else c(20, 10, 6)[min(q3, 3)]
  g1 <- .gh(n)
  grid <- function(g, q = q3) {
    G <- list(x = as.matrix(expand.grid(rep(list(g$x), q))), w = apply(as.matrix(expand.grid(rep(list(g$w), q))), 1, prod))
    keep <- G$w * exp(rowSums(G$x^2) - max(rowSums(G$x^2))) > 0 & G$w > 1e-14 * max(G$w)   # drop negligible product-rule nodes
    list(x = G$x[keep, , drop = FALSE], w = G$w[keep])
  }
  gh3 <- grid(g1); gh2 <- grid(.gh(c(max(n, 30), 8, 5)[q2]), q2)
  fam <- .family(spec$settings$family); off <- .offset(spec, b)[o]; nt <- .trials(spec, b); if (length(nt) > 1) nt <- nt[o]
  # start from PQL
  sp <- spec; sp$settings$method <- "PQL"
  st <- tryCatch(.run_pql(sp), error = function(e) NULL)
  n2t <- .ntheta(q2, diag_only)
  par0 <- if (!is.null(st)) c(st$gamma, .chol_par(st$tau2 + diag(1e-4, q2), diag_only), .chol_par(st$tau3, diag_only)) else
    c(.glm_start(b, fam, off, nt), .start_theta(list(Z2 = b$Z2, Z3 = b$Z3), NULL, diag_only))
  mk <- function(g2_, g3_) function(par) -.agq3_loglik(par, bs, p, q2, q3, g2_, g3_, diag_only, fam, off, nt)
  # stage 1: fewer points, to get close quickly; stage 2: the full rule from there
  f1 <- mk(grid(.gh(c(20, 5, 3)[q2]), q2), grid(.gh(min(n, if (q3 == 1) 10 else 6))))
  r1 <- .nlminb_guarded(par0, f1, control = list(rel.tol = 1e-9, eval.max = 2000, iter.max = 500))
  f <- mk(gh2, gh3)
  # stage 2: Newton steps on the full rule, with the Hessian of the cheaper stage-1 rule
  # (each step costs a central-difference gradient; far fewer evaluations than a
  # quasi-Newton search from scratch); the full Hessian is computed once at the end
  par <- r1$par; fv <- f(par); conv <- r1$convergence == 0
  H1 <- tryCatch(stats::optimHess(par, f1), error = function(e) NULL)
  ok <- !is.null(H1) && all(is.finite(H1)) && all(eigen(H1, symmetric = TRUE, only.values = TRUE)$values > 0)
  n_newton <- 0; r <- NULL
  if (ok) {
    for (it in 1:8) {
      h <- 1e-5 * pmax(1, abs(par))
      gr <- vapply(seq_along(par), function(k) { e <- replace(numeric(length(par)), k, h[k]); (f(par + e) - f(par - e)) / (2 * h[k]) }, 1)
      step <- -solve(H1, gr); lam <- 1
      repeat { np <- par + lam * step; nf <- f(np); if (nf <= fv + 1e-10 || lam < 1e-3) break; lam <- lam / 2 }
      if (nf > fv + 1e-10) { ok <- FALSE; break }
      dec <- fv - nf; par <- np; fv <- nf; n_newton <- n_newton + 1
      # (the Newton steps on the full rule meet the convergence criterion: converged, whatever
      # the cheaper stage-1 search reported, e.g. after backing off an unusable trial point)
      if (max(abs(lam * step)) < 1e-7 || dec < 1e-9) { conv <- TRUE; break }
    }
  }
  if (!ok) { r <- .nlminb_guarded(par, f, control = list(rel.tol = 1e-12, eval.max = 2000, iter.max = 500)); par <- r$par; conv <- r$convergence == 0 }
  H <- stats::optimHess(par, f)
  # standard errors of gamma and the tau elements (delta method from the inverse Hessian)
  vh <- function(Tm) if (diag_only) diag(Tm) else Tm[lower.tri(Tm, TRUE)]
  vechT <- function(pp) { T2 <- tcrossprod(.theta_to_L(pp[p + seq_len(n2t)], q2, diag_only)); T3 <- tcrossprod(.theta_to_L(pp[-seq_len(p + n2t)], q3, diag_only))
    c(vh(T2), vh(T3)) }
  h <- 1e-6 * pmax(1, abs(par))
  Jt <- vapply(seq_along(par), function(k) { e <- replace(numeric(length(par)), k, h[k]); (vechT(par + e) - vechT(par - e)) / (2 * h[k]) },
               numeric(length(vechT(par))))
  Jt <- matrix(Jt, ncol = length(par))
  Hi <- solve(H)
  Jf <- rbind(cbind(diag(p), matrix(0, p, length(par) - p)), Jt)
  Vall <- Jf %*% Hi %*% t(Jf)
  g <- stats::setNames(par[seq_len(p)], colnames(b$X))
  T2 <- tcrossprod(.theta_to_L(par[p + seq_len(n2t)], q2, diag_only)); dimnames(T2) <- list(colnames(b$Z2), colnames(b$Z2))
  T3 <- tcrossprod(.theta_to_L(par[-seq_len(p + n2t)], q3, diag_only)); dimnames(T3) <- list(colnames(b$Z3), colnames(b$Z3))
  vt <- sqrt(pmax(diag(Vall)[-seq_len(p)], 0)); m2 <- length(vh(T2))
  unv <- function(v, q, dn) { S <- matrix(0, q, q, dimnames = dn); if (diag_only) diag(S) <- v else { S[lower.tri(S, TRUE)] <- v; S[upper.tri(S)] <- t(S)[upper.tri(S)] }; S }
  S2 <- unv(vt[seq_len(m2)], q2, dimnames(T2)); S3 <- unv(vt[-seq_len(m2)], q3, dimnames(T3))
  V <- Vall[seq_len(p), seq_len(p), drop = FALSE]; dimnames(V) <- list(names(g), names(g))
  fit <- list(spec = spec, build = b, gamma = g, vcov = V, vcov_robust = NULL, sigma2 = NA, tau2 = T2, tau3 = T3,
              deviance = 2 * f(par), n = length(b$y), J = max(b$g2), K = max(b$g3), method = "AGQ", converged = conv,
              settings = spec$settings, family = spec$settings$family,
              npar = p + n2t + (if (diag_only) q3 else q3 * (q3 + 1) / 2), quad_points = n,
              se_tau = list(sigma2 = NA, tau2 = S2, tau3 = S3))
  fit$iter_info <- .iter_opt(r1, r, newton = n_newton, evaluations = NA)
  fit$settings$agq_points <- n
  fit$df <- .fixed_df(fit)
  class(fit) <- "hlm_fit"
  fit
}

.chol_par <- function(Tm, diag_only) {
  Tm <- Tm + diag(1e-6, nrow(Tm))
  if (diag_only) return(sqrt(diag(Tm)))
  L <- t(chol(Tm)); L[lower.tri(L, TRUE)]
}

# A three-level Bernoulli or Poisson model by nested quadrature (.run_nested3_agq(); Dec 28,
# 2026), as the fit .run_agq3() makes (HLM's printout, residual files and the rest)
.run_agq3_nested <- function(spec, b) {
  f <- .run_nested3_agq(spec)
  diag_only <- spec$settings$tau == "diagonal"
  q2 <- ncol(b$Z2); q3 <- ncol(b$Z3); p <- ncol(b$X)
  g <- stats::setNames(unname(f$gamma), colnames(b$X))
  V <- unname(f$vcov); dimnames(V) <- list(names(g), names(g))
  dn <- function(M, Z) { M <- unname(as.matrix(M)); dimnames(M) <- list(colnames(Z), colnames(Z)); M }
  T2 <- dn(f$tau2, b$Z2); T3 <- dn(f$tau3, b$Z3)
  S2 <- dn(if (is.null(f$se_tau2)) matrix(NA, q2, q2) else f$se_tau2, b$Z2); S3 <- dn(if (is.null(f$se_tau3)) matrix(NA, q3, q3) else f$se_tau3, b$Z3)
  n2t <- .ntheta(q2, diag_only)
  fit <- list(spec = spec, build = b, gamma = g, vcov = V, vcov_robust = NULL, sigma2 = NA, tau2 = T2, tau3 = T3,
              deviance = f$deviance, n = length(b$y), J = max(b$g2), K = max(b$g3), method = "AGQ", converged = isTRUE(f$converged),
              settings = spec$settings, family = spec$settings$family,
              npar = p + n2t + (if (diag_only) q3 else q3 * (q3 + 1) / 2), quad_points = f$points[2],
              se_tau = list(sigma2 = NA, tau2 = S2, tau3 = S3), boundary = isTRUE(f$boundary), laplace_deviance = f$laplace_deviance)
  fit$iter_info <- f$iter_info
  fit$settings$agq_points <- NULL; fit$settings$agq_points3 <- f$points
  fit$df <- .fixed_df(fit)
  class(fit) <- "hlm_fit"
  fit
}
