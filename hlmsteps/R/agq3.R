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

# inner modes r_j (q2 = 1) given eta0 (fixed part + level-3 part); vectorised
.inner_modes <- function(eta0, z2, y, g2, G2, J, t2, fam, nt, r0) {
  r <- r0
  for (it in 1:60) {
    mu <- fam$mu(eta0 + z2 * r[g2], nt); v <- fam$v(mu, nt)
    gr <- .rs(z2 * (y - mu), G2, J) - r / t2
    H <- .rs(z2^2 * v, G2, J) + 1 / t2
    st <- gr / H; r <- r + st
    if (max(abs(st)) < 1e-10) break
  }
  mu <- fam$mu(eta0 + z2 * r[g2], nt)
  list(r = r, H = .rs(z2^2 * fam$v(mu, nt), G2, J) + 1 / t2)
}

# log of the inner integral for every level-2 unit, given eta0
.inner_log <- function(eta0, z2, y, g2, G2, J, t2, fam, nt, gh2, r0, passes = 1) {
  m <- .inner_modes(eta0, z2, y, g2, G2, J, t2, fam, nt, r0)
  ctr <- m$r; s <- 1 / sqrt(m$H)
  for (pass in seq_len(passes + 1)) {
    R <- outer(ctr, rep(1, length(gh2$x))) + sqrt(2) * outer(s, gh2$x)      # J x n2
    E <- eta0 + z2 * R[g2, , drop = FALSE]                                     # N x n2
    ll <- .rs(fam$ll(y, E, nt), G2, J) - 0.5 * R^2 / t2                        # J x n2
    a <- sweep(ll, 2, log(gh2$w) + gh2$x^2, "+")
    mx <- apply(a, 1, max); w <- exp(a - mx); sw <- rowSums(w)
    lg <- mx + log(sw) + 0.5 * log(2) + log(s) - 0.5 * log(2 * pi * t2)
    if (pass > passes) break
    # re-centre at the posterior mean and scale by the posterior SD (Rabe-Hesketh et al.)
    ctr <- rowSums(w * R) / sw; s <- sqrt(pmax(rowSums(w * R^2) / sw - ctr^2, 1e-12))
  }
  list(lg = lg, r = m$r)
}

.agq3_loglik <- function(par, b, p, q3, gh2, gh3, diag_only, fam, off, nt, state = NULL, per_unit = FALSE) {
  g <- par[seq_len(p)]
  t2 <- par[p + 1]^2 + 1e-12
  L3 <- .theta_to_L(par[-seq_len(p + 1)], q3, diag_only)
  T3 <- tcrossprod(L3) + diag(1e-10, q3); T3i <- tryCatch(solve(T3), error = function(e) NULL)
  if (is.null(T3i)) return(-1e100)
  ldT3 <- determinant(T3)$modulus[1]
  y <- b$y; z2 <- b$Z2[, 1]; Z3 <- b$Z3; g2 <- b$g2; g3 <- b$g3
  J <- max(g2); K <- max(g3); sch2 <- g3[!duplicated(g2)]
  G2 <- b$G2; G3 <- b$G3; S2 <- b$S2
  eta_f <- drop(b$X %*% g) + off
  # joint mode of (u, r): Newton on u with the inner modes profiled out
  # (always from zero: warm starts from other parameter values made the
  # function depend on the optimizer's path)
  U <- matrix(0, K, q3); r <- rep(0, J)
  for (it in 1:50) {
    eta0 <- eta_f + rowSums(Z3 * U[g3, , drop = FALSE])
    m <- .inner_modes(eta0, z2, y, g2, G2, J, t2, fam, nt, r); r <- m$r
    mu <- fam$mu(eta0 + z2 * r[g2], nt); v <- fam$v(mu, nt)
    G <- .rs(Z3 * (y - mu), G3, K) - U %*% T3i                                 # K x q3
    Huu <- .rs(Z3[, rep(seq_len(q3), q3), drop = FALSE] * Z3[, rep(seq_len(q3), each = q3), drop = FALSE] * v, G3, K)
    Hur <- .rs(Z3 * (z2 * v), G2, J)                                           # J x q3
    corr <- .rs(Hur[, rep(seq_len(q3), q3), drop = FALSE] * Hur[, rep(seq_len(q3), each = q3), drop = FALSE] / m$H, S2, K)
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
  A <- matrix(0, K, n3)
  for (mm in seq_len(n3)) {
    Um <- U + do.call(rbind, lapply(Cs, function(C) sqrt(2) * drop(C %*% nodes[mm, ])))
    eta0 <- eta_f + rowSums(Z3 * Um[g3, , drop = FALSE])
    inn <- .inner_log(eta0, z2, y, g2, G2, J, t2, fam, nt, gh2, r)
    A[, mm] <- .rs(inn$lg, S2, K) - 0.5 * rowSums((Um %*% T3i) * Um) + log(gh3$w[mm]) + sum(nodes[mm, ]^2)
  }
  mx <- apply(A, 1, max)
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
  if (q2 != 1) stop("three-level adaptive quadrature is implemented for one random effect at level 2 (the intercept, typically), as yet")
  if (q3 < 1) stop("the model has no random effects at level 3")
  # Points: the outer (level-3) integral converges quickly; the inner one can
  # be far from normal (binary outcomes, few level-1 units per level-2 unit,
  # large level-2 variance), so it gets at least 30 points, re-centred once at
  # the posterior mean. The outer integral gets 20 points by default with one
  # level-3 random effect (fewer gave the right deviance but inaccurate second
  # derivatives, i.e. SEs, on EG data), 10 per dimension with two, 6 with three.
  n <- if (!is.null(spec$settings$agq_points)) spec$settings$agq_points else c(20, 10, 6)[min(q3, 3)]
  g1 <- .gh(n); gh2 <- .gh(max(n, 30))
  grid <- function(g) {
    G <- list(x = as.matrix(expand.grid(rep(list(g$x), q3))), w = apply(as.matrix(expand.grid(rep(list(g$w), q3))), 1, prod))
    keep <- G$w * exp(rowSums(G$x^2) - max(rowSums(G$x^2))) > 0 & G$w > 1e-14 * max(G$w)   # drop negligible product-rule nodes
    list(x = G$x[keep, , drop = FALSE], w = G$w[keep])
  }
  gh3 <- grid(g1)
  fam <- .family(spec$settings$family); off <- .offset(spec, b)[o]; nt <- .trials(spec, b); if (length(nt) > 1) nt <- nt[o]
  # start from PQL
  sp <- spec; sp$settings$method <- "PQL"
  st <- tryCatch(.run_pql(sp), error = function(e) NULL)
  par0 <- if (!is.null(st)) c(st$gamma, sqrt(st$tau2[1, 1]) + 0.01, .chol_par(st$tau3, diag_only)) else
    c(.glm_start(b, fam, off, nt), 0.5, .start_theta(list(Z2 = b$Z3, Z3 = matrix(0, length(b$y), 0)), NULL, diag_only))
  mk <- function(g2_, g3_) function(par) -.agq3_loglik(par, bs, p, q3, g2_, g3_, diag_only, fam, off, nt)
  # stage 1: fewer points, to get close quickly; stage 2: the full rule from there
  f1 <- mk(.gh(20), grid(.gh(min(n, if (q3 == 1) 10 else 6))))
  r1 <- nlminb(par0, f1, control = list(rel.tol = 1e-9, eval.max = 2000, iter.max = 500))
  f <- mk(gh2, gh3)
  r <- nlminb(r1$par, f, control = list(rel.tol = 1e-12, eval.max = 2000, iter.max = 500))
  conv <- r$convergence == 0
  par <- r$par
  H <- stats::optimHess(par, f)
  # standard errors of gamma and the tau elements (delta method from the inverse Hessian)
  vechT <- function(pp) { T3 <- tcrossprod(.theta_to_L(pp[-seq_len(p + 1)], q3, diag_only))
    c(pp[p + 1]^2, if (diag_only) diag(T3) else T3[lower.tri(T3, TRUE)]) }
  h <- 1e-6 * pmax(1, abs(par))
  Jt <- vapply(seq_along(par), function(k) { e <- replace(numeric(length(par)), k, h[k]); (vechT(par + e) - vechT(par - e)) / (2 * h[k]) },
               numeric(length(vechT(par))))
  Jt <- matrix(Jt, ncol = length(par))
  Hi <- solve(H)
  Jf <- rbind(cbind(diag(p), matrix(0, p, length(par) - p)), Jt)
  Vall <- Jf %*% Hi %*% t(Jf)
  g <- stats::setNames(par[seq_len(p)], colnames(b$X))
  T2 <- matrix(par[p + 1]^2, 1, 1, dimnames = list(colnames(b$Z2), colnames(b$Z2)))
  T3 <- tcrossprod(.theta_to_L(par[-seq_len(p + 1)], q3, diag_only)); dimnames(T3) <- list(colnames(b$Z3), colnames(b$Z3))
  vt <- sqrt(pmax(diag(Vall)[-seq_len(p)], 0))
  S2 <- matrix(vt[1], 1, 1, dimnames = dimnames(T2)); S3 <- matrix(0, q3, q3, dimnames = dimnames(T3))
  if (diag_only) diag(S3) <- vt[-1] else { S3[lower.tri(S3, TRUE)] <- vt[-1]; S3[upper.tri(S3)] <- t(S3)[upper.tri(S3)] }
  V <- Vall[seq_len(p), seq_len(p), drop = FALSE]; dimnames(V) <- list(names(g), names(g))
  fit <- list(spec = spec, build = b, gamma = g, vcov = V, vcov_robust = NULL, sigma2 = NA, tau2 = T2, tau3 = T3,
              deviance = 2 * f(par), n = length(b$y), J = max(b$g2), K = max(b$g3), method = "AGQ", converged = conv,
              settings = spec$settings, family = spec$settings$family,
              npar = p + 1 + (if (diag_only) q3 else q3 * (q3 + 1) / 2), quad_points = n,
              se_tau = list(sigma2 = NA, tau2 = S2, tau3 = S3))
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
