# Three-level ordinal, multinomial and count models (and Bernoulli and Poisson models) by
# nested adaptive Gauss-Hermite quadrature: the R twin of src/rust/src/chan3.rs.
#
# School k's likelihood is the nested integral
#   L_k = int phi(w3) prod_j [ int phi(w2) prod_i f(y_ijk | eta) dw2 ] dw3,
#   eta = c0 + Jf beta + Z2 L2 w2 + Z3 L3 w3,
# in standardized effects (u2 = L2 w2, u3 = L3 w3), so a singular covariance matrix needs no
# inverse. The outer integral is centred at the joint mode of the school's effects (Newton on
# w3 with each child's w2 profiled out) and scaled by the profile's curvature; each child's
# integral is centred at its mode given the outer node (Pinheiro & Bates, 1995; Rabe-Hesketh,
# Skrondal & Pickles, 2005). One point at each level is the Laplace approximation at the joint
# mode, as the sparse Laplace fit computes it. The outer parameters are found by quasi-Newton
# steps on the approximation's exact gradient (since Dec 24, 2026; numerical derivatives
# before), starting from the sparse Laplace estimates.

# the dense three-level design from .slap_design()'s (two classes: level 2, then level 3), its
# observations sorted by school and then child
.chan3_data <- function(de, b) {
  D <- de$D; n <- length(D$y); nch <- D$nch
  q2 <- D$classes[[1]][1]; J <- D$classes[[1]][2]; q3 <- D$classes[[2]][1]
  Zt <- Matrix::summary(methods::as(D$Z, "CsparseMatrix")); col <- Zt$j - 1L
  z2 <- matrix(0, n * nch, q2); z3 <- matrix(0, n * nch, q3)
  s2 <- col < q2 * J
  z2[cbind(Zt$i[s2], col[s2] %% q2 + 1L)] <- Zt$x[s2]
  z3[cbind(Zt$i[!s2], (col[!s2] - q2 * J) %% q3 + 1L)] <- Zt$x[!s2]
  o <- order(b$g3, b$g2); rows <- as.vector(outer(seq_len(nch), (o - 1L) * nch, `+`))
  g2 <- b$g2[o]; g3 <- b$g3[o]
  kid <- c(0L, cumsum(rle(g2)$lengths)); ks <- g3[kid[-length(kid)] + 1L]
  sch <- c(0L, cumsum(rle(ks)$lengths))
  list(fam = D$fam, link = D$link, nch = nch, nf = D$nf, y = D$y[o], nt = D$nt[o], kind = D$kind[o], c0 = D$c0[rows],
       jf = D$jf[rows, , drop = FALSE], q2 = q2, q3 = q3, z2 = z2[rows, , drop = FALSE], z3 = z3[rows, , drop = FALSE],
       kid_ptr = kid, sch_ptr = sch)
}

# a product rule's nodes (one row per node) and log weights, negligible nodes dropped
.chan3_grid <- function(gh, q) {
  x <- as.matrix(expand.grid(rep(list(gh$x), q))); lw <- rowSums(log(as.matrix(expand.grid(rep(list(gh$w), q)))))
  keep <- lw >= q * log(max(gh$w)) + log(1e-14)
  list(z = x[keep, , drop = FALSE], lw = lw[keep])
}
.lse <- function(v) { m <- max(v); if (!is.finite(m)) m else m + log(sum(exp(v - m))) }

# The adjoint of a Cholesky factor's matrix (chan3.rs's chol_adjoint()): for C = chol(H^-1) and
# a function's gradient G in C's lower triangle, the symmetric R with dF = -<R, dH>
.chol_adjoint <- function(C, G) {
  K <- crossprod(C, G); Q <- K; Q[upper.tri(Q)] <- 0; Q <- (Q + t(Q)) / 2; diag(Q) <- diag(K) / 2
  C %*% Q %*% t(C)
}

# grad = TRUE: also the score with the quadrature's adaptation held fixed (each node's position),
# as chan3.rs's loglik_grad(): list(ll, g); exact = TRUE too: the gradient of the approximation
# itself, with the derivatives through each node's position (chan3.rs's school() says how)
.chan3_loglik_r <- function(D, th, G2, G3, per_school = FALSE, grad = FALSE, exact = FALSE) {
  exact <- exact && grad
  if (any(!is.finite(th))) stop("the parameters are not finite")
  nch <- D$nch; nf <- D$nf; q2 <- D$q2; q3 <- D$q3; np2 <- q2 * (q2 + 1) / 2
  L2 <- matrix(0, q2, q2); L2[.vech_pairs(q2)] <- th[nf + seq_len(np2)]
  L3 <- matrix(0, q3, q3); L3[.vech_pairs(q3)] <- th[nf + np2 + seq_len(q3 * (q3 + 1) / 2)]
  base <- D$c0 + drop(D$jf %*% th[seq_len(nf)]); A2 <- D$z2 %*% L2; A3 <- D$z3 %*% L3
  child <- function(j, w2, w3, need) {
    i <- (D$kid_ptr[j] + 1):D$kid_ptr[j + 1]; ni <- length(i)
    rows <- as.vector(outer(seq_len(nch), (i - 1L) * nch, `+`))
    a2 <- A2[rows, , drop = FALSE]; a3 <- A3[rows, , drop = FALSE]
    CH <- matrix(base[rows] + drop(a2 %*% w2) + drop(a3 %*% w3), ni, nch, byrow = TRUE)
    o <- .chan_obs(D$fam, D$link, D$y[i], D$nt[i], D$kind[i], CH)
    out <- list(l = sum(o$l))
    if (need >= 1) {
      dv <- as.vector(t(o$d)); out$g2 <- drop(crossprod(a2, dv))
      h22 <- matrix(0, q2, q2); h23 <- matrix(0, q2, q3); h33 <- matrix(0, q3, q3)
      for (k in seq_len(nch)) for (k2 in seq_len(nch)) {
        x <- o$dd[, k, k2]; if (all(x == 0)) next
        r1 <- seq(k, by = nch, length.out = ni); r2 <- seq(k2, by = nch, length.out = ni)
        h22 <- h22 - crossprod(a2[r1, , drop = FALSE] * x, a2[r2, , drop = FALSE])
        if (need >= 2) { h23 <- h23 - crossprod(a2[r1, , drop = FALSE] * x, a3[r2, , drop = FALSE])
          h33 <- h33 - crossprod(a3[r1, , drop = FALSE] * x, a3[r2, , drop = FALSE]) }
      }
      out$h22 <- h22
      if (need >= 2) { out$g3 <- drop(crossprod(a3, dv)); out$h23 <- h23; out$h33 <- h33 }
    }
    out
  }
  child_mode <- function(j, w3, start, cross = TRUE) {
    post <- function(w, need) { e <- child(j, w, w3, need); e$v <- e$l - 0.5 * sum(w * w)
      if (need >= 1) { e$g2 <- e$g2 - w; e$h22 <- e$h22 + diag(q2) }; e }
    w <- start; e <- post(w, 1); cur <- e$v
    if (!is.finite(cur)) { w <- numeric(q2); e <- post(w, 1); cur <- e$v }
    for (it in 1:100) {
      step <- tryCatch(solve(e$h22, e$g2), error = function(err) NULL); if (is.null(step)) break
      t <- 1; moved <- FALSE
      for (h in 1:40) { wn <- w + t * step; en <- post(wn, 1)
        if (is.finite(en$v) && en$v >= cur - 1e-13 * (1 + abs(cur))) { w <- wn; e <- en; cur <- en$v; moved <- TRUE; break }
        t <- t / 2 }
      if (!moved || max(abs(step * t)) < 1e-11) break
    }
    if (cross) e <- post(w, 2)
    e$l <- e$v; list(w = w, e = e)
  }
  # child j's log-likelihood at (w2, w3) and its derivatives in theta with w2, w3 fixed (chan3.rs
  # takes the same weighted average over the nodes with the sums over the rows once per child,
  # child_d())
  np2 <- q2 * (q2 + 1) / 2; pr2 <- .vech_pairs(q2); pr3 <- .vech_pairs(q3); npar <- length(th)
  child_score <- function(j, w2, w3) {
    i <- (D$kid_ptr[j] + 1):D$kid_ptr[j + 1]; ni <- length(i)
    rows <- as.vector(outer(seq_len(nch), (i - 1L) * nch, `+`))
    CH <- matrix(base[rows] + drop(A2[rows, , drop = FALSE] %*% w2) + drop(A3[rows, , drop = FALSE] %*% w3), ni, nch, byrow = TRUE)
    o <- .chan_obs(D$fam, D$link, D$y[i], D$nt[i], D$kind[i], CH)
    dv <- as.vector(t(o$d))
    gz2 <- drop(crossprod(D$z2[rows, , drop = FALSE], dv)); gz3 <- drop(crossprod(D$z3[rows, , drop = FALSE], dv))
    list(l = sum(o$l), s = c(drop(crossprod(D$jf[rows, , drop = FALSE], dv)), gz2[pr2[, 1]] * w2[pr2[, 2]], gz3[pr3[, 1]] * w3[pr3[, 2]]),
         ga2 = drop(crossprod(A2[rows, , drop = FALSE], dv)), ga3 = drop(crossprod(A3[rows, , drop = FALSE], dv)))
  }
  # child j's channel rows at (w2, w3): d, dd and tau_r = sum_kk' d dd[k,k'] / d eta_r rho[k,k'],
  # rho[k,k'] = v_k' R v_k' (V: each row's vector), the third derivatives by central differences
  rows3 <- function(j, w2, w3, V, R) {
    i <- (D$kid_ptr[j] + 1):D$kid_ptr[j + 1]; ni <- length(i)
    rows <- as.vector(outer(seq_len(nch), (i - 1L) * nch, `+`))
    CH <- matrix(base[rows] + drop(A2[rows, , drop = FALSE] %*% w2) + drop(A3[rows, , drop = FALSE] %*% w3), ni, nch, byrow = TRUE)
    o <- .chan_obs(D$fam, D$link, D$y[i], D$nt[i], D$kind[i], CH)
    VR <- V %*% R; rho <- array(0, c(ni, nch, nch))
    for (k in seq_len(nch)) for (k2 in seq_len(nch)) {
      r1 <- seq(k, by = nch, length.out = ni); r2 <- seq(k2, by = nch, length.out = ni)
      rho[, k, k2] <- rowSums(VR[r1, , drop = FALSE] * V[r2, , drop = FALSE])
    }
    tau <- matrix(0, ni, nch)
    for (c in seq_len(nch)) {
      h <- 1e-4 * (1 + abs(CH[, c])); Cp <- CH; Cp[, c] <- CH[, c] + h; Cm <- CH; Cm[, c] <- CH[, c] - h
      op <- .chan_obs(D$fam, D$link, D$y[i], D$nt[i], D$kind[i], Cp)$dd; om <- .chan_obs(D$fam, D$link, D$y[i], D$nt[i], D$kind[i], Cm)$dd
      tau[, c] <- rowSums(matrix((op - om) * rho, ni)) / (2 * h)
    }
    list(d = as.vector(t(o$d)), dd = o$dd, tau = as.vector(t(tau)), rows = rows, ni = ni)
  }
  # sum_r e_r d eta_r / d theta at (w2, w3), plus alpha_r' d a2_r / d theta and beta_r' d a3_r /
  # d theta (chan3.rs's acc_theta())
  acc_theta <- function(rows, w2, w3, e, alpha = NULL, beta = NULL) {
    z2 <- D$z2[rows, , drop = FALSE]; z3 <- D$z3[rows, , drop = FALSE]
    t2 <- outer(e, w2); if (!is.null(alpha)) t2 <- t2 + alpha
    t3 <- outer(e, w3); if (!is.null(beta)) t3 <- t3 + beta
    c(drop(crossprod(D$jf[rows, , drop = FALSE], e)), colSums(t2[, pr2[, 2], drop = FALSE] * z2[, pr2[, 1], drop = FALSE]),
      colSums(t3[, pr3[, 2], drop = FALSE] * z3[, pr3[, 1], drop = FALSE]))
  }
  # e = tau + dd (A u) by observation, the rows' vectors A (rows x q) and u
  dd_times <- function(r3, Au) {
    out <- r3$tau; ni <- r3$ni
    for (k in seq_len(nch)) for (k2 in seq_len(nch)) {
      r1 <- seq(k, by = nch, length.out = ni); r2 <- seq(k2, by = nch, length.out = ni)
      out[r2] <- out[r2] + r3$dd[, k, k2] * Au[r1]
    }
    out
  }
  # 2 sum_k' dd[k,k'] M_k' by observation (M: rows x q)
  dd_rows <- function(r3, M) {
    out <- 0 * M; ni <- r3$ni
    for (k in seq_len(nch)) for (k2 in seq_len(nch)) {
      r1 <- seq(k, by = nch, length.out = ni); r2 <- seq(k2, by = nch, length.out = ni)
      out[r1, ] <- out[r1, ] + 2 * r3$dd[, k, k2] * M[r2, , drop = FALSE]
    }
    out
  }
  K <- length(D$sch_ptr) - 1L; lk <- numeric(K); gtot <- numeric(npar)
  for (k in seq_len(K)) {
    kids <- (D$sch_ptr[k] + 1L):D$sch_ptr[k + 1L]
    w3 <- numeric(q3); W2 <- matrix(0, length(kids), q2)
    # (with need, each child's h22^-1 h23: minus the slope of its mode in w3)
    profile <- function(w3, W2, need) {
      val <- -0.5 * sum(w3 * w3); g <- -w3; S <- diag(q3); sols <- list()
      for (x in seq_along(kids)) {
        cm <- child_mode(kids[x], w3, W2[x, ], need); W2[x, ] <- cm$w; e <- cm$e; val <- val + e$l
        if (need) { sol <- solve(e$h22, e$h23); g <- g + e$g3; S <- S + e$h33 - crossprod(e$h23, sol); sols[[x]] <- sol }
      }
      list(val = val, g = g, S = S, W2 = W2, sols = sols)
    }
    pf <- profile(w3, W2, TRUE); W2 <- pf$W2
    for (it in 1:100) {
      step <- tryCatch(solve(pf$S, pf$g), error = function(err) NULL); if (is.null(step)) break
      t <- 1; moved <- FALSE
      for (h in 1:40) { wn <- w3 + t * step; pn <- profile(wn, W2, FALSE)
        if (is.finite(pn$val) && pn$val >= pf$val - 1e-13 * (1 + abs(pf$val))) { w3 <- wn; W2 <- pn$W2; moved <- TRUE; break }
        t <- t / 2 }
      if (!moved) break
      pf <- profile(w3, W2, TRUE); W2 <- pf$W2
      if (max(abs(step * t)) < 1e-11) break
    }
    C3 <- tryCatch(t(chol(solve(pf$S))), error = function(err) diag(q3))
    ldc3 <- sum(log(diag(C3))) + 0.5 * q3 * log(2)
    outer_ <- numeric(nrow(G3$z)); SM <- matrix(0, nrow(G3$z), npar)
    CM <- matrix(0, nrow(G3$z), npar); GAM <- matrix(0, nrow(G3$z), q3)
    for (m in seq_len(nrow(G3$z))) {
      zm <- G3$z[m, ]; wm <- w3 + sqrt(2) * drop(C3 %*% zm)
      a <- -0.5 * q3 * log(2 * pi) - 0.5 * sum(wm * wm) + G3$lw[m] + sum(zm^2)
      for (x in seq_along(kids)) {
        # the child's mode, from its first-order change from the joint mode (Dec 22, 2026)
        cm <- child_mode(kids[x], wm, W2[x, ] - drop(matrix(pf$sols[[x]], q2, q3) %*% (wm - w3)), FALSE)
        C2 <- tryCatch(t(chol(solve(cm$e$h22))), error = function(err) diag(q2))
        ldc2 <- sum(log(diag(C2))) + 0.5 * q2 * log(2)
        if (grad) {
          ng <- nrow(G2$z); SC <- matrix(0, ng, npar); lt <- numeric(ng); GW <- matrix(0, ng, q2); G3x <- matrix(0, ng, q3)
          for (g in seq_len(ng)) { zg <- G2$z[g, ]; wg <- cm$w + sqrt(2) * drop(C2 %*% zg); cs <- child_score(kids[x], wg, wm)
            SC[g, ] <- cs$s; lt[g] <- cs$l - 0.5 * q2 * log(2 * pi) - 0.5 * sum(wg * wg) + G2$lw[g] + sum(zg^2)
            GW[g, ] <- cs$ga2 - wg; G3x[g, ] <- cs$ga3 }
          pg <- exp(lt - .lse(lt))
          SM[m, ] <- SM[m, ] + colSums(SC * pg)
          if (exact) {
            # the inner adaptation's derivatives (chan3.rs's school())
            gmu <- colSums(GW * pg); GC <- matrix(0, q2, q2)
            for (g in seq_len(ng)) GC <- GC + pg[g] * outer(GW[g, ], sqrt(2) * G2$z[g, ])
            GC[upper.tri(GC)] <- 0; diag(GC) <- diag(GC) + 1 / diag(C2)
            R2 <- .chol_adjoint(C2, GC)
            i <- (D$kid_ptr[kids[x]] + 1):D$kid_ptr[kids[x] + 1]; rows <- as.vector(outer(seq_len(nch), (i - 1L) * nch, `+`))
            a2 <- A2[rows, , drop = FALSE]; a3 <- A3[rows, , drop = FALSE]
            r3 <- rows3(kids[x], cm$w, wm, a2, R2)
            u <- solve(cm$e$h22, gmu + drop(crossprod(a2, r3$tau)))
            ea <- dd_times(r3, drop(a2 %*% u))
            al <- outer(r3$d, u) + dd_rows(r3, a2 %*% R2)
            CM[m, ] <- CM[m, ] + acc_theta(rows, cm$w, wm, ea, al, NULL)
            GAM[m, ] <- GAM[m, ] + colSums(G3x * pg) + drop(crossprod(a3, ea))
          }
        } else lt <- vapply(seq_len(nrow(G2$z)), function(g) { zg <- G2$z[g, ]; wg <- cm$w + sqrt(2) * drop(C2 %*% zg)
          child(kids[x], wg, wm, 0)$l - 0.5 * q2 * log(2 * pi) - 0.5 * sum(wg * wg) + G2$lw[g] + sum(zg^2) }, 1)
        a <- a + .lse(lt) + ldc2
      }
      if (exact) GAM[m, ] <- GAM[m, ] - wm
      outer_[m] <- a
    }
    lk[k] <- .lse(outer_) + ldc3
    if (grad) { pm <- exp(outer_ - .lse(outer_)); gtot <- gtot + colSums(SM * pm) }
    if (exact) {
      # the outer adaptation's derivatives (chan3.rs's school())
      gtot <- gtot + colSums(CM * pm)
      gbar <- colSums(GAM * pm); GC3 <- matrix(0, q3, q3)
      for (m in seq_len(nrow(G3$z))) GC3 <- GC3 + pm[m] * outer(GAM[m, ], sqrt(2) * G3$z[m, ])
      GC3[upper.tri(GC3)] <- 0; diag(GC3) <- diag(GC3) + 1 / diag(C3)
      R3 <- .chol_adjoint(C3, GC3)
      psi <- numeric(q3); keep <- list()
      for (x in seq_along(kids)) {
        i <- (D$kid_ptr[kids[x]] + 1):D$kid_ptr[kids[x] + 1]; rows <- as.vector(outer(seq_len(nch), (i - 1L) * nch, `+`))
        a2 <- A2[rows, , drop = FALSE]; a3 <- A3[rows, , drop = FALSE]; sol <- matrix(pf$sols[[x]], q2, q3)
        B <- a3 - a2 %*% sol
        r3 <- rows3(kids[x], W2[x, ], w3, B, R3)
        t2 <- drop(crossprod(a2, r3$tau)); t3 <- drop(crossprod(a3, r3$tau))
        H22 <- diag(q2)
        for (k1 in seq_len(nch)) for (k2 in seq_len(nch)) {
          r1 <- seq(k1, by = nch, length.out = r3$ni); r2 <- seq(k2, by = nch, length.out = r3$ni)
          H22 <- H22 - crossprod(a2[r1, , drop = FALSE] * r3$dd[, k1, k2], a2[r2, , drop = FALSE])
        }
        u2 <- solve(H22, t2); psi <- psi + t3 - drop(crossprod(sol, t2))
        keep[[x]] <- list(rows = rows, a2 = a2, a3 = a3, sol = sol, B = B, r3 = r3, u2 = u2)
      }
      u3 <- solve(pf$S, gbar + psi)
      for (x in seq_along(kids)) {
        kx <- keep[[x]]; wv <- kx$u2 - drop(kx$sol %*% u3)
        ea <- dd_times(kx$r3, drop(kx$a3 %*% u3) + drop(kx$a2 %*% wv))
        RB <- dd_rows(kx$r3, kx$B %*% R3)
        al <- outer(kx$r3$d, wv) - RB %*% t(kx$sol); be <- outer(kx$r3$d, u3) + RB
        gtot <- gtot + acc_theta(kx$rows, W2[x, ], w3, ea, al, be)
      }
    }
  }
  ll <- sum(lk); if (!is.finite(ll)) stop("the log-likelihood is not finite")
  if (grad) return(list(ll = ll, g = gtot))
  if (per_school) lk else ll
}

# Quasi-Newton (BFGS) steps on the gradient of the approximation itself (exact = TRUE), from B0
# (minus the Laplace approximation's Hessian) or a Newton matrix taken by central differences of
# the score with the adaptation held fixed, each direction at most 1 in every parameter; an
# updated matrix that fails, or gains next to nothing short of convergence, is replaced by the
# score's differences. Then once more from a Cholesky diagonal element at 0 moved away, the better
# end kept. The sampling variances from the score's differences (chan3.rs's fit())
.chan3_fit_r <- function(D, par0, free, G2, G3, maxit = 100, B0 = NULL) {
  f <- function(a) .chan3_loglik_r(D, a, G2, G3)
  fg <- function(a) .chan3_loglik_r(D, a, G2, G3, grad = TRUE)
  fx <- function(a) .chan3_loglik_r(D, a, G2, G3, grad = TRUE, exact = TRUE)
  idx <- which(free); nt <- length(par0); stp <- function(x) 1e-4 * pmax(abs(x), 1)
  score_b <- function(a) {
    B <- matrix(0, length(idx), length(idx))
    for (c in seq_along(idx)) { k <- idx[c]; h <- stp(a[k]); x <- a; x[k] <- a[k] + h; gp <- fg(x)$g; x[k] <- a[k] - h; gm <- fg(x)$g
      B[, c] <- -(gp[idx] - gm[idx]) / (2 * h) }
    (B + t(B)) / 2
  }
  dir_of <- function(B, g) { d <- .chan_dir(B, g); big <- max(abs(d)); if (big > 1) d / big else d }
  bfgs <- function(B, par, pold, g, gold) {
    sv <- (par - pold)[idx]; yv <- -(g - gold)[idx]; sy <- sum(sv * yv); bs <- drop(B %*% sv); sbs <- sum(sv * bs)
    if (sy > 1e-12 * max(abs(sbs), 1e-300) && sbs > 0) B + tcrossprod(yv) / sy - tcrossprod(bs) / sbs else B
  }
  line <- function(par, cur, dir) {
    t <- 1
    for (h in 1:40) { pn <- par; pn[idx] <- pn[idx] + t * dir
      v <- tryCatch(f(pn), error = function(e) NA)
      if (is.finite(v) && v >= cur - 1e-10 * (1 + abs(cur))) return(list(ok = TRUE, par = pn, cur = v))
      t <- t / 2 }
    list(ok = FALSE, par = par, cur = cur)
  }
  it <- 0
  climb <- function(st) {
    while (it < maxit && st$mg >= 1e-6) {
      it <<- it + 1
      old <- st$cur; pold <- st$par; dir <- dir_of(st$B, st$g[idx])
      ls <- line(st$par, st$cur, dir)
      if (!ls$ok) { if (st$fresh) break; st$B <- score_b(st$par); st$bpar <- st$par; st$fresh <- TRUE; next }
      st$par <- ls$par; st$cur <- ls$cur
      gold <- st$g; st$g <- fx(st$par)$g; st$mg <- max(abs(st$g[idx]))
      st$flat <- abs(st$cur - old) < 1e-9 * (1 + abs(st$cur))
      if (st$flat) {
        if (!st$fresh && st$mg >= 1e-3) { st$B <- score_b(st$par); st$bpar <- st$par; st$fresh <- TRUE; next }
        break
      }
      st$B <- bfgs(st$B, st$par, pold, st$g, gold); st$fresh <- FALSE
    }
    st
  }
  z <- fx(par0)
  ok0 <- !is.null(B0) && all(dim(B0) == length(idx)) && all(is.finite(B0))
  st <- list(par = par0, cur = z$ll, g = z$g, B = if (ok0) B0 else score_b(par0), bpar = par0, fresh = !ok0, flat = FALSE, mg = max(abs(z$g[idx])))
  st <- climb(st)
  # from a Cholesky factor's diagonal element at 0 (a stationary point by symmetry) once more
  q2 <- D$q2; q3 <- D$q3; nf <- D$nf; np2 <- q2 * (q2 + 1) / 2; p2 <- st$par; moved_diag <- FALSE
  for (bq in list(c(nf, q2), c(nf + np2, q3))) for (r in seq_len(bq[2]) - 1) {
    k <- bq[1] + r * (r + 1) / 2 + r + 1
    if (!free[k]) next
    row <- sqrt(sum(st$par[bq[1] + r * (r + 1) / 2 + 0:r + 1]^2))
    if (abs(st$par[k]) < 1e-3 * row || row < 1e-4) { p2[k] <- if (row < 1e-4) 0.1 else 0.3 * row; moved_diag <- TRUE }
  }
  if (moved_diag) {
    z2 <- tryCatch(fx(p2), error = function(e) NULL)
    if (!is.null(z2)) {
      s2 <- climb(list(par = p2, cur = z2$ll, g = z2$g, B = st$B, bpar = p2, fresh = FALSE, flat = FALSE, mg = max(abs(z2$g[idx]))))
      if (s2$cur > st$cur + 1e-9 * (1 + abs(st$cur))) st <- s2
    }
  }
  # the sampling variances: the score's differences at the estimates (the last matrix's, if fresh
  # and the estimates have moved by at most 1e-4 since)
  Bf <- if (st$fresh && max(abs(st$par - st$bpar)[idx]) <= 1e-4) st$B else score_b(st$par)
  V <- tryCatch({ M <- matrix(0, nt, nt); M[idx, idx] <- solve(Bf); M }, error = function(e) NULL)
  list(par = st$par, ll = st$cur, vcov_par = V, iterations = it, converged = st$mg < 1e-3 || st$flat, max_grad = st$mg)
}

.chan3_fit <- function(D, par0, free, G2, G3, maxit = 100, B0 = NULL) {
  if (.use_rust()) {
    gq2 <- attr(G2, "gh"); gq3 <- attr(G3, "gh")
    r <- .Call("wrap__rs_chan3_fit", .chan_fam_code(D$fam), .chan_link_code(D$link), as.integer(D$nch), as.integer(D$nf),
               as.double(D$y), as.double(D$nt), as.integer(D$kind), as.double(D$c0), as.double(t(D$jf)), as.integer(D$q2), as.integer(D$q3),
               as.double(t(D$z2)), as.double(t(D$z3)), as.integer(D$kid_ptr), as.integer(D$sch_ptr), as.double(par0), as.integer(free),
               as.double(gq2$x), as.double(gq2$w), as.double(gq3$x), as.double(gq3$w), as.integer(maxit),
               as.double(if (is.null(B0)) numeric(0) else B0), PACKAGE = "hlmsteps")
    if (!is.null(r$error)) stop(r$error, call. = FALSE)
    np <- length(r$par); r$vcov_par <- if (length(r$vcov_par)) matrix(r$vcov_par, np, np)
    return(r)
  }
  .chan3_fit_r(D, par0, free, G2, G3, maxit, B0)
}

# The log-likelihood and its gradient at par from the compiled core: exact = FALSE the score
# with the quadrature's adaptation held fixed, TRUE the gradient of the approximation itself
.chan3_llg_rust <- function(D, par, G2, G3, exact = TRUE) {
  gq2 <- attr(G2, "gh"); gq3 <- attr(G3, "gh")
  r <- .Call("wrap__rs_chan3_llg", .chan_fam_code(D$fam), .chan_link_code(D$link), as.integer(D$nch), as.integer(D$nf),
             as.double(D$y), as.double(D$nt), as.integer(D$kind), as.double(D$c0), as.double(t(D$jf)), as.integer(D$q2), as.integer(D$q3),
             as.double(t(D$z2)), as.double(t(D$z3)), as.integer(D$kid_ptr), as.integer(D$sch_ptr), as.double(par),
             as.double(gq2$x), as.double(gq2$w), as.double(gq3$x), as.double(gq3$w), as.integer(exact), PACKAGE = "hlmsteps")
  if (!is.null(r$error)) stop(r$error, call. = FALSE)
  r
}

# the number of points per random effect: inner (level 2) and outer (level 3). The inner
# rule needs more: with ordinal, multinomial or binary outcomes, few level-1 units per child
# and a large child-level variance, each child's posterior is far from normal. On EG (Dec 24,
# 2026) 5 points per effect with two child-level effects put the deviance 3 to 7 too high
# (8: within 0.25 of 12 and 16 points), and 3 points with three effects 13 too high (5: within
# 0.7 of 6); the outer rule's 5 and 3 points were within 0.05 of 8 and 5.
#
# Bernoulli and Poisson models (here since Dec 28, 2026; HLM3's quadrature before, R/agq3.R)
# keep that program's points: `points` is the outer rule's (20, 10 or 6 per effect for one,
# two or three school-level effects by default), the inner rule's at least 30 for one
# child-level effect, 8 for two, 5 for three. With them the deviances are HLM3's to 4e-4 with one
# child-level effect on EG (a random slope at level 2 is adapted differently there: 0.3).
.chan3_points <- function(spec, q2, q3) {
  p <- spec$settings$agq_points
  if (spec$settings$family %in% c("bernoulli", "poisson")) {
    n <- if (is.null(p)) c(20, 10, 6)[min(q3, 3)] else p
    return(c(c(max(n, 30), 8, 5, 3)[min(q2, 4)], n))
  }
  if (!is.null(p)) return(c(p, p))
  c(c(15, 8, 5, 3)[min(q2, 4)], c(15, 5, 3)[min(q3, 3)])
}

# Three-level ordinal, multinomial and count models (and Bernoulli and Poisson models) by
# nested adaptive quadrature, from the sparse Laplace estimates
.run_nested3_agq <- function(spec) {
  lap <- spec; lap$settings$method <- "Laplace"
  fl <- .run_nested3_lap(lap)
  de <- fl$slap_de; b <- fl$build
  if (length(de$D$classes) < 2) stop("three-level adaptive quadrature needs random effects at both levels; the Laplace approximation fits this model")
  D3 <- .chan3_data(de, b)
  q2 <- D3$q2; q3 <- D3$q3; nf <- D3$nf
  if (q2 * q3 > 16) stop("three-level adaptive quadrature is implemented for up to 16 random effects at levels 2 and 3 together (counting each category's effects); the Laplace approximation fits this model")
  .agq_nodes_check(spec, q2 + q3); pts <- .chan3_points(spec, q2, q3)
  gq2 <- .gh(pts[1]); gq3 <- .gh(pts[2])
  G2 <- .chan3_grid(gq2, q2); attr(G2, "gh") <- gq2; G3 <- .chan3_grid(gq3, q3); attr(G3, "gh") <- gq3
  diag_only <- identical(spec$settings$tau, "diagonal")
  pr2 <- .vech_pairs(q2); pr3 <- .vech_pairs(q3)
  free <- c(rep(TRUE, nf), !diag_only | pr2[, 1] == pr2[, 2], !diag_only | pr3[, 1] == pr3[, 2])
  # the search starts from minus the Laplace approximation's Hessian (Dec 24, 2026)
  B0 <- tryCatch(solve(fl$slap$vcov_par[free, free, drop = FALSE]), error = function(e) NULL)
  f <- .chan3_fit(D3, fl$slap$par, free, G2, G3, B0 = B0)
  # the delta method to (fixed, vech T2, vech T3)
  np2 <- nrow(pr2); np3 <- nrow(pr3)
  l2 <- f$par[nf + seq_len(np2)]; l3 <- f$par[nf + np2 + seq_len(np3)]
  j2 <- .chan_phi_l(l2, q2); j3 <- .chan_phi_l(l3, q3)
  Tm <- diag(nf + np2 + np3); Tm[nf + seq_len(np2), nf + seq_len(np2)] <- j2$jac; Tm[nf + np2 + seq_len(np3), nf + np2 + seq_len(np3)] <- j3$jac
  V <- if (!is.null(f$vcov_par)) Tm %*% f$vcov_par %*% t(Tm)
  fs <- list(fixed = f$par[seq_len(nf)], vcov = V, tau = list(.chan_unvech(j2$phi, q2), .chan_unvech(j3$phi, q3)))
  pc <- .slap_pieces(de, fs)
  out <- fl
  out$gamma <- pc$gamma; out$vcov <- pc$vcov; out$tau2 <- pc$tau[[1]]; out$tau3 <- pc$tau[[2]]
  out$se_tau2 <- pc$se_tau[[1]]; out$se_tau3 <- pc$se_tau[[2]]; out$boundary <- pc$boundary
  out$deviance <- -2 * f$ll; out$method <- "AGQ"; out$points <- pts; out$count <- pc$count
  out$iterations <- f$iterations; out$converged <- isTRUE(f$converged); out$iter_info <- .iter_em(f$iterations, "Newton-Raphson iterations")
  out$laplace_deviance <- fl$deviance; out$slap <- NULL; out$slap_de <- NULL; out$u <- NULL
  spec$settings$agq_points <- NULL; out$spec <- spec
  out
}
