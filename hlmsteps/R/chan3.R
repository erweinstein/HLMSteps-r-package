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
# mode, as the sparse Laplace fit computes it. The outer parameters are found by Newton-Raphson
# on numerical derivatives, starting from the sparse Laplace estimates.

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

# grad = TRUE: also the score with the quadrature's adaptation held fixed (each node's position),
# as chan3.rs's loglik_grad(): list(ll, g)
.chan3_loglik_r <- function(D, th, G2, G3, per_school = FALSE, grad = FALSE) {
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
    list(l = sum(o$l), s = c(drop(crossprod(D$jf[rows, , drop = FALSE], dv)), gz2[pr2[, 1]] * w2[pr2[, 2]], gz3[pr3[, 1]] * w3[pr3[, 2]]))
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
    for (m in seq_len(nrow(G3$z))) {
      zm <- G3$z[m, ]; wm <- w3 + sqrt(2) * drop(C3 %*% zm)
      a <- -0.5 * q3 * log(2 * pi) - 0.5 * sum(wm * wm) + G3$lw[m] + sum(zm^2)
      for (x in seq_along(kids)) {
        # the child's mode, from its first-order change from the joint mode (Dec 22, 2026)
        cm <- child_mode(kids[x], wm, W2[x, ] - drop(matrix(pf$sols[[x]], q2, q3) %*% (wm - w3)), FALSE)
        C2 <- tryCatch(t(chol(solve(cm$e$h22))), error = function(err) diag(q2))
        ldc2 <- sum(log(diag(C2))) + 0.5 * q2 * log(2)
        if (grad) {
          SC <- matrix(0, nrow(G2$z), npar); lt <- numeric(nrow(G2$z))
          for (g in seq_len(nrow(G2$z))) { zg <- G2$z[g, ]; wg <- cm$w + sqrt(2) * drop(C2 %*% zg); cs <- child_score(kids[x], wg, wm)
            SC[g, ] <- cs$s; lt[g] <- cs$l - 0.5 * q2 * log(2 * pi) - 0.5 * sum(wg * wg) + G2$lw[g] + sum(zg^2) }
          SM[m, ] <- SM[m, ] + colSums(SC * exp(lt - .lse(lt)))
        } else lt <- vapply(seq_len(nrow(G2$z)), function(g) { zg <- G2$z[g, ]; wg <- cm$w + sqrt(2) * drop(C2 %*% zg)
          child(kids[x], wg, wm, 0)$l - 0.5 * q2 * log(2 * pi) - 0.5 * sum(wg * wg) + G2$lw[g] + sum(zg^2) }, 1)
        a <- a + .lse(lt) + ldc2
      }
      outer_[m] <- a
    }
    lk[k] <- .lse(outer_) + ldc3
    if (grad) gtot <- gtot + colSums(SM * exp(outer_ - .lse(outer_)))
  }
  ll <- sum(lk); if (!is.finite(ll)) stop("the log-likelihood is not finite")
  if (grad) return(list(ll = ll, g = gtot))
  if (per_school) lk else ll
}

# Quasi-Newton (BFGS) steps on the score with the adaptation held fixed, from a Newton matrix
# taken by central differences of that score; then quasi-Newton steps on the numerical gradient
# of the log-likelihood itself, from the score's differences. Each direction is at most 1 in
# every parameter; in the second part an updated matrix that gains next to nothing short of
# convergence is replaced by the score's differences. The sampling variances from the score's differences (chan3.rs's fit())
.chan3_fit_r <- function(D, par0, free, G2, G3, maxit = 100) {
  f <- function(a) .chan3_loglik_r(D, a, G2, G3)
  fg <- function(a) .chan3_loglik_r(D, a, G2, G3, grad = TRUE)
  idx <- which(free); nt <- length(par0); stp <- function(x) 1e-4 * pmax(abs(x), 1)
  num_grad <- function(a) { g <- numeric(nt); for (k in idx) { h <- stp(a[k]); b <- a; b[k] <- a[k] + h; fp <- f(b); b[k] <- a[k] - h; g[k] <- (fp - f(b)) / (2 * h) }; g }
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
  par <- par0; z <- fg(par); cur <- z$ll; g <- z$g; B <- score_b(par); fresh <- TRUE
  it <- 0; flat <- FALSE
  while (it < maxit) {
    it <- it + 1
    old <- cur; pold <- par; dir <- dir_of(B, g[idx])
    ls <- line(par, cur, dir); par <- ls$par; cur <- ls$cur
    if (!ls$ok && !fresh) { B <- score_b(par); fresh <- TRUE; next }
    gold <- g; g <- fg(par)$g; mg <- max(abs(g[idx]))
    flat <- ls$ok && abs(cur - old) < 1e-9 * (1 + abs(cur))
    if (!ls$ok || flat || mg < 1e-6) break
    B <- bfgs(B, par, pold, g, gold); fresh <- FALSE
  }
  # the maximum of the approximation itself: quasi-Newton steps on its numerical gradient
  Bfix <- score_b(par); bpar <- par; Bq <- Bfix; updated <- FALSE
  gn <- num_grad(par); mg <- max(abs(gn[idx])); steps <- 0
  while (mg >= 1e-6 && it < maxit && steps < 8) {
    it <- it + 1; steps <- steps + 1
    old <- cur; pold <- par; dir <- dir_of(Bq, gn[idx])
    ls <- line(par, cur, dir)
    if (!ls$ok) { if (updated) { Bq <- Bfix; updated <- FALSE; next }; break }
    par <- ls$par; cur <- ls$cur
    gold <- gn; gn <- num_grad(par); mg <- max(abs(gn[idx]))
    flat <- abs(cur - old) < 1e-9 * (1 + abs(cur))
    if (flat && updated && mg >= 1e-3) { Bfix <- score_b(par); bpar <- par; Bq <- Bfix; updated <- FALSE; next }
    if (flat) break
    Bq <- bfgs(Bq, par, pold, gn, gold); updated <- TRUE
  }
  # the sampling variances: the score's differences at the estimates (those at the end of the
  # search if the estimates have since moved by at most 1e-4)
  Bf <- if (max(abs(par - bpar)[idx]) > 1e-4) score_b(par) else Bfix
  V <- tryCatch({ M <- matrix(0, nt, nt); M[idx, idx] <- solve(Bf); M }, error = function(e) NULL)
  list(par = par, ll = cur, vcov_par = V, iterations = it, converged = mg < 1e-3 || flat, max_grad = mg)
}

.chan3_fit <- function(D, par0, free, G2, G3, maxit = 100) {
  if (.use_rust()) {
    gq2 <- attr(G2, "gh"); gq3 <- attr(G3, "gh")
    r <- .Call("wrap__rs_chan3_fit", .chan_fam_code(D$fam), .chan_link_code(D$link), as.integer(D$nch), as.integer(D$nf),
               as.double(D$y), as.double(D$nt), as.integer(D$kind), as.double(D$c0), as.double(t(D$jf)), as.integer(D$q2), as.integer(D$q3),
               as.double(t(D$z2)), as.double(t(D$z3)), as.integer(D$kid_ptr), as.integer(D$sch_ptr), as.double(par0), as.integer(free),
               as.double(gq2$x), as.double(gq2$w), as.double(gq3$x), as.double(gq3$w), as.integer(maxit), PACKAGE = "hlmsteps")
    if (!is.null(r$error)) stop(r$error, call. = FALSE)
    np <- length(r$par); r$vcov_par <- if (length(r$vcov_par)) matrix(r$vcov_par, np, np)
    return(r)
  }
  .chan3_fit_r(D, par0, free, G2, G3, maxit)
}

# the number of points per random effect: inner (level 2) and outer (level 3)
.chan3_points <- function(spec, q2, q3) {
  p <- spec$settings$agq_points
  if (!is.null(p)) return(c(p, p))
  c(c(15, 5, 3)[min(q2, 3)], c(15, 5, 3)[min(q3, 3)])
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
  f <- .chan3_fit(D3, fl$slap$par, free, G2, G3)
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
