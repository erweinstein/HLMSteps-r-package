# The sparse Laplace approximation for models whose random effects are crossed or
# multiple-membership (Dec 6, 2026): the R twin of src/rust/src/slap.rs, which see.
#
# Each observation's log-likelihood is written in channels, as in R/chan.R:
# ch = c0 + Jf beta + Z u, u holding every classification's random effects unit by unit
# (class k: J_k units, q_k effects each, u_kj ~ N(0, T_k)). With T_k = L_k L_k' and
# u_kj = L_k v_kj, v ~ N(0, I),
#   log L(theta) ~ max_v [sum_i l_i(ch_i) - |v|^2 / 2] - log|H| / 2,  H = A' W A + I,
# A = Z Lambda, W minus the channels' second derivatives (Skaug & Fournier, 2006, as in
# TMB). H is sparse: its Cholesky factor (Matrix's CHOLMOD here, faer's in Rust) gives the
# Newton steps for v and log|H|. The outer parameters (beta, then each class's Cholesky
# factor row by row) are found by Newton-Raphson with the approximation's analytic
# gradient (.slap_lgrad_r) and a Hessian from central differences of it, which at the end
# gives the sampling variances (until Dec 21, 2026 both came from differences of the
# approximation itself).

# D: list(fam, link, nch, nf, y, nt, kind, w1, c0, jf ((n nch) x nf), Z (sparse (n nch) x m),
# classes = list(c(q, J), ...))
.slap_lambda <- function(D, par) {
  o <- D$nf; blocks <- list()
  for (cl in D$classes) {
    q <- cl[1]; J <- cl[2]; pr <- .vech_pairs(q); L <- matrix(0, q, q)
    L[pr] <- par[o + seq_len(nrow(pr))]; o <- o + nrow(pr)
    blocks[[length(blocks) + 1]] <- Matrix::kronecker(Matrix::Diagonal(J), Matrix::Matrix(L, sparse = TRUE))
  }
  methods::as(Matrix::bdiag(blocks), "CsparseMatrix")
}

.slap_joint <- function(D, A, fe, v, need) {
  n <- length(D$y); nch <- D$nch
  CH <- matrix(fe + as.numeric(A %*% v), n, nch, byrow = TRUE)
  o <- suppressWarnings(.chan_obs(D$fam, D$link, D$y, D$nt, D$kind, CH))
  f <- sum(D$w1 * o$l) - 0.5 * sum(v^2)
  if (need == 0) return(list(f = f))
  g <- as.numeric(Matrix::crossprod(A, as.numeric(t(D$w1 * o$d)))) - v
  if (need == 1) return(list(f = f, g = g))
  # W: block diagonal, observation by observation, minus w1 times the second derivatives
  ii <- rep(seq_len(n), each = nch * nch); k1 <- rep(rep(seq_len(nch), nch), n); k2 <- rep(rep(seq_len(nch), each = nch), n)
  wv <- -D$w1[ii] * o$dd[cbind(ii, k1, k2)]
  W <- Matrix::sparseMatrix(i = (ii - 1) * nch + k1, j = (ii - 1) * nch + k2, x = wv, dims = c(n * nch, n * nch))
  H <- Matrix::forceSymmetric(Matrix::crossprod(A, W %*% A) + Matrix::Diagonal(ncol(A)))
  list(f = f, g = g, H = H)
}

.slap_chol <- function(H) tryCatch(Matrix::Cholesky(H, perm = TRUE, LDL = FALSE), error = function(e) NULL)

.slap_inner <- function(D, par, start) {
  Lam <- .slap_lambda(D, par); A <- methods::as(D$Z %*% Lam, "CsparseMatrix")
  fe <- D$c0 + drop(D$jf %*% par[seq_len(D$nf)])
  v <- start; m <- length(v)
  cur <- .slap_joint(D, A, fe, v, 2)
  if (!is.finite(cur$f)) { v <- numeric(m); cur <- .slap_joint(D, A, fe, v, 2); if (!is.finite(cur$f)) stop("the log-likelihood is not finite at the starting values") }
  for (it in 1:200) {
    shift <- 0; ch <- .slap_chol(cur$H)
    while (is.null(ch) && shift < 1e8) { shift <- if (shift == 0) 1e-4 else shift * 10; ch <- .slap_chol(cur$H + Matrix::Diagonal(m, shift)) }
    if (is.null(ch)) stop("the random effects' posterior has no mode")
    step <- as.numeric(Matrix::solve(ch, cur$g, system = "A")); t <- 1; moved <- FALSE
    for (h in 1:40) {
      vn <- v + t * step; nx <- .slap_joint(D, A, fe, vn, 2)
      if (is.finite(nx$f) && nx$f >= cur$f - 1e-12 * (1 + abs(cur$f))) { v <- vn; cur <- nx; moved <- TRUE; break }
      t <- t / 2
    }
    if (!moved || max(abs(step * t)) < 1e-11) break
  }
  ch <- .slap_chol(cur$H); if (is.null(ch)) stop("the random effects' posterior is not concave at its mode")
  list(f = cur$f, logdet = 2 * as.numeric(Matrix::determinant(ch, logarithm = TRUE, sqrt = TRUE)$modulus), v = v)
}

.slap_laplace <- function(D, par, start) { r <- .slap_inner(D, par, start); list(ll = r$f - 0.5 * r$logdet, v = r$v) }

.slap_num_step <- function(x) 1e-4 * pmax(abs(x), 1)

# The Laplace approximation's gradient in the outer parameters, analytic (the twin of
# slap.rs's lgrad(), which see): d/dtheta [f(v^, theta) - log|H| / 2] with dH/dtheta taken
# through v^ by the implicit function theorem, the observations' third derivatives by
# central differences of their second, and H^-1 (here the whole inverse, dense)
.slap_lgrad_r <- function(D, par, start) {
  r <- .slap_inner(D, par, start); v <- r$v; ll <- r$f - 0.5 * r$logdet
  n <- length(D$y); nch <- D$nch; nf <- D$nf; w <- D$w1
  Lam <- .slap_lambda(D, par); A <- methods::as(D$Z %*% Lam, "CsparseMatrix")
  fe <- D$c0 + drop(D$jf %*% par[seq_len(nf)])
  H <- .slap_joint(D, A, fe, v, 2)$H
  CH <- matrix(fe + as.numeric(A %*% v), n, nch, byrow = TRUE)
  o <- suppressWarnings(.chan_obs(D$fam, D$link, D$y, D$nt, D$kind, CH))
  Hi <- as.matrix(Matrix::solve(H)); AH <- as.matrix(A %*% Hi)
  rows <- function(k) (seq_len(n) - 1) * nch + k
  M <- array(0, c(n, nch, nch))
  for (k1 in seq_len(nch)) for (k2 in seq_len(nch)) M[, k1, k2] <- rowSums(AH[rows(k1), , drop = FALSE] * as.matrix(A[rows(k2), , drop = FALSE]))
  G <- matrix(0, n, nch)
  for (cc in seq_len(nch)) {
    h <- 1e-4 * (1 + abs(CH[, cc])); P <- CH; P[, cc] <- P[, cc] + h; Mi <- CH; Mi[, cc] <- Mi[, cc] - h
    dp <- suppressWarnings(.chan_obs(D$fam, D$link, D$y, D$nt, D$kind, P))$dd; dm <- suppressWarnings(.chan_obs(D$fam, D$link, D$y, D$nt, D$kind, Mi))$dd
    G[, cc] <- rowSums(matrix((dp - dm) / (2 * h) * M, n))
  }
  s <- as.numeric(Matrix::solve(H, Matrix::crossprod(A, as.numeric(t(w * G)))))
  As <- matrix(as.numeric(A %*% s), n, nch, byrow = TRUE)
  DAs <- matrix(0, n, nch); for (k1 in seq_len(nch)) for (k2 in seq_len(nch)) DAs[, k1] <- DAs[, k1] + o$dd[, k1, k2] * As[, k2]
  E <- o$d + 0.5 * G + 0.5 * DAs
  wE <- as.numeric(t(w * E)); wd <- as.numeric(t(w * o$d))
  grad <- numeric(length(par))
  grad[seq_len(nf)] <- as.numeric(crossprod(D$jf, wE))
  # D A H^-1, row (i, k) = sum_k1 D_i[k, k1] (A H^-1)[(i, k1), ]
  DAH <- matrix(0, n * nch, ncol(AH))
  for (k in seq_len(nch)) for (k1 in seq_len(nch)) DAH[rows(k), ] <- DAH[rows(k), ] + o$dd[, k, k1] * AH[rows(k1), , drop = FALSE]
  wZ <- D$Z * rep(w, each = nch)
  o2 <- nf; off <- 0
  for (cl in D$classes) {
    q <- cl[1]; J <- cl[2]; pr <- .vech_pairs(q)
    for (t in seq_len(nrow(pr))) {
      a <- pr[t, 1]; b <- pr[t, 2]; ca <- off + (seq_len(J) - 1) * q + a; cb <- off + (seq_len(J) - 1) * q + b
      Za <- D$Z[, ca, drop = FALSE]
      grad[o2 + t] <- sum(wE * as.numeric(Za %*% v[cb])) + sum(as.matrix(wZ[, ca, drop = FALSE]) * DAH[, cb, drop = FALSE]) +
        0.5 * sum(wd * as.numeric(Za %*% s[cb]))
    }
    o2 <- o2 + nrow(pr); off <- off + q * J
  }
  list(ll = ll, v = v, grad = grad)
}

.slap_fit_r <- function(D, fixed0, diag_only, maxit = 100) {
  nf <- D$nf; par <- fixed0; free <- rep(TRUE, nf)
  for (k in seq_along(D$classes)) {
    pr <- .vech_pairs(D$classes[[k]][1])
    par <- c(par, ifelse(pr[, 1] == pr[, 2], sqrt(0.5), 0)); free <- c(free, pr[, 1] == pr[, 2] | !isTRUE(diag_only[k]))
  }
  np <- length(par); idx <- which(free); nfr <- length(idx)
  m <- sum(vapply(D$classes, prod, 1))
  r0 <- .slap_laplace(D, par, numeric(m)); cur <- r0$ll; v0 <- r0$v
  # the gradient analytic (.slap_lgrad_r), the Hessian by central differences of it; Newton
  # steps on that Hessian, refreshed every few iterations and updated by BFGS in between,
  # stopping decided on a fresh one, and no step longer than 1 (slap.rs; Dec 21, 2026)
  gat <- function(p) { r <- .slap_lgrad_r(D, p, v0); list(g = r$grad[idx], v = r$v) }
  hat <- function(p) {
    H <- matrix(0, nfr, nfr)
    for (a in seq_len(nfr)) { k <- idx[a]; h <- .slap_num_step(p[k]); x <- p; x[k] <- p[k] + h; gp <- gat(x)$g; x[k] <- p[k] - h; gm <- gat(x)$g; H[, a] <- (gp - gm) / (2 * h) }
    (H + t(H)) / 2
  }
  it <- 0; converged <- FALSE; mg <- Inf; Am <- NULL; since <- 0; prev <- NULL
  while (it < maxit) {
    it <- it + 1
    gv <- gat(par); g <- gv$g; v0 <- gv$v; mg <- max(abs(g))
    if (mg < 1e-6) { converged <- TRUE; break }
    fresh <- is.null(Am) || since >= 4
    if (fresh) {
      Am <- -hat(par); me <- min(eigen(Am, symmetric = TRUE, only.values = TRUE)$values); sc <- max(abs(diag(Am)), 1e-8)
      if (!(me > 1e-10 * sc)) diag(Am) <- diag(Am) - me + 1e-6 * sc
      since <- 0
    } else if (!is.null(prev)) {
      sv <- par[idx] - prev$p[idx]; yv <- prev$g - g; sy <- sum(sv * yv); As <- drop(Am %*% sv); sas <- sum(sv * As)
      if (sas > 0 && sy > 1e-10 * sas) Am <- Am + tcrossprod(yv) / sy - tcrossprod(As) / sas
      since <- since + 1
    }
    dir <- tryCatch(solve(Am, g), error = function(e) NULL)
    if (is.null(dir)) { if (!fresh) { Am <- NULL; next }; stop("the information matrix is singular") }
    big <- max(abs(dir)); if (big > 1) dir <- dir / big
    t <- 1; accepted <- FALSE; old <- cur; pold <- par
    for (h in 1:40) {
      pn <- par; pn[idx] <- pn[idx] + t * dir
      r <- tryCatch(.slap_laplace(D, pn, v0), error = function(e) NULL)
      if (!is.null(r) && is.finite(r$ll) && r$ll >= cur - 1e-10 * (1 + abs(cur))) { par <- pn; cur <- r$ll; v0 <- r$v; accepted <- TRUE; break }
      t <- t / 2
    }
    step <- max(abs(dir * t))
    if (!accepted || (step < 1e-6 && abs(cur - old) < 1e-9 * (1 + abs(cur)))) {
      if (!fresh) { Am <- NULL; prev <- NULL; next }
      converged <- accepted || mg < 1e-3; break
    }
    prev <- list(p = pold, g = g)
    if (t < 1) Am <- NULL
  }
  gv <- gat(par); v0 <- gv$v; mg <- min(mg, max(abs(gv$g)))
  dv <- list(H = hat(par))
  Vf <- tryCatch(solve(-dv$H), error = function(e) NULL)
  # the delta method from the Cholesky factors to the covariance matrices' elements
  Jm <- diag(np); o <- nf; Ls <- list()
  for (k in seq_along(D$classes)) {
    q <- D$classes[[k]][1]; pr <- .vech_pairs(q); L <- matrix(0, q, q); L[pr] <- par[o + seq_len(nrow(pr))]; Ls[[k]] <- L
    Jm[o + seq_len(nrow(pr)), o + seq_len(nrow(pr))] <- .chan_phi_l(par[o + seq_len(nrow(pr))], q)$jac
    o <- o + nrow(pr)
  }
  Vp <- if (!is.null(Vf)) { Vp <- matrix(0, np, np); Vp[idx, idx] <- Vf; Vp }
  vc <- if (!is.null(Vp)) Jm %*% Vp %*% t(Jm)
  u <- as.numeric(.slap_lambda(D, par) %*% v0)
  # each factor with a non-negative diagonal (slap.rs): a column with a negative one, and its
  # units' v, change sign
  o <- nf; off <- 0
  for (k in seq_along(D$classes)) {
    q <- D$classes[[k]][1]; J <- D$classes[[k]][2]; pr <- .vech_pairs(q)
    for (b in seq_len(q)) {
      kd <- o + which(pr[, 1] == b & pr[, 2] == b)
      if (par[kd] < 0) {
        fl <- o + which(pr[, 2] == b); par[fl] <- -par[fl]
        if (!is.null(Vp)) { sg <- rep(1, np); sg[fl] <- -1; Vp <- Vp * tcrossprod(sg) }
        iv <- off + (seq_len(J) - 1) * q + b; v0[iv] <- -v0[iv]
      }
    }
    o <- o + nrow(pr); off <- off + q * J
  }
  list(fixed = par[seq_len(nf)], tau = lapply(Ls, tcrossprod), ll = cur, vcov = vc, vcov_par = Vp, u = u, v = v0, iterations = it, converged = converged,
       max_grad = mg, par = par)
}

.slap_fit <- function(D, fixed0, diag_only, maxit = 100) {
  if (.use_rust()) {
    Zt <- methods::as(D$Z, "RsparseMatrix")
    r <- .Call("wrap__rs_slap_fit", .chan_fam_code(D$fam), .chan_link_code(D$link), as.integer(D$nch), as.integer(D$nf),
               as.double(D$y), as.double(D$nt), as.integer(D$kind), as.double(D$w1), as.double(D$c0), as.double(t(D$jf)),
               as.integer(Zt@p), as.integer(Zt@j), as.double(Zt@x), as.integer(vapply(D$classes, `[`, 1, 1)),
               as.integer(vapply(D$classes, `[`, 1, 2)), as.double(fixed0), as.integer(rep_len(as.logical(diag_only), length(D$classes))), as.integer(maxit),
               PACKAGE = "hlmsteps")
    if (!is.null(r$error)) stop(r$error)
    np <- length(r$par)
    r$vcov <- if (length(r$vcov)) matrix(r$vcov, np, np)
    r$vcov_par <- if (length(r$vcov_par)) matrix(r$vcov_par, np, np)
    r$tau <- lapply(seq_along(D$classes), function(k) { q <- D$classes[[k]][1]; matrix(r$tau[[k]], q, q) })
    return(r)
  }
  .slap_fit_r(D, fixed0, diag_only, maxit)
}

.slap_fixed_start <- function(D, b0) {
  n <- length(D$y)
  Dc <- list(fam = D$fam, link = D$link, nch = D$nch, nf = D$nf, q = 0, y = D$y, nt = D$nt, kind = D$kind, w1 = D$w1, c0 = D$c0,
             jf = D$jf, jv = matrix(0, n * D$nch, 0), ptr = c(0L, n), w2 = 1)
  .chan_fixed_start(Dc, b0)
}

# ---------------------------------------------------------------- two-way cross-classified models

# the channel design of a non-normal outcome over the observations' rows of X (n x p) and the
# classes' effects (each class: q effects per unit from the columns of z (n x q), unit ids id):
# the chan.R families, with the thresholds of an ordinal outcome, a multinomial outcome's
# categories (each its own fixed and random effects) and a count's extra parameters
.slap_design <- function(spec, y, X, xlab, df, classes, d, nt = rep(1, length(y)), off = rep(0, length(y))) {
  st <- spec$settings; fam <- st$family; n <- length(y); p <- ncol(X)
  cf <- switch(fam, bernoulli = , binomial = "binary", poisson = "poisson", ordinal = "ordinal", multinomial = "nominal", fam)
  M <- NA; extra <- list()
  if (fam %in% c("ordinal", "multinomial")) {
    lev <- sort(unique(y)); M <- length(lev); yc <- match(y, lev) - 1; Cc <- M - 1
  }
  zi <- fam %in% c("zip", "zinb"); na <- fam %in% c("negbin", "zinb")
  if (zi && isTRUE(st$zi$random)) stop("a random intercept in the model for the excess zeros is for two-level models")
  W <- if (zi) { zp <- st$zi$predictors; Wm <- cbind(rep(1, n), if (length(zp)) as.matrix(d[, zp, drop = FALSE])); colnames(Wm) <- c("INTRCPT", toupper(zp))
    if (anyNA(Wm)) stop("missing values in the predictors of the excess zeros"); Wm } else matrix(0, n, 0)
  pz <- ncol(W)
  nch <- switch(cf, ordinal = 2L, nominal = Cc, 1L + zi + na)
  sep <- cf == "nominal"
  nreg <- if (sep) p * Cc else if (cf == "ordinal") p + Cc - 1 else p
  nf <- nreg + pz + na
  # each class's effects: q per unit (times the categories for a multinomial outcome)
  qs <- vapply(classes, function(cl) cl$q * (if (sep) Cc else 1), 1); Js <- vapply(classes, function(cl) cl$J, 1)
  offs <- c(0, cumsum(qs * Js))
  jf <- matrix(0, n * nch, nf); c0 <- numeric(n * nch); kind <- integer(n); yy <- y
  # the channel rows that carry the random effects: (row, observation, category)
  if (cf == "ordinal") {
    yy <- yc; kind <- ifelse(yc == 0, 0L, ifelse(yc == M - 1, 2L, 1L))
    up <- which(yc <= Cc - 1); lo <- which(yc >= 1)
    r1 <- (up - 1) * 2 + 1; jf[r1, seq_len(p)] <- X[up, ]; k <- up[yc[up] >= 1]; jf[cbind((k - 1) * 2 + 1, p + yc[k])] <- 1
    r2 <- (lo - 1) * 2 + 2; jf[r2, seq_len(p)] <- X[lo, ]; k <- lo[yc[lo] >= 2]; jf[cbind((k - 1) * 2 + 2, p + yc[k] - 1)] <- 1
    crow <- c(r1, r2); cobs <- c(up, lo); ccat <- rep(0, length(crow))
  } else if (cf == "nominal") {
    yy <- ifelse(yc == M - 1, 0, yc + 1)
    crow <- integer(0); cobs <- integer(0); ccat <- integer(0)
    for (m in 0:(Cc - 1)) { r <- (seq_len(n) - 1) * Cc + m + 1; jf[r, m * p + seq_len(p)] <- X
      crow <- c(crow, r); cobs <- c(cobs, seq_len(n)); ccat <- c(ccat, rep(m, n)) }
  } else {
    r <- (seq_len(n) - 1) * nch + 1; jf[r, seq_len(p)] <- X; c0[r] <- off
    if (zi) jf[r + 1, p + seq_len(pz)] <- W
    if (na) jf[(seq_len(n) - 1) * nch + nch, nf] <- 1
    crow <- r; cobs <- seq_len(n); ccat <- rep(0, n)
  }
  zi_ <- zj <- integer(0); zx <- numeric(0)
  for (k in seq_along(classes)) {
    cl <- classes[[k]]
    spl <- split(seq_along(cl$ti), factor(cl$ti, levels = seq_len(n))); len <- lengths(spl)[cobs]
    sel <- unlist(spl[cobs], use.names = FALSE)
    zi_ <- c(zi_, rep(crow, len)); zx <- c(zx, cl$tx[sel])
    zj <- c(zj, offs[k] + cl$tu[sel] * qs[k] + rep(ccat, len) * cl$q + cl$ta[sel])
  }
  Z <- Matrix::sparseMatrix(i = zi_, j = zj + 1, x = zx, dims = c(n * nch, offs[length(offs)]))
  Z <- Matrix::drop0(Z)
  D <- list(fam = cf, link = "logit", nch = nch, nf = nf, y = yy, nt = nt, kind = kind, w1 = rep(1, n), c0 = c0, jf = jf, Z = Z,
            classes = lapply(seq_along(classes), function(k) c(qs[k], Js[k])))
  # labels and d.f. of the regression coefficients
  if (sep) { lab <- paste0(rep(xlab, Cc), "(", rep(0:(Cc - 1), each = p), ")"); dff <- rep(df, Cc) }
  else if (cf == "ordinal") { lab <- c(xlab, if (Cc > 1) paste0("THOLD", 2:Cc)); dff <- c(df, rep(df[1], Cc - 1)) }
  else { lab <- xlab; dff <- df }
  # starting values: the model without random effects (a Poisson fit first for counts)
  b0 <- numeric(nf)
  if (cf == "ordinal" && Cc > 1) b0[p + seq_len(Cc - 1)] <- seq_len(Cc - 1)
  if (fam %in% c("negbin", "zip", "zinb")) {
    Dp <- D; Dp$fam <- "poisson"; Dp$nch <- 1L; Dp$nf <- p; r1 <- (seq_len(n) - 1) * nch + 1
    Dp$jf <- jf[r1, seq_len(p), drop = FALSE]; Dp$c0 <- c0[r1]
    gp <- .slap_fixed_start(Dp, c(log(mean(y) + 0.1), rep(0, p - 1)))
    b0 <- c(gp, if (zi) c(-1, rep(0, pz - 1)), if (na) 0)
  }
  b0 <- .slap_fixed_start(D, b0)
  elab <- lapply(classes, function(cl) if (sep) paste0(rep(cl$lab, Cc), "(", rep(0:(Cc - 1), each = cl$q), ")") else cl$lab)
  names(elab) <- vapply(classes, function(cl) cl$side, "")
  list(D = D, b0 = b0, lab = lab, df = dff, nreg = nreg, p = p, pz = pz, na = na, zlab = colnames(W), M = M, elab = elab)
}

# the fit's pieces: the regression coefficients, each class's T with SEs, the count's extras
.slap_pieces <- function(de, f) {
  nf <- de$D$nf; i <- seq_len(de$nreg)
  V <- f$vcov
  g <- stats::setNames(f$fixed[i], de$lab)
  Vg <- if (!is.null(V)) V[i, i, drop = FALSE] else matrix(NA, length(i), length(i)); dimnames(Vg) <- list(de$lab, de$lab)
  o <- nf; Ts <- list(); Ss <- list(); bd <- logical(length(de$D$classes))
  for (k in seq_along(de$D$classes)) {
    q <- de$D$classes[[k]][1]; pr <- .vech_pairs(q); np <- nrow(pr)
    Tm <- f$tau[[k]]; dimnames(Tm) <- list(de$elab[[k]], de$elab[[k]])
    S <- matrix(0, q, q); if (!is.null(V)) { S[pr] <- sqrt(pmax(0, diag(V)[o + seq_len(np)])); S[pr[, 2:1, drop = FALSE]] <- S[pr] }
    dimnames(S) <- dimnames(Tm); Ts[[k]] <- Tm; Ss[[k]] <- S; o <- o + np
    # (a covariance matrix on its boundary, singular to rounding: chan.rs's Fit::boundary)
    mx <- max(0, diag(Tm)); bd[k] <- q > 0 && (mx == 0 || min(eigen(Tm, symmetric = TRUE, only.values = TRUE)$values) < 1e-6 * mx)
  }
  count <- if (de$pz + de$na > 0) list(fixed_all = f$fixed, vcov_all = V, robust_all = matrix(NA_real_, nf, nf), p = de$nreg, pz = de$pz, na = de$na,
                                       zlab = de$zlab, zr = FALSE, tau_all = NULL, se_tau_all = NULL)
  list(gamma = g, vcov = Vg, tau = Ts, se_tau = Ss, count = count, boundary = bd)
}

# a classification's random effects for .slap_design(): each observation's (unit, effect, value)
# triplets, from its effects' covariates z (n x q) and unit ids (one unit per observation)
.slap_class <- function(z, id, J, lab, side) {
  n <- nrow(z); q <- ncol(z)
  list(q = q, J = J, ti = rep(seq_len(n), q), tu = rep(id - 1L, q), ta = rep(seq_len(q) - 1L, each = n), tx = as.vector(z), lab = lab, side = side)
}

# the same from a multiple-membership factor's design (n x qU, effect-major: column a U + u)
.slap_class_mm <- function(Z, q, U, lab, side) {
  t <- Matrix::summary(methods::as(Z, "CsparseMatrix")); j <- t$j - 1L
  list(q = q, J = U, ti = t$i, tu = j %% U, ta = j %/% U, tx = t$x, lab = lab, side = side)
}

.slap_npar <- function(de, diag_only) de$D$nf + sum(vapply(seq_along(de$D$classes), function(k) { q <- de$D$classes[[k]][1]; if (isTRUE(diag_only[k])) q else q * (q + 1) / 2 }, 1))

.run_crossed_lap <- function(spec) {
  st <- spec$settings; fam <- .or(st$family, "normal")
  if (fam == "normal") stop("the Laplace approximation is for non-normal outcomes")
  if (isTRUE(st$overdispersion)) stop("over-dispersion applies to PQL, not to full ML (Laplace)")
  b <- .cc_build(spec)
  if (b$qr + b$qc == 0) stop("the model has no random effects")
  classes <- list()
  if (b$qr) classes[[length(classes) + 1]] <- .slap_class(b$zrm, b$rid, b$R, b$rr, "row")
  if (b$qc) classes[[length(classes) + 1]] <- .slap_class(b$zcm, b$cid, b$C, b$cr, "col")
  nt <- if (is.null(st$trials)) rep(1, b$n) else b$d[[st$trials]]
  off <- if (is.null(st$exposure)) rep(0, b$n) else { e <- b$d[[st$exposure]]; if (any(e <= 0)) stop("exposure must be positive"); log(e) }
  if (fam %in% c("ordinal", "multinomial") && !"INTRCPT" %in% names(spec$eq) && fam == "ordinal") stop("ordinal models need the level-1 intercept")
  de <- .slap_design(spec, b$y, b$X, b$lab, b$df, classes, b$d, nt, off)
  diag_only <- rep(FALSE, length(classes))
  f <- .slap_fit(de$D, de$b0, diag_only)
  if (is.null(f$vcov)) stop("the information matrix is singular at the estimates; try fewer random effects")
  pc <- .slap_pieces(de, f)
  side <- vapply(classes, `[[`, "", "side")
  Tr <- if (b$qr) pc$tau[[which(side == "row")]] else matrix(0, 0, 0); Tc <- if (b$qc) pc$tau[[which(side == "col")]] else matrix(0, 0, 0)
  fit <- list(spec = spec, gamma = pc$gamma, vcov = pc$vcov, sigma2 = NA, tau_row = Tr, tau_col = Tc, tau_cell = NULL,
              se_tau_row = if (b$qr) pc$se_tau[[which(side == "row")]], se_tau_col = if (b$qc) pc$se_tau[[which(side == "col")]],
              deviance = -2 * f$ll, df = de$df, n = b$n, rows = b$R, cols = b$C, method = "Laplace", family = fam,
              categories = if (fam %in% c("ordinal", "multinomial")) de$M, chisq = NULL, build = b, npar = .slap_npar(de, diag_only),
              iterations = f$iterations, converged = isTRUE(f$converged), iter_info = .iter_em(f$iterations, "Newton-Raphson iterations"),
              count = pc$count, quad_points = 1L, u = f$u, slap = .slap_keep(de, f))
  class(fit) <- c("hlm_crossed_lap_fit", if (fam %in% c("ordinal", "multinomial")) "hlm_crossed_cat_fit", "hlm_crossed_fit")
  fit
}

# the level-1 model of a non-normal outcome in a cross-classified or multiple-membership model
# (the sampling model and link, then eta), for the printed equations
.slap_level1 <- function(spec, Y, s1, u2, M = NA) {
  st <- spec$settings; fam <- st$family; ex <- st$exposure
  switch(fam,
    bernoulli = c(paste0("    Prob(", Y, " = 1 | u_", u2, ") = phi_", s1), paste0("    log[phi_", s1, "/(1 - phi_", s1, ")] = eta_", s1)),
    binomial = c(paste0("    ", Y, " | u_", u2, " ~ Binomial(", toupper(st$trials), "_", s1, ", phi_", s1, ")"), paste0("    log[phi_", s1, "/(1 - phi_", s1, ")] = eta_", s1)),
    poisson = c(paste0("    E(", Y, " | u_", u2, ") = ", if (!is.null(ex)) paste0(toupper(ex), "_", s1, "*"), "lambda_", s1), paste0("    log[lambda_", s1, "] = eta_", s1)),
    ordinal = c(paste0("    phi*_m", s1, " = Prob[", Y, " <= m | u_", u2, "],  m = 0, ..., ", M - 2), paste0("    log[phi*_m", s1, "/(1 - phi*_m", s1, ")] = eta_", s1, " + \u03b4_m")),
    multinomial = c(paste0("    phi_m", s1, " = Prob[", Y, " = m | u_", u2, "],  m = 0, ..., ", M - 1, " (", M - 1, " the reference)"),
                    paste0("    log[phi_m", s1, "/phi_", M - 1, s1, "] = eta_m", s1, " (each m < ", M - 1, " with its own coefficients and random effects)")),
    .count_level1_text(spec, Y, "u", u2, s1))
}

.slap_cc_equations <- function(x) {
  eq <- .cc_equations(x$spec); Y <- paste0(toupper(x$spec$outcome), "_ijk")
  l1 <- sub(paste0(Y, " = "), "eta_ijk = ", eq[2], fixed = TRUE)
  if (endsWith(l1, " + e_ijk")) l1 <- substr(l1, 1, nchar(l1) - 8)
  c(eq[1], .slap_level1(x$spec, Y, "ijk", "jk", .or(x$categories, NA)), l1, eq[-(1:2)])
}

# the dispersion and the model for the excess zeros (.count_print's, without the zero model's
# random intercept)
.slap_count_print <- function(fit) {
  if (is.null(fit$count)) return(invisible())
  k <- fit$count; pa <- .count_parts(list(count = k))
  if (!is.null(pa$alpha)) { a <- pa$alpha
    cat(sprintf("\nDispersion (negative binomial: variance mu + alpha mu^2)\n    alpha = %.6f   SE %.6f   (log alpha = %.6f, SE %.6f)\n", a$alpha, a$se_alpha, a$log_alpha, a$se_log_alpha))
    if (a$log_alpha < -10) cat(.alpha_note()) }
  if (!is.null(pa$zero)) { z <- pa$zero
    cat("\nModel for the excess zeros: logit(pi) =", paste0(.greek()$d, seq_len(nrow(z)) - 1, c("", if (nrow(z) > 1) paste0("*", k$zlab[-1])), collapse = " + "), "\n")
    cat(sprintf("%-28s %12s %12s %9s %8s %10s\n", "Effect", "Coefficient", "Standard", "z-ratio", "p-value", "Odds ratio"))
    cat(sprintf("%-28s %12s %12s\n", "", "", "error"))
    for (i in seq_len(nrow(z))) cat(sprintf("%s %12s %12s %9.3f %8s %10.6f\n", paste0(z$effect[i], strrep(" ", max(0, 28 - nchar(z$effect[i])))),
                                            .fmt(z$coefficient[i]), .fmt(z$se[i]), z$z[i], .fmt_p(z$p[i]), z$odds_ratio[i]))
    cat(sprintf("    (pi = %.4f at the predictors' zero)\n", stats::plogis(z$coefficient[1])))
    if (nrow(z) == 1 && z$coefficient[1] < -10)
      cat("    The probability of an excess zero went to its boundary (0): the data show no zeros beyond\n",
          "   the count model's, so the model without zero inflation fits as well. Convergence messages\n",
          "   and the zero model's standard error are not meaningful at that boundary.\n", sep = "")
  }
}

#' @export
print.hlm_crossed_lap_fit <- function(x, ...) {
  G <- .greek()
  fl <- switch(x$family, negbin = "negative binomial", zip = "zero-inflated Poisson", zinb = "zero-inflated negative binomial", x$family)
  cat("Cross-classified model,", fl, "outcome, full maximum likelihood (Laplace approximation at the random effects' joint mode)", "\n")
  cat("Level-1 units:", x$n, "  Row units:", x$rows, "  Column units:", x$cols, "\n\n")
  cat(.slap_cc_equations(x), sep = "\n")
  pr <- function(Tm, nm) { if (!length(Tm)) return(); cat("\n", nm, "\n", sep = ""); for (i in seq_len(nrow(Tm)))
    cat(sprintf("  %-20s", rownames(Tm)[i]), paste(formatC(Tm[i, ], format = "f", digits = 5, width = 11), collapse = ""), "\n", sep = "") }
  pr(x$tau_row, paste(G$t, "(rows, b)")); pr(x$tau_col, paste(G$t, "(columns, c)"))
  pr(x$se_tau_row, paste("Standard errors of", G$t, "(rows, b)")); pr(x$se_tau_col, paste("Standard errors of", G$t, "(columns, c)"))
  cat("\nDeviance =", formatC(x$deviance, format = "f", digits = 6), "\nNumber of estimated parameters =", x$npar, "\n\n")
  se <- sqrt(diag(x$vcov)); z <- x$gamma / se
  cat(sprintf("%-14s %12s %12s %9s %8s %8s\n", "Fixed effect", "Coefficient", "SE", "t-ratio", "d.f.", "p-value"))
  for (i in seq_along(x$gamma)) cat(sprintf("%s %12s %12s %9.3f %8d %8s\n", format(names(x$gamma)[i], width = 14), .fmt(x$gamma[i]), .fmt(se[i]), z[i], as.integer(x$df[i]), .fmt_p(p_t(z[i], x$df[i]))))
  lab <- if (x$family %in% c("poisson", "negbin", "zip", "zinb")) "Event rate ratio" else "Odds ratio"
  cat(sprintf("\n%-14s %12s %14s %20s\n", "Fixed effect", "Coefficient", lab, "95% interval"))
  for (i in seq_along(x$gamma)) { tq <- stats::qt(0.975, x$df[i])
    cat(sprintf("%s %12s %14.6f %20s\n", format(names(x$gamma)[i], width = 14), .fmt(x$gamma[i]), exp(x$gamma[i]),
                sprintf("(%.3f,%.3f)", exp(x$gamma[i] - tq * se[i]), exp(x$gamma[i] + tq * se[i])))) }
  .slap_count_print(x)
  ii <- iteration_info(x); if (!is.null(ii)) cat("\n", ii$text, "\n", sep = "")
  .print_boundary(x)
  invisible(x)
}

# ---------------------------------------------------------------- multiple-membership models

.run_mm_lap <- function(spec) {
  st <- spec$settings; fam <- .or(st$family, "normal")
  if (fam == "normal") stop("the Laplace approximation is for non-normal outcomes")
  b <- .mm_build(spec)
  classes <- list()
  for (k in seq_along(b$facs)) { fk <- b$facs[[k]]; if (fk$q) classes[[length(classes) + 1]] <- .slap_class_mm(fk$Z, fk$q, fk$U, fk$names, names(b$facs)[k]) }
  if (!length(classes)) stop("the model has no random effects")
  nt <- if (!is.null(b$nt)) b$nt else rep(1, b$n)
  de <- .slap_design(spec, b$y, b$X, colnames(b$X), b$df, classes, b$d, nt)
  diag_only <- rep(FALSE, length(classes))
  f <- .slap_fit(de$D, de$b0, diag_only)
  if (is.null(f$vcov)) stop("the information matrix is singular at the estimates; try fewer random effects")
  pc <- .slap_pieces(de, f)
  side <- vapply(classes, `[[`, "", "side"); tk <- function(s) if (any(side == s)) pc$tau[[which(side == s)]]
  sk <- function(s) if (any(side == s)) pc$se_tau[[which(side == s)]]
  XL <- names(spec$data$more)
  fit <- structure(list(spec = spec, gamma = pc$gamma, vcov = pc$vcov, sigma2 = NA, tau_members = tk("members"), tau_clusters = tk("clusters"),
                        tau_more = if (length(XL)) stats::setNames(lapply(XL, tk), XL), more_units = if (length(XL)) vapply(b$more, `[[`, 1, "U"),
                        se_tau = stats::setNames(lapply(side, sk), side),
                        deviance = -2 * f$ll, df = de$df, n = b$n, members = b$U, clusters = b$K, method = "Laplace", family = fam,
                        categories = if (fam %in% c("ordinal", "multinomial")) de$M, npar = .slap_npar(de, diag_only), build = b, n_deleted = sum(!b$keep),
                        iterations = f$iterations, converged = isTRUE(f$converged), iter_info = .iter_em(f$iterations, "Newton-Raphson iterations"),
                        count = pc$count, u = f$u, slap = .slap_keep(de, f)),
                   class = c("hlm_mm_lap_fit", "hlm_mm_fit", "hlm_crossed_fit"))
  fit
}

#' @export
print.hlm_mm_lap_fit <- function(x, ...) {
  G <- .greek(); D <- x$spec$data; b <- x$build
  fl <- switch(x$family, negbin = "negative binomial", zip = "zero-inflated Poisson", zinb = "zero-inflated negative binomial", x$family)
  cat("Multiple-membership model,", fl, "outcome, full maximum likelihood (Laplace approximation at the random effects' joint mode)", "\n")
  cat("Level-1 units: ", x$n, "  ", D$label, " units: ", x$members, if (x$clusters) paste0("  ", toupper(D$id2), " units: ", x$clusters),
      if (length(x$more_units)) paste0("  ", names(x$more_units), " units: ", x$more_units, collapse = ""), "\n", sep = "")
  nm <- rowSums(!is.na(b$unit))
  cat(sprintf("%s units per level-1 unit: %d to %d (mean %.2f); weights: %s\n", D$label, min(nm), max(nm), mean(nm), .or(D$wdesc, "equal")))
  if (isTRUE(x$n_deleted > 0)) cat(x$n_deleted, "level-1 records with missing values left out\n")
  eq <- .mm_equations(x$spec); s1 <- .mm_sub(x$spec)
  cat("\n"); cat(c(eq[1], .slap_level1(x$spec, paste0(toupper(x$spec$outcome), "_", s1), s1, "N(i)", .or(x$categories, NA)), eq[-1]), sep = "\n")
  pr <- function(Tm, nm) { if (!length(Tm)) return(); cat("\n", nm, "\n", sep = ""); for (i in seq_len(nrow(Tm)))
    cat(sprintf("  %-24s", rownames(Tm)[i]), paste(formatC(Tm[i, ], format = "f", digits = 5, width = 12), collapse = ""), "\n", sep = "") }
  lab <- function(s, k = 0) switch(s, members = paste0(D$label, ", b"), clusters = paste0(toupper(D$id2), ", c"), paste0(s, ", ", .mm_xletter(k)))
  XL <- names(D$more)
  pr(x$tau_members, paste0(G$t, " (", lab("members"), ")")); if (x$clusters) pr(x$tau_clusters, paste0(G$t, " (", lab("clusters"), ")"))
  for (k in seq_along(x$tau_more)) pr(x$tau_more[[k]], paste0(G$t, " (", lab(XL[k], k), ")"))
  for (s in names(x$se_tau)) pr(x$se_tau[[s]], paste0("Standard errors of ", G$t, " (", lab(s, match(s, XL)), ")"))
  cat("\nDeviance =", formatC(x$deviance, format = "f", digits = 6), "\nNumber of estimated parameters =", x$npar,
      sprintf("\nAIC = %.3f, BIC = %.3f", x$deviance + 2 * x$npar, x$deviance + log(x$n) * x$npar), "\n\n")
  se <- sqrt(diag(x$vcov)); z <- x$gamma / se
  cat(sprintf("%-32s %12s %12s %9s %8s %8s\n", "Fixed effect", "Coefficient", "SE", "t-ratio", "d.f.", "p-value"))
  for (i in seq_along(x$gamma)) cat(sprintf("%s %12s %12s %9.3f %8d %8s\n", format(names(x$gamma)[i], width = 32), .fmt(x$gamma[i]), .fmt(se[i]), z[i],
                                            as.integer(x$df[i]), .fmt_p(p_t(z[i], x$df[i]))))
  rl <- if (x$family %in% c("poisson", "negbin", "zip", "zinb")) "Event rate ratio" else "Odds ratio"
  cat(sprintf("\n%-32s %12s %14s %20s\n", "Fixed effect", "Coefficient", rl, "95% interval"))
  for (i in seq_along(x$gamma)) { tq <- stats::qt(0.975, x$df[i])
    cat(sprintf("%s %12s %14.6f %20s\n", format(names(x$gamma)[i], width = 32), .fmt(x$gamma[i]), exp(x$gamma[i]),
                sprintf("(%.3f,%.3f)", exp(x$gamma[i] - tq * se[i]), exp(x$gamma[i] + tq * se[i])))) }
  .slap_count_print(x)
  ii <- iteration_info(x); if (!is.null(ii)) cat("\n", ii$text, "\n", sep = "")
  .print_boundary(x)
  invisible(x)
}

# the sparse Laplace fit's extras for crossed_results() and mm_results(): the SEs of each
# classification's covariance matrix and a count's dispersion and model for the excess zeros
.slap_results <- function(fit) {
  mat <- function(m) if (length(m)) list(names = as.list(rownames(m)), values = lapply(seq_len(nrow(m)), function(i) as.list(unname(m[i, ]))))
  se <- if (inherits(fit, "hlm_mm_lap_fit")) lapply(fit$se_tau, mat) else list(row = mat(fit$se_tau_row), col = mat(fit$se_tau_col))
  pa <- if (!is.null(fit$count)) .count_parts(list(count = fit$count))
  list(se_tau = se, alpha = pa$alpha, zero = if (!is.null(pa$zero)) lapply(seq_len(nrow(pa$zero)), function(i) lapply(as.list(pa$zero[i, ]), unname)),
       converged = isTRUE(fit$converged))
}

# what snuts() needs from a sparse Laplace fit: the design, the estimates and their covariance in
# the fit's own parameters, and the parameters' labels
.slap_keep <- function(de, f) {
  fl <- c(de$lab, if (de$pz) paste0("ZERO/", de$zlab), if (de$na) "log(alpha)")
  tl <- unlist(lapply(seq_along(de$D$classes), function(k) { q <- de$D$classes[[k]][1]; pr <- .vech_pairs(q); e <- de$elab[[k]]
    paste0("tau[", names(de$elab)[k], "] ", ifelse(pr[, 1] == pr[, 2], e[pr[, 1]], paste0(e[pr[, 1]], " x ", e[pr[, 2]]))) }))
  list(D = de$D, par = f$par, v = f$v, vcov_par = f$vcov_par, labels = list(fixed = fl, tau = tl))
}

# ---------------------------------------------------------------- three-level nested models

# Three-level models with ordinal, multinomial or count outcomes: the level-2 and level-3
# random effects are two classifications of the sparse Laplace fit (each level-2 unit within
# one level-3 unit), so the same approximation applies (Dec 6, 2026)
.run_nested3_lap <- function(spec) {
  st <- spec$settings; fam <- st$family
  if (identical(st$method, "AGQ")) return(.run_nested3_agq(spec))
  if (!identical(st$method, "Laplace")) stop("three-level ordinal, multinomial and count models are fitted by adaptive quadrature (estimation(method = \"AGQ\")) or the Laplace approximation (\"Laplace\")")
  if (isTRUE(st[["firc"]]) || !is.null(st$weights) || length(st$constraints)) stop("FIRC, sampling weights and constraints aren't available with the sparse Laplace fit, as yet")
  b <- .build(spec)
  J <- max(b$g2); K <- max(b$g3)
  classes <- list()
  if (ncol(b$Z2)) classes[[length(classes) + 1]] <- .slap_class(b$Z2, b$g2, J, colnames(b$Z2), "level2")
  if (ncol(b$Z3)) classes[[length(classes) + 1]] <- .slap_class(b$Z3, b$g3, K, colnames(b$Z3), "level3")
  if (!length(classes)) stop("the model has no random effects")
  nt <- .trials(spec, b); off <- .offset(spec, b)
  df <- tryCatch(.fixed_df(list(spec = spec, build = b, n = length(b$y), J = J, K = K)), error = function(e) rep(length(b$y) - ncol(b$X), ncol(b$X)))
  xl <- colnames(b$X); xl <- ifelse(grepl("^[0-9]+$", xl), paste0(.greek()$g, xl), xl)
  de <- .slap_design(spec, b$y, b$X, xl, unname(df), classes, b$d, nt, off)
  diag_only <- rep(identical(st$tau, "diagonal"), length(classes))
  f <- .slap_fit(de$D, de$b0, diag_only)
  if (is.null(f$vcov)) stop("the information matrix is singular at the estimates; try fewer random effects")
  pc <- .slap_pieces(de, f)
  for (k in which(pc$boundary)) pc$se_tau[[k]][] <- NA
  side <- vapply(classes, `[[`, "", "side"); tk <- function(s, l) if (any(side == s)) l[[which(side == s)]]
  structure(list(spec = spec, gamma = pc$gamma, vcov = pc$vcov, tau2 = tk("level2", pc$tau), tau3 = tk("level3", pc$tau),
                 se_tau2 = tk("level2", pc$se_tau), se_tau3 = tk("level3", pc$se_tau), boundary = any(pc$boundary), deviance = -2 * f$ll, df = de$df,
                 n = length(b$y), J = J, K = K, method = "Laplace", family = fam, categories = if (fam %in% c("ordinal", "multinomial")) de$M,
                 npar = .slap_npar(de, diag_only), build = b, iterations = f$iterations, converged = isTRUE(f$converged),
                 iter_info = .iter_em(f$iterations, "Newton-Raphson iterations"), count = pc$count, u = f$u, slap = .slap_keep(de, f), slap_de = de),
            class = "hlm_nested_lap_fit")
}

#' @export
print.hlm_nested_lap_fit <- function(x, ...) {
  G <- .greek()
  fl <- switch(x$family, negbin = "negative binomial", zip = "zero-inflated Poisson", zinb = "zero-inflated negative binomial", x$family)
  cat("Three-level model,", fl, "outcome, full maximum likelihood", if (identical(x$method, "AGQ"))
    sprintf("(adaptive Gauss-Hermite quadrature, nested: %d points per level-2 and %d per level-3 random effect)", as.integer(x$points[1]), as.integer(x$points[2]))
    else "(Laplace approximation at the random effects' joint mode)", "\n")
  cat("Level-1 units:", x$n, "   Level-2 units:", x$J, "   Level-3 units:", x$K, "\n\n")
  eq <- tryCatch(.equations(x$spec), error = function(e) NULL); if (length(eq)) cat(eq, sep = "\n")
  pr <- function(Tm, nm) { if (!length(Tm)) return(); cat("\n", nm, "\n", sep = ""); for (i in seq_len(nrow(Tm)))
    cat(sprintf("  %-22s", rownames(Tm)[i]), paste(formatC(Tm[i, ], format = "f", digits = 5, width = 11), collapse = ""), "\n", sep = "") }
  pr(x$tau2, paste0(G$t, " (level 2)")); pr(x$tau3, paste0(G$t, " (level 3)"))
  if (!isTRUE(x$boundary)) { pr(x$se_tau2, paste0("Standard errors of ", G$t, " (level 2)")); pr(x$se_tau3, paste0("Standard errors of ", G$t, " (level 3)")) }
  else cat(sub("level-2 covariance matrix is", "level-2 or level-3 covariance matrix is", .boundary_note(), fixed = TRUE))
  cat("\nDeviance =", formatC(x$deviance, format = "f", digits = 6), "\nNumber of estimated parameters =", x$npar, "\n")
  if (!is.null(x$laplace_deviance)) cat("(the Laplace approximation's deviance: ", formatC(x$laplace_deviance, format = "f", digits = 6), ")\n", sep = "")
  cat("\n")
  se <- sqrt(diag(x$vcov)); z <- x$gamma / se
  cat(sprintf("%-28s %12s %12s %9s %8s %8s\n", "Fixed effect", "Coefficient", "SE", "t-ratio", "d.f.", "p-value"))
  for (i in seq_along(x$gamma)) cat(sprintf("%s %12s %12s %9.3f %8d %8s\n", format(names(x$gamma)[i], width = 28), .fmt(x$gamma[i]), .fmt(se[i]), z[i],
                                            as.integer(x$df[i]), .fmt_p(p_t(z[i], x$df[i]))))
  rl <- if (x$family %in% c("poisson", "negbin", "zip", "zinb")) "Event rate ratio" else "Odds ratio"
  cat(sprintf("\n%-28s %12s %14s %20s\n", "Fixed effect", "Coefficient", rl, "95% interval"))
  for (i in seq_along(x$gamma)) { tq <- stats::qt(0.975, x$df[i])
    cat(sprintf("%s %12s %14.6f %20s\n", format(names(x$gamma)[i], width = 28), .fmt(x$gamma[i]), exp(x$gamma[i]),
                sprintf("(%.3f,%.3f)", exp(x$gamma[i] - tq * se[i]), exp(x$gamma[i] + tq * se[i])))) }
  .slap_count_print(x)
  ii <- iteration_info(x); if (!is.null(ii)) cat("\n", ii$text, "\n", sep = "")
  .print_boundary(x)
  invisible(x)
}

# serve()'s results for a three-level sparse Laplace fit
.slap_nested_results <- function(fit) {
  se <- sqrt(diag(fit$vcov)); z <- fit$gamma / se
  mat <- function(m) if (length(m)) list(names = as.list(rownames(m)), values = lapply(seq_len(nrow(m)), function(i) as.list(unname(m[i, ]))))
  # each row with its level-1, level-2 and level-3 names (HLM's layout), or for ordinal and
  # multinomial outcomes HLM's heading and label as .cat_results() gives them
  st <- fit$build$st; ns <- nrow(st); G <- .greek(); P <- c("INTRCPT", toupper(fit$spec$l1$var))
  catf <- fit$family %in% c("ordinal", "multinomial")
  fixed <- lapply(seq_along(fit$gamma), function(i) {
    r <- list(effect = names(fit$gamma)[i], coefficient = unname(fit$gamma[i]), se = unname(se[i]),
              t = unname(z[i]), df = unname(fit$df[i]), p = unname(p_t(z[i], fit$df[i])))
    if (!catf) return(if (i <= ns) c(list(l1 = st$l1[i], l2 = st$l2[i], l3 = st$l3[i]), r) else r)
    k <- if (fit$family == "multinomial") (i - 1) %/% ns
    j <- if (fit$family == "multinomial") (i - 1) %% ns + 1 else i
    cg <- if (is.null(k)) "" else paste0("(", k, ")")
    if (j > ns) { head <- "Thresholds"; lab <- paste0(sub(",.*", "", names(fit$gamma)[i]), ", ", G$d, i - ns) }
    else {
      head <- sprintf("%s %s, %s%d%s", "For", .lvl1name(st$l1[j], FALSE), G$b, match(st$l1[j], P) - 1, cg)
      lab <- paste0(.lvl2name(st$l2[j]), "/", if (st$l3[j] == "INTRCPT") "INTRCPT3" else st$l3[j], ", ", G$g, st$label[j], cg)
    }
    c(list(category = k, heading = head, label = lab), r)
  })
  list(method = fit$method, points = fit$points, laplace_deviance = fit$laplace_deviance, boundary = isTRUE(fit$boundary),
       family = fit$family, categories = fit$categories, n = fit$n, J = fit$J, K = fit$K,
       fixed = .with_ratios(fixed),
       tau2 = mat(fit$tau2), tau3 = mat(fit$tau3), deviance = fit$deviance, npar = fit$npar, iterations = iteration_info(fit),
       laplace = list(se_tau = list(level2 = mat(fit$se_tau2), level3 = mat(fit$se_tau3)),
                      alpha = if (!is.null(fit$count)) .count_parts(list(count = fit$count))$alpha),
       text = utils::capture.output(print(fit)))
}
