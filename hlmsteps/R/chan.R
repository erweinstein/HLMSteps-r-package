# Generalized linear mixed models through "channels" (Dec 6, 2026): ordinal and multinomial
# outcomes by adaptive quadrature or the Laplace approximation, and counts with
# over-dispersion or excess zeros (negative binomial, zero-inflated Poisson and zero-inflated
# negative binomial), all by full maximum likelihood (Hedeker & Gibbons, 1994, 2006; Hedeker,
# 2003; Hall, 2000; SuperMix: Hedeker, Gibbons, du Toit & Cheng, 2008).
#
# Each observation's log-likelihood depends on a few linear predictors, its channels: for an
# ordinal outcome the two cumulative arguments around the observed category, for a multinomial
# one a logit per non-reference category, for counts log mu, the logit of a structural zero
# and log alpha. Channel k of observation i is c0 + Jf theta + Jv v (theta the fixed parameters,
# v the level-2 unit's random effects), so a family needs only its log-likelihood and first and
# second derivatives in its channels. The marginal likelihood is computed by adaptive
# Gauss-Hermite quadrature at each unit's posterior mode (Pinheiro & Bates, 1995; one point is
# the Laplace approximation), with its gradient and Hessian by Louis' identity, and maximized by
# Newton steps over the fixed parameters and the Cholesky factor of T. The compiled version
# (src/rust/src/chan.rs, which the HLMSteps engine shares) and the R version below compute the
# same thing.

.chan_fam_code <- function(f) match(f, c("binary", "ordinal", "poisson", "nominal", "negbin", "zip", "zinb")) - 1L
.chan_link_code <- function(l) match(.or(l, "logit"), c("logit", "probit", "cloglog")) - 1L

# ---------------------------------------------------------------- the families (R version)

.chan_lcdf <- function(link, x) switch(link,
  logit = { p <- stats::plogis(x); list(l = stats::plogis(x, log.p = TRUE), d = 1 - p, dd = -p * (1 - p)) },
  probit = { lp <- stats::pnorm(x, log.p = TRUE); r <- exp(stats::dnorm(x, log = TRUE) - lp); list(l = lp, d = r, dd = -r * (x + r)) },
  cloglog = { t <- exp(x); em <- expm1(t); g <- t / em
    list(l = log(-expm1(-t)), d = ifelse(t < 1e-300, 1, g), dd = ifelse(t < 1e-300, 0, t * (em - t * exp(t)) / em^2)) })
.chan_lsurv <- function(link, x) if (link == "cloglog") { t <- exp(x); list(l = -t, d = -t, dd = -t) } else {
  a <- .chan_lcdf(link, -x); list(l = a$l, d = -a$d, dd = a$dd) }
.chan_logdens <- function(link, x) switch(link,
  logit = { p <- stats::plogis(x); list(l = stats::dlogis(x, log = TRUE), g = 1 - 2 * p) },
  probit = list(l = stats::dnorm(x, log = TRUE), g = -x),
  cloglog = list(l = x - exp(x), g = 1 - exp(x)))

# (log1p(x) - x/(1+x))/x and (x^2/(1+x)^2 - 2 (log1p(x) - x/(1+x)))/x, by their series for small x
.chan_nb_fg <- function(x) {
  f <- g <- numeric(length(x)); sm <- !is.na(x) & x < 1e-2
  if (any(sm)) { xs <- x[sm]; fs <- gs <- 0; xp <- 1
    for (n in 2:13) { xp <- xp * xs; sg <- if (n %% 2 == 0) 1 else -1
      fs <- fs + sg * (n - 1) * xp / n; if (n >= 3) gs <- gs + sg * (n - 1) * (n - 2) * xp / n }
    f[sm] <- fs; g[sm] <- gs }
  if (any(!sm)) { xl <- x[!sm]; f0 <- log1p(xl) - xl / (1 + xl); f[!sm] <- f0 / xl; g[!sm] <- (xl^2 / (1 + xl)^2 - 2 * f0) / xl }
  list(f = f, g = g)
}

# the negative binomial log-likelihood and its derivatives (chan.rs's nb_ll), exact as alpha goes
# to 0: lgamma(y + 1/alpha) - lgamma(1/alpha) + y log alpha = sum_{k<y} log1p(alpha k)
.chan_nb <- function(y, eta, s) {
  n <- length(y); mu <- exp(eta); a <- rep_len(exp(s), n); x <- a * mu; lp <- log1p(x); fg <- .chan_nb_fg(x)
  s0 <- s1 <- s2 <- numeric(n); ex <- y <= 1e6 & y == floor(y)
  for (i in which(ex & y > 0)) { ak <- a[i] * (seq_len(y[i]) - 1); t <- ak / (1 + ak)
    s0[i] <- sum(log1p(ak)); s1[i] <- sum(t); s2[i] <- sum(t * t) }
  if (any(!ex)) { i <- !ex; r <- 1 / a[i]; d0 <- digamma(y[i] + r) - digamma(r); d1 <- trigamma(y[i] + r) - trigamma(r)
    s0[i] <- lgamma(y[i] + r) - lgamma(r) + y[i] * log(a[i]); s1[i] <- y[i] - d0 / a[i]; s2[i] <- y[i] - 2 * d0 / a[i] - d1 / a[i]^2 }
  tail <- ifelse(x > 0, mu * lp / x, mu)
  l <- s0 - lgamma(y + 1) + y * eta - y * lp - tail
  le <- (y - mu) / (1 + x); lee <- -mu * (1 + a * y) / (1 + x)^2
  ls <- s1 - y * x / (1 + x) + mu * fg$f
  lss <- ls - s2 + y * x^2 / (1 + x)^2 + mu * fg$g
  les <- -x * (y - mu) / (1 + x)^2
  list(l = l, e = le, s = ls, ee = lee, es = les, ss = lss)
}

# each observation's log-likelihood and its derivatives in the channels: CH is n x nch; returns
# l (n), d (n x nch) and dd (n x nch x nch)
.chan_obs <- function(fam, link, y, nt, kind, CH) {
  n <- nrow(CH); k <- ncol(CH); d <- matrix(0, n, k); dd <- array(0, c(n, k, k))
  if (fam == "binary") {
    a <- .chan_lcdf(link, CH[, 1]); b <- .chan_lsurv(link, CH[, 1]); f <- nt - y
    d[, 1] <- y * a$d + f * b$d; dd[, 1, 1] <- y * a$dd + f * b$dd
    lc <- ifelse(nt > 1, lgamma(nt + 1) - lgamma(y + 1) - lgamma(f + 1), 0)
    l <- ifelse(y > 0, y * a$l, 0) + ifelse(f > 0, f * b$l, 0) + lc
  } else if (fam == "ordinal") {
    l <- numeric(n)
    i <- kind == 0; if (any(i)) { a <- .chan_lcdf(link, CH[i, 1]); l[i] <- a$l; d[i, 1] <- a$d; dd[i, 1, 1] <- a$dd }
    i <- kind == 2; if (any(i)) { a <- .chan_lsurv(link, CH[i, 2]); l[i] <- a$l; d[i, 2] <- a$d; dd[i, 2, 2] <- a$dd }
    i <- kind == 1
    if (any(i)) {
      hi <- CH[i, 1]; lo <- CH[i, 2]
      lfh <- .chan_lcdf(link, hi)$l; lsh <- .chan_lsurv(link, hi)$l; lfl <- .chan_lcdf(link, lo)$l; lsl <- .chan_lsurv(link, lo)$l
      lp <- ifelse(hi + lo < 0, lfh + log1p(-exp(lfl - lfh)), lsl + log1p(-exp(lsh - lsl)))
      dh <- .chan_logdens(link, hi); dl <- .chan_logdens(link, lo)
      A <- exp(dh$l - lp); B <- exp(dl$l - lp)
      l[i] <- lp; d[i, 1] <- A; d[i, 2] <- -B
      dd[i, 1, 1] <- dh$g * A - A^2; dd[i, 1, 2] <- dd[i, 2, 1] <- A * B; dd[i, 2, 2] <- -dl$g * B - B^2
    }
  } else if (fam == "poisson") {
    mu <- exp(CH[, 1]); d[, 1] <- y - mu; dd[, 1, 1] <- -mu; l <- y * CH[, 1] - mu - lgamma(y + 1)
  } else if (fam == "nominal") {
    m <- pmax(0, apply(CH, 1, max)); lse <- m + log(exp(-m) + rowSums(exp(CH - m)))
    P <- exp(CH - lse); Y <- outer(y, seq_len(k), "==") * 1
    d <- Y - P
    for (c in seq_len(k)) for (e in seq_len(k)) dd[, c, e] <- -P[, c] * ((c == e) - P[, e])
    l <- ifelse(y >= 1, CH[cbind(seq_len(n), pmax(y, 1))], 0) - lse
  } else if (fam == "negbin") {
    v <- .chan_nb(y, CH[, 1], CH[, 2])
    l <- v$l; d[, 1] <- v$e; d[, 2] <- v$s; dd[, 1, 1] <- v$ee; dd[, 1, 2] <- dd[, 2, 1] <- v$es; dd[, 2, 2] <- v$ss
  } else {
    # zero-inflated counts: channel 2 is the logit of a structural zero
    zi <- fam == "zinb"; zeta <- CH[, 2]; pi <- stats::plogis(zeta)
    cnt <- if (zi) .chan_nb(y, CH[, 1], CH[, 3]) else { mu <- exp(CH[, 1]); list(l = y * CH[, 1] - mu - lgamma(y + 1), e = y - mu, ee = -mu) }
    # zeros: log(pi + (1 - pi) e^c), c the count model's log P(0)
    mu <- exp(CH[, 1])
    if (zi) { a <- exp(CH[, 3]); am <- a * mu; lp <- log1p(am)
      c0 <- -lp / a; ce <- -mu / (1 + am); cee <- -mu / (1 + am)^2; cs <- lp / a - mu / (1 + am)
      ces <- a * mu^2 / (1 + am)^2; css <- mu / (1 + am) - lp / a + a * mu^2 / (1 + am)^2
    } else { c0 <- -mu; ce <- -mu; cee <- -mu }
    mx <- pmax(zeta, c0); l0 <- mx + log(exp(zeta - mx) + exp(c0 - mx))
    p <- exp(zeta - l0); qq <- 1 - p; pq <- p * qq
    z0 <- y == 0
    sp <- ifelse(zeta > 0, zeta + log1p(exp(-zeta)), log1p(exp(zeta)))
    l <- ifelse(z0, l0, cnt$l) - sp
    d[, 1] <- ifelse(z0, qq * ce, cnt$e); d[, 2] <- ifelse(z0, p - pi, -pi)
    dd[, 1, 1] <- ifelse(z0, qq * cee + pq * ce^2, cnt$ee)
    dd[, 1, 2] <- dd[, 2, 1] <- ifelse(z0, -pq * ce, 0)
    dd[, 2, 2] <- ifelse(z0, pq, 0) - pi * (1 - pi)
    if (zi) {
      d[, 3] <- ifelse(z0, qq * cs, cnt$s)
      dd[, 1, 3] <- dd[, 3, 1] <- ifelse(z0, qq * ces + pq * ce * cs, cnt$es)
      dd[, 3, 3] <- ifelse(z0, qq * css + pq * cs^2, cnt$ss)
      dd[, 2, 3] <- dd[, 3, 2] <- ifelse(z0, -pq * cs, 0)
    }
  }
  list(l = l, d = d, dd = dd)
}

# ---------------------------------------------------------------- the two-level fit (R version)

.vech_pairs <- function(q) { r <- unlist(lapply(seq_len(q), function(i) rep(i, i))); s <- unlist(lapply(seq_len(q), seq_len)); cbind(r, s) }
.chan_unvech <- function(phi, q) { m <- matrix(0, q, q); pr <- .vech_pairs(q); m[pr] <- phi; m[pr[, 2:1, drop = FALSE]] <- phi; m }

# one unit at the fixed parameters thf and Cholesky factor Lm of Phi: its marginal
# log-likelihood by quadrature at the posterior mode of the standardized effects w (u = Lm w,
# w ~ N(0, I), so a singular Phi needs no inverse), the gradient and Hessian in (fixed, vech L)
# and the posterior mean, covariance and mode of w (chan.rs's Data::unit())
.chan_unit_r <- function(D, j, thf, Lm, Z, lw, start, need) {
  q <- D$q; nch <- D$nch; nf <- D$nf; pr <- .vech_pairs(q); np <- nrow(pr); nt <- nf + np
  i <- D$ptr[j] + seq_len(D$ptr[j + 1] - D$ptr[j])
  rows <- as.vector(outer(seq_len(nch), (i - 1) * nch, `+`))     # observation-major channel rows
  Jf <- D$jf[rows, , drop = FALSE]; Jv <- D$jv[rows, , drop = FALSE]
  base <- D$c0[rows] + drop(Jf %*% thf)
  y <- D$y[i]; nt_ <- D$nt[i]; kind <- D$kind[i]; w1 <- D$w1[i]; ni <- length(i)
  JvL <- Jv %*% Lm
  cond <- function(w) {
    CH <- matrix(base + drop(JvL %*% w), ni, nch, byrow = TRUE)
    .chan_obs(D$fam, D$link, y, nt_, kind, CH)
  }
  obj <- function(w) {
    o <- cond(w); l <- sum(w1 * o$l)
    G <- matrix(o$d * w1, ni, nch); g <- drop(crossprod(JvL, as.vector(t(G))))
    H <- matrix(0, q, q)
    for (k in seq_len(nch)) for (k2 in seq_len(nch)) {
      wk <- w1 * o$dd[, k, k2]; if (all(wk == 0)) next
      Jk <- JvL[seq(k, by = nch, length.out = ni), , drop = FALSE]; Jk2 <- JvL[seq(k2, by = nch, length.out = ni), , drop = FALSE]
      H <- H + crossprod(Jk * wk, Jk2)
    }
    list(l = l - 0.5 * sum(w * w), g = g - w, H = H - diag(q))
  }
  v <- start; cur <- obj(v)
  if (!is.finite(cur$l)) { v <- numeric(q); cur <- obj(v) }
  for (it in 1:200) {
    R <- tryCatch(chol(-cur$H), error = function(e) NULL); if (is.null(R)) break
    step <- backsolve(R, backsolve(R, cur$g, transpose = TRUE)); t <- 1; moved <- FALSE
    for (h in 1:40) {
      vn <- v + t * step; nv <- obj(vn)
      if (is.finite(nv$l) && nv$l >= cur$l - 1e-12 * (1 + abs(cur$l))) { v <- vn; cur <- nv; moved <- TRUE; break }
      t <- t / 2
    }
    if (!moved || max(abs(step * t)) < 1e-12) break
  }
  mode <- v
  cl <- tryCatch(t(chol(chol2inv(chol(-cur$H)))), error = function(e) diag(q))
  ldc <- sum(log(diag(cl))) + 0.5 * q * log(2)
  # the nodes: w = mode + sqrt(2) C z
  W <- sweep(sqrt(2) * Z %*% t(cl), 2, mode, `+`)
  ng <- nrow(Z); lt <- numeric(ng); S <- matrix(0, ng, nt); H2 <- if (need >= 2) vector("list", ng)
  for (g in seq_len(ng)) {
    ww <- W[g, ]; o <- cond(ww); l <- sum(w1 * o$l)
    lt[g] <- l - 0.5 * q * log(2 * pi) - 0.5 * sum(ww * ww) + lw[g] + sum(Z[g, ]^2) + ldc
    if (need >= 1) {
      # each channel row's derivative of eta in (fixed, L): the fixed design, then Jv[, r] w[s]
      De <- cbind(Jf, Jv[, pr[, 1], drop = FALSE] * rep(ww[pr[, 2]], each = nrow(Jv)))
      G <- matrix(o$d * w1, ni, nch); S[g, ] <- drop(crossprod(De, as.vector(t(G))))
      if (need >= 2) {
        Hg <- matrix(0, nt, nt)
        for (k in seq_len(nch)) for (k2 in seq_len(nch)) {
          wk <- w1 * o$dd[, k, k2]; if (all(wk == 0)) next
          Dk <- De[seq(k, by = nch, length.out = ni), , drop = FALSE]; Dk2 <- De[seq(k2, by = nch, length.out = ni), , drop = FALSE]
          Hg <- Hg + crossprod(Dk * wk, Dk2)
        }
        H2[[g]] <- Hg
      }
    }
  }
  ok <- is.finite(lt); mx <- max(lt[ok]); e <- ifelse(ok, exp(lt - mx), 0); s0 <- sum(e)
  ll <- mx + log(s0); wts <- e / s0
  mean <- drop(crossprod(wts, W)); cov <- crossprod(W * wts, W) - tcrossprod(mean)
  out <- list(ll = ll, mean = mean, cov = cov, mode = mode)
  if (need >= 1) out$grad <- drop(crossprod(wts, S))
  if (need >= 2) {
    Hs <- crossprod(S * wts, S)
    for (g in which(ok)) Hs <- Hs + wts[g] * H2[[g]]
    out$hess <- Hs - tcrossprod(out$grad)
  }
  out
}

# all units at theta (fixed parameters, then the Cholesky factor of Phi, row-wise vech); the
# modes, means and covariances are of the standardized effects
.chan_total_r <- function(D, theta, gh, start, need) {
  q <- D$q; nf <- D$nf; pr <- .vech_pairs(q); np <- nrow(pr); nt <- nf + np
  if (any(!is.finite(theta))) stop("the parameters are not finite")
  Lm <- matrix(0, q, q); Lm[pr] <- theta[nf + seq_len(np)]
  Z <- as.matrix(expand.grid(rep(list(gh$x), q))); lw <- rowSums(log(as.matrix(expand.grid(rep(list(gh$w), q)))))
  J <- length(D$w2); thf <- theta[seq_len(nf)]
  tot <- list(ll = 0, grad = numeric(nt), hess = matrix(0, nt, nt), scores = matrix(0, J, nt), mean = matrix(0, J, q),
              cov = array(0, c(J, q, q)), mode = matrix(0, J, q), lls = numeric(J))
  for (j in seq_len(J)) {
    o <- .chan_unit_r(D, j, thf, Lm, Z, lw, start[j, ], need); w <- D$w2[j]
    tot$ll <- tot$ll + w * o$ll; tot$lls[j] <- w * o$ll
    if (need >= 1) { tot$grad <- tot$grad + w * o$grad; tot$scores[j, ] <- w * o$grad }
    if (need >= 2) tot$hess <- tot$hess + w * o$hess
    tot$mean[j, ] <- o$mean; tot$cov[j, , ] <- o$cov; tot$mode[j, ] <- o$mode
  }
  if (!is.finite(tot$ll)) stop("the log-likelihood is not finite")
  tot
}

# Phi from the Cholesky parameters (row-wise vech of L) and the Jacobian d vech(Phi) / d l
.chan_phi_l <- function(l, q) {
  pr <- .vech_pairs(q); np <- nrow(pr); L <- matrix(0, q, q); L[pr] <- l
  phi <- vapply(seq_len(np), function(a) sum(L[pr[a, 1], ] * L[pr[a, 2], ]), 1)
  jac <- matrix(0, np, np)
  for (a in seq_len(np)) for (b in seq_len(np)) {
    r <- pr[a, 1]; s <- pr[a, 2]; t_ <- pr[b, 1]; u <- pr[b, 2]
    jac[a, b] <- (if (r == t_) L[s, u] else 0) + (if (s == t_) L[r, u] else 0)
  }
  list(phi = phi, jac = jac)
}

# the minimum eigenvalue shift and Newton direction, as the compiled version
.chan_dir <- function(A, g) {
  me <- min(eigen(A, symmetric = TRUE, only.values = TRUE)$values); sc <- max(1e-8, abs(diag(A)))
  if (!(me > 1e-10 * sc)) diag(A) <- diag(A) + (-me + 1e-6 * sc)
  solve(A, g)
}

# numerical derivatives of the log-likelihood in theta (fixed, vech L) at the free parameters
# (chan.rs's num_grad() and num_hess())
.chan_num_step <- function(x) 1e-4 * pmax(abs(x), 1)
.chan_num_grad_r <- function(D, th, free, gh, start) {
  t0 <- .chan_total_r(D, th, gh, start, 0); nt <- length(th); g <- numeric(nt); sc <- matrix(0, length(D$w2), nt)
  for (k in which(free)) {
    h <- .chan_num_step(th[k]); a <- th; a[k] <- th[k] + h; ta <- .chan_total_r(D, a, gh, t0$mode, 0)
    a[k] <- th[k] - h; tb <- .chan_total_r(D, a, gh, t0$mode, 0)
    g[k] <- (ta$ll - tb$ll) / (2 * h); sc[, k] <- (ta$lls - tb$lls) / (2 * h)
  }
  list(t = t0, grad = g, scores = sc)
}
.chan_num_hess_r <- function(D, th, free, gh, start, ll0) {
  nt <- length(th); f <- function(a) .chan_total_r(D, a, gh, start, 0)$ll; idx <- which(free)
  H <- matrix(0, nt, nt); fp <- fm <- numeric(nt)
  for (k in idx) {
    hk <- 10 * .chan_num_step(th[k]); a <- th; a[k] <- th[k] + hk; fp[k] <- f(a); a[k] <- th[k] - hk; fm[k] <- f(a)
    H[k, k] <- (fp[k] - 2 * ll0 + fm[k]) / hk^2
  }
  for (x in seq_along(idx)) for (l in idx[-seq_len(x)]) {
    k <- idx[x]; hk <- 10 * .chan_num_step(th[k]); hl <- 10 * .chan_num_step(th[l])
    a <- th; a[k] <- th[k] + hk; a[l] <- th[l] + hl; pp <- f(a); a[k] <- th[k] - hk; a[l] <- th[l] - hl; mm <- f(a)
    H[k, l] <- H[l, k] <- (pp + mm - fp[k] - fm[k] - fp[l] - fm[l] + 2 * ll0) / (2 * hk * hl)
  }
  H
}

# exact = FALSE: SuperMix's estimates, where the score with the adaptation held fixed is zero;
# TRUE (since Dec 28, 2026) the approximation's maximum, the search finished by quasi-Newton
# steps on its exact gradient (chan3's with no level-3 effects, each unit its own school), or,
# with weights other than 1, Newton steps on its numerical gradient (chan.rs's fit_x())
.chan_fit_r <- function(D, fixed0, phi0, gh, diag_only, maxit = 200, tol = 1e-8, exact = TRUE) {
  q <- D$q; nf <- D$nf; pr <- .vech_pairs(q); np <- nrow(pr); nt <- nf + np; J <- length(D$w2)
  # one point (Laplace): the Newton steps on a three-point rule, then the exact finish (with
  # weights: the gradient numerically, the Newton matrix from the three-point rule)
  lap <- length(gh$x) == 1; hgh <- if (lap) .gh(if (q <= 4) 3 else 2) else gh
  unweighted <- all(D$w1 == 1) && all(D$w2 == 1)
  polish <- unweighted && (lap || exact); lap_num <- lap && !unweighted
  agh <- if (lap && unweighted) hgh else gh
  if (polish) maxit <- min(maxit, 25)
  L0 <- t(chol(phi0)); par <- c(fixed0, ifelse(diag_only & pr[, 1] != pr[, 2], 0, L0[pr]))
  free <- c(rep(TRUE, nf), !diag_only | pr[, 1] == pr[, 2])
  start <- matrix(0, J, q)
  # value, gradient and Hessian in (fixed, L)
  evalx <- function(p, start, need, fin) {
    if (need == 0) return(list(t = .chan_total_r(D, p, if (fin) gh else agh, start, 0)))
    t <- .chan_total_r(D, p, hgh, start, need)
    if (lap && fin) {
      ng <- .chan_num_grad_r(D, p, free, gh, start)
      for (k in c("ll", "lls", "mode", "mean", "cov")) t[[k]] <- ng$t[[k]]
      t$grad <- ng$grad; t$scores <- ng$scores
    }
    list(t = t, g = t$grad, H = t$hess)
  }
  eval <- function(p, start, need) evalx(p, start, need, lap_num)
  cur <- eval(par, start, 2); start <- cur$t$mode; it <- 0; converged <- FALSE
  while (it < maxit) {
    it <- it + 1; idx <- which(free)
    dir <- .chan_dir(-cur$H[idx, idx, drop = FALSE], cur$g[idx]); t <- 1; accepted <- FALSE; mg0 <- max(abs(cur$g[idx]))
    for (h in 1:40) {
      pn <- par; pn[idx] <- pn[idx] + t * dir
      nv <- tryCatch(eval(pn, start, 0)$t$ll, error = function(e) NA)
      if (is.finite(nv) && nv >= cur$t$ll - 1e-10 * (1 + abs(cur$t$ll))) { par <- pn; accepted <- TRUE; break }
      t <- t / 2
    }
    # near the solution the Newton step goes all the way (chan.rs's fit(): with one point, the
    # score from the posteriors is not quite the Laplace approximation's own gradient)
    if (!lap_num && (!accepted || t < 1) && mg0 < 1e-2) {
      pn <- par; pn[idx] <- pn[idx] + dir
      nv <- tryCatch(eval(pn, start, 0)$t$ll, error = function(e) NA)
      if (is.finite(nv)) { par <- pn; t <- 1; accepted <- TRUE }
    }
    step <- max(abs(dir * t)); old <- cur$t$ll
    cur <- eval(par, start, 2); start <- cur$t$mode
    mg <- max(abs(cur$g[idx]))
    if (lap_num) {
      if (!accepted || (step < 1e-6 && abs(cur$t$ll - old) < 1e-9 * (1 + abs(cur$t$ll))) || mg < 1e-6) { converged <- mg < 1e-3 || (step < 1e-6 && accepted); break }
    } else if (!accepted || (step < tol && abs(cur$t$ll - old) < tol) || mg < tol * 1e-2) { converged <- mg < 1e-3 || (step < tol && accepted); break }
  }
  idx <- which(free); mg_end <- NULL
  if (polish || (exact && !lap)) {
    done <- FALSE
    if (polish) {
      D3 <- list(fam = D$fam, link = D$link, nch = D$nch, nf = nf, y = D$y, nt = D$nt, kind = D$kind, c0 = D$c0, jf = D$jf, q2 = q, q3 = 0L,
                 z2 = D$jv, z3 = matrix(0, nrow(D$jv), 0), kid_ptr = D$ptr, sch_ptr = 0:J)
      G2 <- .chan3_grid(gh, q); attr(G2, "gh") <- gh; g1 <- .gh(1); G3 <- .chan3_grid(g1, 0); attr(G3, "gh") <- g1
      B0 <- -cur$H[idx, idx, drop = FALSE]
      if (inherits(try(chol(B0), silent = TRUE), "try-error")) B0 <- NULL
      f3 <- tryCatch(.chan3_fit_r(D3, par, free, G2, G3, 100, B0), error = function(e) NULL)
      if (!is.null(f3) && is.finite(f3$ll) && all(is.finite(f3$par))) {
        par <- f3$par; it <- it + f3$iterations; converged <- f3$converged; mg_end <- f3$max_grad; done <- TRUE
      }
    }
    cur <- evalx(par, start, 2, TRUE); start <- cur$t$mode
    if (!done) for (k in 1:50) {
      # Newton steps on central differences of the likelihood, minus the Louis Hessian as the
      # Newton matrix
      ng <- .chan_num_grad_r(D, par, free, gh, start); mg <- max(abs(ng$grad[idx])); mg_end <- mg
      if (mg < 1e-6) { converged <- TRUE; break }
      dir <- .chan_dir(-cur$H[idx, idx, drop = FALSE], ng$grad[idx]); t <- 1; accepted <- FALSE
      for (h in 1:40) {
        pn <- par; pn[idx] <- pn[idx] + t * dir
        nv <- tryCatch(.chan_total_r(D, pn, gh, start, 0)$ll, error = function(e) NA)
        if (is.finite(nv) && nv > ng$t$ll) { par <- pn; accepted <- TRUE; break }
        t <- t / 2
      }
      if (!accepted) { converged <- mg < 1e-3; break }
      it <- it + 1; cur <- evalx(par, start, 2, TRUE); start <- cur$t$mode
    }
  }
  # the sampling variances in (fixed, L), then by the delta method in (fixed, vech Phi); the
  # sandwich for the fixed parameters in (fixed, L)
  hfin <- if (lap) .chan_num_hess_r(D, par, free, gh, cur$t$mode, cur$t$ll) else cur$t$hess
  A <- -hfin[idx, idx, drop = FALSE]
  VL <- tryCatch({ V <- matrix(0, nt, nt); V[idx, idx] <- solve(A); V }, error = function(e) NULL)
  pl <- .chan_phi_l(par[nf + seq_len(np)], q); Tm <- diag(nt); Tm[nf + seq_len(np), nf + seq_len(np)] <- pl$jac
  vc <- if (!is.null(VL)) Tm %*% VL %*% t(Tm)
  rob <- if (!is.null(VL)) (VL %*% crossprod(cur$t$scores) %*% VL)[seq_len(nf), seq_len(nf), drop = FALSE]
  Phi <- .chan_unvech(pl$phi, q); mxd <- max(0, diag(Phi))
  boundary <- q > 0 && (mxd == 0 || min(eigen(Phi, symmetric = TRUE, only.values = TRUE)$values) < 1e-6 * mxd)
  sc <- cur$t$scores
  if (np) sc[, nf + seq_len(np)] <- if (boundary) 0 else t(tryCatch(solve(t(pl$jac), t(sc[, nf + seq_len(np), drop = FALSE])), error = function(e) matrix(0, np, J)))
  Lm <- matrix(0, q, q); Lm[pr] <- par[nf + seq_len(np)]
  cv <- cur$t$cov; for (j in seq_len(J)) cv[j, , ] <- Lm %*% cur$t$cov[j, , ] %*% t(Lm)
  list(fixed = par[seq_len(nf)], phi = Phi, ll = cur$t$ll, vcov = vc, scores = sc, robust = rob, boundary = boundary,
       mean = cur$t$mean %*% t(Lm), cov = cv, mode = cur$t$mode %*% t(Lm), iterations = it, converged = converged,
       max_grad = if (is.null(mg_end)) max(abs(cur$t$grad[idx])) else mg_end)
}

# Newton on the model without random effects (starting values)
.chan_fixed_start_r <- function(D, b0, maxit = 100) {
  nf <- D$nf; n <- length(D$y); nch <- D$nch; unit <- rep(seq_along(D$w2), diff(D$ptr)); w <- D$w1 * D$w2[unit]
  f <- function(b) {
    CH <- matrix(D$c0 + drop(D$jf %*% b), n, nch, byrow = TRUE)
    o <- .chan_obs(D$fam, D$link, D$y, D$nt, D$kind, CH)
    # (a trial point where the likelihood isn't finite is rejected by the line search, as in
    # the Rust twin; until Dec 8, 2026 its NaN derivatives stopped the R twin)
    l <- sum(w * o$l)
    if (!is.finite(l)) return(list(l = l))
    G <- o$d * w; g <- drop(crossprod(D$jf, as.vector(t(G))))
    H <- matrix(0, nf, nf)
    for (k in seq_len(nch)) for (k2 in seq_len(nch)) {
      wk <- w * o$dd[, k, k2]; if (isTRUE(all(wk == 0))) next
      H <- H + crossprod(D$jf[seq(k, by = nch, length.out = n), , drop = FALSE] * wk, D$jf[seq(k2, by = nch, length.out = n), , drop = FALSE])
    }
    list(l = l, g = g, H = H)
  }
  cur <- f(b0); b <- b0
  for (it in seq_len(maxit)) {
    dir <- tryCatch(.chan_dir(-cur$H, cur$g), error = function(e) NULL); if (is.null(dir)) break
    t <- 1; ok <- FALSE
    for (h in 1:40) { bn <- b + t * dir; nv <- f(bn)
      if (is.finite(nv$l) && nv$l >= cur$l - 1e-12 * (1 + abs(cur$l))) { b <- bn; cur <- nv; ok <- TRUE; break }
      t <- t / 2 }
    if (!ok || max(abs(dir * t)) < 1e-10) break
  }
  b
}

# the fit, compiled or in R
.chan_fit <- function(D, fixed0, phi0, gh, diag_only, maxit = 200, tol = 1e-8, exact = TRUE) {
  if (.use_rust()) {
    r <- .Call("wrap__rs_chan_fit", .chan_fam_code(D$fam), .chan_link_code(D$link), as.integer(D$nch), as.integer(D$nf), as.integer(D$q),
               as.double(D$y), as.double(D$nt), as.integer(D$kind), as.double(D$w1), as.double(D$c0), as.double(t(D$jf)), as.double(t(D$jv)),
               as.integer(D$ptr), as.double(D$w2), as.double(fixed0), as.double(phi0), as.double(gh$x), as.double(gh$w),
               isTRUE(diag_only), as.integer(maxit), as.double(tol), isTRUE(exact), PACKAGE = "hlmsteps")
    if (!is.null(r$error)) stop(r$error, call. = FALSE)
    q <- D$q; J <- length(D$w2); nt <- D$nf + q * (q + 1) / 2
    return(list(fixed = r$fixed, phi = matrix(r$phi, q, q), ll = r$ll, vcov = if (length(r$vcov)) matrix(r$vcov, nt, nt),
                scores = matrix(r$scores, J, nt, byrow = TRUE), robust = if (length(r$robust)) matrix(r$robust, D$nf, D$nf),
                boundary = r$boundary, mean = matrix(r$mean, J, q, byrow = TRUE),
                cov = aperm(array(r$cov, c(q, q, J)), c(3, 1, 2)), mode = matrix(r$mode, J, q, byrow = TRUE),
                iterations = r$iterations, converged = r$converged, max_grad = r$max_grad))
  }
  .chan_fit_r(D, fixed0, phi0, gh, diag_only, maxit, tol, exact)
}
.chan_fixed_start <- function(D, b0) {
  if (.use_rust()) return(.Call("wrap__rs_chan_fixed_start", .chan_fam_code(D$fam), .chan_link_code(D$link), as.integer(D$nch), as.integer(D$nf),
                                as.double(D$y), as.double(D$nt), as.integer(D$kind), as.double(D$w1), as.double(D$c0), as.double(t(D$jf)),
                                as.integer(D$ptr), as.double(D$w2), as.double(b0), PACKAGE = "hlmsteps"))
  .chan_fixed_start_r(D, b0)
}

# ---------------------------------------------------------------- ordinal and multinomial outcomes

# the long design of .run_pql_cat(): each case's C = M - 1 rows (row (i - 1) C + m + 1 for
# category m), with the fixed-effect labels, the effects' information and HLM's d.f.
.chan_cat_design <- function(spec) {
  b <- .build(spec); fam <- spec$settings$family; M <- spec$settings$categories; C <- M - 1
  lev <- sort(unique(b$y)); if (length(lev) != M) stop(sprintf("the outcome has %d categories, not %d", length(lev), M))
  y <- match(b$y, lev) - 1
  n <- length(y); J <- max(b$g2); p <- ncol(b$X); q <- ncol(b$Z2)
  if (!is.null(b$g3)) stop("adaptive quadrature for ordinal and multinomial outcomes is for two-level models, as yet")
  if (q == 0) stop("the model has no random effects")
  rows <- function(m) seq(m + 1, by = C, length.out = n)
  specs <- NULL; bs <- NULL
  if (fam == "multinomial") {
    specs <- lapply(0:(C - 1), function(m) .cat_spec(spec, m)); bs <- lapply(specs, .build)
    pm <- vapply(bs, function(z) ncol(z$X), 1); qm <- vapply(bs, function(z) ncol(z$Z2), 1)
    X <- matrix(0, n * C, sum(pm)); Z <- matrix(0, n * C, sum(qm))
    for (m in 0:(C - 1)) {
      X[rows(m), sum(pm[seq_len(m)]) + seq_len(pm[m + 1])] <- bs[[m + 1]]$X
      if (qm[m + 1]) Z[rows(m), sum(qm[seq_len(m)]) + seq_len(qm[m + 1])] <- bs[[m + 1]]$Z2
    }
    xlab <- unlist(lapply(0:(C - 1), function(m) paste0(colnames(bs[[m + 1]]$X), "(", m, ")")))
    zlab <- unlist(lapply(0:(C - 1), function(m) if (qm[m + 1]) paste0(colnames(bs[[m + 1]]$Z2), "(", m, ")") else character(0)))
  } else {
    if (!"INTRCPT" %in% b$st$l1) stop("ordinal models need the level-1 intercept")
    X <- matrix(0, n * C, p + C - 1); Z <- matrix(0, n * C, q)
    for (m in 0:(C - 1)) { X[rows(m), seq_len(p)] <- b$X; Z[rows(m), ] <- b$Z2; if (m > 0) X[rows(m), p + m] <- 1 }
    xlab <- c(colnames(b$X), if (C > 1) paste0("THOLD", 2:C) else character(0)); zlab <- colnames(b$Z2)
  }
  colnames(X) <- xlab; colnames(Z) <- zlab
  # which level-1 coefficient each fixed effect belongs to, its category, and HLM's d.f. (as PQL)
  stc <- function(sm, m) data.frame(l1 = sm$l1, l2 = sm$l2, l3 = NA, category = m, label = sm$label, stringsAsFactors = FALSE)
  info <- if (fam == "multinomial") do.call(rbind, lapply(0:(C - 1), function(m) stc(bs[[m + 1]]$st, m)))
          else rbind(stc(b$st, NA), if (C > 1) data.frame(l1 = NA, l2 = NA, l3 = NA, category = NA, label = NA)[rep(1, C - 1), ])
  rownames(info) <- NULL; info$l3 <- NULL
  eqof <- function(k, cat) if (is.na(cat)) spec$l2[[k]] else specs[[cat + 1]]$l2[[k]]
  G <- .greek()
  info$effect <- ifelse(is.na(info$l1), paste0("THOLD", seq_len(nrow(info)) - p + 1, ", ", G$d, seq_len(nrow(info)) - p),
                        paste0(vapply(ifelse(is.na(info$l1), "INTRCPT", info$l1), .lvl1name, "", FALSE), " / ",
                               vapply(ifelse(is.na(info$l2), "INTRCPT", info$l2), .lvl2name, ""),
                               ", ", G$g, info$label, ifelse(is.na(info$category), "", paste0("(", info$category, ")"))))
  random_l1 <- vapply(seq_len(nrow(info)), function(r) !is.na(info$l1[r]) && eqof(info$l1[r], info$category[r])$random, TRUE)
  npred <- vapply(seq_len(nrow(info)), function(r) if (is.na(info$l1[r])) 0L else length(eqof(info$l1[r], info$category[r])$preds), 1L)
  df <- ifelse(random_l1, J - npred - 1, n - J * ncol(Z) - sum(!random_l1)); names(df) <- xlab
  # channels: an ordinal case's upper and lower cumulative arguments (rows c and c - 1 for
  # category c), a multinomial case's logits (rows 0 to C - 1; the last category, the reference, is 0)
  o <- order(b$g2); g2 <- b$g2[o]
  nch <- if (fam == "ordinal") 2 else C
  jf <- matrix(0, n * nch, ncol(X)); jv <- matrix(0, n * nch, ncol(Z)); kind <- integer(n); yy <- numeric(n)
  for (k in seq_len(n)) {
    i <- o[k]; c_ <- y[i]; r0 <- (k - 1) * nch
    if (fam == "ordinal") {
      kind[k] <- if (c_ == 0) 0L else if (c_ == M - 1) 2L else 1L
      if (c_ <= C - 1) { jf[r0 + 1, ] <- X[(i - 1) * C + c_ + 1, ]; jv[r0 + 1, ] <- Z[(i - 1) * C + c_ + 1, ] }
      if (c_ >= 1) { jf[r0 + 2, ] <- X[(i - 1) * C + c_, ]; jv[r0 + 2, ] <- Z[(i - 1) * C + c_, ] }
      yy[k] <- c_
    } else {
      jf[r0 + seq_len(C), ] <- X[(i - 1) * C + seq_len(C), ]; jv[r0 + seq_len(C), ] <- Z[(i - 1) * C + seq_len(C), ]
      yy[k] <- if (c_ == M - 1) 0 else c_ + 1
    }
  }
  D <- list(fam = if (fam == "ordinal") "ordinal" else "nominal", link = "logit", nch = nch, nf = ncol(X), q = ncol(Z),
            y = yy, nt = rep(1, n), kind = kind, w1 = rep(1, n), c0 = rep(0, n * nch), jf = jf, jv = jv,
            ptr = c(0L, cumsum(tabulate(g2, J))), w2 = rep(1, J))
  list(D = D, b = b, fam = fam, M = M, C = C, lev = lev, n = n, J = J, p = p, xlab = xlab, zlab = zlab, info = info, df = df,
       start = if (fam == "ordinal") c(rep(0, p), seq_len(C - 1)) else rep(0, ncol(X)))
}

# the number of quadrature points: 15, 12, 7 or 3 per random effect, 1 for Laplace. (HLM's
# defaults, 15, 9, 5 and 3, until Dec 28, 2026: on EG, years within children, 9 points with two
# random effects put the deviance 0.2 (ordinal) to 0.7 (Bernoulli) too high, 12 within 0.05 of
# 16; 5 with three effects 1.4 too high (multinomial), 7 within 0.01 of 9.)
.agq2_default_points <- function(q) c(15, 12, 7, 3)[min(q, 4)]
.chan_points <- function(spec, q) if (identical(spec$settings$method, "Laplace")) 1L else .or(spec$settings$agq_points, .agq2_default_points(q))

# A number of quadrature points asked for that makes more than a million nodes for each unit
# (q random effects; nested three-level quadrature: those at levels 2 and 3 together) is refused
# (Dec 23, 2026: 99 points for a three-level model with two random effects at each level ran
# for hours). The app's engine refuses the same (native agq_nodes_check()).
.agq_nodes_check <- function(spec, q) {
  p <- spec$settings$agq_points
  if (!is.null(p) && p > 1 && q * log(p) > log(1e6))
    stop(sprintf("%d quadrature points per random effect are too many for %d random effects (more than a million nodes for each unit); use fewer points", as.integer(p), as.integer(q)), call. = FALSE)
}

# the note for a dispersion estimated at its boundary
.alpha_note <- function() paste0("    The dispersion went to its boundary (0): the counts show no over-dispersion beyond the\n",
                                 "    Poisson model's, so the Poisson model fits as well. alpha's standard error is not\n",
                                 "    meaningful at that boundary.\n")

# the note for a covariance matrix estimated on its boundary (chan.rs's Fit::boundary)
.boundary_note <- function() paste0("\nThe level-2 covariance matrix is singular at the estimates (a correlation of \u00b11 or a\n",
                                    "variance of 0), so the standard errors of its elements are not given.\n")

# robust (sandwich) covariance of the fixed parameters: V (sum of the units' score products) V
.chan_robust <- function(f, nf) f$robust[seq_len(nf), seq_len(nf), drop = FALSE]

.run_chan_cat <- function(spec) {
  de <- .chan_cat_design(spec); D <- de$D
  diag_only <- identical(spec$settings$tau, "diagonal")
  b0 <- .chan_fixed_start(D, de$start)
  .agq_nodes_check(spec, D$q); pts <- .chan_points(spec, D$q); gh <- .gh(pts)
  f <- .chan_fit(D, b0, diag(0.5, D$q), gh, diag_only, exact = !isTRUE(spec$settings$agq_supermix))
  nf <- D$nf; q <- D$q
  if (is.null(f$vcov)) stop("the information matrix is singular at the estimates; try fewer random effects")
  V <- f$vcov[seq_len(nf), seq_len(nf), drop = FALSE]; Vr <- .chan_robust(f, nf)
  g <- stats::setNames(f$fixed, de$xlab); dimnames(V) <- dimnames(Vr) <- list(de$xlab, de$xlab)
  Tm <- f$phi; dimnames(Tm) <- list(de$zlab, de$zlab)
  np <- q * (q + 1) / 2; Vt <- if (!isTRUE(f$boundary)) f$vcov[nf + seq_len(np), nf + seq_len(np), drop = FALSE]
  spec$settings$agq_points <- pts
  fit <- list(spec = spec, build = de$b, family = de$fam, categories = de$M, levels_y = de$lev,
              gamma = g, vcov = V, vcov_robust = Vr, df = de$df, tau2 = Tm, tau3 = matrix(0, 0, 0), info = de$info,
              n = de$n, J = de$J, K = NA, method = spec$settings$method, iterations = f$iterations, converged = isTRUE(f$converged),
              unit_ols = NULL, deviance = -2 * f$ll, npar = nf + (if (diag_only) q else np), tau_se = Vt, points = pts,
              eb = list(mean = f$mean, cov = f$cov, mode = f$mode), boundary = isTRUE(f$boundary),
              iter_info = .iter_em(f$iterations, "Newton-Raphson iterations"))
  class(fit) <- "hlm_cat_fit"
  fit
}

# ---------------------------------------------------------------- negative binomial and zero-inflated counts

#' The model for the excess zeros of a zero-inflated count
#'
#' For a zero-inflated Poisson or negative binomial outcome ([outcome_distribution()] with
#' `family = "zip"` or `"zinb"`), each zero comes either from the count model or, with
#' probability pi, from a process that gives only zeros (a non-user, a structural zero).
#' logit(pi) = delta_0 + delta_1 W_1 + ... is modelled here, with level-1 or level-2
#' predictors W (uncentered), and optionally a random intercept over level-2 units, correlated
#' with the count model's random effects (Lambert, 1992; Hall, 2000; Min & Agresti, 2005).
#' @param spec model so far.
#' @param predictors level-1 or level-2 variables in the model for logit(pi); none: a constant
#'   probability of a structural zero.
#' @param random TRUE for a random intercept over level-2 units in logit(pi).
#' @return the specification.
#' @references Hall, D. B. (2000). Zero-inflated Poisson and binomial regression with random
#'   effects: A case study. Biometrics, 56(4), 1030-1039.
#'
#'   Lambert, D. (1992). Zero-inflated Poisson regression, with an application to defects in
#'   manufacturing. Technometrics, 34(1), 1-14.
#'
#'   Min, Y., & Agresti, A. (2005). Random effect models for repeated measures of zero-inflated
#'   count data. Statistical Modelling, 5(1), 1-19.
#' @export
zero_inflation <- function(spec, predictors = character(0), random = FALSE) {
  if (!isTRUE(spec$settings$family %in% c("zip", "zinb"))) stop("zero_inflation() is for zero-inflated outcomes: outcome_distribution(family = \"zip\" or \"zinb\") first")
  predictors <- as.character(unlist(predictors))
  for (v in predictors) if (!v %in% c(spec$data$l1vars, spec$data$l2vars)) stop("'", v, "' is not in the data")
  spec$settings$zi <- list(predictors = predictors, random = isTRUE(random))
  spec
}

.run_chan_count <- function(spec) {
  st <- spec$settings; fam <- st$family
  b <- .build(spec); if (!is.null(b$g3)) stop("negative binomial and zero-inflated outcomes are available for two-level models, as yet")
  p <- ncol(b$X); q0 <- ncol(b$Z2); n <- length(b$y); J <- max(b$g2)
  zi <- fam %in% c("zip", "zinb"); zpred <- if (zi) st$zi$predictors else character(0); zr <- zi && isTRUE(st$zi$random)
  q <- q0 + zr
  if (q == 0) stop("the model has no random effects")
  off <- .offset(spec, b)
  W <- if (zi) cbind(rep(1, n), if (length(zpred)) as.matrix(b$d[, zpred, drop = FALSE])) else matrix(0, n, 0)
  if (zi) { colnames(W) <- c("INTRCPT", toupper(zpred)); if (anyNA(W)) stop("missing values in the predictors of the excess zeros") }
  pz <- ncol(W); na <- fam %in% c("negbin", "zinb")
  nf <- p + pz + na; nch <- 1 + zi + na
  o <- order(b$g2); g2 <- b$g2[o]
  jf <- matrix(0, n * nch, nf); jv <- matrix(0, n * nch, q); c0 <- numeric(n * nch)
  r <- (seq_len(n) - 1) * nch
  jf[r + 1, seq_len(p)] <- b$X[o, , drop = FALSE]; if (q0) jv[r + 1, seq_len(q0)] <- b$Z2[o, , drop = FALSE]; c0[r + 1] <- off[o]
  if (zi) { jf[r + 2, p + seq_len(pz)] <- W[o, , drop = FALSE]; if (zr) jv[r + 2, q] <- 1 }
  if (na) jf[r + nch, nf] <- 1
  D <- list(fam = fam, link = "logit", nch = nch, nf = nf, q = q, y = b$y[o], nt = rep(1, n), kind = integer(n), w1 = rep(1, n),
            c0 = c0, jf = jf, jv = jv, ptr = c(0L, cumsum(tabulate(g2, J))), w2 = rep(1, J))
  # starting values: a Poisson fit with no random effects, then the full model's fixed part
  Dp <- D; Dp$fam <- "poisson"; Dp$nch <- 1; Dp$nf <- p; Dp$jf <- jf[r + 1, seq_len(p), drop = FALSE]; Dp$c0 <- c0[r + 1]
  gp <- .chan_fixed_start(Dp, c(log(mean(b$y) + 0.1), rep(0, p - 1)))
  b0 <- .chan_fixed_start(D, c(gp, if (zi) c(-1, rep(0, pz - 1)), if (na) 0))
  .agq_nodes_check(spec, q); pts <- .chan_points(spec, q); gh <- .gh(pts)
  diag_only <- identical(st$tau, "diagonal")
  f <- .chan_fit(D, b0, diag(0.5, q), gh, diag_only, exact = !isTRUE(spec$settings$agq_supermix))
  if (is.null(f$vcov)) stop("the information matrix is singular at the estimates; try fewer random effects")
  lab <- colnames(b$X); zlab <- c(colnames(b$Z2), if (zr) "ZERO/INTRCPT")
  g <- stats::setNames(f$fixed[seq_len(p)], lab)
  V <- f$vcov[seq_len(p), seq_len(p), drop = FALSE]; Vr <- .chan_robust(f, nf)[seq_len(p), seq_len(p), drop = FALSE]
  dimnames(V) <- dimnames(Vr) <- list(lab, lab)
  Tm <- f$phi; dimnames(Tm) <- list(zlab, zlab)
  np <- q * (q + 1) / 2; pr <- .vech_pairs(q)
  Vt <- f$vcov[nf + seq_len(np), nf + seq_len(np), drop = FALSE]
  St <- matrix(0, q, q); St[pr] <- sqrt(pmax(0, diag(Vt))); St[pr[, 2:1, drop = FALSE]] <- St[pr]; dimnames(St) <- dimnames(Tm)
  if (isTRUE(f$boundary)) St[] <- NA
  # the count model's tau is the part over its own random effects; the zero model's random intercept is reported with it
  T2 <- Tm[seq_len(q0), seq_len(q0), drop = FALSE]
  spec$settings$agq_points <- pts
  fit <- list(spec = spec, build = b, gamma = g, vcov = V, vcov_robust = Vr, sigma2 = NA, tau2 = T2, tau3 = matrix(0, 0, 0),
              deviance = -2 * f$ll, n = n, J = J, K = NA, method = st$method, converged = isTRUE(f$converged), settings = spec$settings,
              family = fam, npar = nf + (if (diag_only) q else np), quad_points = pts,
              se_tau = list(sigma2 = NA, tau2 = if (!isTRUE(f$boundary)) St[seq_len(q0), seq_len(q0), drop = FALSE]),
              count = list(fixed_all = f$fixed, vcov_all = f$vcov, p = p, pz = pz, na = na, zlab = colnames(W), zr = zr,
                           tau_all = Tm, se_tau_all = St, robust_all = .chan_robust(f, nf), boundary = isTRUE(f$boundary)),
              eb = list(mean = f$mean, cov = f$cov, mode = f$mode),
              iter_info = .iter_em(f$iterations, "Newton-Raphson iterations"), unit_ols = NULL)
  fit$df <- .fixed_df(fit)
  # the population-average (marginalized) model
  if (!is.null(f$vcov) && is.null(st$weights)) {
    d <- .marg_design(spec, b, fam, q); d$Z <- b$Z2
    if (zi) { d$W <- W; d$iz <- p + seq_len(pz); d$zr <- zr }
    vp <- .vech_pairs(q)
    unpack <- function(a) { Tt <- matrix(0, q, q); Tt[vp] <- a[nf + seq_len(np)]; Tt[vp[, 2:1, drop = FALSE]] <- Tt[vp]; list(fixed = a[seq_len(nf)], T = Tt) }
    fit$population_average <- tryCatch(.marginalize(d, c(f$fixed, f$phi[vp]), f$vcov, unpack), error = function(e) NULL)
  }
  class(fit) <- c("hlm_count_fit", "hlm_fit")
  fit
}

# the dispersion and the model for the excess zeros, after the count model's fixed effects
.count_parts <- function(fit) {
  k <- fit$count; G <- .greek()
  se <- sqrt(pmax(0, diag(k$vcov_all)))
  ser <- sqrt(pmax(0, diag(k$robust_all)))
  zero <- if (k$pz) {
    i <- k$p + seq_len(k$pz); z <- k$fixed_all[i] / se[i]
    data.frame(effect = paste0(vapply(k$zlab, .lvl2name, ""), ", ", G$d, seq_len(k$pz) - 1), coefficient = k$fixed_all[i], se = se[i], se_robust = ser[i],
               z = z, p = 2 * stats::pnorm(-abs(z)), odds_ratio = exp(k$fixed_all[i]), stringsAsFactors = FALSE)
  }
  alpha <- if (k$na) { i <- length(k$fixed_all); la <- k$fixed_all[i]
    list(log_alpha = la, se_log_alpha = se[i], alpha = exp(la), se_alpha = exp(la) * se[i]) }
  list(zero = zero, alpha = alpha)
}

.count_print <- function(fit) {
  pa <- .count_parts(fit); k <- fit$count
  if (!is.null(pa$alpha)) {
    a <- pa$alpha
    cat(sprintf("\nDispersion (negative binomial: variance mu + alpha mu^2)\n    alpha = %.6f   SE %.6f   (log alpha = %.6f, SE %.6f)\n", a$alpha, a$se_alpha, a$log_alpha, a$se_log_alpha))
    if (a$log_alpha < -10) cat(.alpha_note())
  }
  if (!is.null(pa$zero)) {
    z <- pa$zero
    cat("\nModel for the excess zeros: logit(pi) =", paste0(.greek()$d, seq_len(nrow(z)) - 1, c("", if (nrow(z) > 1) paste0("*", k$zlab[-1])), collapse = " + "),
        if (isTRUE(k$zr)) "+ a random intercept over level-2 units" else "", "\n")
    cat(sprintf("%-28s %12s %12s %9s %8s %10s\n", "Effect", "Coefficient", "Standard", "z-ratio", "p-value", "Odds ratio"))
    cat(sprintf("%-28s %12s %12s\n", "", "", "error"))
    # (padded by characters: sprintf pads by bytes)
    for (i in seq_len(nrow(z))) cat(sprintf("%s %12s %12s %9.3f %8s %10.6f\n", paste0(z$effect[i], strrep(" ", max(0, 28 - nchar(z$effect[i])))), .fmt(z$coefficient[i]), .fmt(z$se[i]), z$z[i], .fmt_p(z$p[i]), z$odds_ratio[i]))
    pi0 <- stats::plogis(z$coefficient[1])
    cat(sprintf("    (pi = %.4f at the predictors' zero%s)\n", pi0, if (isTRUE(k$zr)) " and the random intercept's mean" else ""))
    if (nrow(z) == 1 && !isTRUE(k$zr) && z$coefficient[1] < -10)
      cat("    The probability of an excess zero went to its boundary (0): the data show no zeros beyond\n",
          "   the count model's, so the model without zero inflation fits as well. Convergence messages\n",
          "   and the zero model's standard error are not meaningful at that boundary.\n", sep = "")
    if (isTRUE(k$zr)) {
      Ta <- k$tau_all; qa <- nrow(Ta)
      cat(sprintf("    random intercept of the zero model: variance %.5f%s", Ta[qa, qa], if (is.na(k$se_tau_all[qa, qa])) "" else sprintf(" (SE %.5f)", k$se_tau_all[qa, qa])))
      if (qa > 1) cat(sprintf("; correlation with the count model's INTRCPT1 %.3f", Ta[1, qa] / sqrt(Ta[1, 1] * Ta[qa, qa])))
      cat("\n")
    }
  }
  if (isTRUE(k$boundary)) cat(.boundary_note())
  cat(sprintf("\n(%s, %d quadrature point%s per random effect)\n", if (fit$quad_points == 1) "Laplace approximation at each unit's posterior mode" else "adaptive Gauss-Hermite quadrature at each unit's posterior mode",
              as.integer(fit$quad_points), if (fit$quad_points == 1) "" else "s"))
  if (isTRUE(fit$spec$settings$agq_supermix)) cat("(SuperMix's estimates: where the score with the quadrature held at the posteriors is 0)\n")
}

.count_results <- function(fit) {
  pa <- .count_parts(fit); k <- fit$count
  list(alpha = pa$alpha, zero = if (!is.null(pa$zero)) lapply(seq_len(nrow(pa$zero)), function(i) lapply(as.list(pa$zero[i, ]), unname)),
       zero_random = isTRUE(k$zr), tau_all = list(names = as.list(colnames(k$tau_all)), values = lapply(seq_len(nrow(k$tau_all)), function(i) as.list(unname(k$tau_all[i, ])))),
       se_tau = list(names = as.list(colnames(k$se_tau_all)), values = lapply(seq_len(nrow(k$se_tau_all)), function(i) as.list(unname(k$se_tau_all[i, ])))),
       boundary = isTRUE(k$boundary),
       points = fit$quad_points)
}

# the level-1 sampling model and links of a negative binomial or zero-inflated count (text)
.count_level1_text <- function(spec, Y, coefsym, unit2, sub1, greek = FALSE) {
  st <- spec$settings; fam <- st$family; ex <- st$exposure
  lam <- if (greek) "\u03bb" else "lambda"; eta <- if (greek) "\u03b7" else "eta"; pi_ <- if (greek) "\u03c0" else "pi"
  al <- if (greek) "\u03b1" else "alpha"; dl <- if (greek) "\u03b4" else "delta"
  mu <- paste0(if (!is.null(ex)) paste0(toupper(ex), "_", sub1, "*") else "", lam, "_", sub1)
  cnt <- if (fam == "zip") paste0("Poisson(", mu, ")") else paste0("NB(", mu, ", ", al, ")")
  out <- if (fam == "negbin") paste0("    ", Y, " | ", coefsym, "_", unit2, " ~ ", cnt, ", variance ", lam, " + ", al, " ", lam, "^2")
         else c(paste0("    ", Y, " | ", coefsym, "_", unit2, " = 0 with probability ", pi_, "_", sub1, " (an excess zero), otherwise ~ ", cnt),
                paste0("    logit[", pi_, "_", sub1, "] = ", paste(c(paste0(dl, "0"), if (length(st$zi$predictors))
                  paste0(dl, seq_along(st$zi$predictors), "*", toupper(st$zi$predictors), "_",
                    ifelse(st$zi$predictors %in% spec$data$l1vars, sub1, unit2))), collapse = " + "),
                  if (isTRUE(st$zi$random)) paste0(" + z_", unit2) else ""))
  c(out, paste0("    log[", lam, "_", sub1, "] = ", eta, "_", sub1))
}
# MathML for the same lines (the outcome y, the level-1 subscript s1, the coefficients' symbol and subscript)
.count_mml <- function(spec, y, s1, coefsym, u2) {
  st <- spec$settings; fam <- st$family; ex <- st$exposure
  mi <- function(x, sub) .mml_sub(paste0("<mi>", x, "</mi>"), sub)
  mt <- function(x, sub) .mml_sub(paste0("<mtext>", .mml_esc(x), "</mtext>"), sub)
  par <- function(x) paste0("<mrow><mo>(</mo>", x, "<mo>)</mo></mrow>")
  row <- function(l, r) paste0("<mtr><mtd columnalign=\"right\">", l, "</mtd><mtd columnalign=\"left\">", r, "</mtd></mtr>")
  lam <- mi("\u03bb", s1); eta <- mi("\u03b7", s1); pi_ <- mi("\u03c0", s1); al <- "<mi>\u03b1</mi>"
  mu <- paste0(if (!is.null(ex)) mt(toupper(ex), s1) else "", lam)
  cnt <- if (fam == "zip") paste0("<mi>Poisson</mi>", par(mu)) else paste0("<mi>NB</mi>", par(paste0(mu, "<mo>,</mo>", al)))
  lhs <- paste0(mt(y, s1), "<mo>|</mo>", mi(coefsym, u2))
  rows <- if (fam == "negbin")
    row(lhs, paste0("<mo>\u223c</mo>", cnt, "<mo>,</mo><mspace width=\"1em\"/><mtext>variance</mtext><mspace width=\"0.5em\"/>",
                    lam, "<mo>+</mo>", al, "<msup>", lam, "<mn>2</mn></msup>"))
  else {
    zp <- st$zi$predictors
    z <- paste(c(mi("\u03b4", "0"), if (length(zp)) paste0(mi("\u03b4", as.character(seq_along(zp))),
                 mt(toupper(zp), ifelse(zp %in% spec$data$l1vars, s1, u2)))), collapse = "<mo>+</mo>")
    if (isTRUE(st$zi$random)) z <- paste0(z, "<mo>+</mo>", mi("z", u2))
    c(row(lhs, paste0("<mo>=</mo><mn>0</mn><mtext>&#xa0;with probability&#xa0;</mtext>", pi_,
                      "<mtext>&#xa0;(an excess zero), otherwise&#xa0;</mtext><mo>\u223c</mo>", cnt)),
      row(paste0("<mi>logit</mi><mrow><mo>[</mo>", pi_, "<mo>]</mo></mrow>"), paste0("<mo>=</mo>", z)))
  }
  rows <- c(rows, row(paste0("<mi>log</mi><mrow><mo>[</mo>", lam, "<mo>]</mo></mrow>"), paste0("<mo>=</mo>", eta)))
  paste0("<math display=\"block\"><mtable>", paste(rows, collapse = ""), "</mtable></math>")
}
