# HLM2's EM-Laplace-2 (`laplace:y,n` / `emlaplace:y,n`), two-level Bernoulli and Poisson
# models. Worked out on Nov 19, 2026 from hlm2.exe's E-step (functions 0x140027630,
# 0x140026090, 0x140026d60) and checked against HLM 8.2 runs (HSB Bernoulli, 17
# iterations; HSB counts Poisson, 82 iterations): estimates, iteration count, deviance
# and standard errors to HLM's printed digits.
#
# E-step, for each unit j at the mode u^ of its log posterior, with S = H^-1 (H the
# negative Hessian there), d_ii' = z_i' S z_i' and k3_i, k4_i the third and fourth
# derivatives of case i's log-likelihood in its linear predictor:
#   c_j = 1 + sum_i k4_i d_ii^2 / 8 + sum_i sum_i' k3_i k3_i' (9 d_ii d_ii' d_i'i' + 6 d_ii'^3) / 72
#   (the fourth-order Laplace correction of the unit's integral),
#   b_j = S sum_i k3_i d_ii z_i / 2 (the numerator of E[u - u^]),
#   E[u] = u^ + b/c, E[uu'] = u^u^' + (u^ b' + b u^')/c + S/c,
#   E[mu_i] = mu_i + mu'_i z_i'b / c + mu''_i d_ii / (2 c).
# M-step: T = mean over units of E[uu']; one Fisher-scoring step for gamma, with
# y - E[mu] in place of y - mu. HLM stops when the largest relative change in gamma
# and T falls below stopmacro (1e-4 by default in the dialogs), starting from the PQL
# estimates. The deviance is the fourth-order Laplace likelihood at the estimates
# (Laplace plus log c_j; no sixth-order term), and the standard errors are the inverse
# of the outer product of the units' scores of that likelihood, as for Laplace-6.

.emlap_fam <- function(fam) {
  if (fam == "bernoulli")
    list(ll = function(y, e) y * e - log1p(exp(e)),
         d = function(e) { m <- stats::plogis(e); w <- m * (1 - m); list(m = m, w = w, d2 = w * (1 - 2 * m), k3 = -w * (1 - 2 * m), k4 = -w * (1 - 6 * w)) })
  else
    list(ll = function(y, e) y * e - exp(e) - lgamma(y + 1),
         d = function(e) { m <- exp(e); list(m = m, w = m, d2 = m, k3 = -m, k4 = -m) })
}

# solve(), tolerating the near-singular systems of a variance at its boundary (as the engine's LU)
.solve0 <- function(a, b) if (missing(b)) tryCatch(solve(a), error = function(e) solve(a, tol = 0)) else
  tryCatch(solve(a, b), error = function(e) solve(a, b, tol = 0))

# one E-step: per-unit pieces at gamma, T
.emlap_estep <- function(b, ef, g, Tm, off, idx, moments = TRUE) {
  X <- b$X; Z <- b$Z2; y <- b$y; q <- ncol(Z)
  # (a PQL start with a variance at its boundary, e.g. 1e-20 against 1: invert it anyway, as
  # the HLMSteps engine does; solve()'s default tolerance refused it, Dec 4, 2026)
  Ti <- tryCatch(solve(Tm), error = function(e) solve(Tm, tol = 0)); ldT <- determinant(Tm)$modulus[1]; eta0 <- drop(X %*% g) + off
  lapply(idx, function(i) {
    Zi <- Z[i, , drop = FALSE]; yi <- y[i]; e0 <- eta0[i]; u <- rep(0, q)
    f_of <- function(u) sum(ef$ll(yi, e0 + drop(Zi %*% u))) - 0.5 * sum(u * (Ti %*% u)); fc <- NULL
    for (it in 1:100) {
      D <- ef$d(e0 + drop(Zi %*% u)); gr <- crossprod(Zi, yi - D$m) - Ti %*% u
      H <- crossprod(Zi, Zi * D$w) + Ti; st <- drop(.solve0(H, gr)); tt <- 1
      if (it > .damp_from) {
        if (is.null(fc)) fc <- f_of(u)
        for (h in 1:40) { fn <- f_of(u + tt * st); if (is.finite(fn) && fn >= fc - 1e-12 * abs(fc)) break; tt <- tt / 2 }
        fc <- f_of(u + tt * st)
      }
      u <- u + tt * st
      if (max(abs(tt * st)) < 1e-12) break
    }
    D <- ef$d(e0 + drop(Zi %*% u)); H <- crossprod(Zi, Zi * D$w) + Ti; S <- .solve0(H)
    Dm <- Zi %*% S %*% t(Zi); dd <- diag(Dm)
    cc <- 1 + sum(D$k4 * dd^2) / 8 + sum(outer(D$k3, D$k3) * (9 * outer(dd, dd) * Dm + 6 * Dm^3)) / 72
    lj <- f_of(u) - 0.5 * ldT + 0.5 * determinant(S)$modulus[1] + log(cc)
    if (!moments) return(list(lj = lj))
    bv <- drop(S %*% crossprod(Zi, D$k3 * dd)) / 2
    list(i = i, lj = lj, w = D$w, Em = D$m + D$w * drop(Zi %*% bv) / cc + D$d2 * dd / (2 * cc),
         Euu = tcrossprod(u) + (tcrossprod(u, bv) + tcrossprod(bv, u)) / cc + S / cc)
  })
}

.run_emlaplace2 <- function(spec) {
  fam <- spec$settings$family
  if (!fam %in% c("bernoulli", "poisson")) stop("EM-Laplace-2 is implemented for Bernoulli and Poisson outcomes (as checked against HLM2)")
  if (spec$levels != 2) stop("EM-Laplace-2 is for two-level models (HLM2)")
  ctl <- utils::modifyList(list(stop = 1e-4, maxit = 100), as.list(spec$settings$em_control))
  sp0 <- spec; sp0$settings$method <- "PQL"; p0 <- .run_pql(sp0)   # HLM starts from the PQL estimates
  b <- .build(spec); diag_only <- spec$settings$tau == "diagonal"; ef <- .emlap_fam(fam)
  off <- .offset(spec, b); idx <- split(seq_along(b$y), b$g2); X <- b$X; q <- ncol(b$Z2); p <- ncol(X)
  g <- unname(p0$gamma); Tm <- unname(p0$tau2); conv <- FALSE
  # (a PQL tau singular to the last digit gets a ridge of 1e-12 of its largest variance for
  # the first E-step, as in the HLMSteps engine)
  if (det(Tm) <= 0) diag(Tm) <- diag(Tm) + 1e-12 * max(diag(Tm), 1e-300)
  vech <- function(Tm) if (diag_only) diag(Tm) else Tm[lower.tri(Tm, TRUE)]
  for (it in seq_len(ctl$maxit)) {
    E <- .emlap_estep(b, ef, g, Tm, off, idx)
    Em <- numeric(length(b$y)); w <- numeric(length(b$y))
    for (o in E) { Em[o$i] <- o$Em; w[o$i] <- o$w }
    old <- c(g, vech(Tm))
    g <- g + drop(solve(crossprod(X, X * w), crossprod(X, b$y - Em)))
    Tm <- Reduce(`+`, lapply(E, `[[`, "Euu")) / length(idx)
    if (diag_only) Tm <- diag(diag(Tm), q)
    rel <- max(abs(c(g, vech(Tm)) - old) / pmax(abs(old), 1e-300))
    if (rel < ctl$stop) { conv <- TRUE; break }
  }
  # deviance and the outer-product-of-scores standard errors, in (gamma, vech(T))
  unit_ll <- function(th) {
    gg <- th[seq_len(p)]; Tt <- matrix(0, q, q)
    if (diag_only) diag(Tt) <- th[-seq_len(p)] else { Tt[lower.tri(Tt, TRUE)] <- th[-seq_len(p)]; Tt[upper.tri(Tt)] <- t(Tt)[upper.tri(Tt)] }
    vapply(.emlap_estep(b, ef, gg, Tt, off, idx, moments = FALSE), `[[`, 1, "lj")
  }
  th <- c(g, vech(Tm)); lu <- unit_ll(th)
  h <- 1e-5 * pmax(1, abs(th))
  S <- vapply(seq_along(th), function(k) { e <- replace(numeric(length(th)), k, h[k]); (unit_ll(th + e) - unit_ll(th - e)) / (2 * h[k]) }, numeric(length(idx)))
  Vall <- solve(crossprod(matrix(S, ncol = length(th))))
  gn <- stats::setNames(g, colnames(X)); Tm <- matrix(Tm, q, q, dimnames = list(colnames(b$Z2), colnames(b$Z2)))
  V <- Vall[seq_len(p), seq_len(p), drop = FALSE]; dimnames(V) <- list(names(gn), names(gn))
  vt <- diag(Vall)[-seq_len(p)]; St <- matrix(0, q, q)
  if (diag_only) diag(St) <- sqrt(vt) else { St[lower.tri(St, TRUE)] <- sqrt(vt); St[upper.tri(St)] <- t(St)[upper.tri(St)] }
  fit <- list(spec = spec, build = b, gamma = gn, vcov = V, vcov_robust = NULL, sigma2 = NA, tau2 = Tm,
              tau3 = matrix(0, 0, 0), deviance = -2 * sum(lu), n = length(b$y), J = length(idx), K = NA,
              method = "EMLaplace2", converged = conv, settings = spec$settings, family = fam,
              npar = p + length(vech(Tm)), quad_points = 1, em_iterations = it, pql = p0)
  fit$iter_info <- .iter_em(it, "EM-Laplace iterations (from the PQL estimates)")
  fit$df <- .fixed_df(fit)
  fit$se_tau <- list(sigma2 = NA, tau2 = St)
  class(fit) <- "hlm_fit"
  fit
}
