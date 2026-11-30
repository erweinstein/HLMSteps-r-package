#' Fit HLM's imputation model
#'
#' Fits, by full maximum likelihood, the multivariate two-level model that HLM 8's
#' automatic imputation (`autoimpute:`) reports as its "imputation model": every
#' incomplete variable of the analysis model is an outcome, each with a random
#' intercept, and the complete level-1 and level-2 predictors enter every outcome's
#' equation as fixed effects ("level-1 and level-2 slopes duplicated across all
#' level-2 equations"). For outcome k of child i in unit j:
#'
#' Level 1: y_kij = pi_k0j + sum_a pi_ka x_aij + e_kij, (e_1ij, ..., e_Kij) ~ N(0, Sigma)
#'
#' Level 2: pi_k0j = gamma_k00 + sum_b gamma_k0b w_bj + u_k0j, (u_10j, ..., u_K0j) ~ N(0, Psi)
#'
#' Combined: y_kij = gamma_k00 + sum_b gamma_k0b w_bj + sum_a pi_ka x_aij + u_k0j + e_kij
#'
#' The fit uses all observed values (the missing ones are integrated out) and is
#' computed by EM. Checked against HLM2's imputation-model output: fixed effects,
#' their standard errors, Sigma, Psi and the log-likelihood agree to every printed
#' digit.
#' @param data an `hlm_data` object made with `missing = "keep"` (two levels).
#' @param vars the incomplete variables (level 1) to model jointly.
#' @param preds1 complete level-1 predictors.
#' @param preds2 complete level-2 predictors.
#' @param maxit,tol EM iterations and convergence tolerance (largest change in
#'   any parameter).
#' @return a list of class `hlm_impmodel`: `gamma` (a matrix, predictors by
#'   outcomes), `se`, `Sigma`, `Psi`, `loglik`, `iterations`.
#' @export
imputation_model <- function(data, vars, preds1 = character(0), preds2 = character(0), maxit = 20000, tol = 1e-10) {
  if (!identical(data$levels, 2)) stop("for two-level data")
  l1 <- data$l1; l2 <- data$l2; id <- data$id2
  g <- match(l1[[id]], l2[[id]]); if (anyNA(g)) stop("level-1 records without a level-2 unit")
  Y <- as.matrix(l1[, vars, drop = FALSE]); K <- ncol(Y); J <- nrow(l2); N <- nrow(Y)
  X <- cbind(INTRCPT = 1, as.matrix(l2[g, preds2, drop = FALSE]), as.matrix(l1[, preds1, drop = FALSE]))
  if (anyNA(X)) stop("the predictors must be complete")
  q <- ncol(X); O <- !is.na(Y)
  keep <- rowSums(O) > 0; Y <- Y[keep, , drop = FALSE]; X <- X[keep, , drop = FALSE]; O <- O[keep, , drop = FALSE]; g <- g[keep]; N <- nrow(Y)
  pat <- apply(O, 1, function(r) paste(as.integer(r), collapse = "")); up <- unique(pat)
  P <- lapply(up, function(s) { o <- strsplit(s, "")[[1]] == "1"; list(o = o, rows = which(pat == s)) })
  # starting values: OLS per outcome, half the residual variance at each level
  G <- sapply(seq_len(K), function(k) { r <- O[, k]; stats::lm.fit(X[r, , drop = FALSE], Y[r, k])$coefficients })
  G <- matrix(G, q, K); G[is.na(G)] <- 0
  v <- vapply(seq_len(K), function(k) stats::var(Y[, k] - X %*% G[, k], na.rm = TRUE), 0)
  S <- diag(v / 2, K); Ps <- diag(v / 2, K)
  Yz <- Y; Yz[!O] <- 0
  estep <- function(G, S, Ps) {
    Mu <- X %*% G; R0 <- Yz - Mu; R0[!O] <- 0
    Pi <- solve(Ps); A <- array(0, c(K, K, J)); h <- matrix(0, J, K)
    for (p in P) {
      o <- p$o; Si <- solve(S[o, o, drop = FALSE]); Ak <- matrix(0, K, K); Ak[o, o] <- Si
      nj <- tabulate(g[p$rows], J)
      A <- A + outer(Ak, nj)
      rs <- rowsum(R0[p$rows, o, drop = FALSE], g[p$rows]); jj <- as.integer(rownames(rs))
      h[jj, o] <- h[jj, o] + rs %*% Si
    }
    Cb <- array(0, c(K, K, J)); bh <- matrix(0, J, K); ld <- numeric(J)
    for (j in seq_len(J)) { Pr <- Pi + A[, , j]; C <- solve(Pr); Cb[, , j] <- C; bh[j, ] <- C %*% h[j, ]; ld[j] <- determinant(Pr)$modulus }
    list(Mu = Mu, R0 = R0, A = A, h = h, Cb = Cb, bh = bh, ld = ld)
  }
  for (it in seq_len(maxit)) {
    old <- c(G, S, Ps); e <- estep(G, S, Ps)
    Se <- matrix(0, K, K); Ey <- e$Mu
    for (p in P) {
      o <- p$o; rows <- p$rows; m <- !o
      Fm <- matrix(0, K, sum(o)); Fm[o, ] <- diag(sum(o)); Rm <- matrix(0, K, K)
      if (any(m)) { Bm <- S[m, o, drop = FALSE] %*% solve(S[o, o, drop = FALSE]); Fm[m, ] <- Bm; Rm[m, m] <- S[m, m] - Bm %*% S[o, m, drop = FALSE] }
      r <- Y[rows, o, drop = FALSE] - e$Mu[rows, o, drop = FALSE] - e$bh[g[rows], o, drop = FALSE]
      ee <- r %*% t(Fm)
      nj <- tabulate(g[rows], J)
      Cs <- apply(sweep(e$Cb, 3, nj, `*`), c(1, 2), sum)
      Eo <- diag(K)[o, , drop = FALSE]
      Se <- Se + crossprod(ee) + Fm %*% Eo %*% Cs %*% t(Eo) %*% t(Fm) + length(rows) * Rm
      Ey[rows, ] <- Ey[rows, ] + ee
    }
    G <- solve(crossprod(X), crossprod(X, Ey))
    S <- Se / N; Ps <- (crossprod(e$bh) + apply(e$Cb, c(1, 2), sum)) / J
    S <- (S + t(S)) / 2; Ps <- (Ps + t(Ps)) / 2
    if (max(abs(c(G, S, Ps) - old)) < tol) break
  }
  # log-likelihood (and information for the fixed effects) at given values
  loglik <- function(G, S, Ps, info = FALSE) {
    e <- estep(G, S, Ps); I <- matrix(0, q * K, q * K); quad <- 0; ldR <- 0
    for (p in P) {
      o <- p$o; rows <- p$rows; So <- S[o, o, drop = FALSE]; Si <- solve(So)
      ldR <- ldR + length(rows) * determinant(So)$modulus
      quad <- quad + sum((e$R0[rows, o, drop = FALSE] %*% Si) * e$R0[rows, o, drop = FALSE])
      if (info) { Ak <- matrix(0, K, K); Ak[o, o] <- Si
        for (j in unique(g[rows])) { xr <- X[rows[g[rows] == j], , drop = FALSE]; I <- I + kronecker(Ak, crossprod(xr)) } }
    }
    for (j in seq_len(J)) {
      if (info) { xs <- matrix(0, q * K, K)
        for (p in P) { rr <- p$rows[g[p$rows] == j]; if (!length(rr)) next
          Ak <- matrix(0, K, K); Ak[p$o, p$o] <- solve(S[p$o, p$o, drop = FALSE]); xs <- xs + kronecker(Ak, colSums(X[rr, , drop = FALSE])) }
        I <- I - xs %*% e$Cb[, , j] %*% t(xs) }
      quad <- quad - sum(e$h[j, ] * (e$Cb[, , j] %*% e$h[j, ]))
    }
    ll <- -0.5 * (sum(O) * log(2 * pi) + ldR + J * determinant(Ps)$modulus + sum(e$ld) + quad)
    if (info) list(ll = as.numeric(ll), I = I) else as.numeric(ll)
  }
  li <- loglik(G, S, Ps, info = TRUE); ll <- li$ll; I <- li$I
  dimnames(G) <- list(colnames(X), vars)
  VG <- solve(I); se <- matrix(sqrt(diag(VG)), q, K, dimnames = dimnames(G))
  dimnames(S) <- dimnames(Ps) <- list(vars, vars)
  structure(list(gamma = G, se = se, vcov_gamma = VG, Sigma = S, Psi = Ps, loglik = as.numeric(ll), iterations = it,
                 converged = it < maxit, n = N, J = J,
                 core = list(estep = estep, loglik = loglik, vars = vars, preds1 = preds1, preds2 = preds2)),
            class = "hlm_impmodel")
}

#' @export
print.hlm_impmodel <- function(x, ...) {
  cat("Imputation model (full ML, ", x$iterations, " EM iterations)\n\n", sep = "")
  for (k in colnames(x$gamma)) {
    cat("Outcome", k, "\n")
    for (a in rownames(x$gamma)) cat(sprintf("  %-12s %12.6f  (SE %9.6f)\n", a, x$gamma[a, k], x$se[a, k]))
  }
  cat("\nLevel-1 covariance (Sigma)\n"); print(round(x$Sigma, 5))
  cat("\nLevel-2 covariance (Psi)\n"); print(round(x$Psi, 5))
  cat("\nLog-likelihood =", format(x$loglik, digits = 10), "\n")
  invisible(x)
}

# covariance matrix <-> log variances and Fisher-z correlations (Shin & Raudenbush, 2013)
.cov_to_phi <- function(S) { R <- stats::cov2cor(S); c(log(diag(S)), atanh(R[lower.tri(R)])) }
.phi_to_cov <- function(phi, K) {
  v <- exp(phi[seq_len(K)]); R <- diag(K); R[lower.tri(R)] <- tanh(phi[-seq_len(K)]); R[upper.tri(R)] <- t(R)[upper.tri(R)]
  S <- diag(sqrt(v), K) %*% R %*% diag(sqrt(v), K)
  ev <- eigen(S, symmetric = TRUE); if (min(ev$values) <= 0) S <- ev$vectors %*% diag(pmax(ev$values, 1e-8 * max(ev$values)), K) %*% t(ev$vectors)
  S
}

#' Multiply impute from HLM's imputation model (ML plus parameter draws)
#'
#' Fits [imputation_model()] by ML and then, for each imputation, draws the
#' fixed effects from their large-sample normal distribution, and the log
#' variances and Fisher-z correlations of Sigma and Psi from theirs (inverse of
#' the numerical Hessian of the log-likelihood), as Shin & Raudenbush (2013)
#' describe; then each unit's random effects from their posterior given the
#' observed values, and the missing values given those. The level-2 predictors
#' must be complete.
#' @inheritParams imputation_model
#' @param m number of imputed data sets.
#' @param seed random seed.
#' @return a list of `m` completed `hlm_data` objects (attribute "model": the
#'   fitted imputation model).
#' @references Shin, Y., & Raudenbush, S. W. (2013). Efficient analysis of
#'   Q-level nested hierarchical general linear models given ignorable missing
#'   data. *The International Journal of Biostatistics, 9*(1), 109-133.
#' @export
impute_ml <- function(data, vars, preds1 = character(0), preds2 = character(0), m = 5, seed = 1) {
  im <- imputation_model(data, vars, preds1, preds2)
  K <- length(vars); G0 <- im$gamma; S0 <- im$Sigma; P0 <- im$Psi; q <- nrow(G0)
  nphi <- K + K * (K - 1) / 2; phi0 <- c(.cov_to_phi(S0), .cov_to_phi(P0))
  f <- function(ph) im$core$loglik(G0, .phi_to_cov(ph[seq_len(nphi)], K), .phi_to_cov(ph[nphi + seq_len(nphi)], K))
  H <- stats::optimHess(phi0, f)
  ev <- eigen(-(H + t(H)) / 2, symmetric = TRUE); Vphi <- ev$vectors %*% diag(1 / pmax(ev$values, 1e-8 * max(ev$values)), length(phi0)) %*% t(ev$vectors)
  rmv <- function(mu, V) { ev <- eigen(V, symmetric = TRUE); drop(mu + ev$vectors %*% (sqrt(pmax(ev$values, 0)) * stats::rnorm(length(mu)))) }
  l1 <- data$l1; l2 <- data$l2; id <- data$id2; g <- match(l1[[id]], l2[[id]]); J <- nrow(l2)
  Xf <- cbind(1, as.matrix(l2[g, preds2, drop = FALSE]), as.matrix(l1[, preds1, drop = FALSE]))
  Y <- as.matrix(l1[, vars, drop = FALSE]); M <- is.na(Y)
  pat <- apply(M, 1, function(r) paste(as.integer(r), collapse = ""))
  set.seed(seed); out <- vector("list", m)
  for (k in seq_len(m)) {
    Gk <- matrix(rmv(c(G0), im$vcov_gamma), q, K); ph <- rmv(phi0, Vphi)
    Sk <- .phi_to_cov(ph[seq_len(nphi)], K); Pk <- .phi_to_cov(ph[nphi + seq_len(nphi)], K)
    e <- im$core$estep(Gk, Sk, Pk)
    b <- t(vapply(seq_len(J), function(j) rmv(e$bh[j, ], e$Cb[, , j]), numeric(K)))
    if (K == 1) b <- matrix(b, ncol = 1)
    Mu <- Xf %*% Gk + b[g, , drop = FALSE]; Yk <- Y
    for (pp in unique(pat[rowSums(M) > 0])) {
      rows <- which(pat == pp); mm <- strsplit(pp, "")[[1]] == "1"; o <- !mm
      if (any(o)) { B <- Sk[mm, o, drop = FALSE] %*% solve(Sk[o, o, drop = FALSE]); C <- Sk[mm, mm, drop = FALSE] - B %*% Sk[o, mm, drop = FALSE]
        cm <- Mu[rows, mm, drop = FALSE] + (Y[rows, o, drop = FALSE] - Mu[rows, o, drop = FALSE]) %*% t(B) } else { C <- Sk; cm <- Mu[rows, , drop = FALSE] }
      R <- chol((C + t(C)) / 2 + diag(1e-12, sum(mm)))
      Yk[rows, mm] <- cm + matrix(stats::rnorm(length(rows) * sum(mm)), length(rows)) %*% R
    }
    d <- data; d$l1[, vars] <- Yk; d$missing <- "imputed"; out[[k]] <- d
  }
  attr(out, "info") <- colSums(M); attr(out, "model") <- im
  out
}
