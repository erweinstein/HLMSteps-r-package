# HLM2's multivariate two-level model (mhlm:y), checked against HLM 8.2 (Nov 30, 2026).
#
# With mhlm:y and one level1: block per outcome, HLM2 fits K outcomes measured on the same
# level-1 records jointly. For outcome k of record i in unit j:
#
#   Level 1: y_kij = pi_k0j + sum_a pi_kaj x_aij + e_kij,   (e_1ij, ..., e_Kij) ~ N(0, Sigma)
#   Level 2: pi_k0j = gamma_k00 + sum_b gamma_k0b w_bj + u_k0j
#            pi_kaj = gamma_ka0 (+ u_kaj where the block makes it random)
#            (u_10j, ..., u_K0j, and any random slopes) ~ N(0, T)
#   Combined: y_kij = gamma_k00 + sum_b gamma_k0b w_bj + sum_a gamma_ka0 x_aij + u_k0j (+ u_kaj x_aij) + e_kij
#
# by full ML on the records where every outcome is observed (HLM's run-time deletion).
# HLM's rules, found by running it:
#  - the first block's predictors are used for every outcome ("level-1 and level-2 slopes have
#    been duplicated across all level-2 equations"); each block's random effects are kept;
#  - level-2 centering is announced ("W has been centered around the grand mean") but not done;
#    level-1 centering is done;
#  - d.f. of a gamma: J - (number of gammas in its equation), with J the number of level-2 units
#    in the MDM file, before run-time deletion;
#  - SEs of Sigma and T: inverse expected information.
# hlmsteps centers level-2 predictors and uses the units analysed for the d.f.; compat = TRUE
# follows HLM.

#' Several outcomes at once (HLM2's multivariate model, `mhlm:y`)
#'
#' Fits the model to every outcome in `outcomes` jointly: the same level-1 and level-2
#' predictors for each outcome, correlated level-1 errors (Sigma) and correlated random
#' effects across outcomes (T), by full maximum likelihood on the level-1 records where
#' every outcome is observed. With [hlm_impute()] (or `autoimpute:` in an HLM command
#' file) the missing values are imputed first and the fits combined.
#' @param spec a two-level linear model from [hlm_model()] and [level1()]/[level2()];
#'   its outcome is the first outcome.
#' @param outcomes the outcomes (level-1 variables), the spec's outcome first.
#' @param random optional named list: for each outcome, the level-1 coefficients with a
#'   random effect (`"intercept"` and/or level-1 predictors). By default every outcome
#'   gets the spec's random effects.
#' @param compat `TRUE` to follow HLM2: level-2 predictors are not centered (HLM says
#'   they are), grand-mean centering uses HLM's stored means, and the d.f. use every
#'   level-2 unit in the data. `estimation(compat = TRUE)` (set for models read from HLM
#'   command files) does the same.
#' @return the spec, for [run_model()].
#' @export
multivariate <- function(spec, outcomes, random = NULL, compat = FALSE) {
  stopifnot(inherits(spec, "hlm_spec"))
  if (spec$levels != 2) stop("the multivariate model (HLM2's mhlm:y) is for two-level data")
  if (!identical(spec$settings$family, "normal")) stop("the multivariate model is for normal outcomes")
  outcomes <- unique(as.character(unlist(outcomes)))
  bad <- setdiff(outcomes, spec$data$l1vars)
  if (length(bad)) stop("not level-1 variables: ", paste(bad, collapse = ", "))
  if (!spec$outcome %in% outcomes) outcomes <- c(spec$outcome, outcomes)
  outcomes <- c(spec$outcome, setdiff(outcomes, spec$outcome))
  if (length(outcomes) < 2) stop("give two or more outcomes")
  rnd0 <- names(Filter(function(e) isTRUE(e$random), spec$l2))
  rn <- lapply(stats::setNames(outcomes, outcomes), function(o) {
    r <- if (!is.null(random) && !is.null(random[[o]])) as.character(unlist(random[[o]])) else NULL
    if (is.null(r)) return(rnd0)
    r <- ifelse(tolower(r) %in% c("intercept", "intrcpt", "intrcpt1"), "INTRCPT", toupper(r))
    bad <- setdiff(r, names(spec$l2)); if (length(bad)) stop("not a level-1 coefficient of the model: ", paste(bad, collapse = ", "))
    r
  })
  spec$settings$mhlm <- list(outcomes = outcomes, random = rn, compat = isTRUE(compat))
  spec
}

.mhlm_vech <- function(d) which(lower.tri(diag(d), TRUE), arr.ind = TRUE)

.run_mhlm <- function(spec, tol = 1e-12, maxit = 500) {
  mh <- spec$settings$mhlm; outs <- mh$outcomes; K <- length(outs)
  # settings the multivariate fit doesn't take (it had left them out without a word)
  st <- spec$settings
  bad <- c(if (!is.null(st$weights)) "sampling weights", if (length(st$constraints)) "constraints", if (isTRUE(st[["firc"]])) "FIRC",
           if (length(st$hetero)) "a model for the level-1 variance", if (!is.null(st$vknown)) "known level-1 variances",
           if (!is.null(st$spatial)) "spatial dependence")
  if (length(bad)) stop("the multivariate model (HLM2's mhlm:y) is fitted without ", paste(bad, collapse = ", "), " in hlmsteps")
  compat <- isTRUE(mh$compat) || isTRUE(spec$settings$compat)   # compat = TRUE in estimation() too, as for files read from HLM
  D <- spec$data; J_all <- nrow(D$l2)
  # records with every outcome observed (HLM's run-time deletion)
  # (the records stay in the data, with their outcomes blanked, so that HLM's grand means under
  # run-time deletion, which include them, are available with compat = TRUE)
  cc <- stats::complete.cases(D$l1[, outs, drop = FALSE]); D$l1[!cc, outs] <- NA
  s0 <- spec; s0$settings$mhlm <- NULL; s0$data <- D
  if (compat) {
    s0$settings$compat <- TRUE
    for (nm in names(s0$l2)) if (length(s0$l2[[nm]]$center)) s0$l2[[nm]]$center[] <- "none"
  }
  bs <- lapply(seq_len(K), function(k) {
    s <- s0; s$outcome <- outs[k]
    for (nm in names(s$l2)) s$l2[[nm]]$random <- nm %in% mh$random[[outs[k]]]
    .build(s)
  })
  b1 <- bs[[1]]; n <- length(b1$y); g <- b1$g2; J <- nrow(b1$u2)
  if (any(vapply(bs, function(b) length(b$y) != n, TRUE))) stop("the outcomes' data don't line up")
  Y <- sapply(bs, `[[`, "y"); X1 <- b1$X; p1 <- ncol(X1)
  Zs <- lapply(bs, `[[`, "Z2"); qk <- vapply(Zs, ncol, 0L); q <- sum(qk); qo <- rep(seq_len(K), qk)
  if (q == 0) stop("the multivariate model needs at least one random effect")
  # records stacked (record i, outcome k) within each unit
  ord <- order(g); g <- g[ord]; Y <- Y[ord, , drop = FALSE]; X1 <- X1[ord, , drop = FALSE]; Zs <- lapply(Zs, function(z) z[ord, , drop = FALSE])
  nj <- tabulate(g, J)
  # units grouped by their Z (unit size and the values of random slopes' predictors): one V per group
  zkey <- vapply(split(seq_len(n), g), function(ix) paste(nrow(Zs[[1]][ix, , drop = FALSE]), paste(signif(unlist(lapply(Zs, function(z) z[ix, ])), 12), collapse = ","), sep = "|"), "")
  grp <- split(seq_len(J), zkey)
  first <- c(0, cumsum(nj))[seq_len(J)]
  unitZ <- function(j) {
    ix <- first[j] + seq_len(nj[j]); m <- nj[j] * K; Z <- matrix(0, m, q)
    for (k in seq_len(K)) { r <- (seq_len(nj[j]) - 1) * K + k; Z[r, qo == k] <- Zs[[k]][ix, , drop = FALSE] }
    Z
  }
  G <- lapply(grp, function(js) {
    m <- nj[js[1]] * K; u <- length(js)
    rows <- unlist(lapply(js, function(j) first[j] + seq_len(nj[j])))
    Xg <- array(0, c(m, p1 * K, u)); yg <- matrix(0, m, u)
    for (k in seq_len(K)) {
      r <- (seq_len(nj[js[1]]) - 1) * K + k
      xk <- X1[rows, , drop = FALSE]
      for (a in seq_len(p1)) Xg[r, (k - 1) * p1 + a, ] <- matrix(xk[, a], nj[js[1]], u)
      yg[r, ] <- matrix(Y[rows, k], nj[js[1]], u)
    }
    list(js = js, m = m, u = u, Z = unitZ(js[1]), X = Xg, y = yg, ni = nj[js[1]])
  })
  si <- .mhlm_vech(K); ti <- .mhlm_vech(q); ns <- nrow(si); nt <- nrow(ti); npar <- ns + nt
  Em <- function(d, i, j) { M <- matrix(0, d, d); M[i, j] <- 1; M[j, i] <- 1; M }
  dS <- lapply(seq_len(ns), function(a) Em(K, si[a, 1], si[a, 2])); dT <- lapply(seq_len(nt), function(a) Em(q, ti[a, 1], ti[a, 2]))
  for (h in seq_along(G)) G[[h]]$dV <- c(lapply(dS, function(D) kronecker(diag(G[[h]]$ni), D)), lapply(dT, function(D) G[[h]]$Z %*% D %*% t(G[[h]]$Z)))
  unpack <- function(par) {
    S <- matrix(0, K, K); S[si] <- par[seq_len(ns)]; S[si[, 2:1, drop = FALSE]] <- par[seq_len(ns)]
    Tm <- matrix(0, q, q); Tm[ti] <- par[ns + seq_len(nt)]; Tm[ti[, 2:1, drop = FALSE]] <- par[ns + seq_len(nt)]
    list(S = S, T = Tm)
  }
  P <- p1 * K
  ev <- function(par, info = TRUE) {
    st <- unpack(par); A <- matrix(0, P, P); bv <- numeric(P); ld <- 0; Mi <- vector("list", length(G))
    for (h in seq_along(G)) {
      gg <- G[[h]]; V <- kronecker(diag(gg$ni), st$S) + gg$Z %*% st$T %*% t(gg$Z)
      ch <- tryCatch(chol(V), error = function(e) NULL); if (is.null(ch)) return(NULL)
      M <- chol2inv(ch); Mi[[h]] <- M; ld <- ld + gg$u * 2 * sum(log(diag(ch)))
      MX <- M %*% matrix(gg$X, gg$m)                       # m x (P u)
      Xm <- matrix(aperm(gg$X, c(1, 3, 2)), gg$m * gg$u)   # (m u) x P, unit blocks stacked
      MXm <- matrix(aperm(array(MX, c(gg$m, P, gg$u)), c(1, 3, 2)), gg$m * gg$u)
      A <- A + crossprod(Xm, MXm); bv <- bv + crossprod(MXm, c(gg$y))
    }
    gam <- drop(solve(A, bv)); ll <- -0.5 * ld; sc <- numeric(npar); I <- matrix(0, npar, npar)
    for (h in seq_along(G)) {
      gg <- G[[h]]; M <- Mi[[h]]
      Xm <- matrix(aperm(gg$X, c(1, 3, 2)), gg$m * gg$u)
      R <- gg$y - matrix(Xm %*% gam, gg$m); Wm <- M %*% R
      ll <- ll - 0.5 * (gg$m * gg$u * log(2 * pi) + sum(R * Wm))
      MD <- lapply(gg$dV, function(Dv) M %*% Dv)
      for (a in seq_len(npar)) {
        sc[a] <- sc[a] - 0.5 * gg$u * sum(diag(MD[[a]])) + 0.5 * sum(Wm * (gg$dV[[a]] %*% Wm))
        if (info) for (c in seq_len(a)) { x <- 0.5 * gg$u * sum(MD[[a]] * t(MD[[c]])); I[a, c] <- I[a, c] + x; if (c != a) I[c, a] <- I[c, a] + x }
      }
    }
    list(gamma = gam, ll = ll, score = sc, info = I, A = A, S = st$S, T = st$T)
  }
  # starting values: least squares for each outcome, half the residual variance at each level
  res <- sapply(seq_len(K), function(k) { r <- Y[, k] - X1 %*% qr.coef(qr(X1), Y[, k]); r[is.na(r)] <- 0; r })
  v <- apply(res, 2, stats::var)
  # a random intercept starts at half the residual variance, a random slope at a tenth of it per unit of its predictor's variance
  zv <- unlist(lapply(Zs, function(z) apply(z, 2, stats::var)))
  par <- c(diag(v / 2, K)[si], diag(ifelse(zv > 0, 0.1 * v[qo] / pmax(zv, 1e-8), v[qo] / 2), q)[ti])
  cur <- ev(par); if (is.null(cur)) stop("bad starting values")
  it <- 0L; conv <- FALSE
  repeat {
    it <- it + 1L; st <- tryCatch(solve(cur$info, cur$score), error = function(e) MASS::ginv(cur$info) %*% cur$score)
    t <- 1; new <- NULL
    for (hh in 0:40) { pn <- par + t * drop(st); new <- ev(pn); if (!is.null(new) && new$ll >= cur$ll - 1e-10) break; new <- NULL; t <- t / 2 }
    if (is.null(new)) break
    d <- new$ll - cur$ll; par <- pn; cur <- new
    if (abs(d) < tol * max(1, abs(cur$ll)) && max(abs(t * st)) < 1e-6 * max(1, max(abs(par)))) { conv <- TRUE; break }
    if (it >= maxit) break
  }
  Vg <- solve(cur$A); Vv <- tryCatch(solve(cur$info), error = function(e) MASS::ginv(cur$info))
  # labels: outcome, then HLM's names of the fixed effects
  lab <- b1$st; nm1 <- paste0(ifelse(lab$l1 == "INTRCPT", "INTRCPT1", lab$l1), "/", ifelse(lab$l2 == "INTRCPT", "INTRCPT2", lab$l2))
  gn <- unlist(lapply(outs, function(o) paste0(o, ": ", nm1)))
  gam <- stats::setNames(cur$gamma, gn); dimnames(Vg) <- list(gn, gn)
  rnames <- unlist(lapply(seq_len(K), function(k) paste0(outs[k], ": ", ifelse(colnames(Zs[[k]]) %in% c("INTRCPT", "(Intercept)"), "INTRCPT1", colnames(Zs[[k]])))))
  S <- cur$S; Tm <- cur$T; dimnames(S) <- list(outs, outs); dimnames(Tm) <- list(rnames, rnames)
  seS <- matrix(0, K, K); seS[si] <- sqrt(pmax(diag(Vv)[seq_len(ns)], 0)); seS[si[, 2:1, drop = FALSE]] <- seS[si]
  seT <- matrix(0, q, q); seT[ti] <- sqrt(pmax(diag(Vv)[ns + seq_len(nt)], 0)); seT[ti[, 2:1, drop = FALSE]] <- seT[ti]
  dimnames(seS) <- dimnames(S); dimnames(seT) <- dimnames(Tm)
  # d.f.: J - (gammas in the equation)
  Jdf <- if (compat) J_all else J
  neq <- table(lab$p)[as.character(lab$p)]
  df <- stats::setNames(rep(as.integer(Jdf - neq), K), gn)
  se <- sqrt(diag(Vg)); tr <- gam / se
  structure(list(spec = spec, outcomes = outs, gamma = gam, vcov = Vg, se = se, t = tr, df = df,
                 p = 2 * stats::pt(-abs(tr), df), Sigma = S, Tau = Tm, se_Sigma = seS, se_Tau = seT,
                 vcov_var = Vv, loglik = cur$ll, deviance = -2 * cur$ll, npar = length(gam) + npar,
                 n = n, J = J, J_data = J_all, iterations = it, converged = conv,
                 n_dropped = nrow(spec$data$l1) - n), class = "mhlm_fit")
}

#' @export
coef.mhlm_fit <- function(object, ...) object$gamma
#' @export
vcov.mhlm_fit <- function(object, ...) object$vcov
#' @export
logLik.mhlm_fit <- function(object, ...) structure(object$loglik, df = object$npar, nobs = object$n, class = "logLik")
#' @export
deviance.mhlm_fit <- function(object, ...) object$deviance

#' @export
print.mhlm_fit <- function(x, digits = 6, ...) {
  K <- length(x$outcomes)
  cat("Multivariate two-level model (HLM2's mhlm:y), full maximum likelihood\n")
  cat(sprintf("Outcomes: %s; %d level-1 records with every outcome observed, %d level-2 units\n",
              paste(x$outcomes, collapse = ", "), x$n, x$J))
  if (!is.null(x$imputations)) cat(sprintf("Averaged over %d imputations\n", x$imputations))
  else if (!isTRUE(x$converged)) cat("WARNING: the iterations stopped before convergence\n")
  pm <- function(m, title) { cat("\n", title, "\n", sep = ""); print(round(m, 5)) }
  pm(x$Sigma, "Sigma (level-1 covariance of the outcomes)"); pm(x$se_Sigma, "Standard errors of Sigma")
  pm(stats::cov2cor(x$Sigma), "Sigma as correlations")
  pm(x$Tau, "Tau (level-2 covariance)"); pm(x$se_Tau, "Standard errors of Tau")
  pm(stats::cov2cor(x$Tau), "Tau as correlations")
  cat("\nFinal estimation of fixed effects\n")
  tab <- data.frame(Coefficient = round(x$gamma, digits), SE = round(x$se, digits), t = round(x$gamma / x$se, 3),
                    df = x$df, p = signif(2 * stats::pt(-abs(x$gamma / x$se), x$df), 3))
  if (!is.null(x$fmi)) tab$FMI <- round(x$fmi, 3)
  print(tab)
  if (is.null(x$imputations)) cat(sprintf("\nLog-likelihood %.4f (deviance %.4f, %d parameters)\n", x$loglik, x$deviance, x$npar))
  .print_boundary(x)
  invisible(x)
}

# Rubin's rules over imputations (as hlm_combine() does for univariate fits; HLM's averaging)
.combine_mhlm <- function(fits, compat = FALSE) {
  M <- length(fits); out <- fits[[1]]
  G <- sapply(fits, `[[`, "gamma"); B <- stats::cov(t(G)); W <- Reduce(`+`, lapply(fits, `[[`, "vcov")) / M
  out$gamma <- stats::setNames(rowMeans(G), names(fits[[1]]$gamma)); out$vcov <- W + (1 + 1 / M) * B
  dimnames(out$vcov) <- dimnames(fits[[1]]$vcov); out$se <- sqrt(diag(out$vcov))
  Bd <- (1 + 1 / M) * diag(B); r <- Bd / diag(W); lam <- Bd / (diag(W) + Bd); df1 <- fits[[1]]$df
  nu <- suppressWarnings(as.integer(pmin((M - 1) * (1 + 1 / r)^2, .Machine$integer.max)))
  nu <- ifelse(is.na(nu) | nu <= 0 | nu > df1, df1, nu)
  out$df <- stats::setNames(nu, names(out$gamma))
  out$fmi <- stats::setNames(if (compat) (lam + 2 / (nu + 3)) / (lam + 1) else (r + 2 / (nu + 3)) / (r + 1), names(out$gamma))
  out$t <- out$gamma / out$se; out$p <- 2 * stats::pt(-abs(out$t), out$df)
  vavg <- function(get, getse) {
    m <- Reduce(`+`, lapply(fits, get)) / M
    wv <- Reduce(`+`, lapply(fits, function(f) getse(f)^2)) / M
    bv <- Reduce(`+`, lapply(fits, function(f) (get(f) - m)^2)) / (M - 1)
    list(m = m, se = sqrt(wv + (1 + 1 / M) * bv))
  }
  s <- vavg(function(f) f$Sigma, function(f) f$se_Sigma); t <- vavg(function(f) f$Tau, function(f) f$se_Tau)
  out$Sigma <- s$m; out$se_Sigma <- s$se; out$Tau <- t$m; out$se_Tau <- t$se
  out$imputations <- M; out$fits <- fits
  out
}
