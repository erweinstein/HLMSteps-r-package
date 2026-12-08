# Small-sample inference for the fixed effects of linear two- and three-level models:
# Satterthwaite's (1946) degrees of freedom, as lmerTest computes them (Kuznetsova,
# Brockhoff & Christensen, 2017; Giesbrecht & Burns, 1985), and Kenward and Roger's (1997)
# adjusted covariance matrix and degrees of freedom, as pbkrtest computes them (Halekoh &
# Hojsgaard, 2014).
#
# The model: y = X gamma + Z u + e, V = Var(y) = sigma^2 I + Z2 T2 Z2' (+ Z3 T3 Z3'), block
# diagonal by the top-level units. The variance parameters theta are sigma^2 and the
# elements of T2 (and T3) on and below the diagonal (the diagonal only with a diagonal tau);
# V is linear in them, with dV/dtheta_i = D_i. With Phi = (X'V^-1 X)^-1 and, summed over the
# top-level units,
#   M_i = X'V^-1 D_i V^-1 X,  Q_ij = X'V^-1 D_i V^-1 D_j V^-1 X,  t_ij = tr(V^-1 D_i V^-1 D_j),
#   r = y - X gamma,  a_i = D_i V^-1 r,  u_ij = a_i'V^-1 a_j,  w_i = X'V^-1 a_i,
# the information about theta is
#   expected, REML:  (t_ij - 2 tr(Phi Q_ij) + tr(Phi M_i Phi M_j)) / 2
#   observed, REML:  -(that) + u_ij - w_i'Phi w_j
#   observed, ML (gamma profiled out):  -t_ij / 2 + u_ij - w_i'Phi w_j.
# Satterthwaite: for a contrast l, Var(l'gamma) = l'Phi l, its gradient in theta is
# l'Phi M_i Phi l, and nu = 2 (l'Phi l)^2 / (g' A g) with A the inverse of the observed
# information (lmerTest's numerical Hessian, here in closed form). Several contrasts: the
# F statistic on the eigenvectors of L Phi L', with lmerTest's rule for combining their
# degrees of freedom. Kenward-Roger: W the inverse of the expected REML information,
# P_i = -M_i, U = sum_ij W_ij (Q_ij - P_i Phi P_j), Phi_A = Phi + 2 Phi U Phi, and the
# scaled F test of Kenward and Roger (1997), in pbkrtest's form.

.ss_refuse <- paste("small-sample degrees of freedom (Satterthwaite, Kenward-Roger) are computed for linear two- and",
                    "three-level models by REML or full ML, without sampling weights, a level-1 variance model, known",
                    "variances, FIRC, constraints, Bayes modal estimation, plausible values or imputation, as yet")

.ss_method <- function(method) {
  if (is.null(method)) return(NULL)
  k <- pmatch(tolower(gsub("[^a-z]", "", tolower(method))), c("hlm", "satterthwaite", "kenwardroger", "kr"))
  if (length(method) != 1 || is.na(k)) stop("df must be \"HLM\", \"Satterthwaite\" or \"Kenward-Roger\"", call. = FALSE)
  c("HLM", "Satterthwaite", "Kenward-Roger", "Kenward-Roger")[k]
}

.ss_supported <- function(spec) {
  st <- spec$settings
  inherits(spec, "hlm_spec") && !inherits(spec, "hlm4_spec") && spec$levels %in% c(2, 3) && identical(.or(st$family, "normal"), "normal") &&
    is.null(st$weights) && is.null(st$hetero) && is.null(st$vknown) && !isTRUE(st[["firc"]]) && !length(st$constraints) &&
    !isTRUE(st$modal) && is.null(st$hmlm) && is.null(st$mhlm) && is.null(st$spatial) && is.null(st$bayes) &&
    is.null(st$autoimpute)
}

# the pieces above, from a fit
.ss_pieces <- function(fit) {
  b <- fit$build; y <- b$y; X <- b$X; p <- ncol(X)
  three <- fit$spec$levels == 3
  diag_only <- identical(fit$spec$settings$tau, "diagonal")
  Z2 <- b$Z2; Z3 <- if (three) b$Z3 else NULL
  q2 <- ncol(Z2); q3 <- if (three) ncol(Z3) else 0
  pairs <- function(q) if (diag_only) cbind(seq_len(q), seq_len(q)) else { m <- which(lower.tri(diag(q), diag = TRUE), arr.ind = TRUE); m[order(m[, 2], m[, 1]), , drop = FALSE] }
  P2 <- pairs(q2); P3 <- if (three) pairs(q3) else matrix(0, 0, 2)
  T2 <- unname(fit$tau2); T3 <- if (three) unname(fit$tau3) else NULL
  names_par <- c("sigma2", sprintf("tau2[%d,%d]", P2[, 1], P2[, 2]), if (three) sprintf("tau3[%d,%d]", P3[, 1], P3[, 2]))
  m <- length(names_par)
  r <- drop(y - X %*% fit$gamma)
  top <- if (three) b$g3 else b$g2
  M <- array(0, c(p, p, m)); Q <- array(0, c(p, p, m, m)); tt <- matrix(0, m, m); uu <- matrix(0, m, m); w <- matrix(0, p, m)
  XVX <- matrix(0, p, p)
  for (rows in split(seq_along(y), top)) {
    n <- length(rows)
    sub2 <- split(seq_len(n), b$g2[rows])
    Zr2 <- Z2[rows, , drop = FALSE]
    V <- diag(fit$sigma2, n)
    for (s in sub2) V[s, s] <- V[s, s] + Zr2[s, , drop = FALSE] %*% T2 %*% t(Zr2[s, , drop = FALSE])
    if (three) { Zr3 <- Z3[rows, , drop = FALSE]; V <- V + Zr3 %*% T3 %*% t(Zr3) }
    D <- vector("list", m); D[[1]] <- diag(n)
    for (k in seq_len(nrow(P2))) {
      a <- P2[k, 1]; c <- P2[k, 2]; Dk <- matrix(0, n, n)
      for (s in sub2) {
        za <- Zr2[s, a]; zc <- Zr2[s, c]
        Dk[s, s] <- if (a == c) tcrossprod(za) else tcrossprod(za, zc) + tcrossprod(zc, za)
      }
      D[[1 + k]] <- Dk
    }
    if (three) for (k in seq_len(nrow(P3))) {
      a <- P3[k, 1]; c <- P3[k, 2]; za <- Zr3[, a]; zc <- Zr3[, c]
      D[[1 + nrow(P2) + k]] <- if (a == c) tcrossprod(za) else tcrossprod(za, zc) + tcrossprod(zc, za)
    }
    Vi <- chol2inv(chol(V))
    Xk <- X[rows, , drop = FALSE]; Xs <- Vi %*% Xk; rs <- drop(Vi %*% r[rows])
    XVX <- XVX + crossprod(Xk, Xs)
    DX <- lapply(D, function(Dk) Dk %*% Xs); VDX <- lapply(DX, function(A) Vi %*% A)
    B <- lapply(D, function(Dk) Vi %*% Dk)
    av <- lapply(D, function(Dk) drop(Dk %*% rs)); Va <- lapply(av, function(a) drop(Vi %*% a))
    for (i in seq_len(m)) {
      M[, , i] <- M[, , i] + crossprod(Xs, DX[[i]])
      w[, i] <- w[, i] + drop(crossprod(Xs, av[[i]]))
      for (j in seq_len(m)) {
        Q[, , i, j] <- Q[, , i, j] + crossprod(DX[[i]], VDX[[j]])
        if (j >= i) {
          tt[i, j] <- tt[i, j] + sum(B[[i]] * t(B[[j]]))
          uu[i, j] <- uu[i, j] + sum(av[[i]] * Va[[j]])
        }
      }
    }
  }
  tt[lower.tri(tt)] <- t(tt)[lower.tri(tt)]; uu[lower.tri(uu)] <- t(uu)[lower.tri(uu)]
  Phi <- chol2inv(chol(XVX))
  tr2 <- matrix(0, m, m); trQ <- matrix(0, m, m)
  for (i in seq_len(m)) for (j in seq_len(m)) {
    tr2[i, j] <- sum((Phi %*% M[, , i]) * t(Phi %*% M[, , j]))
    trQ[i, j] <- sum(Phi * Q[, , i, j])
  }
  e_reml <- (tt - 2 * trQ + tr2) / 2
  wPw <- crossprod(w, Phi %*% w)
  obs <- if (identical(fit$method, "REML")) -e_reml + uu - wPw else -tt / 2 + uu - wPw
  dimnames(e_reml) <- dimnames(obs) <- list(names_par, names_par)
  list(Phi = Phi, M = M, Q = Q, info_exp = e_reml, info_obs = obs, m = m, p = p, names = names_par)
}

# a symmetric matrix's inverse, or (nearly singular) its pseudo-inverse, as pbkrtest
.ss_inv <- function(A, tol = 1e-10) {
  e <- eigen((A + t(A)) / 2, symmetric = TRUE)
  if (min(abs(e$values)) > tol) return(solve(A))
  keep <- abs(e$values) > max(tol, max(abs(e$values)) * 1e-12)
  e$vectors[, keep, drop = FALSE] %*% (t(e$vectors[, keep, drop = FALSE]) / e$values[keep])
}

.ss_compute <- function(fit, method) {
  pc <- .ss_pieces(fit)
  Phi <- pc$Phi; m <- pc$m
  out <- list(method = method, pieces = pc)
  if (method == "Satterthwaite") {
    out$A <- .ss_inv(pc$info_obs)
    out$jac <- lapply(seq_len(m), function(i) Phi %*% pc$M[, , i] %*% Phi)
    out$vcov <- Phi
  } else {
    W <- .ss_inv(pc$info_exp)
    P <- lapply(seq_len(m), function(i) -pc$M[, , i])
    U <- matrix(0, pc$p, pc$p)
    for (i in seq_len(m)) for (j in seq_len(m)) U <- U + W[i, j] * (pc$Q[, , i, j] - P[[i]] %*% Phi %*% P[[j]])
    out$W <- W; out$P <- P
    out$vcov <- Phi + 2 * Phi %*% U %*% Phi
  }
  dimnames(out$vcov) <- list(names(fit$gamma), names(fit$gamma))
  out
}

# Satterthwaite's d.f. for one contrast l
.ss_satt1 <- function(ss, l) {
  v <- drop(crossprod(l, ss$pieces$Phi %*% l))
  g <- vapply(ss$jac, function(J) drop(crossprod(l, J %*% l)), 0)
  2 * v^2 / drop(crossprod(g, ss$A %*% g))
}

# Kenward-Roger's d.f. and F scaling for the rows of L (pbkrtest's .KR_adjust)
.ss_kr <- function(ss, L) {
  Phi <- ss$pieces$Phi; L <- rbind(L)
  Theta <- t(L) %*% solve(L %*% Phi %*% t(L), L)
  A1 <- A2 <- 0; m <- length(ss$P)
  TP <- Theta %*% Phi
  for (i in seq_len(m)) for (j in i:m) {
    e <- if (i == j) 1 else 2
    ui <- TP %*% ss$P[[i]] %*% Phi; uj <- TP %*% ss$P[[j]] %*% Phi
    A1 <- A1 + e * ss$W[i, j] * sum(diag(ui)) * sum(diag(uj))
    A2 <- A2 + e * ss$W[i, j] * sum(ui * t(uj))
  }
  q <- qr(L)$rank
  B <- (A1 + 6 * A2) / (2 * q)
  g <- ((q + 1) * A1 - (q + 4) * A2) / ((q + 2) * A2)
  den <- 3 * q + 2 * (1 - g)
  c1 <- g / den; c2 <- (q - g) / den; c3 <- (q + 2 - g) / den
  V0 <- 1 + c1 * B; V1 <- 1 - c2 * B; V2 <- 1 - c3 * B
  if (abs(V0) < 1e-10) V0 <- 0
  ratio <- if (abs(1 - A2 / q) < 1e-14 && abs(V1) < 1e-14) 1 else (1 - A2 / q) / V1
  rho <- ratio^2 * V0 / V2 / q
  df <- 4 + (q + 2) / (q * rho - 1)
  scale <- if (abs(df - 2) < 0.01) 1 else df * (1 - A2 / q) / (df - 2)
  list(df = df, scale = scale, q = q)
}

# the fixed-effects table with small-sample d.f. (and, for Kenward-Roger, adjusted SEs)
.ss_table <- function(fit, ss) {
  p <- length(fit$gamma); se <- sqrt(diag(ss$vcov))
  df <- vapply(seq_len(p), function(k) {
    l <- numeric(p); l[k] <- 1
    if (ss$method == "Satterthwaite") .ss_satt1(ss, l) else .ss_kr(ss, l)$df
  }, 0)
  list(se = unname(se), df = df)
}

#' Small-sample degrees of freedom for fixed effects
#'
#' Satterthwaite's or Kenward and Roger's degrees of freedom for each fixed effect of a
#' linear two- or three-level model, in place of HLM's approximate d.f., with Kenward and
#' Roger's adjusted standard errors. HLM's rule counts units (J minus the number of
#' level-2 predictors, for a level-2 coefficient); these approximations take the
#' d.f. from how precisely the variance components are estimated, which matters when the
#' number of units is small (a cluster-randomized trial with a dozen schools, say).
#'
#' Satterthwaite's d.f. for a coefficient are \eqn{2 v^2 / (g' A g)}, with \eqn{v} its
#' variance, \eqn{g} the gradient of \eqn{v} in the variance components and \eqn{A} their
#' covariance matrix (the inverse of the observed information of the REML or ML
#' likelihood); this is what lmerTest computes, with the information in closed form rather
#' than by numerical differentiation. Kenward and Roger's method (REML fits only) inflates
#' the covariance matrix of the fixed effects for the uncertainty in the variance
#' components and finds d.f. (and, for several contrasts, a scaling of F) that match the
#' first two moments of the Wald statistic; this is what pbkrtest computes. Set
#' `estimation(df = )` to have the fit's printout and tables use them.
#'
#' When T is singular (a variance at zero or a correlation at +-1), the variance components
#' are on the boundary and Satterthwaite's d.f. depend on how they are parameterized:
#' `hlmsteps` takes the information in the variances and covariances (as Kenward and Roger
#' do), lmerTest in lme4's Cholesky parameters, and the two can then differ; the printout
#' says so.
#'
#' @param fit a fit from [run_model()] of a linear two- or three-level model.
#' @param method "Satterthwaite" or "Kenward-Roger".
#' @return A data frame: each fixed effect's coefficient, standard error (Kenward-Roger's
#'   adjusted SE, or the model-based SE), t-ratio, d.f. and p-value; the attribute
#'   "vcov" holds the covariance matrix used.
#' @references
#' Satterthwaite, F. E. (1946). An approximate distribution of estimates of variance
#' components. Biometrics Bulletin, 2(6), 110-114.
#'
#' Kenward, M. G., & Roger, J. H. (1997). Small sample inference for fixed effects from
#' restricted maximum likelihood. Biometrics, 53(3), 983-997.
#'
#' Kuznetsova, A., Brockhoff, P. B., & Christensen, R. H. B. (2017). lmerTest package:
#' Tests in linear mixed effects models. Journal of Statistical Software, 82(13), 1-26.
#'
#' Halekoh, U., & Hojsgaard, S. (2014). A Kenward-Roger approximation and parametric
#' bootstrap methods for tests in linear mixed models: The R package pbkrtest. Journal of
#' Statistical Software, 59(9), 1-32.
#' @examples
#' x <- function(f) system.file("extdata", f, package = "hlmsteps")
#' d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
#' s <- hlm_model(d, "mathach") |> level1("ses", "group") |>
#'   level2("intercept", "sector", random = TRUE) |> level2("ses", "sector", random = TRUE)
#' f <- run_model(s)
#' small_sample(f, "Kenward-Roger")
#' @export
small_sample <- function(fit, method = c("Satterthwaite", "Kenward-Roger")) {
  method <- .ss_method(method[1])
  if (method == "HLM") stop("method is \"Satterthwaite\" or \"Kenward-Roger\"", call. = FALSE)
  if (!inherits(fit, "hlm_fit") || !.ss_supported(fit$spec)) stop(.ss_refuse, call. = FALSE)
  if (method == "Kenward-Roger" && !identical(fit$method, "REML"))
    stop("Kenward and Roger's method is for REML fits: use estimation(method = \"REML\")", call. = FALSE)
  ss <- .ss_compute(fit, method)
  tb <- .ss_table(fit, ss)
  fe <- fixed_effects(fit)
  out <- data.frame(effect = fe$effect, coefficient = fe$coefficient, se = tb$se, t = fe$coefficient / tb$se,
                    df = tb$df, p = p_t(fe$coefficient / tb$se, tb$df), stringsAsFactors = FALSE)
  attr(out, "vcov") <- ss$vcov; attr(out, "method") <- method; attr(out, "boundary") <- .ss_boundary(fit)
  out
}

# what a fit keeps (estimation(df = ...)): the method, the table's SEs and d.f., and what
# test_fixed() needs for contrasts
.ss_attach <- function(fit, method) {
  ss <- .ss_compute(fit, method)
  tb <- .ss_table(fit, ss)
  ss$se <- tb$se; ss$df <- tb$df
  ss$boundary <- .ss_boundary(fit)
  ss
}

# a covariance matrix of the random effects on the boundary (a variance at zero or a
# correlation at +-1)
.ss_boundary <- function(fit) {
  sing <- function(Tm) {
    if (is.null(Tm) || !length(Tm)) return(FALSE)
    ev <- eigen(Tm, symmetric = TRUE, only.values = TRUE)$values
    max(ev) <= 0 || min(ev) / max(ev) < 1e-6
  }
  sing(fit$tau2) || (fit$spec$levels == 3 && sing(fit$tau3))
}

# F test of the rows of C with small-sample d.f. (lmerTest's contestMD, pbkrtest's KRmodcomp)
.ss_ftest <- function(ss, C, g) {
  C <- rbind(C)
  if (ss$method == "Kenward-Roger") {
    kr <- .ss_kr(ss, C)
    cg <- drop(C %*% g)
    FU <- drop(crossprod(cg, solve(C %*% ss$vcov %*% t(C), cg))) / kr$q
    Fv <- kr$scale * FU
    return(list(F = Fv, ndf = kr$q, ddf = kr$df, p = stats::pf(Fv, kr$q, kr$df, lower.tail = FALSE), scale = kr$scale))
  }
  Phi <- ss$pieces$Phi
  VL <- C %*% Phi %*% t(C); e <- eigen((VL + t(VL)) / 2, symmetric = TRUE)
  pos <- e$values > max(sqrt(.Machine$double.eps) * e$values[1], 0); q <- sum(pos)
  PtL <- crossprod(e$vectors, C)[seq_len(q), , drop = FALSE]
  t2 <- drop(PtL %*% g)^2 / e$values[seq_len(q)]
  Fv <- sum(t2) / q
  nu <- vapply(seq_len(q), function(k) .ss_satt1(ss, PtL[k, ]), 0)
  ddf <- if (q == 1) nu else if (all(abs(diff(nu)) < 1e-8)) mean(nu) else if (any(nu <= 2)) 2 else { E <- sum(nu / (nu - 2)); 2 * E / (E - q) }
  list(F = Fv, ndf = q, ddf = ddf, p = stats::pf(Fv, q, ddf, lower.tail = FALSE), scale = 1)
}

# ---------------------------------------------------------------------------------------
# Bias-reduced cluster-robust standard errors (CR2; Bell & McCaffrey, 2002; McCaffrey, Bell &
# Botts, 2001) with Satterthwaite d.f. for each coefficient and the HTZ test for several
# contrasts (Pustejovsky & Tipton, 2018; Tipton & Pustejovsky, 2015), as clubSandwich
# computes them for a linear mixed model: the clusters are the top-level units, the working
# model the fitted one (W_j = V_j^-1, the target Theta_j = V_j). With M = (X'WX)^-1, for
# each cluster: IH_j = I - X_j M X_j'W_j, the upper Cholesky factor U_j of V_j,
# G_j = U_j IH_j V_j U_j', A_j = U_j' G_j^(-1/2) U_j, E_j = X_j'W_j A_j, and
# V_CR2 = M (sum_j E_j r_j r_j'E_j') M. The d.f.: with g_j = c'M E_j L_j (L_j = U_j') and
# h_j = c'M E_j X_j C (C the lower Cholesky factor of M), P_jk = -h_j'h_k + [j = k] g_j'g_j
# and nu = (tr P)^2 / sum(P^2).

# each top-level unit's rows and V
.top_V <- function(fit) {
  b <- fit$build; three <- fit$spec$levels == 3
  top <- if (three) b$g3 else b$g2
  T2 <- unname(fit$tau2); T3 <- if (three) unname(fit$tau3) else NULL
  lapply(split(seq_along(b$y), top), function(rows) {
    n <- length(rows); Zr2 <- b$Z2[rows, , drop = FALSE]
    V <- diag(fit$sigma2, n)
    for (s in split(seq_len(n), b$g2[rows])) V[s, s] <- V[s, s] + Zr2[s, , drop = FALSE] %*% T2 %*% t(Zr2[s, , drop = FALSE])
    if (three) { Zr3 <- b$Z3[rows, , drop = FALSE]; V <- V + Zr3 %*% T3 %*% t(Zr3) }
    list(rows = rows, V = V)
  })
}

# a symmetric matrix to a power, eigenvalues at or below 1e-12 set to 0 (clubSandwich's
# matrix_power)
.mpow <- function(A, p) {
  e <- eigen(A, symmetric = TRUE)
  v <- ifelse(e$values > 1e-12, e$values^p, 0)
  e$vectors %*% (v * t(e$vectors))
}

.cr2 <- function(fit) {
  b <- fit$build; X <- b$X; p <- ncol(X)
  r <- drop(b$y - X %*% fit$gamma)
  tv <- .top_V(fit)
  parts <- lapply(tv, function(u) {
    Xj <- X[u$rows, , drop = FALSE]; W <- chol2inv(chol(u$V)); U <- chol(u$V)
    list(X = Xj, W = W, V = u$V, U = U, XW = crossprod(Xj, W), r = r[u$rows])
  })
  M <- chol2inv(chol(Reduce(`+`, lapply(parts, function(z) z$XW %*% z$X))))
  E <- lapply(parts, function(z) {
    IH <- diag(nrow(z$X)) - z$X %*% M %*% z$XW
    G <- z$U %*% IH %*% z$V %*% t(z$U)
    A <- t(z$U) %*% .mpow((G + t(G)) / 2, -1 / 2) %*% z$U
    z$XW %*% A
  })
  comp <- do.call(cbind, Map(function(e, z) e %*% z$r, E, parts))
  Vcr <- M %*% tcrossprod(comp) %*% M
  dimnames(Vcr) <- list(names(fit$gamma), names(fit$gamma))
  Cm <- t(chol(M))
  list(vcov = Vcr, M = M, J = length(parts),
       G = Map(function(e, z) M %*% e %*% t(z$U), E, parts),
       H = Map(function(e, z) M %*% e %*% z$X %*% Cm, E, parts))
}

# the d.f. of one contrast c (Satterthwaite, as clubSandwich's coef_test)
.cr2_df1 <- function(cr, cvec) {
  g <- lapply(cr$G, function(G) drop(crossprod(cvec, G)))
  h <- do.call(cbind, lapply(cr$H, function(H) drop(crossprod(cvec, H))))   # p x J
  P <- -crossprod(h)
  diag(P) <- diag(P) + vapply(g, function(x) sum(x^2), 0)
  sum(diag(P))^2 / sum(P^2)
}

# the HTZ test of C gamma = 0 (clubSandwich's Wald_test(test = "HTZ"))
.cr2_htz <- function(cr, C, g) {
  C <- rbind(C); q <- nrow(C); J <- cr$J
  Gs <- lapply(cr$G, function(G) C %*% G); Hs <- lapply(cr$H, function(H) C %*% H)
  P <- array(0, c(q, q, J, J))
  for (s in seq_len(q)) for (t in seq_len(q)) {
    hs <- vapply(Hs, function(H) H[s, ], numeric(ncol(Hs[[1]]))); ht <- vapply(Hs, function(H) H[t, ], numeric(ncol(Hs[[1]])))
    tmp <- -crossprod(rbind(hs), rbind(ht))
    diag(tmp) <- diag(tmp) + vapply(Gs, function(G) sum(G[s, ] * G[t, ]), 0)
    P[s, t, , ] <- tmp
  }
  Om <- apply(P, 1:2, function(x) sum(diag(x)))
  On <- .mpow(Om, -1 / 2)
  B <- array(apply(P, 3:4, function(x) On %*% x %*% On), dim = dim(P))
  Vm <- matrix(0, q, q)
  for (s in seq_len(q)) for (t in seq_len(s)) Vm[s, t] <- Vm[t, s] <- sum(B[s, t, , ] * B[t, s, , ]) + sum(B[s, s, , ] * B[t, t, , ])
  nu <- q * (q + 1) / sum(Vm)
  cg <- drop(C %*% g)
  Q <- drop(crossprod(cg, solve(C %*% cr$vcov %*% t(C), cg)))
  delta <- max((nu - q + 1) / nu, 0); df <- nu - q + 1; Fv <- delta * Q / q
  list(F = Fv, ndf = q, ddf = df, p = if (df > 0) stats::pf(Fv, q, df, lower.tail = FALSE) else NA_real_, delta = delta)
}

.cr2_attach <- function(fit) {
  cr <- .cr2(fit); p <- length(fit$gamma)
  cr$se <- unname(sqrt(diag(cr$vcov)))
  cr$df <- vapply(seq_len(p), function(k) { l <- numeric(p); l[k] <- 1; .cr2_df1(cr, l) }, 0)
  cr
}

#' Bias-reduced cluster-robust standard errors (CR2) with small-sample d.f.
#'
#' HLM's robust standard errors (the sandwich estimator, CR0, clustered at the top level)
#' are too small and their tests too liberal when there are few units, which HLM's output
#' warns about. The bias-reduced estimator CR2 (Bell & McCaffrey, 2002) corrects the
#' sandwich's bias under the fitted model, and Satterthwaite d.f. for each coefficient
#' (Bell & McCaffrey, 2002; Pustejovsky & Tipton, 2018) and the HTZ test for several
#' contrasts (Tipton & Pustejovsky, 2015) keep the tests' size close to nominal with as
#' few as a dozen or so units while staying robust to a misspecified variance model. This
#' is clubSandwich's `vcovCR(type = "CR2")` with `coef_test(test = "Satterthwaite")` and
#' `Wald_test(test = "HTZ")`, the clusters being the top-level units and the working
#' model the fitted one. Set `estimation(robust = "CR2")` to have the fit's robust table and
#' [test_fixed()] use them.
#'
#' @param fit a fit from [run_model()] of a linear two- or three-level model.
#' @return A data frame: each fixed effect's coefficient, CR2 standard error, t-ratio,
#'   d.f. and p-value; the attribute "vcov" holds the CR2 covariance matrix.
#' @references
#' Bell, R. M., & McCaffrey, D. F. (2002). Bias reduction in standard errors for linear
#' regression with multi-stage samples. Survey Methodology, 28(2), 169-181.
#'
#' Pustejovsky, J. E., & Tipton, E. (2018). Small-sample methods for cluster-robust
#' variance estimation and hypothesis testing in fixed effects models. Journal of Business
#' & Economic Statistics, 36(4), 672-683.
#'
#' Tipton, E., & Pustejovsky, J. E. (2015). Small-sample adjustments for tests of
#' moderators and model fit using robust variance estimation in meta-regression. Journal
#' of Educational and Behavioral Statistics, 40(6), 604-634.
#' @examples
#' x <- function(f) system.file("extdata", f, package = "hlmsteps")
#' d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
#' s <- hlm_model(d, "mathach") |> level1("ses", "group") |>
#'   level2("intercept", "sector", random = TRUE) |> level2("ses", "sector", random = TRUE)
#' robust_cr2(run_model(s))
#' @export
robust_cr2 <- function(fit) {
  if (!inherits(fit, "hlm_fit") || !.ss_supported(fit$spec)) stop(.cr2_refuse, call. = FALSE)
  cr <- .cr2_attach(fit)
  fe <- fixed_effects(fit, robust = TRUE)
  out <- data.frame(effect = fe$effect, coefficient = fe$coefficient, se = cr$se, t = fe$coefficient / cr$se,
                    df = cr$df, p = p_t(fe$coefficient / cr$se, cr$df), stringsAsFactors = FALSE)
  attr(out, "vcov") <- cr$vcov
  out
}

.cr2_refuse <- paste("CR2 robust standard errors are computed for linear two- and three-level models by REML or full ML, without",
                     "sampling weights, a level-1 variance model, known variances, FIRC, constraints, Bayes modal estimation,",
                     "plausible values or imputation, as yet")
