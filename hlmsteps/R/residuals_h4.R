# Empirical Bayes residuals and their posterior (co)variances for nested or crossed
# random factors with level-1 variance sigma2: u = Lambda A^-1 Lambda' Z'(y - X g),
# Var(u | y) = sigma2 Lambda A^-1 Lambda', A = Lambda' Z'Z Lambda + I, where
# T_f = sigma2 L_f L_f' (fixed effects treated as known, as in HLM3's PV columns).
# facs: list of list(Z = n x q matrix, g = unit index 1..U, T = q x q covariance).
.re_eb <- function(X, y, g, s2, facs) {
  n <- length(y); blocks <- list(); lam <- list()
  for (f in facs) {
    q <- ncol(f$Z); U <- max(f$g)
    if (!q) next
    blocks[[length(blocks) + 1]] <- do.call(cbind, lapply(seq_len(q), function(a) Matrix::sparseMatrix(seq_len(n), f$g, x = f$Z[, a], dims = c(n, U))))
    Lf <- tryCatch(t(chol(f$T / s2)), error = function(e) { ev <- eigen(f$T / s2, symmetric = TRUE); ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), q) })
    lam[[length(lam) + 1]] <- kronecker(Matrix::Matrix(Lf, sparse = TRUE), Matrix::Diagonal(U))
  }
  Z <- do.call(cbind, blocks); Lam <- Matrix::bdiag(lam)
  ZL <- Z %*% Lam; A <- Matrix::crossprod(ZL) + Matrix::Diagonal(ncol(Lam))
  e <- y - drop(X %*% g)
  Ai <- Matrix::solve(A)
  u <- drop(as.matrix(Lam %*% (Ai %*% Matrix::crossprod(ZL, e))))
  P <- as.matrix(Lam %*% Ai %*% Matrix::t(Lam)) * s2
  list(u = u, P = P, fitted = drop(X %*% g) + drop(as.matrix(Z %*% u)), s2 = s2)
}

#' Residual files for four-level models
#'
#' The residual files HLM4 writes: `level = 1` gives the level-1 file (the IDs,
#' L1RESID, FITVAL = fixed part plus all empirical Bayes effects, SIGMA, and the
#' variables in the model); `level = 2`, `3` or `4` one row per unit with its IDs, its
#' number of units at the level below (NJKL, NKL, NL), the empirical Bayes residuals
#' EB0, EB1, ... and their posterior variances and covariances PV00, PV10, PV11, ...,
#' followed by the variables in the model measured at that level and above.
#' @param object a four-level fit.
#' @param level 1, 2, 3 or 4.
#' @param compat TRUE to reproduce HLM4 8.2's level-1 file, whose FITVAL leaves out the
#'   fixed effects of level-3 predictors (checked: the difference is exactly those
#'   effects). Defaults to the model's \code{estimation(compat = )} setting.
#' @param ... unused.
#' @details The EB residuals at every level, and the posterior variances at levels 3
#'   and 4, match HLM4's files; HLM4's level-2 PV columns differ by up to about 10\%
#'   from the posterior variance and their formula has not been found.
#' @export
residuals.hlm4_fit <- function(object, level = 2, compat = isTRUE(object$spec$settings$compat), ...) {
  b <- object$build; spec <- object$spec; D <- spec$data; d <- b$d
  pql <- identical(object$method, "PQL")
  # a PQL fit (added Dec 2): the EB effects and posterior variances of the final working
  # model (the data times sqrt(v(mu)), sigma^2 = 1 or the over-dispersion), as HLM2's and
  # HLM3's PQL files; its level-1 file has L1RESID = (y - mu)/v(mu), FITVAL = eta (offset
  # left out) and SIGMA, as HLM2's
  bw <- if (pql) object$working else b
  s2 <- if (pql && !isTRUE(is.finite(object$sigma2))) 1 else object$sigma2
  facs <- list(list(Z = bw$Z2, g = b$g2, T = object$tau2), list(Z = bw$Z3, g = b$g3, T = object$tau3), list(Z = bw$Z4, g = b$g4, T = object$tau4))
  po <- .re_eb(bw$X, bw$y, object$gamma, s2, facs)
  qs <- c(ncol(b$Z2), ncol(b$Z3), ncol(b$Z4)); Us <- c(max(b$g2), max(b$g3), max(b$g4))
  pr <- function(z) unlist(lapply(z, function(e) if (is.list(e)) c(e$preds, pr(e)) else NULL))
  used <- unique(c(spec$outcome, spec$l1$var, pr(spec$l2), pr(spec$l3), pr(spec$l4)))
  vars <- function(levs) unlist(lapply(levs, function(l) intersect(D[[paste0("l", l, "vars")]], used)))
  if (level == 1 && pql) {
    fam <- .family(spec$settings$family)
    nt <- if (is.null(spec$settings$trials)) rep(1, length(b$y)) else d[[spec$settings$trials]]
    off <- if (is.null(spec$settings$exposure)) 0 else log(d[[spec$settings$exposure]])
    eta <- drop(b$X %*% object$gamma) + object$random_part
    mu <- fam$mu(eta + off, nt); v <- fam$v(mu, nt)
    out <- data.frame(L4ID = d[[D$id4]], L3ID = d[[D$id3]], L2ID = d[[D$id2]], L1RESID = (b$y - mu) / v, FITVAL = eta, SIGMA = sqrt(s2))
    for (v in vars(1:4)) out[[toupper(v)]] <- d[[v]]
    return(out)
  }
  if (level == 1) {
    fv <- po$fitted
    if (compat) { k3 <- which(b$st$s > 0); if (length(k3)) fv <- fv - drop(b$X[, k3, drop = FALSE] %*% object$gamma[k3]) }
    out <- data.frame(L4ID = d[[D$id4]], L3ID = d[[D$id3]], L2ID = d[[D$id2]], L1RESID = b$y - fv, FITVAL = fv, SIGMA = sqrt(object$sigma2))
    for (v in vars(1:4)) out[[toupper(v)]] <- d[[v]]
    return(out)
  }
  k <- level - 1; gk <- list(b$g2, b$g3, b$g4)[[k]]; first <- match(seq_len(Us[k]), gk)
  out <- data.frame(L4ID = d[[D$id4]][first])
  if (level <= 3) out$L3ID <- d[[D$id3]][first]
  if (level == 2) out$L2ID <- d[[D$id2]][first]
  below <- if (level == 2) tabulate(b$g2, Us[1]) else if (level == 3) tabulate(b$g3[!duplicated(b$g2)], Us[2]) else tabulate(b$g4[!duplicated(b$g3)], Us[3])
  out[[c("NJKL", "NKL", "NL")[k]]] <- below
  off <- sum((qs * Us)[seq_len(k - 1)]); q <- qs[k]; U <- Us[k]
  idx <- function(a) off + (a - 1) * U + seq_len(U)
  for (a in seq_len(q)) out[[paste0("EB", a - 1)]] <- po$u[idx(a)]
  for (a in seq_len(q)) for (c in seq_len(a)) out[[paste0("PV", a - 1, c - 1)]] <- po$P[cbind(idx(a), idx(c))]
  for (v in vars(level:4)) out[[toupper(v)]] <- d[[v]][first]
  out
}
