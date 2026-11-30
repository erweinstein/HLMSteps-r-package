# Multivariate "V-known" analysis (Raudenbush & Bryk, 2002, ch. 7): each unit j
# supplies Q estimates and their known Q x Q sampling covariance matrix V_j, as in a
# multivariate meta-analysis. The model is
#   level 1:  d_j = beta_j + e_j,                  e_j ~ N(0, V_j), V_j known
#   level 2:  beta_qj = W_qj' gamma_q + u_qj,     u_j ~ N(0, T)
# combined:   d_j = X_j gamma + u_j + e_j,         Var(d_j) = V_j + T.
# HLM 8.2 offers this only through its old V-known MDM step (hlm2 run from a console),
# which makes the MDM file but then can't open it ("Out of memory. Please run a smaller
# problem", for Q = 1 and Q = 2 alike; checked Nov 28), and its window program refuses
# V-known models; known_variance() covers the Q = 1 case HLM does run.

#' Multivariate analysis with known sampling covariances ("V-known")
#'
#' Fits the V-known model of Raudenbush and Bryk (2002, chapter 7) for Q
#' estimates per unit with known sampling covariance matrices (a multivariate
#' meta-analysis), by restricted (default) or full maximum likelihood.
#' @param data a data frame with one row per unit.
#' @param estimates the names of the Q columns holding the estimates.
#' @param V the names of the Q(Q + 1)/2 columns holding each unit's sampling
#'   variances and covariances, in lower-triangle order by rows (v11, v21, v22,
#'   v31, v32, v33, ...), the order of HLM's V-known input files.
#' @param predictors the unit-level predictors of each estimate: a list named by
#'   the estimates (or a single character vector, used for all of them).
#' @param random the estimates whose true values vary over units (default: all);
#'   the others get no random effect.
#' @param method "REML" or "ML".
#' @param id optional name of an ID column (kept in the empirical Bayes table).
#' @return an object of class `hlm_vknown`: `gamma`, `vcov` and `vcov_robust`,
#'   `tau` (with `se_tau`), `deviance`, `npar`, `chisq` (each estimate's
#'   homogeneity statistic, sum over units of (d_qj - fitted)^2 / v_qq,j, as HLM's
#'   for one estimate, and the multivariate Cochran's Q), `reliability`, `eb`
#'   (empirical Bayes estimates of the true values) and the inputs.
#' @references Raudenbush, S. W., & Bryk, A. S. (2002). *Hierarchical linear
#'   models: Applications and data analysis methods* (2nd ed.). Sage.
#' @export
vknown_mv <- function(data, estimates, V, predictors = list(), random = estimates, method = c("REML", "ML"), id = NULL) {
  method <- match.arg(method)
  data <- as.data.frame(data)
  Q <- length(estimates)
  if (length(V) != Q * (Q + 1) / 2) stop("give Q(Q + 1)/2 = ", Q * (Q + 1) / 2, " variance and covariance columns for ", Q, " estimates")
  if (is.character(predictors)) predictors <- stats::setNames(rep(list(predictors), Q), estimates)
  for (v in c(estimates, V, unlist(predictors), id)) if (!v %in% names(data)) stop("'", v, "' is not a column of the data")
  if (!all(random %in% estimates)) stop("random must name some of the estimates")
  used <- unique(c(estimates, V, unlist(predictors)))
  keep <- stats::complete.cases(data[, used, drop = FALSE])
  if (any(!keep)) data <- data[keep, , drop = FALSE]
  J <- nrow(data)
  # the design: one block of [1, W_q] per estimate
  lab <- character(0); cols <- list()
  for (q in seq_len(Q)) {
    pq <- as.character(unlist(predictors[[estimates[q]]]))
    lab <- c(lab, paste0(estimates[q], ":", c("INTRCPT", pq)))
    cols[[q]] <- c("1", pq)
  }
  p <- length(lab)
  Xj <- lapply(seq_len(J), function(j) {
    X <- matrix(0, Q, p); k <- 0
    for (q in seq_len(Q)) { w <- c(1, unlist(data[j, cols[[q]][-1]])); X[q, k + seq_along(w)] <- w; k <- k + length(w) }
    X
  })
  yj <- lapply(seq_len(J), function(j) unlist(data[j, estimates], use.names = FALSE))
  low <- which(lower.tri(diag(Q), diag = TRUE), arr.ind = TRUE); low <- low[order(low[, 1], low[, 2]), , drop = FALSE]
  Vj <- lapply(seq_len(J), function(j) {
    M <- matrix(0, Q, Q); M[low] <- unlist(data[j, V]); M[upper.tri(M)] <- t(M)[upper.tri(M)]; M
  })
  for (j in seq_len(J)) if (min(eigen(Vj[[j]], symmetric = TRUE, only.values = TRUE)$values) <= 0)
    stop("unit ", j, "'s sampling covariance matrix is not positive definite")
  r <- match(random, estimates); qr <- length(r)
  # T = L L' on the random estimates (Cholesky with log diagonal)
  unpack <- function(th) {
    L <- matrix(0, qr, qr); L[lower.tri(L, diag = TRUE)] <- th; diag(L) <- exp(diag(L))
    Tm <- matrix(0, Q, Q); Tm[r, r] <- L %*% t(L); Tm
  }
  gls <- function(Tm) {
    A <- matrix(0, p, p); b <- numeric(p); ld <- 0; Si <- vector("list", J)
    for (j in seq_len(J)) {
      S <- Vj[[j]] + Tm; ch <- chol(S); ld <- ld + 2 * sum(log(diag(ch)))
      Si[[j]] <- chol2inv(ch); XS <- crossprod(Xj[[j]], Si[[j]])
      A <- A + XS %*% Xj[[j]]; b <- b + XS %*% yj[[j]]
    }
    g <- drop(solve(A, b))
    rss <- sum(vapply(seq_len(J), function(j) { e <- yj[[j]] - drop(Xj[[j]] %*% g); drop(crossprod(e, Si[[j]] %*% e)) }, 0))
    list(g = g, A = A, Si = Si, ld = ld, rss = rss)
  }
  dev <- function(th) {
    z <- tryCatch(gls(unpack(th)), error = function(e) NULL)
    if (is.null(z)) return(1e100)
    d <- z$ld + z$rss + J * Q * log(2 * pi)
    if (method == "REML") d <- d + as.numeric(determinant(z$A)$modulus) - p * log(2 * pi)
    d
  }
  # start: T from the spread of the estimates beyond their sampling variances
  ybar <- do.call(rbind, yj)
  s0 <- pmax(apply(ybar, 2, stats::var) - colMeans(do.call(rbind, lapply(Vj, diag))), 0.01 * apply(ybar, 2, stats::var))
  th0 <- { m <- diag(log(sqrt(s0[r])), qr); m[lower.tri(m, diag = TRUE)] }
  op <- stats::optim(th0, dev, method = "BFGS", control = list(maxit = 2000, reltol = 1e-14))
  op <- if (length(th0) == 1) { o <- stats::optimize(dev, op$par + c(-3, 3), tol = 1e-12); list(par = o$minimum, value = o$objective) } else
    stats::optim(op$par, dev, method = "Nelder-Mead", control = list(maxit = 4000, reltol = 1e-14))
  op <- stats::optim(op$par, dev, method = "BFGS", control = list(maxit = 2000, reltol = 1e-15))
  Tm <- unpack(op$par); z <- gls(Tm)
  vc <- solve(z$A)
  # robust (sandwich) variance of gamma, clustered by unit
  M <- matrix(0, p, p)
  for (j in seq_len(J)) { e <- yj[[j]] - drop(Xj[[j]] %*% z$g); s <- crossprod(Xj[[j]], z$Si[[j]] %*% e); M <- M + s %*% t(s) }
  vcr <- vc %*% M %*% vc
  names(z$g) <- lab; dimnames(vc) <- dimnames(vcr) <- list(lab, lab)
  # SEs of the elements of T: inverse of half the Hessian of the deviance in the unique elements of T
  tidx <- which(lower.tri(diag(qr), diag = TRUE), arr.ind = TRUE)
  tvec <- function(Tr) Tr[tidx]
  dev_t <- function(tv) {
    Tr <- matrix(0, qr, qr); Tr[tidx] <- tv; Tr[upper.tri(Tr)] <- t(Tr)[upper.tri(Tr)]
    Tf <- matrix(0, Q, Q); Tf[r, r] <- Tr
    zz <- tryCatch(gls(Tf), error = function(e) NULL); if (is.null(zz)) return(NA_real_)
    d <- zz$ld + zz$rss; if (method == "REML") d <- d + as.numeric(determinant(zz$A)$modulus); d
  }
  H <- tryCatch(stats::optimHess(tvec(Tm[r, r, drop = FALSE]), dev_t), error = function(e) NULL)
  se_t <- if (!is.null(H)) { iv <- tryCatch(solve(H / 2), error = function(e) NULL); if (!is.null(iv)) sqrt(pmax(diag(iv), 0)) }
  Tr <- Tm[r, r, drop = FALSE]; dimnames(Tr) <- list(estimates[r], estimates[r])
  set <- if (!is.null(se_t)) { m <- matrix(NA_real_, qr, qr); m[tidx] <- se_t; m[upper.tri(m)] <- t(m)[upper.tri(m)]; dimnames(m) <- dimnames(Tr); m }
  # homogeneity: each estimate's sum of squared standardized residuals, and the multivariate one
  res <- lapply(seq_len(J), function(j) yj[[j]] - drop(Xj[[j]] %*% z$g))
  pq <- vapply(seq_len(Q), function(q) length(cols[[q]]), 0)
  chi_q <- vapply(seq_len(Q), function(q) sum(vapply(seq_len(J), function(j) res[[j]][q]^2 / Vj[[j]][q, q], 0)), 0)
  # (the multivariate one is Cochran's Q: at the estimates weighted by the V_j alone, T = 0)
  z0 <- gls(matrix(0, Q, Q)); chi_mv <- z0$rss
  chisq <- data.frame(estimate = c(estimates, "all (multivariate)"), chisq = c(chi_q, chi_mv), df = c(J - pq, J * Q - p))
  chisq$p <- stats::pchisq(chisq$chisq, chisq$df, lower.tail = FALSE)
  rel <- vapply(seq_len(Q), function(q) mean(vapply(seq_len(J), function(j) Tm[q, q] / (Tm[q, q] + Vj[[j]][q, q]), 0)), 0)
  names(rel) <- estimates
  # empirical Bayes estimates of the true values: X g + T S^-1 (d - X g)
  eb <- do.call(rbind, lapply(seq_len(J), function(j) drop(Xj[[j]] %*% z$g + Tm %*% z$Si[[j]] %*% res[[j]])))
  colnames(eb) <- paste0("EB_", estimates); eb <- as.data.frame(eb)
  if (!is.null(id)) eb <- cbind(stats::setNames(data[id], id), eb)
  npar <- (if (method == "ML") p else 0) + qr * (qr + 1) / 2
  # d.f. of each fixed effect: units minus the fixed effects in that estimate's equation (HLM's level-2 rule)
  dfs <- stats::setNames(rep(J - pq, pq), lab)
  structure(list(gamma = z$g, vcov = vc, vcov_robust = vcr, tau = Tr, se_tau = set, deviance = op$value, npar = npar,
                 method = method, df = dfs, J = J, Q = Q, estimates = estimates, predictors = predictors, random = random,
                 chisq = chisq, reliability = rel, eb = eb, n_deleted = sum(!keep), converged = op$convergence == 0),
            class = "hlm_vknown")
}

#' @export
print.hlm_vknown <- function(x, ...) {
  cat("Multivariate V-known analysis (known sampling covariances),",
      if (x$method == "REML") "restricted maximum likelihood" else "full maximum likelihood", "\n")
  cat(sprintf("%d units, %d estimates each%s\n\n", x$J, x$Q, if (x$n_deleted) sprintf(" (%d units with missing values left out)", x$n_deleted) else ""))
  se <- sqrt(diag(x$vcov)); ser <- sqrt(diag(x$vcov_robust))
  tab <- data.frame(coefficient = x$gamma, se = se, t = x$gamma / se, df = x$df, p = 2 * stats::pt(-abs(x$gamma / se), x$df), se_robust = ser)
  cat("Fixed effects\n"); print(round(tab, 6)); cat("\n")
  cat("Variance components (tau)\n"); print(round(x$tau, 6))
  if (!is.null(x$se_tau)) { cat("Standard errors of tau\n"); print(round(x$se_tau, 6)) }
  cat("\nReliabilities:", paste(sprintf("%s %.3f", names(x$reliability), x$reliability), collapse = ", "), "\n\n")
  cat("Homogeneity tests\n"); print(x$chisq, row.names = FALSE, digits = 6)
  cat(sprintf("\nDeviance = %.6f; number of estimated parameters = %d\n", x$deviance, as.integer(x$npar)))
  invisible(x)
}
