# Three-level hierarchical and cross-classified models (HLM's HCM3): level-1 units
# are cross-classified by rows (e.g. students) and columns (e.g. teachers), and the
# columns are nested in clusters (e.g. schools). Rows may change clusters.
#
#   level 1:  Y_ijkl = pi_0jkl + sum_p pi_pjkl a_pijkl + e_ijkl
#   level 2:  pi_pjkl = theta_pl + sum_q (beta_pql + b_pqj) X_qkl + sum_r (gamma_prl + c_prkl) W_rj
#                       + b_p0j + c_p0kl
#   level 3:  each level-2 coefficient (theta, beta, gamma) = delta_0 + sum_s (delta_s + b_sj) Z_sl + d_l
#
# Row effects b ~ N(0, tau_pi), column effects c ~ N(0, tau_beta), cluster effects
# d ~ N(0, tau_gamma). With a cumulative Z-structure (HCM3's "deflection:cumulative")
# the column and cluster effects of earlier records of the same row carry over to
# later ones: the random-effect design for record i of row j sums z(i') e_{unit(i')}
# over records i' <= i of that row (checked on HCM3 8.2: deviances match exactly).
#
# Estimation is full ML. The likelihood is profiled over sigma2 and the fixed
# effects; the random-effect covariance factors are found numerically with a sparse
# Cholesky factorization, so data sets the size of the manual's example are fine.

.h3_key <- function(coef) if (tolower(coef) %in% c("intercept", "intrcpt1", "theta")) "INTRCPT" else toupper(coef)

#' Level-3 (cluster) equation in a three-level cross-classified model (HLM's HCM3)
#'
#' Every level-2 coefficient (the intercept theta of a level-2 equation, and the
#' coefficient of each row or column predictor in it) gets a level-3 equation. By
#' default it has only an intercept and no random effect.
#' @param spec model so far (from [hlm_model_crossed()] with cluster data).
#' @param coef level-1 coefficient: "intercept" or a level-1 predictor.
#' @param l2coef level-2 coefficient in that equation: "intercept" (theta) or a row or
#'   column predictor used in it.
#' @param predictors cluster-level predictors.
#' @param random whether the coefficient varies randomly over clusters (HCM3's randomd).
#' @param predictors_random cluster predictors whose effects vary randomly over rows
#'   (HCM3's `VAR(random)` on a clus: line).
#' @export
level3_crossed <- function(spec, coef = "intercept", l2coef = "intercept", predictors = character(0), random = FALSE,
                           predictors_random = character(0)) {
  if (is.null(spec$data$clus_id)) stop("level3_crossed() needs cluster data: give clusters and cluster_id to hlm_data_crossed()")
  key <- .h3_key(coef); eq <- spec$eq[[key]]; if (is.null(eq)) stop("add ", coef, " with level1_crossed() first")
  k2 <- if (tolower(l2coef) %in% c("intercept", "theta", "intrcpt1")) "THETA" else toupper(l2coef)
  if (k2 != "THETA" && !k2 %in% toupper(c(eq$row, eq$col))) stop(l2coef, " is not a predictor in the level-2 equation for ", coef)
  for (v in predictors) if (!v %in% spec$data$clusvars) stop(v, " is not a cluster variable")
  if (is.null(eq$l3)) eq$l3 <- list()
  eq$l3[[k2]] <- list(preds = predictors, random = random, preds_random = intersect(predictors_random, predictors))
  spec$eq[[key]] <- eq
  spec
}

# level-3 equation for a level-2 term (default: intercept only, fixed)
.h3_l3 <- function(eq, k2) { e <- eq$l3[[k2]]; if (is.null(e)) list(preds = character(0), random = FALSE, preds_random = character(0)) else e }

# level-2 terms of one level-1 coefficient: theta, row predictors (gamma), column predictors (beta)
.h3_terms <- function(eq) {
  t <- data.frame(name = "THETA", var = NA_character_, kind = "theta", stringsAsFactors = FALSE)
  for (v in eq$row) t <- rbind(t, data.frame(name = toupper(v), var = v, kind = "row"))
  for (v in eq$col) t <- rbind(t, data.frame(name = toupper(v), var = v, kind = "col"))
  t
}

.h3_equations <- function(spec) {
  P <- names(spec$eq); Y <- paste0(toupper(spec$outcome), "_ijkl"); G <- .greek()
  t1 <- paste0(G$p, "0jkl")
  for (i in seq_len(nrow(spec$l1))) t1 <- c(t1, paste0(G$p, i, "jkl*", toupper(spec$l1$var[i]), "_ijkl"))
  out <- c("Level-1 model", paste0("    ", Y, " = ", paste(t1, collapse = " + "), " + e_ijkl"),
           "Level-2 model (j = row, k = column, l = cluster)")
  l3 <- character(0)
  for (p in seq_along(P) - 1) {
    eq <- spec$eq[[P[p + 1]]]; tm <- .h3_terms(eq); rhs <- character(0); ir <- 0; ic <- 0
    for (t in seq_len(nrow(tm))) {
      if (tm$kind[t] == "theta") { lhs <- paste0("\u03b8", p, "l"); rhs <- lhs }
      else if (tm$kind[t] == "row") { ir <- ir + 1; lhs <- paste0(G$g, p, ir, "l")
        rhs <- c(rhs, paste0("(", lhs, if (tm$var[t] %in% eq$row_pr) paste0(" + c", p, ir, "kl"), ")*", tm$name[t], "_j")) }
      else { ic <- ic + 1; lhs <- paste0(G$b, p, ic, "l")
        rhs <- c(rhs, paste0("(", lhs, if (tm$var[t] %in% eq$col_pr) paste0(" + b", p, ic, "j"), ")*", tm$name[t], "_kl")) }
      e3 <- .h3_l3(eq, tm$name[t]); r3 <- "\u03b4_0"
      for (s in seq_along(e3$preds)) r3 <- c(r3, paste0(if (e3$preds[s] %in% e3$preds_random) "(\u03b4_s + b_sj)" else "\u03b4_s", "*", toupper(e3$preds[s]), "_l"))
      if (e3$random) r3 <- c(r3, "d_l")
      l3 <- c(l3, paste0("    ", lhs, " = ", paste(r3, collapse = " + ")))
    }
    if (eq$row_random) rhs <- c(rhs, paste0("b", p, "0j"))
    if (eq$col_random) rhs <- c(rhs, paste0("c", p, "0kl"))
    out <- c(out, paste0("    ", G$p, p, "jkl = ", paste(rhs, collapse = " + ")))
  }
  c(out, "Level-3 model", l3)
}

# random-effect design for one factor: covariates (n x q), unit index; cumulative sums
# over earlier records of the same row (in `ord` order) when cum = TRUE
.h3_zfac <- function(cov, u, U, rid, ord, cum) {
  n <- length(u); q <- ncol(cov)
  if (!q) return(Matrix::Matrix(0, n, 0, sparse = TRUE))
  if (!cum) {
    return(do.call(cbind, lapply(seq_len(q), function(a) Matrix::sparseMatrix(seq_len(n), u, x = cov[, a], dims = c(n, U)))))
  }
  # pairs (i, i') with i' at or before i in the same row
  ii <- integer(0); jj <- integer(0)
  for (r in split(seq_len(n), rid)) { r <- r[order(ord[r])]; k <- length(r)
    m <- outer(seq_len(k), seq_len(k), ">="); ii <- c(ii, r[row(m)[m]]); jj <- c(jj, r[col(m)[m]]) }
  do.call(cbind, lapply(seq_len(q), function(a) Matrix::sparseMatrix(ii, u[jj], x = cov[jj, a], dims = c(n, U))))
}

.h3_build <- function(spec) {
  D <- spec$data; P <- names(spec$eq)
  d <- D$l1
  vars <- unique(c(spec$outcome, spec$l1$var, unlist(lapply(spec$eq, function(e) c(e$row, e$col, unlist(lapply(e$l3, `[[`, "preds")))))))
  d <- d[stats::complete.cases(d[, vars, drop = FALSE]), , drop = FALSE]
  n <- nrow(d); y <- d[[spec$outcome]]
  x1 <- list(INTRCPT = rep(1, n))
  for (i in seq_len(nrow(spec$l1))) { v <- spec$l1$var[i]; x1[[toupper(v)]] <- if (spec$l1$center[i] == "grand") d[[v]] - mean(d[[v]]) else d[[v]] }
  rid <- match(d[[D$row_id]], unique(d[[D$row_id]])); cid <- match(d[[D$col_id]], unique(d[[D$col_id]]))
  lid <- match(d[[D$clus_id]], unique(d[[D$clus_id]]))
  X <- NULL; lab <- character(0); info <- NULL
  zr <- list(); zc <- list(); zd <- list()
  G <- .greek()
  for (p in seq_along(P) - 1) {
    pp <- P[p + 1]; eq <- spec$eq[[pp]]; x <- x1[[pp]]; tm <- .h3_terms(eq)
    if (eq$row_random) zr[[paste0(pp, "/THETA")]] <- x
    if (eq$col_random) zc[[paste0(pp, "/THETA")]] <- x
    for (t in seq_len(nrow(tm))) {
      w <- if (tm$kind[t] == "theta") x else x * d[[tm$var[t]]]
      e3 <- .h3_l3(eq, tm$name[t]); nd <- 1 + length(e3$preds)
      X <- cbind(X, w); lab <- c(lab, paste0(pp, "/", tm$name[t], "/INTRCPT"))
      for (s in e3$preds) { X <- cbind(X, w * d[[s]]); lab <- c(lab, paste0(pp, "/", tm$name[t], "/", toupper(s))) }
      info <- rbind(info, data.frame(p = pp, term = tm$name[t], kind = tm$kind[t], l3pred = c("INTRCPT", toupper(e3$preds)),
                                     random_d = e3$random,
                                     over_rows = if (tm$kind[t] == "theta") eq$row_random else tm$kind[t] == "col" && tm$var[t] %in% eq$col_pr,
                                     over_cols = if (tm$kind[t] == "theta") eq$col_random else tm$kind[t] == "row" && tm$var[t] %in% eq$row_pr,
                                     nd = nd, stringsAsFactors = FALSE))
      if (tm$kind[t] == "col" && tm$var[t] %in% eq$col_pr) zr[[paste0(pp, "/", tm$name[t])]] <- w
      if (tm$kind[t] == "row" && tm$var[t] %in% eq$row_pr) zc[[paste0(pp, "/", tm$name[t])]] <- w
      for (s in e3$preds_random) zr[[paste0(pp, "/", tm$name[t], "/", toupper(s))]] <- w * d[[s]]
      if (e3$random) zd[[paste0(pp, "/", tm$name[t])]] <- w
    }
  }
  colnames(X) <- lab
  # HLM's order: within each level-1 coefficient, theta first
  ordz <- function(z) { if (!length(z)) return(z); k <- match(sub("/.*", "", names(z)), P); z[order(k, !grepl("/THETA$", names(z)))] }
  zr <- ordz(zr); zc <- ordz(zc); zd <- ordz(zd)
  list(d = d, y = y, X = X, info = info, rid = rid, cid = cid, lid = lid, R = max(rid), C = max(cid), L = max(lid), n = n,
       zr = zr, zc = zc, zd = zd)
}

# HCM3 accumulates cluster effects only when rows change clusters ("cumulative across columns
# and clusters"); with each row in one cluster (data design "(row by column) within clusters") only
# column effects accumulate ("cumulative across columns"; SSI's growth example, deviance 70731.119)
.h3_cum_clus <- function(b) any(tapply(b$lid, b$rid, function(x) length(unique(x)) > 1))

.h3_fit <- function(b, cumulative, ord, diagonal) {
  m <- function(z) if (length(z)) do.call(cbind, z) else matrix(0, b$n, 0)
  facs <- list(row = list(Z = .h3_zfac(m(b$zr), b$rid, b$R, b$rid, ord, FALSE), q = length(b$zr), U = b$R),
               col = list(Z = .h3_zfac(m(b$zc), b$cid, b$C, b$rid, ord, cumulative), q = length(b$zc), U = b$C),
               clus = list(Z = .h3_zfac(m(b$zd), b$lid, b$L, b$rid, ord, cumulative && .h3_cum_clus(b)), q = length(b$zd), U = b$L))
  .xc_fit(b$y, b$X, facs, c("row" %in% diagonal, "col" %in% diagonal, "cluster" %in% diagonal))
}

# ML fit of y = X g + sum_f Z_f u_f + e with u_f ~ N(0, T_f (x) I_Uf) for crossed or nested
# factors f (sparse Cholesky; sigma2 and g profiled out)
.xc_fit <- function(y, X, facs, dg, fix_s2 = FALSE, th0 = NULL, newton_only = FALSE) {
  Z <- do.call(cbind, lapply(facs, `[[`, "Z")); n <- length(y)
  ZZ <- Matrix::crossprod(Z); ZX <- Matrix::crossprod(Z, X); Zy <- Matrix::crossprod(Z, y)
  XX <- crossprod(X); Xy <- crossprod(X, y); yy <- sum(y^2)
  qs <- vapply(facs, `[[`, 1, "q"); Us <- vapply(facs, `[[`, 1, "U"); nth <- mapply(.ntheta, qs, dg)
  Lam <- function(th) { o <- 0; bl <- list(); Ls <- list()
    for (f in seq_along(facs)) { L <- .theta_to_L(th[o + seq_len(nth[f])], qs[f], dg[f]); o <- o + nth[f]; Ls[[f]] <- L
      bl[[f]] <- if (qs[f]) kronecker(Matrix::Matrix(L, sparse = TRUE), Matrix::Diagonal(Us[f])) else Matrix::Matrix(0, 0, 0, sparse = TRUE) }
    list(L = Matrix::bdiag(bl), Ls = Ls) }
  ch <- NULL
  prof <- function(th, detail = FALSE) {
    l <- Lam(th); A <- Matrix::forceSymmetric(Matrix::crossprod(l$L, ZZ %*% l$L))
    ch <<- tryCatch(if (is.null(ch)) Matrix::Cholesky(A, LDL = FALSE, Imult = 1, perm = TRUE) else Matrix::update(ch, A, mult = 1),
                    error = function(e) NULL)
    if (is.null(ch)) return(1e100)
    sl <- function(B) Matrix::solve(ch, Matrix::solve(ch, Matrix::crossprod(l$L, B), system = "P"), system = "L")
    W1 <- sl(ZX); w2 <- sl(Zy)
    XMX <- as.matrix(XX - Matrix::crossprod(W1)); XMy <- drop(as.matrix(Xy - Matrix::crossprod(W1, w2))); yMy <- yy - sum(w2^2)
    Rx <- tryCatch(chol(XMX), error = function(e) NULL); if (is.null(Rx)) return(1e100)
    g <- backsolve(Rx, backsolve(Rx, XMy, transpose = TRUE)); qf <- yMy - sum(g * XMy); s2 <- if (fix_s2) 1 else qf / n
    if (!is.finite(s2) || s2 <= 0) return(1e100)
    ldA <- 2 * as.numeric(Matrix::determinant(ch, sqrt = TRUE)$modulus)
    dev <- if (fix_s2) n * log(2 * pi) + ldA + qf else n * log(2 * pi * s2) + ldA + n
    if (!detail) return(dev)
    v <- Matrix::solve(ch, Matrix::crossprod(l$L, Zy - ZX %*% g), system = "A")
    list(dev = dev, gamma = g, s2 = s2, V = s2 * chol2inv(Rx), T = lapply(l$Ls, function(L) s2 * tcrossprod(L)),
         u = drop(as.matrix(l$L %*% v)), Lam = l$L, ch = ch, Z = Z)
  }
  warm <- !is.null(th0)
  if (newton_only && warm && length(th0)) {
    # (PQL once the fixed effects change by less than 1e-4: Newton steps from the previous
    # estimates, which stay put at the noise floor, as the HLMSteps engine's search)
    pn <- .newton_polish(th0, prof, skip_tiny = TRUE)
    out <- prof(pn$par, TRUE); out$npar_tau <- sum(nth); out$facs <- facs; out$th <- pn$par
    out$iter <- list(kind = "search", iterations = 0, newton = pn$iterations); return(out)
  }
  if (!warm) th0 <- unlist(lapply(seq_along(facs), function(f) { q <- qs[f]; if (!q) return(numeric(0)); I <- diag(0.5, q); if (dg[f]) diag(I) else I[lower.tri(I, TRUE)] }))
  best <- NULL
  for (sc in if (warm) 1 else c(1, 0.2, 2)) {
    r <- .nlminb_guarded(th0 * sc, prof, control = list(rel.tol = 1e-12, eval.max = 5000, iter.max = 3000))
    if (is.null(best) || r$objective < best$objective) best <- r
  }
  par <- best$par
  if (!warm) { r2 <- stats::optim(best$par, prof, method = "BFGS", control = list(reltol = 1e-14, maxit = 3000)); if (r2$value < best$objective) par <- r2$par }
  # (Newton steps finish the search, as the HLMSteps engine's does; Dec 4, 2026)
  pn <- if (length(par)) .newton_polish(par, prof) else list(par = par, iterations = 0L); par <- pn$par
  out <- prof(par, TRUE); out$npar_tau <- sum(nth); out$facs <- facs; out$th <- par
  out$iter <- .iter_opt(best, if (!warm) r2, starts = if (warm) 1 else 3, newton = pn$iterations, evaluations = NA)
  out
}

# HCM3's approximate d.f. (found from 15 HCM3 8.2 runs):
#  - coefficients random over clusters: L - (cluster predictors) - 1 for theta equations,
#    L - (cluster predictors) for row- and column-predictor equations, for every delta;
#  - otherwise the intercept delta of a coefficient that varies over rows only gets
#    R - q_row - L q_clus, over columns only C - L q_clus - 1, and of any other
#    equation (fixed, or random over both rows and columns)
#    N - R q_row - C q_col - L q_clus - n_fix, with n_fix the number of such "other"
#    equations. Cluster-predictor deltas in equations not random over clusters get
#    N - n_fix (HCM3 marks their p-values as rough).
.h3_df <- function(b) {
  I <- b$info; N <- b$n; R <- b$R; C <- b$C; L <- b$L
  qr <- length(b$zr); qc <- length(b$zc); qd <- length(b$zd)
  first <- !duplicated(paste(I$p, I$term))
  rows_only <- I$over_rows & !I$over_cols; cols_only <- I$over_cols & !I$over_rows
  other <- !I$random_d & !rows_only & !cols_only
  n_fix <- sum(first & other)
  vapply(seq_len(nrow(I)), function(i) {
    if (I$random_d[i]) return(L - (I$nd[i] - 1) - (I$kind[i] == "theta"))
    if (I$l3pred[i] != "INTRCPT") return(N - n_fix)
    if (rows_only[i]) return(R - qr - L * qd)
    if (cols_only[i]) return(C - L * qd - 1)
    N - R * qr - C * qc - L * qd - n_fix
  }, 1)
}

.run_hcm3 <- function(spec, cumulative = FALSE, time = NULL, diagonal = character(0)) {
  b <- .h3_build(spec)
  ord <- if (is.null(time)) seq_len(b$n) else b$d[[time]]
  nn <- .nonnormal(spec)
  f <- if (nn) { m <- function(z) if (length(z)) do.call(cbind, z) else matrix(0, b$n, 0)
    facs <- list(row = list(Z = .h3_zfac(m(b$zr), b$rid, b$R, b$rid, ord, FALSE), q = length(b$zr), U = b$R),
                 col = list(Z = .h3_zfac(m(b$zc), b$cid, b$C, b$rid, ord, cumulative), q = length(b$zc), U = b$C),
                 clus = list(Z = .h3_zfac(m(b$zd), b$lid, b$L, b$rid, ord, cumulative && .h3_cum_clus(b)), q = length(b$zd), U = b$L))
    .pql_xc(spec, b, facs, c("row" %in% diagonal, "col" %in% diagonal, "cluster" %in% diagonal)) } else .h3_fit(b, cumulative, ord, diagonal)
  lab <- colnames(b$X); g <- stats::setNames(drop(f$gamma), lab); V <- f$V; dimnames(V) <- list(lab, lab)
  nm <- function(z) names(z)
  Tr <- f$T[[1]]; Tc <- f$T[[2]]; Td <- f$T[[3]]
  dimnames(Tr) <- list(nm(b$zr), nm(b$zr)); dimnames(Tc) <- list(nm(b$zc), nm(b$zc)); dimnames(Td) <- list(nm(b$zd), nm(b$zd))
  df <- stats::setNames(.h3_df(b), lab)
  fit <- structure(list(spec = spec, gamma = g, vcov = V, sigma2 = f$s2, tau_row = Tr, tau_col = Tc, tau_clus = Td,
                 deviance = f$dev, df = df, n = b$n, rows = b$R, cols = b$C, clusters = b$L, method = "ML",
                 cumulative = cumulative, cumulative_clusters = cumulative && .h3_cum_clus(b), info = b$info, npar = length(g) + 1 + f$npar_tau, build = b, fin = f),
            class = c("hlm_hcm3_fit", "hlm_crossed_fit"))
  fit$iter_info <- f$iter
  if (nn) fit <- .nn_finish(fit, spec, f) else fit$chisq <- tryCatch(.h3_chisq(fit), error = function(e) NULL)
  fit
}

.nonnormal <- function(spec) !is.null(spec$settings$family) && spec$settings$family %in% c("bernoulli", "binomial", "poisson")
.nn_finish <- function(fit, spec, f) {
  fit$method <- "PQL"; fit$family <- spec$settings$family; fit$deviance <- NA; fit$npar <- NA
  fit$sigma2 <- if (f$od) f$s2 else NA; fit$iterations <- f$iterations; fit$converged <- f$converged
  fit$chisq <- NULL; fit
}

#' @export
print.hlm_hcm3_fit <- function(x, ...) {
  G <- .greek()
  cat("Three-level cross-classified model (as in HLM's HCM3), full maximum likelihood\n")
  cat("Z-structure:", if (!x$cumulative) "independent" else if (isTRUE(x$cumulative_clusters)) "cumulative across columns and clusters" else "cumulative across columns", "\n")
  cat("Level-1 units:", x$n, "  Row units:", x$rows, "  Column units:", x$cols, "  Clusters:", x$clusters, "\n\n")
  cat(.h3_equations(x$spec), sep = "\n")
  if (isTRUE(x$method == "PQL")) cat(x$family, "outcome, unit-specific model, full PQL\n")
  if (is.numeric(x$sigma2) && !is.na(x$sigma2)) cat("\n", G$s, " = ", formatC(x$sigma2, format = "f", digits = 5), "\n", sep = "")
  pr <- function(Tm, nm) { if (!length(Tm)) return(); cat("\n", nm, "\n", sep = ""); for (i in seq_len(nrow(Tm)))
    cat(sprintf("  %-24s", rownames(Tm)[i]), paste(formatC(Tm[i, ], format = "f", digits = 5, width = 12), collapse = ""), "\n", sep = "") }
  pr(x$tau_row, paste0(G$t, G$p, " (rows, b)")); pr(x$tau_col, paste0(G$t, G$b, " (columns, c)")); pr(x$tau_clus, paste0(G$t, G$g, " (clusters, d)"))
  if (!is.na(x$deviance)) cat("\nDeviance =", formatC(x$deviance, format = "f", digits = 6), "\nNumber of estimated parameters =", x$npar, "\n\n") else cat("\n")
  se <- sqrt(diag(x$vcov)); z <- x$gamma / se
  cat(sprintf("%-28s %12s %12s %9s %8s %8s\n", "Fixed effect", "Coefficient", "SE", "t-ratio", "d.f.", "p-value"))
  for (i in seq_along(x$gamma)) cat(sprintf("%s %12s %12s %9.3f %8d %8s\n", format(names(x$gamma)[i], width = 28), .fmt(x$gamma[i]), .fmt(se[i]), z[i], as.integer(x$df[i]), .fmt_p(p_t(z[i], x$df[i]))))
  ch <- x$chisq
  if (!is.null(ch)) {
    tb <- function(title, Tm, chi, df) {
      if (!nrow(Tm)) return()
      cat("\n", title, "\n", sep = "")
      if (is.null(chi)) { cat("  The chi-squares are not computable (the column estimates can't be computed).\n"); return() }
      cat(sprintf("  %-28s %12s %6s %12s %8s\n", "Random effect", "Variance", "d.f.", "Chi-square", "p-value"))
      for (k in seq_along(chi)) cat(sprintf("  %-28s %12s %6d %12.5f %8s\n", names(chi)[k], .fmt(diag(Tm)[k], 5), as.integer(df[k]), chi[k], .fmt_p(p_chisq(chi[k], df[k])))) }
    tb("Row variance components", x$tau_row, ch$row, ch$row_df)
    if (!is.null(ch$n_rows_used) && ch$n_rows_used < x$rows) cat("  (based on the", ch$n_rows_used, "of", x$rows, "rows with sufficient data)\n")
    tb("Column variance components", x$tau_col, ch$col, ch$col_df)
    tb("Cluster variance components", x$tau_clus, ch$cluster, ch$cluster_df)
  }
  .print_boundary(x)
  invisible(x)
}


# PQL for a model fitted by .xc_fit (HLM4, HCM3, HLMHCM with a Bernoulli, binomial or
# Poisson outcome): each macro iteration fits the linear model to the working variate
# z = eta + (y - mu)/v(mu) with level-1 precision v(mu) (sigma^2 = 1, or estimated with
# over-dispersion) by full ML, as HLM2 and HLM3 do.
.pql_xc <- function(spec, b, facs, dg, y_in_eta = FALSE) {
  # y_in_eta: HLMHCM 8.2's slip. Its macro iteration starts the linear predictor from a
  # copy of the outcome (fcn 0x420cb0 copies the y column into the array it then adds
  # X theta and the EB terms to), so it uses eta = y + X theta + Z u.
  fam <- .family(spec$settings$family); n <- length(b$y)
  nt <- if (is.null(spec$settings$trials)) rep(1, n) else b$d[[spec$settings$trials]]
  off <- if (is.null(spec$settings$exposure)) rep(0, n) else log(b$d[[spec$settings$exposure]])
  od <- isTRUE(spec$settings$overdispersion)
  Zu <- do.call(cbind, lapply(facs, `[[`, "Z"))
  if (ncol(Zu) == 0) stop("the model has no random effects")
  g <- if (fam$link == "log") stats::glm.fit(b$X, b$y, offset = off, family = stats::poisson())$coefficients else
    stats::glm.fit(b$X, b$y / nt, weights = nt, offset = off, family = stats::binomial())$coefficients
  rp <- rep(0, n); th <- NULL; micro <- 0; ch <- Inf
  for (it in 1:500) {
    eta <- drop(b$X %*% g) + off + rp + if (y_in_eta) b$y else 0
    mu <- fam$mu(eta, nt); w <- fam$v(mu, nt); z <- eta - off + (b$y - mu) / w; sw <- sqrt(w)
    dv <- "the PQL iterations diverge, as HLMHCM 8.2's do here (compat = TRUE reproduces its slip of adding the outcome to the linear predictor)"
    if (y_in_eta && getOption("hlmsteps.debug", FALSE)) message(it, " ", paste(signif(g, 4), collapse = " "), " maxw ", signif(max(w), 4), " maxz ", signif(max(abs(z)), 4))
    if (y_in_eta && (any(!is.finite(z)) || max(abs(g)) > 50 || max(w) > 1e10)) stop(dv)
    fw <- lapply(facs, function(f) { f$Z <- Matrix::Diagonal(x = sw) %*% f$Z; f })
    fin <- if (y_in_eta) tryCatch(suppressWarnings(.xc_fit(z * sw, b$X * sw, fw, dg, fix_s2 = !od, th0 = th, newton_only = it > 1 && ch < 1e-4)), error = function(e) stop(dv, call. = FALSE)) else
      .xc_fit(z * sw, b$X * sw, fw, dg, fix_s2 = !od, th0 = th, newton_only = it > 1 && ch < 1e-4)
    th <- fin$th; gnew <- drop(fin$gamma); rp <- drop(as.matrix(Zu %*% fin$u))
    micro <- micro + .or(fin$iter$iterations, 0) + .or(fin$iter$check, 0) + .or(fin$iter$newton, 0)
    ch <- max(abs(gnew - g)); g <- gnew
    if (it > 1 && ch < 1e-10) break
  }
  # robust (sandwich) standard errors over the highest-level units are not computed here
  fin$iter <- .iter_pql(it, micro); fin$iterations <- it; fin$converged <- it < 500; fin$w <- w; fin$z <- z; fin$rp <- rp; fin$od <- od
  fin
}
