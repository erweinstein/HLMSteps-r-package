# Multivariate models for repeated measures with incomplete data (HLM's HMLM
# and HMLM2 modules; manual chapters 9-10).
#
# Each level-2 unit (person) has up to T occasions; occasion t is identified
# by an indicator or an occasion variable. The complete-data covariance of the
# T outcomes, Delta, is either unrestricted or implied by random effects plus
# a level-1 structure:
#   homogeneous:   Delta = A tau A' + sigma^2 I
#   heterogeneous: Delta = A tau A' + diag(sigma_t^2)
#   log-linear:    Delta = A tau A' + diag(exp(C alpha))
#   AR(1):         Delta = A tau A' + sigma^2 rho^|t - t'|
# Each person's observed outcomes have covariance Delta[o, o] for the observed
# occasions o. In HMLM2 persons are nested in level-3 units, whose random
# effects add Z3 T3 Z3' across the persons of a unit. Full ML throughout.

#' Level-1 covariance structure for repeated measures (HMLM, HMLM2)
#'
#' Turns a two-level model into HLM's HMLM model, or a three-level model into
#' HMLM2: the repeated measures of each level-2 unit are T occasions of a
#' fixed design, some possibly missing.
#' @param spec model so far (normal outcome; two or three levels).
#' @param structure "unrestricted" (an arbitrary T x T covariance, no random
#'   effects at level 2), "homogeneous", "heterogeneous" (one variance per
#'   occasion), "loglinear" (log sigma_t^2 linear in `variance_predictors`) or
#'   "ar1" (first-order autoregressive level-1 errors).
#' @param occasion the occasion: either a level-1 variable whose values
#'   identify the occasion (e.g. the planned time point), or, as in HLM, the
#'   names of T 0/1 indicator variables, one per occasion.
#' @param variance_predictors for "loglinear": level-1 variables (constant
#'   for each occasion) in the model for log sigma_t^2.
#' @param compare TRUE (the default) to also fit the unrestricted and the
#'   homogeneous models and print HLM's model comparison table.
#' @details A random coefficient must belong to a predictor whose value is the
#'   same for everyone at each occasion (HLM sets other coefficients to
#'   non-random). Reproduces HLM 8.2's HMLM and HMLM2 output (see the package
#'   tests and the internals document).
#' @export
level1_covariance <- function(spec, structure = c("homogeneous", "unrestricted", "heterogeneous", "loglinear", "ar1"),
                              occasion, variance_predictors = character(0), compare = TRUE) {
  structure <- match.arg(structure)
  if (!identical(spec$settings$family, "normal") || spec$levels > 3) stop("HMLM models are for two- or three-level linear models")
  for (v in occasion) if (!v %in% spec$data$l1vars) stop("'", v, "' is not a level-1 variable")
  if (structure == "loglinear" && !length(variance_predictors)) stop("give the variance_predictors for the log-linear model")
  spec$settings$hmlm <- list(structure = structure, occasion = occasion, vpred = variance_predictors, compare = compare)
  spec$settings$method <- "ML"
  spec
}

.hm_setup <- function(spec) {
  b <- .build(spec); hm <- spec$settings$hmlm
  d <- spec$data$l1[b$d$.row, , drop = FALSE]
  occ <- if (length(hm$occasion) > 1) {
    M <- as.matrix(d[, hm$occasion, drop = FALSE])
    if (any(rowSums(M != 0) != 1)) stop("each record must have exactly one occasion indicator equal to 1")
    max.col(M != 0, ties.method = "first")
  } else match(d[[hm$occasion]], sort(unique(d[[hm$occasion]])))
  Tn <- if (length(hm$occasion) > 1) length(hm$occasion) else length(unique(d[[hm$occasion]]))
  if (any(duplicated(paste(b$g2, occ)))) stop("a level-2 unit has two records for the same occasion")
  # A: the random coefficients' design at each occasion (must be the same for everyone)
  A <- matrix(NA_real_, Tn, ncol(b$Z2), dimnames = list(NULL, colnames(b$Z2)))
  for (t in seq_len(Tn)) { z <- b$Z2[occ == t, , drop = FALSE]; if (nrow(z)) {
    if (any(abs(sweep(z, 2, z[1, ])) > 1e-8)) stop("a random coefficient's predictor varies across persons at occasion ", t, "; in HMLM it must be the same for everyone (or make the coefficient non-random)")
    A[t, ] <- z[1, ] } }
  C <- NULL
  if (hm$structure == "loglinear") {
    C <- cbind(1, sapply(hm$vpred, function(v) tapply(d[[v]], factor(occ, levels = seq_len(Tn)), function(z) z[1])))
    colnames(C) <- c("INTRCPT1", toupper(hm$vpred))
  }
  top <- if (spec$levels == 3) b$g3 else b$g2
  s <- list(b = b, occ = occ, Tn = Tn, A = A, C = C, top = split(seq_along(b$y), top), structure = hm$structure, three = spec$levels == 3)
  s$pat <- .hm_patterns(s)
  s
}

# Grouping by missing-data pattern (Nov 22). A person's covariance matrix,
# Delta[o, o], depends only on the set o of occasions observed, so its inverse and
# log-determinant are computed once per pattern. Everything else the deviance
# needs is a quadratic form z_a' W z_b in the person's rows, so it is summed in
# advance: for each pattern (and, in HMLM2, each level-3 unit) and each pair of
# the pattern's occasions (a, b), M_ab = sum over persons of z_a z_b', where z
# holds the person's X, y (and Z3) at that occasion. Then X'V^-1 X, X'V^-1 y and
# y'V^-1 y are sum_ab W_p[a, b] M_ab: one matrix-vector product per evaluation.
.hm_patterns <- function(s) {
  b <- s$b; occ <- s$occ; per <- b$g2
  key <- tapply(occ, per, function(o) paste(sort(o), collapse = ","))
  keys <- unique(key); pid <- match(key, keys)                     # pattern of each person
  pocc <- lapply(strsplit(keys, ","), as.integer)                   # each pattern's occasions, sorted
  m <- lengths(pocc); off <- c(0, cumsum(m^2))[seq_along(m)]        # offsets of vec(W_p) in one long vector
  Zc <- cbind(b$X, b$y, if (s$three) b$Z3)
  d <- ncol(Zc); grp <- if (s$three) b$g3 else rep(1L, length(b$y))
  pos <- mapply(function(o, j) match(o, pocc[[pid[j]]]), occ, per)  # each record's place in its pattern
  # all pairs of records of the same person
  rec <- split(seq_along(occ), per)
  pr <- do.call(rbind, lapply(rec, function(i) cbind(rep(i, length(i)), rep(i, each = length(i)))))
  i1 <- pr[, 1]; i2 <- pr[, 2]; pp <- pid[per[i1]]
  widx <- off[pp] + (pos[i2] - 1) * m[pp] + pos[i1]                # W_p[a, b] for record pair (a, b)
  G <- Zc[i1, rep(seq_len(d), d), drop = FALSE] * Zc[i2, rep(seq_len(d), each = d), drop = FALSE]
  gkey <- paste(grp[i1], widx)
  G <- rowsum(G, gkey, reorder = FALSE)
  first <- !duplicated(gkey); widx <- widx[first]; gg <- grp[i1][first]
  o <- order(gg); G <- G[o, , drop = FALSE]; widx <- widx[o]; gg <- gg[o]    # rows sorted by level-3 unit
  list(pocc = pocc, m = m, n = as.vector(table(factor(pid, seq_along(keys)))), G = unname(G), widx = widx, grp = gg,
       start = c(0L, cumsum(tabulate(gg, max(gg)))),
       per_unit = if (s$three) table(factor(grp[match(seq_along(pid), per)]), factor(pid, seq_along(keys))) else NULL,
       d = d, p = ncol(b$X), q3 = if (s$three) ncol(b$Z3) else 0L, K = max(grp))
}

# The deviance from the pattern sums (same value as the person-by-person loop)
.hm_dev_pat <- function(u, s) {
  P <- s$pat; Wv <- numeric(sum(P$m^2)); ldp <- numeric(length(P$m)); k <- 0
  for (j in seq_along(P$m)) { o <- P$pocc[[j]]
    R <- tryCatch(chol(u$Delta[o, o, drop = FALSE]), error = function(e) NULL); if (is.null(R)) return(1e100)
    Wv[k + seq_len(P$m[j]^2)] <- chol2inv(R); ldp[j] <- 2 * sum(log(diag(R))); k <- k + P$m[j]^2 }
  w <- Wv[P$widx]; d <- P$d; p <- P$p; iy <- p + 1
  if (!P$q3) {
    A <- matrix(crossprod(P$G, w), d, d); ld <- sum(P$n * ldp)
  } else {
    q3 <- P$q3; ld <- sum(P$per_unit %*% ldp)
    if (.use_rust()) {                                    # src/rust/src/hmml.rs
      r <- .Call("wrap__rs_hm_agg3", P$G, nrow(P$G), w, as.integer(P$start), d, p, q3, as.numeric(u$T3), PACKAGE = "hlmsteps")
      if (is.null(r)) return(1e100)
      A <- matrix(r[seq_len(iy^2)], iy, iy); ld <- ld + r[iy^2 + 1]
    } else {
    H <- rowsum(P$G * w, P$grp, reorder = TRUE); iz <- iy + seq_len(q3); T3 <- u$T3
    A <- matrix(0, iy, iy)
    for (kk in seq_len(nrow(H))) { Ak <- matrix(H[kk, ], d, d)
      Pz <- Ak[iz, iz, drop = FALSE]; F <- Ak[seq_len(iy), iz, drop = FALSE]
      Mk <- diag(q3) + Pz %*% T3
      dm <- determinant(Mk, logarithm = TRUE); if (dm$sign <= 0) return(1e100)
      A <- A + Ak[seq_len(iy), seq_len(iy)] - F %*% T3 %*% solve(Mk, t(F)); ld <- ld + dm$modulus }
    }
  }
  XVX <- A[seq_len(p), seq_len(p), drop = FALSE]; XVy <- A[seq_len(p), iy]; yVy <- A[iy, iy]
  Rx <- tryCatch(chol(XVX), error = function(e) NULL); if (is.null(Rx)) return(1e100)
  g <- backsolve(Rx, backsolve(Rx, XVy, transpose = TRUE))
  as.numeric(ld + yVy - sum(g * XVy) + length(s$b$y) * log(2 * pi))
}

# Delta (T x T) and the level-3 T from a vector of natural parameters
.hm_unpack <- function(nat, s, structure) {
  Tn <- s$Tn; q2 <- ncol(s$A); q3 <- ncol(s$b$Z3); k <- 0
  take <- function(n) { v <- nat[k + seq_len(n)]; k <<- k + n; v }
  sym <- function(v, q) { M <- matrix(0, q, q); M[lower.tri(M, TRUE)] <- v; M + t(M) - diag(diag(M), q) }
  if (structure == "unrestricted") { Delta <- sym(take(Tn * (Tn + 1) / 2), Tn); tau <- NULL; sig <- NULL }
  else {
    sig <- switch(structure, homogeneous = take(1), heterogeneous = take(Tn), loglinear = take(ncol(s$C)), ar1 = take(2))
    tau <- if (q2) sym(take(q2 * (q2 + 1) / 2), q2) else matrix(0, 0, 0)
    S <- switch(structure, homogeneous = diag(sig, Tn), heterogeneous = diag(sig, Tn), loglinear = diag(drop(exp(s$C %*% sig)), Tn),
                ar1 = sig[1] * sig[2]^abs(outer(seq_len(Tn), seq_len(Tn), "-")))
    Delta <- S + if (q2) s$A %*% tau %*% t(s$A) else 0
  }
  T3 <- if (q3) sym(take(q3 * (q3 + 1) / 2), q3) else matrix(0, 0, 0)
  list(Delta = Delta, tau = tau, sig = sig, T3 = T3)
}

# natural parameters from unconstrained ones (log-Cholesky style)
.hm_nat <- function(th, s, structure) {
  Tn <- s$Tn; q2 <- ncol(s$A); q3 <- ncol(s$b$Z3); k <- 0
  take <- function(n) { v <- th[k + seq_len(n)]; k <<- k + n; v }
  chol_v <- function(v, q) { L <- matrix(0, q, q); L[lower.tri(L, TRUE)] <- v; M <- tcrossprod(L); M[lower.tri(M, TRUE)] }
  out <- if (structure == "unrestricted") chol_v(take(Tn * (Tn + 1) / 2), Tn) else
    c(switch(structure, homogeneous = exp(take(1)), heterogeneous = exp(take(Tn)), loglinear = take(ncol(s$C)), ar1 = c(exp(take(1)), tanh(take(1)))),
      if (q2) chol_v(take(q2 * (q2 + 1) / 2), q2))
  c(out, if (q3) chol_v(take(q3 * (q3 + 1) / 2), q3))
}

.hm_dev <- function(nat, s, structure, detail = FALSE) {
  u <- .hm_unpack(nat, s, structure); b <- s$b; p <- ncol(b$X)
  if (!detail && !is.null(s$pat) && !isTRUE(getOption("hlmsteps.hmlm_by_person"))) return(.hm_dev_pat(u, s))
  XVX <- matrix(0, p, p); XVy <- numeric(p); yVy <- 0; ld <- 0; parts <- if (detail) vector("list", length(s$top))
  for (k in seq_along(s$top)) {
    i <- s$top[[k]]; o <- s$occ[i]
    V <- u$Delta[o, o, drop = FALSE] * outer(b$g2[i], b$g2[i], "==")
    if (s$three && ncol(b$Z3)) V <- V + b$Z3[i, , drop = FALSE] %*% u$T3 %*% t(b$Z3[i, , drop = FALSE])
    R <- tryCatch(chol(V), error = function(e) NULL); if (is.null(R)) return(if (detail) NULL else 1e100)
    Xw <- backsolve(R, b$X[i, , drop = FALSE], transpose = TRUE); yw <- backsolve(R, b$y[i], transpose = TRUE)
    XVX <- XVX + crossprod(Xw); XVy <- XVy + drop(crossprod(Xw, yw)); yVy <- yVy + sum(yw^2); ld <- ld + 2 * sum(log(diag(R)))
    if (detail) parts[[k]] <- list(Xw = Xw, yw = yw, V = V)
  }
  Rx <- tryCatch(chol(XVX), error = function(e) NULL); if (is.null(Rx)) return(if (detail) NULL else 1e100)
  g <- backsolve(Rx, backsolve(Rx, XVy, transpose = TRUE))
  dev <- ld + yVy - sum(g * XVy) + length(b$y) * log(2 * pi)
  if (detail) list(dev = dev, gamma = g, XVX = XVX, parts = parts, u = u) else dev
}

.hm_fit1 <- function(s, structure, start = NULL) {
  Tn <- s$Tn; q2 <- ncol(s$A); q3 <- ncol(s$b$Z3)
  if (structure == "unrestricted") q2 <- 0
  v0 <- stats::var(s$b$y)
  ch <- function(q, sc) { L <- diag(sqrt(sc), q); L[lower.tri(L, TRUE)] }
  th0 <- if (structure == "unrestricted") ch(Tn, v0) else
    c(switch(structure, homogeneous = log(v0 / 2), heterogeneous = rep(log(v0 / 2), Tn), loglinear = c(log(v0 / 2), rep(0, ncol(s$C) - 1)),
             ar1 = c(log(v0 / 2), 0.2)), if (q2) ch(q2, v0 / (2 * q2)))
  th0 <- c(th0, if (q3) ch(q3, v0 / 10))
  if (!is.null(start)) th0 <- start
  f <- function(th) .hm_dev(.hm_nat(th, s, structure), s, structure)
  r <- .nlminb_guarded(th0, f, control = list(rel.tol = 1e-13, eval.max = 20000, iter.max = 10000))
  r2 <- optim(r$par, f, method = "BFGS", control = list(reltol = 1e-15, maxit = 5000))
  # (converged if either search says so: nlminb's "false convergence" at a point the BFGS
  # check confirms is the optimum; until Dec 4, 2026 such fits were reported as stopped
  # without converging, while the HLMSteps engine, at the same estimates, said converged)
  conv <- r$convergence == 0 || r2$convergence == 0
  if (r2$value < r$objective) { r$par <- r2$par; r$objective <- r2$value }
  nat <- .hm_nat(r$par, s, structure)
  fin <- .hm_dev(nat, s, structure, detail = TRUE)
  # expected information for the natural parameters: 1/2 tr(V^-1 dV_a V^-1 dV_b)
  nn <- length(nat); I <- matrix(0, nn, nn); h <- 1e-6 * pmax(1, abs(nat))
  dV <- lapply(seq_len(nn), function(a) { e <- replace(numeric(nn), a, h[a]); up <- .hm_unpack(nat + e, s, structure); dn <- .hm_unpack(nat - e, s, structure)
    list(D = (up$Delta - dn$Delta) / (2 * h[a]), T3 = if (length(up$T3)) (up$T3 - dn$T3) / (2 * h[a])) })
  b <- s$b
  for (k in seq_along(s$top)) {
    i <- s$top[[k]]; o <- s$occ[i]; same <- outer(b$g2[i], b$g2[i], "=="); Vi <- solve(fin$parts[[k]]$V)
    M <- lapply(dV, function(z) { D <- z$D[o, o, drop = FALSE] * same; if (!is.null(z$T3)) D <- D + b$Z3[i, , drop = FALSE] %*% z$T3 %*% t(b$Z3[i, , drop = FALSE]); Vi %*% D })
    for (a in seq_len(nn)) for (c in seq_len(a)) { v <- 0.5 * sum(M[[a]] * t(M[[c]])); I[a, c] <- I[a, c] + v; if (a != c) I[c, a] <- I[c, a] + v }
  }
  nat_cov <- tryCatch(solve(I), error = function(e) matrix(NA, nn, nn))
  se_nat <- sqrt(pmax(diag(nat_cov), 0))
  # fixed effects, model-based and robust
  V <- chol2inv(chol(fin$XVX))
  meat <- Reduce(`+`, lapply(fin$parts, function(z) { e <- z$yw - z$Xw %*% fin$gamma; tcrossprod(crossprod(z$Xw, e)) }))
  list(structure = structure, nat = nat, se_nat = se_nat, nat_cov = nat_cov, u = .hm_unpack(nat, s, structure), u_se = .hm_unpack(se_nat, s, structure),
       gamma = stats::setNames(fin$gamma, colnames(b$X)), vcov = V, vcov_robust = V %*% meat %*% V, deviance = fin$dev,
       npar = ncol(b$X) + nn, converged = conv, iter = .iter_opt(r, r2))
}

.run_hmlm <- function(spec) {
  s <- .hm_setup(spec); hm <- spec$settings$hmlm; b <- s$b
  main <- .hm_fit1(s, hm$structure)
  others <- list()
  if (hm$compare && hm$structure != "unrestricted") {
    others$unrestricted <- tryCatch(.hm_fit1(s, "unrestricted"), error = function(e) NULL)
    if (hm$structure != "homogeneous") others$homogeneous <- .hm_fit1(s, "homogeneous")
  }
  g <- main$gamma; dimnames(main$vcov) <- dimnames(main$vcov_robust) <- list(names(g), names(g))
  fit <- list(spec = spec, build = b, gamma = g, vcov = main$vcov, vcov_robust = main$vcov_robust, sigma2 = NA,
              tau2 = if (!is.null(main$u$tau)) structure(main$u$tau, dimnames = list(colnames(b$Z2), colnames(b$Z2))) else matrix(0, 0, 0),
              tau3 = structure(main$u$T3, dimnames = list(colnames(b$Z3), colnames(b$Z3))),
              deviance = main$deviance, n = length(b$y), J = max(b$g2), K = if (s$three) max(b$g3) else NA, method = "ML",
              npar = main$npar, converged = main$converged, hmlm = main, hmlm_others = others, hmlm_setup = list(Tn = s$Tn, A = s$A, C = s$C,
              labels = if (length(hm$occasion) > 1) toupper(hm$occasion) else paste0("T", seq_len(s$Tn))))
  fit$df <- .hm_df(fit, s)
  # for latent_regression(): the natural parameters (level-1 structure, then tau,
  # then T3) with their covariance from the expected information
  if (hm$structure != "unrestricted" && ncol(s$A)) {
    nsig <- length(main$u$sig); q2 <- ncol(s$A); q3 <- ncol(b$Z3)
    pars <- c(rep(list(list(type = "l1")), nsig), unlist(lapply(seq_len(q2), function(c) lapply(c:q2, function(a) list(type = "t2", a = a, c = c))), recursive = FALSE),
              unlist(lapply(seq_len(q3), function(c) lapply(c:q3, function(a) list(type = "t3", a = a, c = c))), recursive = FALSE))
    fit$se_tau <- list(pars = pars, cov = main$nat_cov, values = main$nat)
  }
  fit$iter_info <- main$iter
  class(fit) <- c("hmlm_fit", "hlm_fit")
  fit
}

# d.f. (HMLM 8.2): unrestricted model: J - (fixed effects in the equation) for
# every coefficient; random-effects models: that for randomly varying
# coefficients, and N - (all fixed effects) for the others.
.hm_df <- function(fit, s) {
  spec <- fit$spec; st <- fit$build$st; J <- fit$J; N <- fit$n; p <- length(fit$gamma)
  # HMLM2: effects in level-3 equations with a random effect get K - (fixed effects in that equation)
  vapply(seq_len(nrow(st)), function(i) { eq <- spec$l2[[st$l1[i]]]
    if (s$three) { eq3 <- spec$l3[[paste0(st$l1[i], "/", st$l2[i])]]
      if (eq3$random) return(fit$K - sum(st$l1 == st$l1[i] & st$l2 == st$l2[i])) }
    if (fit$hmlm$structure == "unrestricted" || eq$random) J - length(unique(st$l2[st$l1 == st$l1[i]])) else N - p }, 1) |> stats::setNames(st$label)
}

#' @export
print.hmlm_fit <- function(x, ...) {
  G <- .greek(); h <- x$hmlm; S <- x$hmlm_setup; lab <- S$labels
  pm <- function(M, digits = 5, labs = lab) for (i in seq_len(nrow(M))) cat(sprintf("  %-12s", labs[i]), paste(formatC(M[i, ], format = "f", digits = digits, width = 10), collapse = ""), "\n", sep = "")
  cat("Method of estimation: full maximum likelihood (HMLM", if (x$spec$levels == 3) "2" else "", "), level-1 covariance: ", h$structure, "\n", sep = "")
  cat("Level-1 units:", x$n, "  Level-2 units:", x$J, if (x$spec$levels == 3) paste("  Level-3 units:", x$K), "  Occasions:", S$Tn, "\n\n")
  cat(.equations(x$spec), sep = "\n")
  if (!is.null(x$combined)) {
    if (isTRUE(x$combined$imputed_data)) cat("\nThe averaged results for this run over", x$combined$M, "imputed data sets\n")
    else cat("\nThe averaged results for this run over", x$combined$M, "data sets or plausible values (",
             paste(toupper(x$combined$outcomes), collapse = ", "), ")\n")
    cat("(Standard errors by Rubin's rules; no deviance is given for averaged results.)\n")
  }
  u <- h$u; se <- h$u_se
  if (h$structure != "unrestricted") {
    cat("\n")
    switch(h$structure,
      homogeneous = cat(G$s, " = ", sprintf("%.5f", u$sig), "  (SE ", sprintf("%.6f", se$sig), ")\n", sep = ""),
      heterogeneous = { cat(G$s, " by occasion (SE)\n"); for (t in seq_len(S$Tn)) cat(sprintf("  %-12s %10.5f %10.6f\n", lab[t], u$sig[t], se$sig[t])) },
      loglinear = { cat("Model for log(", G$s, "_t)\n", sep = ""); for (a in seq_along(u$sig)) cat(sprintf("  alpha%-6d %10.5f %10.6f\n", a - 1, u$sig[a], se$sig[a]))
        cat(G$s, " by occasion:", sprintf(" %.5f", exp(drop(S$C %*% u$sig))), "\n") },
      ar1 = cat("rho = ", sprintf("%.5f", u$sig[2]), " (SE ", sprintf("%.6f", se$sig[2]), ")   ", G$s, " = ", sprintf("%.5f", u$sig[1]), " (SE ", sprintf("%.6f", se$sig[1]), ")\n", sep = ""))
    if (length(u$tau)) { cat("\n", G$t, "\n", sep = ""); pm(u$tau, labs = colnames(x$build$Z2)); cat("Standard errors of ", G$t, "\n", sep = ""); pm(se$tau, labs = colnames(x$build$Z2)) }
  }
  if (length(u$T3)) { cat("\n", G$t, " (level 3)\n", sep = ""); pm(u$T3, labs = colnames(x$build$Z3)) }
  cat("\n", "\u0394", " (implied covariance of the complete data)\n", sep = ""); pm(u$Delta)
  if (h$structure == "unrestricted") {
    sd <- se$Delta
    if (x$spec$levels == 3 && isTRUE(x$spec$settings$compat)) {
      # HMLM2 prints these SEs in the wrong cells: the column-ordered list of lower-triangle
      # elements is filled into the upper triangle column by column (checked on HMLM2 8.2)
      v <- sd[lower.tri(sd, TRUE)]; sd <- matrix(0, nrow(sd), ncol(sd)); sd[upper.tri(sd, TRUE)] <- v; sd <- sd + t(sd) - diag(diag(sd))
    }
    cat("Standard errors of \u0394\n"); pm(sd) }
  cat("\u0394 (as correlations)\n"); pm(stats::cov2cor(u$Delta), 3)
  tab <- fixed_effects(x); .print_fixed(tab, x$spec$levels == 3, "Final estimation of fixed effects:", FALSE)
  .print_fixed(fixed_effects(x, TRUE), x$spec$levels == 3, "Final estimation of fixed effects (with robust standard errors):", FALSE)
  if (!is.null(x$combined)) {
    cat("\nFraction of missing information (model-based, robust)\n")
    tab <- fixed_effects(x)
    for (k in seq_along(x$fmi)) cat(sprintf("    %s %10.5f %10.5f\n", format(tab$effect[k], width = 10), x$fmi[k], x$fmi_robust[k]))
    cat("\nNumber of estimated parameters = ", x$npar, "\n", sep = "")
  } else cat("\nDeviance = ", sprintf("%.6f", x$deviance), "\nNumber of estimated parameters = ", x$npar, "\n", sep = "")
  if (length(x$hmlm_others)) {
    mods <- c(list(unrestricted = x$hmlm_others$unrestricted, homogeneous = x$hmlm_others$homogeneous), stats::setNames(list(h), h$structure))
    mods <- mods[!vapply(mods, is.null, TRUE)]
    cat("\nSummary of model fit\n")
    for (k in seq_along(mods)) cat(sprintf("  %d. %-14s %4d parameters   deviance %.5f\n", k, names(mods)[k], mods[[k]]$npar, mods[[k]]$deviance))
    if (length(mods) > 1) for (a in 1:(length(mods) - 1)) for (c in (a + 1):length(mods)) {
      chi <- mods[[a]]$deviance - mods[[c]]$deviance; df <- abs(mods[[a]]$npar - mods[[c]]$npar)
      cat(sprintf("  Model %d vs model %d: chi-square %.5f, d.f. %d, p %s\n", a, c, abs(chi), df, .fmt_p(stats::pchisq(abs(chi), df, lower.tail = FALSE)))) }
  }
  .print_boundary(x)
  invisible(x)
}
