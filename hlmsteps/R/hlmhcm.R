# Hierarchical linear models with cross-classified random effects (HLM's HLMHCM):
# level-1 units (e.g. repeated measures) are nested in level-2 units (e.g. students),
# and the level-2 units are nested in cells formed by crossing rows (e.g. schools) and
# columns (e.g. neighborhoods).
#
#   level 1:  Y_mijk = psi_0ijk + sum_p psi_pijk a_pmijk + eps_mijk
#   level 2:  psi_pijk = pi_p0jk + sum_q pi_pqjk X_qijk + e_pijk            e ~ N(0, tau)
#   level 3:  pi_pqjk = theta_pq + sum_s (gamma_pqs + c_pqsk) W_sj + sum_r (beta_pqr + b_pqrj) X_rk
#                       + b_pq0j + c_pq0k                                   b ~ N(0, Omega), c ~ N(0, Delta)
# Full ML, profiled over sigma2 and the fixed effects, with the same sparse engine as HCM3.

.hh_rc <- function(random = FALSE) list(row = character(0), col = character(0), row_random = random, col_random = random,
                                         row_pr = character(0), col_pr = character(0))
.hh_eq <- function(random) list(l2 = character(0), center = character(0), random = random, rc = list(INTRCPT2 = .hh_rc(random)))

.hh_data <- function(level1, level2, rows, cols, row_id, col_id, id2) {
  if (is.null(id2)) stop("give id2, the level-2 ID")
  l1 <- as.data.frame(level1); l2 <- as.data.frame(level2)
  stopifnot(id2 %in% names(l1), all(c(id2, row_id, col_id) %in% names(l2)))
  if (any(duplicated(l2[[id2]]))) stop("the level-2 file must have one row per level-2 unit")
  ids <- c(id2, row_id, col_id)
  d <- l1[, setdiff(names(l1), c(row_id, col_id)), drop = FALSE]; d$.ord <- seq_len(nrow(d))
  d <- merge(d, l2, by = id2, sort = FALSE, suffixes = c("", ".l2"))
  rv <- if (is.null(rows)) character(0) else setdiff(names(rows), ids)
  cv <- if (is.null(cols)) character(0) else setdiff(names(cols), ids)
  if (!is.null(rows)) d <- merge(d, rows, by = row_id, sort = FALSE, suffixes = c("", ".row"))
  if (!is.null(cols)) d <- merge(d, cols, by = col_id, sort = FALSE, suffixes = c("", ".col"))
  d <- d[order(d$.ord), setdiff(names(d), ".ord"), drop = FALSE]; rownames(d) <- NULL
  keep_units <- function(u, id) if (!is.null(u)) { u <- as.data.frame(u); u[!duplicated(u[[id]]) & u[[id]] %in% d[[id]], , drop = FALSE] }
  structure(list(l1 = d, row_id = row_id, col_id = col_id, id2 = id2, l1vars = setdiff(names(l1), ids),
                 l2vars = setdiff(names(l2), ids), rowvars = rv, colvars = cv, levels = "hlmhcm",
                 units = list(level2 = keep_units(l2, id2), rows = keep_units(rows, row_id), cols = keep_units(cols, col_id))),
            class = c("hlm_data_crossed", "hlm_data"))
}

.hh_model <- function(data, outcome) {
  structure(list(data = data, outcome = outcome, l1 = data.frame(var = character(0), center = character(0)),
                 eq = list(INTRCPT = .hh_eq(TRUE)), settings = list(method = "ML")), class = "hlm_spec_crossed")
}

#' Level-2 (within-cell) equation in an HLMHCM model
#'
#' For models from [hlm_data_crossed()] with a level-2 file (HLM's HLMHCM): sets the
#' level-2 predictors of one level-1 coefficient and whether it varies randomly over
#' level-2 units. Each level-2 coefficient then gets a row/column equation, set with
#' [level2_crossed()] and its `l2coef` argument (by default: an intercept only, with
#' row and column random effects for the intercept's intercept and none otherwise).
#' @param spec model so far.
#' @param coef "intercept" or a level-1 predictor.
#' @param predictors level-2 predictors.
#' @param center "none" or "grand" (centering of the level-2 predictors, over level-2 units).
#' @param random whether the coefficient varies randomly over level-2 units (e).
#' @export
level2_within <- function(spec, coef = "intercept", predictors = character(0), center = "none", random = NULL) {
  if (!identical(spec$data$levels, "hlmhcm")) stop("level2_within() is for HLMHCM models (give level2 and id2 to hlm_data_crossed())")
  center <- match.arg(center, c("none", "grand"))
  key <- if (tolower(coef) %in% c("intercept", "intrcpt1")) "INTRCPT" else toupper(coef)
  eq <- spec$eq[[key]]; if (is.null(eq)) stop("add ", coef, " with level1_crossed() first")
  for (v in predictors) if (!v %in% spec$data$l2vars) stop(v, " is not a level-2 variable")
  eq$l2 <- predictors; eq$center <- stats::setNames(rep(center, length(predictors)), predictors)
  for (v in toupper(predictors)) if (is.null(eq$rc[[v]])) eq$rc[[v]] <- .hh_rc(FALSE)
  eq$rc <- eq$rc[c("INTRCPT2", toupper(predictors))]
  if (!is.null(random)) eq$random <- random
  spec$eq[[key]] <- eq
  spec
}

.hh_equations <- function(spec) {
  P <- names(spec$eq); G <- .greek()
  t1 <- "\u03c80ijk"
  for (i in seq_len(nrow(spec$l1))) t1 <- c(t1, paste0("\u03c8", i, "ijk*", toupper(spec$l1$var[i]), "_mijk"))
  out <- c("Level-1 model", paste0("    ", toupper(spec$outcome), "_mijk = ", paste(t1, collapse = " + "), " + \u03b5_mijk"), "Level-2 model")
  l3 <- c("Row/column model (j = row, k = column)")
  for (p in seq_along(P) - 1) {
    eq <- spec$eq[[P[p + 1]]]
    rhs <- paste0(G$p, p, "0jk"); for (q in seq_along(eq$l2)) rhs <- c(rhs, paste0(G$p, p, q, "jk*", toupper(eq$l2[q]), "_ijk"))
    if (eq$random) rhs <- c(rhs, paste0("e", p, "ijk"))
    out <- c(out, paste0("    \u03c8", p, "ijk = ", paste(rhs, collapse = " + ")))
    for (q in seq_along(eq$rc) - 1) {
      rc <- eq$rc[[q + 1]]; r3 <- paste0("\u03b8", p, q)
      for (s in seq_along(rc$row)) r3 <- c(r3, paste0("(", G$g, p, q, s, if (rc$row[s] %in% rc$row_pr) paste0(" + c", p, q, s, "k"), ")*", toupper(rc$row[s]), "_j"))
      for (s in seq_along(rc$col)) r3 <- c(r3, paste0("(", G$b, p, q, s, if (rc$col[s] %in% rc$col_pr) paste0(" + b", p, q, s, "j"), ")*", toupper(rc$col[s]), "_k"))
      if (rc$row_random) r3 <- c(r3, paste0("b", p, q, "0j")); if (rc$col_random) r3 <- c(r3, paste0("c", p, q, "0k"))
      l3 <- c(l3, paste0("    ", G$p, p, q, "jk = ", paste(r3, collapse = " + ")))
    }
  }
  c(out, l3)
}

.hh_build <- function(spec) {
  D <- spec$data; P <- names(spec$eq); d <- D$l1
  vars <- unique(c(spec$outcome, spec$l1$var, unlist(lapply(spec$eq, function(e) c(e$l2, unlist(lapply(e$rc, function(r) c(r$row, r$col))))))))
  d <- d[stats::complete.cases(d[, vars, drop = FALSE]), , drop = FALSE]
  n <- nrow(d); y <- d[[spec$outcome]]
  g2 <- match(d[[D$id2]], unique(d[[D$id2]])); rid <- match(d[[D$row_id]], unique(d[[D$row_id]])); cid <- match(d[[D$col_id]], unique(d[[D$col_id]]))
  first2 <- !duplicated(g2)
  x1 <- list(INTRCPT = rep(1, n))
  for (i in seq_len(nrow(spec$l1))) { v <- spec$l1$var[i]; x1[[toupper(v)]] <- if (spec$l1$center[i] == "grand") d[[v]] - mean(d[[v]]) else d[[v]] }
  X <- NULL; lab <- character(0); info <- NULL; ze <- list(); zb <- list(); zc <- list()
  for (pp in P) {
    eq <- spec$eq[[pp]]; x <- x1[[pp]]
    if (eq$random) ze[[pp]] <- x
    for (k2 in names(eq$rc)) {
      w <- if (k2 == "INTRCPT2") x else { v <- eq$l2[toupper(eq$l2) == k2]; z <- d[[v]]
        if (identical(unname(eq$center[v]), "grand")) z <- z - mean(z[first2]); x * z }
      rc <- eq$rc[[k2]]
      add <- function(col, nm, kind) { X <<- cbind(X, col); lab <<- c(lab, nm)
        info <<- rbind(info, data.frame(kind = kind, row_random = rc$row_random, col_random = rc$col_random, stringsAsFactors = FALSE)) }
      add(w, paste0(pp, "/", k2, "/INTERCEPT"), "theta")
      for (v in rc$row) add(w * d[[v]], paste0(pp, "/", k2, "/", toupper(v)), "row")
      for (v in rc$col) add(w * d[[v]], paste0(pp, "/", k2, "/", toupper(v)), "col")
      if (rc$row_random) zb[[paste0(pp, "/", k2, "/ICPTROW")]] <- w
      for (v in rc$col_pr) zb[[paste0(pp, "/", k2, "/", toupper(v))]] <- w * d[[v]]
      if (rc$col_random) zc[[paste0(pp, "/", k2, "/ICPTCOL")]] <- w
      for (v in rc$row_pr) zc[[paste0(pp, "/", k2, "/", toupper(v))]] <- w * d[[v]]
    }
  }
  colnames(X) <- lab
  list(d = d, y = y, X = X, info = info, g2 = g2, rid = rid, cid = cid, n = n, J2 = max(g2), R = max(rid), C = max(cid),
       ze = ze, zb = zb, zc = zc)
}

# HLMHCM's approximate d.f. (found from 6 HLMHCM 8.2 runs). Note that the number of
# column units multiplies the number of row random effects and vice versa, as HLMHCM
# does:
#  - theta (intercept of a row/column equation): N - n2 q_e - C q_b - R q_c - n_theta - 2;
#  - row-predictor effect: R - 2, but n2 - C q_b - R q_c when the equation varies over
#    columns but not rows;
#  - column-predictor effect: C - 2, but n2 - C q_b - R q_c when the equation varies over
#    rows but not columns.
.hh_df <- function(b) {
  I <- b$info; qe <- length(b$ze); qb <- length(b$zb); qc <- length(b$zc); nth <- sum(I$kind == "theta")
  alt <- b$J2 - b$C * qb - b$R * qc
  vapply(seq_len(nrow(I)), function(i) switch(I$kind[i],
    theta = b$n - b$J2 * qe - b$C * qb - b$R * qc - nth - 2,
    row = if (I$col_random[i] && !I$row_random[i]) alt else b$R - 2,
    col = if (I$row_random[i] && !I$col_random[i]) alt else b$C - 2), 1)
}

.run_hlmhcm <- function(spec, diagonal = character(0), compat = FALSE) {
  b <- .hh_build(spec)
  m <- function(z) if (length(z)) do.call(cbind, z) else matrix(0, b$n, 0)
  fz <- function(z, u, U) list(Z = .h3_zfac(m(z), u, U, b$rid, seq_len(b$n), FALSE), q = length(z), U = U)
  facs <- list(fz(b$ze, b$g2, b$J2), fz(b$zb, b$rid, b$R), fz(b$zc, b$cid, b$C))
  dg <- c("level2" %in% diagonal, "row" %in% diagonal, "col" %in% diagonal); nn <- .nonnormal(spec)
  f <- if (nn) .pql_xc(spec, b, facs, dg, y_in_eta = compat) else .xc_fit(b$y, b$X, facs, dg)
  lab <- colnames(b$X); g <- stats::setNames(drop(f$gamma), lab); V <- f$V; dimnames(V) <- list(lab, lab)
  T2 <- f$T[[1]]; Om <- f$T[[2]]; De <- f$T[[3]]
  dimnames(T2) <- list(names(b$ze), names(b$ze)); dimnames(Om) <- list(names(b$zb), names(b$zb)); dimnames(De) <- list(names(b$zc), names(b$zc))
  fit <- structure(list(spec = spec, gamma = g, vcov = V, sigma2 = f$s2, tau = T2, omega = Om, delta = De, deviance = f$dev,
                 df = stats::setNames(.hh_df(b), lab), n = b$n, n2 = b$J2, rows = b$R, cols = b$C, method = "ML",
                 npar = length(g) + 1 + f$npar_tau, build = b, fin = f, compat = compat),
            class = c("hlm_hlmhcm_fit", "hlm_crossed_fit"))
  fit$iter_info <- f$iter
  if (nn) {
    fit <- .nn_finish(fit, spec, f)
    # chi-squares from the final weighted working model (sigma^2 = 1), as HLMHCM prints them
    fw <- fit; bw <- b; sw <- sqrt(f$w)
    bw$y <- f$z * sw; bw$X <- b$X * sw; for (k in c("ze", "zb", "zc")) bw[[k]] <- lapply(b[[k]], function(v) v * sw)
    fw$build <- bw; fw$sigma2 <- if (isTRUE(f$od)) f$s2 else 1
    fit$chisq <- tryCatch(.hh_chisq(fw, compat), error = function(e) NULL)
  } else fit$chisq <- tryCatch(.hh_chisq(fit, compat), error = function(e) NULL)
  fit
}

#' @export
print.hlm_hlmhcm_fit <- function(x, ...) {
  G <- .greek()
  cat("Hierarchical model with cross-classified random effects (as in HLM's HLMHCM), full maximum likelihood\n")
  cat("Level-1 units:", x$n, "  Level-2 units:", x$n2, "  Row units:", x$rows, "  Column units:", x$cols, "\n\n")
  cat(.hh_equations(x$spec), sep = "\n")
  if (isTRUE(x$method == "PQL")) cat(x$family, "outcome, unit-specific model, full PQL\n")
  if (is.numeric(x$sigma2) && !is.na(x$sigma2)) cat("\n", G$s, " = ", formatC(x$sigma2, format = "f", digits = 5), "\n", sep = "")
  pr <- function(Tm, nm) { if (!length(Tm)) return(); cat("\n", nm, "\n", sep = ""); for (i in seq_len(nrow(Tm)))
    cat(sprintf("  %-28s", rownames(Tm)[i]), paste(formatC(Tm[i, ], format = "f", digits = 5, width = 12), collapse = ""), "\n", sep = "") }
  pr(x$tau, paste0(G$t, " (level 2, e)")); pr(x$omega, "\u03a9 (rows, b)"); pr(x$delta, "\u0394 (columns, c)")
  if (!is.na(x$deviance)) cat("\nDeviance =", formatC(x$deviance, format = "f", digits = 6), "\nNumber of estimated parameters =", x$npar, "\n\n") else cat("\n")
  se <- sqrt(diag(x$vcov)); z <- x$gamma / se
  cat(sprintf("%-28s %12s %12s %9s %8s %8s\n", "Fixed effect", "Coefficient", "SE", "t-ratio", "d.f.", "p-value"))
  for (i in seq_along(x$gamma)) cat(sprintf("%s %12s %12s %9.3f %8d %8s\n", format(names(x$gamma)[i], width = 28), .fmt(x$gamma[i]), .fmt(se[i]), z[i], as.integer(x$df[i]), .fmt_p(p_t(z[i], x$df[i]))))
  ch <- x$chisq
  if (!is.null(ch)) {
    tb <- function(title, Tm, chi, df) { if (is.null(chi) || !length(chi)) return()
      cat("\n", title, "\n", sprintf("  %-28s %12s %6s %12s %8s\n", "Random effect", "Variance", "d.f.", "Chi-square", "p-value"), sep = "")
      for (k in seq_along(chi)) cat(sprintf("  %-28s %12s %6d %12.5f %8s\n", names(chi)[k], .fmt(diag(Tm)[k], 5), as.integer(df), chi[k], .fmt_p(p_chisq(chi[k], df, isTRUE(x$compat))))) }
    tb("Level-2 variance components", x$tau, ch$level2, ch$level2_df)
    tb("Row variance components", x$omega, ch$row, ch$row_df)
    tb("Column variance components", x$delta, ch$col, ch$col_df)
    if (!is.null(ch$n_used2) && ch$n_used2 < x$n2) cat("\nThe level-2 chi-squares use the", ch$n_used2, "of", x$n2, "level-2 units with sufficient data.\n")
    if (ch$n_used_rows < x$rows && length(ch$row)) cat("The row chi-squares use the", ch$n_used_rows, "of", x$rows, "rows with sufficient data.\n")
  }
  .print_boundary(x)
  invisible(x)
}
