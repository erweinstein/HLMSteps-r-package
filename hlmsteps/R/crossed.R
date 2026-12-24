# Cross-classified models (HLM's HCM2): each level-1 unit belongs to one "row"
# unit (e.g. a neighborhood) and one "column" unit (e.g. a school), which are
# not nested in each other.
#
#   level 1:  Y_ijk = p0jk + p1jk*a1_ijk + ... + e_ijk
#   level 2:  ppjk  = theta_p + sum_s gamma_ps*X_sj + sum_t beta_pt*W_tk + b_pj + c_pk
# with row random effects b_j ~ N(0, T_b) and column random effects c_k ~ N(0, T_c).

#' Cross-classified data (HLM's HCM2 MDM file)
#' @param level1 data frame with one row per level-1 unit, including both IDs.
#' @param rows data frame with one row per row unit (optional).
#' @param cols data frame with one row per column unit (optional).
#' @param row_id,col_id names of the row and column ID variables.
#' @param clusters data frame with one row per cluster (optional), for HLM's HCM3:
#'   columns nested in clusters, rows crossed with both.
#' @param cluster_id name of the cluster ID variable (in the column file, or in the
#'   level-1 file). Giving it makes a three-level cross-classified (HCM3) data set.
#' @param level2,id2 for HLM's HLMHCM: a level-2 file (one row per level-2 unit, e.g. a
#'   student, holding `id2`, `row_id` and `col_id`) and the level-2 ID. The level-1 file then
#'   holds `id2` only, and each level-2 unit belongs to one cell (row x column).
#' @export
hlm_data_crossed <- function(level1, rows = NULL, cols = NULL, row_id, col_id, clusters = NULL, cluster_id = NULL,
                             level2 = NULL, id2 = NULL) {
  if (!is.null(level2)) return(.hh_data(level1, level2, rows, cols, row_id, col_id, id2))
  d <- as.data.frame(level1); d$.ord <- seq_len(nrow(d))
  stopifnot(row_id %in% names(d), col_id %in% names(d))
  ids <- c(row_id, col_id, cluster_id)
  rv <- if (is.null(rows)) character(0) else setdiff(names(rows), ids)
  cv <- if (is.null(cols)) character(0) else setdiff(names(cols), ids)
  kv <- if (is.null(clusters)) character(0) else setdiff(names(clusters), ids)
  if (!is.null(rows)) d <- merge(d, rows[, setdiff(names(rows), c(col_id, cluster_id)), drop = FALSE], by = row_id, sort = FALSE, suffixes = c("", ".row"))
  if (!is.null(cols)) {
    by <- intersect(c(col_id, cluster_id), intersect(names(cols), names(d)))
    d <- merge(d, cols, by = by, sort = FALSE, suffixes = c("", ".col"))
  }
  if (!is.null(cluster_id)) {
    if (!cluster_id %in% names(d)) stop("the cluster ID ", cluster_id, " must be in the level-1 or column file")
    nk <- tapply(d[[cluster_id]], d[[col_id]], function(z) length(unique(z)))
    if (any(nk > 1)) stop("columns must be nested in clusters: some column units appear in more than one cluster")
    if (!is.null(clusters)) d <- merge(d, clusters, by = cluster_id, sort = FALSE, suffixes = c("", ".clus"))
  }
  d <- d[order(d$.ord), setdiff(names(d), ".ord"), drop = FALSE]; rownames(d) <- NULL
  l1vars <- setdiff(names(level1), ids)
  # the unit files, in their own order (as HLM keeps them in its MDM files)
  keep_units <- function(u, id) if (!is.null(u)) { u <- as.data.frame(u); u[!duplicated(u[[id]]) & u[[id]] %in% d[[id]], , drop = FALSE] }
  structure(list(l1 = d, row_id = row_id, col_id = col_id, clus_id = cluster_id, l1vars = l1vars, rowvars = rv, colvars = cv,
                 clusvars = kv, levels = if (is.null(cluster_id)) "crossed" else "hcm3",
                 units = list(rows = keep_units(rows, row_id), cols = keep_units(cols, col_id),
                              clusters = if (!is.null(cluster_id)) keep_units(clusters, cluster_id))),
            class = c("hlm_data_crossed", "hlm_data"))
}

#' Start a cross-classified model
#' @param data object from [hlm_data_crossed()].
#' @param outcome level-1 outcome.
#' @export
hlm_model_crossed <- function(data, outcome) {
  stopifnot(inherits(data, "hlm_data_crossed"))
  if (identical(data$levels, "hlmhcm")) return(.hh_model(data, outcome))
  spec <- list(data = data, outcome = outcome, l1 = data.frame(var = character(0), center = character(0)),
               eq = list(INTRCPT = list(row = character(0), col = character(0), row_random = TRUE, col_random = TRUE)),
               settings = list(method = if (identical(data$levels, "hcm3")) "ML" else "REML"))   # HCM3 has full ML only
  class(spec) <- c("hlm_spec_crossed")
  spec
}

#' Add level-1 predictors to a cross-classified model
#' @param spec model so far.
#' @param vars level-1 variables.
#' @param center "none" or "grand".
#' @export
level1_crossed <- function(spec, vars, center = "none") {
  center <- match.arg(center, c("none", "grand"))
  for (v in vars) {
    spec$l1 <- rbind(spec$l1, data.frame(var = v, center = center))
    spec$eq[[toupper(v)]] <- if (identical(spec$data$levels, "hlmhcm")) .hh_eq(FALSE) else
      list(row = character(0), col = character(0), row_random = FALSE, col_random = FALSE)
  }
  spec
}

#' Level-2 equation for one coefficient in a cross-classified model
#' @param spec model so far.
#' @param coef "intercept" or a level-1 predictor.
#' @param row_predictors,col_predictors predictors measured on the row and column units.
#' @param row_random,col_random whether the coefficient varies randomly over rows / columns.
#' @param l2coef HLMHCM models only: the level-2 coefficient whose row/column equation this is
#'   ("intercept" or a level-2 predictor added with [level2_within()]).
#' @param row_predictors_random row predictors whose effects vary randomly over columns.
#' @param col_predictors_random column predictors whose effects vary randomly over rows.
#'   (HCM2 makes every effect random by default; here effects are fixed unless named.)
#' @export
level2_crossed <- function(spec, coef = "intercept", row_predictors = character(0), col_predictors = character(0),
                           row_random = NULL, col_random = NULL,
                           row_predictors_random = character(0), col_predictors_random = character(0), l2coef = NULL) {
  key <- if (tolower(coef) %in% c("intercept", "intrcpt1")) "INTRCPT" else toupper(coef)
  eq <- spec$eq[[key]]; if (is.null(eq)) stop("add ", coef, " with level1_crossed() first")
  hh <- identical(spec$data$levels, "hlmhcm")
  if (hh) { top <- eq; k2 <- if (is.null(l2coef) || tolower(l2coef) %in% c("intercept", "intrcpt2")) "INTRCPT2" else toupper(l2coef)
    eq <- top$rc[[k2]]; if (is.null(eq)) stop(l2coef, " is not in the level-2 equation for ", coef, "; add it with level2_within()") }
  for (v in row_predictors) if (!v %in% spec$data$rowvars) stop(v, " is not a row variable")
  for (v in col_predictors) if (!v %in% spec$data$colvars) stop(v, " is not a column variable")
  eq$row <- row_predictors; eq$col <- col_predictors
  eq$row_pr <- intersect(row_predictors_random, row_predictors); eq$col_pr <- intersect(col_predictors_random, col_predictors)
  if (!is.null(row_random)) eq$row_random <- row_random
  if (!is.null(col_random)) eq$col_random <- col_random
  if (hh) { top$rc[[k2]] <- eq; eq <- top }
  spec$eq[[key]] <- eq
  spec
}

#' Random interaction classification for a cross-classified model
#'
#' Adds a random effect for each row-by-column cell to the intercept of a two-way
#' cross-classified model: pi_0jk = theta_0 + b_00j + c_00k + d_0jk, d_0jk ~ N(0, tau_d).
#' The cells' variance can be estimated only when some cells hold several level-1 units.
#' Linear models (full ML or REML).
#' @param spec a two-way model from [hlm_model_crossed()].
#' @param random TRUE to add the cells' effects, FALSE to drop them.
#' @references Leckie, G. (2013). Cross-classified multilevel models. LEMMA VLE Module 12.
#'   Centre for Multilevel Modelling, University of Bristol.
#' @export
interaction_crossed <- function(spec, random = TRUE) {
  if (!identical(.or(spec$data$levels, "crossed"), "crossed")) stop("the random interaction classification is for two-way cross-classified models")
  spec$settings$cells <- isTRUE(random); spec
}

.cc_equations <- function(spec) {
  G <- .greek(); P <- names(spec$eq); Y <- paste0(toupper(spec$outcome), "_ijk")
  t1 <- paste0(G$p, "0jk")
  for (i in seq_len(nrow(spec$l1))) t1 <- c(t1, paste0(G$p, i, "jk*", toupper(spec$l1$var[i]), "_ijk"))
  out <- c("Level-1 model", paste0("    ", Y, " = ", paste(t1, collapse = " + "), " + e_ijk"),
           paste0("Level-2 model (j = row unit, k = column unit", if (isTRUE(spec$settings$cells)) "; d0jk = the effect of cell jk" else "", ")"))
  for (p in seq_along(P) - 1) {
    eq <- spec$eq[[P[p + 1]]]
    rhs <- paste0("\u03b8", p)
    for (s in seq_along(eq$row)) rhs <- c(rhs, paste0("(", G$g, p, s, if (eq$row[s] %in% eq$row_pr) paste0(" + c", p, s, "k"), ")*", toupper(eq$row[s]), "_j"))
    for (s in seq_along(eq$col)) rhs <- c(rhs, paste0("(", G$b, p, s, if (eq$col[s] %in% eq$col_pr) paste0(" + b", p, s, "j"), ")*", toupper(eq$col[s]), "_k"))
    if (eq$row_random) rhs <- c(rhs, paste0("b", p, "0j"))
    if (eq$col_random) rhs <- c(rhs, paste0("c", p, "0k"))
    if (p == 0 && isTRUE(spec$settings$cells)) rhs <- c(rhs, "d0jk")
    out <- c(out, paste0("    ", G$p, p, "jk = ", paste(rhs, collapse = " + ")))
  }
  out
}

#' @export
print.hlm_spec_crossed <- function(x, ...) {
  cat(switch(if (is.null(x$data$levels)) "crossed" else x$data$levels, hcm3 = .h3_equations(x), hlmhcm = .hh_equations(x), .cc_equations(x)), sep = "\n"); invisible(x) }

#' Run a cross-classified model
#' @param spec model specification.
#' @param method linear models: "ML" (full maximum likelihood, as in HLM's HCM2 and HCM3; the
#'   default) or "REML" (two-way crossed models only). Non-normal outcomes of HCM3 and HLMHCM
#'   models: "PQL" (the default and only method). Non-normal outcomes of two-way crossed models
#'   (and multiple-membership models): "PQL" by default (as HCM2), "Laplace" for full ML by the sparse
#'   Laplace approximation at the random effects' joint mode (the method for negative binomial and
#'   zero-inflated counts, see [outcome_distribution()]), or "SNUTS" for Bayesian estimation by NUTS
#'   preconditioned with that fit ([snuts()]).
#' @param cumulative three-level (HCM3) models only: `TRUE` for HCM3's cumulative
#'   Z-structure, in which column and cluster effects carry over to the row's later
#'   records (e.g. teacher effects that persist into later years). By default the
#'   specification's own setting (`crossed_spec_from_list()`'s `estimation$cumulative`).
#' @param time three-level models only: variable that orders each row's records for the
#'   cumulative Z-structure. By default the order of the level-1 data is used (HCM3
#'   uses the order of its level-1 file).
#' @param diagonal three-level models only: any of "row", "col", "cluster" to keep that
#'   covariance matrix of random effects diagonal.
#' @param compat HLMHCM models only: `TRUE` reproduces HLMHCM 8.2's variance-component
#'   chi-squares, including its slips (see the package's notes on HLMHCM), and, for
#'   non-normal outcomes, its PQL, whose linear predictor includes the outcome itself
#'   (eta = y + X theta + Z u, a slip in HLMHCM 8.2); `FALSE` (default) computes them as
#'   intended.
#' @export
run_crossed <- function(spec, method = NULL, cumulative = isTRUE(spec$settings$cumulative), time = NULL, diagonal = character(0), compat = FALSE, lrt = TRUE, df = NULL) {
  if (inherits(spec, "hlm_spec_mm")) return(run_mm(spec, method, df = df))
  method <- .xc_method(spec, method)
  dfm <- .ssx_df_check(df, method, spec)
  spec <- .apply_unit_center(spec)
  if (!is.null(spec$settings$bayes)) {
    if (isTRUE(spec$settings$cells)) stop("the random interaction classification is not available in Bayesian estimation")
    if (spec$data$levels %in% c("hcm3", "hlmhcm")) {
      if (length(diagonal)) stop("Bayesian HCM3 and HLMHCM models use full covariance matrices of random effects (no diagonal =)")
      return(.run_bayes_xc(spec, cumulative = cumulative, time = time))
    }
    return(.run_bayes(spec))
  }
  if (identical(spec$data$levels, "hlmhcm")) return(.run_hlmhcm(spec, diagonal = diagonal, compat = compat))
  if (identical(spec$data$levels, "hcm3")) return(.run_hcm3(spec, cumulative = cumulative, time = time, diagonal = diagonal))
  if (isTRUE(spec$settings$cells) && !identical(.or(spec$settings$family, "normal"), "normal")) stop("the random interaction classification is for linear models")
  # full ML by the sparse Laplace approximation (R/slap.R): counts always, other non-normal
  # outcomes when asked
  if (identical(method, "SNUTS")) return(.snuts_from(.run_crossed_lap(spec), spec))
  if (isTRUE(spec$settings$family %in% c("negbin", "zip", "zinb")) || (identical(method, "Laplace") && !identical(.or(spec$settings$family, "normal"), "normal")))
    return(.run_crossed_lap(spec))
  if (!is.null(spec$settings$family) && spec$settings$family %in% c("ordinal", "multinomial")) return(.run_crossed_cat(spec))
  if (!is.null(spec$settings$family) && spec$settings$family != "normal") return(.run_crossed_pql(spec))
  b <- .cc_build(spec)
  fin <- .cc_fit(b, method)
  fit <- .cc_result(spec, b, fin, method)
  if (lrt) fit$lrt <- .cc_lrt(fit)
  if (!is.null(dfm)) fit$small_sample <- .ss_attach(fit, dfm)
  fit
}

# The estimation methods each kind of cross-classified or multiple-membership model can use,
# the first its default (Dec 23, 2026: until then a method a model can't use was fitted by
# another without a word, PQL asked of an HCM3, HLMHCM or multiple-membership model with a
# non-normal outcome was refused, and full ML had to be asked for to get PQL). The app's
# engine checks the same rules, with the same messages (native/mod.rs's xc_method()).
.xc_methods <- function(kind, fam) {
  if (identical(fam, "normal")) return(if (identical(kind, "crossed")) c("ML", "REML") else "ML")
  if (kind %in% c("hcm3", "hlmhcm")) return("PQL")
  if (fam %in% c("negbin", "zip", "zinb") || (identical(kind, "mm") && fam %in% c("ordinal", "multinomial"))) return(c("Laplace", "SNUTS"))
  c("PQL", "Laplace", "SNUTS")
}

.or_list <- function(x) if (length(x) <= 1) x else paste(paste(x[-length(x)], collapse = ", "), "or", x[length(x)])

.xc_method <- function(spec, method) {
  if (!is.null(spec$settings$bayes)) return(.or(method, "ML"))
  fam <- .or(spec$settings$family, "normal")
  kind <- if (inherits(spec, "hlm_spec_mm")) "mm" else .or(spec$data$levels, "crossed")
  ok <- .xc_methods(kind, fam)
  if (is.null(method)) return(ok[1])
  if (length(method) == 1 && method %in% ok) return(method)
  nn <- !identical(fam, "normal")
  stop(switch(kind,
    hcm3 = if (nn) "three-level cross-classified models with a non-normal outcome use PQL, as in HCM3" else "three-level cross-classified models use full ML, as in HCM3",
    hlmhcm = if (nn) "HLMHCM models with a non-normal outcome use PQL" else "HLMHCM models use full ML",
    mm = if (nn) paste0("the estimation method for a multiple-membership model with this outcome is ", .or_list(ok)) else "multiple-membership models with a normal outcome use full ML",
    if (nn) paste0("the estimation method for a cross-classified model with this outcome is ", .or_list(ok)) else "the estimation method for a linear model is REML or ML"),
    call. = FALSE)
}

# design of a two-way cross-classified model: fixed effects X, row-effect and
# column-effect columns (random effects ordered by coefficient, then unit), d.f.
.cc_build <- function(spec) {
  d <- spec$data$l1; P <- names(spec$eq)
  used <- unique(c(spec$outcome, spec$l1$var, unlist(lapply(spec$eq, `[[`, "row")), unlist(lapply(spec$eq, `[[`, "col")),
                   spec$settings$trials, spec$settings$exposure))
  d <- d[stats::complete.cases(d[, used, drop = FALSE]), , drop = FALSE]
  y <- d[[spec$outcome]]; n <- length(y)
  x1 <- list(INTRCPT = rep(1, n))
  for (i in seq_len(nrow(spec$l1))) { v <- spec$l1$var[i]; x1[[toupper(v)]] <- if (spec$l1$center[i] == "grand") d[[v]] - mean(d[[v]]) else d[[v]] }
  rid <- match(d[[spec$data$row_id]], unique(d[[spec$data$row_id]])); cid <- match(d[[spec$data$col_id]], unique(d[[spec$data$col_id]]))
  R <- max(rid); C <- max(cid)
  X <- NULL; lab <- character(0); eqof <- character(0)
  for (p in seq_along(P) - 1) {
    eq <- spec$eq[[P[p + 1]]]; x <- x1[[P[p + 1]]]
    X <- cbind(X, x); lab <- c(lab, paste0("\u03b8", p))
    for (s in seq_along(eq$row)) { X <- cbind(X, x * d[[eq$row[s]]]); lab <- c(lab, paste0("\u03b3", p, s)) }
    for (s in seq_along(eq$col)) { X <- cbind(X, x * d[[eq$col[s]]]); lab <- c(lab, paste0("\u03b2", p, s)) }
    eqof <- c(eqof, rep(P[p + 1], 1 + length(eq$row) + length(eq$col)))
  }
  colnames(X) <- lab
  zr <- list(); zc <- list()
  for (pp in P) {
    eq <- spec$eq[[pp]]; x <- x1[[pp]]
    if (eq$row_random) zr[[paste0(pp, "/ICPTROW")]] <- x
    for (v in eq$col_pr) zr[[paste0(pp, "/", toupper(v))]] <- x * d[[v]]
    if (eq$col_random) zc[[paste0(pp, "/ICPTCOL")]] <- x
    for (v in eq$row_pr) zc[[paste0(pp, "/", toupper(v))]] <- x * d[[v]]
  }
  rr <- names(zr); cr <- names(zc); qr <- length(rr); qc <- length(cr)
  # the random interaction classification: an intercept effect for each row x column cell
  # (Hedeker; Leckie, 2013, Module 12)
  cells <- isTRUE(spec$settings$cells)
  kid <- if (cells) { kk <- paste(rid, cid, sep = "\r"); match(kk, unique(kk)) } else integer(0)
  K <- if (cells) max(kid) else 0L; qk <- as.integer(cells)
  Zr <- if (qr) do.call(cbind, lapply(seq_len(qr), function(a) { M <- matrix(0, n, R); M[cbind(seq_len(n), rid)] <- zr[[a]]; M })) else matrix(0, n, 0)
  Zc <- if (qc) do.call(cbind, lapply(seq_len(qc), function(a) { M <- matrix(0, n, C); M[cbind(seq_len(n), cid)] <- zc[[a]]; M })) else matrix(0, n, 0)
  # approximate d.f., following HCM2 8.2 in batch (and Windows) mode, checked on 17 runs:
  #  - a row-predictor effect in an equation with random column effects: R - q_row - (row
  #    predictors in that equation); a column-predictor effect in an equation with random
  #    row effects: C - q_col - (column predictors in that equation);
  #  - theta and every other predictor effect: N - R q_row - C q_col - F, with F the number
  #    of those other predictor effects.
  #  (HCM2 run interactively printed different d.f. for the same model.)
  .hasc <- function(e) e$col_random || length(e$row_pr) > 0
  .hasb <- function(e) e$row_random || length(e$col_pr) > 0
  F_other <- sum(vapply(spec$eq, function(e) (if (.hasc(e)) 0 else length(e$row)) + (if (.hasb(e)) 0 else length(e$col)), 1))
  df_N <- n - R * qr - C * qc - K * qk - F_other
  df <- numeric(0)
  for (pp in P) { eq <- spec$eq[[pp]]
    df <- c(df, df_N)
    for (v in eq$row) df <- c(df, if (.hasc(eq)) R - qr - length(eq$row) else df_N)
    for (v in eq$col) df <- c(df, if (.hasb(eq)) C - qc - length(eq$col) else df_N) }
  names(df) <- lab
  # coefficients per equation, for the chi-square d.f.
  ncoef <- vapply(P, function(pp) sum(eqof == pp), 1)
  Zk <- if (cells) { M <- matrix(0, n, K); M[cbind(seq_len(n), kid)] <- 1; M } else matrix(0, n, 0)
  list(d = d, y = y, n = n, X = X, lab = lab, Z = cbind(Zr, Zc, Zk), qr = qr, qc = qc, qk = qk, K = K, kid = kid, R = R, C = C, rr = rr, cr = cr,
       zrm = if (qr) do.call(cbind, zr) else matrix(0, n, 0), zcm = if (qc) do.call(cbind, zc) else matrix(0, n, 0),
       rid = rid, cid = cid, df = df, ncoef = ncoef)
}

# ML (or REML) fit; w = level-1 weights (level-1 variance sigma2 / w), fix_s2 = TRUE
# fixes sigma2 at 1 (the working model of PQL)
.cc_fit <- function(b, method = "ML", w = NULL, yy_ = NULL, th0 = NULL, fix_s2 = FALSE, newton_only = FALSE) {
  y <- if (is.null(yy_)) b$y else yy_; X <- b$X; Z <- b$Z; qr <- b$qr; qc <- b$qc; R <- b$R; C <- b$C; n <- b$n
  if (!is.null(w)) { sw <- sqrt(w); X <- X * sw; Z <- Z * sw; y <- y * sw }
  ZZ <- crossprod(Z); ZX <- crossprod(Z, X); Zy <- crossprod(Z, y); XX <- crossprod(X); Xy <- crossprod(X, y); yy <- sum(y^2)
  p <- ncol(X); reml <- method == "REML"
  qk <- .or(b$qk, 0L); K <- .or(b$K, 0L)
  Lam <- function(th) {
    Lr <- .theta_to_L(th[seq_len(qr * (qr + 1) / 2)], qr, FALSE); Lc <- .theta_to_L(th[qr * (qr + 1) / 2 + seq_len(qc * (qc + 1) / 2)], qc, FALSE)
    L <- as.matrix(Matrix_bdiag(kronecker(Lr, diag(R)), kronecker(Lc, diag(C))))
    Lk <- if (qk) matrix(th[length(th)], 1, 1) else matrix(0, 0, 0)
    if (qk) L <- Matrix_bdiag(L, diag(th[length(th)], K))
    list(L = L, Lr = Lr, Lc = Lc, Lk = Lk)
  }
  # (with a random interaction classification the random effects are many: sparse matrices)
  sp <- qk > 0
  if (sp) { ZZs <- Matrix::Matrix(ZZ, sparse = TRUE); ch0 <- NULL }
  prof <- function(th, detail = FALSE) {
    l <- Lam(th); L <- l$L
    if (sp) {
      Ls <- Matrix::Matrix(L, sparse = TRUE)
      A <- Matrix::forceSymmetric(Matrix::crossprod(Ls, ZZs %*% Ls) + Matrix::Diagonal(ncol(Z)))
      ch <- tryCatch(if (is.null(ch0)) Matrix::Cholesky(A, perm = TRUE, LDL = FALSE) else Matrix::update(ch0, A), error = function(e) NULL)
      if (is.null(ch)) return(1e100)
      if (is.null(ch0)) ch0 <<- ch
      LZX <- as.matrix(Matrix::crossprod(Ls, ZX)); LZy <- as.matrix(Matrix::crossprod(Ls, Zy))
      AiX <- as.matrix(Matrix::solve(ch, LZX, system = "A")); Aiy <- as.matrix(Matrix::solve(ch, LZy, system = "A"))
      XMX <- XX - crossprod(LZX, AiX); XMy <- drop(Xy - crossprod(LZX, Aiy)); yMy <- yy - sum(LZy * Aiy)
      ldA <- 2 * as.numeric(Matrix::determinant(ch, logarithm = TRUE, sqrt = TRUE)$modulus)
      Rc <- NULL
    } else {
    A <- diag(ncol(Z)) + t(L) %*% ZZ %*% L
    Rc <- tryCatch(chol(A), error = function(e) NULL); if (is.null(Rc)) return(1e100)
    W1 <- backsolve(Rc, t(L) %*% ZX, transpose = TRUE); w2 <- backsolve(Rc, t(L) %*% Zy, transpose = TRUE)
    XMX <- XX - crossprod(W1); XMy <- drop(Xy - crossprod(W1, w2)); yMy <- yy - sum(w2^2)
    ldA <- 2 * sum(log(diag(Rc)))
    }
    Rx <- tryCatch(chol(XMX), error = function(e) NULL); if (is.null(Rx)) return(1e100)
    g <- backsolve(Rx, backsolve(Rx, XMy, transpose = TRUE)); qf <- yMy - sum(g * XMy)
    nn <- if (reml) n - p else n
    if (fix_s2) { s2 <- 1; dev <- nn * log(2 * pi) + ldA + qf }
    else { s2 <- qf / nn; dev <- nn * log(2 * pi * s2) + ldA + nn }
    if (reml) dev <- dev + 2 * sum(log(diag(Rx)))
    if (!detail) return(dev)
    # empirical Bayes estimates of the random effects (u = L v)
    v <- if (sp) as.matrix(Matrix::solve(ch, Matrix::crossprod(Ls, Zy - ZX %*% g), system = "A"))
         else backsolve(Rc, backsolve(Rc, t(L) %*% (Zy - ZX %*% g), transpose = TRUE))
    list(dev = dev, gamma = g, s2 = s2, Rx = Rx, Lr = l$Lr, Lc = l$Lc, Lk = l$Lk, u = drop(L %*% v), th = th)
  }
  if (is.null(th0)) th0 <- c(if (qr) diag(0.5, qr)[lower.tri(diag(qr), TRUE)], if (qc) diag(0.5, qc)[lower.tri(diag(qc), TRUE)], if (qk) 0.5)
  if (newton_only && length(th0)) {
    # (PQL once the fixed effects change by less than 1e-4: Newton steps from the previous
    # estimates, which stay put at the noise floor, as the HLMSteps engine's search)
    pn <- .newton_polish(th0, prof, skip_tiny = TRUE)
    out <- prof(pn$par, TRUE); out$iter <- list(kind = "search", iterations = 0, newton = pn$iterations); return(out)
  }
  r <- .nlminb_guarded(th0, prof, control = list(rel.tol = 1e-12, eval.max = 5000, iter.max = 2000))
  r2 <- stats::optim(r$par, prof, method = "BFGS", control = list(reltol = 1e-14, maxit = 2000))
  if (r2$value < r$objective) r$par <- r2$par
  # (Newton steps finish the search, as the HLMSteps engine's does: PQL then takes the same
  # macro iterations in both; Dec 4, 2026)
  pn <- if (length(r$par)) .newton_polish(r$par, prof) else list(par = r$par, iterations = 0L)
  out <- prof(pn$par, TRUE); out$iter <- .iter_opt(r, r2, newton = pn$iterations, what = if (reml) "restricted likelihood" else "likelihood"); out
}

.cc_result <- function(spec, b, fin, method) {
  lab <- b$lab
  g <- stats::setNames(drop(fin$gamma), lab); V <- fin$s2 * chol2inv(fin$Rx); dimnames(V) <- list(lab, lab)
  Tr <- fin$s2 * tcrossprod(fin$Lr); Tc <- fin$s2 * tcrossprod(fin$Lc)
  dimnames(Tr) <- list(b$rr, b$rr); dimnames(Tc) <- list(b$cr, b$cr)
  qk <- .or(b$qk, 0L)
  # (HCM2's chi-square tests have no place for the cells' effects)
  chi <- if (!qk) .cc_chisq_df(.cc_chisq(b$y - drop(b$X %*% g), fin$s2, Tr, b$zrm, b$rid, b$zcm, b$cid), b)
  Tk <- if (qk) matrix(fin$s2 * fin$Lk[1, 1]^2, 1, 1, dimnames = list("INTRCPT/ICPTCELL", "INTRCPT/ICPTCELL"))
  p <- ncol(b$X)
  structure(list(spec = spec, gamma = g, vcov = V, sigma2 = fin$s2, tau_row = Tr, tau_col = Tc, tau_cell = Tk, deviance = fin$dev, df = b$df,
                 n = b$n, rows = b$R, cols = b$C, cells = if (qk) b$K, method = method, chisq = chi, build = b, fin = fin,
                 npar = (if (method == "ML") p else 0) + 1 + b$qr * (b$qr + 1) / 2 + b$qc * (b$qc + 1) / 2 + qk),
            class = "hlm_crossed_fit") |> (\(f) { f$iter_info <- fin$iter; f })()
}

# chi-square d.f. as HCM2 prints them in batch/Windows mode: units used minus the
# number of fixed effects in that coefficient's equation
.cc_chisq_df <- function(chi, b) {
  k <- function(nm) b$ncoef[sub("/.*", "", nm)]
  chi$row_dfs <- stats::setNames(chi$row_df - k(b$rr), b$rr); chi$col_dfs <- stats::setNames(chi$col_df - k(b$cr), b$cr)
  chi
}

Matrix_bdiag <- function(A, B) {
  out <- matrix(0, nrow(A) + nrow(B), ncol(A) + ncol(B))
  if (length(A)) out[seq_len(nrow(A)), seq_len(ncol(A))] <- A
  if (length(B)) out[nrow(A) + seq_len(nrow(B)), ncol(A) + seq_len(ncol(B))] <- B
  out
}

# Likelihood-ratio tests of each classification of a linear two-way model (rows, columns and, if
# the model has them, cells): the model refitted without that classification's random effects;
# REML fits compare restricted likelihoods (the fixed effects are the same). One variance dropped:
# a 50:50 mixture of chi-squares with 0 and 1 d.f.; more: chi-square, conservative.
.cc_lrt <- function(fit) {
  spec <- fit$spec; b <- fit$build; out <- list(); D <- spec$data
  q <- c(rows = b$qr, cols = b$qc, cells = .or(b$qk, 0L))
  for (side in names(q)[q > 0]) {
    s0 <- spec
    if (side == "rows") for (p in names(s0$eq)) { s0$eq[[p]]$row_random <- FALSE; s0$eq[[p]]$col_pr <- character(0) }
    if (side == "cols") for (p in names(s0$eq)) { s0$eq[[p]]$col_random <- FALSE; s0$eq[[p]]$row_pr <- character(0) }
    if (side == "cells") s0$settings$cells <- FALSE
    b0 <- .cc_build(s0)
    d0 <- if (b0$qr + b0$qc + .or(b0$qk, 0L) > 0) .cc_fit(b0, fit$method)$dev else {
      X <- b$X; n <- b$n; pp <- ncol(X); r <- stats::lm.fit(X, b$y)$residuals; nn <- if (fit$method == "REML") n - pp else n
      nn * (log(2 * pi * sum(r^2) / nn) + 1) + if (fit$method == "REML") 2 * sum(log(abs(diag(qr.R(qr(X)))))) else 0 }
    df <- q[[side]] * (q[[side]] + 1) / 2; lr <- max(0, d0 - fit$deviance)
    out[[side]] <- list(side = side, label = switch(side, rows = toupper(D$row_id), cols = toupper(D$col_id), cells = "cells"),
                        deviance0 = d0, lr = lr, df = df, p = if (df == 1) 0.5 * stats::pchisq(lr, 1, lower.tail = FALSE) else stats::pchisq(lr, df, lower.tail = FALSE),
                        mixture = df == 1)
  }
  out
}

# Coverage intervals, shares of the variance and Hedeker's intraclass correlations for linear
# two-way models: the intercept's row, column (and cell) variances with level-1 predictors at 0.
.cc_interpret <- function(fit) {
  D <- fit$spec$data; g <- fit$gamma; b <- fit$build; R <- toupper(D$row_id); C <- toupper(D$col_id)
  cov <- list()
  one <- function(Tm, side, label) for (k in seq_len(NROW(Tm))) {
    nm <- rownames(Tm)[k]; p <- sub("/.*", "", nm); term <- sub(".*/", "", nm); e <- fit$spec$eq[[p]]
    st <- cumsum(c(1, b$ncoef))[match(p, names(b$ncoef))]
    # the fixed effect the random effect varies around: the equation's theta, or a predictor's coefficient
    j <- if (term %in% c("ICPTROW", "ICPTCOL", "ICPTCELL")) st else if (term %in% toupper(e$row)) st + match(term, toupper(e$row))
         else st + length(e$row) + match(term, toupper(e$col))
    ctr <- unname(g[j]); sd <- sqrt(Tm[k, k])
    cov[[length(cov) + 1]] <<- list(side = side, label = label, effect = nm, center = ctr, sd = sd, lower = ctr - 1.96 * sd, upper = ctr + 1.96 * sd)
  }
  one(fit$tau_row, "rows", R); one(fit$tau_col, "cols", C); one(fit$tau_cell, "cells", "cells")
  s2 <- fit$sigma2
  cov[[length(cov) + 1]] <- list(side = "level1", label = "level 1", effect = "e", center = 0, sd = sqrt(s2), lower = -1.96 * sqrt(s2), upper = 1.96 * sqrt(s2))
  ti <- function(Tm, nm) if (length(Tm) && nm %in% rownames(Tm)) Tm[nm, nm] else 0
  tr <- ti(fit$tau_row, "INTRCPT/ICPTROW"); tc <- ti(fit$tau_col, "INTRCPT/ICPTCOL"); tk <- ti(fit$tau_cell, "INTRCPT/ICPTCELL")
  tot <- tr + tc + tk + s2
  out <- list(coverage = cov)
  if (tr + tc + tk > 0) {
    out$shares <- c(list(list(part = R, value = tr / tot), list(part = C, value = tc / tot)), if (length(fit$tau_cell)) list(list(part = "cells", value = tk / tot)),
                    list(list(part = "level 1", value = s2 / tot)))
    out$icc <- list(list(pair = paste0("the same ", R, " unit, different ", C, " units"), value = tr / tot),
                    list(pair = paste0("the same ", C, " unit, different ", R, " units"), value = tc / tot),
                    list(pair = paste0("the same ", R, " and ", C, " units"), value = (tr + tc + tk) / tot))
  }
  out
}

.cc_interp_lines <- function(fit) {
  o <- character(0); add <- function(...) o <<- c(o, sprintf(...))
  if (length(fit$lrt)) {
    add("Likelihood-ratio tests of each classification (the model refitted without its random effects%s)", if (fit$method == "REML") "; restricted likelihoods" else "")
    for (t in fit$lrt) add("  %-12s deviance without %s, LR = %.3f, d.f. = %d, p %s%s", t$label, formatC(t$deviance0, format = "f", digits = 3), t$lr, as.integer(t$df),
                           if (t$p < 0.001) "< 0.001" else paste0("= ", formatC(t$p, format = "f", digits = 3)),
                           if (t$mixture) " (50:50 mixture of chi-squares with 0 and 1 d.f.)" else " (conservative)")
    add("")
  }
  I <- .cc_interpret(fit)
  add("95%% coverage intervals (the fixed effect +/- 1.96 SD)")
  for (c in I$coverage) add("  %-28s %10s +/- 1.96 x %-9s = (%s, %s)", if (c$side == "level1") "level 1" else paste(c$label, c$effect), .fmt(c$center), formatC(c$sd, format = "f", digits = 5),
                            formatC(c$lower, format = "f", digits = 3), formatC(c$upper, format = "f", digits = 3))
  if (length(I$icc)) {
    add(""); add("Shares of the variance (intercept, level-1 predictors at 0): %s", paste(vapply(I$shares, function(v) sprintf("%s %.3f", v$part, v$value), ""), collapse = ", "))
    add(""); add("Intraclass correlations of two level-1 units' outcomes (Hedeker)")
    for (v in I$icc) add("  %-56s %7.3f", v$pair, v$value)
  }
  o
}

#' @export
print.hlm_crossed_fit <- function(x, ...) {
  G <- .greek()
  cat("Cross-classified model,", switch(x$method, REML = "restricted maximum likelihood", PQL = paste0(x$family, " outcome, unit-specific model, full PQL (as in HLM's HCM2)"),
      "full maximum likelihood (as in HLM's HCM2)"), "\n")
  cat("Level-1 units:", x$n, "  Row units:", x$rows, "  Column units:", x$cols, if (length(x$cells)) paste("  Cells:", x$cells), "\n\n")
  cat(.cc_equations(x$spec), sep = "\n")
  if (!is.na(x$sigma2)) cat("\n", G$s, " = ", formatC(x$sigma2, format = "f", digits = 5), "\n", sep = "")
  pr <- function(Tm, nm) { if (!length(Tm)) return(); cat("\n", nm, "\n", sep = ""); for (i in seq_len(nrow(Tm)))
    cat(sprintf("  %-20s", rownames(Tm)[i]), paste(formatC(Tm[i, ], format = "f", digits = 5, width = 11), collapse = ""), "\n", sep = "") }
  pr(x$tau_row, paste(G$t, "(rows, b)")); pr(x$tau_col, paste(G$t, "(columns, c)")); pr(x$tau_cell, paste(G$t, "(cells, d)"))
  if (!is.null(x$chisq)) {
    cat("\nVariance components (chi-square tests as in HCM2)\n")
    cat(sprintf("  %-20s %12s %6s %12s %8s\n", "Random effect", "Variance", "d.f.", "Chi-square", "p-value"))
    vr <- if (length(x$tau_row)) diag(x$tau_row) else numeric(0); vcl <- if (length(x$tau_col)) diag(x$tau_col) else numeric(0)
    for (k in seq_along(vr)) cat(sprintf("  %-20s %12s %6d %12.5f %8s\n", names(vr)[k], .fmt(vr[k], 5), as.integer(x$chisq$row_dfs[k]), x$chisq$row[k], .fmt_p(p_chisq(x$chisq$row[k], x$chisq$row_dfs[k]))))
    for (k in seq_along(vcl)) cat(sprintf("  %-20s %12s %6d %12.5f %8s\n", names(vcl)[k], .fmt(vcl[k], 5), as.integer(x$chisq$col_dfs[k]), x$chisq$col[k], .fmt_p(p_chisq(x$chisq$col[k], x$chisq$col_dfs[k]))))
  }
  if (!is.na(x$deviance)) cat("\nDeviance =", formatC(x$deviance, format = "f", digits = 6), "\nNumber of estimated parameters =", x$npar, "\n")
  cat("\n")
  se <- sqrt(diag(x$vcov)); z <- x$gamma / se
  ss <- x$small_sample
  if (!is.null(ss)) { se <- ss$se; z <- x$gamma / se }
  cat(sprintf("%-14s %12s %12s %9s %8s %8s\n", "Fixed effect", "Coefficient", "SE", "t-ratio", if (is.null(ss)) "d.f." else .ssx_head(ss), "p-value"))
  for (i in seq_along(x$gamma)) cat(sprintf("%s %12s %12s %9.3f %8s %8s\n", format(names(x$gamma)[i], width = 14), .fmt(x$gamma[i]), .fmt(se[i]), z[i],
                                            if (is.null(ss)) as.character(as.integer(x$df[i])) else sprintf("%.2f", ss$df[i]), .fmt_p(p_t(z[i], if (is.null(ss)) x$df[i] else ss$df[i]))))
  if (!is.null(ss)) cat(.ssx_notes(ss), sep = "\n")
  if (x$method %in% c("ML", "REML") && is.finite(x$sigma2) && !inherits(x, c("hlm_hcm3_fit", "hlm_hlmhcm_fit"))) { cat("\n"); cat(.cc_interp_lines(x), sep = "\n") }
  if (identical(x$method, "PQL")) {
    lab <- if (x$family == "poisson") "Event rate ratio" else "Odds ratio"
    cat(sprintf("\n%-14s %12s %14s %20s\n", "Fixed effect", "Coefficient", lab, "95% interval"))
    for (i in seq_along(x$gamma)) { tq <- stats::qt(0.975, x$df[i])
      cat(sprintf("%s %12s %14.6f %20s\n", format(names(x$gamma)[i], width = 14), .fmt(x$gamma[i]), exp(x$gamma[i]),
                  sprintf("(%.3f,%.3f)", exp(x$gamma[i] - tq * se[i]), exp(x$gamma[i] + tq * se[i])))) }
  }
  ii <- iteration_info(x); if (!is.null(ii)) cat("\n", ii$text, "\n", sep = "")
  .print_boundary(x)
  invisible(x)
}

# HCM2's chi-square tests for the variance components (found by decompiling hcm2.exe
# and checked against its output). Column units first: for column k,
#   A = Z_k'Z_k - sum_r Z_k'Z_r M_r Z_r'Z_k,  c = Z_k'e - sum_r Z_k'Z_r M_r Z_r'e,
# with M_r = (Z_r'Z_r + sigma2 T_row^-1)^-1 (the row effects integrated out; the
# sum is over the rows that share cases with column k, Z_r'e over the whole row),
# b_k = A^-1 c and chi-square_q = sum_k b_kq^2 / (sigma2 [A^-1]_qq).
# Row units: OLS within the row of e minus the column estimates b_k, divided by
# sigma2 (Z_r'Z_r)^-1. d.f. = number of units used (units whose matrix can be
# inverted with condition number below 1e6 times its size).
.cc_chisq <- function(e, s2, Tr, zr, rid, zc, cid) {
  qr <- ncol(zr); qc <- ncol(zc); R <- max(rid); C <- max(cid)
  good <- function(A) .spd_ok(A)
  bc <- matrix(0, C, qc); colchi <- numeric(qc); ncol_ok <- 0
  Tinv <- if (qr) tryCatch(solve(Tr), error = function(e) MASS_ginv(Tr)) else NULL
  Mr <- lapply(seq_len(R), function(r) if (qr) { i <- rid == r; solve(crossprod(zr[i, , drop = FALSE]) + s2 * Tinv) })
  Zre <- lapply(seq_len(R), function(r) if (qr) crossprod(zr[rid == r, , drop = FALSE], e[rid == r]))
  if (qc) for (k in seq_len(C)) {
    i <- cid == k; A <- crossprod(zc[i, , drop = FALSE]); cv <- crossprod(zc[i, , drop = FALSE], e[i])
    if (qr) for (r in unique(rid[i])) {
      ik <- i & rid == r; B <- crossprod(zc[ik, , drop = FALSE], zr[ik, , drop = FALSE])
      A <- A - B %*% Mr[[r]] %*% t(B); cv <- cv - B %*% Mr[[r]] %*% Zre[[r]]
    }
    if (!good(A)) next
    Ai <- solve(A); b <- drop(Ai %*% cv); bc[k, ] <- b
    colchi <- colchi + b^2 / (s2 * diag(Ai)); ncol_ok <- ncol_ok + 1
  }
  rowchi <- numeric(qr); nrow_ok <- 0
  if (qr) {
    ec <- e - if (qc) rowSums(zc * bc[cid, , drop = FALSE]) else 0
    for (r in seq_len(R)) {
      i <- rid == r; A <- crossprod(zr[i, , drop = FALSE]); if (!good(A)) next
      Ai <- solve(A); b <- drop(Ai %*% crossprod(zr[i, , drop = FALSE], ec[i]))
      rowchi <- rowchi + b^2 / (s2 * diag(Ai)); nrow_ok <- nrow_ok + 1
    }
  }
  list(row = stats::setNames(rowchi, colnames(zr)), col = stats::setNames(colchi, colnames(zc)), row_df = nrow_ok, col_df = ncol_ok)
}
MASS_ginv <- function(A) { s <- svd(A); d <- ifelse(s$d > 1e-10 * max(s$d), 1 / s$d, 0); s$v %*% (d * t(s$u)) }

# Non-normal outcomes in two-way cross-classified models (HCM2): unit-specific PQL,
# as HCM2 does ("full PQL"). Each macro iteration fits the linear working model
# z = eta + (y - mu)/v(mu) with level-1 variances 1/v(mu) (sigma2 = 1) by full ML and
# updates eta with the empirical Bayes row and column effects; it stops when the
# fixed effects change by less than 1e-10. Chi-squares use the same working model.
.run_crossed_pql <- function(spec) {
  b <- .cc_build(spec); fam <- .family(spec$settings$family)
  nt <- if (is.null(spec$settings$trials)) rep(1, b$n) else b$d[[spec$settings$trials]]
  off <- if (is.null(spec$settings$exposure)) rep(0, b$n) else log(b$d[[spec$settings$exposure]])
  od <- isTRUE(spec$settings$overdispersion)    # sigma^2 estimated instead of fixed at 1
  if (b$qr + b$qc == 0) stop("the model has no random effects")
  g <- if (fam$link == "log") stats::glm.fit(b$X, b$y, offset = off, family = stats::poisson())$coefficients else
    stats::glm.fit(b$X, b$y / nt, weights = nt, offset = off, family = stats::binomial())$coefficients
  rp <- rep(0, b$n); th <- NULL; micro <- 0; ch <- Inf
  for (it in 1:500) {
    eta <- drop(b$X %*% g) + off + rp
    mu <- fam$mu(eta, nt); w <- fam$v(mu, nt); z <- eta - off + (b$y - mu) / w
    fin <- .cc_fit(b, "ML", w = w, yy_ = z, th0 = th, fix_s2 = !od, newton_only = it > 1 && ch < 1e-4)
    th <- fin$th; gnew <- drop(fin$gamma); rp <- drop(b$Z %*% fin$u)
    micro <- micro + .or(fin$iter$iterations, 0) + .or(fin$iter$check, 0) + .or(fin$iter$newton, 0)
    ch <- max(abs(gnew - g)); g <- gnew
    if (it > 1 && ch < 1e-10) break
  }
  out <- .cc_result(spec, b, fin, "PQL")
  sw <- sqrt(w); e <- (z - drop(b$X %*% g)) * sw
  chi <- .cc_chisq(e, if (od) fin$s2 else 1, out$tau_row, b$zrm * sw, b$rid, b$zcm * sw, b$cid)
  out$chisq <- .cc_chisq_df(chi, b)
  out$sigma2 <- if (od) fin$s2 else NA; out$deviance <- NA; out$npar <- NA
  out$family <- spec$settings$family; out$iterations <- it; out$converged <- it < 500
  out$iter_info <- .iter_pql(it, micro)
  out$w <- w; out$fin$u <- fin$u
  out
}

# Ordinal and multinomial outcomes in two-way cross-classified models (HCM2's
# NONLIN:ORDINAL,M and NONLIN:MULTINOMIAL,M), by PQL: the categorical working model of
# the two-level case (one row per case and category, whitened case by case) fitted by
# full ML with crossed row and column random effects and sigma^2 = 1. Ordinal models
# add thresholds THOLD2..; multinomial models give every category its own fixed effects
# and random effects (with covariances across categories), against the last category.
.run_crossed_cat <- function(spec) {
  b <- .cc_build(spec); fam <- spec$settings$family; M <- spec$settings$categories; Cc <- M - 1
  lev <- sort(unique(b$y)); if (length(lev) != M) stop(sprintf("the outcome has %d categories, not %d", length(lev), M))
  y <- match(b$y, lev) - 1; n <- b$n; p <- ncol(b$X)
  if (b$qr + b$qc == 0) stop("the model has no random effects")
  rows <- function(m) seq(m + 1, by = Cc, length.out = n)
  long <- function(A, sep) { if (!ncol(A)) return(matrix(0, n * Cc, 0))
    if (!sep) { L <- matrix(0, n * Cc, ncol(A)); for (m in 0:(Cc - 1)) L[rows(m), ] <- A; return(L) }
    L <- matrix(0, n * Cc, ncol(A) * Cc); for (m in 0:(Cc - 1)) L[rows(m), m * ncol(A) + seq_len(ncol(A))] <- A; L }
  sep <- fam == "multinomial"
  if (sep) {
    X <- long(b$X, TRUE); xlab <- paste0(rep(b$lab, Cc), "(", rep(0:(Cc - 1), each = p), ")")
    df <- rep(b$df, Cc)
  } else {
    if (!"INTRCPT" %in% names(spec$eq)) stop("ordinal models need the level-1 intercept")
    X <- cbind(long(b$X, FALSE), matrix(0, n * Cc, Cc - 1))
    for (m in seq_len(Cc - 1)) X[rows(m), p + m] <- 1
    xlab <- c(b$lab, if (Cc > 1) paste0("THOLD", 2:Cc) else character(0)); df <- c(b$df, rep(b$df[1], Cc - 1))
  }
  colnames(X) <- xlab; names(df) <- xlab
  zr <- long(b$zrm, sep); zc <- long(b$zcm, sep)
  rid <- rep(b$rid, each = Cc); cid <- rep(b$cid, each = Cc)
  lab_r <- if (sep) paste0(rep(b$rr, Cc), "(", rep(0:(Cc - 1), each = b$qr), ")") else b$rr
  lab_c <- if (sep) paste0(rep(b$cr, Cc), "(", rep(0:(Cc - 1), each = b$qc), ")") else b$cr
  Zr <- as.matrix(.h3_zfac(zr, rid, b$R, rid, seq_along(rid), FALSE)); Zc <- as.matrix(.h3_zfac(zc, cid, b$C, rid, seq_along(rid), FALSE))
  g <- rep(0, ncol(X)); if (!sep && Cc > 1) g[p + seq_len(Cc - 1)] <- seq_len(Cc - 1)
  rp <- rep(0, n * Cc); th <- NULL; dg <- c(FALSE, FALSE); ch <- Inf
  for (it in 1:500) {
    eta <- matrix(drop(X %*% g) + rp, n, Cc, byrow = TRUE)
    wk <- .cat_working(eta, y, fam)
    facs <- list(row = list(Z = Matrix::Matrix(.cat_apply(wk$A, Zr), sparse = TRUE), q = ncol(zr), U = b$R),
                 col = list(Z = Matrix::Matrix(.cat_apply(wk$A, Zc), sparse = TRUE), q = ncol(zc), U = b$C))
    fin <- .xc_fit(as.vector(t(wk$Az)), .cat_apply(wk$A, X), facs, dg, fix_s2 = TRUE, th0 = th, newton_only = it > 1 && ch < 1e-4)
    th <- fin$th; gnew <- drop(fin$gamma); rp <- drop(cbind(Zr, Zc) %*% as.numeric(fin$u))
    ch <- max(abs(gnew - g)); g <- gnew
    if (it > 1 && ch < 1e-9) break
  }
  V <- as.matrix(fin$V); dimnames(V) <- list(xlab, xlab)
  Tr <- as.matrix(fin$T[[1]]); Tc <- as.matrix(fin$T[[2]]); dimnames(Tr) <- list(lab_r, lab_r); dimnames(Tc) <- list(lab_c, lab_c)
  structure(list(spec = spec, gamma = stats::setNames(g, xlab), vcov = V, sigma2 = NA, tau_row = Tr, tau_col = Tc, deviance = NA,
                 df = df, n = n, rows = b$R, cols = b$C, method = "PQL", family = fam, categories = M, iterations = it,
                 converged = it < 500, build = b, npar = NA),
            class = c("hlm_crossed_cat_fit", "hlm_crossed_fit"))
}


#' Center row, column or cluster predictors around their grand mean (cross-classified models)
#'
#' As HCM2, HCM3 and HLMHCM do with a `,2` after a row, column or cluster predictor in a
#' command file: the predictor is centered around its mean over the row (column, cluster)
#' units in the analysis sample, each unit counted once (SSI's Scotland example: DEPRIVE
#' centered at its mean over the 524 neighbourhoods that have pupils, 0.03715).
#' @param spec a cross-classified specification.
#' @param vars row, column or cluster variables.
#' @export
center_units_crossed <- function(spec, vars) {
  d <- spec$data
  ok <- vars %in% c(d$rowvars, d$colvars, d$clusvars, d$l2vars)
  if (!all(ok)) stop("not row, column or cluster variables: ", paste(vars[!ok], collapse = ", "))
  spec$settings$unit_center <- unique(c(spec$settings$unit_center, vars))
  spec
}

.apply_unit_center <- function(spec) {
  vars <- spec$settings$unit_center; if (!length(vars)) return(spec)
  d <- spec$data; l1 <- d$l1
  ok <- stats::complete.cases(l1[, intersect(c(spec$outcome, spec$l1$var), names(l1)), drop = FALSE])
  means <- numeric(0)
  for (v in vars) {
    id <- if (v %in% d$rowvars) d$row_id else if (v %in% d$colvars) d$col_id else if (v %in% d$clusvars) d$clus_id else d$id2
    u <- !duplicated(l1[[id]]) & ok & !is.na(l1[[v]])
    m <- mean(l1[[v]][u]); means[v] <- m
    l1[[v]] <- l1[[v]] - m
  }
  spec$data$l1 <- l1; spec$settings$unit_center_means <- means; spec$settings$unit_center <- NULL
  spec
}
