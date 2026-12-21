# Residual files for cross-classified models, as HCM2, HCM3 and HLMHCM write them
# (checked against their Stata residual files). For each unit of each random factor:
# the empirical Bayes residuals (posterior means) EB0, EB1, ... and their posterior
# (co)variances PVac, the lower triangle by rows (HLM names them PV0; PV1, PV1; PV2, PV2, PV2, ...),
# from the joint posterior of all the random effects given the data and the estimated
# fixed effects: sigma2 Lambda (Lambda' Z'Z Lambda + I)^-1 Lambda'. Unlike HLM2's PV
# columns, these leave out the uncertainty in the fixed effects (as HLM3's do).
# The level-1 file has L1RESID = y - FITVAL, FITVAL = X g + Z u, and SIGMA = sigma.

.cc_post <- function(object) {
  f <- object$fin; b <- object$build
  if (inherits(object, c("hlm_hcm3_fit", "hlm_hlmhcm_fit"))) {
    m <- ncol(f$Lam); Ai <- Matrix::solve(f$ch, Matrix::Diagonal(m), system = "A")
    P <- as.matrix(f$Lam %*% Ai %*% Matrix::t(f$Lam)) * f$s2
    # (a PQL fit's f$Z is the weighted working model's: its unweighted Z u is f$rp)
    fitted <- drop(b$X %*% f$gamma) + if (!is.null(f$rp)) f$rp else drop(as.matrix(f$Z %*% f$u))
    return(list(u = f$u, P = P, fitted = fitted, s2 = f$s2))
  }
  L <- as.matrix(Matrix_bdiag(kronecker(f$Lr, diag(b$R)), kronecker(f$Lc, diag(b$C))))
  if (isTRUE(b$qk > 0)) L <- Matrix_bdiag(L, diag(f$Lk[1, 1], b$K))
  W <- if (identical(object$method, "PQL")) object$w else rep(1, b$n)
  Zs <- b$Z * sqrt(W)
  A <- diag(ncol(b$Z)) + t(L) %*% crossprod(Zs) %*% L
  P <- f$s2 * L %*% solve(A, t(L))
  list(u = f$u, P = P, fitted = drop(b$X %*% f$gamma + b$Z %*% f$u), s2 = f$s2)
}

# one factor's table: unit ids, a count, EB and PV columns
.cc_unit_table <- function(po, offset, q, U, ids, count_name, counts) {
  out <- data.frame(ids, stringsAsFactors = FALSE); out[[count_name]] <- as.numeric(counts)
  if (q) {
  idx <- function(a, k) offset + (a - 1) * U + k
  for (a in seq_len(q)) out[[paste0("EB", a - 1)]] <- po$u[idx(a, seq_len(U))]
  for (a in seq_len(q)) for (c in seq_len(a)) {
    out[[paste0("PV", a - 1, c - 1)]] <- po$P[cbind(idx(a, seq_len(U)), idx(c, seq_len(U)))]
  } }
  out
}

.cc_vars <- function(spec, d, level) {
  used <- unique(c(spec$outcome, spec$l1$var, unlist(lapply(spec$eq, function(e) c(e$row, e$col, e$l2, unlist(lapply(e$rc, function(r) c(r$row, r$col))),
                                                                                       unlist(lapply(e$l3, `[[`, "preds")))))))
  pool <- switch(level, l1 = spec$data$l1vars, row = spec$data$rowvars, col = spec$data$colvars, clus = spec$data$clusvars, l2 = spec$data$l2vars)
  intersect(pool, used)
}

#' Residual files for cross-classified models
#'
#' The residual files HLM's HCM2, HCM3 and HLMHCM write: one row per unit of the
#' chosen level, with the unit's ID(s), its number of lower-level units, the
#' empirical Bayes residuals (EB0, EB1, ...) and their posterior variances and
#' covariances (PV00; PV10, PV11; PV20, PV21, PV22, ...: the lower triangle by rows,
#' which HLM's files name PV0; PV1, PV1; PV2, PV2, PV2), followed by the variables in the model measured at
#' that level. `level = "level1"` gives the level-1 file: IDs, L1RESID, FITVAL (fixed
#' part plus the EB row, column and cluster effects), SIGMA, and the variables in the
#' model. For PQL fits the values are on the working (linear predictor) scale, and
#' the level-1 file's L1RESID is the working residual (y - mu)/v(mu), as in HCM2's files.
#' @param object a fit from [run_crossed()].
#' @param level "row", "col", "cluster" (HCM3), "level2" (HLMHCM) or "level1".
#' @param ... unused.
#' @export
residuals.hlm_crossed_fit <- function(object, level = c("row", "col", "cluster", "level2", "level1", "cell"), ...) {
  if (inherits(object, "hlm_crossed_cat_fit")) stop("residual files and graphs are available for linear, Bernoulli, binomial and Poisson outcomes")
  level <- match.arg(level); b <- object$build; spec <- object$spec; D <- spec$data; d <- b$d
  po <- .cc_post(object)
  hc3 <- inherits(object, "hlm_hcm3_fit"); hh <- inherits(object, "hlm_hlmhcm_fit")
  # HLMHCM writes a level-2 variable grand-mean centered in any equation centered, around
  # its mean over the level-2 units, as the fit centers it (HLMHCM 8.2, Dec 21, 2026)
  if (hh) for (v in .cc_vars(spec, d, "l2"))
    if (any(vapply(spec$eq, function(e) identical(unname(e$center[v]), "grand"), NA))) d[[v]] <- d[[v]] - mean(d[[v]][!duplicated(b$g2)])
  # and grand-mean centered level-1 predictors as centered (HCM2 and HLMHCM 8.2, Dec 21)
  for (i in seq_len(nrow(spec$l1))) if (identical(spec$l1$center[i], "grand")) { v <- spec$l1$var[i]; d[[v]] <- d[[v]] - mean(d[[v]]) }
  first <- function(g, v) d[[v]][match(seq_len(max(g)), g)]
  addvars <- function(out, g, lev) { for (v in .cc_vars(spec, d, lev)) out[[toupper(v)]] <- first(g, v)
    out <- out[order(out[[1]]), , drop = FALSE]; rownames(out) <- NULL; out }
  if (level == "level1") {
    ids <- if (hh) data.frame(L2ID = d[[D$id2]]) else data.frame(ROWID = d[[D$row_id]])
    if (hh) ids$ROWID <- d[[D$row_id]]
    ids$COLID <- d[[D$col_id]]; if (hc3) ids$CLUSID <- d[[D$clus_id]]
    ids$L1RESID <- b$y - po$fitted
    if (identical(object$method, "PQL") && .or(spec$settings$family, "normal") %in% c("bernoulli", "binomial", "poisson")) {
      # PQL (HCM2, checked Nov 28): the working residual (y - mu)/v(mu), as HLM2's file has
      fam <- .family(spec$settings$family)
      nt <- if (is.null(spec$settings$trials)) rep(1, length(b$y)) else d[[spec$settings$trials]]
      off <- if (is.null(spec$settings$exposure)) 0 else log(d[[spec$settings$exposure]])
      mu <- fam$mu(po$fitted + off, nt); ids$L1RESID <- (b$y - mu) / fam$v(mu, nt)
    }
    ids$FITVAL <- po$fitted; ids$SIGMA <- if (is.na(po$s2)) NA else sqrt(po$s2)
    for (lev in c("l1", if (hh) "l2", "row", "col", if (hc3) "clus")) for (v in .cc_vars(spec, d, lev)) ids[[toupper(v)]] <- d[[v]]
    return(ids)
  }
  if (hc3) {
    qr <- length(b$zr); qc <- length(b$zc); qd <- length(b$zd)
    out <- switch(level,
      row = addvars(.cc_unit_table(po, 0, qr, b$R, data.frame(ROWID = first(b$rid, D$row_id)), "NJ", tabulate(b$rid, b$R)), b$rid, "row"),
      col = { t <- .cc_unit_table(po, qr * b$R, qc, b$C, data.frame(COLID = first(b$cid, D$col_id), CLUSID = first(b$cid, D$clus_id)), "NJK", tabulate(b$cid, b$C)); addvars(t, b$cid, "col") },
      cluster = { nk <- tabulate(b$lid[!duplicated(b$cid)], b$L)
        addvars(.cc_unit_table(po, qr * b$R + qc * b$C, qd, b$L, data.frame(CLUSID = first(b$lid, D$clus_id)), "NK", nk), b$lid, "clus") },
      stop("HCM3 fits have row, col, cluster and level1 files"))
    return(out)
  }
  if (hh) {
    qe <- length(b$ze); qb <- length(b$zb); qc <- length(b$zc)
    n2r <- tabulate(b$rid[!duplicated(b$g2)], b$R); n2c <- tabulate(b$cid[!duplicated(b$g2)], b$C)
    out <- switch(level,
      level2 = addvars(.cc_unit_table(po, 0, qe, b$J2, data.frame(L2ID = first(b$g2, D$id2), ROWID = first(b$g2, D$row_id), COLID = first(b$g2, D$col_id)), "NJK", tabulate(b$g2, b$J2)), b$g2, "l2"),
      row = addvars(.cc_unit_table(po, qe * b$J2, qb, b$R, data.frame(ROWID = first(b$rid, D$row_id)), "NJ", n2r), b$rid, "row"),
      col = addvars(.cc_unit_table(po, qe * b$J2 + qb * b$R, qc, b$C, data.frame(COLID = first(b$cid, D$col_id)), "NK", n2c), b$cid, "col"),
      stop("HLMHCM fits have level2, row, col and level1 files"))
    return(out)
  }
  switch(level,
    row = addvars(.cc_unit_table(po, 0, b$qr, b$R, data.frame(ROWID = first(b$rid, D$row_id)), "NK", tabulate(b$rid, b$R)), b$rid, "row"),
    col = addvars(.cc_unit_table(po, b$qr * b$R, b$qc, b$C, data.frame(COLID = first(b$cid, D$col_id)), "NQ", tabulate(b$cid, b$C)), b$cid, "col"),
    cell = { if (!isTRUE(b$qk > 0)) stop("the model has no random interaction classification")
      .cc_unit_table(po, b$qr * b$R + b$qc * b$C, 1L, b$K, data.frame(ROWID = first(b$kid, D$row_id), COLID = first(b$kid, D$col_id)), "N", tabulate(b$kid, b$K)) },
    stop("HCM2 fits have row, col, cell and level1 files"))
}
