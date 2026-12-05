# Multiple-membership models (Dec 5, 2026): each level-1 unit (a patient, say) belongs to one or
# more units of one classification (the nurses who saw the patient), with weights w_ij >= 0 that sum
# to 1, and possibly to one unit of a second, ordinary classification (the patient's clinic or
# hospital). Hill & Goldstein (1998); Browne, Goldstein & Rasbash (2001); Leckie (2019).
#
#   level 1:  Y_ik = pi_0ik + sum_p pi_pik a_pik + e_ik                         e ~ N(0, sigma^2)
#   level 2:  pi_pik = theta_p + sum_q beta_pq W_q,N(i) + sum_r gamma_pr X_rk
#                      + sum_{j in N(i)} w_ij b_pj + c_pk                          b ~ N(0, T_b), c ~ N(0, T_c)
#
# with N(i) the member units of level-1 unit i and W_q,N(i) = sum_{j in N(i)} w_ij W_qj the weighted
# mean of a member characteristic. The random-effect design of the member classification has, in
# record i's row, w_ij a_pi in the column of coefficient p and member j, so the model is one of
# .xc_fit()'s classifications of random effects (full ML, sparse Cholesky; PQL for Bernoulli,
# binomial and Poisson outcomes) and of .run_bayes_xc()'s (Bayesian estimation).

.mm_idstr <- function(v) {
  s <- if (is.numeric(v)) ifelse(is.na(v), NA_character_, sprintf("%.15g", v)) else trimws(as.character(v))
  s[!is.na(s) & s == ""] <- NA_character_
  s
}

#' Multiple-membership data
#'
#' Data for a multiple-membership model ([hlm_model_mm()]): each level-1 record (a patient,
#' say) belongs to one or more units of one classification (the nurses who saw the patient),
#' given in `members`, one column per membership (blank where a record has fewer), with
#' weights that sum to 1 within each record. Records can also belong to one unit of a second,
#' ordinary classification (`id2`: the patient's clinic or hospital).
#' @param level1 data frame of level-1 records.
#' @param members the columns of `level1` holding each record's member-unit IDs.
#' @param weights the columns of `level1` holding the matching weights, or NULL for equal
#'   weights (1 / the number of members). Weights that don't sum to 1 within a record are
#'   rescaled so that they do.
#' @param member_data data frame of the member units' characteristics (one row per unit), or NULL.
#' @param member_id the ID column of `member_data`; also names the classification in the output.
#' @param level2 data frame of the second classification's units (one row per unit), or NULL.
#' @param id2 the second classification's ID column (in `level1`, and in `level2` if given).
#' @return data for [hlm_model_mm()].
#' @references Browne, W. J., Goldstein, H., & Rasbash, J. (2001). Multiple membership multiple
#'   classification (MMMC) models. Statistical Modelling, 1(2), 103-124.
#'
#'   Leckie, G. (2019). Multiple membership multilevel models. arXiv:1907.04148.
#' @export
hlm_data_mm <- function(level1, members, weights = NULL, member_data = NULL, member_id = NULL, level2 = NULL, id2 = NULL) {
  l1 <- as.data.frame(level1); members <- as.character(unlist(members)); weights <- if (length(weights)) as.character(unlist(weights))
  if (!length(members)) stop("give the member ID columns (members)")
  if (!is.null(id2) && !nzchar(id2)) id2 <- NULL
  miss <- setdiff(c(members, weights, id2), names(l1))
  if (length(miss)) stop("not in the level-1 file: ", paste(miss, collapse = ", "))
  if (!is.null(weights) && length(weights) != length(members)) stop("give one weight column per member column")
  if (anyDuplicated(c(members, weights, id2))) stop("the member, weight and ID columns must be different columns")
  n <- nrow(l1); M <- length(members)
  ids <- matrix(vapply(members, function(v) .mm_idstr(l1[[v]]), character(n)), n, M)
  has <- !is.na(ids)
  if (is.null(weights)) W <- has * 1 else {
    W <- matrix(vapply(weights, function(v) as.numeric(l1[[v]]), numeric(n)), n, M)
    bad <- which(has & is.na(W), arr.ind = TRUE)
    if (nrow(bad)) stop("record ", bad[1, 1], " has a member without a weight (", weights[bad[1, 2]], ")")
    W[!has] <- 0
    if (any(W < 0)) stop("weights can't be negative")
  }
  cnt <- rowSums(has)
  if (any(cnt == 0)) stop("record ", which(cnt == 0)[1], " has no member unit (", sum(cnt == 0), " record", if (sum(cnt == 0) > 1) "s", " in all)")
  s <- rowSums(W)
  if (any(s <= 0)) stop("record ", which(s <= 0)[1], "'s weights sum to 0")
  rescaled <- !is.null(weights) && any(abs(s - 1) > 1e-6)
  W <- W / s
  # member units in the order they first appear, record by record
  units <- unique(as.vector(t(ids))); units <- units[!is.na(units)]
  label <- toupper(.or(member_id, "member"))
  mdat <- data.frame(row.names = seq_along(units)); mvars <- character(0)
  if (!is.null(member_data)) {
    if (is.null(member_id) || !nzchar(member_id)) stop("give member_id, the member file's ID column")
    md <- as.data.frame(member_data); if (!member_id %in% names(md)) stop(member_id, " is not in the member file")
    key <- .mm_idstr(md[[member_id]])
    if (anyDuplicated(key[!is.na(key)])) stop("the member file must have one row per member unit")
    m <- match(units, key)
    if (anyNA(m)) stop("member unit", if (sum(is.na(m)) > 1) "s", " ", paste(utils::head(units[is.na(m)], 5), collapse = ", "),
                       if (sum(is.na(m)) > 5) ", ...", " not in the member file")
    mvars <- setdiff(names(md), member_id); mdat <- md[m, mvars, drop = FALSE]; rownames(mdat) <- NULL
  }
  d <- l1; l2vars <- character(0); cunits <- NULL; cid <- NULL
  if (!is.null(id2)) {
    cid <- .mm_idstr(l1[[id2]]); if (anyNA(cid)) stop("record ", which(is.na(cid))[1], " has no ", id2)
    cunits <- unique(cid)
    if (!is.null(level2)) {
      l2 <- as.data.frame(level2); if (!id2 %in% names(l2)) stop(id2, " is not in the level-2 file")
      key <- .mm_idstr(l2[[id2]]); if (anyDuplicated(key)) stop("the level-2 file must have one row per ", id2, " unit")
      m <- match(cunits, key); if (anyNA(m)) stop(id2, " unit ", cunits[is.na(m)][1], " is not in the level-2 file")
      l2vars <- setdiff(names(l2), id2)
      clash <- intersect(l2vars, names(l1)); if (length(clash)) stop("in both the level-1 and level-2 files: ", paste(clash, collapse = ", "))
      d <- cbind(d, l2[match(cid, key), l2vars, drop = FALSE]); rownames(d) <- NULL
    }
  }
  structure(list(l1 = d, members = members, weights = weights, member_id = member_id, label = label, ids = ids, W = W,
                 units = units, unit = matrix(match(ids, units), n, M), member_data = mdat, memvars = mvars,
                 id2 = id2, cid = cid, clusters = cunits, cluster = if (!is.null(cid)) match(cid, cunits), l2vars = l2vars,
                 l1vars = setdiff(names(l1), c(members, weights, id2)), rescaled = rescaled, n_members = cnt, levels = "mm"),
            class = c("hlm_data_mm", "hlm_data_crossed", "hlm_data"))
}

#' @export
print.hlm_data_mm <- function(x, ...) {
  cat("Multiple-membership data:", nrow(x$l1), "level-1 records,", length(x$units), x$label, "units",
      if (!is.null(x$id2)) paste0("and ", length(x$clusters), " ", toupper(x$id2), " units"), "\n")
  cat(sprintf("Members per record: %d to %d (mean %.2f); weights: %s\n", min(x$n_members), max(x$n_members), mean(x$n_members),
              if (is.null(x$weights)) "equal" else paste0(paste(toupper(x$weights), collapse = ", "), if (x$rescaled) " (rescaled to sum to 1)")))
  invisible(x)
}

.mm_eq <- function(mr, cr) list(members = character(0), clusters = character(0), members_random = mr, clusters_random = cr)
.mm_key <- function(coef) if (tolower(coef) %in% c("intercept", "intrcpt1", "intrcpt")) "INTRCPT1" else toupper(coef)

#' Multiple-membership model
#'
#' Starts a multiple-membership model for data from [hlm_data_mm()]: by default the intercept
#' varies randomly over the member units (and over the units of the second classification,
#' if the data have one). Add level-1 predictors with [level1_mm()] and set each coefficient's
#' predictors and random effects with [level2_mm()]; fit with [run_mm()] (full ML, or PQL for
#' non-normal outcomes) or [bayesian()] and [run_mm()].
#' @param data data from [hlm_data_mm()].
#' @param outcome the level-1 outcome.
#' @param family "normal" (default), "bernoulli", "binomial" (with `trials`) or "poisson".
#' @param trials for binomial outcomes, the level-1 variable holding the number of trials.
#' @export
hlm_model_mm <- function(data, outcome, family = "normal", trials = NULL) {
  if (!inherits(data, "hlm_data_mm")) stop("give data from hlm_data_mm()")
  if (!outcome %in% data$l1vars) stop(outcome, " is not a level-1 variable")
  family <- match.arg(family, c("normal", "bernoulli", "binomial", "poisson"))
  if (family == "binomial" && is.null(trials)) stop("binomial outcomes need trials")
  structure(list(data = data, outcome = outcome, l1 = data.frame(var = character(0), center = character(0), stringsAsFactors = FALSE),
                 eq = list(INTRCPT1 = .mm_eq(TRUE, !is.null(data$id2))),
                 settings = list(method = "ML", family = if (family != "normal") family, trials = trials)),
            class = c("hlm_spec_mm", "hlm_spec_crossed"))
}

#' @rdname hlm_model_mm
#' @param spec the model so far.
#' @param var a level-1 predictor.
#' @param center "none" or "grand".
#' @export
level1_mm <- function(spec, var, center = c("none", "grand")) {
  center <- match.arg(center)
  if (!var %in% spec$data$l1vars || var == spec$outcome) stop(var, " is not a level-1 predictor")
  if (var %in% spec$l1$var) stop(var, " is already in the model")
  spec$l1 <- rbind(spec$l1, data.frame(var = var, center = center, stringsAsFactors = FALSE))
  spec$eq[[toupper(var)]] <- .mm_eq(FALSE, FALSE)
  spec
}

#' @rdname hlm_model_mm
#' @param coef "intercept" or a level-1 predictor in the model.
#' @param members member-unit characteristics (each enters as its weighted mean over the record's members).
#' @param clusters characteristics of the second classification's units.
#' @param members_random,clusters_random whether the coefficient varies randomly over the
#'   member units and over the second classification's units (NULL: unchanged).
#' @export
level2_mm <- function(spec, coef = "intercept", members = character(0), clusters = character(0), members_random = NULL, clusters_random = NULL) {
  key <- .mm_key(coef); eq <- spec$eq[[key]]; if (is.null(eq)) stop("add ", coef, " with level1_mm() first")
  D <- spec$data
  for (v in members) if (!v %in% D$memvars) stop(v, " is not a variable of the member file")
  for (v in clusters) if (!v %in% D$l2vars) stop(v, " is not a variable of the level-2 file")
  eq$members <- as.character(members); eq$clusters <- as.character(clusters)
  if (!is.null(members_random)) eq$members_random <- isTRUE(members_random)
  if (!is.null(clusters_random)) {
    if (isTRUE(clusters_random) && is.null(D$id2)) stop("random effects over a second classification need id2 in hlm_data_mm()")
    eq$clusters_random <- isTRUE(clusters_random)
  }
  spec$eq[[key]] <- eq
  spec
}

# subscripts: i the level-1 unit, j a member unit, k the second classification's unit
.mm_sub <- function(spec) if (is.null(spec$data$id2)) "i" else "ik"

#' @export
print.hlm_spec_mm <- function(x, ...) {
  cat("Multiple-membership model:", nrow(x$data$l1), "level-1 records,", length(x$data$units), x$data$label, "units",
      if (!is.null(x$data$id2)) paste0("and ", length(x$data$clusters), " ", toupper(x$data$id2), " units"), "\n")
  cat(.mm_equations(x), sep = "\n")
  invisible(x)
}

.mm_equations <- function(spec) {
  G <- .greek(); P <- names(spec$eq); s1 <- .mm_sub(spec); D <- spec$data; nn <- !identical(.or(spec$settings$family, "normal"), "normal")
  lab <- D$label; cl <- if (!is.null(D$id2)) toupper(D$id2)
  xv <- function(p) { v <- toupper(spec$l1$var[p]); if (spec$l1$center[p] == "grand") paste0("(", v, "_", s1, " - mean)") else paste0(v, "_", s1) }
  t1 <- paste0(G$p, "0", s1); for (p in seq_len(nrow(spec$l1))) t1 <- c(t1, paste0(G$p, p, s1, "*", xv(p)))
  lhs <- if (nn) paste0("\u03b7_", s1) else paste0(toupper(spec$outcome), "_", s1)
  out <- c("Level-1 model", paste0("    ", lhs, " = ", paste(c(t1, if (!nn) paste0("e_", s1)), collapse = " + ")),
           paste0("Level-2 model (j = ", lab, if (!is.null(cl)) paste0(", k = ", cl), "; N(i) = the ", lab, " units of level-1 unit i, with weights w_ij)"))
  comb <- character(0); rnd <- character(0)
  for (p in seq_along(P) - 1) {
    e <- spec$eq[[P[p + 1]]]
    tt <- paste0("\u03b8", p)
    for (q in seq_along(e$members)) tt <- c(tt, paste0(G$b, p, q, "*", toupper(e$members[q]), "_N(i)"))
    for (r in seq_along(e$clusters)) tt <- c(tt, paste0(G$g, p, r, "*", toupper(e$clusters[r]), "_k"))
    rr <- c(if (isTRUE(e$members_random)) paste0("\u03a3_j\u2208N(i) w_ij b", p, "j"), if (isTRUE(e$clusters_random)) paste0("c", p, "k"))
    out <- c(out, paste0("    ", G$p, p, s1, " = ", paste(c(tt, rr), collapse = " + ")))
    x <- if (p > 0) xv(p)
    comb <- c(comb, if (is.null(x)) tt else paste0(tt, "*", x))
    rnd <- c(rnd, if (is.null(x) || !length(rr)) rr else paste0(rr, "*", x))
  }
  out <- c(out, "Combined model", paste0("    ", lhs, " = ", paste(c(comb, rnd, if (!nn) paste0("e_", s1)), collapse = " + ")))
  mv <- unique(unlist(lapply(spec$eq, `[[`, "members")))
  if (length(mv)) out <- c(out, paste0("    (", paste(paste0(toupper(mv), "_N(i)"), collapse = ", "), ": the weighted mean over level-1 unit i's ",
                                     lab, " units, ", "\u03a3_j\u2208N(i) w_ij ", toupper(mv[1]), "_j", if (length(mv) > 1) ", ..." , ")"))
  out
}

# design: y, X, the member and cluster classifications of random effects (sparse Z, coefficient-major), d.f.
.mm_build <- function(spec) {
  D <- spec$data; d <- D$l1; P <- names(spec$eq); l1 <- spec$l1
  fam <- .or(spec$settings$family, "normal")
  used <- c(spec$outcome, l1$var, unlist(lapply(spec$eq, `[[`, "clusters")), spec$settings$trials)
  for (v in used) if (!is.numeric(d[[v]])) stop(v, " is not numeric")
  mvars <- unique(unlist(lapply(spec$eq, `[[`, "members")))
  for (v in mvars) if (!is.numeric(D$member_data[[v]])) stop(v, " is not numeric")
  # records with missing values of the model's level-1 or level-2 variables are left out, as are
  # members whose characteristics are missing (with the record's other weights rescaled? no: the record)
  mvbad <- if (length(mvars)) { b <- !stats::complete.cases(D$member_data[, mvars, drop = FALSE]); rowSums(matrix(b[D$unit], nrow(D$unit)) & !is.na(D$unit), na.rm = TRUE) > 0 } else rep(FALSE, nrow(d))
  keep <- stats::complete.cases(d[, unique(used), drop = FALSE]) & !mvbad
  if (!any(keep)) stop("no records with complete data")
  d <- d[keep, , drop = FALSE]; unit <- D$unit[keep, , drop = FALSE]; W <- D$W[keep, , drop = FALSE]
  # units left after the deletion, in their order
  ul <- sort(unique(unit[!is.na(unit)])); umap <- match(seq_along(D$units), ul); unit <- matrix(umap[unit], nrow(unit))
  U <- length(ul); n <- nrow(d)
  cu <- NULL; K <- 0
  if (!is.null(D$id2)) { ck <- D$cluster[keep]; cl <- sort(unique(ck)); cu <- match(ck, cl); K <- length(cl) }
  y <- d[[spec$outcome]]
  a <- function(p) if (p == 0) rep(1, n) else { x <- d[[l1$var[p]]]; if (l1$center[p] == "grand") x - mean(x) else x }
  # the weighted mean of a member characteristic over each record's members
  mvar <- function(v) { mv <- D$member_data[[v]][ul]; x <- numeric(n); for (m in seq_len(ncol(unit))) { u <- unit[, m]; ok <- !is.na(u); x[ok] <- x[ok] + W[ok, m] * mv[u[ok]] }; x }
  X <- NULL; lab <- character(0); info <- list(); zm <- list(); zc <- list()
  for (p in seq_along(P) - 1) {
    e <- spec$eq[[P[p + 1]]]; ap <- a(p)
    X <- cbind(X, ap); lab <- c(lab, paste0(P[p + 1], "/INTRCPT")); info[[length(info) + 1]] <- list(coef = P[p + 1], term = "INTRCPT", type = "intercept")
    for (v in e$members) { X <- cbind(X, ap * mvar(v)); lab <- c(lab, paste0(P[p + 1], "/", D$label, ":", toupper(v)))
      info[[length(info) + 1]] <- list(coef = P[p + 1], term = toupper(v), type = "member") }
    for (v in e$clusters) { X <- cbind(X, ap * d[[v]]); lab <- c(lab, paste0(P[p + 1], "/", toupper(D$id2), ":", toupper(v)))
      info[[length(info) + 1]] <- list(coef = P[p + 1], term = toupper(v), type = "cluster") }
    if (isTRUE(e$members_random)) zm[[P[p + 1]]] <- ap
    if (isTRUE(e$clusters_random)) zc[[P[p + 1]]] <- ap
  }
  colnames(X) <- lab
  mfac <- function(z) {
    q <- length(z); if (!q) return(list(Z = Matrix::Matrix(0, n, 0, sparse = TRUE), q = 0, U = U, cov = matrix(0, n, 0), names = character(0)))
    ii <- integer(0); jj <- integer(0); xx <- numeric(0)
    for (k in seq_len(q)) for (m in seq_len(ncol(unit))) { u <- unit[, m]; ok <- !is.na(u)
      ii <- c(ii, which(ok)); jj <- c(jj, (k - 1) * U + u[ok]); xx <- c(xx, W[ok, m] * z[[k]][ok]) }
    list(Z = Matrix::sparseMatrix(ii, jj, x = xx, dims = c(n, q * U)), q = q, U = U, cov = do.call(cbind, z), names = names(z))
  }
  cfac <- function(z) {
    q <- length(z); if (!q) return(list(Z = Matrix::Matrix(0, n, 0, sparse = TRUE), q = 0, U = K, cov = matrix(0, n, 0), names = character(0)))
    list(Z = Matrix::sparseMatrix(rep(seq_len(n), q), unlist(lapply(seq_len(q), function(k) (k - 1) * K + cu)), x = unlist(z), dims = c(n, q * K)),
         q = q, U = K, cov = do.call(cbind, z), names = names(z))
  }
  facs <- list(members = mfac(zm), clusters = cfac(zc))
  if (is.null(D$id2)) facs$clusters <- NULL
  nt <- if (fam == "binomial") d[[spec$settings$trials]] else NULL
  # d.f. (approximate, after HLM's): a member predictor's coefficient in an equation random over member
  # units, U - (member predictors) - 1; a cluster predictor's in one random over clusters, K - (cluster
  # predictors) - 1; an intercept: the smaller such count where its equation is random; else N - p
  df <- vapply(info, function(z) { e <- spec$eq[[z$coef]]; p <- ncol(X)
    dm <- if (isTRUE(e$members_random)) U - length(e$members) - 1; dc <- if (isTRUE(e$clusters_random)) K - length(e$clusters) - 1
    switch(z$type, member = .or(dm, n - p), cluster = .or(dc, n - p), intercept = if (is.null(dm) && is.null(dc)) n - p else min(dm, dc)) }, 1)
  list(d = d, y = y, X = X, n = n, U = U, K = K, facs = facs, info = info, df = df, keep = keep,
       member_ids = D$units[ul], cluster_ids = if (K) D$clusters[sort(unique(D$cluster[keep]))], unit = unit, W = W, cluster = cu, nt = nt)
}

#' @rdname hlm_model_mm
#' @param method "ML" (the only method for linear models; PQL is used for the others).
#' @return `run_mm()`: a fitted model; `residuals()` gives the empirical Bayes estimates of each
#'   member unit's (`level = "members"`) or cluster's (`"clusters"`) random effects.
#' @export
run_mm <- function(spec, method = "ML") {
  if (!inherits(spec, "hlm_spec_mm")) stop("give a model from hlm_model_mm()")
  if (!is.null(spec$settings$bayes)) return(.run_bayes_xc(spec))
  if (method != "ML") stop("multiple-membership models use full ML (PQL for non-normal outcomes)")
  b <- .mm_build(spec)
  if (!sum(vapply(b$facs, `[[`, 1, "q"))) stop("the model has no random effects")
  dg <- rep(FALSE, length(b$facs))
  nn <- !identical(.or(spec$settings$family, "normal"), "normal")
  f <- if (nn) .pql_xc(spec, b, b$facs, dg) else .xc_fit(b$y, b$X, b$facs, dg)
  lab <- colnames(b$X); g <- stats::setNames(drop(f$gamma), lab); V <- as.matrix(f$V); dimnames(V) <- list(lab, lab)
  Tm <- lapply(seq_along(b$facs), function(k) { Tk <- as.matrix(f$T[[k]]); dimnames(Tk) <- list(b$facs[[k]]$names, b$facs[[k]]$names); Tk })
  names(Tm) <- names(b$facs)
  fit <- structure(list(spec = spec, gamma = g, vcov = V, sigma2 = f$s2, tau_members = Tm$members, tau_clusters = Tm$clusters,
                        deviance = f$dev, df = stats::setNames(b$df, lab), n = b$n, members = b$U, clusters = b$K, method = "ML",
                        npar = length(g) + 1 + f$npar_tau, build = b, fin = f, n_deleted = sum(!b$keep)),
                   class = c("hlm_mm_fit", "hlm_crossed_fit"))
  fit$iter_info <- f$iter
  if (nn) fit <- .nn_finish(fit, spec, f)
  fit
}

#' @export
print.hlm_mm_fit <- function(x, ...) {
  G <- .greek(); D <- x$spec$data; b <- x$build
  cat("Multiple-membership model,", if (isTRUE(x$method == "PQL")) paste(x$family, "outcome, unit-specific model, full PQL") else "full maximum likelihood", "\n")
  cat("Level-1 units: ", x$n, "  ", D$label, " units: ", x$members, if (x$clusters) paste0("  ", toupper(D$id2), " units: ", x$clusters), "\n", sep = "")
  nm <- rowSums(!is.na(b$unit))
  cat(sprintf("%s units per level-1 unit: %d to %d (mean %.2f); weights: %s\n", D$label, min(nm), max(nm), mean(nm),
              if (is.null(D$weights)) "equal" else paste0(paste(toupper(D$weights), collapse = ", "), if (D$rescaled) " (rescaled to sum to 1)")))
  if (isTRUE(x$n_deleted > 0)) cat(x$n_deleted, "level-1 records with missing values left out\n")
  cat("\n"); cat(.mm_equations(x$spec), sep = "\n")
  if (is.numeric(x$sigma2) && !is.na(x$sigma2)) cat("\n", G$s, " = ", formatC(x$sigma2, format = "f", digits = 5), "\n", sep = "")
  pr <- function(Tm, nm) { if (!length(Tm)) return(); cat("\n", nm, "\n", sep = ""); for (i in seq_len(nrow(Tm)))
    cat(sprintf("  %-24s", rownames(Tm)[i]), paste(formatC(Tm[i, ], format = "f", digits = 5, width = 12), collapse = ""), "\n", sep = "") }
  pr(x$tau_members, paste0(G$t, " (", D$label, ", b)")); if (x$clusters) pr(x$tau_clusters, paste0(G$t, " (", toupper(D$id2), ", c)"))
  if (!is.na(x$deviance)) cat("\nDeviance =", formatC(x$deviance, format = "f", digits = 6), "\nNumber of estimated parameters =", x$npar, "\n\n") else cat("\n")
  se <- sqrt(diag(x$vcov)); z <- x$gamma / se
  cat(sprintf("%-32s %12s %12s %9s %8s %8s\n", "Fixed effect", "Coefficient", "SE", "t-ratio", "d.f.", "p-value"))
  for (i in seq_along(x$gamma)) cat(sprintf("%s %12s %12s %9.3f %8d %8s\n", format(names(x$gamma)[i], width = 32), .fmt(x$gamma[i]), .fmt(se[i]), z[i],
                                            as.integer(x$df[i]), .fmt_p(p_t(z[i], x$df[i]))))
  # share of the variance of a record's intercept at each level, for a record with one member unit
  vm <- if (length(x$tau_members) && rownames(x$tau_members)[1] == "INTRCPT1") x$tau_members[1, 1] else 0
  vc <- if (length(x$tau_clusters) && rownames(x$tau_clusters)[1] == "INTRCPT1") x$tau_clusters[1, 1] else 0
  if (!is.na(x$sigma2) && vm + vc > 0 && !nrow(x$spec$l1)) {
    tot <- vm + vc + x$sigma2
    cat(sprintf("\nShares of the outcome's variance (a level-1 unit with one %s unit): %s %.3f%s, level 1 %.3f\n", D$label, D$label, vm / tot,
                if (x$clusters) sprintf(", %s %.3f", toupper(D$id2), vc / tot) else "", x$sigma2 / tot))
    cat(sprintf("  (a level-1 unit with m equally weighted %s units: %s variance %s / m)\n", D$label, D$label, formatC(vm, format = "f", digits = 5)))
  }
  invisible(x)
}

#' @export
residuals.hlm_mm_fit <- function(object, level = c("members", "clusters"), ...) {
  level <- match.arg(level); b <- object$build; f <- object$fin
  k <- match(level, names(b$facs)); if (is.na(k) || !b$facs[[k]]$q) stop("no random effects over ", if (level == "members") object$spec$data$label else "clusters")
  off <- c(0, cumsum(vapply(b$facs, function(z) z$q * z$U, 1)))[k]; q <- b$facs[[k]]$q; U <- b$facs[[k]]$U
  # posterior covariance of the random effects: s2 Lam A^-1 Lam' (the PQL working model's, for non-normal outcomes)
  m <- ncol(f$Lam); s2 <- if (is.null(object$family) || isTRUE(f$od)) f$s2 else 1
  idx <- off + seq_len(q * U)
  E <- Matrix::sparseMatrix(idx, seq_along(idx), x = 1, dims = c(m, length(idx)))
  LtE <- Matrix::crossprod(f$Lam, E); S <- Matrix::solve(f$ch, LtE, system = "A")
  pv <- s2 * Matrix::colSums(LtE * S)
  ids <- if (level == "members") b$member_ids else b$cluster_ids
  nid <- suppressWarnings(as.numeric(ids)); if (!anyNA(nid)) ids <- nid   # numeric IDs as numbers
  out <- data.frame(id = ids, stringsAsFactors = FALSE); names(out) <- if (level == "members") .or(object$spec$data$member_id, "member") else object$spec$data$id2
  out$n <- if (level == "members") as.vector(table(factor(b$unit[!is.na(b$unit)], levels = seq_len(U)))) else as.vector(table(factor(b$cluster, levels = seq_len(U))))
  for (a in seq_len(q)) { nm <- toupper(gsub("[^A-Za-z0-9]", "", b$facs[[k]]$names[a])); i <- (a - 1) * U + seq_len(U)
    out[[paste0("EB", nm)]] <- f$u[off + i]; out[[paste0("PSD", nm)]] <- sqrt(pv[i]) }
  out
}

# ------------------------------------------------------------------ JSON interface

#' Multiple-membership model specification from a plain list
#'
#' `outcome`; optional `distribution` (`family`, `trials`); `level1` (a list of `var`,
#' `center`); `equations` (one per coefficient: `coef`, `members` and `clusters` predictors,
#' `members_random`, `clusters_random`).
#' @param x list (for example from `jsonlite::fromJSON(..., simplifyVector = FALSE)`).
#' @param data data from [hlm_data_mm()].
#' @return a specification for [run_mm()]; `mm_spec_to_list()` turns one back into a list.
#' @export
mm_spec_from_list <- function(x, data) {
  if (is.null(x$outcome)) stop("choose the outcome")
  ds <- x$distribution
  spec <- hlm_model_mm(data, x$outcome, family = .or(ds$family, "normal"), trials = ds$trials)
  for (v in .as_records(x$level1)) spec <- level1_mm(spec, v$var, center = .or(v$center, "none"))
  ch <- function(z) as.character(unlist(z))
  # (the app's cross-classified model pane writes row and col for the member units and the second
  # classification; without a second classification its random effects are left out)
  for (e in .as_records(x$equations)) {
    cr <- .or(e[["clusters_random"]], e[["col_random"]]); if (is.null(data$id2)) cr <- FALSE
    spec <- level2_mm(spec, .or(e[["coef"]], "intercept"), members = ch(.or(e[["members"]], e[["row"]])), clusters = ch(.or(e[["clusters"]], e[["col"]])),
                      members_random = .or(e[["members_random"]], e[["row_random"]]), clusters_random = cr)
  }
  spec
}

#' @rdname mm_spec_from_list
#' @param spec a multiple-membership specification.
#' @export
mm_spec_to_list <- function(spec) {
  nm <- function(k) if (k == "INTRCPT1") "intercept" else tolower(k)
  st <- spec$settings
  list(outcome = spec$outcome, distribution = if (!identical(.or(st$family, "normal"), "normal")) Filter(Negate(is.null), list(family = st$family, trials = st$trials)),
       level1 = lapply(seq_len(nrow(spec$l1)), function(i) list(var = spec$l1$var[i], center = spec$l1$center[i])),
       equations = lapply(names(spec$eq), function(k) { e <- spec$eq[[k]]
         list(coef = nm(k), members = as.list(e$members), clusters = as.list(e$clusters), members_random = isTRUE(e$members_random),
              clusters_random = isTRUE(e$clusters_random)) }),
       estimation = list(method = "ML"))
}

#' Results of a multiple-membership fit as plain lists
#' @param fit a fit from [run_mm()].
#' @export
mm_results <- function(fit) {
  D <- fit$spec$data; info <- fit$build$info
  se <- sqrt(diag(fit$vcov)); z <- fit$gamma / se
  fixed <- lapply(seq_along(fit$gamma), function(i) c(info[[i]], list(effect = names(fit$gamma)[i], coefficient = unname(fit$gamma[i]),
    se = unname(se[i]), t = unname(z[i]), df = unname(fit$df[i]), p = unname(p_t(z[i], fit$df[i])))))
  mat <- function(m) if (length(m)) list(names = as.list(rownames(m)), values = lapply(seq_len(nrow(m)), function(i) as.list(unname(m[i, ]))))
  vc <- list()
  add <- function(Tm, side) if (length(Tm)) for (k in seq_len(nrow(Tm)))
    vc[[length(vc) + 1]] <<- list(effect = rownames(Tm)[k], side = side, variance = Tm[k, k], sd = sqrt(Tm[k, k]))
  add(fit$tau_members, "members"); add(fit$tau_clusters, "clusters")
  list(model = "MM", method = fit$method, family = .or(fit$family, "normal"), n = fit$n, members = fit$members, clusters = fit$clusters,
       member_label = D$label, cluster_label = if (!is.null(D$id2)) toupper(D$id2), n_deleted = fit$n_deleted,
       equations = .mm_equations(fit$spec), fixed = fixed, sigma2 = if (isTRUE(is.finite(fit$sigma2))) fit$sigma2,
       tau_members = mat(fit$tau_members), tau_clusters = mat(fit$tau_clusters), variance = vc,
       deviance = if (isTRUE(is.finite(fit$deviance))) fit$deviance, npar = if (isTRUE(is.finite(fit$npar))) fit$npar,
       text = utils::capture.output(print(fit)))
}

#' @rdname mm_spec_from_list
#' @return `mm_equations()`: the level-1, level-2 and combined equations as MathML.
#' @export
mm_equations <- function(spec) {
  G <- .greek(); P <- names(spec$eq); l1 <- spec$l1; s1 <- .mm_sub(spec); D <- spec$data
  fam <- .or(spec$settings$family, "normal")
  Y <- if (fam == "normal") list(sym = toupper(spec$outcome), sub = s1, var = TRUE) else list(sym = "\u03b7", sub = s1)
  xvar <- function(p) if (p > 0) list(var = toupper(l1$var[p]), vsub = s1, center = l1$center[p])
  t1 <- c(list(list(sym = G$p, sub = paste0("0", s1))), lapply(seq_len(nrow(l1)), function(p) c(list(sym = G$p, sub = paste0(p, s1)), xvar(p))))
  if (fam == "normal") t1 <- c(t1, list(list(sym = "e", sub = s1)))
  # the sum over the record's member units, with their weights
  sw <- paste0("<munder><mo>\u2211</mo><mrow><mi>j</mi><mo>\u2208</mo><mi>N</mi><mo>(</mo><mi>i</mi><mo>)</mo></mrow></munder>",
               "<msub><mi>w</mi><mi>ij</mi></msub>")
  l2 <- list(); comb <- list(); rnd <- list()
  for (p in seq_along(P) - 1) {
    e <- spec$eq[[P[p + 1]]]; xt <- xvar(p)
    tt <- list(list(sym = "\u03b8", sub = as.character(p)))
    for (q in seq_along(e$members)) tt[[length(tt) + 1]] <- list(sym = G$b, sub = paste0(p, q), var = toupper(e$members[q]), vsub = "N(i)", center = "none")
    for (r in seq_along(e$clusters)) tt[[length(tt) + 1]] <- list(sym = G$g, sub = paste0(p, r), var = toupper(e$clusters[r]), vsub = "k", center = "none")
    rr <- list()
    if (isTRUE(e$members_random)) rr[[length(rr) + 1]] <- list(sym = "b", sub = paste0(p, "j"), pre = sw)
    if (isTRUE(e$clusters_random)) rr[[length(rr) + 1]] <- list(sym = "c", sub = paste0(p, "k"))
    l2[[length(l2) + 1]] <- list(lhs = list(sym = G$p, sub = paste0(p, s1)), terms = c(tt, rr))
    withx <- function(t) { if (!is.null(xt)) { if (is.null(t$var)) { t$var <- xt$var; t$vsub <- xt$vsub; t$center <- xt$center } else t$times <- list(xt) }; t }
    comb <- c(comb, lapply(tt, withx)); rnd <- c(rnd, lapply(rr, withx))
  }
  all <- c(comb, rnd); if (fam == "normal") all <- c(all, list(list(sym = "e", sub = s1)))
  list(levels = list(list(level = 1, mathml = .mml_block(list(list(lhs = Y, terms = t1)))), list(level = 2, mathml = .mml_block(l2))),
       combined = .mml_wrapped(list(lhs = Y, terms = all), per = 3),
       text = .mm_equations(spec))
}

# the load_mm request's data description
.mm_describe <- function(d) {
  one <- function(df, vars) list(n = nrow(df), variables = lapply(vars, function(v) { x <- df[[v]]
    if (is.numeric(x)) list(name = v, n = sum(!is.na(x)), mean = mean(x, na.rm = TRUE), sd = stats::sd(x, na.rm = TRUE), min = min(x, na.rm = TRUE), max = max(x, na.rm = TRUE))
    else list(name = v, n = sum(!is.na(x))) }))
  cl <- if (!is.null(d$id2)) d$l1[!duplicated(d$cid), , drop = FALSE]
  mem <- one(d$member_data, d$memvars); clu <- if (!is.null(cl)) one(cl, d$l2vars)
  # (rows and cols as well, for the app's cross-classified panes: the member units and the second classification)
  list(level1 = one(d$l1, d$l1vars), members = mem, clusters = clu, rows = mem, cols = .or(clu, list(n = 0, variables = list())),
       kind = "mm", crossed = TRUE, mm = TRUE, member_id = d$member_id, member_label = d$label, id2 = d$id2, row_id = d$label, col_id = d$id2,
       member_columns = as.list(d$members), weight_columns = if (length(d$weights)) as.list(d$weights), rescaled = d$rescaled,
       n_members = list(min = min(d$n_members), max = max(d$n_members), mean = mean(d$n_members)),
       units = list(members = length(d$units), clusters = length(d$clusters)))
}
