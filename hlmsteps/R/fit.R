# Step 6: run the model. Linear two- and three-level models, REML or full ML.
#
# Model: y = X g + Z2 r + Z3 u + e, with r ~ N(0, T2) for each level-2 unit,
# u ~ N(0, T3) for each level-3 unit, e ~ N(0, s2 I). We write T2 = s2 L2 L2',
# T3 = s2 L3 L3', so V = s2 M, and profile out g and s2. The deviance is then a
# function of the Cholesky factors L2, L3 only, which are found numerically.
# Woodbury identities give M^-1 and log|M| from small matrices for each unit.

.center_vec <- function(x, center, group = NULL) {
  switch(center, none = x, grand = x - mean(x),
         group = x - stats::ave(x, group, FUN = mean))
}

# Build the data and design matrices for a specification.
.build <- function(spec) {
  D <- spec$data; three <- spec$levels == 3
  st <- .structure(spec)
  hv <- spec$settings$hetero
  wt <- spec$settings$weights
  l2used <- unique(c(unlist(lapply(spec$l2, `[[`, "preds")), intersect(hv, D$l2vars), wt$level2))
  l3used <- if (three) unique(c(unlist(lapply(spec$l3, `[[`, "preds")), wt$level3)) else character(0)
  d <- D$l1[, unique(c(D$id3, D$id2, spec$outcome, spec$l1$var, intersect(hv, D$l1vars), wt$level1, spec$settings$vknown)), drop = FALSE]
  d2 <- D$l2[, unique(c(D$id3, D$id2, l2used)), drop = FALSE]
  if (three) d2 <- d2[, setdiff(names(d2), D$id3), drop = FALSE]
  d <- merge(cbind(.row = seq_len(nrow(d)), d), d2, by = D$id2, sort = FALSE, suffixes = c("", ".l2"))
  if (three) d <- merge(d, D$l3[, unique(c(D$id3, l3used)), drop = FALSE], by = D$id3, sort = FALSE, suffixes = c("", ".l3"))
  d <- d[order(d$.row), , drop = FALSE]
  used <- unique(c(spec$outcome, spec$l1$var, l2used, l3used, hv, wt$level1, spec$settings$vknown))
  ok <- stats::complete.cases(d[, used, drop = FALSE])
  n_dropped <- sum(!ok)
  d <- d[ok, , drop = FALSE]
  g2 <- match(d[[D$id2]], unique(d[[D$id2]]))
  g3 <- if (three) match(d[[D$id3]], unique(d[[D$id3]])) else NULL
  # level-2 / level-3 unit tables (one row per unit in the analysis)
  u2 <- d[!duplicated(g2), , drop = FALSE]
  u3 <- if (three) d[!duplicated(g3), , drop = FALSE] else NULL

  # centered level-1 predictors
  x1 <- list(INTRCPT = rep(1, nrow(d)))
  # With missing data deleted when running analyses, HLM2 and HLM3 grand-mean center
  # with the means stored in the MDM file, computed before that deletion: at level 1 the
  # mean of each variable's observed values, at level 2 the sum of the observed values
  # over all units (found Nov 28). compat = TRUE does the same; otherwise the means of
  # the records used.
  stored <- isTRUE(spec$settings$compat) && identical(D$missing, "keep")
  for (i in seq_len(nrow(spec$l1))) {
    v <- spec$l1$var[i]
    x1[[toupper(v)]] <- if (stored && spec$l1$center[i] == "grand") d[[v]] - mean(D$l1[[v]], na.rm = TRUE)
                        else .center_vec(d[[v]], spec$l1$center[i], g2)
  }
  # centered level-2 predictors (as values per level-1 row)
  # HLM centers a level-2 variable in every equation if it is centered in any
  # (checked on HLM2 8.2, Nov 12). hlmsteps follows the specification, and
  # follows HLM when compat = TRUE.
  cv <- unlist(lapply(spec$l2, function(eq) unname(eq$center))); vn <- unlist(lapply(spec$l2, function(eq) names(eq$center)))
  mixed <- unique(vn[vn %in% vn[cv != "none"] & cv == "none"])
  if (length(mixed) && !three) {
    if (isTRUE(spec$settings$compat)) {
      for (k in names(spec$l2)) for (v in intersect(mixed, spec$l2[[k]]$preds)) spec$l2[[k]]$center[[v]] <- "grand"
    } else message("Note: ", paste(mixed, collapse = ", "), " is centered in some level-2 equations but not others. ",
                   "HLM would center it in all of them; use estimation(compat = TRUE) to do the same.")
  }
  c2 <- function(v, center) {
    val <- u2[[v]]
    m <- switch(center, none = 0, grand = if (stored) sum(D$l2[[v]], na.rm = TRUE) / nrow(D$l2) else mean(val),
                group = stats::ave(val, if (three) match(u2[[D$id3]], unique(u2[[D$id3]])) else 1, FUN = mean))
    (val - m)[g2]
  }
  c3 <- function(v, center) {
    val <- u3[[v]]; m <- if (center == "grand") { if (stored) sum(D$l3[[v]], na.rm = TRUE) / nrow(D$l3) else mean(val) } else 0
    (val - m)[g3]
  }
  X <- matrix(0, nrow(d), nrow(st)); colnames(X) <- st$label
  Z2 <- NULL; Z3 <- NULL; z2lab <- character(0); z3lab <- character(0)
  P <- .P(spec)
  for (k in seq_len(nrow(st))) {
    key <- st$l1[k]; eq2 <- spec$l2[[key]]
    col <- x1[[key]]
    if (!three) {
      if (st$q[k] > 0) { v <- eq2$preds[st$q[k]]; col <- col * c2(v, eq2$center[[v]]) }
    } else {
      if (st$q[k] > 0) { v <- eq2$preds[st$q[k]]; col <- col * c2(v, eq2$center[[v]]) }
      eq3 <- spec$l3[[paste0(key, "/", st$l2[k])]]
      if (st$s[k] > 0) { w <- eq3$preds[st$s[k]]; col <- col * c3(w, eq3$center[[w]]) }
    }
    X[, k] <- col
  }
  for (p in P) if (spec$l2[[p]]$random) { Z2 <- cbind(Z2, x1[[p]]); z2lab <- c(z2lab, p) }
  first2 <- !duplicated(g2)
  W2 <- lapply(stats::setNames(P, P), function(p) {
    eq <- spec$l2[[p]]
    W <- matrix(1, sum(first2), 1 + length(eq$preds))
    for (s in seq_along(eq$preds)) W[, s + 1] <- c2(eq$preds[s], eq$center[[eq$preds[s]]])[first2]
    W[, c(.has_int(eq), rep(TRUE, length(eq$preds))), drop = FALSE]
  })
  if (three) for (nm in names(spec$l3)) if (spec$l3[[nm]]$random) {
    parts <- strsplit(nm, "/")[[1]]; eq2 <- spec$l2[[parts[1]]]
    col <- x1[[parts[1]]]
    if (parts[2] != "INTRCPT") { v <- eq2$preds[toupper(eq2$preds) == parts[2]]; col <- col * c2(v, eq2$center[[v]]) }
    Z3 <- cbind(Z3, col); z3lab <- c(z3lab, nm)
  }
  if (is.null(Z2)) Z2 <- matrix(0, nrow(d), 0)
  if (is.null(Z3)) Z3 <- matrix(0, nrow(d), 0)
  colnames(Z2) <- z2lab; colnames(Z3) <- z3lab
  y <- d[[spec$outcome]]; wts <- NULL
  if (!is.null(wt)) {
    # HLM's sampling weights: level-1 weight w1 (times the unit's level-2
    # weight when both are given), normalized to mean 1 over all level-1 units,
    # acting as a precision weight (level-1 variance sigma^2 / w1); level-2
    # weight w2, normalized to mean 1 over units, scaling the random effects'
    # covariance to T / w2. Both act on the data: rows are multiplied by
    # sqrt(w1) and Z by 1 / sqrt(w2).
    w2u <- if (!is.null(wt$level2)) u2[[wt$level2]] else rep(1, nrow(u2))
    if (any(w2u <= 0)) stop("level-2 weights must be positive")
    w1 <- if (!is.null(wt$level1)) d[[wt$level1]] else rep(1, nrow(d))
    if (any(w1 <= 0)) stop("level-1 weights must be positive")
    if (!three) {
      if (!is.null(wt$level1) && !is.null(wt$level2)) w1 <- w1 * w2u[g2]
      if (wt$normalize) { w1 <- w1 / mean(w1); w2u <- w2u / mean(w2u) }
      s1 <- sqrt(w1); s2 <- 1 / sqrt(w2u[g2])
      X <- X * s1; y <- y * s1; Z2 <- Z2 * (s1 * s2)
      wts <- list(w1 = w1, w2 = w2u)
    } else {
      # HLM3 (from hlm3.exe 8.2, function 0x1400525e0; checked on 5 runs, Nov 14)
      # works with conditional weights W(i|jk) = w1 / (mean of w1 in the
      # level-2 unit), W(j|k) = w2 / (mean of w2 in the level-3 unit) and W(k) = w3.
      # A level that has no weight gets the mean of the level below's weights
      # (so level-1 weights alone also weight the level-2 and level-3 units);
      # level-1 and level-3 weights without level-2 weights are refused, as in
      # HLM3. The weights used are W(i|jk) W(j|k) W(k), W(j|k) W(k) and W(k),
      # each normalized to mean 1 at its level. With level-1 and level-2 weights
      # but none at level 3, HLM3 8.2 divides the level-1 weights by their mean in
      # the level-3 unit, not the level-2 unit (found Dec 19, 2026, from HLM3 runs on
      # EG with and without FIRC; with level-3 weights too, or level-1 weights alone,
      # the level-2 unit's mean, as above).
      if (!is.null(wt$level1) && is.null(wt$level2) && !is.null(wt$level3))
        stop("HLM3 can't use level-1 and level-3 weights without level-2 weights (it needs W(i|jk), W(j|k) and W(k))")
      g2of <- g3[!duplicated(g2)][order(unique(g2))]
      mj <- stats::ave(w1, g2)
      W1c <- if (!is.null(wt$level1) && !is.null(wt$level2) && is.null(wt$level3)) w1 / stats::ave(w1, g2of[g2]) else w1 / mj
      w2raw <- if (!is.null(wt$level2)) w2u else if (!is.null(wt$level1)) mj[!duplicated(g2)][order(unique(g2))] else rep(1, length(g2of))
      if (any(w2raw <= 0)) stop("level-2 weights must be positive")
      mk <- stats::ave(w2raw, g2of); W2c <- w2raw / mk
      w3u <- if (!is.null(wt$level3)) u3[[wt$level3]] else mk[!duplicated(g2of)][order(unique(g2of))]
      if (any(w3u <= 0)) stop("level-3 weights must be positive")
      w2u <- W2c * w3u[g2of]; w1 <- W1c * w2u[g2]
      if (wt$normalize) { w1 <- w1 / mean(w1); w2u <- w2u / mean(w2u); w3u <- w3u / mean(w3u) }
      s1 <- sqrt(w1)
      X <- X * s1; y <- y * s1; Z2 <- Z2 * (s1 / sqrt(w2u[g2])); Z3 <- Z3 * (s1 / sqrt(w3u[g3]))
      wts <- list(w1 = w1, w2 = w2u, w3 = w3u)
    }
  }
  list(d = d, y = y, X = X, Z2 = Z2, Z3 = Z3, g2 = g2, g3 = g3,
       st = st, n_dropped = n_dropped, x1 = x1, u2 = u2, u3 = u3, W2 = W2, weights = wts)
}

# Per-unit crossproducts that don't depend on the parameters, stored as arrays
# (one row per level-2 unit) so the likelihood can be evaluated without loops.
.prep <- function(b) {
  three <- !is.null(b$g3)
  O <- cbind(b$X, b$Z3, y = b$y)
  m <- ncol(O); q <- ncol(b$Z2); J <- max(b$g2)
  OOf <- matrix(0, J, m * m)
  for (c in seq_len(m)) OOf[, (c - 1) * m + seq_len(m)] <- rowsum(O * O[, c], b$g2, reorder = TRUE)
  ZZ <- array(0, c(J, max(q, 1), max(q, 1))); ZO <- array(0, c(J, max(q, 1), m))
  for (a in seq_len(q)) {
    for (c in seq_len(q)) ZZ[, a, c] <- rowsum(b$Z2[, a] * b$Z2[, c], b$g2, reorder = TRUE)
    ZO[, a, ] <- rowsum(O * b$Z2[, a], b$g2, reorder = TRUE)
  }
  top_of_child <- if (three) b$g3[!duplicated(b$g2)][order(unique(b$g2))] else seq_len(J)
  list(OOf = OOf, ZZ = ZZ, ZO = ZO, top = top_of_child, top0 = as.integer(top_of_child - 1L), K = max(top_of_child),
       p = ncol(b$X), q2 = q, q3 = ncol(b$Z3), n = length(b$y), m = m, J = J)
}

.theta_to_L <- function(th, q, diag_only) {
  L <- matrix(0, q, q)
  if (q == 0) return(L)
  if (diag_only) diag(L) <- th else L[lower.tri(L, diag = TRUE)] <- th
  L
}
.ntheta <- function(q, diag_only) if (diag_only) q else q * (q + 1) / 2

# inverse and log-determinant of many small symmetric matrices (array J x q x q)
.small_inv <- function(B) {
  q <- dim(B)[2]; J <- dim(B)[1]
  if (q == 1) return(list(inv = array(1 / B[, 1, 1], c(J, 1, 1)), ld = log(B[, 1, 1])))
  if (q == 2) {
    d <- B[, 1, 1] * B[, 2, 2] - B[, 1, 2] * B[, 2, 1]
    inv <- array(0, c(J, 2, 2))
    inv[, 1, 1] <- B[, 2, 2] / d; inv[, 2, 2] <- B[, 1, 1] / d
    inv[, 1, 2] <- -B[, 1, 2] / d; inv[, 2, 1] <- -B[, 2, 1] / d
    return(list(inv = inv, ld = log(d)))
  }
  inv <- array(0, c(J, q, q)); ld <- numeric(J)
  for (j in seq_len(J)) { R <- chol(B[j, , ]); inv[j, , ] <- chol2inv(R); ld[j] <- 2 * sum(log(diag(R))) }
  list(inv = inv, ld = ld)
}

# Profiled quantities for given L2, L3. Since Dec 11, 2026 the Rust version
# (src/rust/src/prof.rs) is used when available, except for the per-unit detail
# (per_top), which comes from the R version below; .profile_r() is its twin.
.profile <- function(pr, L2, L3, per_top = FALSE) {
  if (!per_top && .use_rust()) return(.profile_rs(pr, L2, L3))
  .profile_r(pr, L2, L3, per_top)
}

.profile_rs <- function(pr, L2, L3) {
  # (.prep()'s arrays are doubles already; passed as they are, without a copy)
  top0 <- if (is.null(pr$top0)) as.integer(pr$top - 1L) else pr$top0
  r <- .Call("wrap__rs_profile", pr$OOf, pr$ZZ, pr$ZO, as.integer(pr$J), as.integer(pr$m),
             as.integer(pr$q2), as.numeric(L2), as.integer(pr$p), as.integer(pr$q3), as.numeric(L3), top0,
             as.integer(pr$K), PACKAGE = "hlmsteps")
  if (!isTRUE(r$ok)) stop("singular")
  list(ld = r$ld, XMX = matrix(r$xmx, pr$p, pr$p), XMy = r$xmy, yMy = r$ymy, tops = NULL)
}

.profile_r <- function(pr, L2, L3, per_top = FALSE) {
  p <- pr$p; q2 <- pr$q2; q3 <- pr$q3; m <- pr$m; J <- pr$J
  ix <- seq_len(p); iz <- if (q3) p + seq_len(q3) else integer(0)
  keep <- c(ix, m)
  Sf <- pr$OOf; ldc <- numeric(J)
  if (q2) {
    B <- array(0, c(J, q2, q2))
    for (a in seq_len(q2)) for (bb in seq_len(q2)) {
      acc <- if (a == bb) rep(1, J) else numeric(J)
      for (c in seq_len(q2)) for (d in seq_len(q2)) if (L2[c, a] != 0 && L2[d, bb] != 0)
        acc <- acc + L2[c, a] * L2[d, bb] * pr$ZZ[, c, d]
      B[, a, bb] <- acc
    }
    if (any(!is.finite(B))) stop("bad B")
    si <- .small_inv(B)
    if (any(!is.finite(si$ld))) stop("singular")
    ldc <- si$ld
    H <- lapply(seq_len(q2), function(a) {
      h <- matrix(0, J, m)
      for (c in seq_len(q2)) if (L2[c, a] != 0) h <- h + L2[c, a] * pr$ZO[, c, ]
      h
    })
    ia <- rep(seq_len(m), times = m); ib <- rep(seq_len(m), each = m)
    for (a in seq_len(q2)) for (bb in seq_len(q2)) {
      w <- si$inv[, a, bb]
      Sf <- Sf - w * H[[a]][, ia, drop = FALSE] * H[[bb]][, ib, drop = FALSE]
    }
  }
  if (pr$K < J) { Sf <- rowsum(Sf, pr$top, reorder = TRUE); ldk <- as.vector(rowsum(ldc, pr$top, reorder = TRUE)) }
  else ldk <- ldc
  K <- nrow(Sf)
  ld <- sum(ldk); XMX <- matrix(0, p, p); XMy <- numeric(p); yMy <- 0
  tops <- if (per_top) vector("list", K)
  if (q3) {
    for (k in seq_len(K)) {
      S <- matrix(Sf[k, ], m, m)
      Szz <- S[iz, iz, drop = FALSE]; Szo <- S[iz, keep, drop = FALSE]
      C <- diag(q3) + crossprod(L3, Szz %*% L3)
      R <- chol(C)
      W <- backsolve(R, crossprod(L3, Szo), transpose = TRUE)
      Sk <- S[keep, keep, drop = FALSE] - crossprod(W)
      ld <- ld + 2 * sum(log(diag(R)))
      XMX <- XMX + Sk[ix, ix, drop = FALSE]; XMy <- XMy + Sk[ix, p + 1]; yMy <- yMy + Sk[p + 1, p + 1]
      if (per_top) tops[[k]] <- list(XMX = Sk[ix, ix, drop = FALSE], XMy = Sk[ix, p + 1])
    }
  } else {
    tot <- matrix(colSums(Sf), m, m)
    XMX <- tot[ix, ix, drop = FALSE]; XMy <- tot[ix, m]; yMy <- tot[m, m]
    if (per_top) for (k in seq_len(K)) { S <- matrix(Sf[k, ], m, m); tops[[k]] <- list(XMX = S[ix, ix, drop = FALSE], XMy = S[ix, m]) }
  }
  list(ld = ld, XMX = XMX, XMy = XMy, yMy = yMy, tops = tops)
}

.deviance <- function(th, pr, reml, diag_only, detail = FALSE) {
  n2 <- .ntheta(pr$q2, diag_only)
  L2 <- .theta_to_L(th[seq_len(n2)], pr$q2, diag_only)
  L3 <- .theta_to_L(th[n2 + seq_len(.ntheta(pr$q3, diag_only))], pr$q3, diag_only)
  f <- tryCatch(.profile(pr, L2, L3, per_top = detail), error = function(e) NULL)
  if (is.null(f)) return(if (detail) NULL else 1e100)
  Rx <- tryCatch(chol(f$XMX), error = function(e) NULL)
  if (is.null(Rx)) return(if (detail) NULL else 1e100)
  g <- backsolve(Rx, backsolve(Rx, f$XMy, transpose = TRUE))
  qf <- f$yMy - sum(g * f$XMy)
  n <- pr$n; p <- pr$p
  nn <- if (reml) n - p else n
  # three-level FIRC: the level-3 intercepts (pr$firc_cols) are integrated out under
  # a flat prior, adding log|X_d' V^-1 X_d| (diagonal across level-3 units)
  # (checked on EG, Nov 14: matches HLM3's estimates to its convergence; profiling
  # them out instead does not)
  fc <- pr$firc_cols; if (length(fc)) nn <- nn - length(fc)
  pen <- if (is.null(pr$s2_pen)) 0 else pr$s2_pen
  s2 <- qf / (nn - pen)
  dev <- nn * log(2 * pi * s2) + f$ld + qf / s2 + (if (reml) 2 * sum(log(diag(Rx))) else 0) + (if (length(fc)) sum(log(diag(f$XMX)[fc])) else 0)
  if (!detail) return(dev - pen * log(s2) - (if (isTRUE(pr$bm)) 2 * (sum(log(abs(diag(as.matrix(L2))))) + sum(log(abs(diag(as.matrix(L3)))))) else 0))
  c(f, list(dev = dev, gamma = g, s2 = s2, L2 = L2, L3 = L3, Rx = Rx, nn = nn))
}

.start_theta <- function(b, pr, diag_only) {
  st <- function(Z) {
    q <- ncol(Z); if (q == 0) return(numeric(0))
    s <- 0.5 / sqrt(pmax(colMeans(Z^2), 1e-8))
    L <- diag(s, q)
    if (diag_only) diag(L) else L[lower.tri(L, diag = TRUE)]
  }
  c(st(b$Z2), st(b$Z3))
}

#' Run the model (step 6)
#'
#' Estimates the model specified with [hlm_model()], [level1()], [level2()],
#' [level3()] and [estimation()]. The maximum of the (restricted) likelihood is
#' found to high precision, so results match HLM's when HLM is run to
#' convergence with a tight criterion (`stopval`).
#' @param spec model specification.
#' @param tol relative convergence tolerance for the optimizer.
#' @export
.hmlm_settings_msg <- "an HMLM model can't be combined with sampling weights, a model for the level-1 variance, FIRC, known level-1 variances, constraints or spatial dependence"

.spatial_settings_msg <- "spatial dependence can't be combined with sampling weights, a model for the level-1 variance, FIRC, known level-1 variances, constraints, plausible values or imputed data, as yet"

run_model <- function(spec, tol = 1e-12) {
  # (until Dec 4, 2026 the spatial fit ignored these settings: weights, a level-1 variance
  # model and constraints shaped only the ordinary model shown beside it, known variances
  # skipped the spatial model, and averaged results kept the first fit's spatial estimates)
  st <- spec$settings
  if (!is.null(st$spatial) && (!is.null(st$weights) || !is.null(st$hetero) || isTRUE(st[["firc"]]) || !is.null(st$vknown) ||
                               length(st$constraints) || !is.null(st$autoimpute)))
    stop(.spatial_settings_msg)
  if (!is.null(spec$settings$autoimpute)) .no_combine_ml(spec)
  # small-sample d.f. (Satterthwaite, Kenward-Roger; Dec 8, 2026)
  if (!is.null(spec$settings$robust) && !.ss_supported(spec)) stop(.cr2_refuse, call. = FALSE)
  if (!is.null(spec$settings$df_method)) {
    if (!.ss_supported(spec)) stop(.ss_refuse, call. = FALSE)
    if (spec$settings$df_method == "Kenward-Roger" && !identical(spec$settings$method, "REML"))
      stop("Kenward and Roger's method is for REML fits: use estimation(method = \"REML\")", call. = FALSE)
  }
  if (!is.null(spec$settings$autoimpute)) {
    # HLM's automatic imputation (autoimpute:): impute, fit each data set, average
    # (until Dec 4, 2026 Bayesian and four-level models ignored it without a word)
    if (!is.null(spec$settings$bayes)) stop("Bayesian estimation with automatic imputation isn't available")
    ai <- spec$settings$autoimpute; s <- spec; s$settings$autoimpute <- NULL
    return(hlm_impute(s, m = ai$m, aux = ai$aux, method = .or(ai$method, "jm"), seed = .or(ai$seed, 1)))
  }
  if (isTRUE(spec$settings$agq_supermix) && !(identical(spec$levels, 2) && identical(spec$settings$method, "AGQ") &&
                                               spec$settings$family %in% c("ordinal", "multinomial", "negbin", "zip", "zinb")))
    stop("supermix = TRUE (SuperMix's estimates) is for two-level ordinal, multinomial and count (negative binomial, zero-inflated) models estimated by AGQ", call. = FALSE)
  if (isTRUE(spec$settings$agq_hlm3) && !(identical(spec$levels, 3) && identical(spec$settings$method, "AGQ") &&
                                            spec$settings$family %in% c("bernoulli", "binomial", "poisson")))
    stop("hlm_agq = TRUE (HLM3's adaptive quadrature) is for three-level Bernoulli, binomial and Poisson models estimated by AGQ", call. = FALSE)
  if (!is.null(spec$settings$bayes)) return(.run_bayes(spec))
  stopifnot(inherits(spec, "hlm_spec"))
  if (inherits(spec, "hlm4_spec")) return(.run_hlm4(spec, tol))
  if (!is.null(spec$settings$mhlm)) return(.run_mhlm(spec))
  # (until Dec 4, 2026 these were ignored by HMLM fits, or ran another model instead: known
  # variances fitted a V-known model, a level-1 variance model failed)
  if (!is.null(spec$settings$hmlm)) {
    st <- spec$settings
    if (!is.null(st$weights) || !is.null(st$hetero) || isTRUE(st[["firc"]]) || !is.null(st$vknown) || length(st$constraints) || !is.null(st$spatial))
      stop(.hmlm_settings_msg)
  }
  if (length(spec$settings$constraints) && (!is.null(spec$settings$hetero) || spec$settings$family %in% c("multinomial", "ordinal") ||
      (spec$settings$family != "normal" && spec$settings$method != "PQL")))
    stop("constraints on fixed effects are available for linear models with homogeneous level-1 variance and for PQL estimation of non-normal models, as yet")
  if (!is.null(spec$settings$weights) && spec$settings$family != "normal" &&
      (spec$settings$family %in% c("multinomial", "ordinal") || spec$settings$method != "PQL"))
    stop("sampling weights with a non-normal outcome are available for Bernoulli, binomial and Poisson models estimated by PQL")
  # (until Dec 3, 2026 the categorical fit dropped the fixed intercepts and kept mean-zero
  # random intercepts: not FIRC)
  if (spec$settings$family %in% c("multinomial", "ordinal") && isTRUE(spec$settings[["firc"]]))
    stop("FIRC with an ordinal or multinomial outcome isn't available: FIRC is fitted for linear, Bernoulli, binomial and Poisson models")
  # three levels: ordinal, multinomial (by Laplace) and count outcomes by the sparse Laplace fit
  if (identical(spec$levels, 3) && (spec$settings$family %in% c("negbin", "zip", "zinb") ||
      (spec$settings$family %in% c("multinomial", "ordinal") && spec$settings$method %in% c("AGQ", "Laplace")) ||
      (spec$settings$family %in% c("bernoulli", "poisson") && identical(spec$settings$method, "Laplace") &&
       !isTRUE(spec$settings$overdispersion) && !isTRUE(spec$settings[["firc"]]))))
    return(.run_nested3_lap(spec))
  if (spec$settings$family %in% c("multinomial", "ordinal"))
    return(if (spec$settings$method %in% c("AGQ", "Laplace")) .run_chan_cat(spec) else .run_pql_cat(spec))
  if (spec$settings$family %in% c("negbin", "zip", "zinb")) return(.run_chan_count(spec))
  if (spec$settings$family %in% c("bernoulli", "binomial", "poisson")) return(.run_bernoulli(spec))
  # (this failed with "non-conformable arrays" until Dec 3, 2026)
  if (!is.null(spec$settings$hetero) && isTRUE(spec$settings[["firc"]])) stop("FIRC with a model for the level-1 variance isn't available")
  # (this failed with "the leading minor of order 1 is not positive" until Dec 3, 2026)
  if (!is.null(spec$settings$hetero) && !is.null(spec$settings$vknown)) stop("known level-1 variances can't be combined with a model for the level-1 variance")
  # (until Dec 3, 2026 the weights were used for the homogeneous comparison model only and the
  # variance model was fitted unweighted; refused on Dec 3; since Dec 4 fitted by ML on the
  # weighted data, or with compat = TRUE as HLM 8.2 does, R/hetero.R)
  if (!is.null(spec$settings$hetero)) return(.run_hetero(spec))
  # (until Dec 3, 2026 these were ignored without a word)
  if (!is.null(spec$settings$vknown) && (!is.null(spec$settings$weights) || length(spec$settings$constraints) || isTRUE(spec$settings[["firc"]])))
    stop("known level-1 variances can't be combined with sampling weights, constraints or FIRC, as yet")
  if (!is.null(spec$settings$vknown)) return(.run_vknown(spec))
  if (!is.null(spec$settings$hmlm)) return(.run_hmlm(spec))
  if (!is.null(spec$settings$spatial)) return(.run_spatial(spec))
  firc3 <- isTRUE(spec$settings[["firc"]]) && spec$levels == 3
  b <- .build(if (firc3) .firc3_spec(spec) else spec)
  if (isTRUE(spec$settings[["firc"]]) && !firc3) { b <- .firc_transform(b); spec$settings$method <- "ML" }
  if (firc3) spec$settings$method <- "ML"
  # HLM2's weighted runs are always full ML (mlf:n and mlf:y give identical output)
  w2lev <- !is.null(spec$settings$weights) && spec$levels == 2
  if (w2lev) spec$settings$method <- "ML"
  # equality constraints on fixed effects: fit with X C, then report gamma = C gamma_free
  C <- .constraint_matrix(spec$settings$constraints, colnames(b$X)); bfull <- b
  if (!is.null(C)) { b$X <- b$X %*% C }
  pr <- .prep(b)
  if (firc3) pr$firc_cols <- which(grepl("^\\.FIRC", b$st$l3))
  # HLM2's weighted runs: sigma^2 = (expected SS) / (N - q) at the fixed point of its
  # EM (q = level-2 random effects), the other estimating equations as in ML; i.e. the
  # stationary point of deviance - q log sigma^2 (found Nov 16 on 11 runs: 4 models,
  # level-1, level-2 and both weights; implied denominator N - q to 0.002)
  if (w2lev) pr$s2_pen <- pr$q2
  # Bayes modal (Chung et al., 2013, 2015): deviance - log|T2| - log|T3|. With T = s2 L L'
  # this is -(q2 + q3) log s2 (the s2_pen mechanism) - 2 sum log|diag L|
  if (isTRUE(spec$settings$modal)) {
    if (w2lev || isTRUE(b$firc) || firc3 || !is.null(C)) stop("bayes_modal = TRUE is not combined with weights, FIRC or constraints, as yet")
    pr$s2_pen <- pr$q2 + pr$q3; pr$bm <- TRUE
  }
  reml <- spec$settings$method == "REML"; diag_only <- spec$settings$tau == "diagonal"
  firc_only <- isTRUE(b$firc) && pr$q2 + pr$q3 == 0      # FIRC with no random slopes (HLM2 fits these)
  if (pr$q2 + pr$q3 == 0 && !firc_only) stop("the model has no random effects above level 1")
  obj <- function(th) .deviance(th, pr, reml, diag_only)
  best <- if (firc_only) list(par = numeric(0), objective = obj(numeric(0)), convergence = 0, conv_ok = TRUE)
  starts <- list(.start_theta(b, pr, diag_only))
  starts[[2]] <- starts[[1]] * 4; starts[[3]] <- starts[[1]] / 4
  ev_all <- 0; n_starts <- 0
  if (!firc_only) for (s0 in starts) {
    r <- .nlminb_guarded(s0, obj, control = list(rel.tol = tol, x.tol = 1e-12, eval.max = 5000, iter.max = 2000))
    r2 <- optim(r$par, obj, method = "BFGS", control = list(reltol = 1e-14, maxit = 2000))
    r$conv_ok <- r$convergence == 0 || r2$convergence == 0
    r$check <- r2; ev_all <- ev_all + sum(.oc(r)[["ev"]], .oc(r2)[["ev"]], na.rm = TRUE); n_starts <- n_starts + 1
    if (r2$value < r$objective) { r$par <- r2$par; r$objective <- r2$value }
    if (is.null(best) || r$objective < best$objective - 1e-9) best <- r
  }
  fin <- .deviance(best$par, pr, reml, diag_only, detail = TRUE)
  hlm_em <- NULL
  if (isTRUE(spec$settings$firc_hlm)) {
    # HLM's own FIRC iterations (see R/firc_hlm.R), started from the ML fit
    if (diag_only || !is.null(C)) stop("firc(compat = TRUE) is implemented for unstructured tau without constraints")
    b0 <- .build(spec); s2m <- fin$s2
    if (!firc3) {
      icol <- which(colnames(b0$Z2) == "INTRCPT"); q <- ncol(b0$Z2)
      T0 <- matrix(0, q, q); T0[-icol, -icol] <- s2m * tcrossprod(fin$L2); T0[icol, icol] <- 1e4
      # with sampling weights: HLM2's EM on the transformed data, sigma^2 = SS / (N - q)
      # (exact against HLM2 on HSB, Dec 3, 2026)
      hlm_em <- .firc_hlm_em(b0$y, b0$X, b0$Z2, b0$g2, icol, start = list(T = T0, s2 = s2m, g = fin$gamma),
                             s2_df = if (!is.null(b0$weights)) q else 0)
      th <- .th_of(.L_of(.schur(hlm_em$T, icol), hlm_em$s2))
    } else {
      # (with sampling weights: HLM3's EM on the transformed data as it is, sigma^2 = SS / N;
      # exact against HLM3 8.2 on EG with level-1 and level-2 weights, with level-3 weights
      # too, and with either alone, Dec 19, 2026)
      icol <- which(grepl("INTRCPT", colnames(b0$Z3)))[1]; q <- ncol(b0$Z3)
      T0 <- matrix(0, q, q); T0[-icol, -icol] <- s2m * tcrossprod(fin$L3); T0[icol, icol] <- 1e4
      hlm_em <- .firc_hlm_em(b0$y, b0$X, b0$Z3, b0$g3, icol, Z2 = b0$Z2, g2 = b0$g2,
                             start = list(T = T0, T2 = s2m * tcrossprod(fin$L2), s2 = s2m, g = NULL))
      th <- c(.th_of(.L_of(hlm_em$T2, hlm_em$s2)), .th_of(.L_of(.schur(hlm_em$T, icol), hlm_em$s2)))
    }
    fin <- .deviance(th, pr, FALSE, diag_only, detail = TRUE)
    # sigma^2 from HLM's EM, and the deviance at it
    qf <- fin$yMy - sum(fin$gamma * fin$XMy); fc <- pr$firc_cols
    fin$s2 <- hlm_em$s2
    fin$dev <- fin$nn * log(2 * pi * fin$s2) + fin$ld + qf / fin$s2 + (if (length(fc)) sum(log(diag(fin$XMX)[fc])) else 0)
    # HLM's printed deviance (found Nov 24): its log-likelihood uses the determinant of the slopes'
    # marginal covariance T_ss (the printed tau) where the FIRC likelihood has the conditional one,
    # so it adds (number of units) * log(|T_ss| / |T_ss - T_si T_ii^-1 T_is|)
    hlm_em$dev_adj <- length(unique(if (firc3) b0$g3 else b0$g2)) *
      drop(determinant(hlm_em$T[-icol, -icol, drop = FALSE])$modulus - determinant(.schur(hlm_em$T, icol))$modulus)
    fin$dev <- fin$dev + hlm_em$dev_adj
    best$par <- th; best$conv_ok <- hlm_em$converged
  }
  s2 <- fin$s2
  T2 <- s2 * tcrossprod(fin$L2); T3 <- s2 * tcrossprod(fin$L3)
  if (!is.null(hlm_em)) {
    # HLM prints the slopes' marginal (co)variances, not the conditional ones its E-step uses
    if (!firc3) T2 <- hlm_em$T[-icol, -icol, drop = FALSE] else { T3 <- hlm_em$T[-icol, -icol, drop = FALSE]; T2 <- hlm_em$T2 }
  }
  dimnames(T2) <- list(colnames(b$Z2), colnames(b$Z2)); dimnames(T3) <- list(colnames(b$Z3), colnames(b$Z3))
  XMXi <- chol2inv(fin$Rx)
  V <- s2 * XMXi
  meat <- Reduce(`+`, lapply(fin$tops, function(t) { s <- t$XMy - t$XMX %*% fin$gamma; tcrossprod(s) }))
  Vrob <- XMXi %*% meat %*% XMXi
  gam <- stats::setNames(fin$gamma, colnames(b$X))
  dimnames(V) <- dimnames(Vrob) <- list(colnames(b$X), colnames(b$X))
  if (!is.null(C)) {
    gam <- stats::setNames(drop(C %*% gam), rownames(C)); V <- C %*% V %*% t(C); Vrob <- C %*% Vrob %*% t(C)
    b <- bfull
  }
  fit <- list(spec = spec, build = b, prep = pr, gamma = gam, vcov = V, vcov_robust = Vrob, constraint = C,
              sigma2 = s2, tau2 = T2, tau3 = T3, deviance = fin$dev,
              n = if (!is.null(b$n_original)) b$n_original else pr$n, J = length(unique(b$g2)), K = if (!is.null(b$g3)) length(unique(b$g3)) else NA,
              method = spec$settings$method, theta = best$par, converged = isTRUE(best$conv_ok),
              optimizer = best, firc_hlm = hlm_em)
  fit$iter_info <- if (!is.null(hlm_em)) .iter_em(hlm_em$iterations, "iterations of HLM's FIRC EM") else
    if (!firc_only) .iter_opt(best, best$check, starts = n_starts, evaluations = ev_all,
                              what = if (spec$settings$method == "REML") "restricted likelihood" else "likelihood")
  fit$npar <- (if (fit$method == "ML") pr$p else 0) + 1 +
    (if (diag_only) pr$q2 + pr$q3 else pr$q2 * (pr$q2 + 1) / 2 + pr$q3 * (pr$q3 + 1) / 2)
  if (isTRUE(b$firc)) fit$deviance <- fit$deviance + b$firc_const
  # HLM3's FIRC deviance: the integrated one plus K log(2 pi) (with compat = TRUE, also HLM's determinant term above)
  if (firc3) fit$deviance <- fit$deviance + length(pr$firc_cols) * log(2 * pi)
  if (firc3) fit$spec <- .firc3_spec(spec)
  fit$df <- .fixed_df(fit)
  fit$se_tau <- tryCatch(.se_varcomp(fit), error = function(e) NULL)
  if (spec$levels == 2 && !firc_only) fit$unit_ols <- .unit_ols(fit)
  if (spec$levels == 3) fit$unit_ols <- .unit_ols3(fit)
  if (firc3) {
    # drop the fixed level-3 intercepts (HLM3 doesn't tabulate them either)
    fc <- pr$firc_cols; keep <- setdiff(seq_along(fit$gamma), fc)
    fit$firc_intercepts <- fit$gamma[fc]
    fit$gamma <- fit$gamma[keep]; fit$vcov <- fit$vcov[keep, keep, drop = FALSE]; fit$vcov_robust <- fit$vcov_robust[keep, keep, drop = FALSE]
    fit$df <- fit$df[keep]; fit$build$X <- b$X[, keep, drop = FALSE]; fit$build$st <- b$st[keep, , drop = FALSE]
    fit$build$firc3 <- TRUE; fit$npar <- fit$npar - length(fc); fit$spec <- spec
    # (with constraints, C's rows and columns for the fixed intercepts go too: the
    # tables failed on the untrimmed C until Dec 3, 2026)
    if (!is.null(fit$constraint)) { C3 <- fit$constraint[keep, , drop = FALSE]; fit$constraint <- C3[, colSums(C3) > 0, drop = FALSE] }
  }
  if (!is.null(b$weights)) {
    # HLM's deviance for a weighted run (checked on three runs): the deviance
    # of the weighted (transformed) data, minus q * sum(log w2) for the
    # level-2 weights
    # HLM3 reports the deviance of the weighted data itself (checked on 5 runs);
    # with FIRC, less sum(log w3) for the level-3 weights (the fixed intercepts';
    # Dec 19, 2026, 9 HLM3 runs on EG)
    if (spec$levels == 2) fit$deviance <- fit$deviance - pr$q2 * sum(log(b$weights$w2))
    if (firc3) fit$deviance <- fit$deviance - sum(log(b$weights$w3))
    fit$weights <- spec$settings$weights
  }
  class(fit) <- "hlm_fit"
  if (!is.null(spec$settings$df_method)) fit$small_sample <- .ss_attach(fit, spec$settings$df_method)
  if (identical(spec$settings$robust, "CR2")) fit$cr2 <- .cr2_attach(fit)
  fit
}

# Approximate degrees of freedom for each fixed effect, following HLM's rules.
.fixed_df <- function(fit) {
  spec <- fit$spec; st <- fit$build$st; three <- spec$levels == 3
  N <- fit$n; J <- fit$J
  df <- numeric(nrow(st))
  # with equality constraints, only the fixed effects still shown count
  shown <- .shown(fit)
  if (!three) {
    R <- sum(vapply(spec$l2, `[[`, TRUE, "random"))
    nonrand <- vapply(st$l1, function(k) !spec$l2[[k]]$random, TRUE)
    F <- sum(nonrand & shown)
    for (k in seq_len(nrow(st))) {
      eq <- spec$l2[[st$l1[k]]]
      df[k] <- if (eq$random) J - sum(shown & st$l1 == st$l1[k]) else N - J * R - F
    }
    if (!is.null(fit$constraint)) {
      # a dropped member of a set takes its set's d.f.
      C <- fit$constraint; rep1 <- match(colnames(C)[apply(C, 1, which.max)], st$label)
      df <- df[rep1]
    }
  } else {
    # HLM3 (checked Dec 3 on EG runs with a coefficient random at level 3 but not at level 2,
    # with FIRC and with constraints): a gamma in a random level-3 equation has K - (its
    # equation's gammas); one whose coefficient is random at level 2 only, J - K * (level-3
    # random effects of coefficients random at level 2) - (gammas in this class); any other,
    # N - J * (level-2 random effects) - K * (all level-3 random effects) - (gammas in this
    # class). FIRC's fixed level-3 intercepts count as the random effect they replace, not as
    # gammas. Constrained gammas count as usual (HLM3: gamma001 = gamma101 and gamma101 =
    # gamma110 leave the d.f. unchanged). With FIRC and constraints HLM3 8.2 misplaces its d.f.
    # (Dec 21, 2026, five runs on EG): 59 for the YEAR class's gammas under three of the
    # constraints, 58 under a fourth, and under gamma010 = gamma101 5388 for gamma100 and
    # "Unable to compute" for gamma110, so its d.f. are read off an array that the fixed
    # intercepts have shifted. These rules are kept there.
    K <- fit$K
    firc3 <- isTRUE(spec$settings[["firc"]])
    R2 <- sum(vapply(spec$l2, `[[`, TRUE, "random"))
    r3eq <- function(k) isTRUE(spec$l3[[k]]$random) || (firc3 && k == "INTRCPT/INTRCPT")
    eqs3 <- names(spec$l3)
    R3 <- sum(vapply(eqs3, r3eq, TRUE))
    R32 <- sum(vapply(eqs3, function(k) r3eq(k) && isTRUE(spec$l2[[sub("/.*", "", k)]]$random), TRUE))
    key3 <- paste0(st$l1, "/", st$l2)
    r3 <- vapply(key3, r3eq, TRUE)
    r2 <- vapply(st$l1, function(k) isTRUE(spec$l2[[k]]$random), TRUE)
    cnt <- !grepl("^\\.FIRC", st$l3)
    F3 <- sum(cnt & !r3 & r2); F2 <- sum(cnt & !r3 & !r2)
    for (k in seq_len(nrow(st))) {
      df[k] <- if (r3[k]) K - sum(cnt & key3 == key3[k])
               else if (r2[k]) J - K * R32 - F3
               else N - J * R2 - K * R3 - F2
    }
  }
  stats::setNames(df, st$label)
}

# averaged results (plausible values, imputed data sets, automatic imputation) aren't
# available for the full-ML ordinal, multinomial and count fits (R/chan.R), as yet
.no_combine_ml <- function(spec) {
  st <- spec$settings
  if (isTRUE(st$family %in% c("negbin", "zip", "zinb")))
    stop("plausible values and imputed data sets are not available with negative binomial and zero-inflated outcomes, as yet")
  if (isTRUE(st$family %in% c("ordinal", "multinomial")) && isTRUE(st$method %in% c("AGQ", "Laplace")))
    stop("plausible values and imputed data sets with an ordinal or multinomial outcome are fitted by PQL")
  invisible(NULL)
}
