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
  l3used <- if (three) unique(unlist(lapply(spec$l3, `[[`, "preds"))) else character(0)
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
  for (i in seq_len(nrow(spec$l1))) {
    v <- spec$l1$var[i]
    x1[[toupper(v)]] <- .center_vec(d[[v]], spec$l1$center[i], g2)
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
    m <- switch(center, none = 0, grand = mean(val),
                group = stats::ave(val, if (three) match(u2[[D$id3]], unique(u2[[D$id3]])) else 1, FUN = mean))
    (val - m)[g2]
  }
  c3 <- function(v, center) {
    val <- u3[[v]]; m <- if (center == "grand") mean(val) else 0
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
    if (!is.null(wt$level1) && !is.null(wt$level2)) w1 <- w1 * w2u[g2]
    if (wt$normalize) { w1 <- w1 / mean(w1); w2u <- w2u / mean(w2u) }
    s1 <- sqrt(w1); s2 <- 1 / sqrt(w2u[g2])
    X <- X * s1; y <- y * s1; Z2 <- Z2 * (s1 * s2)
    wts <- list(w1 = w1, w2 = w2u)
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
  list(OOf = OOf, ZZ = ZZ, ZO = ZO, top = top_of_child, K = max(top_of_child),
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

# Profiled quantities for given L2, L3
.profile <- function(pr, L2, L3, per_top = FALSE) {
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
  s2 <- qf / nn
  dev <- nn * log(2 * pi * s2) + f$ld + nn + if (reml) 2 * sum(log(diag(Rx))) else 0
  if (!detail) return(dev)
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
run_model <- function(spec, tol = 1e-12) {
  stopifnot(inherits(spec, "hlm_spec"))
  if (inherits(spec, "hlm4_spec")) return(.run_hlm4(spec, tol))
  if (length(spec$settings$constraints) && (spec$settings$family != "normal" || !is.null(spec$settings$hetero)))
    stop("constraints on fixed effects are available for linear models with homogeneous level-1 variance only, as yet")
  if (spec$settings$family %in% c("multinomial", "ordinal")) return(.run_pql_cat(spec))
  if (spec$settings$family %in% c("bernoulli", "binomial", "poisson")) return(.run_bernoulli(spec))
  if (!is.null(spec$settings$hetero)) return(.run_hetero(spec))
  if (!is.null(spec$settings$vknown)) return(.run_vknown(spec))
  if (!is.null(spec$settings$hmlm)) return(.run_hmlm(spec))
  if (!is.null(spec$settings$spatial)) return(.run_spatial(spec))
  b <- .build(spec)
  if (isTRUE(spec$settings$firc)) { b <- .firc_transform(b); spec$settings$method <- "ML" }
  # equality constraints on fixed effects: fit with X C, then report gamma = C gamma_free
  C <- .constraint_matrix(spec$settings$constraints, colnames(b$X)); bfull <- b
  if (!is.null(C)) { b$X <- b$X %*% C }
  pr <- .prep(b)
  reml <- spec$settings$method == "REML"; diag_only <- spec$settings$tau == "diagonal"
  if (pr$q2 + pr$q3 == 0) stop("the model has no random effects above level 1")
  obj <- function(th) .deviance(th, pr, reml, diag_only)
  best <- NULL
  starts <- list(.start_theta(b, pr, diag_only))
  starts[[2]] <- starts[[1]] * 4; starts[[3]] <- starts[[1]] / 4
  for (s0 in starts) {
    r <- nlminb(s0, obj, control = list(rel.tol = tol, x.tol = 1e-12, eval.max = 5000, iter.max = 2000))
    r2 <- optim(r$par, obj, method = "BFGS", control = list(reltol = 1e-14, maxit = 2000))
    r$conv_ok <- r$convergence == 0 || r2$convergence == 0
    if (r2$value < r$objective) { r$par <- r2$par; r$objective <- r2$value }
    if (is.null(best) || r$objective < best$objective - 1e-9) best <- r
  }
  fin <- .deviance(best$par, pr, reml, diag_only, detail = TRUE)
  s2 <- fin$s2
  T2 <- s2 * tcrossprod(fin$L2); T3 <- s2 * tcrossprod(fin$L3)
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
              optimizer = best)
  fit$npar <- (if (fit$method == "ML") pr$p else 0) + 1 +
    (if (diag_only) pr$q2 + pr$q3 else pr$q2 * (pr$q2 + 1) / 2 + pr$q3 * (pr$q3 + 1) / 2)
  if (isTRUE(b$firc)) fit$deviance <- fit$deviance + b$firc_const
  fit$df <- .fixed_df(fit)
  fit$se_tau <- tryCatch(.se_varcomp(fit), error = function(e) NULL)
  if (spec$levels == 2) fit$unit_ols <- .unit_ols(fit)
  if (spec$levels == 3) fit$unit_ols <- .unit_ols3(fit)
  if (!is.null(b$weights)) {
    # HLM's deviance for a weighted run (checked on three runs): the deviance
    # of the weighted (transformed) data, minus q * sum(log w2) for the
    # level-2 weights
    fit$deviance <- fit$deviance - pr$q2 * sum(log(b$weights$w2))
    fit$weights <- spec$settings$weights
  }
  class(fit) <- "hlm_fit"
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
    K <- fit$K
    R2 <- sum(vapply(spec$l2, `[[`, TRUE, "random"))
    R3 <- sum(vapply(spec$l3, `[[`, TRUE, "random"))
    key3 <- paste0(st$l1, "/", st$l2)
    nonr3 <- vapply(key3, function(k) !spec$l3[[k]]$random, TRUE)
    nonr2 <- vapply(st$l1, function(k) !spec$l2[[k]]$random, TRUE)
    F3 <- sum(nonr3 & !nonr2); F2 <- sum(nonr2)
    for (k in seq_len(nrow(st))) {
      eq3 <- spec$l3[[key3[k]]]
      df[k] <- if (eq3$random) K - length(eq3$preds) - .has_int(eq3)
               else if (!nonr2[k]) J - K * R3 - F3
               else N - J * R2 - K * R3 - F2
    }
  }
  stats::setNames(df, st$label)
}
