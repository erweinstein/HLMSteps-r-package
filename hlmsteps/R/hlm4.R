# Four-level linear models (HLM's HLM4 module; manual chapters 5-6).
#
# Notation, as in HLM4's output:
#   level 1:  Y = pi_0 + pi_1*a_1 + ... + e
#   level 2:  pi_p    = beta_p0 + beta_p1*X_1 + ... + r_p
#   level 3:  beta_pq = gamma_pq0 + gamma_pq1*W_1 + ... + u_pq
#   level 4:  gamma_pqs = delta_pqs0 + delta_pqs1*V_1 + ... + v_pqs
# Estimated by full maximum likelihood, as HLM4, or (since Dec 11, 2026) by REML on request.
#
# The steps are the same functions as for two and three levels: hlm_data()
# with level4 and id4, hlm_model(), level1(), level2(), level3(), level4(),
# run_model().

.h4_eq <- function(random = FALSE) list(preds = character(0), center = character(0), random = random)

.hlm4_data <- function(level1, level2, level3, level4, id2, id3, id4) {
  l1 <- as.data.frame(level1); l2 <- as.data.frame(level2); l3 <- as.data.frame(level3); l4 <- as.data.frame(level4)
  for (v in c(id2, id3, id4)) if (!v %in% names(l1)) stop("'", v, "' must be in the level-1 data")
  ids <- c(id4, id3, id2)
  l1vars <- setdiff(names(l1), ids); l2vars <- setdiff(names(l2), ids); l3vars <- setdiff(names(l3), ids); l4vars <- setdiff(names(l4), ids)
  l2 <- l2[!duplicated(l2[[id2]]), , drop = FALSE]; l3 <- l3[!duplicated(l3[[id3]]), , drop = FALSE]; l4 <- l4[!duplicated(l4[[id4]]), , drop = FALSE]
  if (length(setdiff(unique(l1[[id2]]), l2[[id2]]))) stop("some level-2 IDs in the level-1 data are not in the level-2 data")
  if (length(setdiff(unique(l1[[id3]]), l3[[id3]]))) stop("some level-3 IDs in the level-1 data are not in the level-3 data")
  if (length(setdiff(unique(l1[[id4]]), l4[[id4]]))) stop("some level-4 IDs in the level-1 data are not in the level-4 data")
  # units in their files' order, nested (as HLM4's MDM step keeps them)
  k4 <- if (id4 %in% names(l3)) l3[[id4]] else l1[[id4]][match(l3[[id3]], l1[[id3]])]
  l3 <- l3[order(match(k4, l4[[id4]])), , drop = FALSE]
  k3 <- if (id3 %in% names(l2)) l2[[id3]] else l1[[id3]][match(l2[[id2]], l1[[id2]])]
  l2 <- l2[order(match(k3, l3[[id3]])), , drop = FALSE]
  l1 <- l1[order(match(l1[[id2]], l2[[id2]])), , drop = FALSE]
  ok <- stats::complete.cases(l1[, l1vars, drop = FALSE]); nd <- sum(!ok); l1 <- l1[ok, , drop = FALSE]
  l2 <- l2[l2[[id2]] %in% l1[[id2]], , drop = FALSE]; l3 <- l3[l3[[id3]] %in% l1[[id3]], , drop = FALSE]; l4 <- l4[l4[[id4]] %in% l1[[id4]], , drop = FALSE]
  rownames(l1) <- rownames(l2) <- rownames(l3) <- rownames(l4) <- NULL
  structure(list(l1 = l1, l2 = l2, l3 = l3, l4 = l4, id2 = id2, id3 = id3, id4 = id4, levels = 4,
                 l1vars = l1vars, l2vars = l2vars, l3vars = l3vars, l4vars = l4vars, n_deleted = nd, missing = "delete now"),
            class = c("hlm4_data", "hlm_data"))
}

.hlm4_model <- function(data, outcome) {
  if (!outcome %in% data$l1vars) stop("outcome must be a level-1 variable")
  spec <- list(data = data, outcome = outcome, levels = 4,
               l1 = data.frame(var = character(0), center = character(0), stringsAsFactors = FALSE),
               l2 = list(INTRCPT = .h4_eq(TRUE)), l3 = list(`INTRCPT/INTRCPT` = .h4_eq(TRUE)),
               l4 = list(`INTRCPT/INTRCPT/INTRCPT` = .h4_eq(TRUE)),
               settings = list(method = "ML", tau = "unstructured", compat = FALSE, family = "normal"))
  class(spec) <- c("hlm4_spec", "hlm_spec")
  spec
}

# keep the level-3 and level-4 equations in step with the terms of the equations above them
.h4_sync <- function(spec) {
  keep3 <- character(0); keep4 <- character(0)
  for (p in .P(spec)) for (q in names(.eq_terms(spec$l2[[p]]))) {
    k3 <- paste(p, q, sep = "/"); keep3 <- c(keep3, k3)
    if (is.null(spec$l3[[k3]])) spec$l3[[k3]] <- .h4_eq(FALSE)
    for (s in names(.eq_terms(spec$l3[[k3]]))) {
      k4 <- paste(k3, s, sep = "/"); keep4 <- c(keep4, k4)
      if (is.null(spec$l4[[k4]])) spec$l4[[k4]] <- .h4_eq(FALSE)
    }
  }
  spec$l3 <- spec$l3[intersect(names(spec$l3), keep3)][keep3]
  spec$l4 <- spec$l4[intersect(names(spec$l4), keep4)][keep4]
  spec
}

.h4_key <- function(spec, coef, level) {
  # coef: "p", "p/q" or "p/q/s" with "intercept" allowed at any position
  parts <- strsplit(coef, "/")[[1]]
  k <- .coef_key(spec, parts[1])
  norm <- function(z) if (tolower(z) %in% c("intercept", "intrcpt", "intrcpt2", "intrcpt3")) "INTRCPT" else toupper(z)
  out <- k
  if (level >= 3) out <- paste(out, if (length(parts) >= 2) norm(parts[2]) else "INTRCPT", sep = "/")
  if (level >= 4) out <- paste(out, if (length(parts) >= 3) norm(parts[3]) else "INTRCPT", sep = "/")
  out
}

.h4_set <- function(spec, level, key, predictors, center, random, intercept, vars) {
  tab <- spec[[paste0("l", level)]]
  if (is.null(tab[[key]])) stop("there is no level-", level, " equation for ", key, " (check the equations above it)")
  for (v in predictors) if (!v %in% vars) stop("'", v, "' is not a level-", level, " variable")
  # "group": around the mean of the units within each unit one level up (HLM4's ",3" and ",4"
  # codes: "centered around the level-3 / level-4 mean")
  center <- rep_len(vapply(center, match.arg, "", c("none", "grand", "group")), length(predictors))
  if (level == 4 && any(center == "group")) stop("level-4 predictors can be centered around the grand mean only")
  eq <- tab[[key]]; eq$preds <- predictors; eq$center <- stats::setNames(center, predictors)
  if (!is.null(random)) eq$random <- isTRUE(random)
  if (!is.null(intercept)) eq$int <- isTRUE(intercept)
  spec[[paste0("l", level)]][[key]] <- eq
  .h4_sync(spec)
}

#' Write a level-4 equation (four-level models)
#'
#' In a four-level model each level-3 coefficient gamma_pqs (the coefficient
#' of term s in the level-3 equation for beta_pq) gets a level-4 equation.
#' @param spec model so far (from a four-level [hlm_data()]).
#' @param coef which level-3 coefficient, written "p/q/s": e.g.
#'   "intercept/intercept/intercept" for gamma_000, "time/intercept/small" for
#'   the coefficient of SMALL in the level-3 equation for TIME's intercept.
#'   Missing parts default to the intercept.
#' @param predictors level-4 variable(s).
#' @param center "none" or "grand", one value or one per predictor.
#' @param random TRUE if the coefficient varies randomly over level-4 units.
#' @param intercept FALSE to leave out the equation's intercept.
#' @export
level4 <- function(spec, coef = "intercept", predictors = character(0), center = "none", random = NULL, intercept = NULL) {
  if (!inherits(spec, "hlm4_spec")) stop("level4() is for four-level models (hlm_data(..., level4 =, id4 =))")
  .h4_set(spec, 4, .h4_key(spec, coef, 4), predictors, center, random, intercept, spec$data$l4vars)
}

.h4_level1 <- function(spec, vars, center, intercept) {
  center <- match.arg(center, .centers)
  if (isFALSE(intercept)) spec$l2[["INTRCPT"]] <- NULL
  if (isTRUE(intercept) && is.null(spec$l2[["INTRCPT"]])) spec$l2 <- c(list(INTRCPT = .h4_eq(TRUE)), spec$l2)
  for (v in vars) {
    if (!v %in% spec$data$l1vars) stop("'", v, "' is not a level-1 variable")
    if (v == spec$outcome) stop("the outcome can't also be a predictor")
    key <- toupper(v)
    if (key %in% toupper(spec$l1$var)) spec$l1$center[toupper(spec$l1$var) == key] <- center
    else { spec$l1 <- rbind(spec$l1, data.frame(var = v, center = center, stringsAsFactors = FALSE)); spec$l2[[key]] <- .h4_eq(FALSE) }
  }
  .h4_sync(spec)
}

.h4_structure <- function(spec) {
  rows <- list()
  for (p in .P(spec)) { pn <- .pnum(spec, p); t2 <- .eq_terms(spec$l2[[p]])
    for (a in seq_along(t2)) { k3 <- paste(p, names(t2)[a], sep = "/"); t3 <- .eq_terms(spec$l3[[k3]])
      for (b in seq_along(t3)) { k4 <- paste(k3, names(t3)[b], sep = "/"); t4 <- .eq_terms(spec$l4[[k4]])
        for (c in seq_along(t4)) rows[[length(rows) + 1]] <- data.frame(p = pn, q = t2[[a]], s = t3[[b]], t = t4[[c]], l1 = p,
          l2 = names(t2)[a], l3 = names(t3)[b], l4 = names(t4)[c], k3 = k3, k4 = k4,
          label = paste0(pn, t2[[a]], t3[[b]], t4[[c]]), stringsAsFactors = FALSE) } } }
  do.call(rbind, rows)
}

.h4_build <- function(spec) {
  D <- spec$data; d <- D$l1
  l2u <- unique(unlist(lapply(spec$l2, `[[`, "preds"))); l3u <- unique(unlist(lapply(spec$l3, `[[`, "preds"))); l4u <- unique(unlist(lapply(spec$l4, `[[`, "preds")))
  d <- cbind(.row = seq_len(nrow(d)), d)
  d <- merge(d, D$l2[, c(D$id2, l2u), drop = FALSE], by = D$id2, sort = FALSE)
  d <- merge(d, D$l3[, c(D$id3, l3u), drop = FALSE], by = D$id3, sort = FALSE)
  d <- merge(d, D$l4[, c(D$id4, l4u), drop = FALSE], by = D$id4, sort = FALSE)
  d <- d[order(d$.row), , drop = FALSE]
  ok <- stats::complete.cases(d[, unique(c(spec$outcome, spec$l1$var, l2u, l3u, l4u)), drop = FALSE]); d <- d[ok, , drop = FALSE]
  g2 <- match(d[[D$id2]], unique(d[[D$id2]])); g3 <- match(d[[D$id3]], unique(d[[D$id3]])); g4 <- match(d[[D$id4]], unique(d[[D$id4]]))
  first <- function(g) !duplicated(g)
  cen <- function(x, center, g, gp = NULL) {
    if (center == "none") return(x); u <- first(g)
    if (center == "group" && !is.null(gp)) { m <- tapply(x[u], gp[u], mean); return(x - m[as.character(gp)]) }
    x - mean(x[u]) }
  x1 <- list(INTRCPT = rep(1, nrow(d)))
  for (i in seq_len(nrow(spec$l1))) { v <- spec$l1$var[i]
    x1[[toupper(v)]] <- switch(spec$l1$center[i], none = d[[v]], grand = d[[v]] - mean(d[[v]]), group = d[[v]] - stats::ave(d[[v]], g2)) }
  up <- function(g) if (identical(g, g2)) g3 else if (identical(g, g3)) g4 else NULL
  w <- function(eq, term, g) if (term == "INTRCPT") 1 else { v <- eq$preds[toupper(eq$preds) == term]; cen(d[[v]], eq$center[[v]], g, up(g)) }
  st <- .h4_structure(spec)
  X <- matrix(0, nrow(d), nrow(st), dimnames = list(NULL, st$label))
  for (k in seq_len(nrow(st))) X[, k] <- x1[[st$l1[k]]] * w(spec$l2[[st$l1[k]]], st$l2[k], g2) * w(spec$l3[[st$k3[k]]], st$l3[k], g3) * w(spec$l4[[st$k4[k]]], st$l4[k], g4)
  Z2 <- NULL; Z3 <- NULL; Z4 <- NULL
  for (p in .P(spec)) if (spec$l2[[p]]$random) Z2 <- cbind(Z2, stats::setNames(list(x1[[p]]), p)[[1]])
  z2l <- Filter(function(p) spec$l2[[p]]$random, .P(spec))
  z3l <- Filter(function(k) spec$l3[[k]]$random, names(spec$l3)); z4l <- Filter(function(k) spec$l4[[k]]$random, names(spec$l4))
  for (k in z3l) { z <- strsplit(k, "/")[[1]]; Z3 <- cbind(Z3, x1[[z[1]]] * w(spec$l2[[z[1]]], z[2], g2)) }
  for (k in z4l) { z <- strsplit(k, "/")[[1]]; Z4 <- cbind(Z4, x1[[z[1]]] * w(spec$l2[[z[1]]], z[2], g2) * w(spec$l3[[paste(z[1], z[2], sep = "/")]], z[3], g3)) }
  mk <- function(Z, lab) { if (is.null(Z)) Z <- matrix(0, nrow(d), 0); colnames(Z) <- lab; Z }
  list(d = d, y = d[[spec$outcome]], X = X, Z2 = mk(Z2, z2l), Z3 = mk(Z3, z3l), Z4 = mk(Z4, z4l), g2 = g2, g3 = g3, g4 = g4, st = st,
       n_dropped = sum(!ok))
}

# -2 log L (full ML), with T_l = s2 L_l L_l' and s2, gamma profiled out.
# Absorb the level-2 random effects within level-2 units, then level 3 within
# level-3 units, then level 4 within level-4 units.
.h4_dev <- function(L2, L3, L4, pr, detail = FALSE) {
  m <- pr$m; ld <- 0
  absorb <- function(S, ZO, ZZ, L) {             # S - ZO' L (I + L'ZZL)^-1 L' ZO
    q <- ncol(L); if (!q) return(list(S = S, ld = 0))
    C <- diag(q) + crossprod(L, ZZ %*% L); R <- chol(C)
    W <- backsolve(R, crossprod(L, ZO), transpose = TRUE)
    list(S = S - crossprod(W), ld = 2 * sum(log(diag(R))))
  }
  S3 <- vector("list", pr$K3); S4 <- vector("list", pr$K4)
  for (j in seq_len(pr$J)) {
    a <- absorb(pr$OO[[j]], pr$ZO[[j]], pr$ZZ[[j]], L2); ld <- ld + a$ld
    k <- pr$k3[j]; S3[[k]] <- if (is.null(S3[[k]])) a$S else S3[[k]] + a$S
  }
  i3 <- pr$i3; keep3 <- setdiff(seq_len(m), i3)
  for (k in seq_len(pr$K3)) {
    S <- S3[[k]]
    a <- absorb(S[keep3, keep3, drop = FALSE], S[i3, keep3, drop = FALSE], S[i3, i3, drop = FALSE], L3); ld <- ld + a$ld
    l <- pr$k4[k]; S4[[l]] <- if (is.null(S4[[l]])) a$S else S4[[l]] + a$S
  }
  i4 <- pr$i4; keep4 <- setdiff(seq_len(length(keep3)), i4)
  tot <- 0; tops <- if (detail) vector("list", pr$K4)
  for (l in seq_len(pr$K4)) {
    S <- S4[[l]]
    a <- absorb(S[keep4, keep4, drop = FALSE], S[i4, keep4, drop = FALSE], S[i4, i4, drop = FALSE], L4); ld <- ld + a$ld
    tot <- tot + a$S; if (detail) tops[[l]] <- a$S
  }
  p <- pr$p; XMX <- tot[seq_len(p), seq_len(p), drop = FALSE]; XMy <- tot[seq_len(p), p + 1]; yMy <- tot[p + 1, p + 1]
  R <- tryCatch(chol(XMX), error = function(e) NULL); if (is.null(R)) return(if (detail) NULL else 1e100)
  g <- backsolve(R, backsolve(R, XMy, transpose = TRUE))
  # REML (added Dec 11, 2026; HLM4 itself has full ML only): N - p in place of N, plus
  # log|X'MX| (= log|X'V^-1 X| + p log s2), the restricted likelihood of the two- and
  # three-level fits
  nn <- if (isTRUE(pr$reml)) pr$n - p else pr$n
  if (!is.null(pr$s2fix)) {   # sigma^2 fixed (HLM's fixsigma2: in a normal model)
    s2 <- pr$s2fix; dev <- ld + nn * log(2 * pi * s2) + (yMy - sum(g * XMy)) / s2
  } else { s2 <- (yMy - sum(g * XMy)) / nn; dev <- ld + nn * log(2 * pi * s2) + nn }
  if (isTRUE(pr$reml)) dev <- dev + 2 * sum(log(diag(R)))
  if (detail) list(dev = dev, gamma = g, s2 = s2, R = R, tops = tops) else dev
}

.h4_prep <- function(b) {
  p <- ncol(b$X); q3 <- ncol(b$Z3); q4 <- ncol(b$Z4)
  O <- cbind(b$X, b$Z3, b$Z4, b$y); m <- ncol(O)
  idx <- split(seq_along(b$y), b$g2)
  list(OO = lapply(idx, function(i) crossprod(O[i, , drop = FALSE])), ZO = lapply(idx, function(i) crossprod(b$Z2[i, , drop = FALSE], O[i, , drop = FALSE])),
       ZZ = lapply(idx, function(i) crossprod(b$Z2[i, , drop = FALSE])), J = length(idx),
       k3 = b$g3[!duplicated(b$g2)], k4 = b$g4[!duplicated(b$g3)], K3 = max(b$g3), K4 = max(b$g4),
       i3 = if (q3) p + seq_len(q3) else integer(0), i4 = if (q4) p + seq_len(q4) else integer(0), # i4 indexes after Z3 is absorbed
       p = p, m = m, n = length(b$y), q2 = ncol(b$Z2), q3 = q3, q4 = q4)
}

.run_hlm4 <- function(spec, tol = 1e-12) {
  # (an ordinal or multinomial outcome was fitted as if it were normal until Dec 3, 2026)
  if (isTRUE(spec$settings$family %in% c("ordinal", "multinomial")))
    stop("ordinal and multinomial outcomes are available for two- and three-level models")
  if (.nonnormal(spec)) return(.run_hlm4_pql(spec))
  b <- .h4_build(spec)
  # equality constraints on the fixed effects (HLM4's constrain:): fit with X C, then report
  # delta = C delta_free (C V C' and the full model's d.f.), as at two and three levels
  C <- .constraint_matrix(spec$settings$constraints, colnames(b$X)); bfull <- b
  if (!is.null(C)) b$X <- b$X %*% C
  pr <- .h4_prep(b); pr$s2fix <- spec$settings$sigma2_fixed
  reml <- identical(spec$settings$method, "REML"); pr$reml <- reml
  q2 <- pr$q2; q3 <- pr$q3; q4 <- pr$q4; diag_only <- spec$settings$tau == "diagonal"
  n2 <- .ntheta(q2, diag_only); n3 <- .ntheta(q3, diag_only); n4 <- .ntheta(q4, diag_only)
  Ls <- function(th) list(.theta_to_L(th[seq_len(n2)], q2, diag_only), .theta_to_L(th[n2 + seq_len(n3)], q3, diag_only),
                          .theta_to_L(th[n2 + n3 + seq_len(n4)], q4, diag_only))
  f <- function(th) { L <- Ls(th); tryCatch(.h4_dev(L[[1]], L[[2]], L[[3]], pr), error = function(e) 1e100) }
  st0 <- function(q, s) if (!q) numeric(0) else if (diag_only) rep(s, q) else { L <- diag(s, q); L[lower.tri(L, diag = TRUE)] }
  best <- NULL
  ev_all <- 0
  for (s0 in c(0.5, 1, 0.2)) {
    r <- .nlminb_guarded(c(st0(q2, s0), st0(q3, s0 / 2), st0(q4, s0 / 2)), f, control = list(rel.tol = tol, eval.max = 5000, iter.max = 3000))
    ev_all <- ev_all + .or(.oc(r)[["ev"]], 0)
    if (is.null(best) || r$objective < best$objective) best <- r
  }
  # a BFGS check from the best search, as in the two- and three-level fits (nlminb reports
  # "singular convergence" when a variance is at 0, although it is at the maximum)
  r2 <- stats::optim(best$par, f, method = "BFGS", control = list(reltol = 1e-14, maxit = 2000))
  best$conv_ok <- best$convergence == 0 || r2$convergence == 0; best$check <- r2
  if (r2$value < best$objective) { best$par <- r2$par; best$objective <- r2$value }
  ev_all <- ev_all + .or(.oc(r2)[["ev"]], 0)
  L <- Ls(best$par); fin <- .h4_dev(L[[1]], L[[2]], L[[3]], pr, detail = TRUE); s2 <- fin$s2
  mkT <- function(Lm, lab) { Tm <- s2 * tcrossprod(Lm); dimnames(Tm) <- list(lab, lab); Tm }
  g <- fin$gamma; V <- s2 * chol2inv(fin$R)
  if (!is.null(C)) { g <- drop(C %*% g); V <- C %*% V %*% t(C); b <- bfull }
  g <- stats::setNames(g, colnames(b$X)); dimnames(V) <- list(names(g), names(g))
  fit <- list(spec = spec, build = b, gamma = g, vcov = V, vcov_robust = NULL, sigma2 = s2, constraint = C,
              tau2 = mkT(L[[1]], colnames(b$Z2)), tau3 = mkT(L[[2]], colnames(b$Z3)), tau4 = mkT(L[[3]], colnames(b$Z4)),
              deviance = fin$dev, n = pr$n, J = pr$J, K = pr$K3, L = pr$K4, method = if (reml) "REML" else "ML", converged = isTRUE(best$conv_ok),
              npar = (if (reml) 0 else pr$p) + is.null(pr$s2fix) + (if (diag_only) q2 + q3 + q4 else (q2 * (q2 + 1) + q3 * (q3 + 1) + q4 * (q4 + 1)) / 2))
  fit$optimizer <- best
  fit$iter_info <- .iter_opt(best, best$check, starts = 3, evaluations = ev_all,
                            what = if (reml) "restricted likelihood" else "likelihood")
  fit$df <- .h4_df(fit)
  fit$unit_ols <- tryCatch(.h4_vc(fit), error = function(e) NULL)
  class(fit) <- c("hlm4_fit", "hlm_fit")
  fit
}

# HLM4's approximate d.f. (worked out from HLM4 8.2 runs, Nov 12): each fixed
# effect delta_pqst is classed by whether pi_p is random at level 2 (r2),
# beta_pq at level 3 (r3) and gamma_pqs at level 4 (r4).
#  - r4:            L - (number of deltas in random level-4 equations with the same r2 and r3)
#  - r3, not r4:    K - L * (level-4 random effects with the same r2 status) - (deltas in this class)
#  - r2, not r3:    J - K * (all level-3 random effects) - (deltas in this class)
#  - none:          N - J * (level-2 random effects) - K * (level-3 random effects) - (deltas in this class)
.h4_df <- function(fit) {
  spec <- fit$spec; st <- fit$build$st
  r2 <- vapply(st$l1, function(p) spec$l2[[p]]$random, TRUE); r3 <- vapply(st$k3, function(k) spec$l3[[k]]$random, TRUE)
  r4 <- vapply(st$k4, function(k) spec$l4[[k]]$random, TRUE)
  R2 <- ncol(fit$build$Z2); R3 <- ncol(fit$build$Z3)
  rand4 <- names(spec$l4)[vapply(spec$l4, `[[`, TRUE, "random")]
  r2of <- function(k) spec$l2[[strsplit(k, "/")[[1]][1]]]$random
  N <- fit$n; J <- fit$J; K <- fit$K; L <- fit$L
  df <- numeric(nrow(st))
  for (i in seq_len(nrow(st))) {
    df[i] <- if (r4[i]) L - sum(r4 & r3 & r2 == r2[i] & r3 == r3[i])
             else if (r3[i]) K - L * sum(vapply(rand4, r2of, TRUE) == r2[i]) - sum(r3 & !r4 & r2 == r2[i])
             else if (r2[i]) J - K * R3 - sum(r2 & !r3)
             else N - J * R2 - K * R3 - sum(!r2 & !r3)
  }
  stats::setNames(df, st$label)
}

.h4_equations <- function(spec) {
  G <- .greek(); dl <- "\u03b4"; out <- character(0); Y <- paste0(toupper(spec$outcome), "_tijk")
  nm <- function(eq, s, lev) { v <- eq$preds[s]; if (eq$center[[v]] == "grand") paste0("(", toupper(v), " - mean(", toupper(v), "))") else toupper(v) }
  orz <- function(r) if (length(r)) paste(r, collapse = " + ") else "0"
  l1 <- if ("INTRCPT" %in% .P(spec)) paste0(G$p, "0") else character(0)
  for (i in seq_len(nrow(spec$l1))) l1 <- c(l1, paste0(G$p, i, "*", .cname(spec$l1$var[i], spec$l1$center[i], 1, "")))
  fam <- .or(spec$settings$family, "normal")
  # a non-normal outcome: the sampling model and link, then the linear predictor (added Dec 2)
  lev1 <- switch(fam,
    bernoulli = , binomial = c(if (fam == "binomial") paste0("    ", Y, " | ", G$p, " ~ Binomial(", toupper(.or(spec$settings$trials, "n")), "_tijk, phi_tijk)"),
                               paste0("    Prob(", Y, " = 1 | ", G$p, ") = phi_tijk"),
                               "    log[phi_tijk/(1 - phi_tijk)] = eta_tijk", paste0("    eta_tijk = ", orz(l1))),
    poisson = c(paste0("    E(", Y, " | ", G$p, ") = ", if (!is.null(spec$settings$exposure)) paste0(toupper(spec$settings$exposure), "_tijk*"), "lambda_tijk"),
                "    log[lambda_tijk] = eta_tijk", paste0("    eta_tijk = ", orz(l1))),
    paste0("    ", Y, " = ", orz(c(l1, "e"))))
  out <- c(out, "Level-1 model", lev1, "Level-2 model")
  for (p in .P(spec)) { pn <- .pnum(spec, p); eq <- spec$l2[[p]]
    r <- c(if (.has_int(eq)) paste0(G$b, pn, "0"), vapply(seq_along(eq$preds), function(s) paste0(G$b, pn, s, "*", nm(eq, s)), ""), if (eq$random) paste0("r", pn))
    out <- c(out, paste0("    ", G$p, pn, " = ", orz(r))) }
  lab3 <- function(k) { z <- strsplit(k, "/")[[1]]; t2 <- .eq_terms(spec$l2[[z[1]]]); paste0(.pnum(spec, z[1]), t2[[z[2]]]) }
  out <- c(out, "Level-3 model")
  for (k in names(spec$l3)) { eq <- spec$l3[[k]]; a <- lab3(k)
    r <- c(if (.has_int(eq)) paste0(G$g, a, "0"), vapply(seq_along(eq$preds), function(s) paste0(G$g, a, s, "*", nm(eq, s)), ""), if (eq$random) paste0("u", a))
    out <- c(out, paste0("    ", G$b, a, " = ", orz(r))) }
  out <- c(out, "Level-4 model")
  for (k in names(spec$l4)) { eq <- spec$l4[[k]]; z <- strsplit(k, "/")[[1]]; k3 <- paste(z[1], z[2], sep = "/")
    a <- paste0(lab3(k3), .eq_terms(spec$l3[[k3]])[[z[3]]])
    r <- c(if (.has_int(eq)) paste0(dl, a, "0"), vapply(seq_along(eq$preds), function(s) paste0(dl, a, s, "*", nm(eq, s)), ""), if (eq$random) paste0("v", a))
    out <- c(out, paste0("    ", G$g, a, " = ", orz(r))) }
  out
}

#' @export
print.hlm4_fit <- function(x, ...) {
  G <- .greek(); dl <- "\u03b4"; pql <- identical(x$method, "PQL")
  if (pql) {
    fam <- x$family
    cat("Method of estimation: penalized quasi-likelihood (PQL, full ML on the working model; four-level model); ",
        switch(fam, bernoulli = "Bernoulli outcome, logit link", binomial = "binomial outcome, logit link", poisson = "Poisson outcome, log link"), "\n", sep = "")
  } else if (identical(x$method, "REML")) {
    cat("Method of estimation: restricted maximum likelihood (REML; HLM4 itself offers full ML only)\n")
  } else cat("Method of estimation: full maximum likelihood (four-level model, as HLM4)\n")
  cat("Level-1 units:", x$n, "  Level-2 units:", x$J, "  Level-3 units:", x$K, "  Level-4 units:", x$L, "\n\n")
  cat(.h4_equations(x$spec), sep = "\n")
  if (!pql) cat("\n", G$s, " = ", formatC(x$sigma2, format = "f", digits = 5), "\n", sep = "")
  else if (isTRUE(is.finite(x$sigma2))) cat("\n", G$s, " = ", formatC(x$sigma2, format = "f", digits = 5), " (over-dispersion)\n", sep = "")
  pt <- function(Tm, name) if (length(Tm)) { cat("\n", name, "\n", sep = ""); for (i in seq_len(nrow(Tm)))
    cat(sprintf("  %-28s", rownames(Tm)[i]), paste(formatC(Tm[i, ], format = "f", digits = 5, width = 11), collapse = ""), "\n", sep = "") }
  pt(x$tau2, paste(G$t, G$p)); pt(x$tau3, paste(G$t, G$b)); pt(x$tau4, paste(G$t, G$g))
  cat("\nFinal estimation of fixed effects\n\n")
  cat(sprintf("%-40s %12s %12s %9s %8s %8s\n", "Fixed Effect", "Coefficient", "Std. error", "t-ratio", "d.f.", "p-value"))
  st <- x$build$st; se <- sqrt(diag(x$vcov)); t <- x$gamma / se
  # with constraints, as HLM: each set of equal effects once, under its first member, marked "*"
  shown <- seq_len(nrow(st)); star <- rep("", nrow(st))
  if (!is.null(x$constraint)) {
    C <- x$constraint; star[rowSums(C[, colSums(C) > 1, drop = FALSE]) > 0] <- " *"; shown <- which(.shown(x))
  }
  for (i in shown) cat(sprintf("%s %12.6f %12.6f %9.3f %8d %8s\n",
    format(paste0(.lvl1name(st$l1[i], TRUE), "/", .lvl2name(st$l2[i]), "/", .lvl3name(st$l3[i]), "/", if (st$l4[i] == "INTRCPT") "INTRCPT4" else st$l4[i], ", ", dl, st$label[i], star[i]), width = 40),
    x$gamma[i], se[i], t[i], as.integer(x$df[i]), .fmt_p(p_t(t[i], x$df[i]))))
  if (pql) {
    cat(if (x$family == "poisson") "\nEvent-rate ratios" else "\nOdds ratios", "(unit-specific model): exp(coefficient)\n")
    for (i in shown) {
      q <- stats::qt(0.975, x$df[i])
      cat(sprintf("    %s %10.6f   (%.3f, %.3f)\n", format(paste0(dl, st$label[i]), width = 10), exp(x$gamma[i]),
                  exp(x$gamma[i] - q * se[i]), exp(x$gamma[i] + q * se[i])))
    }
  }
  vc <- variance_components(x)
  for (lev in c(2, 3, 4)) { v <- vc[vc$level %in% (if (lev == 2) 1:2 else lev), ]; if (!nrow(v)) next
    cat("\nFinal estimation of ", if (lev == 2) "level-1 and level-2" else paste0("level-", lev), " variance components\n\n", sep = "")
    cat(sprintf("%-34s %10s %11s %6s %12s %8s %12s\n", "Random Effect", "Std. dev.", "Variance", "d.f.", "Chi-square", "p-value", "Reliability"))
    for (i in seq_len(nrow(v))) cat(sprintf("%-34s %10.5f %11.5f %6s %12s %8s %12s\n", v$effect[i], v$sd[i], v$variance[i],
      if (is.na(v$df[i])) "" else as.integer(v$df[i]), if (is.na(v$chisq[i])) "" else sprintf("%.5f", v$chisq[i]),
      if (is.na(v$p[i])) "" else .fmt_p(v$p[i]), if (is.na(v$reliability[i])) "" else sprintf("%.3f", v$reliability[i])))
  }
  if (pql) {
    cat("\n(PQL gives no deviance: its likelihood is only approximate.)\n")
    it <- x$iter_info
    if (!is.null(it)) cat("Converged after ", it$iterations, " macro iterations (updates of the working model) and ", it$micro,
                          " micro iterations within them.\n", sep = "")
  } else cat("\nDeviance = ", formatC(x$deviance, format = "f", digits = 6), "\nNumber of estimated parameters = ", x$npar, "\n", sep = "")
  .print_boundary(x)
  invisible(x)
}


# Four-level models with a Bernoulli, binomial or Poisson outcome (PQL, as HLM4 offers;
# HLM4 8.2 itself stops with "a near singularity is likely" on every such model tried,
# so these are checked against the same estimator in HLM2/HLM3 form instead).
.run_hlm4_pql <- function(spec) {
  # (asking for AGQ or Laplace got PQL silently until Dec 3, 2026)
  if (!.or(spec$settings$method, "PQL") %in% c("PQL", "ML", "REML"))
    stop("four-level models with a Bernoulli, binomial or Poisson outcome are fitted by PQL (as HLM4 offers), not by ", spec$settings$method)
  b <- .h4_build(spec); diag_only <- spec$settings$tau == "diagonal"
  fz <- function(Z, g) list(Z = .h3_zfac(Z, g, max(g), g, seq_along(g), FALSE), q = ncol(Z), U = max(g))
  facs <- list(fz(b$Z2, b$g2), fz(b$Z3, b$g3), fz(b$Z4, b$g4))
  # equality constraints: PQL with X C, reported as delta = C delta_free (as .run_hlm4())
  C <- .constraint_matrix(spec$settings$constraints, colnames(b$X)); bc <- b
  if (!is.null(C)) bc$X <- b$X %*% C
  f <- .pql_xc(spec, bc, facs, rep(diag_only, 3))
  g <- drop(f$gamma); V <- as.matrix(f$V)
  if (!is.null(C)) { g <- drop(C %*% g); V <- C %*% V %*% t(C) }
  lab <- colnames(b$X); g <- stats::setNames(g, lab); dimnames(V) <- list(lab, lab)
  mkT <- function(Tm, l) { Tm <- as.matrix(Tm); dimnames(Tm) <- list(l, l); Tm }
  fit <- list(spec = spec, build = b, gamma = g, vcov = V, vcov_robust = NULL, sigma2 = if (f$od) f$s2 else NA,
              tau2 = mkT(f$T[[1]], colnames(b$Z2)), tau3 = mkT(f$T[[2]], colnames(b$Z3)), tau4 = mkT(f$T[[3]], colnames(b$Z4)),
              constraint = C,
              deviance = NA, n = length(b$y), J = max(b$g2), K = max(b$g3), L = max(b$g4), method = "PQL", converged = f$converged,
              npar = NA, family = spec$settings$family, iterations = f$iterations, random_part = f$rp)
  fit$df <- .h4_df(fit)
  fit$iter_info <- f$iter
  # the final working model: the data times sqrt(v(mu)), the working variate as the
  # outcome, sigma^2 = 1 (or the over-dispersion); the reliabilities, chi-squares and
  # residual files come from it, as HLM2's and HLM3's do for PQL fits (added Dec 2)
  sw <- sqrt(f$w); bw <- b
  bw$y <- f$z * sw; bw$X <- b$X * sw; bw$Z2 <- b$Z2 * sw; bw$Z3 <- b$Z3 * sw; bw$Z4 <- b$Z4 * sw
  fit$working <- bw; fit$working_z <- f$z; fit$working_w <- f$w
  fit$unit_ols <- tryCatch(.h4_vc(c(fit[setdiff(names(fit), c("build", "sigma2"))], list(build = bw, sigma2 = if (f$od) f$s2 else 1))),
                           error = function(e) NULL)
  class(fit) <- c("hlm4_fit", "hlm_fit")
  fit
}
