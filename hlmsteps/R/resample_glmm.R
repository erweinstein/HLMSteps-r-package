# The cluster bootstrap and unit-deletion influence diagnostics for Bernoulli, binomial and
# Poisson models (Dec 8, 2026, evening). The linear versions (R/bootstrap.R, R/influence.R)
# refit the likelihood directly on the model's design; these refit the whole model with
# run_model(), by the fit's own method (PQL, AGQ, Laplace or Laplace-6), on a new data set:
#
# - the cluster bootstrap's data sets take the top-level units drawn by
#   sample.int(K, K, replace = TRUE), as for linear models, each drawn unit a new unit
#   (new IDs 1, 2, ..., K; at three levels its level-2 units are numbered on in order), so
#   predictors are centred anew in each data set, as they would be in a new sample;
# - the influence diagnostics' data sets leave out one unit each.
#
# The statistics are those of the linear versions: the fixed effects and the lower
# triangle of each tau (and sigma^2 when the model is over-dispersed), Cook's distance,
# MDFFITS, COVTRACE and COVRATIO from the fixed effects' model-based covariance matrices,
# and the relative change in each variance component. Leverage isn't given: its definition
# rests on the linear model's hat matrix. HLMSteps' built-in engine draws the same units
# and refits the same models.

.glmm_refuse <- paste("the bootstrap and influence diagnostics for binary and count outcomes are computed for two- and three-level",
                       "Bernoulli, binomial and Poisson models, without plausible values, imputation or Bayesian estimation, as yet")

.glmm_is <- function(fit) isTRUE(fit$spec$settings$family %in% c("bernoulli", "binomial", "poisson"))

.glmm_check <- function(fit) {
  st <- fit$spec$settings
  if (!inherits(fit, "hlm_fit") || inherits(fit, c("hlm4_fit", "hlm_crossed_fit", "hmlm_fit", "hlm_combined")) ||
      !is.null(fit$pv) || !.glmm_is(fit) || !is.null(st$bayes) || !is.null(st$autoimpute) || length(fit$spec$plausible_values) ||
      isTRUE(fit$spec$imputed) || !is.null(fit$imputations) || !isTRUE(fit$spec$levels %in% 2:3))
    stop(.glmm_refuse, call. = FALSE)
}

# a data set of the top-level units `ids` (repeats allowed), in that order, each a new unit
.glmm_data <- function(D, ids) {
  nid <- function(k, like) if (is.numeric(like)) as.numeric(k) else as.character(k)
  key <- function(v) as.character(v)
  if (is.null(D$l3)) {
    i2 <- D$id2
    r1 <- split(seq_len(nrow(D$l1)), factor(key(D$l1[[i2]]), levels = unique(key(D$l1[[i2]]))))[ids]
    l1 <- D$l1[unlist(r1, use.names = FALSE), , drop = FALSE]
    l1[[i2]] <- nid(rep(seq_along(ids), lengths(r1)), D$l1[[i2]])
    l2 <- D$l2[match(ids, key(D$l2[[i2]])), , drop = FALSE]; l2[[i2]] <- nid(seq_along(ids), D$l2[[i2]])
    rownames(l1) <- NULL; rownames(l2) <- NULL
    D$l1 <- l1; D$l2 <- l2
    return(D)
  }
  i2 <- D$id2; i3 <- D$id3
  l3 <- D$l3[match(ids, key(D$l3[[i3]])), , drop = FALSE]; l3[[i3]] <- nid(seq_along(ids), D$l3[[i3]])
  k2 <- split(seq_len(nrow(D$l2)), factor(key(D$l2[[i3]]), levels = unique(key(D$l2[[i3]]))))[ids]
  r2 <- unlist(k2, use.names = FALSE)
  l2 <- D$l2[r2, , drop = FALSE]
  new2 <- seq_along(r2); l2[[i3]] <- nid(rep(seq_along(ids), lengths(k2)), D$l2[[i3]])
  old2 <- key(D$l2[[i2]])[r2]; l2[[i2]] <- nid(new2, D$l2[[i2]])
  r1s <- split(seq_len(nrow(D$l1)), factor(key(D$l1[[i2]]), levels = unique(key(D$l1[[i2]]))))[old2]
  l1 <- D$l1[unlist(r1s, use.names = FALSE), , drop = FALSE]
  l1[[i2]] <- nid(rep(new2, lengths(r1s)), D$l1[[i2]])
  if (i3 %in% names(l1)) l1[[i3]] <- nid(rep(rep(seq_along(ids), lengths(k2)), lengths(r1s)), D$l1[[i3]])
  rownames(l1) <- NULL; rownames(l2) <- NULL; rownames(l3) <- NULL
  D$l1 <- l1; D$l2 <- l2; D$l3 <- l3
  D
}

# the IDs of the fit's top-level units, as the data hold them, in the fit's order
.glmm_ids <- function(fit) .inf_ids(fit, if (!is.null(fit$build$g3)) 3 else 2)

# a fit's statistics: the fixed effects, sigma^2 if over-dispersed, each tau's lower triangle
.glmm_stats <- function(f, xn) {
  b <- f$build; three <- !is.null(b$g3)
  z2 <- colnames(b$Z2); z3 <- if (three) colnames(b$Z3) else character(0)
  v <- .boot_stats(unname(f$gamma), if (isTRUE(f$spec$settings$overdispersion)) f$sigma2 else NA_real_,
                   as.matrix(f$tau2), if (three) as.matrix(f$tau3), z2, z3, xn)
  if (!isTRUE(f$spec$settings$overdispersion)) v <- v[names(v) != "sigma2"]
  v
}

# refit the model on data D (NULL if it fails)
.glmm_refit <- function(fit, D) {
  s <- fit$spec; s$data <- D
  tryCatch(suppressWarnings(run_model(s)), error = function(e) NULL)
}

.boot_glmm <- function(fit, B, type, level, seed, keep) {
  .glmm_check(fit)
  if (type != "cluster") stop("for binary and count outcomes the bootstrap resamples units (type = \"cluster\"); the parametric bootstrap is for linear models, as yet", call. = FALSE)
  ids <- .glmm_ids(fit); K <- length(ids); xn <- names(fit$gamma)
  t0 <- .glmm_stats(fit, xn)
  set.seed(seed)
  rep <- matrix(NA_real_, B, length(t0), dimnames = list(NULL, names(t0)))
  draws <- vector("list", min(keep, B)); failed <- 0L
  for (r in seq_len(B)) {
    idx <- sample.int(K, K, replace = TRUE)
    if (r <= keep) draws[[r]] <- idx
    f <- .glmm_refit(fit, .glmm_data(fit$spec$data, ids[idx]))
    if (is.null(f)) { failed <- failed + 1L; next }
    v <- .glmm_stats(f, xn)
    if (length(v) != length(t0)) { failed <- failed + 1L; next }
    rep[r, ] <- v
  }
  .boot_finish(fit, t0, rep, draws, failed, B, type, level, seed)
}

.inf_glmm <- function(fit, level) {
  .glmm_check(fit)
  three <- !is.null(fit$build$g3)
  if (is.null(level)) level <- if (three) 3 else 2
  if (level != (if (three) 3 else 2)) stop("for binary and count outcomes, influence is computed for the top-level units", call. = FALSE)
  ids <- .glmm_ids(fit); J <- length(ids); p <- length(fit$gamma)
  V0 <- unname(as.matrix(fit$vcov)); g0 <- unname(fit$gamma); V0i <- solve(V0)
  vc0 <- .inf_varcomp(if (isTRUE(fit$spec$settings$overdispersion)) fit$sigma2 else 0, as.matrix(fit$tau2),
                      if (three) as.matrix(fit$tau3) else NULL)
  out <- matrix(NA_real_, J, 4, dimnames = list(NULL, c("cooksd", "mdffits", "covtrace", "covratio")))
  rvc <- matrix(NA_real_, J, length(vc0), dimnames = list(NULL, paste0("rvc.", names(vc0))))
  gd <- matrix(NA_real_, J, p, dimnames = list(NULL, colnames(fit$build$X)))
  for (u in seq_len(J)) {
    f <- .glmm_refit(fit, .glmm_data(fit$spec$data, ids[-u]))
    if (is.null(f) || length(f$gamma) != p) next
    Vd <- unname(as.matrix(f$vcov)); d <- g0 - unname(f$gamma)
    out[u, ] <- c(sum(d * (V0i %*% d)) / p, sum(d * solve(Vd, d)) / p, abs(sum(diag(V0i %*% Vd)) - p), det(Vd) / det(V0))
    vcd <- .inf_varcomp(if (isTRUE(fit$spec$settings$overdispersion)) f$sigma2 else 0, as.matrix(f$tau2),
                        if (three) as.matrix(f$tau3) else NULL, keep0 = TRUE)
    rvc[u, ] <- vcd[names(vc0)] / vc0 - 1
    gd[u, ] <- f$gamma
  }
  g <- if (three) fit$build$g3 else fit$build$g2
  q <- stats::quantile(out[, "cooksd"], c(0.25, 0.75), na.rm = TRUE, names = FALSE)
  cut <- q[2] + 3 * (q[2] - q[1])
  units <- data.frame(id = ids, n = as.vector(table(factor(g, levels = seq_len(J)))), out,
                      leverage = NA_real_, leverage_fixef = NA_real_, leverage_ranef = NA_real_, rvc,
                      flagged = out[, "cooksd"] > cut, check.names = FALSE, stringsAsFactors = FALSE)
  structure(list(units = units, fixed_deleted = gd, fixed = stats::setNames(g0, colnames(fit$build$X)), labels = .inf_fixed_labels(fit),
                 cutoff = cut, level = level, method = fit$method, failed = sum(is.na(out[, 1])), glmm = TRUE), class = "hlm_influence")
}
