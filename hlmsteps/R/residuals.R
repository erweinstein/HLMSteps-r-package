# Level-2 residual file (two-level models), as HLM writes it.

#' Level-2 residuals (HLM's level-2 residual file)
#'
#' One row per level-2 unit, with HLM's column names:
#' \describe{
#'   \item{L2ID, NJ}{unit ID and number of level-1 units}
#'   \item{EB*}{empirical Bayes (posterior mean) residuals, T Z'V^-1 (y - X g)}
#'   \item{OL*}{the unit's own OLS coefficient minus its fitted value (units with sufficient data)}
#'   \item{FV*}{fitted value of each coefficient from its level-2 equation}
#'   \item{EC*}{empirical Bayes coefficients, FV + EB}
#'   \item{PVpq}{posterior (co)variances of the residuals, including uncertainty in the fixed effects;
#'     p and q are the level-1 coefficients' places in HLM's command file, which lists the
#'     level-1 predictors in the data's order (INTRCPT1 is 0), as HLM2 numbers them}
#'   \item{PVCpq}{posterior (co)variances of the EB coefficients}
#'   \item{MDIST}{Mahalanobis distance of the EB residuals, u'(T - PV)^-1 u}
#'   \item{CHIPCT}{expected value of MDIST for a chi-square Q-Q plot: the chi-square
#'     quantile at (rank - 0.5)/J computed as HLM does, with the starting
#'     approximation of Best & Roberts' algorithm AS 91 (no refinement steps), so
#'     it can differ from \code{qchisq} by a few hundredths}
#'   \item{LNTOTVAR}{log of the total standard deviation within the unit:
#'     1/2 ln((sum (y - ybar_j)^2 + 1)/(n_j - 1)), as the HLM manual describes it
#'     (and as its example output shows). HLM 8.2 leaves out the centering at the
#'     unit mean; \code{compat = TRUE} reproduces that.}
#'   \item{OLSRSVAR}{log of the residual standard deviation from the unit's OLS
#'     regression (fixed slopes treated as known): 1/2 ln((SSR + 1)/(n_j - q));
#'     missing for units without sufficient data}
#'   \item{MDRSVAR}{log of the residual standard deviation from the fixed effects:
#'     1/2 ln((sum (r - rbar_j)^2 + 1)/(n_j - 1)), where r subtracts the fixed part
#'     of every coefficient except the intercept, as in the HLM manual's example
#'     output. HLM 8.2 again leaves out the centering at the unit mean;
#'     \code{compat = TRUE} reproduces that. (HLM's Stata files spell it MSRSVAR.)}
#' }
#' followed by the level-2 variables in the model, in the data's order, each centered as
#' in the model (around its grand mean if so centered in any equation), as HLM2 writes them.
#'
#' FIRC runs: EBINTRCPT1 and OLINTRCPT1 are the unit intercepts' posterior means
#' (flat prior) and OLS estimates; PV is their joint posterior covariance without
#' the fixed-effects term; there are no FV/EC columns for the intercept and no PVC;
#' MDIST uses HLM's T (intercept row from the posterior moments) and is missing where
#' T - PV isn't positive definite. Bernoulli, binomial and Poisson outcomes (PQL,
#' including weighted and FIRC runs): the files of the final PQL working model, as
#' HLM2 writes them. Weighted runs:
#' as HLM2 writes them, the residuals of the transformed model (u* = sqrt(w2) u,
#' covariance T), PV without the fixed-effects term, no PVC, and CHIPCT, MDIST, the
#' dispersion columns and the OL columns missing. Runs with a heterogeneous
#' level-1 variance ([level1_variance()]): the posterior uses each case's own
#' sigma^2 (not yet checked against HLM's file). Known level-1 variances (V-known
#' models, e.g. Fay-Herriot small-area models or meta-analysis): each case's own known
#' variance (HLM2 doesn't write these files).
#' @param object fitted two-level model.
#' @param compat TRUE to reproduce HLM 8.2's LNTOTVAR and MDRSVAR (no centering
#'   at the unit mean); defaults to the model's \code{estimation(compat = )} setting.
#' @param ... unused.
#' @export
residuals.hlm_fit <- function(object, compat = isTRUE(object$spec$settings$compat), ...) {
  fit <- object
  # known level-1 variances (V-known; a Fay-Herriot model when each unit has one record):
  # each case's own variance in the posterior, as for a level-1 variance model (Dec 5, 2026)
  if (!is.null(fit$spec$settings$vknown)) { fit$hetero <- list(sigma2_i = fit$build$d[[fit$spec$settings$vknown]]); fit$sigma2 <- 1 }
  if (fit$spec$levels != 2) stop("residual files are implemented for two-level models")
  if (!identical(.or(fit$spec$settings$family, "normal"), "normal")) return(.residuals_pql(fit, 2))
  if (isTRUE(fit$build$firc) || !is.null(fit$weights)) {
    if (!identical(fit$spec$settings$family, "normal")) stop("residual files for FIRC and weighted runs are implemented for linear models")
    if (isTRUE(fit$build$firc)) return(.residuals_firc(fit, compat))
  }
  weighted <- !is.null(fit$weights)
  # PQL working models (.residuals_pql): HLM2's PV leaves out the fixed-effects term, as for weighted runs
  nofix <- isTRUE(fit$pv_without_fixed)
  # Full ML (found Nov 29 on HSB, as SSI's FAQ "Calculating posterior variances" says): HLM2's
  # PV leaves out the fixed-effects term (it is there only under REML), and there are no PVC
  # columns
  ml <- identical(fit$method, "ML")
  nofix <- nofix || ml
  b <- fit$build; spec <- fit$spec; st <- b$st
  rand <- colnames(b$Z2); q <- length(rand)
  Tm <- fit$tau2; s2 <- fit$sigma2; Vg <- fit$vcov; g <- fit$gamma
  # heterogeneous level-1 variance: each case's own sigma^2 (the R loop below)
  s2i <- if (!is.null(fit$hetero)) unname(fit$hetero$sigma2_i)
  idx <- split(seq_along(b$y), b$g2); J <- length(idx)
  e <- b$y - drop(b$X %*% g)
  u <- fit$unit_ols
  EB <- matrix(NA, J, q); PV <- vector("list", J); PVC <- vector("list", J); MD <- numeric(J)
  # map from gamma to fitted random coefficients: q x p matrix per unit
  if (q && .use_rust() && is.null(s2i)) {
    # Rust (src/rust/src/units.rs): the same per-unit algebra
    p <- length(g); Wm <- matrix(0, J, q * p)
    for (k in seq_len(q)) { cols <- which(st$l1 == rand[k]); Wm[, k + (cols - 1) * q] <- b$W2[[rand[k]]] }
    uu <- .units0(idx)
    rr <- .Call("wrap__rs_resid2", as.numeric(e), as.numeric(b$Z2), as.numeric(b$X), as.integer(q), as.integer(p), uu$ord, uu$ptr,
                as.numeric(Tm), as.numeric(s2), as.numeric(Vg), as.numeric(Wm), weighted || nofix, .cores(), PACKAGE = "hlmsteps")
    EB[] <- rr$EB; MD <- rr$MD; pvm <- matrix(rr$PV, J); pvcm <- matrix(rr$PVC, J)
    PV <- lapply(seq_len(J), function(j) matrix(pvm[j, ], q, q)); PVC <- lapply(seq_len(J), function(j) matrix(pvcm[j, ], q, q))
  } else for (j in seq_len(J)) {
    i <- idx[[j]]; Z <- b$Z2[i, , drop = FALSE]; X <- b$X[i, , drop = FALSE]
    V <- Z %*% Tm %*% t(Z) + (if (is.null(s2i)) diag(s2, length(i)) else diag(s2i[i], length(i)))
    Vi <- solve(V)
    TZV <- Tm %*% t(Z) %*% Vi
    EB[j, ] <- TZV %*% e[i]
    A <- Tm - TZV %*% Z %*% Tm
    B <- TZV %*% X
    W <- matrix(0, q, length(g))
    for (k in seq_len(q)) { cols <- which(st$l1 == rand[k]); W[k, cols] <- b$W2[[rand[k]]][j, ] }
    C <- W - B
    # weighted runs (HLM2, checked Nov 14): the file holds the residuals of the
    # transformed model (data times sqrt(w1), Z also over sqrt(w2): u* = sqrt(w2) u,
    # with covariance T) and their posterior variances without the term for the
    # fixed effects
    PV[[j]] <- if (weighted || nofix) A else A + B %*% Vg %*% t(B)
    PVC[[j]] <- A + C %*% Vg %*% t(C)
    MD[j] <- drop(t(EB[j, ]) %*% .pinv(Tm - PV[[j]]) %*% EB[j, ])
  }
  nm <- ifelse(rand == "INTRCPT", "INTRCPT1", rand)
  out <- data.frame(L2ID = b$u2[[spec$data$id2]], NJ = lengths(idx))
  # MDIST is missing where n_j <= q (SSI's note "Missing values of MDIST and CHIPCT"; checked
  # Nov 29 on radon: the 11 counties with 1 or 2 houses, two random effects), and those units
  # take the lowest ranks for CHIPCT (missing too), whose quantiles still use all J units, as
  # in FIRC runs. (Units whose slope's predictor doesn't vary keep their MDIST, as in HLM2.)
  if (q) MD[lengths(idx) <= q] <- NA_real_
  r <- rank(ifelse(is.na(MD), -Inf, MD), ties.method = "first")
  out$CHIPCT <- ifelse(is.na(MD), NA_real_, .chipct((r - 0.5) / J, q))
  out$MDIST <- MD
  # HLM's three dispersion columns. HLM 8.2 (compat) doesn't center y and r at the
  # unit mean; the manual's example output (an earlier build) does.
  ss <- function(v, i) if (compat) sum(v[i]^2) else sum((v[i] - mean(v[i]))^2)
  int_cols <- st$l1 == "INTRCPT"
  r_noint <- b$y - drop(b$X[, !int_cols, drop = FALSE] %*% g[!int_cols])
  nj <- lengths(idx)
  out$LNTOTVAR <- 0.5 * log((vapply(idx, function(i) ss(b$y, i), 1) + 1) / (nj - 1))
  out$OLSRSVAR <- ifelse(u$suff & nj > q, 0.5 * log((u$ssr + 1) / pmax(nj - q, 1)), NA_real_)
  out$MDRSVAR <- 0.5 * log((vapply(idx, function(i) ss(r_noint, i), 1) + 1) / (nj - 1))
  for (k in seq_len(q)) out[[paste0("EB", nm[k])]] <- EB[, k]
  for (k in seq_len(q)) out[[paste0("OL", nm[k])]] <- u$beta[, k] - u$fitted[, k]
  # FV and EC for every level-1 coefficient, random or not, in the level-1 order (as
  # HLM2 writes them; checked Nov 28): for a non-random coefficient, its level-2
  # equation's fitted value, and EC = FV
  coefs <- unique(st$l1)
  fvall <- lapply(coefs, function(p) {
    k <- match(p, rand)
    if (!is.na(k)) u$fitted[, k] else drop(as.matrix(b$W2[[p]]) %*% g[st$l1 == p])
  })
  nma <- ifelse(coefs == "INTRCPT", "INTRCPT1", coefs)
  for (k in seq_along(coefs)) out[[paste0("FV", nma[k])]] <- fvall[[k]]
  for (k in seq_along(coefs)) out[[paste0("EC", nma[k])]] <- fvall[[k]] + (if (coefs[k] %in% rand) EB[, match(coefs[k], rand)] else 0)
  pix <- .pv_index(spec, rand); o <- order(pix)
  for (a in seq_len(q)) for (bb in seq_len(a)) out[[paste0("PV", pix[o[a]], pix[o[bb]])]] <- vapply(PV, function(m) m[o[a], o[bb]], 1)
  if (!weighted && !ml) for (a in seq_len(q)) for (bb in seq_len(a)) out[[paste0("PVC", pix[o[a]], pix[o[bb]])]] <- vapply(PVC, function(m) m[o[a], o[bb]], 1)
  if (weighted) {
    # HLM2 leaves these out (missing) for weighted runs
    for (v in c("CHIPCT", "MDIST", "LNTOTVAR", "OLSRSVAR", "MDRSVAR", paste0("OL", nm))) out[[v]] <- NA_real_
  }
  for (v in .model_vars(spec, 2)) out[[toupper(v)]] <- .var_written(spec, b, v, 2)
  out
}

# HLM2 numbers the PV columns by the level-1 coefficients' places in the command file,
# which lists them in the data's order (INTRCPT1 first, 0 even when the model has no
# intercept), and writes them in that order: with FEMALE fixed before SES random, SES's
# variance is PV22; with FEMALE and SES random and no intercept, PV11, PV21, PV22
# (checked Dec 3 on HLM2's HSB files)
.pv_index <- function(spec, rand) {
  v <- toupper(spec$l1$var); v <- v[order(match(tolower(v), tolower(spec$data$l1vars)))]
  match(rand, c("INTRCPT", v)) - 1
}

# FIRC (two-level linear): the unit intercepts have a flat prior, the other random
# coefficients covariance T. Posterior means and covariances (H^-1, no term for the
# fixed effects), as in HLM2's files (checked Nov 14 with HLM's estimates plugged in:
# agreement to the printed digits). HLM2 also writes MDIST and CHIPCT here; how it
# computes them for FIRC runs is not known, so they are missing.
.residuals_firc <- function(fit, compat, y = NULL, wcase = NULL) {
  spec <- fit$spec; b <- .build(spec); st <- b$st
  # a PQL working model (.residuals_pql): working variate y, precision weights wcase
  if (!is.null(y)) b$y <- y
  wc <- if (is.null(wcase)) rep(1, length(b$y)) else wcase
  rand <- colnames(b$Z2); q <- length(rand); oth <- rand != "INTRCPT"
  g <- fit$gamma; s2 <- fit$sigma2; Tm <- fit$tau2
  idx <- split(seq_along(b$y), b$g2); J <- length(idx); nj <- lengths(idx)
  e <- b$y - drop(b$X %*% g)
  # posterior covariance (W'AW/s2 + diag(0, T^-1))^-1 computed as L (L'W'AW L/s2 +
  # diag(0, I))^-1 L', with T = L L' on the random slopes: stable when T is near 0
  # HLM's FIRC iterations (firc(compat = TRUE), PQL): the slopes' prior is their
  # covariance given the unit intercept, and MDIST uses their full matrix
  ft <- fit$firc_T
  if (!is.null(ft)) { Tm <- .schur(ft$T, ft$iE); ord <- c(ft$iE, setdiff(seq_len(ncol(ft$T)), ft$iE)) }
  Lt <- diag(q); if (any(oth)) { ev <- eigen((Tm + t(Tm)) / 2, symmetric = TRUE)
    Lt[oth, oth] <- ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), sum(oth)) %*% t(ev$vectors) }
  I0 <- diag(as.numeric(oth), q)
  EB <- matrix(NA, J, q); PV <- vector("list", J); OL <- matrix(NA, J, q); ssr <- rep(NA_real_, J)
  nonr <- !(st$l1 %in% rand)
  ystar <- b$y - if (any(nonr)) drop(b$X[, nonr, drop = FALSE] %*% g[nonr]) else 0
  for (j in seq_len(J)) {
    i <- idx[[j]]; W <- b$Z2[i, , drop = FALSE]
    WL <- W %*% Lt; Hi <- Lt %*% solve(crossprod(WL, WL * wc[i]) / s2 + I0, t(Lt))
    EB[j, ] <- Hi %*% crossprod(W, wc[i] * e[i]) / s2; PV[[j]] <- Hi
    if (length(i) >= q && qr(W)$rank == q) {
      bj <- drop(solve(crossprod(W, W * wc[i]), crossprod(W, wc[i] * ystar[i]))); OL[j, ] <- bj; ssr[j] <- sum((ystar[i] - W %*% bj)^2) }
  }
  fv <- sapply(rand, function(p) if (p == "INTRCPT") rep(0, J) else drop(b$W2[[p]] %*% g[st$l1 == p]))
  if (is.null(dim(fv))) fv <- matrix(fv, nrow = J)
  nm <- ifelse(rand == "INTRCPT", "INTRCPT1", rand)
  # MDIST (HLM2, checked Nov 15 to its printed digits): EB' (Tp - PV)^+ EB, with Tp the
  # tau matrix whose intercept row and column are the mean posterior second moments
  # mean_j(alpha_j^2 + PV00), mean_j(alpha_j u_j + PV0k) -- the same rule as HLM's
  # population-average model for FIRC runs; CHIPCT then uses q = all random coefficients
  M <- Reduce(`+`, lapply(seq_len(J), function(j) tcrossprod(EB[j, ]) + PV[[j]])) / J
  Tp <- M; if (any(oth)) Tp[oth, oth] <- Tm
  if (!is.null(ft)) Tp <- ft$T[ord, ord, drop = FALSE]
  # HLM2 (Nov 28, HSB Bernoulli with 37 single-sex schools): MDIST is missing when
  # Tp - PV isn't positive definite, and those units take the lowest ranks for CHIPCT
  # (missing too), whose quantiles still use all J units
  # (positive definite up to rounding: a slope variance estimated at 0 makes Tp - PV singular,
  # and the eigenvalue left by rounding, of either sign, says nothing; Dec 4)
  MD <- vapply(seq_len(J), function(j) {
    A <- (Tp - PV[[j]] + t(Tp - PV[[j]])) / 2; ev <- eigen(A, symmetric = TRUE, only.values = TRUE)$values
    if (min(ev) <= 1e-10 * max(abs(ev))) return(NA_real_)
    ch <- tryCatch(chol(A), error = function(e) NULL)
    if (is.null(ch)) NA_real_ else sum(backsolve(ch, EB[j, ], transpose = TRUE)^2) }, 1)
  rk <- rank(ifelse(is.na(MD), -Inf, MD), ties.method = "first")
  out <- data.frame(L2ID = b$u2[[spec$data$id2]], NJ = nj, CHIPCT = ifelse(is.na(MD), NA_real_, .chipct((rk - 0.5) / J, q)), MDIST = MD)
  ss <- function(v, i) if (compat) sum(v[i]^2) else sum((v[i] - mean(v[i]))^2)
  int_cols <- st$l1 == "INTRCPT"
  r_noint <- b$y - drop(b$X[, !int_cols, drop = FALSE] %*% g[!int_cols])
  out$LNTOTVAR <- 0.5 * log((vapply(idx, function(i) ss(b$y, i), 1) + 1) / (nj - 1))
  out$OLSRSVAR <- ifelse(!is.na(ssr) & nj > q, 0.5 * log((ssr + 1) / pmax(nj - q, 1)), NA_real_)
  out$MDRSVAR <- 0.5 * log((vapply(idx, function(i) ss(r_noint, i), 1) + 1) / (nj - 1))
  for (k in seq_len(q)) out[[paste0("EB", nm[k])]] <- EB[, k]
  for (k in seq_len(q)) out[[paste0("OL", nm[k])]] <- OL[, k] - fv[, k]
  if (!is.null(fit$weights)) {
    # weighted (HLM2, checked Dec 3): as in its other weighted files, CHIPCT, MDIST, the
    # dispersion columns and the OL columns are missing, and FV and EC are given for every
    # level-1 coefficient but the unit intercept, random or not (EC = FV when not random)
    for (v in c("CHIPCT", "MDIST", "LNTOTVAR", "OLSRSVAR", "MDRSVAR", paste0("OL", nm))) out[[v]] <- NA_real_
    coefs <- setdiff(unique(st$l1), "INTRCPT")
    fva <- lapply(coefs, function(p) drop(as.matrix(b$W2[[p]]) %*% g[st$l1 == p]))
    for (k in seq_along(coefs)) out[[paste0("FV", coefs[k])]] <- fva[[k]]
    for (k in seq_along(coefs)) out[[paste0("EC", coefs[k])]] <- fva[[k]] + (if (coefs[k] %in% rand) EB[, match(coefs[k], rand)] else 0)
  } else {
    for (k in which(oth)) out[[paste0("FV", nm[k])]] <- fv[, k]
    for (k in which(oth)) out[[paste0("EC", nm[k])]] <- fv[, k] + EB[, k]
  }
  pix <- .pv_index(spec, rand); o <- order(pix)
  for (a in seq_len(q)) for (bb in seq_len(a)) out[[paste0("PV", pix[o[a]], pix[o[bb]])]] <- vapply(PV, function(m) m[o[a], o[bb]], 1)
  for (v in .model_vars(spec, 2)) out[[toupper(v)]] <- .var_written(spec, b, v, 2)
  attr(out, "firc") <- list(build = b, EB = EB, OL = OL)
  out
}

#' Level-1 residuals (HLM's level-1 residual file)
#'
#' One row per level-1 unit: L2ID; L1RESID = outcome minus FITVAL; FITVAL =
#' fitted value using the empirical Bayes estimates of the unit's coefficients;
#' OLS_FITVAL = fitted value using the unit's own OLS coefficients (units with
#' sufficient data); SIGMA = the estimated level-1 standard deviation; then the
#' (centered) level-1 predictors, the outcome and the level-2 predictors (centered and
#' ordered as in the level-2 file).
#' For FIRC runs the unit intercepts are their posterior means under a flat prior
#' (and their own OLS estimates). For weighted runs FITVAL uses u = u*/sqrt(w2);
#' HLM 8.2 (`compat = TRUE`) applies the transformed-scale u* to the unweighted
#' predictors instead, and for OLS_FITVAL sqrt(w2) times the w1-weighted regression
#' of y minus the other coefficients' fixed part over sqrt(w2).
#' Three-level models: HLM3's level-1 file (L3ID, L2ID, L1RESID, FITVAL, SIGMA, the
#' level-1 predictors, the outcome, then the model's level-2 and level-3 variables;
#' no OLS_FITVAL), with FITVAL from the EB estimates of [residuals3()] (in weighted
#' runs, those of the transformed model on the unweighted predictors, as HLM3 does).
#' Bernoulli, binomial and Poisson models (PQL): L1RESID is the working residual.
#' @param fit fitted two- or three-level model.
#' @param compat reproduce HLM 8.2's fitted values for weighted runs (two levels).
#'   Given explicitly as `TRUE`, it also reproduces HLM2's FITVAL in FIRC runs with a
#'   Bernoulli, binomial or Poisson outcome for units without sufficient data (the
#'   unit intercept's EB estimate in place of the slope's; a run's own compat setting
#'   doesn't do this).
#' @export
residuals_level1 <- function(fit, compat = isTRUE(fit$spec$settings$compat)) {
  if (!is.null(fit$spec$settings$vknown)) stop("level-1 residual files for models with known level-1 variances aren't available as yet")
  if (fit$spec$levels == 3) return(.residuals3_level1(fit))
  if (fit$spec$levels == 2 && !identical(.or(fit$spec$settings$family, "normal"), "normal")) return(.residuals_pql(fit, 1, compat = !missing(compat) && isTRUE(compat)))
  if (fit$spec$levels != 2 || !identical(fit$spec$settings$family, "normal")) stop("implemented for two-level linear models")
  b <- fit$build; spec <- fit$spec; st <- b$st
  r2 <- residuals(fit)
  if (isTRUE(b$firc)) {
    # FIRC: the unit intercepts' posterior means (flat prior) and own OLS estimates
    fa <- attr(r2, "firc"); b <- fa$build; st <- b$st; rand <- colnames(b$Z2)
    EB <- fa$EB; OL <- fa$OL
    if (!is.null(fit$weights)) {
      # weighted: back to the data's own scale, u = u*/sqrt(w2) (the unit intercepts too);
      # HLM 8.2 (compat = TRUE) applies u* and its own OLS rule (.ols_hlm_w) to the
      # unweighted predictors, as in its other weighted files (checked Dec 3)
      s1 <- sqrt(b$weights$w1); sw2 <- sqrt(b$weights$w2)
      b$X <- b$X / s1; b$y <- b$y / s1; b$Z2 <- b$Z2 / s1 * sw2[b$g2]
      if (!compat) { EB <- EB / sw2; OL <- OL / sw2 }
      else OL <- .ols_hlm_w(b, b$weights$w1, sw2, fit$gamma, !(st$l1 %in% rand), !is.na(OL[, 1]))
    }
    fv <- drop(b$X %*% fit$gamma) + rowSums(b$Z2 * EB[b$g2, , drop = FALSE])
    nonr <- !(st$l1 %in% rand)
    olsfv <- (if (any(nonr)) drop(b$X[, nonr, drop = FALSE] %*% fit$gamma[nonr]) else 0) + rowSums(b$Z2 * OL[b$g2, , drop = FALSE])
    out <- data.frame(L2ID = b$d[[spec$data$id2]], L1RESID = b$y - fv, FITVAL = fv, OLS_FITVAL = olsfv, SIGMA = sqrt(fit$sigma2))
    for (i in seq_len(nrow(spec$l1))) out[[toupper(spec$l1$var[i])]] <- b$x1[[toupper(spec$l1$var[i])]]
    out[[toupper(spec$outcome)]] <- b$y
    for (v in .model_vars(spec, 2)) out[[toupper(v)]] <- .var_written(spec, b, v, 2)[b$g2]
    return(out)
  }
  rand <- colnames(b$Z2); nm <- ifelse(rand == "INTRCPT", "INTRCPT1", rand)
  EB <- as.matrix(r2[, paste0("EB", nm), drop = FALSE])
  if (!is.null(fit$weights)) {
    # weighted runs: back to the data's own scale, u = u* / sqrt(w2). HLM 8.2
    # (compat = TRUE) applies the transformed-scale coefficients u* (checked Nov 14)
    # and its own OLS rule (.ols_hlm_w, Dec 3) to the unweighted predictors instead.
    s1 <- sqrt(b$weights$w1); sw2 <- sqrt(b$weights$w2)
    b$X <- b$X / s1; b$y <- b$y / s1; b$Z2 <- b$Z2 / s1 * sw2[b$g2]
    if (!compat) EB <- EB / sw2
  }
  fixed <- drop(b$X %*% fit$gamma)
  fv <- fixed + rowSums(b$Z2 * EB[b$g2, , drop = FALSE])
  u <- fit$unit_ols
  nonr <- !(st$l1 %in% rand)
  fixed_nonr <- if (any(nonr)) drop(b$X[, nonr, drop = FALSE] %*% fit$gamma[nonr]) else 0
  beta <- if (!is.null(fit$weights) && compat) .ols_hlm_w(b, b$weights$w1, sw2, fit$gamma, nonr, u$suff) else u$beta
  olsfv <- fixed_nonr + rowSums(b$Z2 * beta[b$g2, , drop = FALSE])
  out <- data.frame(L2ID = b$d[[spec$data$id2]], L1RESID = b$y - fv, FITVAL = fv, OLS_FITVAL = olsfv, SIGMA = sqrt(fit$sigma2))
  for (i in seq_len(nrow(spec$l1))) out[[toupper(spec$l1$var[i])]] <- b$x1[[toupper(spec$l1$var[i])]]
  out[[toupper(spec$outcome)]] <- b$y
  for (v in .model_vars(spec, 2)) out[[toupper(v)]] <- .var_written(spec, b, v, 2)[b$g2]
  out
}

# HLM 8.2's unit OLS coefficients in weighted level-1 files (checked Dec 3 on HSB to its
# printed digits, FIRC and not): sqrt(w2j) times the w1-weighted regression on the random
# coefficients' predictors of y minus the fixed part of the other coefficients over
# sqrt(w2j), i.e. the transformed model's regression with those columns scaled like Z.
# b holds the data's own scale; ok marks the units with OLS estimates.
.ols_hlm_w <- function(b, w1, sw2, gamma, nonr, ok) {
  q <- ncol(b$Z2); out <- matrix(NA_real_, length(ok), q)
  fn <- if (any(nonr)) drop(b$X[, nonr, drop = FALSE] %*% gamma[nonr]) else rep(0, length(b$y))
  idx <- split(seq_along(b$y), b$g2)
  for (j in which(ok)) {
    i <- idx[[j]]; Z <- b$Z2[i, , drop = FALSE]
    out[j, ] <- sw2[j] * drop(solve(crossprod(Z, Z * w1[i]), crossprod(Z, w1[i] * (b$y[i] - fn[i] / sw2[j]))))
  }
  out
}

# Moore-Penrose inverse (used when tau is singular, e.g. on the boundary)
.pinv <- function(A, tol = 1e-10) {
  e <- eigen((A + t(A)) / 2, symmetric = TRUE)
  keep <- e$values > tol * max(abs(e$values))
  e$vectors[, keep, drop = FALSE] %*% (t(e$vectors[, keep, drop = FALSE]) / e$values[keep])
}

#' Residual files for three-level models (HLM3's level-2 and level-3 residual files)
#'
#' @param fit fitted three-level model: linear, or Bernoulli, binomial or Poisson
#'   fitted by PQL (the files then come from the final PQL working model, as HLM3's do).
#' Posterior variances here are T - T Z'V^-1 Z T, without the term for the
#' uncertainty in the fixed effects, as in HLM3's files (HLM2's include it).
#' As in HLM3's files, FV and EC are given for every coefficient, random or not,
#' and the model's level-2 and level-3 variables are added (level-3 variables in
#' both files), in the data's order and centered as in the model, as HLM3 writes them.
#' @return a list with `level2` (one row per level-2 unit: EB residuals of the
#'   random level-1 coefficients, OLS minus fitted, fitted values (the level-3
#'   unit's EB coefficients), EB coefficients, posterior variances) and `level3`
#'   (one row per level-3 unit: EB residuals, GLS estimate minus fitted, fitted
#'   values, EB coefficients, posterior variances).
#' @export
residuals3 <- function(fit) {
  weighted <- !is.null(fit$weights)
  if (fit$spec$levels != 3) stop("for three-level models")
  if (!identical(.or(fit$spec$settings$family, "normal"), "normal")) return(.residuals_pql(fit, 3))
  b <- fit$build; spec <- fit$spec; st <- b$st
  T2 <- fit$tau2; T3 <- fit$tau3; s2 <- fit$sigma2; g <- fit$gamma; Vg <- fit$vcov
  e <- b$y - drop(b$X %*% g)
  tops <- split(seq_along(b$y), b$g3); K <- length(tops)
  q2 <- ncol(b$Z2); q3 <- ncol(b$Z3)
  kids <- split(seq_along(b$y), b$g2); J <- length(kids)
  firc3 <- isTRUE(b$firc3)
  if (firc3) {
    # FIRC (fixed level-3 intercepts): the school intercept enters as a level-3 effect
    # with a flat prior (HLM3's files, checked Nov 28 on EG: EB00 = its posterior mean,
    # FV00 = 0, the joint posterior covariance in PV3). With HLM's FIRC iterations
    # (firc(compat = TRUE)) the slopes' prior is their covariance given the intercept.
    # (a weighted run's intercept column is scaled as Z3 is, sqrt(w1)/sqrt(w3); it was 1 until
    # Dec 3, 2026)
    z3i <- if (weighted && is.null(fit$z3_intercept)) sqrt(b$weights$w1) / sqrt(b$weights$w3[b$g3]) else .or(fit$z3_intercept, 1)
    b$Z3 <- cbind(`INTRCPT/INTRCPT` = z3i, b$Z3); q3 <- ncol(b$Z3)
    T3s <- if (!is.null(fit$firc_hlm$T)) .schur(fit$firc_hlm$T, .or(fit$firc_hlm$iE, 1)) else T3
  }
  EB2 <- matrix(NA, J, q2); PV2 <- vector("list", J)
  EB3 <- matrix(NA, K, q3); PV3 <- vector("list", K)
  if (firc3) {
    sq <- function(M) { ev <- eigen((M + t(M)) / 2, symmetric = TRUE); ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), nrow(M)) %*% t(ev$vectors) }
    L2s <- if (q2) sq(T2) else matrix(0, 0, 0); L3s <- sq(as.matrix(T3s))
    for (k in seq_len(K)) {
      i <- tops[[k]]; ch <- unique(b$g2[i]); nc <- length(ch); m <- q3 + nc * q2
      W <- matrix(0, length(i), m); W[, seq_len(q3)] <- b$Z3[i, , drop = FALSE]
      L <- matrix(0, m, m); L[1, 1] <- 1; L[1 + seq_len(q3 - 1), 1 + seq_len(q3 - 1)] <- L3s
      for (a in seq_len(nc)) { r <- which(b$g2[i] == ch[a]); cc <- q3 + (a - 1) * q2 + seq_len(q2)
        W[r, cc] <- b$Z2[i[r], , drop = FALSE]; L[cc, cc] <- L2s }
      I0 <- diag(c(0, rep(1, m - 1)), m)
      WL <- W %*% L; Hi <- L %*% solve(crossprod(WL) / s2 + I0, t(L))
      mu <- drop(Hi %*% crossprod(W, e[i])) / s2
      EB3[k, ] <- mu[seq_len(q3)]; PV3[[k]] <- Hi[seq_len(q3), seq_len(q3), drop = FALSE]
      for (a in seq_len(nc)) { cc <- q3 + (a - 1) * q2 + seq_len(q2); EB2[ch[a], ] <- mu[cc]; PV2[[ch[a]]] <- Hi[cc, cc, drop = FALSE] }
    }
  } else if (q2 && .use_rust()) {
    # Rust (src/rust/src/units.rs): the same per-unit algebra
    uu <- .units0(tops)
    rr <- .Call("wrap__rs_resid3", as.numeric(e), as.numeric(b$Z2), as.numeric(b$Z3), as.integer(q2), as.integer(q3), as.integer(b$g2 - 1L), as.integer(J),
                uu$ord, uu$ptr, as.numeric(T2), as.numeric(if (q3) T3 else numeric(0)), as.numeric(s2), .cores(), PACKAGE = "hlmsteps")
    EB2[] <- rr$EB2; m2 <- matrix(rr$PV2, J); PV2 <- lapply(seq_len(J), function(j) matrix(m2[j, ], q2, q2))
    if (q3) { EB3[] <- rr$EB3; m3 <- matrix(rr$PV3, K); PV3 <- lapply(seq_len(K), function(k) matrix(m3[k, ], q3, q3)) }
  } else for (k in seq_len(K)) {
    i <- tops[[k]]; n <- length(i); kid <- b$g2[i]; same <- outer(kid, kid, "==")
    Z2 <- b$Z2[i, , drop = FALSE]; Z3 <- b$Z3[i, , drop = FALSE]; X <- b$X[i, , drop = FALSE]
    V <- diag(s2, n) + (Z2 %*% T2 %*% t(Z2)) * same + Z3 %*% T3 %*% t(Z3)
    Vi <- solve(V); Ve <- Vi %*% e[i]
    if (q3) {
      EB3[k, ] <- T3 %*% t(Z3) %*% Ve
      B <- T3 %*% t(Z3) %*% Vi %*% X
      PV3[[k]] <- T3 - T3 %*% t(Z3) %*% Vi %*% Z3 %*% T3   # HLM3 leaves out the fixed-effect uncertainty term
    }
    for (j in unique(kid)) {
      r <- which(kid == j); Zj <- Z2[r, , drop = FALSE]
      EB2[j, ] <- T2 %*% t(Zj) %*% Ve[r]
      Cj <- matrix(0, q2, n); Cj[, r] <- T2 %*% t(Zj)    # r_j = T2 Zj' V^-1 e
      A <- Cj %*% Vi
      B <- A %*% X
      PV2[[j]] <- T2 - A %*% t(Cj)
    }
  }
  u3 <- fit$unit_ols
  lab2 <- colnames(b$Z2); lab3 <- colnames(b$Z3)
  # level-3 fitted values and EB coefficients for every level-2 coefficient
  fv3 <- sapply(unique(paste0(st$l1, "/", st$l2)), function(nm) {
    parts <- strsplit(nm, "/")[[1]]; eq3 <- spec$l3[[nm]]
    cols <- which(st$l1 == parts[1] & st$l2 == parts[2])
    W <- matrix(1, K, 1 + length(eq3$preds))
    for (s in seq_along(eq3$preds)) { w <- b$u3[[eq3$preds[s]]]; W[, s + 1] <- if (eq3$center[[eq3$preds[s]]] == "grand") w - mean(w) else w }
    W <- W[, c(.has_int(eq3), rep(TRUE, length(eq3$preds))), drop = FALSE]
    if (!ncol(W)) return(rep(0, K))
    drop(W %*% g[cols])
  })
  if (is.null(dim(fv3))) fv3 <- matrix(fv3, nrow = K, dimnames = list(NULL, unique(paste0(st$l1, "/", st$l2))))
  if (firc3) fv3 <- cbind(`INTRCPT/INTRCPT` = 0, fv3)
  ec3 <- fv3; for (a in seq_along(lab3)) ec3[, lab3[a]] <- fv3[, lab3[a]] + EB3[, a]
  idx <- function(nm) { z <- strsplit(nm, "/")[[1]]; P <- c("INTRCPT", toupper(spec$l1$var)); p <- match(z[1], P) - 1
    eq <- spec$l2[[z[1]]]; q <- if (z[2] == "INTRCPT") 0 else match(z[2], toupper(eq$preds)); paste0(p, q) }
  L3 <- data.frame(L3ID = b$u3[[spec$data$id3]], NK = as.vector(table(factor(b$g2[!duplicated(b$g2)] |> (\(x) b$g3[!duplicated(b$g2)])(), levels = seq_len(K)))))
  for (a in seq_along(lab3)) L3[[paste0("EB", idx(lab3[a]))]] <- EB3[, a]
  # weighted runs (HLM3, checked Nov 15): every column is on the transformed scale
  # (data x sqrt(w1), Z2 / sqrt(w2), Z3 / sqrt(w3)), and OL is sqrt(w3) (GLS - FV)
  sw3 <- if (weighted) sqrt(b$weights$w3) else rep(1, K)
  for (a in seq_along(lab3)) L3[[paste0("OL", idx(lab3[a]))]] <- if (!is.null(u3)) sw3 * (u3$bk[, lab3[a]] - fv3[, lab3[a]]) else NA
  # FV and EC for every level-2 coefficient of a random level-1 coefficient, random
  # at level 3 or not (HLM3, checked Nov 28, 2026 on EG)
  all3 <- colnames(fv3)
  for (a in all3) L3[[paste0("FV", idx(a))]] <- fv3[, a]
  for (a in all3) L3[[paste0("EC", idx(a))]] <- ec3[, a]
  for (a in seq_along(lab3)) for (c in seq_len(a)) L3[[paste0("PV3", idx(lab3[a]), idx(lab3[c]))]] <- vapply(PV3, function(m) m[a, c], 1)
  # level 2: fitted value of each random level-1 coefficient = its level-3 unit's EB coefficients
  sch <- b$g3[!duplicated(b$g2)]
  # fitted values of every level-1 coefficient (HLM3 writes FV and EC for the
  # non-random ones too, checked Nov 28, 2026)
  labA <- unique(c(lab2[lab2 == "INTRCPT"], st$l1, lab2))   # (FIRC: no gamma for the intercept)
  fvA <- sapply(labA, function(p) {
    eq <- spec$l2[[p]]; nmq <- .slash(p, names(.eq_terms(eq)))
    Xq <- matrix(1, length(sch), 1 + length(eq$preds))
    for (s in seq_along(eq$preds)) Xq[, s + 1] <- b$u2[[eq$preds[s]]]
    for (s in seq_along(eq$preds)) if (eq$center[[eq$preds[s]]] != "none") {
      v <- b$u2[[eq$preds[s]]]; Xq[, s + 1] <- v - if (eq$center[[eq$preds[s]]] == "grand") mean(v) else stats::ave(v, sch, FUN = mean) }
    Xq <- Xq[, c(.has_int(eq), rep(TRUE, length(eq$preds))), drop = FALSE]
    if (!ncol(Xq)) return(rep(0, length(sch)))
    rowSums(Xq * ec3[sch, nmq, drop = FALSE])
  })
  if (is.null(dim(fvA))) fvA <- matrix(fvA, ncol = length(labA), dimnames = list(NULL, labA))
  fv2 <- fvA[, lab2, drop = FALSE]
  nm2 <- ifelse(lab2 == "INTRCPT", "INTRCPT1", lab2); nmA <- ifelse(labA == "INTRCPT", "INTRCPT1", labA)
  L2 <- data.frame(L3ID = b$u2[[spec$data$id3]], L2ID = b$u2[[spec$data$id2]], NJK = lengths(kids))
  ols2 <- .ols_pi(fit)
  # a level-1 coefficient random at level 3 but not at level 2 enters the child's OLS at
  # its school's EB coefficient (EC), not at gamma alone (HLM3, found Nov 29, 2026 on EG,
  # Poisson FIRC: OLINTRCP exact to 2e-8; it had been up to 0.24 off; see validation/)
  adj <- which(!(sub("/.*", "", lab3) %in% lab2))
  if (length(adj) && !weighted) {
    fa <- fit; fa$build$y <- b$y - rowSums(b$Z3[, adj, drop = FALSE] * EB3[b$g3, adj, drop = FALSE])
    ols2 <- .ols_pi(fa)
  }
  ol2 <- ols2 - fv2
  if (weighted) {
    # HLM3: OL = sqrt(w2) (the child's own OLS on the data, weighted by w1, minus the
    # fitted value on the data's scale, i.e. with the school's EB residual / sqrt(w3))
    sp <- spec; sp$settings$weights <- NULL; br <- .build(sp); fr <- fit; fr$build <- br
    sw1 <- sqrt(b$weights$w1)
    # PQL working model (.residuals_pql): the working variate, with precision weights v(mu)
    if (!is.null(fit$pql_work)) { br$y <- fit$pql_work$z; sw1 <- sw1 * sqrt(fit$pql_work$w) }
    # (and as unweighted, a coefficient random at level 3 only enters at its school's EB
    # coefficient, the EB residual on the data's scale, EB / sqrt(w3); Dec 19, 2026, EG)
    if (length(adj)) br$y <- br$y - rowSums(br$Z3[, adj, drop = FALSE] * (EB3[, adj, drop = FALSE] / sw3)[b$g3, , drop = FALSE])
    fr$build$y <- br$y * sw1; fr$build$X <- br$X * sw1; fr$build$Z2 <- br$Z2 * sw1
    olsd <- .ols_pi(fr)
    ec3d <- fv3; for (a in seq_along(lab3)) ec3d[, lab3[a]] <- fv3[, lab3[a]] + EB3[, a] / sw3
    fvd <- sapply(lab2, function(p) {
      eq <- spec$l2[[p]]; nmq <- .slash(p, names(.eq_terms(eq)))
      Xq <- matrix(1, length(sch), 1 + length(eq$preds))
      for (s in seq_along(eq$preds)) Xq[, s + 1] <- b$u2[[eq$preds[s]]]
      for (s in seq_along(eq$preds)) if (eq$center[[eq$preds[s]]] != "none") {
        v <- b$u2[[eq$preds[s]]]; Xq[, s + 1] <- v - if (eq$center[[eq$preds[s]]] == "grand") mean(v) else stats::ave(v, sch, FUN = mean) }
      Xq <- Xq[, c(.has_int(eq), rep(TRUE, length(eq$preds))), drop = FALSE]
      if (!ncol(Xq)) return(rep(0, length(sch)))
      rowSums(Xq * ec3d[sch, nmq, drop = FALSE])
    })
    if (is.null(dim(fvd))) fvd <- matrix(fvd, ncol = q2, dimnames = list(NULL, lab2))
    ol2 <- sqrt(b$weights$w2) * (olsd - fvd)
  }
  for (a in seq_len(q2)) L2[[paste0("EB", nm2[a])]] <- EB2[, a]
  for (a in seq_len(q2)) L2[[paste0("OL", nm2[a])]] <- ol2[, a]
  for (a in seq_along(labA)) L2[[paste0("FV", nmA[a])]] <- fvA[, a]
  for (a in seq_along(labA)) L2[[paste0("EC", nmA[a])]] <- fvA[, a] + (if (labA[a] %in% lab2) EB2[, match(labA[a], lab2)] else 0)
  for (a in seq_len(q2)) for (c in seq_len(a)) L2[[paste0("PV2", a - 1, c - 1)]] <- vapply(PV2, function(m) m[a, c], 1)
  # the model's level-2 and level-3 variables, in the data's order (HLM3: level-2
  # file both, level-3 file the level-3 ones)
  v2 <- .model_vars(spec, 2); v3 <- .model_vars(spec, 3)
  for (v in v2) L2[[toupper(v)]] <- .var_written(spec, b, v, 2)
  for (v in v3) L2[[toupper(v)]] <- .var_written(spec, b, v, 3)[sch]
  for (v in v3) L3[[toupper(v)]] <- .var_written(spec, b, v, 3)
  list(level2 = L2, level3 = L3)
}

# A level-2 or level-3 variable as HLM writes it in its residual files: centered as in the
# model, around its grand mean if it is grand-mean centered in any equation (HLM centers it
# in all of them), and a three-level model's level-2 variable around its level-3 unit's mean
# if so centered; one value per unit of that level. Until Dec 19, 2026 hlmsteps wrote the
# variables as they are; HLM2 and HLM3 8.2 write them centered (HSB and EG runs).
.var_written <- function(spec, b, v, level) {
  D <- spec$data; stored <- isTRUE(spec$settings$compat) && identical(D$missing, "keep")
  cen <- unlist(lapply(if (level == 2) spec$l2 else spec$l3, function(e) if (v %in% e$preds) e$center[[v]]))
  x <- if (level == 2) b$u2[[v]] else b$u3[[v]]
  if ("grand" %in% cen) {
    tab <- if (level == 2) D$l2 else D$l3
    return(x - if (stored) sum(tab[[v]], na.rm = TRUE) / nrow(tab) else mean(x))
  }
  if (level == 2 && "group" %in% cen && !is.null(D$id3)) return(x - stats::ave(x, match(b$u2[[D$id3]], unique(b$u2[[D$id3]]))))
  x
}

# variables of a level used anywhere in the model, in the data's order
.model_vars <- function(spec, level) {
  used <- if (level == 2) unlist(lapply(spec$l2, `[[`, "preds")) else unlist(lapply(spec$l3, `[[`, "preds"))
  all <- if (level == 2) spec$data$l2vars else spec$data$l3vars
  all[all %in% used]
}

.ols_pi <- function(fit) {
  b <- fit$build; st <- b$st; rand <- colnames(b$Z2)
  nonr <- !(st$l1 %in% rand)
  ystar <- b$y - if (any(nonr)) drop(b$X[, nonr, drop = FALSE] %*% fit$gamma[nonr]) else 0
  q <- ncol(b$Z2)
  matrix(vapply(split(seq_along(b$y), b$g2), function(i) {
    Z <- b$Z2[i, , drop = FALSE]
    if (length(i) < ncol(Z) || qr(Z)$rank < ncol(Z)) return(rep(NA_real_, ncol(Z)))
    drop(solve(crossprod(Z), crossprod(Z, ystar[i]))) }, numeric(q)), ncol = q, byrow = TRUE)
}

# Chi-square quantile as HLM computes CHIPCT: the starting value of AS 91
# (Best & Roberts 1975), with the AS 70 normal deviate, and no refinement.
.as70 <- function(p) {
  pp <- ifelse(p > 0.5, 1 - p, p); y <- sqrt(log(1 / (pp * pp)))
  x <- y + ((((y * -0.453642210148e-4 - 0.204231210245e-1) * y - 0.342242088547) * y - 1) * y - 0.322232431088) /
    ((((y * 0.38560700634e-2 + 0.10353775285) * y + 0.531103462366) * y + 0.588581570495) * y + 0.99348462606e-1)
  ifelse(p < 0.5, -x, ifelse(p == 0.5, 0, x))
}
.chipct <- function(p, v) {
  xx <- 0.5 * v; c <- xx - 1; g <- lgamma(xx)
  vapply(p, function(p) {
    if (p < 2e-6 || p > 0.999998) return(-1)
    if (v < -1.24 * log(p)) return((p * xx * exp(g + xx * 0.6931471805))^(1 / xx))
    x <- .as70(p); p1 <- 0.222222 / v; ch <- v * (x * sqrt(p1) + 1 - p1)^3
    if (ch > 2.2 * v + 6) ch <- -2 * (log(1 - p) - c * log(0.5 * ch) + g)
    ch
  }, 1)
}

# Residual files of two-level Bernoulli, binomial and Poisson models (PQL), as HLM2
# writes them (checked Nov 28 on HSB, Bernoulli and Poisson, against HLM2's own
# Stata files). They come from the final PQL working model: z = eta + (y - mu)/v(mu),
# with level-1 variances sigma^2/v(mu) (sigma^2 = 1 unless over-dispersed).
#   level 2: the linear model's columns on that working model (EB, OL, FV, EC, PV,
#     MDIST, CHIPCT, the level-2 variables), without LNTOTVAR, OLSRSVAR, MDRSVAR and
#     the PVC columns, which HLM2 leaves out here; PV = T - T Z'V^-1 Z T, without the
#     term for the fixed effects (and MDIST and CHIPCT from that PV);
#   level 1: L1RESID = (y - mu)/v(mu) (the working residual), FITVAL = eta (the
#     linear predictor with the EB estimates), OLS_FITVAL = the fixed part of the
#     non-random coefficients plus Z times the unit's OLS coefficients on the working
#     model, SIGMA = sigma, then the level-1 predictors, the outcome and the level-2
#     predictors.
.residuals_pql <- function(fit, level, compat = FALSE) {
  spec <- fit$spec; b <- fit$build
  fam_name <- .or(spec$settings$family, "normal")
  if (!fam_name %in% c("bernoulli", "binomial", "poisson"))
    stop("residual files are available for linear, Bernoulli, binomial and Poisson outcomes")
  firc <- isTRUE(b$firc); weighted <- !is.null(fit$weights)
  if (firc && weighted) stop("residual files for FIRC runs with sampling weights aren't available yet")
  if (!identical(fit$method, "PQL"))
    stop("residual files for non-normal outcomes come from the PQL working model (as HLM writes them): fit the model by PQL")
  fam <- .family(fam_name); off <- .offset(spec, b); nt <- .trials(spec, b)
  s2 <- if (is.numeric(fit$sigma2) && !is.na(fit$sigma2)) fit$sigma2 else 1
  eta <- drop(b$X %*% fit$gamma) + off + .or(fit$random_part, 0)
  # three-level FIRC: the schools' fixed intercepts aren't in gamma or the random part
  if (isTRUE(b$firc3) && !is.null(fit$firc_intercepts)) eta <- eta + fit$firc_intercepts[b$g3]
  mu <- fam$mu(eta, nt); w <- fam$v(mu, nt)
  z <- eta - off + (b$y - mu) / w
  if (level == 3) {
    # HLM3: the three-level files of the working model, which with level-1 variances
    # sigma^2/v(mu) is the linear model for the data times sqrt(v(mu))
    sw <- sqrt(w); f3 <- fit; s2w <- s3w <- 1
    if (weighted) {
      # weighted runs: the weighted linear files of the working model (HLM3's
      # transformed model: data times sqrt(w1), Z2 over sqrt(w2), Z3 over sqrt(w3))
      sw <- sw * sqrt(b$weights$w1); s2w <- sqrt(b$weights$w2[b$g2]); s3w <- sqrt(b$weights$w3[b$g3])
      f3$pql_work <- list(z = z, w = w)
    }
    if (isTRUE(b$firc3)) f3$z3_intercept <- sw   # the fixed school intercepts' column, scaled like the data
    f3$build$y <- z * sw; f3$build$X <- b$X * sw; f3$build$Z2 <- b$Z2 * sw / s2w; f3$build$Z3 <- b$Z3 * sw / s3w
    f3$sigma2 <- s2; f3$spec$settings$family <- "normal"
    return(residuals3(f3))
  }
  if (level == 2 && firc) {
    # HLM2 (checked Nov 28 on HSB): the linear FIRC file of the working model, with
    # precision weights v(mu), without the three dispersion columns
    f2 <- fit; f2$sigma2 <- s2; f2$spec$settings$family <- "normal"
    out <- .residuals_firc(f2, compat = TRUE, y = z, wcase = w)
    return(out[, setdiff(names(out), c("LNTOTVAR", "OLSRSVAR", "MDRSVAR")), drop = FALSE])
  }
  f2 <- fit; f2$build$y <- z; f2$hetero <- list(sigma2_i = s2 / w); f2$sigma2 <- s2
  f2$spec$settings$family <- "normal"; f2$pv_without_fixed <- TRUE
  if (weighted) {
    # HLM2 (checked Nov 28 on HSB): the weighted linear file of the working model, i.e.
    # of the transformed model (data times sqrt(w1), Z also over sqrt(w2))
    pw1 <- b$weights$w1; pw2 <- b$weights$w2[b$g2]; s1 <- sqrt(pw1)
    f2$build$y <- z * s1; f2$build$X <- b$X * s1; f2$build$Z2 <- b$Z2 * (s1 / sqrt(pw2))
  }
  if (level == 2) {
    out <- residuals.hlm_fit(f2, compat = TRUE)
    drop <- c("LNTOTVAR", "OLSRSVAR", "MDRSVAR", grep("^PVC", names(out), value = TRUE))
    return(out[, setdiff(names(out), drop), drop = FALSE])
  }
  # OLS_FITVAL: the fixed part of the non-random coefficients plus Z times the unit's
  # own weighted least-squares coefficients on the working model (weights v(mu), times
  # the level-1 weight in weighted runs). FIRC: Z includes the unit intercept. Weighted
  # runs: as in the linear file, sqrt(w2) times those coefficients (HLM2, Nov 28).
  st <- b$st; Zf <- if (firc) .build(spec)$Z2 else b$Z2; rand <- colnames(Zf)
  nonr <- !(st$l1 %in% rand)
  fixed_nonr <- if (any(nonr)) drop(b$X[, nonr, drop = FALSE] %*% fit$gamma[nonr]) else 0
  wls <- w * (if (weighted) b$weights$w1 else 1); ys <- z - fixed_nonr; q <- ncol(Zf)
  beta <- t(vapply(split(seq_along(z), b$g2), function(i) {
    Z <- Zf[i, , drop = FALSE]
    if (length(i) < q || qr(Z)$rank < q) return(rep(NA_real_, q))
    drop(solve(crossprod(Z, Z * wls[i]), crossprod(Z, wls[i] * ys[i]))) }, numeric(q)))
  if (q == 1) beta <- t(beta)
  olsfv <- fixed_nonr + rowSums(Zf * beta[b$g2, , drop = FALSE]) * (if (weighted) sqrt(b$weights$w2[b$g2]) else 1)
  out <- data.frame(L2ID = b$d[[spec$data$id2]], L1RESID = (b$y - mu) / w, FITVAL = eta - off,
                    OLS_FITVAL = olsfv, SIGMA = sqrt(s2))
  if (firc && compat) {
    # HLM2's FIRC PQL level-1 file (found Nov 29, 2026 on HSB, HIACH on FEMALE grand-mean
    # centered, random slope): for units without sufficient data (no OLS coefficients,
    # here the 37 single-sex schools) FITVAL takes the unit intercept's EB estimate where
    # the slope's EB belongs, eb0 + x (gamma + eb0), while L1RESID is still the working
    # variate (at the EB predictor) minus that FITVAL. Exact (1e-13) for one random slope;
    # with more slopes each is assumed to take the intercept's EB the same way. Only when
    # residuals_level1(compat = TRUE) is asked for explicitly: a run's compat setting (on
    # in the HLMSteps app) keeps the consistent values, as for HLM4's level-1 FITVAL.
    r2 <- .residuals_pql(fit, 2)
    eb <- as.matrix(r2[, grep("^EB", names(r2)), drop = FALSE])
    bad <- is.na(beta[b$g2, 1])
    if (any(bad) && ncol(eb) > 1) {
      zs <- Zf[, -1, drop = FALSE]; ebs <- eb[b$g2, -1, drop = FALSE]
      shift <- rowSums(zs * (eb[b$g2, 1] - ebs))
      out$FITVAL[bad] <- out$FITVAL[bad] + shift[bad]
      out$L1RESID[bad] <- (eta - off + (b$y - mu) / w - out$FITVAL)[bad]
    }
  }
  for (i in seq_len(nrow(spec$l1))) out[[toupper(spec$l1$var[i])]] <- b$x1[[toupper(spec$l1$var[i])]]
  out[[toupper(spec$outcome)]] <- b$y
  for (v in .model_vars(spec, 2)) out[[toupper(v)]] <- .var_written(spec, b, v, 2)[b$g2]
  out
}

# HLM3's level-1 residual file (resfil1:, checked Nov 28 on EG against HLM3's Stata
# files: linear, linear with weights at three levels, Poisson with and without
# weights): L3ID, L2ID, L1RESID, FITVAL, SIGMA, the level-1 predictors, the outcome,
# then the model's level-2 and level-3 variables (the data's order). No OLS_FITVAL.
# FITVAL = fixed part + Z2 r + Z3 u with the EB estimates of the level-2 and level-3
# files (in weighted runs those of the transformed model, applied to the unweighted
# Z, as HLM2 does). L1RESID = y - FITVAL; for Bernoulli, binomial and Poisson models
# (PQL) the working variate z = eta + (y - mu)/v(mu) minus FITVAL, i.e. the working
# residual (y - mu)/v(mu) in unweighted runs. SIGMA = sqrt(sigma^2) (1 for PQL).
.residuals3_level1 <- function(fit) {
  spec <- fit$spec; b <- fit$build; fam_name <- .or(spec$settings$family, "normal")
  pql <- fam_name != "normal"
  if (pql && (!fam_name %in% c("bernoulli", "binomial", "poisson") || !identical(fit$method, "PQL")))
    stop("the level-1 residual file of a non-normal model comes from its PQL working model: fit the model by PQL")
  bd <- if (!pql && !is.null(fit$weights)) { sp <- spec; sp$settings$weights <- NULL; .build(sp) } else b
  r <- residuals3(fit)
  EB2 <- as.matrix(r$level2[, 3 + seq_len(ncol(bd$Z2)), drop = FALSE])
  EB3 <- as.matrix(r$level3[, grep("^EB", names(r$level3)), drop = FALSE])
  fv <- drop(bd$X %*% fit$gamma) + rowSums(bd$Z2 * EB2[bd$g2, , drop = FALSE]) +
    (if (ncol(EB3)) rowSums((if (isTRUE(b$firc3)) cbind(1, bd$Z3) else bd$Z3) * EB3[bd$g3, , drop = FALSE]) else 0)
  y <- bd$y
  if (pql) {
    fam <- .family(fam_name); off <- .offset(spec, b); nt <- .trials(spec, b)
    eta <- drop(b$X %*% fit$gamma) + off + .or(fit$random_part, 0)
    if (isTRUE(b$firc3) && !is.null(fit$firc_intercepts)) eta <- eta + fit$firc_intercepts[b$g3]
    mu <- fam$mu(eta, nt); resid <- eta - off + (y - mu) / fam$v(mu, nt) - fv
    sig <- sqrt(if (is.numeric(fit$sigma2) && !is.na(fit$sigma2)) fit$sigma2 else 1)
  } else { resid <- y - fv; sig <- sqrt(fit$sigma2) }
  out <- data.frame(L3ID = bd$d[[spec$data$id3]], L2ID = bd$d[[spec$data$id2]], L1RESID = resid, FITVAL = fv, SIGMA = sig)
  for (i in seq_len(nrow(spec$l1))) out[[toupper(spec$l1$var[i])]] <- bd$x1[[toupper(spec$l1$var[i])]]
  out[[toupper(spec$outcome)]] <- y
  for (v in .model_vars(spec, 2)) out[[toupper(v)]] <- .var_written(spec, bd, v, 2)[bd$g2]
  for (v in .model_vars(spec, 3)) out[[toupper(v)]] <- .var_written(spec, bd, v, 3)[bd$g3]
  out
}
