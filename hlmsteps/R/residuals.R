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
#'   \item{PVpq}{posterior (co)variances of the residuals, including uncertainty in the fixed effects}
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
#' followed by the level-2 variables in the model.
#' @param object fitted two-level model.
#' @param compat TRUE to reproduce HLM 8.2's LNTOTVAR and MDRSVAR (no centering
#'   at the unit mean); defaults to the model's \code{estimation(compat = )} setting.
#' @param ... unused.
#' @export
residuals.hlm_fit <- function(object, compat = isTRUE(object$spec$settings$compat), ...) {
  if (!is.null(object$weights)) stop("residual files are not yet available for weighted runs")
  if (isTRUE(object$build$firc)) stop("residual files are not yet available for FIRC models")
  fit <- object
  if (fit$spec$levels != 2) stop("residual files are implemented for two-level models")
  b <- fit$build; spec <- fit$spec; st <- b$st
  rand <- colnames(b$Z2); q <- length(rand)
  Tm <- fit$tau2; s2 <- fit$sigma2; Vg <- fit$vcov; g <- fit$gamma
  idx <- split(seq_along(b$y), b$g2); J <- length(idx)
  e <- b$y - drop(b$X %*% g)
  u <- fit$unit_ols
  EB <- matrix(NA, J, q); PV <- vector("list", J); PVC <- vector("list", J); MD <- numeric(J)
  # map from gamma to fitted random coefficients: q x p matrix per unit
  for (j in seq_len(J)) {
    i <- idx[[j]]; Z <- b$Z2[i, , drop = FALSE]; X <- b$X[i, , drop = FALSE]
    V <- Z %*% Tm %*% t(Z) + diag(s2, length(i))
    Vi <- solve(V)
    TZV <- Tm %*% t(Z) %*% Vi
    EB[j, ] <- TZV %*% e[i]
    A <- Tm - TZV %*% Z %*% Tm
    B <- TZV %*% X
    W <- matrix(0, q, length(g))
    for (k in seq_len(q)) { cols <- which(st$l1 == rand[k]); W[k, cols] <- b$W2[[rand[k]]][j, ] }
    C <- W - B
    PV[[j]] <- A + B %*% Vg %*% t(B)
    PVC[[j]] <- A + C %*% Vg %*% t(C)
    MD[j] <- drop(t(EB[j, ]) %*% .pinv(Tm - PV[[j]]) %*% EB[j, ])
  }
  nm <- ifelse(rand == "INTRCPT", "INTRCPT1", rand)
  out <- data.frame(L2ID = b$u2[[spec$data$id2]], NJ = lengths(idx))
  r <- rank(MD, ties.method = "first")
  out$CHIPCT <- .chipct((r - 0.5) / J, q)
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
  for (k in seq_len(q)) out[[paste0("FV", nm[k])]] <- u$fitted[, k]
  for (k in seq_len(q)) out[[paste0("EC", nm[k])]] <- u$fitted[, k] + EB[, k]
  for (a in seq_len(q)) for (bb in seq_len(a)) out[[paste0("PV", a - 1, bb - 1)]] <- vapply(PV, function(m) m[a, bb], 1)
  for (a in seq_len(q)) for (bb in seq_len(a)) out[[paste0("PVC", a - 1, bb - 1)]] <- vapply(PVC, function(m) m[a, bb], 1)
  l2used <- unique(unlist(lapply(spec$l2, `[[`, "preds")))
  for (v in l2used) out[[toupper(v)]] <- b$u2[[v]]
  out
}

#' Level-1 residuals (HLM's level-1 residual file)
#'
#' One row per level-1 unit: L2ID; L1RESID = outcome minus FITVAL; FITVAL =
#' fitted value using the empirical Bayes estimates of the unit's coefficients;
#' OLS_FITVAL = fitted value using the unit's own OLS coefficients (units with
#' sufficient data); SIGMA = the estimated level-1 standard deviation; then the
#' (centered) level-1 predictors, the outcome and the level-2 predictors.
#' @param fit fitted two-level linear model.
#' @export
residuals_level1 <- function(fit) {
  if (!is.null(fit$weights)) stop("residual files are not yet available for weighted runs")
  if (fit$spec$levels != 2 || !identical(fit$spec$settings$family, "normal")) stop("implemented for two-level linear models")
  b <- fit$build; spec <- fit$spec; st <- b$st
  r2 <- residuals(fit)
  rand <- colnames(b$Z2); nm <- ifelse(rand == "INTRCPT", "INTRCPT1", rand)
  EB <- as.matrix(r2[, paste0("EB", nm), drop = FALSE])
  fixed <- drop(b$X %*% fit$gamma)
  fv <- fixed + rowSums(b$Z2 * EB[b$g2, , drop = FALSE])
  u <- fit$unit_ols
  nonr <- !(st$l1 %in% rand)
  fixed_nonr <- if (any(nonr)) drop(b$X[, nonr, drop = FALSE] %*% fit$gamma[nonr]) else 0
  olsfv <- fixed_nonr + rowSums(b$Z2 * u$beta[b$g2, , drop = FALSE])
  out <- data.frame(L2ID = b$d[[spec$data$id2]], L1RESID = b$y - fv, FITVAL = fv, OLS_FITVAL = olsfv, SIGMA = sqrt(fit$sigma2))
  for (i in seq_len(nrow(spec$l1))) out[[toupper(spec$l1$var[i])]] <- b$x1[[toupper(spec$l1$var[i])]]
  out[[toupper(spec$outcome)]] <- b$y
  for (v in unique(unlist(lapply(spec$l2, `[[`, "preds")))) out[[toupper(v)]] <- b$d[[v]]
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
#' @param fit fitted three-level linear model.
#' Posterior variances here are T - T Z'V^-1 Z T, without the term for the
#' uncertainty in the fixed effects, as in HLM3's files (HLM2's include it).
#' @return a list with `level2` (one row per level-2 unit: EB residuals of the
#'   random level-1 coefficients, OLS minus fitted, fitted values (the level-3
#'   unit's EB coefficients), EB coefficients, posterior variances) and `level3`
#'   (one row per level-3 unit: EB residuals, GLS estimate minus fitted, fitted
#'   values, EB coefficients, posterior variances).
#' @export
residuals3 <- function(fit) {
  if (!is.null(fit$weights)) stop("residual files are not yet available for weighted runs")
  if (fit$spec$levels != 3) stop("for three-level models")
  b <- fit$build; spec <- fit$spec; st <- b$st
  T2 <- fit$tau2; T3 <- fit$tau3; s2 <- fit$sigma2; g <- fit$gamma; Vg <- fit$vcov
  e <- b$y - drop(b$X %*% g)
  tops <- split(seq_along(b$y), b$g3); K <- length(tops)
  q2 <- ncol(b$Z2); q3 <- ncol(b$Z3)
  kids <- split(seq_along(b$y), b$g2); J <- length(kids)
  EB2 <- matrix(NA, J, q2); PV2 <- vector("list", J)
  EB3 <- matrix(NA, K, q3); PV3 <- vector("list", K)
  for (k in seq_len(K)) {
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
  ec3 <- fv3; for (a in seq_along(lab3)) ec3[, lab3[a]] <- fv3[, lab3[a]] + EB3[, a]
  idx <- function(nm) { z <- strsplit(nm, "/")[[1]]; P <- c("INTRCPT", toupper(spec$l1$var)); p <- match(z[1], P) - 1
    eq <- spec$l2[[z[1]]]; q <- if (z[2] == "INTRCPT") 0 else match(z[2], toupper(eq$preds)); paste0(p, q) }
  L3 <- data.frame(L3ID = b$u3[[spec$data$id3]], NK = as.vector(table(factor(b$g2[!duplicated(b$g2)] |> (\(x) b$g3[!duplicated(b$g2)])(), levels = seq_len(K)))))
  for (a in seq_along(lab3)) L3[[paste0("EB", idx(lab3[a]))]] <- EB3[, a]
  for (a in seq_along(lab3)) L3[[paste0("OL", idx(lab3[a]))]] <- if (!is.null(u3)) u3$bk[, lab3[a]] - fv3[, lab3[a]] else NA
  for (a in seq_along(lab3)) L3[[paste0("FV", idx(lab3[a]))]] <- fv3[, lab3[a]]
  for (a in seq_along(lab3)) L3[[paste0("EC", idx(lab3[a]))]] <- ec3[, lab3[a]]
  for (a in seq_along(lab3)) for (c in seq_len(a)) L3[[paste0("PV3", idx(lab3[a]), idx(lab3[c]))]] <- vapply(PV3, function(m) m[a, c], 1)
  # level 2: fitted value of each random level-1 coefficient = its level-3 unit's EB coefficients
  sch <- b$g3[!duplicated(b$g2)]
  fv2 <- sapply(lab2, function(p) {
    eq <- spec$l2[[p]]; nmq <- .slash(p, names(.eq_terms(eq)))
    Xq <- matrix(1, length(sch), 1 + length(eq$preds))
    for (s in seq_along(eq$preds)) Xq[, s + 1] <- b$u2[[eq$preds[s]]]
    for (s in seq_along(eq$preds)) if (eq$center[[eq$preds[s]]] != "none") {
      v <- b$u2[[eq$preds[s]]]; Xq[, s + 1] <- v - if (eq$center[[eq$preds[s]]] == "grand") mean(v) else stats::ave(v, sch, FUN = mean) }
    Xq <- Xq[, c(.has_int(eq), rep(TRUE, length(eq$preds))), drop = FALSE]
    if (!ncol(Xq)) return(rep(0, length(sch)))
    rowSums(Xq * ec3[sch, nmq, drop = FALSE])
  })
  if (is.null(dim(fv2))) fv2 <- matrix(fv2, ncol = q2, dimnames = list(NULL, lab2))
  nm2 <- ifelse(lab2 == "INTRCPT", "INTRCPT1", lab2)
  L2 <- data.frame(L3ID = b$u2[[spec$data$id3]], L2ID = b$u2[[spec$data$id2]], NJK = lengths(kids))
  ols2 <- .ols_pi(fit)
  for (a in seq_len(q2)) L2[[paste0("EB", nm2[a])]] <- EB2[, a]
  for (a in seq_len(q2)) L2[[paste0("OL", nm2[a])]] <- ols2[, a] - fv2[, a]
  for (a in seq_len(q2)) L2[[paste0("FV", nm2[a])]] <- fv2[, a]
  for (a in seq_len(q2)) L2[[paste0("EC", nm2[a])]] <- fv2[, a] + EB2[, a]
  for (a in seq_len(q2)) for (c in seq_len(a)) L2[[paste0("PV2", a - 1, c - 1)]] <- vapply(PV2, function(m) m[a, c], 1)
  list(level2 = L2, level3 = L3)
}

.ols_pi <- function(fit) {
  b <- fit$build; st <- b$st; rand <- colnames(b$Z2)
  nonr <- !(st$l1 %in% rand)
  ystar <- b$y - if (any(nonr)) drop(b$X[, nonr, drop = FALSE] %*% fit$gamma[nonr]) else 0
  t(vapply(split(seq_along(b$y), b$g2), function(i) {
    Z <- b$Z2[i, , drop = FALSE]
    if (length(i) < ncol(Z) || qr(Z)$rank < ncol(Z)) return(rep(NA_real_, ncol(Z)))
    drop(solve(crossprod(Z), crossprod(Z, ystar[i]))) }, numeric(ncol(b$Z2))))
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
