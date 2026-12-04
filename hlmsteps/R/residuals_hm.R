#' Level-3 residual file for HMLM2 models
#'
#' HMLM2 writes one residual file, for the level-3 units: L3ID, NK (number of
#' level-2 units), the empirical Bayes residuals of the random level-2 coefficients
#' (EB), the fitted value of every level-2 coefficient from its level-3 equation
#' (FV), the EB coefficients EC = FV + EB, and the posterior variances and covariances
#' of the EB residuals (PV), T3 - T3 Z' V^-1 Z T3, with V the level-3 unit's covariance
#' matrix under the chosen level-1 structure. Two-level HMLM writes no residual file.
#' @param object an HMLM2 fit (from [level1_covariance()] on a three-level model).
#' @param compat TRUE to reproduce HMLM2 8.2's file, which is computed from the
#'   unrestricted model (HMLM2 fits it first) whatever level-1 structure was chosen, and
#'   has 0 in every EC column.
#' @param ... unused.
#' @export
residuals.hmlm_fit <- function(object, compat = isTRUE(object$spec$settings$compat), ...) {
  spec <- object$spec; b <- object$build
  if (spec$levels != 3) stop("two-level HMLM writes no residual file; residual files are for HMLM2 (three-level) models")
  s <- .hm_setup(spec); h <- object$hmlm
  if (compat && h$structure != "unrestricted") {
    h <- object$hmlm_others$unrestricted
    if (is.null(h)) h <- .hm_fit1(s, "unrestricted")
  }
  # (each unit's V from the estimates themselves: for averaged results, the averaged Delta,
  # T3 and gamma; until Dec 4, 2026 V and gamma were the first fit's, T3 the averaged one)
  T3 <- h$u$T3; q3 <- ncol(b$Z3); st <- b$st; g <- h$gamma; K <- max(b$g3)
  e <- b$y - drop(b$X %*% g)
  EB <- matrix(0, K, q3); PV <- vector("list", K)
  for (k in seq_along(s$top)) {
    i <- s$top[[k]]; kk <- b$g3[i[1]]; Z3 <- b$Z3[i, , drop = FALSE]; o <- s$occ[i]
    Vi <- solve(h$u$Delta[o, o, drop = FALSE] * outer(b$g2[i], b$g2[i], "==") + Z3 %*% T3 %*% t(Z3))
    EB[kk, ] <- T3 %*% t(Z3) %*% Vi %*% e[i]; PV[[kk]] <- T3 - T3 %*% t(Z3) %*% Vi %*% Z3 %*% T3
  }
  keys <- unique(paste0(st$l1, "/", st$l2))
  fv <- sapply(keys, function(nm) {
    eq3 <- spec$l3[[nm]]; cols <- which(paste0(st$l1, "/", st$l2) == nm)
    W <- matrix(1, K, 1 + length(eq3$preds))
    for (j in seq_along(eq3$preds)) { w <- b$u3[[eq3$preds[j]]]; W[, j + 1] <- if (eq3$center[[eq3$preds[j]]] == "grand") w - mean(w) else w }
    W <- W[, c(.has_int(eq3), rep(TRUE, length(eq3$preds))), drop = FALSE]
    if (!ncol(W)) return(rep(0, K))
    drop(W %*% g[cols])
  })
  if (is.null(dim(fv))) fv <- matrix(fv, nrow = K, dimnames = list(NULL, keys))
  P <- c("INTRCPT", toupper(spec$l1$var))
  idx <- function(nm) { z <- strsplit(nm, "/")[[1]]; p <- match(z[1], P) - 1; eq <- spec$l2[[z[1]]]
    q <- if (z[2] == "INTRCPT") 0 else match(z[2], toupper(eq$preds)); paste0(p, q) }
  lab3 <- colnames(b$Z3)
  out <- data.frame(L3ID = b$u3[[spec$data$id3]], NK = tabulate(b$g3[!duplicated(b$g2)], K))
  for (a in seq_along(lab3)) out[[paste0("EB", idx(lab3[a]))]] <- EB[, a]
  for (nm in keys) out[[paste0("FV", idx(nm))]] <- fv[, nm]
  for (nm in keys) { a <- match(nm, lab3); out[[paste0("EC", idx(nm))]] <- if (compat) 0 else fv[, nm] + (if (is.na(a)) 0 else EB[, a]) }
  for (a in seq_len(q3)) for (c in seq_len(a)) out[[paste0("PV", a - 1, c - 1)]] <- vapply(PV, function(m) m[a, c], 1)
  out
}
