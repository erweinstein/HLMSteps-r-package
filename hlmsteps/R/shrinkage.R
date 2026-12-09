# Shrinkage of the units' coefficients toward their fitted values (Dec 8, 2026).
#
# For a two-level linear model y_j = X_j gamma + Z_j u_j + e_j, with u_j ~ N(0, T) and
# e_j ~ N(0, sigma^2 I), each unit's random effects given the estimates are
#
#   u_j(EB) = (T^-1 + A_j / sigma^2)^-1 c_j / sigma^2 = T (I + A_j T / sigma^2)^-1 c_j / sigma^2,  A_j = Z_j'Z_j,  c_j = Z_j'(y_j - X_j gamma),
#
# HLM's EB residuals (the EB columns of its level-2 residual file), and the unit's own
# least-squares estimates, with the other terms of the model held at gamma, are
# u_j(OLS) = A_j^-1 c_j (when A_j is invertible). A unit's coefficient is its fitted value
# W_j gamma (the FV columns) plus either. Multiplying T by s gives the estimates the data
# would give if the coefficients varied that much more (s > 1) or less (s < 1) between units,
# gamma held fixed: s = 0 is complete pooling (every unit at its fitted value), s -> Inf no
# pooling (every unit at its own OLS estimate). The app's Shrinkage tab recomputes u_j(EB)
# from A_j and c_j as s moves; shrinkage() returns those pieces and the estimates at s = 1.
#
# The reliability of unit j's estimate of coefficient k is tau_kk / (tau_kk + V_jkk), with
# V_j = sigma^2 A_j^-1 (Raudenbush & Bryk, 2002, ch. 3): the share of the OLS estimate's
# variance that is real variation between units, and the weight the EB estimate puts on it
# (exactly so with one random effect).

.shr_refuse <- paste("the shrinkage picture is computed for two-level linear models by REML or full ML,",
                     "without sampling weights, a level-1 variance model, known variances, FIRC, constraints,",
                     "Bayes modal estimation, plausible values or imputation, as yet")

#' Shrinkage of the units' coefficients toward their fitted values
#'
#' For each level-2 unit of a two-level linear model, the unit's own least-squares estimates
#' of its random coefficients (the other terms held at the fixed effects' estimates), its
#' empirical Bayes estimates, and their fitted values from the level-2 model. The EB
#' estimates pull each unit's own estimate toward its fitted value, more for units with
#' little data (Raudenbush & Bryk, 2002, ch. 3). The pieces returned (`A` = Z'Z and `c` =
#' Z'(y - X gamma) for each unit) let the app recompute the EB estimates as tau is scaled
#' from 0 (complete pooling) to infinity (no pooling).
#'
#' @param fit a two-level linear fit from [run_model()].
#' @param tau_scale multiply tau by this (default 1, the fitted model); 0 gives complete
#'   pooling and `Inf` no pooling.
#' @return an object of class `hlm_shrinkage`: `units` (a data frame with each unit's ID,
#'   number of records, and for each random coefficient its fitted value `fv_`, OLS
#'   estimate `ols_`, EB estimate `eb_` and reliability `rel_`), `coefs`, `tau`, `sigma2`,
#'   `tau_scale`, `A` and `c` (lists, one element per unit).
#' @references
#' Raudenbush, S. W., & Bryk, A. S. (2002). *Hierarchical linear models: Applications and
#' data analysis methods* (2nd ed.). Sage.
#' @examples
#' x <- function(f) system.file("extdata", f, package = "hlmsteps")
#' d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
#' f <- run_model(hlm_model(d, "mathach") |> level1("ses", center = "group") |>
#'   level2("intercept", "sector", random = TRUE))
#' shrinkage(f)
#' @export
shrinkage <- function(fit, tau_scale = 1) {
  .vt_check(fit, .shr_refuse)
  if (!identical(as.integer(fit$spec$levels), 2L)) stop(.shr_refuse, call. = FALSE)
  if (is.null(fit$build$Z2) || !ncol(fit$build$Z2))
    stop("the model has no random effects: the shrinkage picture needs at least one random coefficient", call. = FALSE)
  b <- fit$build
  Z <- b$Z2; q <- ncol(Z); co <- colnames(Z)
  res <- b$y - drop(b$X %*% fit$gamma)
  T <- as.matrix(fit$tau2); s2 <- fit$sigma2
  r <- residuals(fit)
  fvn <- grep("^FV", names(r), value = TRUE)
  ebn <- grep("^EB", names(r), value = TRUE)
  if (length(ebn) != q || length(fvn) < q) stop(.shr_refuse, call. = FALSE)
  # the FV columns of the random coefficients, in Z's order
  fvn <- paste0("FV", sub("^EB", "", ebn))
  J <- nrow(r); g <- b$g2
  A <- vector("list", J); cc <- vector("list", J)
  ols <- matrix(NA_real_, J, q); eb <- matrix(NA_real_, J, q); rel <- matrix(NA_real_, J, q)
  for (j in seq_len(J)) {
    i <- g == j
    Zj <- Z[i, , drop = FALSE]
    A[[j]] <- crossprod(Zj); cc[[j]] <- drop(crossprod(Zj, res[i]))
    eb[j, ] <- .shr_eb(A[[j]], cc[[j]], T, s2, tau_scale)
    if (rcond(A[[j]]) > 1e-10) {
      ols[j, ] <- solve(A[[j]], cc[[j]])
      rel[j, ] <- diag(T) / (diag(T) + s2 * diag(solve(A[[j]])))
    }
  }
  fv <- as.matrix(r[, fvn, drop = FALSE])
  u <- data.frame(id = r$L2ID, n = r$NJ)
  for (k in seq_len(q)) {
    u[[paste0("fv_", co[k])]] <- fv[, k]
    u[[paste0("ols_", co[k])]] <- fv[, k] + ols[, k]
    u[[paste0("eb_", co[k])]] <- fv[, k] + eb[, k]
    u[[paste0("rel_", co[k])]] <- rel[, k]
  }
  structure(list(units = u, coefs = co, tau = T, sigma2 = s2, tau_scale = tau_scale, A = A, c = cc),
            class = "hlm_shrinkage")
}

# u_j(EB) with T scaled by s (s = 0: 0; s = Inf: OLS, or the minimum-norm solution)
.shr_eb <- function(A, cc, T, s2, s) {
  q <- length(cc)
  if (s == 0) return(rep(0, q))
  if (is.infinite(s)) { e <- svd(A); dd <- ifelse(e$d > max(e$d) * 1e-10, 1 / e$d, 0); return(drop(e$v %*% (dd * crossprod(e$u, cc)))) }
  # (T^-1 / s + A / sigma^2)^-1 = s T (I + A s T / sigma^2)^-1, which needs no inverse of T
  sT <- s * T
  drop(sT %*% solve(diag(q) + A %*% sT / s2, cc / s2))
}

.shr_sd <- function(x) { x <- x[is.finite(x)]; if (length(x) > 1) stats::sd(x) else NA_real_ }

.shr_lines <- function(x) {
  u <- x$units; co <- x$coefs
  out <- c("Shrinkage of the units' coefficients toward their fitted values",
           sprintf("(%d units; tau %s)", nrow(u), if (x$tau_scale == 1) "as estimated" else sprintf("multiplied by %s", format(x$tau_scale))),
           "",
           sprintf("%-16s %14s %14s %14s %14s", "Coefficient", "SD of OLS", "SD of EB", "sqrt(tau)", "Mean reliab."))
  for (k in seq_along(co)) {
    out <- c(out, sprintf("%-16s %14.5f %14.5f %14.5f %14.5f", co[k],
                          .shr_sd(u[[paste0("ols_", co[k])]] - u[[paste0("fv_", co[k])]]),
                          .shr_sd(u[[paste0("eb_", co[k])]] - u[[paste0("fv_", co[k])]]),
                          sqrt(x$tau[k, k] * x$tau_scale), mean(u[[paste0("rel_", co[k])]], na.rm = TRUE)))
  }
  nols <- sum(!is.finite(u[[paste0("ols_", co[1])]]))
  c(out, "",
    "SDs are of the deviations from the fitted values. The units' own (OLS) estimates vary more than",
    "the coefficients do (sqrt(tau)), since they include sampling error; the EB estimates vary less,",
    "since each is pulled toward its fitted value in proportion to 1 - reliability. Units with few",
    "records move most.",
    if (nols > 0) sprintf("%d unit%s too few records for an OLS estimate of every coefficient.", nols, if (nols > 1) "s have" else " has"))
}

#' @export
print.hlm_shrinkage <- function(x, ...) {
  cat(.shr_lines(x), sep = "\n")
  invisible(x)
}
