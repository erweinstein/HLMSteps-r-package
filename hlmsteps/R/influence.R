# Influence diagnostics for the units of a linear two- or three-level model (Dec 8, 2026),
# as HLMdiag's hlm_influence(approx = FALSE) computes them (Loy & Hofmann, 2014; Loy,
# Hofmann & Cook, 2017), by deleting each unit in turn and refitting the model:
#
#   Cook's distance  (g - g(-j))' V^-1 (g - g(-j)) / p           (Cook, 1977; Christensen,
#   MDFFITS          (g - g(-j))' V(-j)^-1 (g - g(-j)) / p         Pearson & Johnson, 1992)
#   COVTRACE         |tr(V^-1 V(-j)) - p|
#   COVRATIO         det(V(-j)) / det(V)
#   RVC              each variance component's relative change, theta(-j) / theta - 1
#
# with g the fixed effects, V their model-based covariance matrix, and (-j) the fit
# without unit j (both by the fit's own likelihood). The leverage of a unit is the mean,
# over its records, of the diagonal of H1 + H2, H1 = X Phi X'V^-1 (the fixed part) and H2 =
# ZDZ'V^-1 (I - H1) (the random part), Phi = (X'V^-1 X)^-1, as HLMdiag's leverage() gives
# it; on a record, H1 + H2 = 1 - sigma^2 [V^-1 - V^-1 X Phi X'V^-1]_ii. HLMdiag's
# "internal" cutoff for a diagnostic is its third quartile plus 3 times its interquartile
# range.

.inf_refuse <- paste("influence diagnostics are computed for linear two- and three-level models by REML or full ML, without sampling weights,",
                      "a level-1 variance model, known variances, FIRC, constraints, Bayes modal estimation, plausible values or imputation, as yet")

# the build without unit u of level `level`
.inf_drop <- function(b, level, u) {
  g <- if (level == 2) b$g2 else b$g3
  keep <- g != u
  nb <- b
  nb$y <- b$y[keep]; nb$X <- b$X[keep, , drop = FALSE]; nb$Z2 <- b$Z2[keep, , drop = FALSE]
  nb$g2 <- match(b$g2[keep], unique(b$g2[keep]))
  if (!is.null(b$Z3)) nb$Z3 <- b$Z3[keep, , drop = FALSE]
  if (!is.null(b$g3)) nb$g3 <- match(b$g3[keep], unique(b$g3[keep]))
  nb
}

# the variance components as HLMdiag lists them: sigma^2, then each tau's lower triangle by
# columns (level 2, then level 3), zeros left out
.inf_varcomp <- function(s2, T2, T3, keep0 = FALSE) {
  lt <- function(T, lev) { if (!length(T)) return(NULL); i <- which(lower.tri(T, diag = TRUE), arr.ind = TRUE)
    stats::setNames(T[i], sprintf("tau%d[%d,%d]", lev, i[, 1], i[, 2])) }
  v <- c(sigma2 = s2, lt(T2, 2), lt(T3, 3))
  if (keep0) v else v[v != 0]
}

# each record's leverage, H1 + H2 and H1 alone, by top-level unit
.inf_leverage <- function(fit) {
  b <- fit$build; s2 <- fit$sigma2; n <- length(b$y)
  three <- !is.null(b$g3); top <- if (three) b$g3 else b$g2
  T2 <- as.matrix(fit$tau2); T3 <- if (three) as.matrix(fit$tau3)
  Phi <- unname(fit$vcov)  # (X'V^-1 X)^-1
  h1 <- hd <- huc <- numeric(n)
  for (k in unique(top)) {
    r <- which(top == k)
    Z2 <- b$Z2[r, , drop = FALSE]; g <- b$g2[r]
    G <- (Z2 %*% T2 %*% t(Z2)) * outer(g, g, "==")
    if (three) G <- G + b$Z3[r, , drop = FALSE] %*% T3 %*% t(b$Z3[r, , drop = FALSE])
    V <- G + diag(s2, length(r))
    Vi <- chol2inv(chol(V)); X <- b$X[r, , drop = FALSE]
    VX <- Vi %*% X
    q1 <- rowSums((X %*% Phi) * VX)             # diag(H1)
    hd[r] <- 1 - s2 * (diag(Vi) - rowSums((VX %*% Phi) * VX))
    h1[r] <- q1; huc[r] <- diag(G) / s2
  }
  list(overall = hd, fixef = h1, ranef = hd - h1, ranef_uc = huc)
}

#' Influence diagnostics for the units of a linear model
#'
#' Deletes each unit (school, child, ...) in turn, refits the model without it, and
#' reports how much the fixed effects and variance components change: Cook's distance and
#' MDFFITS for the fixed effects as a whole, COVTRACE and COVRATIO for the precision of
#' their estimates, the relative change in each variance component (RVC), each fixed
#' effect's estimate without the unit, and the unit's leverage. These are HLMdiag's
#' `hlm_influence(approx = FALSE)` diagnostics (Loy & Hofmann, 2014). Units whose Cook's
#' distance is above HLMdiag's internal cutoff (the third quartile plus three
#' interquartile ranges) are flagged; they are worth a look (is the unit unusual, or its
#' data wrong?), not automatically dropped.
#'
#' @param fit a two- or three-level linear, Bernoulli, binomial or Poisson model from
#'   [run_model()]. For binary and count outcomes the model is refitted by its own method
#'   (PQL, AGQ, Laplace or Laplace-6), influence is for the top-level units, and leverage
#'   isn't given.
#' @param level the level whose units are deleted (2 or 3; default the top level).
#' @return an object of class `hlm_influence`: a data frame `units` (the unit's ID, number
#'   of records, Cook's distance, MDFFITS, COVTRACE, COVRATIO, leverage, the RVC columns
#'   and a flag), a matrix `fixed_deleted` (each fixed effect without each unit), the
#'   original estimates, and the cutoff.
#' @examples
#' x <- function(f) system.file("extdata", f, package = "hlmsteps")
#' d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
#' f <- run_model(hlm_model(d, "mathach") |> level1("ses", center = "group") |>
#'   level2("intercept", "meanses", random = TRUE) |> level2("ses", random = TRUE))
#' unit_influence(f)
#' @references
#' Christensen, R., Pearson, L. M., & Johnson, W. (1992). Case-deletion diagnostics for
#' mixed models. *Technometrics, 34*(1), 38-45.
#'
#' Loy, A., & Hofmann, H. (2014). HLMdiag: A suite of diagnostics for hierarchical linear
#' models in R. *Journal of Statistical Software, 56*(5), 1-28.
#' @export
unit_influence <- function(fit, level = NULL) {
  # Bernoulli, binomial and Poisson models: each refit by run_model() (R/resample_glmm.R)
  if (.glmm_is(fit)) return(.inf_glmm(fit, level))
  .vt_check(fit, .inf_refuse)
  if (!is.null(fit$constraint)) stop(.inf_refuse, call. = FALSE)
  b <- fit$build; three <- !is.null(b$g3)
  if (is.null(level)) level <- if (three) 3 else 2
  if (!level %in% if (three) 2:3 else 2) stop("level must be ", if (three) "2 or 3" else "2", call. = FALSE)
  reml <- fit$method == "REML"; diag_only <- identical(fit$spec$settings$tau, "diagonal")
  g <- if (level == 2) b$g2 else b$g3
  ids <- .inf_ids(fit, level)
  J <- max(g); p <- ncol(b$X)
  V0 <- unname(fit$vcov); g0 <- unname(fit$gamma); V0i <- solve(V0)
  vc0 <- .inf_varcomp(fit$sigma2, as.matrix(fit$tau2), if (three) as.matrix(fit$tau3) else NULL)
  out <- matrix(NA_real_, J, 4, dimnames = list(NULL, c("cooksd", "mdffits", "covtrace", "covratio")))
  rvc <- matrix(NA_real_, J, length(vc0), dimnames = list(NULL, paste0("rvc.", names(vc0))))
  gd <- matrix(NA_real_, J, p, dimnames = list(NULL, colnames(b$X)))
  for (u in seq_len(J)) {
    bj <- .inf_drop(b, level, u)
    r <- tryCatch({
      pr <- .prep(bj); rf <- .vt_refit(bj, reml, diag_only, fit$theta)
      .deviance(rf$par, pr, reml, diag_only, detail = TRUE)
    }, error = function(e) NULL)
    if (is.null(r) || is.null(r$Rx)) next
    Vd <- r$s2 * chol2inv(r$Rx); d <- g0 - r$gamma
    out[u, ] <- c(sum(d * (V0i %*% d)) / p, sum(d * solve(Vd, d)) / p, abs(sum(diag(V0i %*% Vd)) - p), det(Vd) / det(V0))
    vcd <- .inf_varcomp(r$s2, r$s2 * tcrossprod(r$L2), if (three) r$s2 * tcrossprod(r$L3) else NULL, keep0 = TRUE)
    rvc[u, ] <- vcd[names(vc0)] / vc0 - 1
    gd[u, ] <- r$gamma
  }
  lev <- .inf_leverage(fit)
  lv <- lapply(lev, function(v) as.vector(rowsum(v, g, reorder = TRUE)) / as.vector(table(factor(g, levels = seq_len(J)))))
  q <- stats::quantile(out[, "cooksd"], c(0.25, 0.75), na.rm = TRUE, names = FALSE)
  cut <- q[2] + 3 * (q[2] - q[1])
  units <- data.frame(id = ids, n = as.vector(table(factor(g, levels = seq_len(J)))), out,
                      leverage = lv$overall, leverage_fixef = lv$fixef, leverage_ranef = lv$ranef, rvc,
                      flagged = out[, "cooksd"] > cut, check.names = FALSE, stringsAsFactors = FALSE)
  structure(list(units = units, fixed_deleted = gd, fixed = stats::setNames(g0, colnames(b$X)), labels = .inf_fixed_labels(fit),
                 cutoff = cut, level = level, method = fit$method, failed = sum(is.na(out[, 1]))), class = "hlm_influence")
}

.inf_ids <- function(fit, level) {
  b <- fit$build; D <- fit$spec$data
  idv <- if (level == 2) D$id2 else D$id3
  g <- if (level == 2) b$g2 else b$g3
  if (!is.null(b$d) && idv %in% names(b$d)) as.character(b$d[[idv]][!duplicated(g)][order(unique(g))]) else as.character(seq_len(max(g)))
}

.inf_fixed_labels <- function(fit) {
  fx <- fixed_effects(fit)
  paste0(fx$l1, ", ", fx$l2, " ", fx$effect)
}

.inf_lines <- function(x, top = 10) {
  u <- x$units
  o <- order(-u$cooksd, na.last = NA); o <- o[seq_len(min(top, length(o)))]
  lev <- if (x$level == 2) "level-2" else "level-3"
  w <- max(nchar(u$id[o]), 6)
  glmm <- isTRUE(x$glmm)
  c(sprintf("Influence of each %s unit: the model refitted %d times, each time without one unit (%s)", lev, nrow(u), x$method),
    "",
    sprintf("The %d units with the largest Cook's distance", length(o)),
    if (glmm) sprintf("%s %6s %10s %10s %10s %10s", formatC("Unit", width = -w), "n", "Cook's D", "MDFFITS", "COVTRACE", "COVRATIO")
    else sprintf("%s %6s %10s %10s %10s %10s %10s", formatC("Unit", width = -w), "n", "Cook's D", "MDFFITS", "COVTRACE", "COVRATIO", "Leverage"),
    if (glmm) sprintf("%s %6d %10.5f %10.5f %10.5f %10.5f%s", formatC(u$id[o], width = -w), as.integer(u$n[o]), u$cooksd[o], u$mdffits[o], u$covtrace[o],
                      u$covratio[o], ifelse(u$flagged[o], "  *", ""))
    else sprintf("%s %6d %10.5f %10.5f %10.5f %10.5f %10.5f%s", formatC(u$id[o], width = -w), as.integer(u$n[o]), u$cooksd[o], u$mdffits[o], u$covtrace[o],
            u$covratio[o], u$leverage[o], ifelse(u$flagged[o], "  *", "")),
    "",
    sprintf("* above the cutoff for Cook's distance, %.5f (its third quartile plus 3 interquartile ranges); %d unit%s above it.",
            x$cutoff, sum(u$flagged, na.rm = TRUE), if (sum(u$flagged, na.rm = TRUE) == 1) " is" else "s are"),
    "Cook's D and MDFFITS: how far the fixed effects move without the unit, in units of their (full-data or",
    "deleted-data) standard errors; COVTRACE and COVRATIO: how the unit changes the precision of the estimates",
    if (glmm) "(COVRATIO above 1: the unit makes them more precise; below 1, less). Leverage isn't given for binary and count outcomes."
    else "(COVRATIO above 1: the unit makes them more precise; below 1, less); leverage: its potential to pull the fit.",
    if (x$failed) sprintf("%d refit%s failed (the model can't be fitted without that unit).", x$failed, if (x$failed > 1) "s" else ""))
}

#' @export
print.hlm_influence <- function(x, ...) { cat(.inf_lines(x), sep = "\n"); invisible(x) }
