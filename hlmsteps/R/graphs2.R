# The rest of HLM's graph menus: "Graph Data" (line/scatter plots by unit,
# box-and-whisker plots) and "Graph Equations" (level-1 residual box-whisker,
# level-1 residual vs. predicted value, level-2/level-3 EB and OLS coefficient
# confidence intervals). Base graphics; every function returns its data invisibly.

.pick_units <- function(ids, units, n) {
  u <- unique(ids)
  if (!is.null(units)) { bad <- setdiff(units, u); if (length(bad)) stop("unknown unit(s): ", paste(utils::head(bad, 5), collapse = ", ")); return(units) }
  if (length(u) <= n) u else sort(u[round(seq(1, length(u), length.out = n))])
}

#' Plot the data by unit (HLM's "Graph Data": line and scatter plots)
#'
#' @param data an `hlm_data` object (or a fitted model, whose data are used).
#' @param x level-1 variable for the horizontal axis.
#' @param y level-1 variable for the vertical axis.
#' @param units level-2 unit IDs to show (default: `n` units spread over the file).
#' @param n number of units when `units` is not given.
#' @param type "line" (one line per unit, points joined in order of `x`),
#'   "scatter", or "both".
#' @param same TRUE for all units on the same graph, FALSE for one panel per unit.
#' @param color_by optional level-2 variable; units are coloured by its value
#'   (HLM's "level-2 classification variable").
#' @param plot draw the graph (TRUE) or only return the data.
#' @export
plot_data <- function(data, x, y, units = NULL, n = 12, type = c("line", "scatter", "both"), same = TRUE, color_by = NULL, plot = TRUE) {
  type <- match.arg(type)
  if (inherits(data, "hlm_fit")) data <- data$spec$data else if (inherits(data, "hlm_spec")) data <- data$data
  d <- data$l1; id <- data$id2
  for (v in c(x, y)) if (!v %in% names(d)) stop("'", v, "' is not a level-1 variable")
  us <- .pick_units(d[[id]], units, n); d <- d[d[[id]] %in% us, , drop = FALSE]; d <- d[order(d[[id]], d[[x]]), , drop = FALSE]
  col <- rep(1, nrow(d))
  if (!is.null(color_by)) { v <- data$l2[[color_by]][match(d[[id]], data$l2[[id]])]; f <- factor(v); col <- as.integer(f) + 1 }
  if (plot) {
    pts <- type %in% c("scatter", "both"); lns <- type %in% c("line", "both")
    if (same) {
      graphics::plot(d[[x]], d[[y]], type = "n", xlab = x, ylab = y, main = paste(y, "by", x, "for", length(us), "units"))
      for (u in us) { i <- d[[id]] == u
        if (lns) graphics::lines(d[[x]][i], d[[y]][i], col = col[i][1])
        if (pts) graphics::points(d[[x]][i], d[[y]][i], col = col[i][1], pch = 16, cex = 0.6) }
      if (!is.null(color_by)) graphics::legend("topleft", legend = paste(color_by, "=", levels(f)), col = seq_along(levels(f)) + 1, lty = 1, bty = "n", cex = 0.8)
    } else {
      k <- length(us); nr <- ceiling(sqrt(k)); op <- graphics::par(mfrow = c(nr, ceiling(k / nr)), mar = c(3, 3, 2, 1), mgp = c(1.8, 0.6, 0)); on.exit(graphics::par(op))
      xl <- range(d[[x]]); yl <- range(d[[y]])
      for (u in us) { i <- d[[id]] == u
        graphics::plot(d[[x]][i], d[[y]][i], type = if (type == "line") "l" else if (type == "scatter") "p" else "b", pch = 16, cex = 0.6,
                       xlim = xl, ylim = yl, xlab = x, ylab = y, main = paste(id, u), col = col[i][1]) }
    }
  }
  invisible(d[, c(id, x, y), drop = FALSE])
}

#' Box-and-whisker plots of a level-1 variable by unit (HLM's "Graph Data")
#'
#' @param data an `hlm_data` object.
#' @param y level-1 variable.
#' @param units,n units to show (default: `n` spread over the file).
#' @param order "id" or "median" (sort the boxes by their medians).
#' @param plot draw the graph (TRUE) or only return the data.
#' @export
plot_box <- function(data, y, units = NULL, n = 30, order = c("id", "median"), plot = TRUE) {
  order <- match.arg(order); d <- data$l1; id <- data$id2
  if (!y %in% names(d)) stop("'", y, "' is not a level-1 variable")
  us <- .pick_units(d[[id]], units, n); d <- d[d[[id]] %in% us, , drop = FALSE]
  g <- factor(d[[id]], levels = us)
  if (order == "median") g <- stats::reorder(g, d[[y]], stats::median)
  if (plot) graphics::boxplot(d[[y]] ~ g, xlab = id, ylab = y, las = 2, cex.axis = 0.7, main = paste(y, "by", id))
  invisible(data.frame(unit = d[[id]], y = d[[y]]))
}

# level-1 fitted values and residuals of a two-level fit, using the empirical Bayes
# residuals: fitted = X g + Z u
.l1_resid <- function(fit) {
  if (fit$spec$levels != 2 || !identical(fit$spec$settings$family, "normal") || !is.null(fit$weights) || isTRUE(fit$build$firc))
    stop("for two-level linear models without weights or FIRC")
  b <- fit$build; r <- residuals(fit); q <- ncol(b$Z2)
  nm <- ifelse(colnames(b$Z2) == "INTRCPT", "INTRCPT1", colnames(b$Z2))
  U <- as.matrix(r[, paste0("EB", nm), drop = FALSE])
  fitted <- drop(b$X %*% fit$gamma) + rowSums(b$Z2 * U[b$g2, , drop = FALSE])
  data.frame(unit = b$u2[[fit$spec$data$id2]][b$g2], fitted = fitted, residual = b$y - fitted)
}

#' Level-1 residual graphs (HLM's "Graph Equations")
#'
#' @param fit fitted two-level linear model.
#' @param type "box" (box-and-whisker plots of the level-1 residuals by unit)
#'   or "predicted" (level-1 residuals against the predicted values).
#' @param units,n units to show in the box plots.
#' @param plot draw the graph (TRUE) or only return the data.
#' @details Residuals are y minus the fitted value from the fixed effects and
#'   the unit's empirical Bayes residuals.
#' @export
plot_residuals <- function(fit, type = c("box", "predicted"), units = NULL, n = 30, plot = TRUE) {
  type <- match.arg(type); r <- .l1_resid(fit)
  if (type == "box") {
    us <- .pick_units(r$unit, units, n); r <- r[r$unit %in% us, , drop = FALSE]
    if (plot) { graphics::boxplot(r$residual ~ factor(r$unit, levels = us), xlab = fit$spec$data$id2, ylab = "level-1 residual", las = 2, cex.axis = 0.7, main = "Level-1 residuals by unit")
      graphics::abline(h = 0, lty = 2) }
  } else if (plot) {
    graphics::plot(r$fitted, r$residual, pch = 16, cex = 0.5, xlab = "predicted value", ylab = "level-1 residual", main = "Level-1 residual vs. predicted value")
    graphics::abline(h = 0, lty = 2); graphics::lines(stats::lowess(r$fitted, r$residual), col = 2)
  }
  invisible(r)
}

#' EB and OLS coefficients with 95\% confidence intervals, by unit
#'
#' HLM's "Level-2 (Level-3) EB/OLS coefficient confidence intervals" graph.
#' @param fit fitted two- or three-level linear model.
#' @param coef the random coefficient: "intercept" or a level-1 predictor (two
#'   levels); for three levels, "intercept" or "x" for a level-1 coefficient's
#'   level-2 intercept (the coefficient random over level-3 units).
#' @param level 2 or 3.
#' @param units,n units to show (default: `n` spread over the file).
#' @param sort "id", "eb" or "ols".
#' @param plot draw the graph (TRUE) or only return the data.
#' @details Level 2: EB = the unit's empirical Bayes coefficient (fitted value
#'   plus EB residual) +- 1.96 sqrt(PV); OLS = the unit's own OLS estimate +- 1.96
#'   SE (units without enough data get no OLS interval). Level 3 (three-level
#'   models): EB coefficients +- 1.96 sqrt(PV), and the school's GLS estimate.
#' @export
plot_coef_ci <- function(fit, coef = "intercept", level = 2, units = NULL, n = 30, sort = c("id", "eb", "ols"), plot = TRUE) {
  sort <- match.arg(sort); key <- if (tolower(coef) %in% c("intercept", "intrcpt1")) "INTRCPT" else toupper(coef)
  if (inherits(fit, "hmlm_fit")) {
    # HMLM2's residual file is for the level-3 units: their EB coefficients (as fitted, not
    # HMLM2 8.2's file, which has 0 in its EC columns); two-level HMLM writes none
    r <- stats::residuals(fit, compat = FALSE)
    if (level != 3) stop("HMLM2's residual file is for the level-3 units: graph the level-3 coefficients (level 3)")
    p <- match(key, c("INTRCPT", toupper(fit$spec$l1$var))) - 1
    if (is.na(p)) stop("'", coef, "' is not a level-1 coefficient")
    a <- match(paste0(key, "/INTRCPT"), colnames(fit$build$Z3))
    if (is.na(a)) stop("'", coef, "' has no random level-3 intercept")
    pvn <- paste0("PV", a - 1, a - 1)
    out <- data.frame(unit = r$L3ID, eb = r[[paste0("EC", p, "0")]], eb_se = sqrt(r[[pvn]]), ols = NA_real_, ols_se = NA_real_)
  } else if (level == 2 && fit$spec$levels == 2) {
    b <- fit$build; r <- residuals(fit); k <- match(key, colnames(b$Z2)); if (is.na(k)) stop("'", coef, "' is not a random coefficient")
    nm <- if (key == "INTRCPT") "INTRCPT1" else key
    # the coefficient's place among the file's EB columns (a FIRC file has the fixed intercept's first)
    kf <- match(paste0("EB", nm), grep("^EB", names(r), value = TRUE))
    u <- fit$unit_ols; pvn <- paste0("PV", kf - 1, kf - 1)
    out <- data.frame(unit = r$L2ID, eb = r[[paste0("EC", nm)]], eb_se = sqrt(r[[pvn]]), ols = ifelse(u$suff, u$beta[, k], NA), ols_se = ifelse(u$suff, sqrt(u$Vdiag[, k]), NA))
  } else if (fit$spec$levels == 3) {
    r <- residuals3(fit)
    if (level == 2) {
      b <- fit$build; k <- match(key, colnames(b$Z2)); if (is.na(k)) stop("'", coef, "' is not random at level 2")
      nm <- if (key == "INTRCPT") "INTRCPT1" else key; L <- r$level2
      out <- data.frame(unit = L$L2ID, eb = L[[paste0("EC", nm)]], eb_se = sqrt(L[[paste0("PV2", k - 1, k - 1)]]), ols = L[[paste0("OL", nm)]] + L[[paste0("FV", nm)]], ols_se = NA)
    } else {
      # the coefficient's level-3 intercept (beta_p0); its code is p0 in the files' names
      L <- r$level3; p <- match(key, c("INTRCPT", toupper(fit$spec$l1$var))) - 1
      if (is.na(p)) stop("'", coef, "' is not a level-1 coefficient")
      code <- paste0(p, "0"); pvn <- paste0("PV3", code, code)
      if (is.null(L[[pvn]])) stop("'", coef, "' has no random level-3 intercept")
      ec <- paste0("EC", code)
      out <- data.frame(unit = L$L3ID, eb = L[[ec]], eb_se = sqrt(L[[pvn]]), ols = L[[paste0("OL", code)]] + L[[paste0("FV", code)]], ols_se = NA)
    }
  } else stop("level must be 2 (or 3 for three-level models)")
  out$eb_lo <- out$eb - 1.96 * out$eb_se; out$eb_hi <- out$eb + 1.96 * out$eb_se
  out$ols_lo <- out$ols - 1.96 * out$ols_se; out$ols_hi <- out$ols + 1.96 * out$ols_se
  us <- .pick_units(out$unit, units, n); out <- out[match(us, out$unit), , drop = FALSE]
  if (sort != "id") out <- out[order(out[[sort]]), , drop = FALSE]
  if (plot) {
    m <- nrow(out); yy <- seq_len(m)
    xl <- range(c(out$eb_lo, out$eb_hi, out$ols, out$ols_lo, out$ols_hi), na.rm = TRUE)
    graphics::plot(out$eb, yy, xlim = xl, yaxt = "n", pch = 16, xlab = coef, ylab = "", main = paste0("Level-", level, " EB and OLS coefficients (95% intervals)"))
    graphics::axis(2, at = yy, labels = out$unit, las = 1, cex.axis = 0.6)
    graphics::segments(out$eb_lo, yy, out$eb_hi, yy)
    ok <- !is.na(out$ols); graphics::points(out$ols[ok], yy[ok] + 0.25, pch = 1, col = 2)
    ok2 <- ok & !is.na(out$ols_se); graphics::segments(out$ols_lo[ok2], yy[ok2] + 0.25, out$ols_hi[ok2], yy[ok2] + 0.25, col = 2, lty = 2)
    graphics::legend("bottomright", legend = c("EB", if (level == 2 && fit$spec$levels == 2) "OLS" else "OLS/GLS estimate"), pch = c(16, 1), col = 1:2, bty = "n", cex = 0.8)
  }
  invisible(out)
}
