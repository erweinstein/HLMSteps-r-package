# Level-2 model graphs (HLM's "Graph Equations > Level-2 equation graphing"):
# the fitted combined model (fixed part) as a function of one level-1
# predictor, for chosen values of higher-level predictors.

#' Predicted values from the fixed part of the model
#'
#' @param fit fitted model.
#' @param newdata data frame of predictor values in their original (uncentered)
#'   units. Variables not given are set to their centering value (0 if
#'   uncentered, their mean if grand-mean centered); group-mean-centered
#'   level-1 predictors are given as deviations from the group mean.
#' @return the fixed-part prediction (for Bernoulli models, on the logit scale
#'   and as a probability).
#' @export
predict_fixed <- function(fit, newdata) {
  # (an ordinal or multinomial fit's fixed effects are on the logits of several categories;
  # until Dec 2 this gave a line on no scale at all)
  if (inherits(fit, "hlm_cat_fit")) stop("residual files and graphs are available for linear, Bernoulli, binomial and Poisson outcomes")
  if (inherits(fit, "hlm4_fit")) return(.predict_fixed4(fit, newdata))
  spec <- .centering_as_fitted(fit$spec); b <- fit$build; st <- b$st; three <- spec$levels == 3
  nd <- as.data.frame(newdata); n <- nrow(nd)
  val1 <- function(v, center) {
    if (center == "group") return(if (v %in% names(nd)) nd[[v]] else rep(0, n))
    m <- if (center == "grand") mean(b$d[[v]]) else 0
    if (v %in% names(nd)) nd[[v]] - m else rep(if (center == "grand") 0 else 0, n)
  }
  u2 <- b$u2; u3 <- b$u3
  val2 <- function(v, center) {
    m <- if (center == "grand") mean(u2[[v]]) else 0
    if (v %in% names(nd)) nd[[v]] - m else rep(0, n)
  }
  val3 <- function(v, center) {
    m <- if (center == "grand") mean(u3[[v]]) else 0
    if (v %in% names(nd)) nd[[v]] - m else rep(0, n)
  }
  eta <- numeric(n)
  for (k in seq_len(nrow(st))) {
    key <- st$l1[k]
    x <- if (key == "INTRCPT") rep(1, n) else { i <- match(key, toupper(spec$l1$var)); val1(spec$l1$var[i], spec$l1$center[i]) }
    eq2 <- spec$l2[[key]]
    if (st$q[k] > 0) { v <- eq2$preds[st$q[k]]; x <- x * val2(v, eq2$center[[v]]) }
    if (three && st$s[k] > 0) { eq3 <- spec$l3[[paste0(key, "/", st$l2[k])]]; w <- eq3$preds[st$s[k]]; x <- x * val3(w, eq3$center[[w]]) }
    eta <- eta + fit$gamma[k] * x
  }
  if (identical(fit$family, "poisson")) data.frame(nd, log_rate = eta, rate = exp(eta))
  else if (isTRUE(fit$family %in% c("bernoulli", "binomial"))) data.frame(nd, logit = eta, probability = stats::plogis(eta))
  else data.frame(nd, predicted = eta)
}

# predict_fixed() for four-level models: every fixed effect's predictors at each level,
# centered as fitted (grand means over the units of the predictor's level), unlisted
# predictors at 0. (Until Dec 2 four-level fits went through the two-level code, which
# counted each level-3 and level-4 predictor's effect as if the predictor were 1.)
.predict_fixed4 <- function(fit, newdata) {
  spec <- fit$spec; b <- fit$build; st <- b$st
  nd <- as.data.frame(newdata); n <- nrow(nd)
  val <- function(v, center, g) {
    if (!(v %in% names(nd))) return(rep(0, n))
    m <- if (identical(center, "grand")) mean(b$d[[v]][!duplicated(g)]) else 0
    nd[[v]] - m
  }
  term <- function(eq, k, g) { v <- eq$preds[k]; val(v, eq$center[[v]], g) }
  eta <- numeric(n)
  for (k in seq_len(nrow(st))) {
    key <- st$l1[k]
    x <- if (key == "INTRCPT") rep(1, n) else { i <- match(key, toupper(spec$l1$var)); val(spec$l1$var[i], spec$l1$center[i], seq_len(nrow(b$d))) }
    if (st$q[k] > 0) x <- x * term(spec$l2[[key]], st$q[k], b$g2)
    if (st$s[k] > 0) x <- x * term(spec$l3[[st$k3[k]]], st$s[k], b$g3)
    if (st$t[k] > 0) x <- x * term(spec$l4[[st$k4[k]]], st$t[k], b$g4)
    eta <- eta + fit$gamma[k] * x
  }
  if (identical(fit$family, "poisson")) data.frame(nd, log_rate = eta, rate = exp(eta))
  else if (isTRUE(fit$family %in% c("bernoulli", "binomial"))) data.frame(nd, logit = eta, probability = stats::plogis(eta))
  else data.frame(nd, predicted = eta)
}

# The level-2 centering the fit used: under HLM's conventions (compat = TRUE), a level-2
# variable centered in one equation of a two-level model is centered in all (see .build())
.centering_as_fitted <- function(spec) {
  if (!isTRUE(spec$settings$compat) || !identical(spec$levels, 2)) return(spec)
  cv <- unlist(lapply(spec$l2, function(eq) unname(eq$center))); vn <- unlist(lapply(spec$l2, function(eq) names(eq$center)))
  mixed <- unique(vn[vn %in% vn[cv != "none"] & cv == "none"])
  for (k in names(spec$l2)) for (v in intersect(mixed, spec$l2[[k]]$preds)) spec$l2[[k]]$center[[v]] <- "grand"
  spec
}

#' Level-2 model graph
#'
#' Plots the fitted combined model against one level-1 predictor for
#' chosen values of level-2 (or level-3) predictors, e.g. their 25th and 75th
#' percentiles, as HLM's level-2 equation graphs do.
#' @param fit fitted model.
#' @param x level-1 predictor for the horizontal axis.
#' @param at named list of values for higher-level predictors; one line is
#'   drawn for each combination. Use "quartiles" for a variable's 25th and
#'   75th percentiles (over the level-2 units).
#' @param also named list of functions giving other level-1 predictors from
#'   `x`, e.g. list(age19sq = function(a) a^2) for a quadratic term.
#' @param range range of `x` (default: its observed range; for a group-mean-centered
#'   predictor, the range of its deviations from the unit means).
#' @param n number of points along `x`.
#' @param plot draw the graph (TRUE) or only return the predictions.
#' @export
plot_level2 <- function(fit, x, at = list(), also = list(), range = NULL, n = 50, plot = TRUE) {
  b <- fit$build
  if (is.null(range)) {
    # a group-mean-centered predictor is graphed as deviations from the unit's mean
    cen <- fit$spec$l1$center[match(x, fit$spec$l1$var)]
    xv <- b$d[[x]]
    if (identical(cen, "group")) xv <- xv - stats::ave(xv, b$d[[fit$spec$data$id2]])
    range <- base::range(xv)
  }
  xs <- seq(range[1], range[2], length.out = n)
  at <- lapply(names(at), function(v) {
    a <- at[[v]]
    if (identical(a, "quartiles")) {
      # (over the level-2 units; a higher-level variable at each one's unit)
      src <- if (inherits(fit, "hlm4_fit")) b$d[[v]][!duplicated(b$g2)] else if (v %in% names(b$u2)) b$u2[[v]] else b$u3[[v]]
      stats::quantile(src, c(0.25, 0.75), names = FALSE)
    } else a
  }) |> stats::setNames(names(at))
  grid <- if (length(at)) expand.grid(at) else data.frame(.one = 1)
  out <- list()
  for (g in seq_len(nrow(grid))) {
    nd <- data.frame(xs); names(nd) <- x
    for (v in names(also)) nd[[v]] <- also[[v]](xs)
    for (v in names(at)) nd[[v]] <- grid[[v]][g]
    pr <- predict_fixed(fit, nd)
    pr$line <- if (length(at)) paste(paste0(toupper(names(at)), " = ", signif(unlist(grid[g, , drop = FALSE]), 4)), collapse = ", ") else "fitted"
    out[[g]] <- pr
  }
  res <- do.call(rbind, out)
  if (plot) {
    yv <- if ("probability" %in% names(res)) res$probability else res$predicted
    lines_ <- unique(res$line)
    graphics::plot(range, base::range(yv), type = "n", xlab = toupper(x),
                   ylab = if ("probability" %in% names(res)) paste("Prob(", toupper(fit$spec$outcome), "= 1)") else toupper(fit$spec$outcome))
    for (i in seq_along(lines_)) { r <- res[res$line == lines_[i], ]; graphics::lines(r[[x]], if ("probability" %in% names(r)) r$probability else r$predicted, lty = i, lwd = 2) }
    if (length(lines_) > 1) graphics::legend("topleft", legend = lines_, lty = seq_along(lines_), lwd = 2, bty = "n")
  }
  invisible(res)
}

#' Level-1 model graph: fitted trajectories for individual units
#'
#' Draws each selected level-2 unit's fitted line, using its empirical Bayes
#' coefficients (fitted value from the level-2 equation plus the EB residual
#' for random coefficients), with the unit's observed data as points. This is
#' HLM's "level-1 equation graphing" based on EB estimates.
#' @param fit fitted two-level linear model.
#' @param x level-1 predictor for the horizontal axis.
#' @param units level-2 unit IDs to draw (default: up to 12 units at random).
#' @param also named list of functions giving other level-1 predictors from `x`
#'   (e.g. a squared term).
#' @param points add the observed outcomes.
#' @param plot draw the graph (TRUE) or only return the fitted values.
#' @export
plot_level1 <- function(fit, x, units = NULL, also = list(), points = TRUE, plot = TRUE) {
  if (fit$spec$levels != 2) stop("for two-level models")
  b <- fit$build; spec <- fit$spec; st <- b$st; id <- spec$data$id2
  ids <- b$u2[[id]]
  if (is.null(units)) units <- if (length(ids) > 12) sample(ids, 12) else ids
  rand <- colnames(b$Z2); r2 <- residuals(fit)
  P <- .P(spec)
  xs <- seq(min(b$d[[x]]), max(b$d[[x]]), length.out = 50)
  out <- list()
  for (u in units) {
    j <- match(u, ids)
    coef <- vapply(P, function(p) {
      cols <- st$l1 == p
      v <- sum(b$W2[[p]][j, ] * fit$gamma[cols])
      if (p %in% rand) v <- v + r2[j, paste0("EB", if (p == "INTRCPT") "INTRCPT1" else p)]
      # FIRC: the unit's own (fixed) intercept, as its residual file gives it
      if (isTRUE(b$firc) && p == "INTRCPT") v <- v + r2[j, "EBINTRCPT1"]
      v
    }, 1)
    # (a FIRC build's g2 numbers the projected records, n_j - 1 per unit; b$d keeps the original ones)
    rows <- if (isTRUE(b$firc)) b$d[[id]] == u else b$g2 == j
    nd <- data.frame(xs); names(nd) <- x
    for (v in names(also)) nd[[v]] <- also[[v]](xs)
    yhat <- if ("INTRCPT" %in% P) coef[["INTRCPT"]] else 0
    for (i in seq_len(nrow(spec$l1))) {
      v <- spec$l1$var[i]; val <- if (v %in% names(nd)) nd[[v]] else 0
      m <- switch(spec$l1$center[i], none = 0, grand = mean(b$d[[v]]), group = mean(b$d[[v]][rows]))
      yhat <- yhat + coef[[toupper(v)]] * (val - m)
    }
    out[[length(out) + 1]] <- data.frame(unit = u, x = xs, fitted = yhat)
  }
  res <- do.call(rbind, out); names(res)[2] <- x
  if (plot) {
    obs <- b$d[b$d[[id]] %in% units, ]
    graphics::plot(range(res[[x]]), range(c(res$fitted, if (points) obs[[spec$outcome]])), type = "n",
                   xlab = toupper(x), ylab = toupper(spec$outcome))
    for (k in seq_along(units)) {
      r <- res[res$unit == units[k], ]; graphics::lines(r[[x]], r$fitted, col = k, lwd = 2)
      if (points) { o <- obs[obs[[id]] == units[k], ]; graphics::points(o[[x]], o[[spec$outcome]], col = k, pch = 16) }
    }
  }
  invisible(res)
}
