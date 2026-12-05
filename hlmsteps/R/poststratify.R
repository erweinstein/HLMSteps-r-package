# Multilevel regression and poststratification (MRP; Park, Gelman & Bafumi, 2004; Gelman &
# Little, 1997): a two-level model's prediction for each cell of a population table
# (each combination of the level-1 predictors' values within each level-2 unit, with its
# population count), weighted up to each unit. The prediction for a cell in a sampled unit
# uses the unit's EB coefficients (the residual file's EC columns); a unit with no sample
# gets its level-2 model's fitted values (its random effects at zero). HLMSteps' built-in
# engine computes the same table from the same residual file.

.ps_link <- function(family) switch(.or(family, "normal"),
  normal = list(inv = identity, d = function(e) rep(1, length(e)), scale = "identity"),
  bernoulli = , binomial = list(inv = stats::plogis, d = function(e) stats::plogis(e) * (1 - stats::plogis(e)), scale = "logit"),
  poisson = list(inv = exp, d = exp, scale = "log"),
  stop("poststratification is for linear, Bernoulli, binomial and Poisson outcomes", call. = FALSE))

#' Multilevel regression and poststratification (MRP)
#'
#' Estimates for each level-2 unit (a state, a district, a school) of the population mean
#' of the outcome (or the proportion, or the rate), from a two-level model fitted to a
#' sample and a table of the population's cells: each row a level-2 unit and a
#' combination of the level-1 predictors' values, with its population count (Park,
#' Gelman & Bafumi, 2004). Each cell's prediction is the unit's EB coefficients (fitted
#' value plus random effect) times the cell's predictor values, through the link's
#' inverse; the unit's estimate is the count-weighted mean of its cells. Units in the
#' table but not in the sample get their level-2 model's fitted values, so their level-2
#' predictors must be in the table too (uncentered). The level-1 predictors must be
#' uncentered (dummy codes, typically), since the cells hold their raw values.
#'
#' The standard errors are approximate (the delta method, with each unit's EB
#' coefficients' posterior covariance from the residual file, PVC where it has it and PV
#' otherwise, and the fixed effects' covariance for coefficients that aren't random,
#' taken as independent); the intervals are formed on the link's scale. A Bayesian fit
#' would give the full posterior.
#'
#' @param fit a two-level fit from [run_model()] (linear, or Bernoulli, binomial or
#'   Poisson by PQL).
#' @param cells a data frame: the level-2 unit's ID, the model's level-1 predictors, the
#'   population count, and for units not in the sample the level-2 predictors.
#' @param unit the name of the unit ID column in `cells` (default: the data's level-2 ID).
#' @param count the name of the population count column.
#' @param conf confidence level.
#' @return A data frame with one row per unit: `unit`, `population` (the count), `n` (the
#'   sample size), `sample_mean` (the outcome's mean in the sample), `estimate`, `se`,
#'   `lower`, `upper` and `sampled`; with attribute `overall`, the population estimate
#'   over all the units.
#' @references
#' Park, D. K., Gelman, A., & Bafumi, J. (2004). Bayesian multilevel estimation with
#' poststratification: State-level estimates from national polls. Political Analysis,
#' 12(4), 375-385.
#' @export
poststratify <- function(fit, cells, unit = NULL, count = "N", conf = 0.95) {
  if (!inherits(fit, "hlm_fit") || fit$spec$levels != 2 || inherits(fit, c("hlm4_fit", "hlm_crossed_fit")) ||
      !is.null(fit$spec$settings$hmlm) || !is.null(fit$spec$settings$mhlm) || !is.null(fit$spec$settings$bayes))
    stop("poststratification is for two-level models", call. = FALSE)
  lk <- .ps_link(fit$spec$settings$family)
  if (!is.data.frame(cells) || !nrow(cells)) stop("cells must be a data frame of population cells", call. = FALSE)
  spec <- fit$spec; D <- spec$data; id2 <- D$id2
  col <- function(nm, what) { k <- match(tolower(nm), tolower(names(cells))); if (is.na(k)) stop("the cells have no column ", nm, " (", what, ")", call. = FALSE); names(cells)[k] }
  ucol <- col(.or(unit, id2), "the unit ID"); ncol_ <- col(count, "the population count")
  if (any(spec$l1$center != "none")) stop("poststratification needs the level-1 predictors uncentered (the cells hold their raw values)", call. = FALSE)
  l1 <- toupper(spec$l1$var)
  xcols <- vapply(spec$l1$var, function(v) col(v, "a level-1 predictor"), "")
  N <- suppressWarnings(as.numeric(cells[[ncol_]]))
  if (anyNA(N) || any(N < 0)) stop("the population counts must be numbers, 0 or more", call. = FALSE)
  X <- vapply(xcols, function(v) suppressWarnings(as.numeric(cells[[v]])), numeric(nrow(cells)))
  if (!is.matrix(X)) X <- matrix(X, nrow = nrow(cells))
  if (anyNA(X)) stop("the cells' level-1 predictors must be numbers", call. = FALSE)
  r <- residuals(fit); b <- fit$build; st <- b$st
  coefs <- unique(st$l1); rand <- colnames(b$Z2)
  nm <- ifelse(coefs == "INTRCPT", "INTRCPT1", coefs)
  pix <- .pv_index(spec, rand)
  pfx <- if (any(grepl("^PVC", names(r)))) "PVC" else "PV"
  pvm <- function(row) {
    m <- matrix(0, length(rand), length(rand))
    for (a in seq_along(rand)) for (bb in seq_along(rand)) {
      i <- max(pix[a], pix[bb]); j <- min(pix[a], pix[bb]); m[a, bb] <- r[[paste0(pfx, i, j)]][row]
    }
    m
  }
  ids <- as.character(r$L2ID); key <- function(v) { v <- trimws(as.character(v)); n <- suppressWarnings(as.numeric(v)); ifelse(is.na(n), v, sprintf("%.15g", n)) }
  cu <- key(cells[[ucol]]); rk <- key(ids)
  G <- fit$gamma; V <- fit$vcov
  # the outcome's sample mean in each unit
  ybar <- tapply(b$y, b$g2, mean); nj <- tabulate(b$g2, max(b$g2))
  units <- unique(cu); z <- stats::qnorm(1 - (1 - conf) / 2)
  # level-2 predictors for units not in the sample (uncentered only)
  l2v <- unique(st$l2[st$l2 != "INTRCPT"])
  out <- lapply(units, function(uu) {
    i <- which(cu == uu); w <- N[i] / sum(N[i]); row <- match(uu, rk)
    if (!is.na(row)) {
      beta <- vapply(nm, function(k) r[[paste0("EC", k)]][row], 0)
      eta <- beta[1] + drop(X[i, , drop = FALSE] %*% beta[-1])
      dmu <- w * lk$d(eta); dk <- c(sum(dmu), colSums(X[i, , drop = FALSE] * dmu))
      # random coefficients: the posterior covariance; fixed ones: their fitted values' variance
      ri <- match(rand, coefs); v <- drop(t(dk[ri]) %*% pvm(row) %*% dk[ri])
      a <- numeric(length(G))
      for (k in setdiff(seq_along(coefs), ri)) { g <- which(st$l1 == coefs[k]); a[g] <- a[g] + dk[k] * b$W2[[coefs[k]]][row, ] }
      v <- v + drop(t(a) %*% V %*% a); samp <- TRUE; n <- nj[row]; ym <- unname(ybar[row])
    } else {
      if (length(l2v) && any(unlist(lapply(spec$l2, `[[`, "center")) != "none"))
        stop("unit ", uu, " isn't in the sample, and its level-2 model's predictors are centered: use uncentered level-2 predictors", call. = FALSE)
      wv <- vapply(l2v, function(v) { k <- col(v, paste("a level-2 predictor, for units not in the sample such as", uu)); x <- suppressWarnings(as.numeric(cells[[k]][i[1]])); if (is.na(x)) stop("the cells' level-2 predictor ", v, " is missing for unit ", uu, call. = FALSE); x }, 0)
      wg <- ifelse(st$l2 == "INTRCPT", 1, wv[match(st$l2, l2v)])
      beta <- vapply(coefs, function(k) sum(G[st$l1 == k] * wg[st$l1 == k]), 0)
      eta <- beta[1] + drop(X[i, , drop = FALSE] %*% beta[-1])
      dmu <- w * lk$d(eta); dk <- c(sum(dmu), colSums(X[i, , drop = FALSE] * dmu))
      a <- dk[match(st$l1, coefs)] * wg; ri <- match(rand, coefs)
      v <- drop(t(a) %*% V %*% a) + drop(t(dk[ri]) %*% fit$tau2 %*% dk[ri]); samp <- FALSE; n <- 0L; ym <- NA_real_
    }
    est <- sum(w * lk$inv(eta)); se <- sqrt(max(v, 0))
    ci <- switch(lk$scale, identity = est + c(-1, 1) * z * se,
                 logit = { s <- se / (est * (1 - est)); stats::plogis(stats::qlogis(est) + c(-1, 1) * z * s) },
                 log = { s <- se / est; exp(log(est) + c(-1, 1) * z * s) })
    data.frame(unit = cells[[ucol]][i[1]], population = sum(N[i]), n = n, sample_mean = ym, estimate = est, se = se,
               lower = ci[1], upper = ci[2], sampled = samp, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, out)
  structure(out, overall = sum(out$population * out$estimate) / sum(out$population), conf = conf, class = c("hlm_poststrat", "data.frame"))
}

#' @export
print.hlm_poststrat <- function(x, ...) {
  cat("Multilevel regression and poststratification: ", nrow(x), " units, population ", format(sum(x$population), big.mark = ","), "\n", sep = "")
  y <- as.data.frame(unclass(x)); attr(y, "overall") <- NULL; attr(y, "conf") <- NULL
  print(y, digits = 4, row.names = FALSE)
  cat("Overall (population-weighted): ", formatC(attr(x, "overall"), format = "f", digits = 4), "\n", sep = "")
  cat("SEs by the delta method (approximate); ", round(100 * attr(x, "conf")), "% intervals on the link's scale\n", sep = "")
  invisible(x)
}
