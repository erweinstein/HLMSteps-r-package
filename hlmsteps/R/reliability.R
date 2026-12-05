# Confidence bounds and power for the reliability of a setting-level measure
# (Shin & Raudenbush, 2012): K raters rate each of J settings (e.g. classrooms) on n items,
# in B blocks, each with its own J settings and K raters.
#
#   Y_ijkb = mu + gamma_b + alpha_jb + beta_kb + (alpha beta)_jkb + e_ijkb
#   lambda(n, K) = s2_alpha / (s2_alpha + s2_alphabeta / K + s2 / (n K))           (2)
#   (1 - lambda) / (1 - lambda_hat) ~ F((J - 1) B, (J - 1)(K - 1) B),
#   with 1 - lambda_hat = MSAB / MSA                                                (18)

.rel_lambda <- function(sa2, sab2, s2, n, K) sa2 / (sa2 + sab2 / K + s2 / (n * K))

.rel_df <- function(J, K, B) c((J - 1) * B, (J - 1) * (K - 1) * B)

# the (1 - alpha) interval for lambda given 1 - lambda_hat (Theorem 3.2)
.rel_ci <- function(unrel, df, alpha)
  c(1 - unrel * stats::qf(1 - alpha / 2, df[1], df[2]), 1 - unrel * stats::qf(alpha / 2, df[1], df[2]))

# power of the one-sided test of lambda = lambda0 against lambda1 > lambda0 (Theorem 3.1)
.rel_power <- function(lambda1, lambda0, df, alpha)
  stats::pf(stats::qf(1 - alpha, df[1], df[2]) * (1 - lambda1) / (1 - lambda0), df[1], df[2], lower.tail = FALSE)

# the reliability the test detects with the given power (19)
.rel_effective <- function(lambda0, df, alpha, power)
  1 - stats::qf(1 - power, df[1], df[2]) * (1 - lambda0) / stats::qf(1 - alpha, df[1], df[2])

# the expected interval (22): E(MSAB/MSA) = df1 (1 - lambda) / (df1 - 2)
.rel_eci <- function(lambda1, df, alpha) {
  if (df[1] <= 2) return(c(NA_real_, NA_real_))
  .rel_ci(df[1] * (1 - lambda1) / (df[1] - 2), df, alpha)
}

.rel_check <- function(x, nm, int = FALSE, lo = 0, strict = TRUE) {
  if (length(x) != 1 || !is.numeric(x) || !is.finite(x) || (if (strict) x <= lo else x < lo) || (int && x != round(x)))
    stop(nm, " must be ", if (int) "a whole number " else "a number ", if (strict) "above " else "at least ", lo, call. = FALSE)
  x
}

#' Reliability, its expected confidence interval and power for a study design
#'
#' Shin and Raudenbush's (2012) planning results for a setting-level measure (e.g. the
#' quality of teaching in a classroom) made by averaging \code{n} items over \code{K}
#' raters: the reliability (their Equation 2), the power of the one-sided test that the
#' reliability exceeds a minimum \code{lambda0} (Theorem 3.1), the reliability that test
#' detects with the power asked for (Equation 19), and the expected confidence interval
#' for the reliability (Equation 22).
#'
#' The interval and the test come from a study with \code{J} settings in each of
#' \code{B} blocks and \code{K_test} raters per block (by default the \code{K} raters
#' of the design): the design itself (their Section 3) or a G study planned or
#' already run (their Section 4, with \code{K_test} its raters per block).
#'
#' @param sa2,sab2,s2 the variance components: settings (\eqn{\sigma^2_\alpha}),
#'   settings by raters (\eqn{\sigma^2_{\alpha\beta}}) and items within ratings
#'   (\eqn{\sigma^2}). The raters' and blocks' variances don't enter the reliability.
#' @param n,K items per rating and raters per setting.
#' @param J,B settings per block and blocks in the study the interval and test come from.
#' @param K_test raters per block in that study (default \code{K}).
#' @param lambda0 the minimum reliability to test against.
#' @param alpha the level of the one-sided test.
#' @param conf the confidence level of the (two-sided) interval.
#' @param power the power for the detectable reliability, and, when one of \code{n},
#'   \code{K}, \code{J} or \code{B} is \code{NULL}, the power to reach: that size is
#'   then the smallest that reaches it.
#' @return An object of class \code{hlm_reliability_plan}.
#' @references Shin, Y., & Raudenbush, S. W. (2012). Confidence bounds and power for the
#'   reliability of observational measures on the quality of a social setting.
#'   Psychometrika, 77(3), 543-560.
#' @export
reliability_plan <- function(sa2, sab2, s2, n, K, J, B = 1, K_test = NULL, lambda0 = 0.5,
                             alpha = 0.05, conf = 0.95, power = 0.8) {
  .rel_check(sa2, "sa2"); .rel_check(sab2, "sab2", strict = FALSE); .rel_check(s2, "s2", strict = FALSE)
  if (!is.numeric(lambda0) || length(lambda0) != 1 || lambda0 < 0 || lambda0 >= 1) stop("lambda0 must be at least 0 and below 1", call. = FALSE)
  if (!is.numeric(alpha) || alpha <= 0 || alpha >= 0.5) stop("alpha must be between 0 and 0.5", call. = FALSE)
  if (!is.numeric(conf) || conf <= 0.5 || conf >= 1) stop("conf must be between 0.5 and 1", call. = FALSE)
  if (!is.numeric(power) || power <= 0 || power >= 1) stop("power must be between 0 and 1", call. = FALSE)
  sz <- list(n = if (missing(n)) NULL else n, K = if (missing(K)) NULL else K, J = if (missing(J)) NULL else J, B = B)
  unk <- names(sz)[vapply(sz, is.null, TRUE)]
  if (length(unk) > 1) stop("give all but one of n, K, J and B (unknown now: ", paste(unk, collapse = ", "), ")", call. = FALSE)
  lo <- c(n = 1, K = 1, J = 3, B = 1)
  for (s in setdiff(names(sz), unk)) .rel_check(sz[[s]], s, int = TRUE, lo = lo[[s]], strict = FALSE)
  if (!is.null(K_test)) .rel_check(K_test, "K_test", int = TRUE, lo = 2, strict = FALSE)
  at <- function(z) {
    Kt <- if (is.null(K_test)) z$K else K_test
    if (Kt < 2) stop("the test needs at least 2 raters per block", call. = FALSE)
    df <- .rel_df(z$J, Kt, z$B)
    l1 <- .rel_lambda(sa2, sab2, s2, z$n, z$K)
    list(lambda = l1, df = df, K_test = Kt, power = .rel_power(l1, lambda0, df, alpha))
  }
  solved <- "power"
  if (length(unk)) {
    s <- unk; solved <- s
    f <- function(v) { z <- sz; z[[s]] <- v; at(z)$power }
    # the power rises with each size; search by doubling, then bisect on the integers
    hi <- lo[[s]]; cap <- 1e6
    while (f(hi) < power) { if (hi >= cap) stop("no ", s, " up to 1,000,000 reaches power ", power,
      if (s == "n") paste0(" (with K = ", sz$K, " raters the reliability can't pass ", formatC(.rel_lambda(sa2, sab2, 0, 1, sz$K), format = "f", digits = 3), ")") else "", call. = FALSE)
      hi <- min(cap, hi * 2) }
    a <- lo[[s]]
    if (f(a) < power) { while (hi - a > 1) { m <- (a + hi) %/% 2; if (f(m) >= power) hi <- m else a <- m }; a <- hi }
    sz[[s]] <- a
  }
  r <- at(sz)
  out <- c(sz, list(sa2 = sa2, sab2 = sab2, s2 = s2, K_test = r$K_test, lambda0 = lambda0, alpha = alpha, conf = conf,
         target = power, lambda = r$lambda, df1 = r$df[1], df2 = r$df[2], power = r$power,
         detectable = .rel_effective(lambda0, r$df, alpha, power),
         expected_ci = .rel_eci(r$lambda, r$df, 1 - conf), solved = solved))
  structure(out, class = "hlm_reliability_plan")
}

#' @export
print.hlm_reliability_plan <- function(x, ...) {
  G <- if (isTRUE(getOption("hlmsteps.ascii"))) list(s = "sigma", l = "lambda", a = "alpha", ab = "alpha*beta", sq = "^2")
       else list(s = "\u03c3", l = "\u03bb", a = "\u03b1", ab = "\u03b1\u03b2", sq = "\u00b2")
  f3 <- function(v) formatC(v, format = "f", digits = 3)
  cat("Reliability of a setting-level measure: planning (Shin & Raudenbush, 2012)\n\n")
  cat("  Variance components: settings ", G$s, G$sq, G$a, " = ", format(x$sa2), ", settings by raters ", G$s, G$sq, G$ab,
      " = ", format(x$sab2), ", items ", G$s, G$sq, " = ", format(x$s2), "\n", sep = "")
  cat("  Measure: n = ", x$n, " items per rating, K = ", x$K, " raters per setting\n", sep = "")
  cat("  Study for the interval and test: J = ", x$J, " settings in each of B = ", x$B, " blocks, ", x$K_test,
      " raters per block\n\n", sep = "")
  cat("  Reliability ", G$l, "(n, K) = ", f3(x$lambda), "\n", sep = "")
  ci <- x$expected_ci
  if (all(is.finite(ci))) cat("  Expected ", format(100 * x$conf), "% confidence interval: ", f3(ci[1]), " to ", f3(ci[2]), "\n", sep = "")
  else cat("  Expected confidence interval: needs (J - 1) B above 2\n")
  cat("  Test of ", G$l, " = ", f3(x$lambda0), " against ", G$l, " > ", f3(x$lambda0), " at ", format(x$alpha), ": F(", x$df1, ", ", x$df2, ")\n", sep = "")
  cat("  Power = ", f3(x$power), "\n", sep = "")
  cat("  Reliability detectable with power ", formatC(x$target, format = "f", digits = 2), " = ", f3(x$detectable), "\n", sep = "")
  if (x$solved != "power") cat("  (", x$solved, ", the smallest value that gives the power asked for)\n", sep = "")
  invisible(x)
}

#' Reliability of a setting-level measure from a G study
#'
#' The analysis of variance of a balanced G study in which raters rate settings (e.g.
#' classrooms) on items, as Shin and Raudenbush (2012) set it out: each block's \code{K}
#' raters rate each of its \code{J} settings on the same number of items, \code{n}. Gives
#' the mean squares and variance components, the reliability of a setting's mean rating
#' (\eqn{1 - MS_{AB}/MS_A}), its confidence interval (Theorem 3.2), the test that it
#' exceeds \code{lambda0}, and, for other measurement designs (\code{n_d} items and
#' \code{K_d} raters), the reliability, the power of that test and its expected interval
#' with the G study's degrees of freedom (their Section 4).
#'
#' @param data a data frame with one row per item rating, or data from
#'   \code{\link{hlm_data}} (its level-1 records, with the level-2 units as the settings
#'   unless \code{setting} names a variable).
#' @param score,setting,rater,block the columns: the item score, the setting, the
#'   rater, and (optional) the block. Raters and settings are taken within blocks.
#' @param lambda0 the minimum reliability to test against.
#' @param conf the confidence level of the (two-sided) interval.
#' @param alpha the level of the one-sided test.
#' @param n_d,K_d items and raters for the designs to compare (all pairs).
#' @return An object of class \code{hlm_reliability}.
#' @references Shin, Y., & Raudenbush, S. W. (2012). Confidence bounds and power for the
#'   reliability of observational measures on the quality of a social setting.
#'   Psychometrika, 77(3), 543-560.
#' @export
reliability_gstudy <- function(data, score, setting = NULL, rater, block = NULL, lambda0 = 0.5, conf = 0.95, alpha = 0.05,
                               n_d = c(5, 10, 15), K_d = c(1, 2, 3, 4, 8)) {
  if (inherits(data, "hlm_data")) {
    if (!is.null(data$l3) || isTRUE(data$crossed)) stop("a G study's ratings are read from two-level data (or a data frame)", call. = FALSE)
    d <- data$l1
    if (is.null(setting)) { d$.setting <- d[[data$id2]]; setting <- ".setting" }
  } else d <- as.data.frame(data)
  if (is.null(setting)) stop("name the setting variable", call. = FALSE)
  col <- function(v, what) {
    if (is.null(v)) return(NULL)
    i <- match(tolower(v), tolower(names(d)))
    if (is.na(i)) stop("no variable named ", v, " (", what, ")", call. = FALSE)
    d[[i]]
  }
  y <- as.numeric(col(score, "the score")); st <- col(setting, "the setting"); rt <- col(rater, "the rater")
  bk <- if (is.null(block)) rep(1, length(y)) else col(block, "the block")
  ok <- !is.na(y) & !is.na(st) & !is.na(rt) & !is.na(bk)
  if (!all(ok)) stop("the G study needs complete data: ", sum(!ok), " ratings have a missing score, setting, rater or block", call. = FALSE)
  bks <- unique(bk); B <- length(bks)
  # settings and raters within blocks
  sk <- paste(bk, st, sep = "\r"); rk <- paste(bk, rt, sep = "\r")
  if (any(tapply(bk, st, function(v) length(unique(v))) > 1)) stop("a setting appears in more than one block", call. = FALSE)
  Js <- tapply(sk, bk, function(v) length(unique(v))); Ks <- tapply(rk, bk, function(v) length(unique(v)))
  if (length(unique(Js)) > 1) stop("each block needs the same number of settings (", paste(sort(unique(Js)), collapse = ", "), ")", call. = FALSE)
  if (length(unique(Ks)) > 1) stop("each block needs the same number of raters (", paste(sort(unique(Ks)), collapse = ", "), ")", call. = FALSE)
  J <- Js[[1]]; K <- Ks[[1]]
  cell <- table(factor(paste(sk, rk, sep = "\t")))
  if (length(cell) != J * K * B) stop("each rater must rate every setting in the rater's block (", J * K * B - length(cell), " setting-rater pairs have no ratings)", call. = FALSE)
  if (length(unique(as.vector(cell))) > 1) stop("each rating needs the same number of items (", paste(range(cell), collapse = " to "), ")", call. = FALSE)
  n <- as.vector(cell)[1]
  if (J < 2 || K < 2) stop("the G study needs at least 2 settings and 2 raters per block", call. = FALSE)
  if (n < 2) stop("the G study needs at least 2 items per rating (the item variance comes from them)", call. = FALSE)
  # the means and the sums of squares (15)
  m_jk <- tapply(y, paste(sk, rk, sep = "\t"), mean)
  key_j <- sub("\t.*", "", names(m_jk)); key_k <- sub(".*\t", "", names(m_jk)); key_b <- sub("\r.*", "", key_j)
  m_j <- tapply(m_jk, key_j, mean); m_k <- tapply(m_jk, key_k, mean); m_b <- tapply(m_jk, key_b, mean); m <- mean(m_b)
  bj <- sub("\r.*", "", names(m_j)); bkk <- sub("\r.*", "", names(m_k))
  SSG <- n * J * K * sum((m_b - m)^2)
  SSA <- n * K * sum((m_j - m_b[bj])^2)
  SSB <- n * J * sum((m_k - m_b[bkk])^2)
  SSAB <- n * sum((m_jk - m_j[key_j] - m_k[key_k] + m_b[key_b])^2)
  SSE <- sum((y - m_jk[paste(sk, rk, sep = "\t")])^2)
  df <- c(G = B - 1, A = (J - 1) * B, B = (K - 1) * B, AB = (J - 1) * (K - 1) * B, E = J * K * B * (n - 1))
  SS <- c(SSG, SSA, SSB, SSAB, SSE)
  MS <- unname(SS / df)
  MS[!is.finite(MS)] <- NA
  vc <- c(block = if (B > 1) (MS[1] - MS[2] - MS[3] + MS[4]) / (n * J * K) else NA, setting = (MS[2] - MS[4]) / (n * K),
          rater = (MS[3] - MS[4]) / (n * J), setting_rater = (MS[4] - MS[5]) / n, item = MS[5])
  unrel <- MS[4] / MS[2]
  dfF <- .rel_df(J, K, B)
  lam <- 1 - unrel
  stat <- (1 - lambda0) / unrel
  # other measurement designs, with the G study's degrees of freedom (Section 4)
  sa2 <- vc[["setting"]]; sab2 <- max(vc[["setting_rater"]], 0); s2 <- vc[["item"]]
  dd <- expand.grid(n = n_d, K = K_d)
  if (nrow(dd) && sa2 > 0) {
    dd$reliability <- .rel_lambda(sa2, sab2, s2, dd$n, dd$K)
    dd$power <- .rel_power(dd$reliability, lambda0, dfF, alpha)
    e <- t(vapply(dd$reliability, .rel_eci, numeric(2), df = dfF, alpha = 1 - conf))
    dd$lower <- e[, 1]; dd$upper <- e[, 2]
  } else dd <- NULL
  out <- list(n = n, J = J, K = K, B = B, N = length(y),
              anova = data.frame(source = c("Blocks", "Settings (within blocks)", "Raters (within blocks)", "Settings by raters", "Items (error)"),
                                 df = unname(df), SS = SS, MS = unname(MS))[if (B > 1) 1:5 else 2:5, ],
              components = vc[if (B > 1) 1:5 else 2:5], reliability = lam,
              ci = .rel_ci(unrel, dfF, 1 - conf), conf = conf, df1 = dfF[1], df2 = dfF[2],
              lambda0 = lambda0, alpha = alpha, F = stat, p = stats::pf(stat, dfF[1], dfF[2], lower.tail = FALSE),
              designs = dd)
  rownames(out$anova) <- NULL
  structure(out, class = "hlm_reliability")
}

#' @export
print.hlm_reliability <- function(x, ...) {
  G <- if (isTRUE(getOption("hlmsteps.ascii"))) list(s = "sigma", l = "lambda", sq = "^2") else list(s = "\u03c3", l = "\u03bb", sq = "\u00b2")
  f3 <- function(v) formatC(v, format = "f", digits = 3)
  f5 <- function(v) ifelse(is.na(v), "", formatC(v, format = "f", digits = 5))
  cat("Reliability of a setting-level measure: G study (Shin & Raudenbush, 2012)\n\n")
  cat("  ", x$N, " item ratings: ", if (x$B > 1) paste0(x$B, " blocks, each with ") else "", x$J, " settings rated by ", x$K,
      " raters", if (x$B > 1) " of their own" else "", " on n = ", x$n, " items\n\n", sep = "")
  a <- x$anova
  cat(sprintf("  %-26s %6s %14s %12s\n", "Source", "d.f.", "Sum of squares", "Mean square"))
  for (i in seq_len(nrow(a))) cat(sprintf("  %-26s %6d %14s %12s\n", a$source[i], a$df[i], f5(a$SS[i]), f5(a$MS[i])))
  cat("\n  Variance components\n")
  lab <- c(block = "Blocks", setting = "Settings", rater = "Raters", setting_rater = "Settings by raters", item = "Items")
  for (k in names(x$components)) cat(sprintf("  %-26s %12s%s\n", lab[[k]], f5(x$components[[k]]), if (x$components[[k]] < 0) "  (below zero: no variance)" else ""))
  cat("\n  Reliability of a setting's mean rating (", x$K, " raters, ", x$n, " items) = ", f3(x$reliability), "\n", sep = "")
  cat("  ", format(100 * x$conf), "% confidence interval: ", f3(x$ci[1]), " to ", f3(x$ci[2]), sep = "")
  if (x$ci[1] < 0) cat(" (a reliability can't be below 0)")
  cat("\n  Test of ", G$l, " = ", f3(x$lambda0), " against ", G$l, " > ", f3(x$lambda0), ": F(", x$df1, ", ", x$df2, ") = ",
      f3(x$F), ", p ", if (x$p < 0.001) "< 0.001" else paste0("= ", formatC(x$p, format = "f", digits = 3)), "\n", sep = "")
  if (!is.null(x$designs)) {
    cat("\n  Other measurement designs, with this study's d.f. (test at ", format(x$alpha), ", expected ", format(100 * x$conf), "% interval)\n", sep = "")
    cat(sprintf("  %6s %6s %12s %8s %18s\n", "Items", "Raters", "Reliability", "Power", "Expected interval"))
    d <- x$designs
    for (i in seq_len(nrow(d))) cat(sprintf("  %6d %6d %12s %8s %18s\n", as.integer(d$n[i]), as.integer(d$K[i]), f3(d$reliability[i]),
                                            f3(d$power[i]), paste0(f3(d$lower[i]), " to ", f3(d$upper[i]))))
  } else cat("\n  (No designs to compare: the settings' variance component isn't above zero.)\n")
  invisible(x)
}
