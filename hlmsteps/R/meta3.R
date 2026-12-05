# Three-level meta-analysis (Konstantopoulos, 2011; Cheung, 2014): effect sizes (level 1,
# with known sampling variances v_ij) within studies (level 2). Each effect size's true
# value varies within its study (sigma^2_w) and the studies' mean effects vary (tau):
#
#   d_ij = x_ij' gamma + u_j + w_ij + e_ij,  u_j ~ N(0, tau), w_ij ~ N(0, sigma^2_w),
#   e_ij ~ N(0, v_ij), v_ij known.
#
# With sigma^2_w = 0 it is HLM's V-known model. REML or ML; the variance components found
# by a search over their square roots, the fixed effects by GLS. HLMSteps' built-in engine
# computes the same deviance in closed form (V_j = tau 11' + diag(v + sigma^2_w)).

.m3_refuse <- "the three-level meta-analysis is for two-level linear models (effect sizes in studies) with a random intercept only, without weights, FIRC, constraints or a level-1 variance model"

# the deviance at (tau, s2w), with gamma by GLS, and its pieces
.m3_dev <- function(tau, s2w, dat, reml, detail = FALSE) {
  p <- ncol(dat$X); XVX <- matrix(0, p, p); XVy <- numeric(p); ld <- 0; parts <- vector("list", length(dat$idx))
  for (j in seq_along(dat$idx)) {
    i <- dat$idx[[j]]; dd <- dat$v[i] + s2w; X <- dat$X[i, , drop = FALSE]; y <- dat$y[i]
    a <- sum(1 / dd); c0 <- 1 + tau * a
    # V^-1 = D^-1 - tau D^-1 1 1' D^-1 / (1 + tau sum(1/d))
    Xd <- X / dd; yd <- y / dd; sx <- colSums(Xd); sy <- sum(yd)
    XVX <- XVX + crossprod(X, Xd) - tau * tcrossprod(sx) / c0
    XVy <- XVy + drop(crossprod(X, yd)) - tau * sx * sy / c0
    ld <- ld + sum(log(dd)) + log(c0)
    parts[[j]] <- list(i = i, dd = dd, c0 = c0)
  }
  R <- tryCatch(chol(XVX), error = function(e) NULL); if (is.null(R)) return(if (detail) NULL else Inf)
  g <- backsolve(R, backsolve(R, XVy, transpose = TRUE))
  q <- 0
  for (pt in parts) {
    e <- dat$y[pt$i] - drop(dat$X[pt$i, , drop = FALSE] %*% g); ed <- e / pt$dd
    q <- q + sum(e * ed) - tau * sum(ed)^2 / pt$c0
  }
  n <- length(dat$y)
  D <- ld + q + (if (reml) 2 * sum(log(diag(R))) + (n - p) * log(2 * pi) else n * log(2 * pi))
  if (detail) list(dev = D, gamma = g, vcov = chol2inv(R)) else D
}

# the fit with the variance components free, or one held at 0
.m3_fit <- function(dat, reml, fix_tau = FALSE, fix_w = FALSE) {
  f <- function(th) .m3_dev(if (fix_tau) 0 else th[1]^2, if (fix_w) 0 else th[length(th)]^2, dat, reml)
  k <- 2 - fix_tau - fix_w
  if (k == 0) return(list(par = numeric(0), dev = f(numeric(0))))
  s0 <- sqrt(stats::var(dat$y) / 2)
  best <- NULL
  for (sc in c(1, 0.25, 4)) {
    r <- .nlminb_guarded(rep(s0 * sc, k), f, control = list(rel.tol = 1e-12, eval.max = 2000, iter.max = 1000))
    if (is.null(best) || r$objective < best$objective) best <- r
  }
  pol <- .newton_polish(best$par, f)
  list(par = pol$par, dev = pol$value)
}

#' Three-level meta-analysis
#'
#' Effect sizes with known sampling variances (level 1) within studies (level 2): the
#' true effects vary within studies (\eqn{\sigma^2_w}) and between them (\eqn{\tau}), as
#' in Konstantopoulos (2011) and Cheung (2014). The specification gives the effect size as
#' the outcome, the moderators (effect-size-level ones at level 1, study-level ones in the
#' intercept's level-2 equation) and the study as the level-2 unit; its slopes must be
#' fixed. Without within-study heterogeneity it is HLM's V-known model
#' ([known_variance()]).
#'
#' \deqn{d_{ij} = x_{ij}'\gamma + u_j + w_{ij} + e_{ij},\quad u_j \sim N(0, \tau),\
#'   w_{ij} \sim N(0, \sigma^2_w),\ e_{ij} \sim N(0, v_{ij}).}
#'
#' @param spec a two-level specification from [hlm_model()]: effect sizes in studies,
#'   a random intercept, fixed slopes.
#' @param variance the effect sizes' known sampling variances (a level-1 variable).
#' @param method `"REML"` or `"ML"`.
#' @return An object of class `hlm_meta3`: `fixed` (estimates, SEs, z and p), `tau`,
#'   `sigma2_w`, their shares of the total variance (`i2`; Cheung, 2014, with the typical
#'   sampling variance of Higgins & Thompson, 2002), `deviance`, and likelihood-ratio
#'   tests that each variance component is 0 (`tests`; p from the 50:50 mixture of
#'   chi-squares with 0 and 1 d.f.).
#' @references
#' Cheung, M. W.-L. (2014). Modeling dependent effect sizes with three-level
#' meta-analyses: A structural equation modeling approach. Psychological Methods, 19(2),
#' 211-229.
#'
#' Konstantopoulos, S. (2011). Fixed effects and variance components estimation in
#' three-level meta-analysis. Research Synthesis Methods, 2(1), 61-76.
#' @export
meta_analysis <- function(spec, variance, method = c("REML", "ML")) {
  method <- match.arg(method)
  if (inherits(spec, "hlm_fit")) spec <- spec$spec
  st <- spec$settings
  if (!inherits(spec, "hlm_spec") || inherits(spec, "hlm4_spec") || spec$levels != 2 || !identical(.or(st$family, "normal"), "normal") ||
      !is.null(st$weights) || !is.null(st$hetero) || isTRUE(st[["firc"]]) || length(st$constraints) || !is.null(st$autoimpute) ||
      !is.null(st$bayes) || !is.null(st$hmlm) || !is.null(st$mhlm) || !is.null(st$spatial))
    stop(.m3_refuse, call. = FALSE)
  if (missing(variance)) variance <- st$vknown
  if (is.null(variance)) stop("give the effect sizes' sampling variances (variance =)", call. = FALSE)
  st$vknown <- NULL; spec$settings <- st
  k <- match(tolower(variance), tolower(spec$data$l1vars))
  if (is.na(k)) stop("no level-1 variable named ", variance, call. = FALSE)
  b <- .build(spec)
  if (!identical(colnames(b$Z2), "INTRCPT")) stop(.m3_refuse, call. = FALSE)
  v <- spec$data$l1[[spec$data$l1vars[k]]][b$d$.row]
  if (anyNA(v) || any(v <= 0)) stop("the sampling variances must be positive", call. = FALSE)
  dat <- list(y = b$y, X = b$X, v = v, idx = split(seq_along(b$y), b$g2))
  reml <- method == "REML"
  full <- .m3_fit(dat, reml); no_w <- .m3_fit(dat, reml, fix_w = TRUE); no_t <- .m3_fit(dat, reml, fix_tau = TRUE)
  tau <- full$par[1]^2; s2w <- full$par[2]^2
  d <- .m3_dev(tau, s2w, dat, reml, detail = TRUE)
  se <- sqrt(pmax(diag(d$vcov), 0)); z <- d$gamma / se
  fixed <- data.frame(effect = paste(b$st$l1, b$st$l2, sep = ", "), estimate = d$gamma, se = se, z = z, p = 2 * stats::pnorm(-abs(z)),
                      stringsAsFactors = FALSE, row.names = NULL)
  w <- 1 / v; kk <- length(v); vt <- (kk - 1) * sum(w) / (sum(w)^2 - sum(w^2))
  tot <- tau + s2w + vt
  lr <- function(r) { x <- max(r$dev - full$dev, 0); c(chisq = x, p = 0.5 * stats::pchisq(x, 1, lower.tail = FALSE)) }
  structure(list(fixed = fixed, tau = tau, sigma2_w = s2w, typical_v = vt,
                 i2 = c(between = tau / tot, within = s2w / tot, sampling = vt / tot),
                 deviance = full$dev, npar = (if (reml) 0 else ncol(b$X)) + 2,
                 tests = data.frame(test = c("within-study variance = 0 (V-known model)", "between-study variance = 0"),
                                    deviance = c(no_w$dev, no_t$dev), chisq = c(lr(no_w)[1], lr(no_t)[1]), p = c(lr(no_w)[2], lr(no_t)[2]),
                                    stringsAsFactors = FALSE, row.names = NULL),
                 k = kk, J = length(dat$idx), method = method, outcome = spec$outcome),
            class = "hlm_meta3")
}

# the printout, line by line (the built-in engine writes the same lines)
.m3_lines <- function(x) {
  f <- function(v, d = 5) ifelse(is.finite(v), formatC(v, format = "f", digits = d, width = 11), formatC("", width = 11))
  w <- max(nchar(x$fixed$effect), 12)
  c(paste0("Three-level meta-analysis: ", toupper(x$outcome), ", ", x$k, " effect sizes in ", x$J, " studies (", x$method, ")"),
    "", "Fixed effects",
    paste0(formatC("", width = -w), "    estimate          se           z        p"),
    vapply(seq_len(nrow(x$fixed)), function(i) paste0(formatC(x$fixed$effect[i], width = -w), f(x$fixed$estimate[i]), f(x$fixed$se[i]),
                                                      f(x$fixed$z[i], 3), formatC(x$fixed$p[i], format = "f", digits = 3, width = 8)), ""),
    "", "Variance components",
    paste0("  between studies (tau)          ", formatC(x$tau, format = "f", digits = 5, width = 10), "   share ", formatC(100 * x$i2[["between"]], format = "f", digits = 1), "%"),
    paste0("  within studies (sigma2_w)      ", formatC(x$sigma2_w, format = "f", digits = 5, width = 10), "   share ", formatC(100 * x$i2[["within"]], format = "f", digits = 1), "%"),
    paste0("  typical sampling variance      ", formatC(x$typical_v, format = "f", digits = 5, width = 10), "   share ", formatC(100 * x$i2[["sampling"]], format = "f", digits = 1), "%"),
    "", paste0("Deviance ", formatC(x$deviance, format = "f", digits = 4)),
    vapply(seq_len(nrow(x$tests)), function(i) paste0("Test that the ", x$tests$test[i], ": chi-square ", formatC(x$tests$chisq[i], format = "f", digits = 3),
                                                      ", p ", if (x$tests$p[i] < 0.001) "< 0.001" else paste("=", formatC(x$tests$p[i], format = "f", digits = 3))), ""),
    "(p from the 50:50 mixture of chi-squares with 0 and 1 d.f., the variance being on its boundary under the null)")
}

#' @export
print.hlm_meta3 <- function(x, ...) {
  cat(.m3_lines(x), sep = "\n")
  invisible(x)
}
