# Profile-likelihood intervals for every fixed effect and variance component of a linear
# two- or three-level model (Dec 8, 2026), as lme4's confint(method = "profile") computes
# them (Bates, Maechler, Bolker & Walker, 2015).
#
# The interval for a parameter psi_k holds the values c at which the deviance, minimized
# over every other parameter with psi_k = c, is within qchisq(level, 1) of its minimum.
# The variance components are profiled on the scale of standard deviations and
# correlations (lme4's "sdcor" scale), each with the others, sigma included, at their
# constrained optimum (SDs >= 0, correlations in [-1, 1]); the fixed effects are profiled
# with the variance components at their optimum (y - c x_k on the other columns). lme4
# profiles the ML likelihood, refitting a REML model by ML; profile_ci() does the same by
# default (`likelihood = "ML"`), and with `likelihood = "REML"` profiles the restricted
# likelihood for the variance components (the fixed effects are then left out: they have
# no restricted likelihood). The ends are found by bracketing and root finding to 1e-8,
# where lme4 interpolates a spline through its profile, so the two agree to about 1e-4.
# Where the deviance stays within the cutoff all the way to an SD of 0 or a correlation of
# -1 or 1, that bound is the interval's end.

.pci_refuse <- paste("profile-likelihood intervals are computed for linear two- and three-level models by REML or full ML, without sampling weights,",
                      "a level-1 variance model, known variances, FIRC, constraints, Bayes modal estimation, plausible values or imputation, as yet")

# the variance parameters: per level, the SDs, then the correlations (lower triangle by
# columns), then sigma
.pci_layout <- function(q2, q3, diag_only) {
  one <- function(q, lev) {
    sd <- data.frame(kind = "sd", level = lev, i = seq_len(q), j = seq_len(q))
    cr <- if (!diag_only && q > 1) { m <- which(lower.tri(diag(q)), arr.ind = TRUE); m <- m[order(m[, 2], m[, 1]), , drop = FALSE]
      data.frame(kind = "cor", level = lev, i = m[, 1], j = m[, 2]) }
    rbind(sd, cr)
  }
  rbind(one(q2, 2), if (q3) one(q3, 3), data.frame(kind = "sigma", level = 1, i = 1, j = 1))
}

.pci_T <- function(psi, lay, q, lev) {
  T <- matrix(0, q, q); if (!q) return(T)
  k <- which(lay$level == lev)
  sd <- numeric(q); R <- diag(q)
  for (r in k) { if (lay$kind[r] == "sd") sd[lay$i[r]] <- psi[r] else { R[lay$i[r], lay$j[r]] <- R[lay$j[r], lay$i[r]] <- psi[r] } }
  R * outer(sd, sd)
}

# the deviance at given SDs, correlations and sigma, the fixed effects at their optimum
.pci_dev <- function(psi, lay, pr, reml) {
  s <- psi[nrow(lay)]; if (!(s > 0)) return(1e100)
  T2 <- .pci_T(psi, lay, pr$q2, 2); T3 <- .pci_T(psi, lay, pr$q3, 3)
  for (T in list(T2, T3)) if (length(T) && min(eigen(T, symmetric = TRUE, only.values = TRUE)$values) < -1e-10 * max(1, abs(T))) return(1e100)
  L2 <- .sim_chol(T2) / s; L3 <- .sim_chol(T3) / s
  f <- tryCatch(.profile(pr, L2, L3), error = function(e) NULL)
  if (is.null(f)) return(1e100)
  Rx <- tryCatch(chol(f$XMX), error = function(e) NULL)
  if (is.null(Rx)) return(1e100)
  g <- backsolve(Rx, backsolve(Rx, f$XMy, transpose = TRUE))
  qf <- f$yMy - sum(g * f$XMy)
  nn <- if (reml) pr$n - pr$p else pr$n
  nn * log(2 * pi * s^2) + f$ld + qf / s^2 + (if (reml) 2 * sum(log(diag(Rx))) else 0)
}

.pci_psi <- function(T2, T3, s2, lay) {
  v <- numeric(nrow(lay))
  for (r in seq_len(nrow(lay))) {
    T <- if (lay$level[r] == 2) T2 else T3
    v[r] <- switch(lay$kind[r], sd = sqrt(max(T[lay$i[r], lay$i[r]], 0)), sigma = sqrt(s2),
                   cor = { d <- sqrt(T[lay$i[r], lay$i[r]] * T[lay$j[r], lay$j[r]]); if (d > 0) max(-1, min(1, T[lay$i[r], lay$j[r]] / d)) else 0 })
  }
  v
}

# the profile of variance parameter k at value c: the deviance minimized over the others
.pci_prof_var <- function(k, c, start, lay, pr, reml) {
  lo <- ifelse(lay$kind == "cor", -1, 0); hi <- ifelse(lay$kind == "cor", 1, Inf)
  lo[lay$kind == "sigma"] <- 1e-10
  oth <- setdiff(seq_len(nrow(lay)), k)
  full <- function(z) { v <- numeric(nrow(lay)); v[oth] <- z; v[k] <- c; v }
  obj <- function(z) .pci_dev(full(z), lay, pr, reml)
  z0 <- pmin(pmax(start[oth], lo[oth]), hi[oth])
  if (!length(oth)) return(list(dev = obj(numeric(0)), psi = full(numeric(0))))
  r <- stats::nlminb(z0, obj, lower = lo[oth], upper = hi[oth], control = list(rel.tol = 1e-13, x.tol = 1e-12, eval.max = 4000, iter.max = 2000))
  # a second pass from the first one's answer
  r2 <- stats::nlminb(r$par, obj, lower = lo[oth], upper = hi[oth], control = list(rel.tol = 1e-14, x.tol = 1e-13, eval.max = 4000, iter.max = 2000))
  if (r2$objective < r$objective) r <- r2
  list(dev = r$objective, psi = full(r$par))
}

# the profile of fixed effect k at value c (ML): y - c x_k on the other columns
.pci_prof_fix <- function(k, c, b, diag_only, th0) {
  bk <- b; bk$y <- b$y - c * b$X[, k]; bk$X <- b$X[, -k, drop = FALSE]
  r <- .vt_refit(bk, FALSE, diag_only, th0)
  list(dev = r$value, th = r$par)
}

# an interval's end: from the estimate, step outward until the profile passes the cutoff
# (or reaches the parameter's bound), then find the crossing
.pci_end <- function(prof, est, dir, h, bound, crit) {
  f <- function(c) prof(c) - crit
  if (is.finite(bound) && abs(bound - est) < 1e-12) return(bound)
  a <- est; fa <- -crit
  for (it in 1:80) {
    cnew <- est + dir * h
    if (is.finite(bound) && (cnew - bound) * dir >= 0) {
      fb <- f(bound)
      if (fb <= 0) return(bound)
      return(stats::uniroot(f, sort(c(a, bound)), f.lower = if (a < bound) fa else fb, f.upper = if (a < bound) fb else fa, tol = 1e-10)$root)
    }
    fc <- f(cnew)
    if (fc > 0) return(stats::uniroot(f, sort(c(a, cnew)), f.lower = if (a < cnew) fa else fc, f.upper = if (a < cnew) fc else fa, tol = 1e-10)$root)
    a <- cnew; fa <- fc; h <- h * 2
  }
  NA_real_
}

#' Profile-likelihood intervals for every fixed effect and variance component
#'
#' For each fixed effect, each random effect's standard deviation, each correlation and
#' \eqn{\sigma}, the interval of values whose profile deviance (the deviance minimized
#' over all the other parameters) is within `qchisq(level, 1)` of the minimum, as lme4's
#' `confint(method = "profile")` computes it. Unlike a Wald interval (estimate plus or
#' minus 1.96 SEs), a profile interval needn't be symmetric, and it stops at 0 for an SD
#' and at -1 or 1 for a correlation, so it describes a variance near zero sensibly. The
#' variances (\eqn{\tau} and \eqn{\sigma^2}) are given too, as the squares of the SDs' ends.
#'
#' @param fit a linear two- or three-level model from [run_model()].
#' @param level the confidence level.
#' @param likelihood `"ML"` (lme4's choice; a REML fit is refitted by full ML first) or
#'   `"REML"` (the restricted likelihood; variance components only).
#' @return an object of class `hlm_profile_ci`: a data frame `table` (parameter, estimate,
#'   lower, upper) and the likelihood used.
#' @examples
#' x <- function(f) system.file("extdata", f, package = "hlmsteps")
#' d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
#' f <- run_model(hlm_model(d, "mathach") |> level1("ses", center = "group") |>
#'   level2("intercept", "meanses", random = TRUE) |> level2("ses", random = TRUE) |> estimation("ML"))
#' profile_ci(f)
#' @references
#' Bates, D., Maechler, M., Bolker, B., & Walker, S. (2015). Fitting linear mixed-effects
#' models using lme4. *Journal of Statistical Software, 67*(1), 1-48.
#' @export
profile_ci <- function(fit, level = 0.95, likelihood = c("ML", "REML")) {
  .vt_check(fit, .pci_refuse)
  likelihood <- match.arg(likelihood)
  if (!is.numeric(level) || length(level) != 1 || !(level > 0 && level < 1)) stop("level must be between 0 and 1")
  reml <- likelihood == "REML"
  b <- fit$build; pr <- .prep(b); diag_only <- identical(fit$spec$settings$tau, "diagonal")
  # the estimates under the chosen likelihood
  th <- fit$theta
  if ((fit$method == "REML") != reml) th <- .vt_refit(b, reml, diag_only, th)$par
  dd <- .deviance(th, pr, reml, diag_only, detail = TRUE)
  T2 <- dd$s2 * tcrossprod(dd$L2); T3 <- dd$s2 * tcrossprod(dd$L3)
  lay <- .pci_layout(pr$q2, pr$q3, diag_only)
  psi <- .pci_psi(T2, T3, dd$s2, lay)
  d0 <- .pci_dev(psi, lay, pr, reml)
  crit <- stats::qchisq(level, 1)
  z2 <- colnames(b$Z2); z3 <- if (pr$q3) colnames(b$Z3) else character(0)
  nm <- function(r) {
    z <- if (lay$level[r] == 2) z2 else z3
    switch(lay$kind[r], sigma = "sigma", sd = sprintf("SD(%s), level %d", z[lay$i[r]], lay$level[r]),
           cor = sprintf("Corr(%s, %s), level %d", z[lay$j[r]], z[lay$i[r]], lay$level[r]))
  }
  rows <- list()
  # the fixed effects (ML only)
  if (!reml) {
    se <- sqrt(diag(dd$s2 * chol2inv(dd$Rx)))
    fx <- fixed_effects(fit)
    for (k in seq_len(ncol(b$X))) {
      prof <- function(c) .pci_prof_fix(k, c, b, diag_only, th)$dev - d0
      lo <- .pci_end(prof, dd$gamma[k], -1, se[k], -Inf, crit); hi <- .pci_end(prof, dd$gamma[k], 1, se[k], Inf, crit)
      rows[[length(rows) + 1]] <- data.frame(group = "fixed", parameter = paste0(fx$l1[k], ", ", fx$l2[k]), effect = fx$effect[k],
                                             estimate = dd$gamma[k], lower = lo, upper = hi)
    }
  }
  for (r in seq_len(nrow(lay))) {
    if (lay$kind[r] == "cor") {
      a <- which(lay$level == lay$level[r] & lay$kind == "sd")
      if (any(psi[a[c(lay$i[r], lay$j[r])]] <= 1e-8)) { rows[[length(rows) + 1]] <- data.frame(group = "variance", parameter = nm(r), effect = "", estimate = psi[r], lower = NA_real_, upper = NA_real_); next }
    }
    last <- psi
    prof <- function(c) { o <- .pci_prof_var(r, c, last, lay, pr, reml); o$dev - d0 }
    h <- switch(lay$kind[r], sd = max(0.25 * psi[r], 1e-3 * psi[nrow(lay)]), cor = 0.1, sigma = 0.02 * psi[r])
    bl <- switch(lay$kind[r], sd = 0, cor = -1, sigma = 0); bu <- switch(lay$kind[r], cor = 1, Inf)
    lo <- .pci_end(prof, psi[r], -1, h, bl, crit); hi <- .pci_end(prof, psi[r], 1, h, bu, crit)
    rows[[length(rows) + 1]] <- data.frame(group = "variance", parameter = nm(r), effect = "", estimate = psi[r], lower = lo, upper = hi)
  }
  tab <- do.call(rbind, rows)
  structure(list(table = tab, likelihood = likelihood, level = level, deviance = d0, method = fit$method,
                 levels = fit$spec$levels), class = "hlm_profile_ci")
}

.pci_lines <- function(x) {
  t <- x$table
  w <- max(nchar(t$parameter), 30)
  f <- function(v) ifelse(is.na(v), formatC("--", width = 12), formatC(v, format = "f", digits = 5, width = 12))
  head <- sprintf("%s %12s %12s %12s", formatC("", width = -w), "Estimate", "Lower", "Upper")
  out <- c(sprintf("Profile-likelihood %s%% intervals (%s likelihood%s)", format(100 * x$level), x$likelihood,
                   if (x$likelihood != x$method) paste0("; the ", x$method, " fit refitted by ", x$likelihood) else ""), "")
  fx <- t[t$group == "fixed", ]
  if (nrow(fx)) {
    out <- c(out, "Fixed effects", head,
             sprintf("%s %s%s%s", formatC(paste0(fx$parameter, ifelse(nzchar(fx$effect), paste0(" ", fx$effect), "")), width = -w), f(fx$estimate), f(fx$lower), f(fx$upper)), "")
  }
  vc <- t[t$group == "variance", ]
  out <- c(out, "Standard deviations and correlations", head,
           sprintf("%s %s%s%s", formatC(vc$parameter, width = -w), f(vc$estimate), f(vc$lower), f(vc$upper)), "")
  sdv <- vc[grepl("^SD|^sigma", vc$parameter), ]
  vn <- sub("^SD\\((.*)\\), level (\\d)$", "Var(\\1), level \\2", sdv$parameter); vn[vn == "sigma"] <- "sigma^2"
  out <- c(out, "Variances (the squares of the SDs' ends)", head,
           sprintf("%s %s%s%s", formatC(vn, width = -w), f(sdv$estimate^2), f(sdv$lower^2), f(sdv$upper^2)))
  if (x$likelihood == "REML") out <- c(out, "", "The fixed effects have no restricted likelihood to profile; use likelihood = \"ML\" for their intervals.")
  if (any(vc$lower == 0 & grepl("^SD", vc$parameter), na.rm = TRUE))
    out <- c(out, "", "An interval reaching 0 for an SD means a variance of zero isn't ruled out at this level.")
  out
}

#' @export
print.hlm_profile_ci <- function(x, ...) { cat(.pci_lines(x), sep = "\n"); invisible(x) }
