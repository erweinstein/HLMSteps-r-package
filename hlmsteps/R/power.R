# Power and minimum detectable effects for planning multilevel trials, in the designs of
# Raudenbush's Optimal Design software (Spybrook et al., 2011): person-randomized trials
# (single-level, multisite/blocked, repeated measures) and cluster-randomized trials
# (two-level, three-level, multisite). Each test of the average treatment effect is an
# F(1, df) test (equivalently a two-sided t test) with noncentrality
#   lambda = delta^2 / Var(delta-hat),
# the effect delta standardized by the outcome's standard deviation (within blocks or sites
# where the design has them; see `B`). With P the proportion assigned to treatment,
# 4 below stands for 1 / (P (1 - P)):
#   single   Var = 4 (1 - R2) / N,                                   df = N - 2 - g
#   mst      random sites: Var = [sd2 + 4 (1 - B)(1 - R2) / n] / J,   df = J - 1
#            fixed sites:  Var = 4 (1 - B)(1 - R2) / (n J),           df = J (n - 2) - g
#   growth   Var = 4 (tau + sigma2 / SST) / (tau N), delta in SDs of the true growth rates,
#            SST the occasions' sum of squares about their mean,       df = N - 2
#   crt2     Var = 4 [rho (1 - R2) + (1 - rho) / n] / J,              df = J - 2 - g
#   crt3     Var = 4 [rho3 (1 - R2) + rho2 / J + (1 - rho2 - rho3) / (J n)] / K,   df = K - 2 - g
#   mscrt    random sites: Var = {sd2 + 4 (1 - B) [rho (1 - R2) + (1 - rho) / n] / J} / K,  df = K - 1
#            fixed sites:  Var = 4 (1 - B) [rho (1 - R2) + (1 - rho) / n] / (J K),       df = K (J - 2) - g
# with g the number of covariates (one when R2 > 0). R2 is the proportion of the
# level-1 variance explained by a person-level covariate (single, mst) or of the
# between-cluster variance explained by a cluster-level covariate (crt2, mscrt; level 3 in
# crt3). B is the proportion of the outcome's variance explained by blocking (the sites):
# delta and sd2 are standardized by the total SD, so the within-site variance is 1 - B.
# For multisite designs with random effects the variance of the site-specific effects is
# also tested: F(J - 1, J (n - 2)) (mst) or F(K - 1, K (J - 2)) (mscrt), whose ratio to
# its null distribution is omega = 1 + sd2 / V, V the sampling variance of one site's
# effect estimate.
# Binary outcomes (Optimal Design's approximations on the log-odds scale): the effect is the
# log odds ratio of the treatment and control groups' probabilities phi_e and phi_c, each
# cluster's log odds varying with variance tau (or, as Optimal Design asks, tau from a
# range of plausible control-group cluster probabilities taken as a 95% interval), and
# sigma2 = [1 / (phi_e (1 - phi_e)) + 1 / (phi_c (1 - phi_c))] / 2:
#   crt2b    Var = 4 (tau + sigma2 / n) / J,                                    df = J - 2
#   crt3b    Var = 4 [tau3 + (tau2 + sigma2 / n) / J] / K, with tau2 = share tau,
#            tau3 = (1 - share) tau (share: the part of tau between level-2 units), df = K - 2

.pw_designs <- c(single = "Single-level person-randomized trial", mst = "Multisite (blocked) person-randomized trial",
                 growth = "Repeated measures: comparing two groups' growth rates", crt2 = "Two-level cluster-randomized trial (treatment at level 2)",
                 crt3 = "Three-level cluster-randomized trial (treatment at level 3)", mscrt = "Multisite cluster-randomized trial (treatment at level 2)",
                 crt2b = "Two-level cluster-randomized trial, binary outcome", crt3b = "Three-level cluster-randomized trial, binary outcome")

# the parameters of a design, with their defaults (NULL = must be given or solved for)
.pw_defaults <- function(design) switch(design,
  single = list(N = NULL, R2 = 0),
  mst = list(J = NULL, n = NULL, sd2 = 0, B = 0, R2 = 0, sites = "random"),
  growth = list(N = NULL, occasions = NULL, duration = NULL, tau = NULL, sigma2 = NULL),
  crt2 = list(J = NULL, n = NULL, rho = NULL, R2 = 0),
  crt3 = list(K = NULL, J = NULL, n = NULL, rho2 = NULL, rho3 = NULL, R2 = 0),
  mscrt = list(K = NULL, J = NULL, n = NULL, rho = NULL, sd2 = 0, B = 0, R2 = 0, sites = "random"),
  crt2b = list(J = NULL, n = NULL, phi_c = NULL, tau = NULL),
  crt3b = list(K = NULL, J = NULL, n = NULL, phi_c = NULL, tau = NULL, share = NULL),
  stop("design must be one of ", paste(names(.pw_designs), collapse = ", ")))

# the sample sizes a design has (the ones that can be solved for)
.pw_sizes <- function(design) switch(design, single = "N", mst = c("J", "n"), growth = c("N", "occasions"),
                                     crt2 = c("J", "n"), crt3 = c("K", "J", "n"), mscrt = c("K", "J", "n"),
                                     crt2b = c("J", "n"), crt3b = c("K", "J", "n"))

# Var(delta-hat) and df for the average effect, and the variance test's (df1, df2, V) where there is one
.pw_core <- function(design, p) {
  a <- 1 / (p$P * (1 - p$P)); g <- if (is.null(p$covariates)) as.numeric(isTRUE(p$R2 > 0)) else p$covariates
  switch(design,
    single = list(v = a * (1 - p$R2) / p$N, df = p$N - 2 - g),
    mst = { w <- a * (1 - p$B) * (1 - p$R2) / p$n
      if (p$sites == "fixed") list(v = w / p$J, df = p$J * (p$n - 2) - g)
      else list(v = (p$sd2 + w) / p$J, df = p$J - 1, vt = c(p$J - 1, p$J * (p$n - 2) - g, w)) },
    growth = { t <- seq(0, p$duration, length.out = p$occasions); sst <- sum((t - mean(t))^2)
      list(v = a * (p$tau + p$sigma2 / sst) / (p$tau * p$N), df = p$N - 2, reliability = p$tau / (p$tau + p$sigma2 / sst), sst = sst) },
    crt2 = list(v = a * (p$rho * (1 - p$R2) + (1 - p$rho) / p$n) / p$J, df = p$J - 2 - g),
    crt3 = list(v = a * (p$rho3 * (1 - p$R2) + p$rho2 / p$J + (1 - p$rho2 - p$rho3) / (p$J * p$n)) / p$K, df = p$K - 2 - g),
    mscrt = { w <- a * (1 - p$B) * (p$rho * (1 - p$R2) + (1 - p$rho) / p$n) / p$J
      if (p$sites == "fixed") list(v = w / p$K, df = p$K * (p$J - 2) - g)
      else list(v = (p$sd2 + w) / p$K, df = p$K - 1, vt = c(p$K - 1, p$K * (p$J - 2) - g, w)) },
    crt2b = , crt3b = {
      # the treatment group's probability from the log odds ratio delta
      pe <- stats::plogis(stats::qlogis(p$phi_c) + p$delta_b); s2 <- (1 / (pe * (1 - pe)) + 1 / (p$phi_c * (1 - p$phi_c))) / 2
      if (design == "crt2b") list(v = a * (p$tau + s2 / p$n) / p$J, df = p$J - 2, phi_e = pe)
      else list(v = a * ((1 - p$share) * p$tau + (p$share * p$tau + s2 / p$n) / p$J) / p$K, df = p$K - 2, phi_e = pe) })
}

# tau from a range of plausible cluster probabilities, taken as a 95% interval on the log-odds scale
.pw_tau_range <- function(lo, hi) ((stats::qlogis(hi) - stats::qlogis(lo)) / (2 * stats::qnorm(0.975)))^2

.pw_power <- function(lambda, df, alpha) {
  if (!is.finite(df) || df < 1) return(NA_real_)
  tc <- stats::qt(1 - alpha / 2, df); d <- sqrt(lambda)
  1 - stats::pt(tc, df, ncp = d) + stats::pt(-tc, df, ncp = d)
}

# Gelman & Carlin's (2014) design analysis: with the estimate D + s T, T ~ t(df), the
# probability that a significant estimate has the wrong sign (type S) and the factor by
# which significant estimates exaggerate |D| on average (type M), in closed form:
# E[T; T > a] = (df + a^2) / (df - 1) f(a) for the t density f
.pw_retro <- function(D, s, df, alpha) {
  D <- abs(D)
  if (is.na(df) || df <= 1 || !is.finite(D) || D <= 0 || !is.finite(s) || s <= 0) return(c(type_s = NA_real_, exaggeration = NA_real_))
  z <- stats::qt(1 - alpha / 2, df); a <- z - D / s; b <- -z - D / s
  hi <- stats::pt(a, df, lower.tail = FALSE); lo <- stats::pt(b, df)
  g <- function(x) if (is.finite(df)) (df + x^2) / (df - 1) * stats::dt(x, df) else stats::dnorm(x)
  c(type_s = lo / (hi + lo), exaggeration = (D * (hi - lo) + s * (g(a) + g(b))) / ((hi + lo) * D))
}

.pw_check <- function(design, p) {
  pos <- function(nm, lo = 0, int = FALSE, open = TRUE) { x <- p[[nm]]
    if (!is.numeric(x) || length(x) != 1 || !is.finite(x) || (if (open) x <= lo else x < lo) || (int && x != round(x)))
      stop(nm, " must be ", if (int) "a whole number " else "a number ", if (open) "above " else "at least ", lo) }
  unit <- function(nm, hi_open = TRUE) { x <- p[[nm]]
    if (!is.numeric(x) || length(x) != 1 || !is.finite(x) || x < 0 || (if (hi_open) x >= 1 else x > 1)) stop(nm, " must be at least 0 and below 1") }
  if (!is.numeric(p$P) || p$P <= 0 || p$P >= 1) stop("P (the proportion assigned to treatment) must be between 0 and 1")
  if (!is.numeric(p$alpha) || p$alpha <= 0 || p$alpha >= 1) stop("alpha must be between 0 and 1")
  for (nm in intersect(names(p), c("R2", "B"))) unit(nm)
  for (nm in intersect(names(p), c("rho", "rho2", "rho3"))) unit(nm)
  if (design == "crt3" && p$rho2 + p$rho3 >= 1) stop("rho2 + rho3 must be below 1")
  for (nm in intersect(names(p), "sd2")) pos(nm, 0, open = FALSE)
  if (!is.null(p$sites) && !p$sites %in% c("random", "fixed")) stop("sites must be \"random\" or \"fixed\"")
  if (design == "growth") { pos("occasions", 1, int = TRUE); pos("duration"); pos("tau"); pos("sigma2", 0, open = FALSE) }
  if (design %in% c("crt2b", "crt3b")) { if (!is.numeric(p$phi_c) || p$phi_c <= 0 || p$phi_c >= 1) stop("phi_c must be between 0 and 1"); pos("tau", 0, open = FALSE) }
  if (design == "crt3b") unit("share", hi_open = FALSE)
  for (nm in intersect(names(p), c("N", "n", "J", "K"))) pos(nm, 1, int = TRUE)
}

#' Power and minimum detectable effect for planning a multilevel trial
#'
#' The designs of Raudenbush's Optimal Design software (Spybrook et al., 2011):
#' person-randomized trials (`"single"`; multisite or blocked, `"mst"`; repeated
#' measures, `"growth"`) and cluster-randomized trials (two levels, `"crt2"`; three
#' levels with the treatment at level 3, `"crt3"`; multisite, with clusters randomized
#' within sites, `"mscrt"`). Give every quantity but one of `power`, `delta` and a
#' sample size: the missing one is solved for (the power, the minimum detectable
#' effect size, or the smallest sample size that reaches the power). The test of the
#' average effect is two-sided, F(1, df) with noncentrality delta^2 / Var(delta-hat);
#' the formulas are listed in the source (`R/power.R`).
#'
#' @param design `"single"`, `"mst"`, `"growth"`, `"crt2"`, `"crt3"`, `"mscrt"`, `"crt2b"` or `"crt3b"` (binary outcomes; see the details in the help page).
#' @param delta standardized effect size (in SDs of the outcome; for `"growth"`, in SDs
#'   of the true growth rates).
#' @param power the power wanted, or NULL to compute it.
#' @param alpha significance level (two-sided).
#' @param P proportion of units (persons, clusters) assigned to treatment.
#' @param ... the design's parameters: `N` (persons), `n` (persons per cluster or site),
#'   `J` (clusters, or sites in `"mst"`; clusters per site in `"crt3"` and `"mscrt"`), `K`
#'   (level-3 units or sites), `rho` (intraclass correlation), `rho2`, `rho3` (`"crt3"`:
#'   the proportions of variance between level-2 units within level-3 units and between
#'   level-3 units), `sd2` (variance of the standardized effect across sites), `B`
#'   (proportion of variance explained by the blocking), `R2` (proportion explained by a
#'   covariate), `covariates` (their number; default one when `R2 > 0`), `sites`
#'   (`"random"` or `"fixed"`), and for `"growth"` `occasions`, `duration`, `tau` (variance
#'   of the growth rates) and `sigma2` (level-1 variance). Leave out (or set to NULL) the
#'   sample size to solve for.
#' @return an object of class `hlm_power`: the design, every parameter, `power`,
#'   `delta`, `lambda`, `df`, `se` (the SE of the estimated effect, in effect-size
#'   units), the minimum detectable effect `mdes` at `target` power (0.80 unless
#'   `power` was given), and for multisite designs with random sites `variance_test`
#'   (the power of the test that the effect varies over sites).
#' @references Spybrook, J., Bloom, H., Congdon, R., Hill, C., Martinez, A., &
#'   Raudenbush, S. W. (2011). Optimal Design Plus Empirical Evidence: Documentation for
#'   the "Optimal Design" software, version 3.0. William T. Grant Foundation.
#'   Raudenbush, S. W. (1997). Statistical analysis and optimal design for cluster
#'   randomized trials. Psychological Methods, 2(2), 173-185.
#'   Raudenbush, S. W., & Liu, X. (2000). Statistical power and optimal design for
#'   multisite randomized trials. Psychological Methods, 5(2), 199-213.
#' @examples
#' design_power("crt2", J = 60, n = 20, rho = 0.2, delta = 0.25)
#' design_power("crt2", n = 20, rho = 0.2, delta = 0.25, power = 0.8)   # J needed
#' design_power("mst", J = 20, n = 20, sd2 = 0.01, B = 0.3, power = 0.8)  # MDES
#' @export
design_power <- function(design, ..., delta = NULL, power = NULL, alpha = 0.05, P = 0.5) {
  if (!is.character(design) || length(design) != 1 || !design %in% names(.pw_designs))
    stop("design must be one of ", paste(names(.pw_designs), collapse = ", "))
  binary <- design %in% c("crt2b", "crt3b")
  args <- list(...); p <- .pw_defaults(design)
  extra <- c("covariates", if (binary) c("phi_e", "tau_range"))
  bad <- setdiff(names(args), c(names(p), extra))
  if (length(bad)) stop("not a parameter of this design: ", paste(bad, collapse = ", "))
  for (nm in names(args)) if (!is.null(args[[nm]]) && nm %in% names(p)) p[[nm]] <- args[[nm]]
  if (!is.null(args$covariates)) p$covariates <- args$covariates
  if (binary) {
    if (!is.null(args$tau_range)) {
      r <- args$tau_range
      if (length(r) != 2 || any(r <= 0 | r >= 1) || r[1] >= r[2]) stop("tau_range must be two probabilities, the lower first")
      p$tau <- .pw_tau_range(r[1], r[2])
    }
    if (!is.null(args$phi_e)) {
      if (!is.null(delta)) stop("give phi_e or delta (the log odds ratio), not both")
      if (is.null(p$phi_c)) stop("give phi_c")
      delta <- stats::qlogis(args$phi_e) - stats::qlogis(p$phi_c)
    }
  }
  p$P <- P; p$alpha <- alpha
  sizes <- .pw_sizes(design)
  missing_size <- sizes[vapply(sizes, function(s) is.null(p[[s]]), TRUE)]
  other_missing <- setdiff(names(.pw_defaults(design))[vapply(names(.pw_defaults(design)), function(s) is.null(p[[s]]), TRUE)], sizes)
  if (length(other_missing)) stop("give ", paste(other_missing, collapse = ", "), if (binary && "tau" %in% other_missing) " (or tau_range)")
  unknown <- c(if (is.null(delta)) if (binary) "phi_e" else "delta", if (is.null(power)) "power", missing_size)
  if (length(unknown) != 1) stop("give all but one of power, ", if (binary) "phi_e" else "delta", " and the sample sizes (", paste(sizes, collapse = ", "), "); unknown now: ",
                                  if (length(unknown)) paste(unknown, collapse = ", ") else "none")
  if (!is.null(power) && (power <= alpha || power >= 1)) stop("power must be between alpha and 1")
  # Var(delta-hat), df at the design q and effect d (binary designs: Var depends on d)
  core <- function(q, d) { q$delta_b <- d; .pw_core(design, q) }
  pw_at <- function(q, d) { cr <- core(q, d); .pw_power(d^2 / cr$v, cr$df, alpha) }
  # the effect giving `target` power: delta > 0 (binary: up to phi_e near 1)
  solve_d <- function(q, target) {
    if (!binary) {
      if (pw_at(q, 50) < target) return(NA_real_)
      return(stats::uniroot(function(d) pw_at(q, d) - target, c(1e-8, 50), tol = 1e-12)$root)
    }
    # binary: the power rises and then falls as phi_e nears 1 (sigma2 grows), so take the
    # first crossing on a grid of treatment probabilities
    ds <- stats::qlogis(seq(q$phi_c, 1, length.out = 402)[-c(1, 402)]) - stats::qlogis(q$phi_c)
    pw <- vapply(ds, function(d) pw_at(q, d), 1); k <- which(pw >= target)[1]
    if (is.na(k)) return(NA_real_)
    if (k == 1) return(stats::uniroot(function(d) pw_at(q, d) - target, c(1e-8, ds[1]), tol = 1e-12)$root)
    stats::uniroot(function(d) pw_at(q, d) - target, ds[c(k - 1, k)], tol = 1e-12)$root
  }
  if (unknown == "power") { .pw_check(design, p); solved <- "power" }
  else if (unknown %in% c("delta", "phi_e")) {
    .pw_check(design, p); cr <- core(p, 0.1)
    if (!is.finite(cr$df) || cr$df < 1) stop("the design leaves no degrees of freedom")
    delta <- solve_d(p, power); if (is.na(delta)) stop("no effect size reaches that power with this design")
    solved <- unknown
  } else {
    s <- unknown; lo <- switch(s, N = 3, n = 2, J = 2, K = 2, occasions = 2)
    f <- function(x) { q <- p; q[[s]] <- x; .pw_check(design, q); cr <- core(q, delta)
      if (!is.finite(cr$df) || cr$df < 1) return(-1); .pw_power(delta^2 / cr$v, cr$df, alpha) - power }
    hi <- lo; while (f(hi) < 0) { hi <- hi * 2; if (hi > 1e7) stop("the power can't be reached by increasing ", s, " alone") }
    while (lo < hi) { mid <- (lo + hi) %/% 2; if (f(mid) >= 0) hi <- mid else lo <- mid + 1 }
    p[[s]] <- lo; solved <- s
  }
  .pw_check(design, p)
  cr <- core(p, delta)
  lambda <- delta^2 / cr$v
  out <- p; out$delta_b <- NULL; out$design <- design; out$label <- .pw_designs[[design]]; out$delta <- delta
  out$power <- .pw_power(lambda, cr$df, alpha); out$lambda <- lambda; out$df <- cr$df; out$se <- sqrt(cr$v); out$solved <- solved
  r <- .pw_retro(delta, sqrt(cr$v), cr$df, alpha); out$type_s <- unname(r["type_s"]); out$exaggeration <- unname(r["exaggeration"])
  out$target <- if (is.null(power)) 0.8 else power
  out$mdes <- solve_d(p, out$target)
  if (binary) { out$phi_e <- cr$phi_e; out$mdes_phi_e <- if (is.finite(out$mdes)) stats::plogis(stats::qlogis(p$phi_c) + out$mdes) else NA_real_ }
  if (!is.null(cr$reliability)) { out$reliability <- cr$reliability; out$sst <- cr$sst }
  if (!is.null(cr$vt) && isTRUE(p$sd2 > 0)) {
    om <- 1 + p$sd2 / cr$vt[3]; fc <- stats::qf(1 - alpha, cr$vt[1], cr$vt[2])
    out$variance_test <- list(df1 = cr$vt[1], df2 = cr$vt[2], omega = om, power = stats::pf(fc / om, cr$vt[1], cr$vt[2], lower.tail = FALSE))
  }
  structure(out, class = "hlm_power")
}

#' Power over a range of one design parameter
#'
#' @param x an `hlm_power` result from [design_power()].
#' @param vary the parameter to vary: a sample size, `delta`, or another numeric
#'   parameter of the design (e.g. `rho`, `R2`).
#' @param values the values to use.
#' @return a data frame with `vary`'s values and the power at each.
#' @export
power_curve <- function(x, vary, values) {
  stopifnot(inherits(x, "hlm_power"))
  keep <- setdiff(names(.pw_defaults(x$design)), vary)
  vapply(values, function(v) {
    a <- x[c(keep, if (!is.null(x$covariates)) "covariates")]; if (!vary %in% c("delta", "phi_e")) a[[vary]] <- v
    d <- if (vary == "delta") v else if (vary == "phi_e") stats::qlogis(v) - stats::qlogis(x$phi_c) else x$delta
    r <- tryCatch(do.call(design_power, c(list(x$design), a, list(delta = d, alpha = x$alpha, P = x$P))), error = function(e) NULL)
    if (is.null(r)) NA_real_ else r$power
  }, 1) -> pw
  stats::setNames(data.frame(values, pw), c(vary, "power"))
}

#' @export
print.hlm_power <- function(x, ...) {
  G <- if (isTRUE(getOption("hlmsteps.ascii"))) list(r = "rho", s = "sigma", d = "delta", t = "tau", a = "alpha", l = "lambda", w = "omega", sq = "^2")
       else list(r = "\u03c1", s = "\u03c3", d = "\u03b4", t = "\u03c4", a = "\u03b1", l = "\u03bb", w = "\u03c9", sq = "\u00b2")
  f3 <- function(v) formatC(v, format = "f", digits = 3)
  cat(x$label, "\n\n")
  sz <- switch(x$design,
    single = paste0("N = ", x$N, " persons"),
    mst = paste0("J = ", x$J, " sites, n = ", x$n, " persons per site; site effects ", x$sites),
    growth = paste0("N = ", x$N, " persons, ", x$occasions, " occasions over ", format(x$duration), " time units"),
    crt2 = paste0("J = ", x$J, " clusters, n = ", x$n, " persons per cluster"),
    crt3 = paste0("K = ", x$K, " level-3 units, J = ", x$J, " level-2 units in each, n = ", x$n, " persons in each level-2 unit"),
    mscrt = paste0("K = ", x$K, " sites, J = ", x$J, " clusters per site, n = ", x$n, " persons per cluster; site effects ", x$sites),
    crt2b = paste0("J = ", x$J, " clusters, n = ", x$n, " persons per cluster"),
    crt3b = paste0("K = ", x$K, " level-3 units, J = ", x$J, " level-2 units in each, n = ", x$n, " persons in each level-2 unit"))
  cat("  ", sz, "\n", sep = "")
  par <- c(if (!is.null(x$rho)) paste0(G$r, " = ", f3(x$rho)), if (!is.null(x$rho2)) paste0(G$r, "2 = ", f3(x$rho2)),
           if (!is.null(x$rho3)) paste0(G$r, "3 = ", f3(x$rho3)),
           if (!is.null(x$sd2) && (is.null(x$sites) || x$sites == "random")) paste0(G$s, "\u00b2", G$d, " = ", f3(x$sd2)),
           if (!is.null(x$B)) paste0("B = ", f3(x$B)), if (!is.null(x$R2)) paste0("R\u00b2 = ", f3(x$R2)),
           if (!is.null(x$phi_c)) c(paste0("control probability = ", f3(x$phi_c)), paste0(G$t, " (between clusters, log odds) = ", f3(x$tau))),
           if (!is.null(x$share)) paste0("share of ", G$t, " between level-2 units = ", f3(x$share)),
           if (x$design == "growth") c(paste0(G$t, " (growth-rate variance) = ", format(x$tau)), paste0(G$s, "\u00b2 = ", format(x$sigma2))),
           paste0("P = ", formatC(x$P, format = "f", digits = 2)))
  cat("  ", paste(par, collapse = ", "), "\n", sep = "")
  if (!is.null(x$phi_e)) cat("  treatment probability = ", f3(x$phi_e), " (log odds ratio ", f3(x$delta), "), ", G$a, " = ", format(x$alpha), " (two-sided)\n", sep = "")
  else cat("  ", G$d, " = ", f3(x$delta), ", ", G$a, " = ", format(x$alpha), " (two-sided)\n", sep = "")
  if (x$design == "growth") cat("  Reliability of a person's growth rate = ", f3(x$reliability), "\n", sep = "")
  cat("\n  Standard error of the estimated effect = ", formatC(x$se, format = "f", digits = 4), "\n", sep = "")
  cat("  Noncentrality ", G$l, " = ", f3(x$lambda), ", F(1, ", x$df, ")\n", sep = "")
  cat("  Power = ", f3(x$power), "\n", sep = "")
  if (!is.null(x$exaggeration) && is.finite(x$exaggeration)) cat("  If the effect is ", G$d, ": wrong sign (type S) = ", f3(x$type_s), ", exaggeration ratio (type M) = ",
                                                   formatC(x$exaggeration, format = "f", digits = 2), "\n", sep = "")
  if (!is.null(x$phi_e)) cat("  Minimum detectable treatment probability (power ", formatC(x$target, format = "f", digits = 2), ") = ", f3(x$mdes_phi_e),
                             " (log odds ratio ", f3(x$mdes), ")\n", sep = "")
  else cat("  Minimum detectable effect size (power ", formatC(x$target, format = "f", digits = 2), ") = ", f3(x$mdes), "\n", sep = "")
  if (x$solved != "power") cat("  (", switch(x$solved, delta = "the effect size", phi_e = "the treatment probability", paste0(x$solved, ", the smallest value")),
                               " that gives the power asked for)\n", sep = "")
  if (!is.null(x$variance_test)) with(x$variance_test,
    cat("\n  Test that the effect varies over sites: F(", df1, ", ", df2, "), ", G$w, " = ", f3(omega), ", power = ", f3(power), "\n", sep = ""))
  invisible(x)
}
