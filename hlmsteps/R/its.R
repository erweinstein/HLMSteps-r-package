#' Difference in differences and interrupted time series with repeated measures
#'
#' Sets up and fits, level by level, the multilevel versions of the designs for a treatment
#' that starts at a known time: occasions (level 1) within units such as schools or states
#' (level 2), a 0/1 indicator of the units treated, and the first period treated, as in the
#' course's week on interrupted time series and difference in differences. The new level-1
#' variables are computed with [add_variable()] and the model is an ordinary two-level model
#' with random intercepts, fitted by REML with bias-reduced cluster-robust standard errors
#' (CR2, Satterthwaite d.f.; [robust_cr2()]), the clusters being the units.
#'
#' - `"did"`: period dummies (every period but the first) and POST (1 from the start on),
#'   whose slope has no intercept and the treated indicator as its predictor:
#'   Level 1: Y_ti = pi_0i + sum_t lambda_t P_t + pi_1i POST_t + e_ti;
#'   Level 2: pi_0i = beta_00 + beta_01 TREATED_i + r_0i, pi_1i = beta_11 TREATED_i;
#'   Combined: Y_ti = beta_00 + beta_01 TREATED_i + sum_t lambda_t P_t +
#'   beta_11 TREATED_i POST_t + r_0i + e_ti. beta_11 is the difference in differences.
#' - `"event"`: an event study, a dummy for each period relative to the start but the
#'   reference (`ref`, by default the period before the start), each slope predicted by the
#'   treated indicator: the treated units' departure from the comparison units in each
#'   period. The leads (periods before the start) test the parallel-trends assumption, by
#'   the HTZ test with the CR2 covariance (Tipton & Pustejovsky, 2015).
#' - `"its"`: a comparative interrupted time series: TIMEC (time minus the start), POST and
#'   PTIME (POST times TIMEC), each slope predicted by the treated indicator (the change in
#'   level and in slope at the start for the treated units beyond the comparison units),
#'   optionally a random slope of TIMEC. Without a treated indicator, a single-group
#'   interrupted time series.
#'
#' The design assumes one start for all treated units (no staggered adoption).
#' @param data two-level data from [hlm_data()]: occasions within units.
#' @param outcome,time level-1 variable names (time in whole periods for `"did"` and
#'   `"event"`).
#' @param treated a 0/1 variable at level 2 (or at level 1, constant within units), or
#'   `NULL` for a single-group interrupted time series.
#' @param start the first period treated.
#' @param design `"did"`, `"event"` or `"its"`.
#' @param ref the event study's reference period, relative to the start.
#' @param random_slope `"its"`: a random slope of TIMEC across units.
#' @param prefix a prefix for the new variables' names.
#' @return an object of class `hlm_its_did`: `fit` (the [run_model()] fit), `data`, `spec`,
#'   `effects` (the effects of interest with CR2 SEs) and `pretrend` (the event study's test).
#' @references Raudenbush, S. W., & Bryk, A. S. (2002). *Hierarchical linear models:
#'   Applications and data analysis methods* (2nd ed.). Sage.
#'
#'   Tipton, E., & Pustejovsky, J. E. (2015). Small-sample adjustments for tests of
#'   moderators and model fit using robust variance estimation in meta-regression. *Journal
#'   of Educational and Behavioral Statistics, 40*(6), 604-634.
#' @export
its_did <- function(data, outcome, time, treated = NULL, start, design = c("did", "event", "its"), ref = -1,
                    random_slope = FALSE, prefix = "") {
  design <- match.arg(design)
  st <- its_did_setup(data, outcome, time, treated, start, design, ref, random_slope, prefix)
  fit <- run_model(st$spec)
  k <- match(paste(toupper(st$effects$l1), toupper(st$effects$l2)), paste(toupper(fit$build$st$l1), toupper(fit$build$st$l2)))
  if (anyNA(k)) stop("the model lost one of the effects of interest (a period with no data?)")
  cr <- fit$cr2
  eff <- data.frame(effect = st$effects$label, coefficient = unname(fit$gamma[k]), se = cr$se[k], t = unname(fit$gamma[k]) / cr$se[k], df = cr$df[k])
  eff$p <- p_t(eff$t, eff$df)
  pt <- NULL
  if (length(st$pretrend)) {
    C <- matrix(0, length(st$pretrend), length(fit$gamma))
    for (i in seq_along(st$pretrend)) C[i, k[st$pretrend[i]]] <- 1
    pt <- test_fixed(fit, C)
  }
  structure(list(fit = fit, data = st$data, spec = st$spec, design = design, effects = eff, pretrend = pt, created = st$created,
                 outcome = outcome, treated = st$treated, start = start, ref = ref),
            class = "hlm_its_did")
}

#' @rdname its_did
#' @export
its_did_setup <- function(data, outcome, time, treated = NULL, start, design = c("did", "event", "its"), ref = -1,
                          random_slope = FALSE, prefix = "") {
  design <- match.arg(design)
  if (!inherits(data, "hlm_data") || inherits(data, "hlm_data_crossed") || !identical(data$levels, 2))
    stop("difference in differences and interrupted time series are for two-level data (occasions within units), as yet")
  low <- function(v, vars) vars[match(tolower(v), tolower(vars))]
  y <- low(outcome, data$l1vars); tv <- low(time, data$l1vars)
  if (is.na(y)) stop("the outcome must be a level-1 variable")
  if (is.na(tv)) stop("the time variable must be a level-1 variable")
  if (!is.numeric(start) || length(start) != 1 || is.na(start)) stop("give the first period treated (start)")
  if (!is.character(prefix) || length(prefix) != 1 || (nzchar(prefix) && !grepl("^[A-Za-z][A-Za-z0-9_]*$", prefix)))
    stop("the prefix must start with a letter and hold only letters, digits and underscores")
  if (is.null(treated) || identical(treated, "")) {
    if (design != "its") stop("a difference in differences or an event study needs the treated units' indicator")
    tr <- NULL
  } else {
    t1 <- low(treated, data$l1vars); t2 <- low(treated, data$l2vars)
    if (is.na(t1) && is.na(t2)) stop("'", treated, "' is not a variable in the data")
    if (!is.na(t2)) tr <- t2 else {
      # a level-1 indicator constant within units: its unit means at level 2
      v <- data$l1[[t1]]; m <- stats::ave(v, data$l1[[data$id2]], FUN = function(x) mean(x, na.rm = TRUE))
      if (any(!is.na(v) & abs(v - m) > 1e-12)) stop("the treated indicator must be the same on every occasion of a unit")
      tr <- paste0(prefix, toupper(t1), "_U")
      if (!tolower(tr) %in% tolower(data$l2vars)) data <- add_variable(data, 2, tr, paste0("mean(", t1, ")"))
    }
    z <- data$l2[[tr]]
    if (!all(z[!is.na(z)] %in% c(0, 1))) stop("the treated indicator must be coded 0 and 1")
  }
  tt <- data$l1[[tv]]; tt <- tt[!is.na(tt)]
  periods <- sort(unique(tt))
  if (design != "its" && any(periods != round(periods))) stop("the time variable must be in whole periods for a difference in differences or an event study")
  if (!any(periods < start) || !any(periods >= start)) stop("the data need periods before and from the start")
  nm <- function(v) if (v < 0) paste0("M", abs(v)) else format(v, scientific = FALSE)
  created <- character(0)
  have <- function(v) tolower(v) %in% tolower(data$l1vars)
  add <- function(name, expr) {
    name <- paste0(prefix, name)
    if (!have(name)) { data <<- add_variable(data, 1, name, expr); created <<- c(created, name) }
    name
  }
  slope <- function(v, pred = tr, intercept = TRUE, random = FALSE) list(coef = v, predictors = as.list(pred), random = random, intercept = intercept)
  l1 <- character(0); eqs <- list(slope("intercept", random = TRUE)); eff <- NULL; pretrend <- integer(0)
  if (design == "did") {
    pv <- vapply(periods[-1], function(t) add(paste0("P", nm(t)), sprintf("%s == %s", tv, format(t, scientific = FALSE))), "")
    post <- add("POST", sprintf("%s >= %s", tv, format(start, scientific = FALSE)))
    l1 <- c(pv, post)
    eqs <- c(eqs, lapply(pv, function(v) slope(v, pred = NULL)), list(slope(post, intercept = FALSE)))
    eff <- data.frame(l1 = post, l2 = tr, label = paste0("Difference in differences (", toupper(tr), " on the ", toupper(post), " slope)"))
  } else if (design == "event") {
    rel <- periods - start
    if (!ref %in% rel) stop("the reference period ", ref, " (relative to the start) is not in the data")
    ks <- rel[rel != ref]
    ev <- vapply(ks, function(k) add(paste0("E", nm(k)), sprintf("%s == %s", tv, format(k + start, scientific = FALSE))), "")
    l1 <- ev; eqs <- c(eqs, lapply(ev, function(v) slope(v)))
    eff <- data.frame(l1 = ev, l2 = tr, label = sprintf("Period %s%d relative to the start (%s on the %s slope)", ifelse(ks > 0, "+", ""), as.integer(ks), toupper(tr), toupper(ev)))
    pretrend <- which(ks < 0)
  } else {
    tc <- add("TIMEC", sprintf("%s - %s", tv, format(start, scientific = FALSE)))
    post <- add("POST", sprintf("%s >= %s", tv, format(start, scientific = FALSE)))
    pt <- add("PTIME", sprintf("(%s >= %s) * (%s - %s)", tv, format(start, scientific = FALSE), tv, format(start, scientific = FALSE)))
    l1 <- c(tc, post, pt)
    eqs <- c(eqs, list(slope(tc, random = random_slope), slope(post), slope(pt)))
    eff <- if (is.null(tr)) data.frame(l1 = c(tc, post, pt), l2 = "INTRCPT", label = c("Trend before the start", "Change in level at the start", "Change in slope from the start"))
           else data.frame(l1 = c(tc, post, pt), l2 = tr, label = c("Treated minus comparison: trend before the start", "Treated minus comparison: change in level at the start",
                                                                   "Treated minus comparison: change in slope from the start"))
  }
  eqs[[1]]$predictors <- as.list(tr)
  m <- list(outcome = y, level1 = lapply(l1, function(v) list(var = v, center = "none")), level2 = eqs,
            estimation = list(method = "REML", robust = "CR2"))
  spec <- hlm_spec_from_list(m, data)
  list(data = data, spec = spec, model = m, effects = eff, pretrend = pretrend, created = created, treated = tr)
}

#' @export
print.hlm_its_did <- function(x, ...) {
  print(x$fit)
  what <- switch(x$design, did = "Difference in differences", event = "Event study", its = if (is.null(x$treated)) "Interrupted time series (one group)" else "Comparative interrupted time series")
  cat("\n", what, ": the effects of interest (CR2 robust SEs, Satterthwaite d.f.)\n", sep = "")
  cat(sprintf("  %-72s %12s %10s %8s %7s %8s\n", "", "Coefficient", "SE", "t-ratio", "d.f.", "p-value"))
  for (i in seq_len(nrow(x$effects))) with(x$effects[i, ], cat(sprintf("  %-72s %12.6f %10.6f %8.3f %7.2f %8s\n", effect, coefficient, se, t, df, .fmt_p(p))))
  if (!is.null(f <- x$pretrend$htz))
    cat(sprintf("\nParallel trends before the start: the leads all 0, CR2 (HTZ) F = %.4f on %d and %.2f d.f., p-value = %s\n", f$F, as.integer(f$ndf), f$ddf, .fmt_p(f$p)))
  if (length(x$created)) cat("\nNew level-1 variables: ", paste(toupper(x$created), collapse = ", "), "\n", sep = "")
  invisible(x)
}
