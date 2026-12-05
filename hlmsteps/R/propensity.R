# Propensity scores and marginal mean weights through stratification (MMW-S; Hong, 2010) for
# multilevel data, as in Hong & Raudenbush (2005, 2006): the propensity of a level-1 or level-2
# treatment from a logistic regression, at level 1 optionally two-level with a random intercept
# for the level-2 units (its unit-specific linear predictor with their EB intercepts, from
# HLM's level-1 residual file of the PQL fit, FITVAL); strata of the logit of the score in
# blocks of ceiling(n / k), as MMWS forms them; MMW-S weights for the ATE or ATT (zero in a
# stratum without one of the groups); and the covariates' balance before and after weighting.

.ps_logit_fit <- function(X, z) {
  f <- stats::glm.fit(X, z, family = stats::binomial(), control = stats::glm.control(epsilon = 1e-12, maxit = 100))
  if (!f$converged) stop("the propensity model's logistic regression didn't converge (are the groups separated by a covariate?)")
  V <- tryCatch(chol2inv(qr.R(f$qr)), error = function(e) matrix(NA, ncol(X), ncol(X)))
  V <- V[order(f$qr$pivot), order(f$qr$pivot), drop = FALSE]
  list(coef = unname(f$coefficients), se = sqrt(diag(V)), eta = drop(X %*% f$coefficients))
}

#' Propensity scores and MMW-S weights for multilevel data
#'
#' The steps of Hong & Raudenbush's (2005, 2006) analyses of kindergarten retention: a
#' propensity model for a treatment assigned to level-1 units (persons) or level-2 units
#' (e.g. schools), strata of the logit of the propensity score, and marginal mean
#' weights through stratification (Hong, 2010) for the outcome model, with the
#' covariates' balance before and after weighting. The new variables (the logit of the
#' propensity score, the stratum and the weight) are added to the data at the
#' treatment's level, so the weight can be used in [sampling_weights()].
#' @param data data from [hlm_data()] (two levels).
#' @param treatment a 0/1 variable at level 1 or level 2.
#' @param covariates the propensity model's covariates: for a level-1 treatment,
#'   level-1 and level-2 variables; for a level-2 treatment, level-2 variables.
#' @param random for a level-1 treatment, TRUE for a two-level logistic model with a
#'   random intercept for the level-2 units (fitted by PQL, as HLM's default; the scores
#'   include each unit's EB intercept).
#' @param k the number of strata.
#' @param estimand "ATE" or "ATT".
#' @param prefix the new variables' names: `<prefix>_LOGIT`, `<prefix>_STRATUM`,
#'   `<prefix>_W`.
#' @return `data` with the new variables and, as attribute `"propensity"`, a list with the
#'   model's coefficients, the strata table, the balance table and the printed text.
#' @references Hong, G. (2010). Marginal mean weighting through stratification:
#'   Adjustment for selection bias in multilevel data. Journal of Educational and
#'   Behavioral Statistics, 35(5), 499-531.
#'   Hong, G., & Raudenbush, S. W. (2006). Evaluating kindergarten retention policy: A
#'   case study of causal inference for multilevel observational data. Journal of the
#'   American Statistical Association, 101(475), 901-910.
#' @export
propensity_weights <- function(data, treatment, covariates, random = FALSE, k = 5, estimand = c("ATE", "ATT"), prefix = "PS") {
  estimand <- match.arg(estimand)
  if (!inherits(data, "hlm_data") || inherits(data, "hlm_data_crossed") || !identical(data$levels, 2))
    stop("propensity weights are for two-level data, as yet")
  if (!is.character(prefix) || length(prefix) != 1 || !grepl("^[A-Za-z][A-Za-z0-9_]*$", prefix)) stop("the prefix must start with a letter and hold only letters, digits and underscores")
  k <- as.integer(k); if (is.na(k) || k < 1 || k > 20) stop("k (the number of strata) must be 1 to 20")
  id <- data$id2; l1 <- data$l1; l2 <- data$l2
  P <- toupper(prefix); nms <- paste0(P, c("_LOGIT", "_STRATUM", "_W"))
  allv <- c(names(l1), names(l2))
  if (any(tolower(nms) %in% tolower(allv))) stop("the data already have a variable named ", nms[tolower(nms) %in% tolower(allv)][1], "; choose another prefix")
  low <- function(v, vars) vars[match(tolower(v), tolower(vars))]
  tr1 <- low(treatment, data$l1vars); tr2 <- low(treatment, data$l2vars)
  if (is.na(tr1) && is.na(tr2)) stop("'", treatment, "' is not a variable in the data")
  level <- if (!is.na(tr1)) 1L else 2L; tr <- if (level == 1) tr1 else tr2
  if (!length(covariates)) stop("give the propensity model's covariates")
  c1 <- low(covariates, data$l1vars); c2 <- low(covariates, data$l2vars)
  cv <- ifelse(is.na(c1), c2, c1); lev <- ifelse(is.na(c1), 2L, 1L)
  if (anyNA(cv)) stop("not a variable in the data: ", paste(covariates[is.na(cv)], collapse = ", "))
  if (level == 2 && any(lev == 1)) stop("a level-2 treatment's covariates must be level-2 variables (", paste(cv[lev == 1], collapse = ", "), if (sum(lev == 1) == 1) " is" else " are", " at level 1)")
  if (tr %in% cv) stop("the treatment can't be a covariate")
  if (level == 2 && random) stop("a random intercept is for a level-1 treatment")
  # the units' data: level-1 rows with their level-2 values, or the level-2 rows
  D <- if (level == 1) cbind(l1[, c(id, tr, cv[lev == 1]), drop = FALSE], l2[match(l1[[id]], l2[[id]]), cv[lev == 2], drop = FALSE]) else l2[, c(id, tr, cv), drop = FALSE]
  names(D) <- c(id, tr, cv[lev == level], if (level == 1) cv[lev == 2])
  if (!all(stats::complete.cases(D))) stop("the propensity model needs complete data on the treatment and covariates (open the data with missing values deleted, or impute first)")
  z <- D[[tr]]
  if (!all(z %in% c(0, 1))) stop("the treatment must be coded 0 and 1")
  if (length(unique(z)) < 2) stop("everyone has the same treatment")
  # the propensity model
  if (!random) {
    X <- cbind(1, as.matrix(D[, cv, drop = FALSE])); colnames(X) <- c("INTRCPT", toupper(cv))
    pf <- .ps_logit_fit(X, z); eta <- pf$eta
    coefs <- data.frame(name = colnames(X), estimate = pf$coef, se = pf$se)
    model <- "logistic regression (maximum likelihood)"
  } else {
    m <- list(outcome = tr, distribution = list(family = "bernoulli"),
              level1 = lapply(cv[lev == 1], function(v) list(var = v, center = "none")),
              level2 = c(list(list(coef = "intercept", predictors = as.list(cv[lev == 2]), random = TRUE)),
                         lapply(cv[lev == 1], function(v) list(coef = v, predictors = list(), random = FALSE))))
    f <- run_model(hlm_spec_from_list(m, data))
    r1 <- residuals_level1(f)
    if (nrow(r1) != nrow(D)) stop("the propensity model's fit lost records")
    eta <- r1$FITVAL
    g <- f$gamma; se <- sqrt(diag(f$vcov))
    st <- f$build$st
    nm <- toupper(ifelse(st$l1 == "INTRCPT", st$l2, st$l1))
    coefs <- data.frame(name = nm, estimate = unname(g), se = unname(se))
    model <- "two-level logistic regression with a random intercept for the level-2 units (PQL, unit-specific; the scores include the units' EB intercepts)"
  }
  # strata in blocks of ceiling(n / k) of the logit, as MMWS forms them
  n <- length(eta); st <- as.integer((rank(eta, ties.method = "first") - 1) %/% ceiling(n / k) + 1)
  pz <- c(mean(z == 0), mean(z == 1))
  nzs <- table(factor(st, levels = seq_len(k)), factor(z, levels = 0:1)); ns <- rowSums(nzs)
  wt <- vapply(seq_len(n), function(i) {
    s <- st[i]; if (any(nzs[s, ] == 0)) return(0)
    if (estimand == "ATE") ns[s] * pz[z[i] + 1] / nzs[s, z[i] + 1] else if (z[i] == 1) 1 else nzs[s, 2] * pz[1] / (nzs[s, 1] * pz[2])
  }, 1)
  strata <- data.frame(stratum = seq_len(k), n0 = as.vector(nzs[, 1]), n1 = as.vector(nzs[, 2]),
                       low = vapply(seq_len(k), function(s) if (any(st == s)) min(eta[st == s]) else NA_real_, 1),
                       high = vapply(seq_len(k), function(s) if (any(st == s)) max(eta[st == s]) else NA_real_, 1),
                       w0 = vapply(seq_len(k), function(s) { i <- which(st == s & z == 0); if (length(i)) wt[i[1]] else 0 }, 1),
                       w1 = vapply(seq_len(k), function(s) { i <- which(st == s & z == 1); if (length(i)) wt[i[1]] else 0 }, 1))
  # balance: treated minus control, unweighted and weighted, standardized by the pooled SD
  bal <- do.call(rbind, lapply(c("(logit of the score)", cv), function(v) {
    y <- if (v == "(logit of the score)") eta else D[[v]]
    sdp <- sqrt((stats::var(y[z == 1]) + stats::var(y[z == 0])) / 2)
    u <- mean(y[z == 1]) - mean(y[z == 0])
    ww <- sum(wt[z == 1] * y[z == 1]) / sum(wt[z == 1]) - sum(wt[z == 0] * y[z == 0]) / sum(wt[z == 0])
    data.frame(covariate = if (v == "(logit of the score)") v else toupper(v), diff = u, std = u / sdp, wdiff = ww, wstd = ww / sdp)
  }))
  # the new variables at the treatment's level
  tab <- if (level == 1) "l1" else "l2"; vv <- paste0(tab, "vars")
  data[[tab]][[nms[1]]] <- eta; data[[tab]][[nms[2]]] <- st; data[[tab]][[nms[3]]] <- wt
  data[[vv]] <- c(data[[vv]], nms)
  # the printed summary
  f4 <- function(x) formatC(x, format = "f", digits = 4)
  ndrop <- sum(wt == 0)
  txt <- c("Propensity scores and MMW-S weights (Hong, 2010)", "",
           sprintf("Treatment: %s (level %d), %d %s: %d with %s = 0, %d with %s = 1", toupper(tr), level, n, if (level == 1) "level-1 units" else "level-2 units",
                   sum(z == 0), toupper(tr), sum(z == 1), toupper(tr)),
           paste0("Propensity model: ", model),
           sprintf("New variables at level %d: %s (logit of the propensity score), %s (stratum), %s (%s weight)", level, nms[1], nms[2], nms[3], estimand),
           "", "Propensity model (logit scale)",
           sprintf("  %-20s %12s %12s", "Coefficient", "Estimate", "SE"),
           sprintf("  %-20s %12s %12s", coefs$name, f4(coefs$estimate), f4(coefs$se)),
           "", sprintf("Strata of the logit of the propensity score (%d, in blocks of ceiling(n/k) as MMWS forms them)", k),
           sprintf("  %-8s %10s %10s %10s %10s %10s %10s", "Stratum", "Logit from", "to", "n (Z=0)", "Weight", "n (Z=1)", "Weight"),
           sprintf("  %-8d %10s %10s %10d %10s %10d %10s", strata$stratum, f4(strata$low), f4(strata$high), strata$n0, f4(strata$w0), strata$n1, f4(strata$w1)),
           if (ndrop) c("", sprintf("  %d %s in strata without one of the groups have weight 0.", ndrop, if (level == 1) "level-1 units" else "level-2 units")),
           "", "Balance: treated minus control (standardized by the pooled within-group SD)",
           sprintf("  %-22s %12s %12s %12s %12s", "Covariate", "Difference", "Std. diff.", "Weighted", "Std. diff."),
           sprintf("  %-22s %12s %12s %12s %12s", bal$covariate, f4(bal$diff), f4(bal$std), f4(bal$wdiff), f4(bal$wstd)))
  attr(data, "propensity") <- list(level = level, treatment = toupper(tr), estimand = estimand, variables = nms, coefficients = coefs,
                                   strata = strata, balance = bal, n_zero = ndrop, text = txt)
  data
}
