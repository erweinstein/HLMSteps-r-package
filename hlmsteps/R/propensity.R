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

# Multinomial logistic regression by Newton-Raphson (z coded 1..K, 1 the reference), as
# mmwsteps' .multinom(): the coefficients (a column per other category), their covariance and
# the fitted probabilities.
.ps_multinom <- function(X, z, maxit = 100, tol = 1e-10) {
  n <- nrow(X); p <- ncol(X); K <- max(z); J <- K - 1
  Y <- outer(z, 2:K, "==") * 1
  B <- matrix(0, p, J); ll_old <- -Inf
  hess <- function(P) {
    H <- matrix(0, p * J, p * J)
    for (a in seq_len(J)) for (b in seq_len(J)) {
      wab <- P[, a] * ((a == b) - P[, b])
      H[(a - 1) * p + 1:p, (b - 1) * p + 1:p] <- crossprod(X, X * wab)
    }
    H
  }
  conv <- FALSE
  for (it in seq_len(maxit)) {
    E <- exp(X %*% B); P <- E / (1 + rowSums(E))
    g <- c(crossprod(X, Y - P))
    B <- B + matrix(solve(hess(P), g), p, J)
    E <- exp(X %*% B); P <- E / (1 + rowSums(E))
    ll <- sum(log(cbind(1 - rowSums(P), P)[cbind(seq_len(n), z)]))
    if (!is.finite(ll)) break
    if (abs(ll - ll_old) <= tol * (abs(ll) + tol)) { conv <- TRUE; break }
    ll_old <- ll
  }
  if (!conv) stop("the propensity model's multinomial logistic regression didn't converge (are the groups separated by a covariate?)")
  list(coef = B, vcov = solve(hess(P)), prob = cbind(1 - rowSums(P), P))
}

# Strata of a score in blocks of ceiling(n / k) (ties by order), and the binary MMW-S weights
# for the ATE or ATT (zero in a stratum without one of the groups).
.ps_strata <- function(eta, z, k, estimand) {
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
  list(st = st, wt = wt, strata = strata)
}

# balance: treated minus control, unweighted and weighted, standardized by the pooled SD
.ps_balance <- function(ys, z, wt) {
  do.call(rbind, lapply(names(ys), function(v) {
    y <- ys[[v]]
    sdp <- sqrt((stats::var(y[z == 1]) + stats::var(y[z == 0])) / 2)
    u <- mean(y[z == 1]) - mean(y[z == 0])
    ww <- sum(wt[z == 1] * y[z == 1]) / sum(wt[z == 1]) - sum(wt[z == 0] * y[z == 0]) / sum(wt[z == 0])
    data.frame(covariate = v, diff = u, std = u / sdp, wdiff = ww, wstd = ww / sdp)
  }))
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
#'   `<prefix>_W` (for a multivalued treatment `<prefix>_LOGIT0`, `<prefix>_LOGIT1`, ...).
#' @param within for the two-stage design of Hong & Raudenbush (2006), a level-1 or level-2
#'   variable (such as the school's own treatment, from a first, level-2 run): the strata and
#'   the weights of a level-1 treatment are formed within each of its groups, so the children
#'   are balanced within each kind of school.
#' @param times a level-1 or level-2 weight to multiply the weights by (such as the
#'   school-stage weight from the first run), for the two-stage design's combined weight.
#' @details A treatment with three or more categories (coded 0, 1, 2, ...) gets Hong's (2012)
#'   MMW-S for multivalued treatments: a multinomial logistic propensity model (single level),
#'   each category's cases stratified on the logit of their propensity for that category, and
#'   the weight n_s Pr(Z = z) / n_zs (for the ATE), as mmwsteps' `mmws_multi()` computes them.
#' @return `data` with the new variables and, as attribute `"propensity"`, a list with the
#'   model's coefficients, the strata table, the balance table and the printed text.
#' @references Hong, G. (2012). Marginal mean weighting through stratification: A generalized
#'   method for evaluating multivalued and multiple treatments with nonexperimental data.
#'   Psychological Methods, 17(1), 44-60.
#'   Hong, G. (2010). Marginal mean weighting through stratification:
#'   Adjustment for selection bias in multilevel data. Journal of Educational and
#'   Behavioral Statistics, 35(5), 499-531.
#'   Hong, G., & Raudenbush, S. W. (2006). Evaluating kindergarten retention policy: A
#'   case study of causal inference for multilevel observational data. Journal of the
#'   American Statistical Association, 101(475), 901-910.
#' @export
propensity_weights <- function(data, treatment, covariates, random = FALSE, k = 5, estimand = c("ATE", "ATT"), prefix = "PS",
                               within = NULL, times = NULL) {
  estimand <- match.arg(estimand)
  if (!inherits(data, "hlm_data") || inherits(data, "hlm_data_crossed") || !identical(data$levels, 2))
    stop("propensity weights are for two-level data, as yet")
  if (!is.character(prefix) || length(prefix) != 1 || !grepl("^[A-Za-z][A-Za-z0-9_]*$", prefix)) stop("the prefix must start with a letter and hold only letters, digits and underscores")
  k <- as.integer(k); if (is.na(k) || k < 1 || k > 20) stop("k (the number of strata) must be 1 to 20")
  if (identical(within, "")) within <- NULL
  if (identical(times, "")) times <- NULL
  id <- data$id2; l1 <- data$l1; l2 <- data$l2
  P <- toupper(prefix); nms <- paste0(P, c("_LOGIT", "_STRATUM", "_W"))
  allv <- c(names(l1), names(l2))
  taken <- function(nn) if (any(tolower(nn) %in% tolower(allv))) stop("the data already have a variable named ", nn[tolower(nn) %in% tolower(allv)][1], "; choose another prefix", call. = FALSE)
  taken(nms)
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
  # the two-stage design's variables (a level-1 treatment): groups formed by a variable (such as
  # the school's own treatment) and a weight to multiply in (such as the school-stage weight)
  sv <- list()
  for (a in c("within", "times")) {
    v <- get(a); if (is.null(v)) next
    if (level == 2) stop("two-stage weights are for a level-1 treatment (", a, ")")
    v1 <- low(v, data$l1vars); v2 <- low(v, data$l2vars)
    if (is.na(v1) && is.na(v2)) stop("'", v, "' is not a variable in the data")
    sv[[a]] <- if (!is.na(v1)) list(name = v1, level = 1L) else list(name = v2, level = 2L)
    if (identical(sv[[a]]$name, tr)) stop("the treatment can't be the ", a, " variable")
  }
  # the units' data: level-1 rows with their level-2 values, or the level-2 rows
  D <- if (level == 1) cbind(l1[, c(id, tr, cv[lev == 1]), drop = FALSE], l2[match(l1[[id]], l2[[id]]), cv[lev == 2], drop = FALSE]) else l2[, c(id, tr, cv), drop = FALSE]
  names(D) <- c(id, tr, cv[lev == level], if (level == 1) cv[lev == 2])
  if (!all(stats::complete.cases(D))) stop("the propensity model needs complete data on the treatment and covariates (open the data with missing values deleted, or impute first)")
  sval <- lapply(sv, function(a) if (a$level == 1) l1[[a$name]] else l2[[a$name]][match(l1[[id]], l2[[id]])])
  for (a in names(sval)) if (anyNA(sval[[a]])) stop("the ", a, " variable ", toupper(sv[[a]]$name), " has missing values")
  if (!is.null(sval$times) && any(sval$times < 0)) stop("the weight to multiply in can't be negative")
  z <- D[[tr]]
  if (length(unique(z)) < 2) stop("everyone has the same treatment")
  if (length(unique(z)) > 10) stop("the treatment must be coded 0 and 1, or 0, 1, 2, ... for up to 10 categories")
  if (length(unique(z)) >= 3) return(.ps_multi(data, D, z, tr, cv, level, k, estimand, P, random, sv, taken))
  if (!all(z %in% c(0, 1))) stop("the treatment must be coded 0 and 1")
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
  n <- length(eta)
  ys <- c(list("(logit of the score)" = eta), stats::setNames(lapply(cv, function(v) D[[v]]), toupper(cv)))
  f4 <- function(x) formatC(ifelse(is.nan(x), NA_real_, x), format = "f", digits = 4)
  strata_lines <- function(strata) c(sprintf("  %-8s %10s %10s %10s %10s %10s %10s", "Stratum", "Logit from", "to", "n (Z=0)", "Weight", "n (Z=1)", "Weight"),
           sprintf("  %-8d %10s %10s %10d %10s %10d %10s", strata$stratum, f4(strata$low), f4(strata$high), strata$n0, f4(strata$w0), strata$n1, f4(strata$w1)))
  bal_lines <- function(bal) c(sprintf("  %-22s %12s %12s %12s %12s", "Covariate", "Difference", "Std. diff.", "Weighted", "Std. diff."),
           sprintf("  %-22s %12s %12s %12s %12s", bal$covariate, f4(bal$diff), f4(bal$std), f4(bal$wdiff), f4(bal$wstd)))
  if (is.null(sv$within)) {
    s1 <- .ps_strata(eta, z, k, estimand); st <- s1$st; wt <- s1$wt; strata <- s1$strata
    bal <- .ps_balance(ys, z, wt)
    groups <- NULL
  } else {
    gv <- sval$within; gl <- sort(unique(gv)); st <- integer(n); wt <- numeric(n); strata <- NULL; bal <- NULL; groups <- list()
    for (g in gl) {
      i <- which(gv == g)
      if (length(unique(z[i])) < 2) stop("in the group ", toupper(sv$within$name), " = ", format(g), " everyone has the same treatment")
      s1 <- .ps_strata(eta[i], z[i], k, estimand); st[i] <- s1$st; wt[i] <- s1$wt
      b1 <- .ps_balance(lapply(ys, `[`, i), z[i], s1$wt)
      groups[[length(groups) + 1]] <- list(value = g, n = length(i), n1 = sum(z[i] == 1), strata = s1$strata, balance = b1)
      strata <- rbind(strata, cbind(group = g, s1$strata)); bal <- rbind(bal, cbind(group = g, b1))
    }
  }
  stage <- wt
  if (!is.null(sv$times)) wt <- wt * sval$times
  # the new variables at the treatment's level
  tab <- if (level == 1) "l1" else "l2"; vv <- paste0(tab, "vars")
  data[[tab]][[nms[1]]] <- eta; data[[tab]][[nms[2]]] <- st; data[[tab]][[nms[3]]] <- wt
  data[[vv]] <- c(data[[vv]], nms)
  # the printed summary
  ndrop <- sum(stage == 0)
  txt <- c("Propensity scores and MMW-S weights (Hong, 2010)", "",
           sprintf("Treatment: %s (level %d), %d %s: %d with %s = 0, %d with %s = 1", toupper(tr), level, n, if (level == 1) "level-1 units" else "level-2 units",
                   sum(z == 0), toupper(tr), sum(z == 1), toupper(tr)),
           paste0("Propensity model: ", model),
           sprintf("New variables at level %d: %s (logit of the propensity score), %s (stratum), %s (%s weight%s)", level, nms[1], nms[2], nms[3], estimand,
                   if (!is.null(sv$times)) paste0(", times ", toupper(sv$times$name)) else ""))
  if (!is.null(sv$within)) txt <- c(txt, sprintf("Two-stage design (Hong & Raudenbush, 2006): strata and weights formed within each group of %s (level %d)%s",
                                                  toupper(sv$within$name), sv$within$level,
                                                  if (!is.null(sv$times)) sprintf(", the weights multiplied by %s (level %d)", toupper(sv$times$name), sv$times$level) else ""))
  else if (!is.null(sv$times)) txt <- c(txt, sprintf("The weights are multiplied by %s (level %d)", toupper(sv$times$name), sv$times$level))
  txt <- c(txt, "", "Propensity model (logit scale)",
           sprintf("  %-20s %12s %12s", "Coefficient", "Estimate", "SE"),
           sprintf("  %-20s %12s %12s", coefs$name, f4(coefs$estimate), f4(coefs$se)))
  if (is.null(groups)) {
    txt <- c(txt, "", sprintf("Strata of the logit of the propensity score (%d, in blocks of ceiling(n/k) as MMWS forms them)", k), strata_lines(strata))
    if (ndrop) txt <- c(txt, "", sprintf("  %d %s in strata without one of the groups have weight 0.", ndrop, if (level == 1) "level-1 units" else "level-2 units"))
    txt <- c(txt, "", "Balance: treated minus control (standardized by the pooled within-group SD)", bal_lines(bal))
  } else {
    for (g in groups) {
      txt <- c(txt, "", sprintf("%s = %s: %d level-1 units, %d with %s = 1", toupper(sv$within$name), format(g$value), g$n, g$n1, toupper(tr)),
               sprintf("Strata of the logit of the propensity score (%d, in blocks of ceiling(n/k) within the group)", k), strata_lines(g$strata),
               "Balance within the group: treated minus control (standardized by the pooled within-group SD; stage weights)", bal_lines(g$balance))
    }
    if (ndrop) txt <- c(txt, "", sprintf("  %d level-1 units in strata without one of the groups have weight 0.", ndrop))
    # the cells of the two-stage design: counts and the sums of the weights
    cells <- expand.grid(z = 0:1, group = sort(unique(sval$within)))
    txt <- c(txt, "", "The design's cells: counts and sums of the weights",
             sprintf("  %-14s %-10s %10s %14s", toupper(sv$within$name), toupper(tr), "n", "Sum of weights"),
             vapply(seq_len(nrow(cells)), function(r) { i <- sval$within == cells$group[r] & z == cells$z[r]
               sprintf("  %-14s %-10s %10d %14s", format(cells$group[r]), cells$z[r], sum(i), f4(sum(wt[i]))) }, ""))
  }
  attr(data, "propensity") <- list(level = level, treatment = toupper(tr), estimand = estimand, variables = nms, coefficients = coefs,
                                   strata = strata, balance = bal, n_zero = ndrop, text = txt)
  data
}

# a multivalued treatment (three or more categories, coded 0, 1, 2, ...): Hong's (2012) MMW-S
# for the ATE, the propensity of each category from a multinomial logistic regression (the
# lowest category its reference), each category's cases stratified on the logit of their
# propensity for that category, and weight n_s Pr(Z = z) / n_zs, as mmwsteps' mmws_multi()
.ps_multi <- function(data, D, z, tr, cv, level, k, estimand, P, random, sv, taken) {
  if (random) stop("a random intercept is for a binary treatment, as yet (a multivalued treatment's propensity model is a multinomial logistic regression)")
  if (estimand != "ATE") stop("for a multivalued treatment the weights are for the ATE")
  if (length(sv)) stop("two-stage weights are for a binary treatment, as yet")
  if (any(z != round(z)) || any(z < 0)) stop("a multivalued treatment must be coded 0, 1, 2, ...")
  lv <- sort(unique(z)); K <- length(lv); zi <- match(z, lv); n <- length(z)
  nl <- paste0(P, "_LOGIT", lv); nms <- c(nl, paste0(P, c("_STRATUM", "_W")))
  taken(nms)
  X <- cbind(1, as.matrix(D[, cv, drop = FALSE])); colnames(X) <- c("INTRCPT", toupper(cv))
  fit <- .ps_multinom(X, zi)
  th <- log(fit$prob / (1 - fit$prob))
  pz <- tabulate(zi, K) / n
  st <- matrix(0L, n, K); w <- numeric(n); strata <- NULL
  for (j in seq_len(K)) {
    st[, j] <- as.integer((rank(th[, j], ties.method = "first") - 1) %/% ceiling(n / k) + 1)
    ns <- tabulate(st[, j], k); nzs <- tabulate(st[zi == j, j], k)
    i <- which(zi == j); w[i] <- ns[st[i, j]] * pz[j] / nzs[st[i, j]]
    strata <- rbind(strata, data.frame(category = lv[j], stratum = seq_len(k), n = ns, n_z = nzs,
                                       low = vapply(seq_len(k), function(s) if (any(st[, j] == s)) min(th[st[, j] == s, j]) else NA_real_, 1),
                                       high = vapply(seq_len(k), function(s) if (any(st[, j] == s)) max(th[st[, j] == s, j]) else NA_real_, 1),
                                       weight = ifelse(nzs > 0, ns * pz[j] / pmax(nzs, 1), 0)))
  }
  own <- st[cbind(seq_len(n), zi)]
  coefs <- data.frame(category = rep(lv[-1], each = ncol(X)), name = rep(colnames(X), K - 1), estimate = c(fit$coef), se = sqrt(diag(fit$vcov)))
  # balance: each group's mean against the sample's, in SDs of the sample, before and after weighting
  bal <- do.call(rbind, lapply(cv, function(v) {
    x <- D[[v]]; m <- mean(x); sdv <- stats::sd(x)
    um <- vapply(seq_len(K), function(j) mean(x[zi == j]), 1)
    wm <- vapply(seq_len(K), function(j) { i <- zi == j; sum(w[i] * x[i]) / sum(w[i]) }, 1)
    data.frame(covariate = toupper(v), mean = m, sd = sdv, before = max(abs(um - m)) / sdv, after = max(abs(wm - m)) / sdv,
               t(stats::setNames(wm, paste0("w", lv))), check.names = FALSE)
  }))
  tab <- if (level == 1) "l1" else "l2"; vv <- paste0(tab, "vars")
  for (j in seq_len(K)) data[[tab]][[nl[j]]] <- th[, j]
  data[[tab]][[nms[K + 1]]] <- own; data[[tab]][[nms[K + 2]]] <- w
  data[[vv]] <- c(data[[vv]], nms)
  f4 <- function(x) formatC(ifelse(is.nan(x), NA_real_, x), format = "f", digits = 4)
  what <- if (level == 1) "level-1 units" else "level-2 units"
  txt <- c("Propensity scores and MMW-S weights for a multivalued treatment (Hong, 2012)", "",
           sprintf("Treatment: %s (level %d), %d %s: %s", toupper(tr), level, n, what,
                   paste(sprintf("%d with %s = %s", tabulate(zi, K), toupper(tr), lv), collapse = ", ")),
           sprintf("Propensity model: multinomial logistic regression (maximum likelihood; %s = %s the reference)", toupper(tr), lv[1]),
           sprintf("New variables at level %d: %s (logits of each category's propensity score), %s (stratum on the score of the category received), %s (ATE weight)",
                   level, paste(nl, collapse = ", "), nms[K + 1], nms[K + 2]),
           "", "Propensity model (log-odds of each category against the reference)",
           sprintf("  %-10s %-20s %12s %12s", "Category", "Coefficient", "Estimate", "SE"),
           sprintf("  %-10s %-20s %12s %12s", coefs$category, coefs$name, f4(coefs$estimate), f4(coefs$se)),
           "", sprintf("Strata of each category's score (%d, in blocks of ceiling(n/k) as MMWS forms them); the weight of those who received the category", k),
           sprintf("  %-10s %-8s %10s %10s %10s %10s %10s", "Category", "Stratum", "Logit from", "to", "n", "n (Z=z)", "Weight"),
           sprintf("  %-10s %-8d %10s %10s %10d %10d %10s", strata$category, strata$stratum, f4(strata$low), f4(strata$high), strata$n, strata$n_z, f4(strata$weight)))
  ne <- sum(strata$n_z == 0 & strata$n > 0)
  if (ne) txt <- c(txt, "", sprintf("  %d strata have nobody who received their category.", ne))
  txt <- c(txt, "", "Balance: the largest difference of a group's mean from the sample's mean (in SDs of the sample), and the weighted means",
           sprintf("  %-22s %10s %10s %s", "Covariate", "Before", "After", paste(sprintf("%12s", paste0("Z = ", lv)), collapse = " ")),
           vapply(seq_len(nrow(bal)), function(r) sprintf("  %-22s %10s %10s %s", bal$covariate[r], f4(bal$before[r]), f4(bal$after[r]),
                                                          paste(sprintf("%12s", f4(unlist(bal[r, paste0("w", lv)]))), collapse = " ")), ""))
  attr(data, "propensity") <- list(level = level, treatment = toupper(tr), estimand = "ATE", variables = nms, levels = lv, coefficients = coefs,
                                   strata = strata, balance = bal, n_zero = 0L, text = txt)
  data
}
