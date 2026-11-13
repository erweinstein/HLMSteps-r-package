# Steps 2-4: build the model one choice at a time, as in HLM's model window.
#
# Two-level notation (Raudenbush & Bryk):
#   level 1:  Y_ij  = b0j + b1j*X1_ij + ... + r_ij
#   level 2:  bpj   = g_p0 + g_p1*W1_j + ... + u_pj
# Three-level notation:
#   level 1:  Y_ijk = p0jk + p1jk*a1_ijk + ... + e_ijk
#   level 2:  ppjk  = b_p0k + b_p1k*X1_jk + ... + r_pjk
#   level 3:  bpqk  = g_pq0 + g_pq1*W1_k + ... + u_pqk

.centers <- c("none", "group", "grand")

# Level-1 coefficients in the model (the intercept can be left out) and their
# numbers as HLM prints them: the intercept is 0 and the k-th level-1 predictor
# is k, whether or not the intercept is in the model.
.P <- function(spec) c(if (!is.null(spec$l2[["INTRCPT"]])) "INTRCPT", toupper(spec$l1$var))
.slash <- function(a, b) if (length(b)) paste0(a, "/", b) else character(0)
.pnum <- function(spec, key) match(key, c("INTRCPT", toupper(spec$l1$var))) - 1
# Does an equation have its intercept (gamma_p0, or beta_p0k / gamma_pq0)?
.has_int <- function(eq) !isFALSE(eq$int)
# The terms of an equation, intercept first, with their numbers (0 = intercept)
.eq_terms <- function(eq) {
  t <- c(if (.has_int(eq)) "INTRCPT", toupper(eq$preds))
  stats::setNames(c(if (.has_int(eq)) 0, seq_along(eq$preds)), t)
}

.coef_key <- function(spec, coef) {
  if (is.null(coef) || tolower(coef) %in% c("intercept", "intrcpt", "intrcpt1", "(intercept)")) {
    if (is.null(spec$l2[["INTRCPT"]])) stop("the level-1 intercept has been left out of this model (level1(intercept = FALSE))")
    return("INTRCPT")
  }
  v <- toupper(coef)
  if (!v %in% toupper(spec$l1$var)) stop("'", coef, "' is not a level-1 predictor yet; add it with level1() first")
  v
}

#' Start a model: choose the outcome (step 2)
#' @param data an object from [hlm_data()].
#' @param outcome name of the level-1 outcome variable.
#' @export
hlm_model <- function(data, outcome) {
  stopifnot(inherits(data, "hlm_data"))
  if (inherits(data, "hlm4_data")) return(.hlm4_model(data, outcome))
  if (!outcome %in% data$l1vars) stop("outcome must be a level-1 variable")
  three <- data$levels == 3
  spec <- list(data = data, outcome = outcome, levels = data$levels,
               l1 = data.frame(var = character(0), center = character(0), stringsAsFactors = FALSE),
               l2 = list(), l3 = list(),
               settings = list(method = if (three) "ML" else "REML", tau = "unstructured", compat = FALSE, family = "normal"))
  # HLM's defaults: the intercept varies randomly at every level above 1
  spec$l2[["INTRCPT"]] <- list(preds = character(0), center = character(0), random = TRUE)
  if (three) spec$l3[["INTRCPT/INTRCPT"]] <- list(preds = character(0), center = character(0), random = TRUE)
  class(spec) <- "hlm_spec"
  spec
}

#' Add level-1 predictors (step 3)
#'
#' Each new level-1 coefficient starts out, as in HLM, with an intercept-only
#' level-2 equation and no random effect; change that with [level2()].
#' @param spec model so far.
#' @param vars level-1 variable name(s).
#' @param center "none" (uncentered), "group" (centered on the level-2 unit's mean)
#'   or "grand" (centered on the mean of all level-1 units).
#' @param intercept FALSE to leave the level-1 intercept out of the model (as when
#'   the level-1 predictors are indicators for every group, or a growth model
#'   that starts at zero); TRUE to put it back. NULL (the default) keeps the
#'   current choice. HLM keeps the numbering: without an intercept the first
#'   predictor's coefficient is still beta_1.
#' @export
level1 <- function(spec, vars = character(0), center = "none", intercept = NULL) {
  stopifnot(inherits(spec, "hlm_spec"))
  if (inherits(spec, "hlm4_spec")) return(.h4_level1(spec, vars, center, intercept))
  center <- match.arg(center, .centers)
  if (isFALSE(intercept)) {
    spec$l2[["INTRCPT"]] <- NULL
    if (spec$levels == 3) for (nm in names(spec$l3)) if (startsWith(nm, "INTRCPT/")) spec$l3[[nm]] <- NULL
  } else if (isTRUE(intercept) && is.null(spec$l2[["INTRCPT"]])) {
    spec$l2 <- c(list(INTRCPT = list(preds = character(0), center = character(0), random = TRUE)), spec$l2)
    if (spec$levels == 3) spec$l3 <- c(stats::setNames(list(list(preds = character(0), center = character(0), random = TRUE)), "INTRCPT/INTRCPT"), spec$l3)
  }
  for (v in vars) {
    if (!v %in% spec$data$l1vars) stop("'", v, "' is not a level-1 variable")
    if (v == spec$outcome) stop("the outcome can't also be a predictor")
    key <- toupper(v)
    if (key %in% toupper(spec$l1$var)) {
      spec$l1$center[toupper(spec$l1$var) == key] <- center
    } else {
      spec$l1 <- rbind(spec$l1, data.frame(var = v, center = center, stringsAsFactors = FALSE))
      spec$l2[[key]] <- list(preds = character(0), center = character(0), random = FALSE)
      if (spec$levels == 3) spec$l3[[paste0(key, "/INTRCPT")]] <- list(preds = character(0), center = character(0), random = FALSE)
    }
  }
  spec
}

#' Write the level-2 equation for one level-1 coefficient (step 4)
#'
#' @param spec model so far.
#' @param coef which level-1 coefficient: "intercept" or a level-1 predictor's name.
#' @param predictors level-2 variable(s) predicting it (character(0) for none).
#' @param center centering for each predictor: "none" or "grand" (two-level
#'   models); "none", "grand" or "group" (level-3 unit mean) in three-level models.
#'   One value for all, or one per predictor.
#' @param random TRUE if the coefficient varies randomly over level-2 units
#'   (adds a random effect u), FALSE if not. NULL keeps the current choice.
#' @param category for multinomial outcomes: the category (0 to M - 2) this
#'   equation is for. Without it, the equation applies to every category.
#' @param intercept FALSE to leave out the equation's intercept (the fixed
#'   effect gamma_p0), e.g. for a coefficient with a random effect but no fixed
#'   effect (HLM: delete INTRCPT2 from the equation). NULL keeps the current choice.
#' @param explore level-2 variables to try as candidates for this equation in
#'   HLM's exploratory analysis ("t-to-enter" statistics, printed with the
#'   results; see [exploratory()]). NULL keeps the current choice.
#' @export
level2 <- function(spec, coef = "intercept", predictors = character(0), center = "none", random = NULL, category = NULL,
                   intercept = NULL, explore = NULL) {
  stopifnot(inherits(spec, "hlm_spec"))
  if (inherits(spec, "hlm4_spec")) return(.h4_set(spec, 2, .coef_key(spec, coef), predictors, center, random, intercept, spec$data$l2vars))
  key <- .coef_key(spec, coef)
  if (!is.null(category)) {
    if (!identical(spec$settings$family, "multinomial")) stop("category = applies to multinomial outcomes (set outcome_distribution() first)")
    M <- spec$settings$categories
    if (!category %in% 0:(M - 2)) stop("category must be one of 0 to ", M - 2, " (category ", M - 1, " is the reference)")
    base <- spec; base$settings$family <- "normal"; base$l2cat <- NULL
    eqs <- .cat_spec(spec, category)$l2
    base$l2 <- eqs
    base <- level2(base, coef, predictors, center, random, intercept = intercept)
    spec$l2cat[[as.character(category)]][[key]] <- base$l2[[key]]
    return(spec)
  }
  for (v in predictors) if (!v %in% spec$data$l2vars) stop("'", v, "' is not a level-2 variable")
  center <- rep_len(vapply(center, match.arg, "", .centers), length(predictors))
  if (spec$levels == 2 && any(center == "group")) stop("level-2 predictors can be centered on the grand mean only")
  eq <- spec$l2[[key]]
  eq$preds <- predictors; eq$center <- stats::setNames(center, predictors)
  if (!is.null(random)) eq$random <- isTRUE(random)
  if (!is.null(intercept)) eq$int <- isTRUE(intercept)
  if (!is.null(explore)) { for (v in explore) if (!v %in% spec$data$l2vars) stop("'", v, "' is not a level-2 variable"); eq$explore <- explore }
  spec$l2[[key]] <- eq
  # without category =, a multinomial equation applies to every category
  for (m in names(spec$l2cat)) spec$l2cat[[m]][[key]] <- NULL
  if (spec$levels == 3) {
    keep <- .slash(key, names(.eq_terms(eq)))
    old <- spec$l3
    for (nm in names(old)) if (startsWith(nm, paste0(key, "/")) && !nm %in% keep) spec$l3[[nm]] <- NULL
    for (nm in keep) if (is.null(spec$l3[[nm]]))
      spec$l3[[nm]] <- list(preds = character(0), center = character(0), random = FALSE)
  }
  spec
}

#' Write the level-3 equation for one level-2 coefficient (three-level models)
#'
#' @param coef level-1 coefficient ("intercept" or a level-1 predictor).
#' @param l2coef which coefficient in that level-2 equation: "intercept" or a
#'   level-2 predictor in it.
#' @param intercept FALSE to leave out the equation's intercept (gamma_pq0).
#'   NULL keeps the current choice.
#' @inheritParams level2
#' @export
level3 <- function(spec, coef = "intercept", l2coef = "intercept", predictors = character(0),
                   center = "none", random = NULL, intercept = NULL) {
  if (inherits(spec, "hlm4_spec")) return(.h4_set(spec, 3, .h4_key(spec, paste(coef, l2coef, sep = "/"), 3), predictors, center, random, intercept, spec$data$l3vars))
  stopifnot(inherits(spec, "hlm_spec"), spec$levels == 3)
  key <- .coef_key(spec, coef)
  k2 <- if (tolower(l2coef) %in% c("intercept", "intrcpt", "intrcpt2")) "INTRCPT" else toupper(l2coef)
  if (!k2 %in% names(.eq_terms(spec$l2[[key]])))
    stop("'", l2coef, "' is not in the level-2 equation for ", coef)
  for (v in predictors) if (!v %in% spec$data$l3vars) stop("'", v, "' is not a level-3 variable")
  center <- rep_len(vapply(center, match.arg, "", c("none", "grand")), length(predictors))
  nm <- paste0(key, "/", k2)
  eq <- spec$l3[[nm]]
  eq$preds <- predictors; eq$center <- stats::setNames(center, predictors)
  if (!is.null(random)) eq$random <- isTRUE(random)
  if (!is.null(intercept)) eq$int <- isTRUE(intercept)
  spec$l3[[nm]] <- eq
  spec
}

#' Constrain fixed effects to be equal (HLM's "Constraint of fixed effects")
#'
#' Each argument is a set of fixed effects, named by their labels as printed
#' (e.g. "01" for gamma_01, or "101" in three-level models), that are
#' estimated as one common value. As in HLM, the output lists each set once,
#' under its first member, marked with "*"; the other members are dropped from
#' the table, and their equation's degrees of freedom count only the fixed
#' effects still shown in it. Call with no sets to remove all constraints.
#' Linear (normal-outcome) models only, as yet.
#' @param spec model so far.
#' @param ... character vectors of gamma labels, one per set of equal effects.
#' @examples
#' # gamma_01 = gamma_11 and gamma_02 = gamma_12 (HLM's CONSTRAIN:0,1,2,0,1,2)
#' # constrain_fixed(spec, c("01", "11"), c("02", "12"))
#' @export
constrain_fixed <- function(spec, ...) {
  stopifnot(inherits(spec, "hlm_spec"))
  sets <- list(...)
  if (!length(sets)) { spec$settings$constraints <- NULL; return(spec) }
  sets <- lapply(sets, function(v) sub("^(gamma|g)", "", as.character(v)))
  if (any(lengths(sets) < 2)) stop("each set needs at least two fixed effects")
  spec$settings$constraints <- c(spec$settings$constraints, sets)
  spec
}

# Matrix C mapping the free (constrained) gammas to the full set: gamma = C gamma_free.
.constraint_matrix <- function(sets, labels) {
  if (!length(sets)) return(NULL)
  bad <- setdiff(unlist(sets), labels)
  if (length(bad)) stop("no fixed effect labelled ", paste(bad, collapse = ", "), " (the model's labels are ", paste(labels, collapse = ", "), ")")
  grp <- seq_along(labels)
  for (st in sets) { ids <- match(st, labels); g <- unique(grp[ids]); grp[grp %in% g] <- min(g) }
  free <- unique(grp)
  C <- matrix(0, length(labels), length(free), dimnames = list(labels, labels[free]))
  C[cbind(seq_along(labels), match(grp, free))] <- 1
  C
}

#' Fixed intercepts with random coefficients (FIRC)
#'
#' HLM's FIRC option (manual chapter 19; Bloom, Raudenbush, Weiss & Porter,
#' 2017): each level-2 unit gets its own fixed intercept, treated as a random
#' effect with infinite variance, while the other coefficients can still vary
#' randomly. The level-2 equation for the intercept becomes beta_0j = u_0j
#' with no fixed effects. Two-level linear models.
#'
#' Computation: the unit intercepts are removed by projecting each unit's data
#' onto the space orthogonal to a constant (n_j - 1 rows per unit), and the
#' rest of the model is fitted by full maximum likelihood on the projected
#' data, which is the limit of the likelihood as the intercept variance grows
#' without bound. As in HLM, REML and ML give the same results.
#' @param spec model so far.
#' @param on TRUE to use fixed intercepts, FALSE to go back to a random intercept.
#' @export
firc <- function(spec, on = TRUE) {
  stopifnot(inherits(spec, "hlm_spec"))
  if (spec$levels != 2) stop("FIRC is implemented for two-level models")
  if (is.null(spec$l2[["INTRCPT"]])) stop("FIRC needs the level-1 intercept")
  if (isTRUE(on)) {
    if (length(spec$l2$INTRCPT$preds)) stop("with fixed intercepts the intercept's equation can't have level-2 predictors")
    spec$l2$INTRCPT$int <- FALSE; spec$l2$INTRCPT$random <- TRUE; spec$settings$firc <- TRUE
  } else { spec$l2$INTRCPT$int <- TRUE; spec$settings$firc <- NULL }
  spec
}

# Project each level-2 unit's data onto the complement of a constant: removes
# the fixed unit intercepts (FIRC).
.firc_transform <- function(b) {
  idx <- split(seq_along(b$y), b$g2)
  rows <- list(); Q <- list()
  keep <- colnames(b$Z2) != "INTRCPT"
  Xn <- list(); yn <- list(); Zn <- list(); gn <- list(); cst <- 0
  for (j in seq_along(idx)) {
    i <- idx[[j]]; n <- length(i); if (n < 2) next
    Qj <- qr.Q(qr(matrix(1, n, 1)), complete = TRUE)[, -1, drop = FALSE]
    Xn[[j]] <- crossprod(Qj, b$X[i, , drop = FALSE]); yn[[j]] <- drop(crossprod(Qj, b$y[i]))
    Zj <- crossprod(Qj, b$Z2[i, keep, drop = FALSE])
    # a predictor that doesn't vary within the unit projects to (numerically) zero
    Zj[, sqrt(colSums(Zj^2)) < 1e-8 * pmax(1, sqrt(colSums(b$Z2[i, keep, drop = FALSE]^2)))] <- 0
    Zn[[j]] <- Zj; gn[[j]] <- rep(j, n - 1); cst <- cst + log(2 * pi * n)
  }
  b2 <- b
  b2$X <- do.call(rbind, Xn); b2$y <- unlist(yn); b2$Z2 <- do.call(rbind, Zn); colnames(b2$Z2) <- colnames(b$Z2)[keep]
  b2$Z3 <- matrix(0, length(b2$y), 0); g <- unlist(gn); b2$g2 <- match(g, unique(g))
  b2$firc <- TRUE; b2$n_original <- length(b$y)
  # deviance of the projected data + sum log(2 pi n_j): the likelihood with the
  # unit intercepts integrated out under a flat prior, with one log(2 pi) per
  # unit as for an ordinary random intercept. (HLM's printed FIRC deviance is
  # 1.6 to 1.8 below this in the two models checked; that rest isn't explained.)
  b2$firc_const <- cst
  b2
}

#' Estimation settings (step 5)
#'
#' @param spec model so far.
#' @param points number of adaptive quadrature points per random effect (Bernoulli models).
#' @param method "REML" (restricted maximum likelihood; HLM's default for
#'   two-level models) or "ML" (full maximum likelihood; the only choice in
#'   HLM's three-level program). For Bernoulli, binomial and Poisson outcomes:
#'   "PQL" (HLM's default), "AGQ" (adaptive Gauss-Hermite quadrature), "Laplace"
#'   (first-order Laplace) or "Laplace6" (HLM's sixth-order Laplace
#'   approximation; Bernoulli outcomes only).
#' @param tau "unstructured" (all variances and covariances of the random
#'   effects estimated) or "diagonal" (covariances fixed at 0).
#' @param compat TRUE to print p-values and deviances the way HLM does
#'   (Wilson-Hilferty chi-square p-values, ">.500", deviance computed with
#'   HLM's integer-division constant). FALSE (default) uses exact values.
#' @export
estimation <- function(spec, method = NULL, tau = NULL, compat = NULL, points = NULL) {
  if (!is.null(points)) spec$settings$agq_points <- as.integer(points)
  if (!is.null(method)) {
    if (isTRUE(spec$settings$family %in% c("bernoulli", "binomial", "poisson"))) {
      spec$settings$method <- match.arg(method, c("PQL", "AGQ", "Laplace", "Laplace6"))
    } else spec$settings$method <- match.arg(toupper(method), c("REML", "ML"))
  }
  if (spec$levels == 3 && identical(spec$settings$method, "REML")) {
    message("Note: HLM's three-level program uses full ML only; REML is used here as asked.")
  }
  if (!is.null(tau)) spec$settings$tau <- match.arg(tau, c("unstructured", "diagonal"))
  if (!is.null(compat)) spec$settings$compat <- isTRUE(compat)
  spec
}

# ---------------------------------------------------------------- equations

.greek <- function() {
  if (isTRUE(getOption("hlmsteps.ascii"))) list(b = "b", g = "g", p = "pi", e = "e", r = "r", u = "u", s = "sigma^2", t = "tau", d = "delta")
  else list(b = "\u03b2", g = "\u03b3", p = "\u03c0", e = "e", r = "r", u = "u", s = "\u03c3\u00b2", t = "\u03c4", d = "\u03b4")
}

.cname <- function(v, center, lev, sub = "") {
  V <- toupper(v)
  grp <- c("", "", "j", "k")[lev + 1]
  switch(center, none = paste0(V, sub),
         group = paste0("(", V, sub, " - mean_", if (lev == 1) "j" else "k", "(", V, "))"),
         grand = paste0("(", V, sub, " - mean(", V, "))"))
}

# Describe the coefficients: returns a list with labels used everywhere.
.structure <- function(spec) {
  three <- spec$levels == 3
  rows <- list()
  for (key in .P(spec)) {
    p <- .pnum(spec, key); eq2 <- spec$l2[[key]]
    if (!three) {
      for (s in .eq_terms(eq2)) {
        rows[[length(rows) + 1]] <- data.frame(p = p, q = s, s = NA, l1 = key,
          l2 = if (s == 0) "INTRCPT" else toupper(eq2$preds[s]), l3 = NA_character_,
          label = paste0(p, s), stringsAsFactors = FALSE)
      }
    } else {
      t2 <- .eq_terms(eq2)
      for (k2 in seq_along(t2)) {
        q <- t2[[k2]]; eq3 <- spec$l3[[paste0(key, "/", names(t2)[k2])]]
        for (s in .eq_terms(eq3)) {
          rows[[length(rows) + 1]] <- data.frame(p = p, q = q, s = s, l1 = key, l2 = names(t2)[k2],
            l3 = if (s == 0) "INTRCPT" else toupper(eq3$preds[s]),
            label = paste0(p, q, s), stringsAsFactors = FALSE)
        }
      }
    }
  }
  if (!length(rows)) return(data.frame(p = integer(0), q = integer(0), s = integer(0), l1 = character(0), l2 = character(0),
                                       l3 = character(0), label = character(0), stringsAsFactors = FALSE))
  do.call(rbind, rows)
}

.equations <- function(spec) {
  G <- .greek(); three <- spec$levels == 3
  lv1 <- spec$l1
  sub1 <- if (three) "ijk" else "ij"
  out <- character(0)
  Y <- paste0(toupper(spec$outcome), "_", sub1)
  coefsym <- if (three) G$p else G$b
  unit2 <- if (three) "jk" else "j"
  terms <- if ("INTRCPT" %in% .P(spec)) paste0(coefsym, "0", unit2) else character(0)
  for (i in seq_len(nrow(lv1))) terms <- c(terms, paste0(coefsym, i, unit2, "*", .cname(lv1$var[i], lv1$center[i], 1, paste0("_", sub1))))
  bern <- isTRUE(spec$settings$family %in% c("bernoulli", "binomial", "poisson", "multinomial", "ordinal"))
  if (isTRUE(spec$settings$family %in% c("multinomial", "ordinal"))) {
    M <- spec$settings$categories
    if (spec$settings$family == "multinomial") {
      out <- c(out, "Level-1 model",
               paste0("    Prob[", Y, " = m | ", coefsym, "_", unit2, "] = phi_m", sub1, ",  m = 0, ..., ", M - 1),
               paste0("    log[phi_m", sub1, "/phi_", M - 1, sub1, "] = eta_m", sub1, ",  m = 0, ..., ", M - 2,
                      " (category ", M - 1, " is the reference)"),
               paste0("    eta_m", sub1, " = ", paste(sub(paste0("([0-9]+)(", unit2, ")"), "\\1\\2(m)", terms), collapse = " + ")),
               "    (each category m has its own coefficients, level-2 equations and random effects)")
    } else {
      th <- if (M > 2) paste0(" + ", G$d, "_m") else ""
      out <- c(out, "Level-1 model",
               paste0("    phi*_m", sub1, " = Prob[", Y, " <= m | ", coefsym, "_", unit2, "],  m = 0, ..., ", M - 2),
               paste0("    log[phi*_m", sub1, "/(1 - phi*_m", sub1, ")] = eta_", sub1, th),
               paste0("    eta_", sub1, " = ", paste(terms, collapse = " + ")),
               paste0("    ", G$d, "_0 = 0; thresholds ", G$d, "_1, ..., ", G$d, "_", M - 2, " are fixed effects"))
    }
  } else if (isTRUE(spec$settings$family %in% c("bernoulli", "binomial"))) {
    nn <- if (identical(spec$settings$family, "binomial")) paste0("    ", Y, " | ", coefsym, "_", unit2, " ~ Binomial(", toupper(spec$settings$trials), "_", sub1, ", phi_", sub1, ")") else NULL
    out <- c(out, "Level-1 model", nn,
             paste0("    Prob(", Y, " = 1 | ", coefsym, "_", unit2, ") = phi_", sub1),
             paste0("    log[phi_", sub1, "/(1 - phi_", sub1, ")] = eta_", sub1),
             paste0("    eta_", sub1, " = ", paste(terms, collapse = " + ")))
  } else if (identical(spec$settings$family, "poisson")) {
    ex <- spec$settings$exposure
    out <- c(out, "Level-1 model",
             paste0("    E(", Y, " | ", coefsym, "_", unit2, ") = ", if (!is.null(ex)) paste0(toupper(ex), "_", sub1, "*") else "", "lambda_", sub1),
             paste0("    log[lambda_", sub1, "] = eta_", sub1),
             paste0("    eta_", sub1, " = ", paste(terms, collapse = " + ")))
  } else out <- c(out, "Level-1 model", paste0("    ", Y, " = ", paste(terms, collapse = " + "), " + ", if (three) "e" else "r", "_", sub1))
  out <- c(out, "Level-2 model")
  comb_fixed <- character(0); comb_rand <- character(0)
  x1 <- c("", paste0("*", toupper(lv1$var), "_", sub1))
  orz <- function(rhs) if (length(rhs)) paste(rhs, collapse = " + ") else "0"
  for (key in .P(spec)) {
    p <- .pnum(spec, key); eq <- spec$l2[[key]]
    if (!three) {
      rhs <- if (.has_int(eq)) paste0(G$g, p, "0") else character(0)
      for (s in seq_along(eq$preds)) rhs <- c(rhs, paste0(G$g, p, s, "*", .cname(eq$preds[s], eq$center[s], 2, "_j")))
      if (eq$random) rhs <- c(rhs, paste0("u", p, "j"))
      out <- c(out, paste0("    ", coefsym, p, "j = ", orz(rhs)))
      if (.has_int(eq)) comb_fixed <- c(comb_fixed, paste0(G$g, p, "0", x1[p + 1]))
      for (s in seq_along(eq$preds)) comb_fixed <- c(comb_fixed, paste0(G$g, p, s, "*", toupper(eq$preds[s]), "_j", x1[p + 1]))
      if (eq$random) comb_rand <- c(comb_rand, paste0("u", p, "j", x1[p + 1]))
    } else {
      rhs <- if (.has_int(eq)) paste0(G$b, p, "0k") else character(0)
      for (q in seq_along(eq$preds)) rhs <- c(rhs, paste0(G$b, p, q, "k*", .cname(eq$preds[q], eq$center[q], 2, "_jk")))
      if (eq$random) rhs <- c(rhs, paste0("r", p, "jk"))
      out <- c(out, paste0("    ", G$p, p, "jk = ", orz(rhs)))
      if (eq$random) comb_rand <- c(comb_rand, paste0("r", p, "jk", x1[p + 1]))
    }
  }
  if (three) {
    out <- c(out, "Level-3 model")
    for (key in .P(spec)) {
      p <- .pnum(spec, key); eq2 <- spec$l2[[key]]; t2 <- .eq_terms(eq2)
      x2 <- c("", paste0("*", toupper(eq2$preds), "_jk"))
      for (k2 in seq_along(t2)) {
        q <- t2[[k2]]
        eq3 <- spec$l3[[paste0(key, "/", names(t2)[k2])]]
        rhs <- if (.has_int(eq3)) paste0(G$g, p, q, "0") else character(0)
        for (s in seq_along(eq3$preds)) rhs <- c(rhs, paste0(G$g, p, q, s, "*", .cname(eq3$preds[s], eq3$center[s], 3, "_k")))
        if (eq3$random) rhs <- c(rhs, paste0("u", p, q, "k"))
        out <- c(out, paste0("    ", G$b, p, q, "k = ", orz(rhs)))
        if (.has_int(eq3)) comb_fixed <- c(comb_fixed, paste0(G$g, p, q, "0", x2[q + 1], x1[p + 1]))
        for (s in seq_along(eq3$preds)) comb_fixed <- c(comb_fixed, paste0(G$g, p, q, s, "*", toupper(eq3$preds[s]), "_k", x2[q + 1], x1[p + 1]))
        if (eq3$random) comb_rand <- c(comb_rand, paste0("u", p, q, "k", x2[q + 1], x1[p + 1]))
      }
    }
  }
  comb <- paste0("    ", if (bern) paste0("eta_", sub1) else Y, " = ",
                 paste(c(comb_fixed, comb_rand, if (!bern) paste0(if (three) "e" else "r", "_", sub1)), collapse = " + "))
  out <- c(out, "Combined model", .wrap(comb))
  if (identical(spec$settings$family, "multinomial")) {
    k <- which(out == "Level-2 model"):length(out)
    pat <- paste0("((", G$b, "|", G$g, ")[0-9]+j?|u[0-9]+j)")
    if (length(spec$l2cat)) {
      # category-specific level-2 equations: show each category's model
      blocks <- unlist(lapply(0:(spec$settings$categories - 2), function(m) {
        e <- .equations(.cat_spec(spec, m)); a <- which(e == "Level-2 model"); z <- which(startsWith(e, "    ") | e %in% c("Level-2 model", "Combined model"))
        body <- e[(a + 1):(length(e))]; body <- body[!grepl("has been centered", body)]
        body <- gsub("(m)", paste0("(", m, ")"), body, fixed = TRUE)
        body <- sub(paste0("eta_m", sub1), paste0("eta_", m, sub1), body, fixed = TRUE)
        c(paste0("  Category ", m, ":"), sub("^Combined model$", "  Combined model", body))
      }))
      out <- c(out[seq_len(k[1])], blocks, out[k[length(k)]][grepl("has been centered", out[k[length(k)]])])
    } else {
      out[k] <- gsub(pat, "\\1(m)", out[k])
      out[k] <- sub(paste0("eta_", sub1), paste0("eta_m", sub1), out[k], fixed = TRUE)
    }
  }
  notes <- character(0)
  for (i in seq_len(nrow(lv1))) if (lv1$center[i] != "none")
    notes <- c(notes, paste0(toupper(lv1$var[i]), " has been centered around the ", if (lv1$center[i] == "group") "group mean." else "grand mean."))
  for (p in .P(spec)) { eq <- spec$l2[[p]]; for (v in eq$preds) if (eq$center[[v]] != "none")
    notes <- c(notes, paste0(toupper(v), " has been centered around the ", if (eq$center[[v]] == "group") "group mean." else "grand mean.")) }
  if (three) for (nm in names(spec$l3)) { eq <- spec$l3[[nm]]; for (v in eq$preds) if (eq$center[[v]] != "none")
    notes <- c(notes, paste0(toupper(v), " has been centered around the grand mean.")) }
  c(out, unique(notes))
}

.wrap <- function(s, width = 78, indent = "        ") {
  if (nchar(s) <= width) return(s)
  parts <- strsplit(s, " \\+ ")[[1]]
  lines <- character(0); cur <- parts[1]
  for (p in parts[-1]) {
    if (nchar(cur) + nchar(p) + 3 > width) { lines <- c(lines, paste0(cur, " +")); cur <- paste0(indent, p) }
    else cur <- paste0(cur, " + ", p)
  }
  c(lines, cur)
}

#' @export
print.hlm_spec <- function(x, ...) {
  d <- x$data
  cat("Outcome:", toupper(x$outcome), "  |  ", nrow(d$l1), "level-1 units,", nrow(d$l2), "level-2 units")
  if (x$levels >= 3) cat(",", nrow(d$l3), "level-3 units")
  if (x$levels == 4) cat(",", nrow(d$l4), "level-4 units")
  cat("\nEstimation:", .method_label(x$settings))
  if (x$settings$tau == "diagonal") cat(", diagonal tau")
  if (x$settings$compat) cat(", HLM-compatible p-values and deviance")
  cat("\n\n"); cat(if (inherits(x, "hlm4_spec")) .h4_equations(x) else .equations(x), sep = "\n")
  for (st in x$settings$constraints) cat(paste(paste0(.greek()$g, st), collapse = " = "), "\n")
  cat("\n")
  invisible(x)
}

.method_label <- function(st) {
  fam <- switch(if (is.null(st$family)) "normal" else st$family, poisson = "Poisson outcome, log link", binomial = "binomial outcome, logit link",
                multinomial = paste0("multinomial outcome (", st$categories, " categories), baseline-category logits"),
                ordinal = paste0("ordinal outcome (", st$categories, " categories), cumulative logits"), "Bernoulli outcome, logit link")
  lab <- switch(st$method, REML = "restricted maximum likelihood (REML)", ML = "full maximum likelihood (ML)",
         AGQ = paste0("full maximum likelihood, adaptive Gauss-Hermite quadrature (", if (is.null(st$agq_points)) "default number of" else st$agq_points, " points per random effect); Bernoulli outcome, logit link"),
         Laplace = "full maximum likelihood, first-order Laplace approximation; Bernoulli outcome, logit link",
         Laplace6 = "full maximum likelihood, HLM's sixth-order Laplace approximation (Laplace-6); Bernoulli outcome, logit link",
         PQL = "penalized quasi-likelihood (PQL, full ML on the working model, as in HLM); Bernoulli outcome, logit link")
  sub("Bernoulli outcome, logit link", fam, lab, fixed = TRUE)
}

#' Sampling (design) weights, as in HLM
#'
#' Level-1 and level-2 weights, used the way HLM 8 uses them (`level1weight:`
#' and `level2weight:`), as far as that has been worked out: each weight is
#' normalized to a mean of 1 (level-1 weights over all level-1 units, level-2
#' weights over the level-2 units); when both are given, the level-1 weight is
#' first multiplied by the unit's level-2 weight. The level-1 weight acts as a
#' precision weight (level-1 variance sigma^2 / w), and the level-2 weight
#' scales the covariance of the unit's random effects to T / w.
#'
#' On three test runs (HSB with random weights at level 1, level 2 and both)
#' the estimates agree with HLM's to about 10^-4, with HLM's sigma^2 0.03\%
#' higher, and HLM's deviance formula is reproduced. HLM's exact rule for
#' sigma^2 under weighting has not been found, so treat the last digits as
#' approximate. HLM prints only robust standard errors for weighted runs;
#' [run_model()] gives both. Two-level models only, normal outcomes.
#' @param spec model specification.
#' @param level1 name of the level-1 weight variable (or NULL).
#' @param level2 name of the level-2 weight variable (or NULL).
#' @param normalize normalize the weights as HLM does (TRUE, the default; FALSE
#'   corresponds to HLM's `OVERRIDE_NORMALIZATION:y`).
#' @export
sampling_weights <- function(spec, level1 = NULL, level2 = NULL, normalize = TRUE) {
  stopifnot(inherits(spec, "hlm_spec"))
  if (spec$levels != 2) stop("sampling weights are implemented for two-level models")
  if (!is.null(spec$settings$family) && spec$settings$family != "normal") stop("sampling weights are implemented for normal outcomes")
  if (!is.null(level1) && !level1 %in% spec$data$l1vars) stop("'", level1, "' is not a level-1 variable")
  if (!is.null(level2) && !level2 %in% spec$data$l2vars) stop("'", level2, "' is not a level-2 variable")
  spec$settings$weights <- if (is.null(level1) && is.null(level2)) NULL else list(level1 = level1, level2 = level2, normalize = normalize)
  spec
}
