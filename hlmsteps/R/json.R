# A JSON interface for front ends (the HLMSteps app): a model specification as
# a plain list (the same steps the R functions take, in HLM's order), the
# equations as structured terms and MathML, and results as plain lists of every
# table HLM prints. serve() answers requests one JSON line at a time.

# ------------------------------------------------------------------ specs

#' Build a model specification from a plain list (as parsed from JSON)
#'
#' The list follows HLM's steps: `outcome`; optional `distribution`
#' (`family`, `trials`, `exposure`, `overdispersion`); `level1` (a list of
#' `var`, `center`), `intercept` (FALSE to drop the level-1 intercept);
#' `level2` (a list of `coef`, `predictors`, `center`, `random`, `intercept`,
#' and `explore`, candidates for HLM's exploratory analysis);
#' `level3` (a list of `coef`, `l2coef`, `predictors`, `center`, `random`,
#' `intercept`); `estimation` (`method`, `tau`, `compat`, `points`, `supermix`, `hlm_agq`, `gridsearch`,
#' `bayes_modal`, `taylor`, `df`, `robust`; see [estimation()]); `weights`
#' (`level1`, `level2`, `level3`, `normalize`; see [sampling_weights()]);
#' `level1_variance` (predictors of log sigma^2; see [level1_variance()]);
#' `level1_covariance` (`structure`, `occasion`, `variance_predictors`, `compare`;
#' HMLM, see [level1_covariance()]). Every step goes
#' through the usual functions ([hlm_model()], [level1()], [level2()], ...), so
#' the same checks and error messages apply.
#' @param x the list.
#' @param data an object from [hlm_data()].
#' @return an `hlm_spec`.
#' @seealso [hlm_spec_to_list()], [serve()]
#' @export
hlm_spec_from_list <- function(x, data) {
  if (is.null(x$outcome)) stop("the model needs an outcome")
  x <- .canon_names(x, data)
  spec <- hlm_model(data, x$outcome)
  ds <- x$distribution
  if (!is.null(ds$family) && !identical(ds$family, "normal")) {
    spec <- outcome_distribution(spec, ds$family, exposure = ds$exposure, trials = ds$trials,
                                 categories = ds$categories, overdispersion = isTRUE(ds$overdispersion))
  }
  for (t in .as_records(x$level1)) spec <- level1(spec, t$var, center = .or(t$center, "none"))
  if (isFALSE(x$intercept)) spec <- level1(spec, intercept = FALSE)
  for (e in .as_records(x$level2)) {
    pr <- unlist(e$predictors); if (is.null(pr)) pr <- character(0)
    ce <- unlist(e$center); if (is.null(ce)) ce <- "none"
    ex <- unlist(e$explore)
    spec <- level2(spec, .or(e$coef, "intercept"), pr, center = ce, random = e$random, intercept = e$intercept,
                   explore = if (length(ex)) ex, category = e$category)
  }
  for (e in .as_records(x$level3)) {
    pr <- unlist(e$predictors); if (is.null(pr)) pr <- character(0)
    ce <- unlist(e$center); if (is.null(ce)) ce <- "none"
    spec <- level3(spec, .or(e$coef, "intercept"), .or(e$l2coef, "intercept"), pr, center = ce,
                   random = e$random, intercept = e$intercept, category = e$category)
  }
  for (e in .as_records(x$level4)) {
    pr <- unlist(e$predictors); if (is.null(pr)) pr <- character(0)
    ce <- unlist(e$center); if (is.null(ce)) ce <- "none"
    spec <- level4(spec, paste(.or(e$coef, "intercept"), .or(e$l2coef, "intercept"), .or(e$l3coef, "intercept"), sep = "/"),
                   pr, center = ce, random = e$random, intercept = e$intercept)
  }
  if (length(unlist(x$sigma2_fixed))) {   # sigma^2 held fixed (HLM's fixsigma2: in a normal model; four levels)
    if (!identical(spec$levels, 4)) stop("a fixed sigma-squared is available for four-level normal models")
    spec$settings$sigma2_fixed <- as.numeric(unlist(x$sigma2_fixed))
  }
  if (is.character(x$known_variance) && length(x$known_variance) == 1 && nzchar(x$known_variance)) spec <- known_variance(spec, x$known_variance)
  if (length(x$multivariate) && length(unlist(x$multivariate$outcomes)) > 1) {   # HLM2's mhlm:y
    rn <- x$multivariate$random
    spec$.mhlm_pending <- list(outcomes = as.character(unlist(x$multivariate$outcomes)),
                               random = if (length(rn)) lapply(rn, function(r) as.character(unlist(r))), compat = isTRUE(x$multivariate$compat))
  }
  if (length(x$imputation) && length(unlist(x$imputation$m)) && as.integer(unlist(x$imputation$m)) > 1)
    spec$settings$autoimpute <- list(m = as.integer(unlist(x$imputation$m)), aux = as.character(unlist(x$imputation$aux)),
                                     seed = if (length(unlist(x$imputation$seed))) as.integer(unlist(x$imputation$seed)),
                                     method = if (length(unlist(x$imputation$method))) as.character(unlist(x$imputation$method)))
  if (length(x$constraints)) spec <- do.call(constrain_fixed, c(list(spec), lapply(x$constraints, function(s) as.character(unlist(s)))))
  if (isTRUE(x$firc) || (is.list(x$firc) && length(x$firc))) spec <- firc(spec, TRUE, compat = is.list(x$firc) && isTRUE(x$firc$compat))
  es <- x$estimation
  # (until Dec 23, 2026 an ordinal or multinomial model asked for any method but AGQ or Laplace
  # was fitted by PQL without a word; estimation() now refuses it, as the app's engine does)
  # zero-inflated counts: the model for the excess zeros
  zi <- ds$zero_inflation
  if (.or(ds$family, "normal") %in% c("zip", "zinb") && !is.null(zi))
    spec <- zero_inflation(spec, predictors = as.character(unlist(zi$predictors)), random = isTRUE(zi$random))
  if (!is.null(es)) spec <- estimation(spec, method = es$method, tau = es$tau, compat = es$compat, points = es$points,
                                       gridsearch = es$gridsearch, bayes_modal = es$bayes_modal, taylor = es$taylor, df = es$df, robust = es$robust,
                                       supermix = es$supermix, hlm_agq = es$hlm_agq)
  w <- x$weights
  if (!is.null(w) && length(Filter(Negate(is.null), w[c("level1", "level2", "level3")])))
    spec <- sampling_weights(spec, level1 = w$level1, level2 = w$level2, level3 = w$level3,
                             normalize = !isFALSE(w$normalize))
  hv <- unlist(x$level1_variance)
  if (length(hv)) spec <- level1_variance(spec, hv)   # full ML, as in HLM
  hc <- x$level1_covariance
  if (!is.null(hc) && !is.null(hc$structure))         # HMLM / HMLM2 (full ML)
    spec <- level1_covariance(spec, hc$structure, occasion = unlist(hc$occasion),
                              variance_predictors = as.character(unlist(hc$variance_predictors)), compare = !isFALSE(hc$compare))
  if (!is.null(mp <- spec$.mhlm_pending)) { spec$.mhlm_pending <- NULL; spec <- multivariate(spec, mp$outcomes, mp$random, compat = mp$compat) }
  spec
}

.or <- function(a, b) if (is.null(a) || (length(a) == 1 && is.na(a))) b else a

# jsonlite turns an array of objects into a data frame; accept that, a list of lists, or NULL
.as_records <- function(x) {
  if (is.null(x) || !length(x)) return(list())
  if (is.data.frame(x)) return(lapply(seq_len(nrow(x)), function(i) lapply(as.list(x[i, , drop = FALSE]), function(v) if (is.list(v)) v[[1]] else v)))
  x
}

#' The specification as a plain list (for saving, reopening or a front end)
#'
#' The inverse of [hlm_spec_from_list()]: `hlm_spec_from_list(hlm_spec_to_list(s), data)`
#' rebuilds the same model. Two- and three-level models.
#' @param spec an `hlm_spec`.
#' @export
hlm_spec_to_list <- function(spec) {
  # (four-level specs also get `level4`: coef, l2coef, l3coef, predictors, center, random, intercept)
  stopifnot(inherits(spec, "hlm_spec"))
  st <- spec$settings
  vname <- function(key) if (key == "INTRCPT") "intercept" else spec$l1$var[toupper(spec$l1$var) == key][1]
  l2 <- lapply(names(spec$l2), function(key) {
    eq <- spec$l2[[key]]
    Filter(Negate(is.null), list(coef = vname(key), predictors = as.list(eq$preds), center = as.list(unname(eq$center)),
         random = isTRUE(eq$random), intercept = .has_int(eq), explore = if (length(eq$explore)) as.list(eq$explore)))
  })
  # multinomial outcomes: equations set for one category (level2(category = m))
  for (m in names(spec$l2cat)) for (key in names(spec$l2cat[[m]])) {
    eq <- spec$l2cat[[m]][[key]]
    l2[[length(l2) + 1]] <- Filter(Negate(is.null), list(coef = vname(key), predictors = as.list(eq$preds), center = as.list(unname(eq$center)),
      random = isTRUE(eq$random), intercept = .has_int(eq), category = as.integer(m)))
  }
  h4 <- if (inherits(spec, "hlm4_spec")) .h4_spec_lists(spec, vname)
  l3 <- if (!is.null(h4)) h4$level3 else if (spec$levels == 3) lapply(names(spec$l3), function(nm) {
    z <- strsplit(nm, "/")[[1]]; eq <- spec$l3[[nm]]; eq2 <- spec$l2[[z[1]]]
    l2c <- if (z[2] == "INTRCPT") "intercept" else eq2$preds[toupper(eq2$preds) == z[2]][1]
    list(coef = vname(z[1]), l2coef = l2c, predictors = as.list(eq$preds), center = as.list(unname(eq$center)),
         random = isTRUE(eq$random), intercept = .has_int(eq))
  }) else list()
  if (is.null(h4) && spec$levels == 3) for (m in names(spec$l3cat)) for (nm in names(spec$l3cat[[m]])) {
    z <- strsplit(nm, "/")[[1]]; eq <- spec$l3cat[[m]][[nm]]; eq2 <- .cat_spec(spec, as.integer(m))$l2[[z[1]]]
    l2c <- if (z[2] == "INTRCPT") "intercept" else eq2$preds[toupper(eq2$preds) == z[2]][1]
    l3[[length(l3) + 1]] <- list(coef = vname(z[1]), l2coef = l2c, predictors = as.list(eq$preds), center = as.list(unname(eq$center)),
      random = isTRUE(eq$random), intercept = .has_int(eq), category = as.integer(m))
  }
  list(outcome = spec$outcome, levels = spec$levels,
       distribution = Filter(Negate(is.null), list(family = st$family, trials = st$trials, exposure = st$exposure,
                                                   categories = st$categories, overdispersion = st$overdispersion,
                                                   zero_inflation = if (!is.null(st$zi)) list(predictors = as.list(st$zi$predictors), random = isTRUE(st$zi$random)))),
       level1 = lapply(seq_len(nrow(spec$l1)), function(i) list(var = spec$l1$var[i], center = spec$l1$center[i])),
       intercept = "INTRCPT" %in% names(spec$l2),
       level2 = l2, level3 = l3, level4 = if (!is.null(h4)) h4$level4,
       constraints = if (length(st$constraints)) lapply(st$constraints, as.list),
       known_variance = st$vknown, sigma2_fixed = st$sigma2_fixed,
       multivariate = if (!is.null(mh <- st$mhlm)) list(outcomes = as.list(mh$outcomes),
         random = lapply(mh$random, function(r) as.list(ifelse(r == "INTRCPT", "intercept", r))), compat = isTRUE(mh$compat)),
       imputation = if (!is.null(ai <- st$autoimpute)) Filter(Negate(is.null), list(m = ai$m, aux = as.list(ai$aux), seed = ai$seed, method = ai$method)),
       firc = if (isTRUE(st$firc)) list(compat = isTRUE(st$firc_hlm)),
       weights = st$weights, level1_variance = if (length(st$hetero)) as.list(unname(st$hetero)),
       level1_covariance = if (!is.null(h <- st$hmlm)) list(structure = h$structure, occasion = as.list(h$occasion),
                                                            variance_predictors = as.list(h$vpred), compare = isTRUE(h$compare)),
       estimation = Filter(Negate(is.null), list(method = st$method, tau = st$tau, compat = isTRUE(st$compat), points = st$agq_points,
                                                 gridsearch = if (isTRUE(st$ci_gridsearch)) TRUE, bayes_modal = if (isTRUE(st$modal)) TRUE,
                                                 taylor = st$taylor, df = st$df_method, robust = st$robust,
                                                 supermix = if (isTRUE(st$agq_supermix)) TRUE, hlm_agq = if (isTRUE(st$agq_hlm3)) TRUE)))
}

# ------------------------------------------------------------------ equations

#' The model's equations, level by level and combined, as structured terms and MathML
#'
#' For front ends that typeset the equations. Each equation has a left-hand
#' side and a list of terms; a term has a coefficient symbol with its
#' subscript, and possibly a variable (with its subscript and centering). The
#' `mathml` element of each level and of the combined model is ready to put in
#' a web page. Two- and three-level models with normal, Bernoulli, binomial or
#' Poisson outcomes; for other models `text` holds the printed equations.
#' @param spec an `hlm_spec`.
#' @export
hlm_equations <- function(spec) {
  fam <- .or(spec$settings$family, "normal")
  if (inherits(spec, "hlm4_spec")) {
    text <- .h4_equations(spec)
    if (!fam %in% c("normal", "bernoulli", "binomial", "poisson")) return(list(structured = FALSE, text = text))
    return(.h4_equations_structured(spec, text))
  }
  if (fam %in% c("ordinal", "multinomial") && spec$levels %in% 2:3) return(.cat_equations(spec))
  text <- .equations(spec)
  if (!fam %in% c("normal", "bernoulli", "binomial", "poisson", "negbin", "zip", "zinb") || !spec$levels %in% 2:3)
    return(list(structured = FALSE, text = text))
  three <- spec$levels == 3
  G <- list(b = "\u03b2", g = "\u03b3", p = "\u03c0")
  s1 <- if (three) "ijk" else "ij"; u2 <- if (three) "jk" else "j"
  coefsym <- if (three) G$p else G$b
  P <- .P(spec)
  var1 <- function(key) toupper(spec$l1$var[toupper(spec$l1$var) == key][1])
  cen1 <- function(key) spec$l1$center[toupper(spec$l1$var) == key][1]
  term <- function(sym, sub, var = NULL, vsub = NULL, center = "none", kind = "fixed")
    Filter(Negate(is.null), list(sym = sym, sub = sub, var = var, vsub = vsub, center = center, kind = kind))
  nonnormal <- fam != "normal"
  lhs1 <- if (nonnormal) list(sym = "\u03b7", sub = s1) else list(sym = toupper(spec$outcome), sub = s1, var = TRUE)
  # level 1
  t1 <- list()
  for (key in P) {
    p <- .pnum(spec, key)
    t1[[length(t1) + 1]] <- if (key == "INTRCPT") term(coefsym, paste0(p, u2)) else
      term(coefsym, paste0(p, u2), var1(key), s1, cen1(key))
  }
  if (!nonnormal) t1[[length(t1) + 1]] <- term(if (three) "e" else "r", s1, kind = "random")
  level1 <- list(list(lhs = lhs1, terms = t1))
  link <- switch(fam, bernoulli = , binomial = "logit", poisson = , negbin = , zip = , zinb = "log", NULL)
  # level 2 (and 3)
  level2 <- list(); level3 <- list(); comb <- list()
  x1 <- function(key) if (key == "INTRCPT") NULL else list(var = var1(key), vsub = s1, center = cen1(key))
  for (key in P) {
    p <- .pnum(spec, key); eq <- spec$l2[[key]]
    tt <- list()
    if (!three) {
      if (.has_int(eq)) { tt[[length(tt) + 1]] <- term(G$g, paste0(p, 0))
        comb[[length(comb) + 1]] <- c(term(G$g, paste0(p, 0)), list(times = list(x1(key)))) }
      for (s in seq_along(eq$preds)) {
        tt[[length(tt) + 1]] <- term(G$g, paste0(p, s), toupper(eq$preds[s]), "j", eq$center[[s]])
        comb[[length(comb) + 1]] <- c(term(G$g, paste0(p, s), toupper(eq$preds[s]), "j", eq$center[[s]]), list(times = list(x1(key))))
      }
      if (eq$random) tt[[length(tt) + 1]] <- term("u", paste0(p, "j"), kind = "random")
      level2[[length(level2) + 1]] <- list(lhs = list(sym = G$b, sub = paste0(p, "j")), terms = tt)
    } else {
      if (.has_int(eq)) tt[[length(tt) + 1]] <- term(G$b, paste0(p, "0k"))
      for (q in seq_along(eq$preds)) tt[[length(tt) + 1]] <- term(G$b, paste0(p, q, "k"), toupper(eq$preds[q]), "jk", eq$center[[q]])
      if (eq$random) tt[[length(tt) + 1]] <- term("r", paste0(p, "jk"), kind = "random")
      level2[[length(level2) + 1]] <- list(lhs = list(sym = G$p, sub = paste0(p, "jk")), terms = tt)
      t2 <- .eq_terms(eq)
      for (k2 in seq_along(t2)) {
        q <- t2[[k2]]; eq3 <- spec$l3[[paste0(key, "/", names(t2)[k2])]]
        x2 <- if (q == 0) NULL else list(var = toupper(eq$preds[q]), vsub = "jk", center = eq$center[[q]])
        t3 <- list()
        if (.has_int(eq3)) { t3[[length(t3) + 1]] <- term(G$g, paste0(p, q, 0))
          comb[[length(comb) + 1]] <- c(term(G$g, paste0(p, q, 0)), list(times = Filter(Negate(is.null), list(x2, x1(key))))) }
        for (s in seq_along(eq3$preds)) {
          t3[[length(t3) + 1]] <- term(G$g, paste0(p, q, s), toupper(eq3$preds[s]), "k", eq3$center[[s]])
          comb[[length(comb) + 1]] <- c(term(G$g, paste0(p, q, s), toupper(eq3$preds[s]), "k", eq3$center[[s]]),
                                        list(times = Filter(Negate(is.null), list(x2, x1(key)))))
        }
        if (eq3$random) t3[[length(t3) + 1]] <- term("u", paste0(p, q, "k"), kind = "random")
        level3[[length(level3) + 1]] <- list(lhs = list(sym = G$b, sub = paste0(p, q, "k")), terms = t3)
      }
    }
  }
  # random part of the combined model
  for (key in P) {
    p <- .pnum(spec, key); eq <- spec$l2[[key]]
    if (eq$random) comb[[length(comb) + 1]] <- c(term(if (three) "r" else "u", paste0(p, if (three) "jk" else "j"), kind = "random"),
                                                 list(times = Filter(Negate(is.null), list(x1(key)))))
    if (three) {
      t2 <- .eq_terms(eq)
      for (k2 in seq_along(t2)) {
        q <- t2[[k2]]; eq3 <- spec$l3[[paste0(key, "/", names(t2)[k2])]]
        x2 <- if (q == 0) NULL else list(var = toupper(eq$preds[q]), vsub = "jk", center = eq$center[[q]])
        if (eq3$random) comb[[length(comb) + 1]] <- c(term("u", paste0(p, q, "k"), kind = "random"),
                                                      list(times = Filter(Negate(is.null), list(x2, x1(key)))))
      }
    }
  }
  if (!nonnormal) comb[[length(comb) + 1]] <- term(if (three) "e" else "r", s1, kind = "random")
  lev <- list(list(name = "Level-1 model", equations = level1), list(name = "Level-2 model", equations = level2))
  if (three) lev[[3]] <- list(name = "Level-3 model", equations = level3)
  if (nonnormal) {
    pre <- switch(fam,
      bernoulli = c(paste0("Prob(", toupper(spec$outcome), "_", s1, " = 1 | ", coefsym, "_", u2, ") = \u03c6_", s1),
                    paste0("log[\u03c6_", s1, "/(1 - \u03c6_", s1, ")] = \u03b7_", s1)),
      binomial = c(paste0(toupper(spec$outcome), "_", s1, " | ", coefsym, "_", u2, " ~ Binomial(", toupper(.or(spec$settings$trials, "n")), "_", s1, ", \u03c6_", s1, ")"),
                   paste0("log[\u03c6_", s1, "/(1 - \u03c6_", s1, ")] = \u03b7_", s1)),
      poisson = c(paste0("E(", toupper(spec$outcome), "_", s1, " | ", coefsym, "_", u2, ") = \u03bb_", s1),
                  paste0("log[\u03bb_", s1, "] = \u03b7_", s1)),
      trimws(.count_level1_text(spec, paste0(toupper(spec$outcome), "_", s1), coefsym, u2, s1, greek = TRUE)))
    lev[[1]]$link <- link; lev[[1]]$preamble <- pre
    lev[[1]]$preamble_mathml <- if (fam %in% c("negbin", "zip", "zinb")) .count_mml(spec, toupper(spec$outcome), s1, coefsym, u2)
      else .mml_preamble(fam, toupper(spec$outcome), s1, coefsym, u2, if (!is.null(spec$settings$trials)) toupper(spec$settings$trials))
  }
  combined <- list(lhs = lhs1, terms = comb)
  for (i in seq_along(lev)) {
    lev[[i]]$mathml <- .mml_block(lev[[i]]$equations)
    for (k in seq_along(lev[[i]]$equations)) lev[[i]]$equations[[k]]$mathml <- .mml_block(list(lev[[i]]$equations[[k]]))
  }
  notes <- text[grepl("has been centered", text)]
  list(structured = TRUE, levels = lev, combined = c(combined, list(mathml = .mml_wrapped(combined))),
       notes = as.list(notes), text = text)
}

# MathML for the sampling model and link function of a non-normal level-1 model
.mml_preamble <- function(fam, y, s1, coefsym, u2, trials = NULL) {
  mi <- function(x, sub) .mml_sub(paste0("<mi>", x, "</mi>"), sub)
  Y <- .mml_sub(paste0("<mtext>", .mml_esc(y), "</mtext>"), s1)
  b <- mi(coefsym, u2); phi <- mi("\u03c6", s1); lam <- mi("\u03bb", s1); eta <- mi("\u03b7", s1)
  row <- function(l, r) paste0("<mtr><mtd columnalign=\"right\">", l, "</mtd><mtd columnalign=\"left\"><mo>=</mo>", r, "</mtd></mtr>")
  cond <- function(lhs) paste0(lhs, "<mo>|</mo>", b)
  logit <- row(paste0("<mi>log</mi><mrow><mo>[</mo><mstyle displaystyle=\"true\"><mfrac>", phi, "<mrow><mn>1</mn><mo>\u2212</mo>", phi, "</mrow></mfrac></mstyle><mo>]</mo></mrow>"), eta)
  rows <- switch(fam,
    bernoulli = c(row(paste0("<mi>Prob</mi><mrow><mo>(</mo>", Y, "<mo>=</mo><mn>1</mn><mo>|</mo>", b, "<mo>)</mo></mrow>"), phi), logit),
    binomial = c(paste0("<mtr><mtd columnalign=\"right\">", cond(Y), "</mtd><mtd columnalign=\"left\"><mo>\u223c</mo><mi>B</mi><mrow><mo>(</mo>",
                        if (is.null(trials)) mi("m", s1) else .mml_sub(paste0("<mtext>", .mml_esc(trials), "</mtext>"), s1),
                        "<mo>,</mo>", phi, "<mo>)</mo></mrow></mtd></mtr>"), logit),
    poisson = c(row(paste0("<mi>E</mi><mrow><mo>(</mo>", cond(Y), "<mo>)</mo></mrow>"), lam),
                row(paste0("<mi>log</mi><mrow><mo>[</mo>", lam, "<mo>]</mo></mrow>"), eta)))
  paste0("<math display=\"block\"><mtable>", paste(rows, collapse = ""), "</mtable></math>")
}

# MathML for a block of equations (one <math> element with a table of rows)
.mml_esc <- function(s) { s <- gsub("&", "&amp;", s, fixed = TRUE); s <- gsub("<", "&lt;", s, fixed = TRUE); gsub(">", "&gt;", s, fixed = TRUE) }
.mml_sub <- function(base, sub) {
  if (is.null(sub) || !nzchar(sub)) return(base)
  ch <- strsplit(sub, "")[[1]]
  toks <- vapply(ch, function(c) if (grepl("[0-9]", c)) paste0("<mn>", c, "</mn>") else paste0("<mi>", .mml_esc(c), "</mi>"), "")
  paste0("<msub>", base, "<mrow>", paste(toks, collapse = ""), "</mrow></msub>")
}
.mml_var <- function(var, vsub, center) {
  v <- paste0("<mtext>", .mml_esc(var), "</mtext>")
  x <- .mml_sub(v, vsub)
  if (is.null(center) || center == "none") return(x)
  bar <- paste0("<mover>", v, "<mo>\u00af</mo></mover>")
  msub <- if (center == "group") {
    # mean of the unit one level up: SES-bar_.j (two levels) or _.jk / _..k
    s <- strsplit(vsub, "")[[1]]; s[1] <- "\u00b7"; paste(s, collapse = "")
  } else gsub(".", "\u00b7", vsub)
  paste0("<mrow><mo>(</mo>", x, "<mo>\u2212</mo>", .mml_sub(bar, msub), "<mo>)</mo></mrow>")
}
.mml_term <- function(t) {
  out <- .mml_sub(paste0("<mi>", .mml_esc(t$sym), "</mi>"), t$sub)
  if (!is.null(t$pre)) out <- paste0(t$pre, out)   # raw MathML before the symbol (a multiple-membership sum)
  if (!is.null(t$var)) out <- paste0(out, .mml_var(t$var, t$vsub, t$center))
  for (x in t$times) if (!is.null(x$var)) out <- paste0(out, .mml_var(x$var, x$vsub, x$center))
  out
}
.mml_lhs <- function(l) {
  base <- if (isTRUE(l$var)) paste0("<mtext>", .mml_esc(l$sym), "</mtext>") else paste0("<mi>", .mml_esc(l$sym), "</mi>")
  .mml_sub(base, l$sub)
}
# One long equation broken into rows of `per` terms (browsers don't break MathML lines)
.mml_wrapped <- function(e, per = 3) {
  tt <- vapply(e$terms, .mml_term, "")
  if (!length(tt)) return(.mml_block(list(e)))
  grp <- split(tt, ceiling(seq_along(tt) / per))
  rows <- vapply(seq_along(grp), function(i) {
    left <- if (i == 1) .mml_lhs(e$lhs) else ""
    op <- if (i == 1) "<mo>=</mo>" else "<mo>+</mo>"
    paste0("<mtr><mtd columnalign=\"right\">", left, "</mtd><mtd columnalign=\"left\">", op,
           paste(grp[[i]], collapse = "<mo>+</mo>"), "</mtd></mtr>")
  }, "")
  paste0("<math display=\"block\"><mtable>", paste(rows, collapse = ""), "</mtable></math>")
}

.mml_block <- function(eqs) {
  rows <- vapply(eqs, function(e) {
    rhs <- if (length(e$terms)) paste(vapply(e$terms, .mml_term, ""), collapse = "<mo>+</mo>") else "<mn>0</mn>"
    paste0("<mtr><mtd columnalign=\"right\">", .mml_lhs(e$lhs), "</mtd><mtd columnalign=\"left\"><mo>=</mo>", rhs, "</mtd></mtr>")
  }, "")
  paste0("<math display=\"block\"><mtable>", paste(rows, collapse = ""), "</mtable></math>")
}

# ------------------------------------------------------------------ results

#' A fitted model's results as plain lists (every table HLM prints)
#'
#' @param fit a fitted model from [run_model()].
#' @return a list with the model, its equations, the fixed-effects tables
#'   (model-based and robust; population-average ones too for non-normal
#'   outcomes), the variance components, reliabilities, the model for the
#'   level-1 variance and HLM's exploratory analysis when requested,
#'   deviance and parameter count, and `text`, the printed output in HLM's
#'   layout.
#' @export
hlm_results <- function(fit) {
  if (inherits(fit, "hlm_cat_fit")) return(.cat_results(fit))
  if (inherits(fit, "hlm_nested_lap_fit")) return(.slap_nested_results(fit))
  if (inherits(fit, "mhlm_fit")) return(.mhlm_results(fit))
  sm <- summary(fit)
  tab <- function(d) if (is.null(d)) NULL else lapply(seq_len(nrow(d)), function(i) {
    r <- as.list(d[i, , drop = FALSE]); lapply(r, function(v) if (is.factor(v)) as.character(v) else unname(v))
  })
  u <- fit$unit_ols
  rel <- NULL
  if (!is.null(u)) {
    nm <- grep("^reliab", names(u), value = TRUE)
    rel <- stats::setNames(lapply(nm, function(n) as.list(u[[n]])), nm)
  }
  # population-average estimates (non-normal outcomes), as HLM prints them after the unit-specific ones
  pa <- function(robust) {
    p <- fit$population_average
    if (is.null(p) || (robust && isTRUE(p$marginal))) return(NULL)
    tmp <- fit; tmp$gamma <- p$gamma; tmp$vcov <- p$vcov; tmp$vcov_robust <- p$vcov_robust
    tab(fixed_effects(tmp, robust))
  }
  mat <- function(m) if (is.null(m) || !length(m)) NULL else list(names = as.list(colnames(m)), values = lapply(seq_len(nrow(m)), function(i) as.list(unname(m[i, ]))))
  # odds ratios or event-rate ratios for non-normal outcomes
  rat <- function(rows) if (is.null(rows) || identical(.or(fit$family, "normal"), "normal")) rows else .with_ratios(rows)
  list(model = hlm_spec_to_list(fit$spec), equations = hlm_equations(fit$spec),
       method = fit$method, family = .or(fit$family, "normal"), converged = isTRUE(fit$converged),
       count_model = if (inherits(fit, "hlm_count_fit")) .count_results(fit),
       iterations = iteration_info(fit),
       n = fit$n, J = fit$J, K = if (isTRUE(is.na(fit$K))) NULL else fit$K, L = fit$L,
       fixed = rat(tab(sm$fixed)), fixed_robust = if (!inherits(fit, "hlm4_fit")) rat(tab(sm$robust)),
       fixed_pa = rat(pa(FALSE)), fixed_pa_robust = rat(pa(TRUE)), pa_marginal = if (isTRUE(fit$population_average$marginal)) TRUE,
       df_method = fit$small_sample$method, df_boundary = if (isTRUE(fit$small_sample$boundary)) TRUE, robust_method = if (!is.null(fit$cr2)) "CR2", r2 = .r2_json(fit),
       variance = tab(sm$vc),
       reliability = rel, sigma2 = if (length(fit$sigma2) == 1) fit$sigma2 else NULL,
       tau2 = mat(fit$tau2), tau3 = mat(fit$tau3), tau4 = mat(fit$tau4),
       deviance = if (isTRUE(is.finite(sm$deviance))) unname(sm$deviance) else NULL, npar = fit$npar,
       level1_variance = if (!is.null(h <- fit$hetero)) list(
         effects = lapply(seq_along(h$coef), function(i) list(effect = names(h$coef)[i], coefficient = unname(h$coef[i]),
                                                              se = unname(h$se[i]), z = h$z[i], p = h$p[i])),
         deviance_homogeneous = h$deviance_hom, npar_homogeneous = h$npar_hom, chisq = h$chisq, df = h$df, p = h$p_hom),
       # (no units with more than one record, as in a Fay-Herriot model: no test; the engine
       # gives none either)
       homogeneity = tryCatch({ h <- suppressWarnings(homogeneity_test(fit)); if (isTRUE(h$units > 1)) h }, error = function(e) NULL),
       exploratory = if (!is.null(sm$exploratory)) tab(as.data.frame(sm$exploratory)),
       hmlm = .hmlm_results(fit),
       tau_ci = .serve_tau_ci(fit), least_squares = .serve_ls(fit), vcov = .serve_vcov(fit),
       text = utils::capture.output(print(fit)))
}

# HLM2's multivariate model (mhlm:y): each fixed effect row carries its outcome and HLM's
# heading and label ("For INTRCPT1, \u03b20", "W, \u03b301"); the variance table lists the
# variances (the covariances are in tau2, sigma_outcomes and the printed output).
.mhlm_results <- function(fit) {
  G <- .greek(); nm <- names(fit$gamma)
  oc <- sub(": .*", "", nm); rest <- sub("^[^:]*: ", "", nm)
  l1 <- sub("/.*", "", rest); l2 <- sub("^[^/]*/", "", rest)
  rows <- vector("list", length(nm))
  for (i in seq_along(nm)) {
    same <- oc == oc[i]
    p <- match(l1[i], unique(l1[same])) - 1; q <- sum(same[seq_len(i)] & l1[seq_len(i)] == l1[i]) - 1
    head <- if (l1[i] == "INTRCPT1") sprintf("For INTRCPT1, %s%d", G$b, p) else sprintf("For %s slope, %s%d", l1[i], G$b, p)
    rows[[i]] <- Filter(Negate(is.null), list(outcome = oc[i], heading = head, label = sprintf("%s, %s%d%d", l2[i], G$g, p, q),
      effect = nm[i], coefficient = unname(fit$gamma[i]), se = unname(fit$se[i]), t = unname(fit$t[i]), df = unname(fit$df[i]),
      p = unname(fit$p[i]), fmi = if (!is.null(fit$fmi)) unname(fit$fmi[i])))
  }
  vrow <- function(eff, v, se) list(effect = eff, sd = sqrt(max(v, 0)), variance = v, se = se)
  tn <- rownames(fit$Tau); sn <- rownames(fit$Sigma)
  variance <- c(lapply(seq_along(tn), function(k) vrow(paste0(tn[k], ", u"), fit$Tau[k, k], fit$se_Tau[k, k])),
                lapply(seq_along(sn), function(k) vrow(paste0(sn[k], ": level-1, r"), fit$Sigma[k, k], fit$se_Sigma[k, k])))
  mat <- function(m) list(names = as.list(colnames(m)), values = lapply(seq_len(nrow(m)), function(i) as.list(unname(m[i, ]))))
  list(model = hlm_spec_to_list(fit$spec), equations = hlm_equations(fit$spec), method = "ML", family = "normal",
       converged = isTRUE(fit$converged) || !is.null(fit$imputations),
       iterations = tryCatch(iteration_info(fit), error = function(e) NULL), multivariate = list(outcomes = as.list(fit$outcomes), n = fit$n, n_dropped = fit$n_dropped),
       n = fit$n, J = fit$J, fixed = rows, variance = variance, tau2 = mat(fit$Tau), sigma_outcomes = mat(fit$Sigma),
       deviance = if (is.null(fit$imputations)) fit$deviance, npar = fit$npar,
       text = utils::capture.output(print(fit)))
}

# Two-level linear fits by full ML: HLM2's confidence intervals for the variances and
# correlations of the random effects, in their correct form (HLM caps every upper limit
# with the first coefficient's and its correlation intervals use a faulty delta method;
# internals doc 6.19), so compat = FALSE whatever the model's setting.
.serve_tau_ci <- function(fit) {
  if (!inherits(fit, "hlm_fit") || inherits(fit, "hmlm_fit") || !identical(fit$spec$levels, 2) ||
      !identical(.or(fit$family, "normal"), "normal") || !identical(fit$method, "ML") || isTRUE(fit$spec$settings$firc)) return(NULL)
  ci <- tryCatch(tau_confint(fit, compat = FALSE), error = function(e) NULL)
  if (is.null(ci)) return(NULL)
  v <- ci$variance
  pairs <- list()
  nm <- rownames(ci$cor_lower)
  if (length(nm) > 1) for (i in 2:length(nm)) for (j in 1:(i - 1))
    pairs[[length(pairs) + 1]] <- list(a = nm[i], b = nm[j], r = stats::cov2cor(fit$tau2)[i, j], lower = ci$cor_lower[i, j], upper = ci$cor_upper[i, j])
  list(variance = lapply(seq_len(nrow(v)), function(i) list(effect = v$effect[i], tau = v$tau[i], lower = v$lower[i], upper = v$upper[i], df = v$df[i])),
       correlation = pairs)
}

# HLM2's least-squares tables (full output): two-level linear models.
.serve_ls <- function(fit) {
  if (!inherits(fit, "hlm_fit") || inherits(fit, "hmlm_fit") || !identical(fit$spec$levels, 2) ||
      !identical(.or(fit$family, "normal"), "normal") || isTRUE(fit$spec$settings$firc) || !is.null(fit$spec$settings$weights)) return(NULL)
  ls <- tryCatch(least_squares(fit), error = function(e) NULL)
  if (is.null(ls)) return(NULL)
  tab <- function(d) lapply(seq_len(nrow(d)), function(i) lapply(as.list(d[i, , drop = FALSE]), function(v) unname(v)))
  list(sigma2 = ls$sigma2, fixed = tab(ls$fixed), robust = tab(ls$robust), deviance = ls$deviance, npar = ls$npar,
       average_ols = as.list(ls$average_ols))
}

# The covariance matrices HLM writes with "print variance-covariance matrices":
# the fixed effects' (model-based and robust; gamvc.dat, gamvcr.dat) and, under full
# ML, the variance components' (tauvc.dat).
.serve_vcov <- function(fit) {
  m <- function(V, lab) if (is.null(V) || !length(V)) NULL else {
    V <- as.matrix(V); list(names = as.list(lab), values = lapply(seq_len(nrow(V)), function(i) as.list(unname(V[i, ]))))
  }
  lab <- tryCatch(fixed_effects(fit)$effect, error = function(e) NULL)
  if (is.null(lab) || length(lab) != NROW(fit$vcov)) lab <- if (!is.null(names(fit$gamma))) names(fit$gamma) else paste0("g", seq_len(NROW(fit$vcov)))
  s <- fit$se_tau
  vc <- if (!is.null(s$cov) && length(s$pars)) {
    pl <- vapply(s$pars, function(q) switch(q$type, s2 = "sigma2",
      t2 = paste0("tau2[", q$a, ",", q$c, "]"), t3 = paste0("tau3[", q$a, ",", q$c, "]"), q$type), "")
    m(s$cov, pl)
  }
  list(fixed = m(fit$vcov, lab), fixed_robust = m(fit$vcov_robust, lab), varcomp = vc)
}

# ------------------------------------------------------------------ data

# delimited text with a header line (HLM's "/delim" files): comma, tab or blanks
# Delimited text with a header line: comma, semicolon or tab, else blanks. Excel's
# "CSV UTF-8" files begin with a byte-order mark, which is dropped; files saved with
# semicolons (where the decimal mark is a comma) have their decimal commas read as points.
# Names are made syntactic (as read.csv makes them) after trimming; ".", "NA" and empty
# fields are missing. The built-in engine reads them the same way (read_raw).
.read_delim <- function(path) {
  first <- readLines(path, n = 1, warn = FALSE, encoding = "UTF-8")
  if (!length(first)) stop(basename(path), " is empty", call. = FALSE)
  first <- sub("^\ufeff", "", first)
  sep <- if (grepl(",", first)) "," else if (grepl(";", first)) ";" else if (grepl("\t", first)) "\t" else ""
  d <- utils::read.table(path, header = TRUE, sep = sep, quote = "\"", comment.char = "", colClasses = "character",
                         na.strings = c("", "NA", "."), check.names = FALSE, fileEncoding = "UTF-8-BOM",
                         strip.white = TRUE, blank.lines.skip = TRUE)
  names(d) <- make.names(trimws(names(d)), unique = TRUE)
  num <- "^[-+]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][-+]?[0-9]+)?$"
  for (k in seq_along(d)) {
    x <- d[[k]]
    if (sep == ";") { y <- sub(",", ".", x, fixed = TRUE); if (all(is.na(y) | grepl(num, y))) x <- y }
    d[[k]] <- utils::type.convert(x, as.is = TRUE, na.strings = c("", "NA", "."))
  }
  d
}
# The level-2 file made from a level-1 file that holds every level: the ID and the columns
# constant within every level-2 unit (missing counts as a value), one row per unit in the
# order the units first appear. The built-in engine does the same (level2_from_level1).
.l2_from_l1 <- function(l1, id2) {
  i <- which(tolower(names(l1)) == tolower(id2))
  if (length(i) != 1) stop("the level-1 file has no column ", id2, call. = FALSE)
  g <- match(l1[[i]], unique(l1[[i]]))
  const <- vapply(seq_along(l1), function(k) {
    if (k == i) return(FALSE)
    x <- l1[[k]]
    if (all(is.na(x))) return(FALSE)   # left out of the data anyway
    key <- ifelse(is.na(x), "\001NA", as.character(x))
    all(tapply(key, g, function(v) length(unique(v)) == 1L))
  }, TRUE)
  l1[!duplicated(g), c(i, which(const)), drop = FALSE]
}
# The first worksheet of an Excel .xlsx file, read with base R (the file is a zip archive of
# XML parts): the used area's first row holds the names, empty rows are skipped, numbers
# (dates included, as Excel's day numbers) are read from their stored text and TRUE/FALSE as
# 1/0, and error cells and empty cells are missing. Then as .read_delim: syntactic names and
# type.convert. The built-in engine reads the same cells (read_xlsx).
.read_xlsx <- function(path) {
  dir <- tempfile("xlsx"); dir.create(dir); on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  parts <- tryCatch(utils::unzip(path, list = TRUE)$Name, error = function(e) character())
  if (!"xl/workbook.xml" %in% parts) stop(basename(path), " isn't an Excel .xlsx file", call. = FALSE)
  part <- function(f) {
    if (!f %in% parts) return("")
    utils::unzip(path, f, exdir = dir, junkpaths = FALSE)
    x <- readBin(file.path(dir, f), "raw", file.size(file.path(dir, f)))
    x <- rawToChar(x); Encoding(x) <- "UTF-8"; x
  }
  attr1 <- function(tag, a) {
    re <- paste0("\\s", a, "=\"([^\"]*)\"")
    out <- rep(NA_character_, length(tag)); has <- grepl(re, tag, perl = TRUE)
    out[has] <- sub(paste0(".*", re, ".*"), "\\1", tag[has], perl = TRUE); out
  }
  unent <- function(x) {
    x <- gsub("&lt;", "<", x, fixed = TRUE); x <- gsub("&gt;", ">", x, fixed = TRUE)
    x <- gsub("&quot;", "\"", x, fixed = TRUE); x <- gsub("&apos;", "'", x, fixed = TRUE)
    i <- grepl("&#", x, fixed = TRUE)
    if (any(i)) x[i] <- unent_num(x[i])
    gsub("&amp;", "&", x, fixed = TRUE)
  }
  unent_num <- function(x) {
    num <- gregexpr("&#(x[0-9A-Fa-f]+|[0-9]+);", x)
    regmatches(x, num) <- lapply(regmatches(x, num), function(m) vapply(m, function(e) {
      k <- substr(e, 3, nchar(e) - 1)
      intToUtf8(if (startsWith(k, "x")) strtoi(substring(k, 2), 16L) else as.integer(k))
    }, ""))
    x
  }
  texts <- function(x) {   # the text of every <t> in x, joined
    x <- gsub("<rPh\\b.*?</rPh>", "", x, perl = TRUE)
    m <- regmatches(x, gregexpr("<t(\\s[^>]*)?>.*?</t>", x, perl = TRUE))[[1]]
    unent(paste(sub("^<t(\\s[^>]*)?>", "", sub("</t>$", "", m)), collapse = ""))
  }
  wb <- part("xl/workbook.xml"); rels <- part("xl/_rels/workbook.xml.rels")
  sh <- regmatches(wb, regexpr("<sheet\\s[^>]*>", wb))
  if (!length(sh)) stop(basename(path), " has no worksheet", call. = FALSE)
  rid <- attr1(sh, "r:id")
  rl <- regmatches(rels, gregexpr("<Relationship\\s[^>]*>", rels))[[1]]
  tgt <- attr1(rl[attr1(rl, "Id") %in% rid][1], "Target")
  sheet <- if (startsWith(tgt, "/")) substring(tgt, 2) else paste0("xl/", sub("^\\./", "", tgt))
  ss <- part("xl/sharedStrings.xml")
  shared <- if (nzchar(ss)) vapply(regmatches(ss, gregexpr("<si>.*?</si>|<si/>", ss, perl = TRUE))[[1]], texts, "", USE.NAMES = FALSE) else character()
  x <- part(sheet)
  cells <- regmatches(x, gregexpr("<c\\s[^>]*?/>|<c\\s[^>]*>.*?</c>|<c/>|<c>.*?</c>", x, perl = TRUE))[[1]]
  if (!length(cells)) stop(basename(path), ": the first worksheet is empty", call. = FALSE)
  open <- sub(">.*", ">", cells)
  ref <- attr1(open, "r"); type <- attr1(open, "t"); type[is.na(type)] <- "n"
  v <- rep(NA_character_, length(cells)); hv <- grepl("<v>", cells, fixed = TRUE)
  v[hv] <- sub("^.*?<v>(.*?)</v>.*$", "\\1", cells[hv], perl = TRUE)
  val <- rep(NA_character_, length(cells))
  i <- type == "s"; val[i] <- shared[suppressWarnings(as.integer(v[i])) + 1L]
  i <- type == "inlineStr"; val[i] <- vapply(cells[i], texts, "", USE.NAMES = FALSE)
  i <- type %in% c("str", "b", "n", "d"); val[i] <- unent(v[i])
  # cells without a reference follow the one before (rows too)
  rows <- regmatches(x, gregexpr("<row\\s[^>]*?/>|<row\\s[^>]*>.*?</row>|<row>.*?</row>", x, perl = TRUE))[[1]]
  per <- lengths(regmatches(rows, gregexpr("<c\\s[^>]*?/>|<c\\s[^>]*>.*?</c>|<c/>|<c>.*?</c>", rows, perl = TRUE)))
  rown <- suppressWarnings(as.integer(attr1(sub(">.*", ">", rows), "r")))
  for (k in seq_along(rown)) if (is.na(rown[k])) rown[k] <- if (k == 1) 1L else rown[k - 1] + 1L
  row <- rep(rown, per)
  lt <- sub("[0-9]+$", "", ref); u <- unique(lt[!is.na(lt)])
  un <- vapply(u, function(s) { s <- utf8ToInt(s) - 64L; sum(s * 26L^(rev(seq_along(s)) - 1L)) }, 1)
  col <- as.integer(un[match(lt, u)])
  rr0 <- suppressWarnings(as.integer(sub("^[A-Z]+", "", ref)))
  row[!is.na(rr0)] <- rr0[!is.na(rr0)]
  for (k in which(is.na(col))) col[k] <- if (k > 1 && row[k - 1] == row[k]) col[k - 1] + 1L else 1L
  val <- trimws(val); keep <- !is.na(val) & nzchar(val)
  if (!any(keep)) stop(basename(path), ": the first worksheet is empty", call. = FALSE)
  r0 <- min(row[keep]); c0 <- min(col[keep])
  hdr <- keep & row == r0
  nc <- max(col[hdr]) - c0 + 1L
  rr <- sort(unique(row[keep & row > r0]))
  m <- matrix(NA_character_, length(rr), nc)
  ok <- keep & row > r0 & col - c0 < nc
  m[cbind(match(row[ok], rr), col[ok] - c0 + 1L)] <- val[ok]
  nm <- rep("", nc); nm[col[hdr] - c0 + 1L] <- val[hdr]
  d <- as.data.frame(m, stringsAsFactors = FALSE)
  names(d) <- make.names(nm, unique = TRUE)
  for (k in seq_along(d)) d[[k]] <- utils::type.convert(d[[k]], as.is = TRUE, na.strings = c("", "NA", "."))
  d
}
.read_any <- function(path) {
  ext <- tolower(tools::file_ext(path))
  switch(ext,
    csv = , txt = , dat = .read_delim(path),
    xlsx = , xlsm = .read_xlsx(path),
    xls = stop("old Excel .xls files can't be read: save the sheet as .xlsx or .csv", call. = FALSE),
    dta = { if (!requireNamespace("haven", quietly = TRUE)) stop("reading .dta files needs the haven package"); as.data.frame(haven::zap_labels(haven::read_dta(path))) },
    sav = { if (!requireNamespace("haven", quietly = TRUE)) stop("reading .sav files needs the haven package"); as.data.frame(haven::zap_labels(haven::read_sav(path))) },
    xpt = { if (!requireNamespace("haven", quietly = TRUE)) stop("reading .xpt files needs the haven package"); as.data.frame(haven::zap_labels(haven::read_xpt(path))) },
    stop("unsupported file type: .", ext))
}

# HLM's descriptive statistics for each level (as after making the MDM file)
.describe <- function(d) {
  crossed <- inherits(d, "hlm_data_crossed")
  lv <- if (crossed) {
    one <- function(id) d$l1[!duplicated(d$l1[[id]]), , drop = FALSE]
    x <- list(list(name = "level1", df = d$l1, vars = d$l1vars), list(name = "rows", df = one(d$row_id), vars = d$rowvars),
              list(name = "cols", df = one(d$col_id), vars = d$colvars))
    if (identical(d$levels, "hcm3")) x[[4]] <- list(name = "clusters", df = one(d$clus_id), vars = d$clusvars)
    if (identical(d$levels, "hlmhcm")) x[[4]] <- list(name = "level2", df = one(d$id2), vars = d$l2vars)
    x
  } else list(list(name = "level1", df = d$l1, vars = d$l1vars), list(name = "level2", df = d$l2, vars = d$l2vars))
  if (!crossed && d$levels >= 3) lv[[3]] <- list(name = "level3", df = d$l3, vars = d$l3vars)
  if (!crossed && d$levels == 4) lv[[4]] <- list(name = "level4", df = d$l4, vars = d$l4vars)
  stats::setNames(lapply(lv, function(L) list(n = nrow(L$df), variables = lapply(L$vars, function(v) {
    x <- L$df[[v]]
    if (is.numeric(x)) list(name = v, n = sum(!is.na(x)), mean = mean(x, na.rm = TRUE), sd = stats::sd(x, na.rm = TRUE),
                            min = min(x, na.rm = TRUE), max = max(x, na.rm = TRUE))
    else list(name = v, n = sum(!is.na(x)))
  }))), vapply(lv, `[[`, "", "name")) |>
    c(list(missing = .or(d$missing, "delete now"), n_deleted = .or(d$n_deleted, 0)),
      if (length(d$empty)) list(empty = as.list(d$empty)),
      if (length(d$unmatched)) list(unmatched = list(ids = as.list(as.character(d$unmatched$ids)), records = d$unmatched$records)),
      if (crossed) list(crossed = TRUE, row_id = d$row_id, col_id = d$col_id, kind = .or(d$levels, "crossed"),
                        cluster_id = d$clus_id, id2 = d$id2),
      if (!is.null(d$mdm_type)) list(mdm = list(type = d$mdm_type, occasion = as.list(d$mdm_occasion),
                                               neighbors = if (!is.null(d$mdm_neighbors)) nrow(d$mdm_neighbors))))
}

# ------------------------------------------------------------------ server

#' Answer requests from a front end, one JSON line at a time
#'
#' Reads requests from `input` and writes one response line per request to
#' `output`, until a `quit` request or the end of input. Each request is a JSON
#' object with `cmd` and an optional `id`, echoed back with `ok` and either
#' `result` or `error`. Commands:
#' - `ping`: returns the package version.
#' - `load_data`: `name`, `level1`, `level2`, optional `level3` and `level4` (paths to
#'   .csv, .dta or .sav files), `id2`, optional `id3` and `id4`, optional `missing`
#'   ("delete now" or "keep"; see [hlm_data()]); returns HLM's
#'   descriptive statistics for each level.
#'   With an HLM MDM file (`.mdm`) as `level1`, the other levels and IDs come from it
#'   (any of HLM's modules; cross-classified files give cross-classified data, and the
#'   reply's `mdm` gives the module, HMLM's occasion indicators and, for an HLM2 file
#'   with a spatial file, the number of units with neighbours, which are then used as
#'   if opened with `load_neighbors`).
#' - `columns`: `path`; returns the file's column names (to choose ID variables).
#' - `propensity`: `data`, `treatment`, `covariates`, `random`, `k`, `estimand`, `prefix`;
#'   propensity scores, strata and MMW-S weights added to the data
#'   ([propensity_weights()]); returns the data's description and `propensity`.
#' - `compute`: `data`, `level`, `name`, `expr`; adds a variable computed from the level's
#'   variables ([add_variable()]) and returns the data's description, as `load_data`.
#' - `power`: `design` and the parameters of [design_power()] (`params`, an object,
#'   with `delta`, `phi_e`, `power`, `alpha`, `P`), and optionally `curve` (`vary`,
#'   `values`); returns the solved design, its printed text and the power curve.
#' - `load_example`: `name`, `example` ("hsb", the High School and Beyond
#'   data; "eg", the three-level EG data; "hmlm" and "hmlm2", simulated growth
#'   data with incomplete occasions, at two and three levels; "hlm4", simulated
#'   four-level data: occasions within students within classrooms within schools).
#' - `equations`: `data` (a loaded name) and `model` (see
#'   [hlm_spec_from_list()]); returns [hlm_equations()], or the error a step
#'   raised, so a front end can show the equations while the model is built.
#' - `run`: `data` and `model`; fits the model and returns [hlm_results()].
#' - `residuals`: `data`, `model`, `level` ("level1", "level2" or "level3");
#'   returns the residual file as CSV text.
#' - `graph`: `data`, `model`, `x` (a level-1 predictor), optional `at` (level-2
#'   or level-3 predictors, each "quartiles" or values); returns
#'   [plot_level2()]'s lines.
#' - `graph_units`: `kind` ("data": `y` against `x` for `n` units, as
#'   [plot_data()]; "level1": the units' fitted level-1 equations from their EB
#'   coefficients, as [plot_level1()], which needs `model`); returns one line per unit;
#'   with `by` (a level-2 variable) each line's `group` and the `groups`: the variable's
#'   values if it has two, else its lower quartile, middle half and upper quartile.
#' - `bayes`: `data`, `model`, optional `chains`, `iter`, `warmup`, `seed`,
#'   `tau_prior` ("default" or a [bayes_priors()] `tau` choice such as
#'   "huangwand"), `random_effects` ("normal" or "t"), `crossed` (TRUE: `model` is
#'   a cross-classified specification, see [crossed_spec_from_list()]), `ic` (TRUE adds
#'   unit-level PSIS-LOO and WAIC, random effects integrated out); fits the model
#'   with [bayesian()] and returns the posterior summaries and the printed output.
#' - `impute`: `data` (loaded with `missing = "keep"`), `model`, optional `m`,
#'   `method` ("ml", "jm" or "smc"; see [hlm_impute()]) and `aux`; returns
#'   [hlm_results()] for the combined fit, plus `imputation`.
#' - `load_crossed`: `level1`, optional `rows`, `cols` (file paths), `row_id`,
#'   `col_id`: cross-classified (HCM2) data; with `clusters` and `cluster_id`,
#'   HCM3 data (columns nested in clusters); with `level2` and `id2`, HLMHCM data
#'   (level-2 units within cells of rows by columns); `equations_crossed` and
#'   `run_crossed`: `model` as in [crossed_spec_from_list()]; `run_crossed`
#'   returns [crossed_results()]; `residuals_crossed`: `model`, `level` ("row",
#'   "col", "cluster", "level2" or "level1"), the residual files as CSV text.
#'   `load_example` takes "hcm2", "hcm3" and "hlmhcm" too.
#' - `box`: `kind` ("data", with `y`, or "residuals", with `model`), `n`,
#'   `order` ("id" or "median"): box-and-whisker plots by unit.
#' - `coef_ci`: `model`, `coef`, `level`, `n`, `sort`: the units' EB and OLS
#'   coefficients with 95\% intervals ([plot_coef_ci()]).
#' - `resid_scatter`: `model`; the level-1 residuals against the predicted values
#'   (at most 4,000 points), with a lowess curve.
#' - `test`: `data`, `model`, `contrasts` (rows of a contrast matrix, one number
#'   per fixed effect in the printed order); returns [test_fixed()]'s results.
#' - `profile`: `data`, `model`, optional `points`, `lower`, `upper`; returns
#'   [profile_likelihood()] (models with one random coefficient).
#' - `quit`.
#' Needs the jsonlite package.
#' @param input,output connections or file names (standard input and output by
#'   default; standard input is `file("stdin")`, which also works under Rscript).
#' @export
serve <- function(input = file("stdin"), output = stdout()) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) stop("serve() needs the jsonlite package")
  if (!isTRUE(l10n_info()[["UTF-8"]])) suppressWarnings(Sys.setlocale("LC_CTYPE", "C.UTF-8"))
  if (is.character(input)) input <- file(input)
  if (!isOpen(input)) { open(input, "r"); on.exit(close(input), add = TRUE) }
  store <- new.env(parent = emptyenv())
  op <- options(hlmsteps.print_boundary = FALSE); on.exit(options(op), add = TRUE)
  crossed_fit_for <- function(req) {
    key <- paste("crossed", .or(req$data, "data"), jsonlite::toJSON(req$model, auto_unbox = TRUE, null = "null"))
    if (identical(store$.fit_key, key)) return(store$.fit)
    f <- run_crossed(crossed_spec_from_list(req$model, .get_data(store, req$data)), method = req$model$estimation$method,
                     cumulative = isTRUE(req$model$estimation$cumulative), df = req$model$estimation$df)
    store$.fit <- f; store$.fit_key <- key
    f
  }
  # the last fit, so residual files and graphs don't refit the model just run
  fit_for <- function(req) {
    key <- paste(.or(req$data, "data"), jsonlite::toJSON(req$model, auto_unbox = TRUE, null = "null"))
    if (identical(store$.fit_key, key)) return(store$.fit)
    spec <- hlm_spec_from_list(req$model, .get_data(store, req$data))
    # HLM2's spatial dependence model, with the neighbours file loaded by load_neighbors
    if (isTRUE(req$model$spatial)) {
      if (is.null(store$.neighbors)) stop("open the neighbours file first (Other settings > Spatial dependence)")
      spec <- spatial(spec, store$.neighbors)
    }
    pv <- unlist(req$model$plausible_values)
    if (isTRUE(req$model$imputed_files) && length(pv)) stop("give plausible values or multiply imputed data files, not both")
    f <- if (isTRUE(req$model$imputed_files)) {
      if (is.null(store$.imputed)) stop("open the imputed data files first (Basic settings > Multiply imputed data files)")
      hlm_combine(spec, data = c(list(.get_data(store, req$data)), store$.imputed))
    } else if (length(pv)) hlm_combine(spec, outcomes = pv) else run_model(spec)
    store$.fit <- f; store$.fit_key <- key
    f
  }
  reply <- function(id, ok, res = NULL, err = NULL) {
    msg <- list(id = id, ok = ok)
    if (ok) msg$result <- res else msg$error <- err
    writeLines(jsonlite::toJSON(msg, auto_unbox = TRUE, null = "null", na = "null", digits = I(15)), output)
    flush(output)
  }
  repeat {
    line <- readLines(input, n = 1)
    if (!length(line)) break
    if (!nzchar(trimws(line))) next
    req <- tryCatch(jsonlite::fromJSON(line, simplifyVector = FALSE), error = function(e) NULL)
    if (is.null(req)) { reply(NULL, FALSE, err = "the request isn't valid JSON"); next }
    id <- req$id
    if (identical(req$cmd, "quit")) { reply(id, TRUE, "bye"); break }
    # each command runs in its own environment, so a variable it sets can't
    # overwrite `id` (or anything else here)
    res <- tryCatch(local({
      switch(.or(req$cmd, ""),
        ping = list(version = as.character(utils::packageVersion("hlmsteps"))),
        load_data = {
          # an HLM MDM file holds every level
          mdm <- identical(tolower(tools::file_ext(req$level1)), "mdm")
          if (!mdm) {
            l1 <- .read_any(req$level1)
            # no level-2 file: the level-2 variables are the level-1 file's columns that are
            # constant within every level-2 unit (one file with every level)
            l2 <- if (!is.null(req$level2) && nzchar(req$level2)) .read_any(req$level2)
                  else if (is.null(req$level3) || !nzchar(req$level3)) .l2_from_l1(l1, req$id2)
                  else stop("choose the level-2 file (a three-level model needs one)", call. = FALSE)
            l3 <- if (!is.null(req$level3)) .read_any(req$level3)
            l4 <- if (!is.null(req$level4)) .read_any(req$level4)
          }
          # (the level-2 file's own name for the level-2 ID, when it differs)
          id2 <- if (!is.null(req$id2_level2) && nzchar(req$id2_level2) && !identical(req$id2_level2, req$id2)) c(req$id2, req$id2_level2) else req$id2
          d <- if (mdm) hlm_data_mdm(req$level1) else if (!is.null(l4)) hlm_data(l1, l2, l3, id2 = id2, id3 = req$id3, level4 = l4, id4 = req$id4)
               else hlm_data(l1, l2, l3, id2 = id2, id3 = req$id3, missing = .or(req$missing, "delete now"))
          assign(.or(req$name, "data"), d, envir = store); store$.fit_key <- NULL
          # an HLM2 MDM file made with a spatial dependence file holds the neighbours too
          store$.neighbors <- d$mdm_neighbors
          c(.describe(d), if (!mdm && (is.null(req$level2) || !nzchar(req$level2))) list(level2_from_level1 = as.list(names(l2)[-1])))
        },
        columns = list(columns = as.list(names(.read_any(req$path)))),
        load_example = {
          ex <- .or(req$example, "hsb")
          f <- function(n) system.file("extdata", n, package = "hlmsteps")
          d <- switch(ex,
            hsb = hlm_data(utils::read.csv(f("hsb1.csv")), utils::read.csv(f("hsb2.csv")), id2 = "id"),
            # the schools' mean math achievement and its sampling variance (var/n): area-level
            # estimates for a Fay-Herriot (V-known) model
            meta = hlm_data(utils::read.csv(f("meta1.csv")), utils::read.csv(f("meta2.csv")), id2 = "study"),
            ema = hlm_data(utils::read.csv(f("ema1.csv")), utils::read.csv(f("ema2.csv")), id2 = "id"),
            hsb_means = { h1 <- utils::read.csv(f("hsb1.csv"))
                          m <- stats::aggregate(mathach ~ id, h1, mean); v <- stats::aggregate(mathach ~ id, h1, function(z) stats::var(z) / length(z))
                          hlm_data(data.frame(id = m$id, mmath = m$mathach, vmath = v$mathach), utils::read.csv(f("hsb2.csv")), id2 = "id") },
            eg = hlm_data(utils::read.csv(f("eg1.csv.gz")), utils::read.csv(f("eg2.csv.gz")), utils::read.csv(f("eg3.csv")),
                          id2 = "childid", id3 = "schoolid"),
            rd = hlm_data(utils::read.csv(f("sim_rd_l1.csv")), utils::read.csv(f("sim_rd_l2.csv")), id2 = "SCHOOL"),
            its = hlm_data(utils::read.csv(f("sim_its_l1.csv")), utils::read.csv(f("sim_its_l2.csv")), id2 = "SCHOOL"),
            multisite = hlm_data(utils::read.csv(f("sim_multisite_l1.csv")), utils::read.csv(f("sim_multisite_l2.csv")), id2 = "SITE"),
            hmlm = hlm_data(utils::read.csv(f("sim_hmlm_l1.csv")), utils::read.csv(f("sim_hmlm_l2.csv")), id2 = "id"),
            hmlm2 = hlm_data(utils::read.csv(f("sim_hmlm_l1.csv")), utils::read.csv(f("sim_hmlm_l2.csv")), utils::read.csv(f("sim_hmlm_l3.csv")),
                             id2 = "id", id3 = "schid"),
            hlm4 = { r <- function(k) utils::read.csv(f(paste0("sim4_l", k, ".csv")))
                     hlm_data(r(1), r(2), level3 = r(3), level4 = r(4), id2 = "stid", id3 = "clid", id4 = "schid") },
            hcm2 = { r <- function(k) utils::read.csv(f(paste0("sim_hcm2_", k, ".csv")))
                     hlm_data_crossed(r("l1"), r("rows"), r("cols"), row_id = "nb", col_id = "sch") },
            hcm3 = { r <- function(k) utils::read.csv(f(paste0("sim_hcm3_", k, ".csv")))
                     hlm_data_crossed(r("l1"), r("rows"), r("cols"), row_id = "studid", col_id = "tid", clusters = r("clusters"), cluster_id = "schid") },
            hlmhcm = { r <- function(k) utils::read.csv(f(paste0("sim_hlmhcm_", k, ".csv")))
                       hlm_data_crossed(r("l1"), r("rows"), r("cols"), row_id = "schid", col_id = "nid", level2 = r("l2"), id2 = "studid") },
            mm = { r <- function(k) utils::read.csv(f(paste0("mm_", k, ".csv")))
                   hlm_data_mm(r("patients"), paste0("nurse", 1:4), paste0("w", 1:4), member_data = r("nurses"), member_id = "nurse",
                               level2 = r("clinics"), id2 = "clinic") },
            # a multiple-membership multiple-classification example (simulated): students' schools,
            # local authorities and neighbourhoods, each with weights
            mmmc = { r <- function(k) utils::read.csv(f(paste0("mmmc_", k, ".csv")))
                     hlm_data_mm(r("students"), c("school1", "school2"), c("wsch1", "wsch2"), member_data = r("schools"), member_id = "school",
                                 more = list(mm_classification(c("la1", "la2"), c("wla1", "wla2"), data = r("las"), id = "la"),
                                             mm_classification(paste0("nbhd", 1:3), paste0("wnb", 1:3), data = r("neighbourhoods"), id = "nbhd"))) },
            stop("unknown example: ", ex))
          assign(.or(req$name, "data"), d, envir = store); store$.fit_key <- NULL
          if (inherits(d, "hlm_data_mm")) .mm_describe(d) else .describe(d)
        },
        equations = hlm_equations(hlm_spec_from_list(req$model, .get_data(store, req$data))),
        run = {
          r <- hlm_results(fit_for(req))
          pv <- unlist(req$model$plausible_values)
          if (length(pv)) r$plausible_values <- as.list(pv)
          if (isTRUE(req$model$imputed_files)) r$imputed_files <- list(m = length(store$.imputed) + 1, files = as.list(store$.imputed_names))
          r
        },
        load_neighbors = {
          nb <- .read_any(req$path)
          store$.neighbors <- nb; store$.fit_key <- NULL
          list(units = nrow(nb), columns = as.list(names(nb)))
        },
        power = .serve_power(req),
        reliability = .serve_reliability(store, req),
        gee = {
          g <- gee(hlm_spec_from_list(req$model, .get_data(store, req$data)), corstr = .or(req$corstr, "exchangeable"))
          rows <- function(d) lapply(seq_len(nrow(d)), function(i) lapply(as.list(d[i, , drop = FALSE]), function(v) unname(v)))
          list(fixed = rows(g$fixed), phi = g$phi, alpha = g$alpha, iterations = g$iterations, converged = g$converged, corstr = g$corstr,
               family = g$family, n = g$n, J = g$J, outcome = g$outcome, text = as.list(.gee_lines(g)))
        },
        prior_check = {
          sg <- if (is.null(req$sigma)) c(1, 1) else if (is.numeric(unlist(req$sigma))) unlist(req$sigma) else req$sigma
          pr <- bayes_priors(gamma_sd = .or(req$gamma_sd, 1000), sigma = sg, tau = .or(req$tau, "huangwand"), hw_df = req$hw_df, hw_scale = req$hw_scale)
          pc <- prior_check(hlm_spec_from_list(req$model, .get_data(store, req$data)), priors = pr, ndraws = .or(req$ndraws, 200), seed = .or(req$seed, 1))
          t <- pc$table
          list(table = lapply(seq_len(nrow(t)), function(i) lapply(as.list(t[i, , drop = FALSE]), function(v) unname(v))), ndraws = pc$ndraws, seed = pc$seed,
               family = pc$family, gamma_sd = pc$gamma_sd, sigma = pc$sigma, tau = pc$tau, nu = pc$nu, A = as.list(unname(pc$A)), text = as.list(.pc_lines(pc)))
        },
        meta_analysis = {
          m <- meta_analysis(hlm_spec_from_list(req$model, .get_data(store, req$data)), variance = if (length(req$variance) && nzchar(req$variance)) req$variance else req$model$known_variance,
                             method = .or(req$method, "REML"))
          rows <- function(d) lapply(seq_len(nrow(d)), function(i) lapply(as.list(d[i, , drop = FALSE]), function(v) unname(v)))
          list(fixed = rows(m$fixed), tau = m$tau, sigma2_w = m$sigma2_w, typical_v = m$typical_v, i2 = as.list(m$i2), deviance = m$deviance,
               npar = m$npar, tests = rows(m$tests), k = m$k, J = m$J, method = m$method, outcome = m$outcome, text = as.list(.m3_lines(m)))
        },
        poststratify = {
          p <- poststratify(fit_for(req), .read_any(req$cells), unit = if (length(req$unit) && nzchar(req$unit)) req$unit, count = .or(req$count, "N"), conf = .or(req$conf, 0.95))
          y <- as.data.frame(unclass(p))
          list(units = lapply(seq_len(nrow(y)), function(i) lapply(as.list(y[i, , drop = FALSE]), function(v) unname(v))), overall = attr(p, "overall"), conf = attr(p, "conf"))
        },
        location_scale = {
          m <- location_scale(hlm_spec_from_list(req$model, .get_data(store, req$data)), between = unlist(req$between), within = unlist(req$within),
                              random_scale = !identical(req$random_scale, FALSE), association = if (is.character(req$association)) req$association else !identical(req$association, FALSE),
                              points = .or(req$points, 11), stages = isTRUE(req$stages))
          rows <- function(d) if (is.null(d)) NULL else lapply(seq_len(nrow(d)), function(i) lapply(as.list(d[i, , drop = FALSE]), function(v) unname(v)))
          list(mean = rows(m$mean), between = rows(m$between), within = rows(m$within), scale = rows(m$scale), deviance = m$deviance, npar = m$npar,
               aic = m$aic, bic = m$bic, standard = m$standard, stages = rows(m$stages), units = rows(m$units), points = m$points, n = m$n, J = m$J, outcome = m$outcome,
               random_scale = m$random_scale, association = m$association, text = as.list(.ls_lines(m)))
        },
        simulate = {
          sm <- simulate_model(fit_for(req), nsim = .or(req$nsim, 100), gamma = if (length(req$gamma)) unlist(req$gamma),
                               tau = if (length(req$tau)) unlist(req$tau), sigma2 = req$sigma2, alpha = .or(req$alpha, 0.05), seed = .or(req$seed, 1))
          rows <- function(d) lapply(seq_len(nrow(d)), function(i) lapply(as.list(d[i, , drop = FALSE]), function(v) unname(v)))
          list(fixed = rows(sm$fixed), variance = rows(sm$variance), nsim = sm$nsim, failed = sm$failed, not_converged = sm$not_converged,
               J = sm$J, n = sm$n, family = sm$family, text = as.list(utils::capture.output(print(sm))))
        },
        # Dec 8, 2026: tests of variance components, profile-likelihood intervals, influence
        # diagnostics, variance measures for binary and count outcomes, the cluster bootstrap
        vartest = {
          f1 <- fit_for(req)
          f0 <- if (!is.null(req$model0)) run_model(hlm_spec_from_list(req$model0, .get_data(store, req$data)))
          .vt_json(test_variance(f1, f0, bootstrap = .or(req$bootstrap, 0), nsim = .or(req$nsim, 10000), seed = .or(req$seed, 1)))
        },
        profile_ci = .pci_json(profile_ci(fit_for(req), level = .or(req$level, 0.95), likelihood = .or(req$likelihood, "ML"))),
        influence = .inf_json(unit_influence(fit_for(req), level = req$level)),
        variance_measures = .vm_json(variance_measures(fit_for(req))),
        shrinkage = .shr_json(shrinkage(fit_for(req), tau_scale = .or(req$tau_scale, 1))),
        centering = .cs_json(centering_slopes(fit_for(req), req$x)),
        pa_curves = .pa_json(pa_curves(fit_for(req), req$x, n_units = .or(req$n_units, 25), points = .or(req$points, 41), seed = .or(req$seed, 1))),
        bootstrap = .boot_json(cluster_bootstrap(fit_for(req), B = .or(req$B, 1000), type = .or(req$type, "cluster"), level = .or(req$level, 0.95),
                                                 seed = .or(req$seed, 1), keep = .or(req$keep, 20))),
        propensity = {
          nm <- .or(req$data, "data"); d <- .get_data(store, nm)
          d <- propensity_weights(d, req$treatment, unlist(req$covariates), random = isTRUE(req$random), k = .or(req$k, 5),
                                  estimand = .or(req$estimand, "ATE"), prefix = .or(req$prefix, "PS"),
                                  within = req$within, times = req$times)
          ps <- attr(d, "propensity"); attr(d, "propensity") <- NULL
          assign(nm, d, envir = store); store$.fit_key <- NULL
          c(.describe(d), list(propensity = ps))
        },
        select = {
          nm <- .or(req$data, "data"); d <- .get_data(store, nm)
          d <- select_cases(d, as.numeric(.or(req$level, 1)), req$expr)
          assign(nm, d, envir = store); store$.fit_key <- NULL
          s <- d$selected[[length(d$selected)]]
          c(.describe(d), list(selected = list(before = s$before, after = s$after)))
        },
        compute = {
          nm <- .or(req$data, "data"); d <- .get_data(store, nm)
          d <- add_variable(d, as.numeric(.or(req$level, 1)), req$name, req$expr)
          assign(nm, d, envir = store); store$.fit_key <- NULL
          .describe(d)
        },
        multisite = {
          d <- .get_data(store, req$data)
          m <- if (identical(req$kind, "iv")) multisite_iv(d, req$outcome, req$instrument, req$treatment, compat = isTRUE(req$compat))
               else multisite_itt(d, req$outcome, req$treatment, compat = isTRUE(req$compat))
          list(kind = .or(req$kind, "itt"), text = utils::capture.output(print(m)))
        },
        rd = {
          d <- .get_data(store, req$data)
          nz <- function(v) if (is.null(v) || identical(v, "")) NULL else v
          r <- rd_multilevel(d, req$outcome, req$running, cutoff = as.numeric(.or(req$cutoff, 0)), treatment = nz(req$treatment),
                             side = .or(req$side, "below"), bandwidth = if (is.null(req$bandwidth)) Inf else as.numeric(req$bandwidth),
                             order = as.integer(.or(req$order, 2)), kernel = .or(req$kernel, "uniform"), peer = nz(req$peer),
                             covariates = if (length(req$covariates)) unlist(req$covariates) else NULL, bins = as.integer(.or(req$bins, 20)))
          list(text = utils::capture.output(print(r)), cutoff = r$cutoff, outcome = r$outcome, running = r$running, treatment = r$treatment,
               bins = r$bins, curve = r$curve)
        },
        residuals = .serve_residuals(fit_for(req), .or(req$level, "level2"), .or(req$format, "csv")),
        graph = .serve_graph(fit_for(req), req$x, req$at, .or(req$points, 50)),
        graph_units = .serve_graph_units(store, req, fit_for),
        box = .serve_box(store, req, fit_for),
        coef_ci = {
          f <- .graphable(fit_for(req))
          g <- plot_coef_ci(f, .or(req$coef, "intercept"), level = .or(req$level, 2), n = .or(req$n, 30),
                            sort = .or(req$sort, "id"), plot = FALSE)
          idv <- if (isTRUE(req$level == 3)) f$spec$data$id3 else f$spec$data$id2   # (not `id`: that is the request's)
          list(x = toupper(idv), coef = .or(req$coef, "intercept"),
               rows = lapply(seq_len(nrow(g)), function(i) lapply(as.list(g[i, ]), function(v) if (is.factor(v)) as.character(v) else unname(v))))
        },
        resid_scatter = {
          r <- .l1_resid(.graphable(fit_for(req))); lo <- stats::lowess(r$fitted, r$residual)
          keep <- if (nrow(r) > 4000) unique(round(seq(1, nrow(r), length.out = 4000))) else seq_len(nrow(r))   # spread over the file
          th <- unique(round(seq(1, length(lo$x), length.out = min(200, length(lo$x)))))
          list(x = r$fitted[keep], y = r$residual[keep], n = nrow(r), shown = length(keep),
               lowess = list(x = lo$x[th], y = lo$y[th]))
        },
        bayes = {
          crossed <- isTRUE(req$crossed)
          # (until Dec 4, 2026 the sampler used the first outcome or data set alone)
          if (length(unlist(req$model$plausible_values)) || isTRUE(req$model$imputed_files))
            stop("Bayesian estimation isn't available with plausible values or multiply imputed data files")
          spec <- if (crossed) crossed_spec_from_list(req$model, .get_data(store, req$data)) else hlm_spec_from_list(req$model, .get_data(store, req$data))
          sg <- unlist(req$sigma)
          if (!is.null(sg) && (length(sg) != 2 || !is.numeric(sg) || any(!(sg > 0)))) stop("the inverse-gamma prior's shape and rate must be positive")
          if (!is.null(req$gamma_sd) && !(is.numeric(req$gamma_sd) && req$gamma_sd > 0)) stop("gamma_sd must be a positive number")
          pr <- bayes_priors(gamma_sd = .or(req$gamma_sd, 1000), sigma = if (is.null(sg)) "uniform" else sg,
                             tau = if (is.null(req$tau_prior) || identical(req$tau_prior, "default")) "auto" else req$tau_prior, hw_df = req$hw_df, hw_scale = req$hw_scale)
          bs <- bayesian(spec, chains = .or(req$chains, 3), iter = .or(req$iter, 2000), warmup = .or(req$warmup, 1000),
                         priors = pr, seed = .or(req$seed, 1), random_effects = .or(req$random_effects, "normal"), t_df = .or(req$t_df, 4))
          b <- if (crossed) run_crossed(bs) else run_model(bs)
          ic <- if (isTRUE(req$ic) && !crossed) {
            # unit by unit, random effects integrated out: for comparing random-effects structures
            l <- psis_loo(b, "marginal"); w <- waic(b, "marginal")
            list(looic = l$looic, se_looic = 2 * l$se_elpd, p_loo = l$p_loo, max_k = max(l$pareto_k), k_threshold = l$k_threshold,
                 n_high_k = sum(l$pareto_k > l$k_threshold), waic = w$waic, p_waic = w$p_waic, pointwise = l$pointwise)
          }
          sm <- b$summary
          vc <- sm[sm$parameter == "sigma2" | grepl("^tau", sm$parameter), , drop = FALSE]
          tab <- function(d) lapply(seq_len(nrow(d)), function(i) lapply(as.list(d[i, , drop = FALSE]), function(v) if (is.factor(v)) as.character(v) else unname(v)))
          # posterior predictive check (Dec 5): the statistics' table, each statistic's replicated values and the printout
          ppc <- if (!is.null(req$ppc) && !isFALSE(req$ppc)) {
            o <- if (is.list(req$ppc)) req$ppc else list()
            pc <- posterior_check(b, ndraws = .or(o$ndraws, 200), type = .or(o$type, "conditional"), seed = .or(o$seed, 1))
            list(table = tab(pc$table), type = pc$type, ndraws = pc$ndraws, seed = pc$seed, units = pc$units,
                 replicated = lapply(seq_len(ncol(pc$replicated)), function(k) as.list(unname(pc$replicated[, k]))), text = .ppc_lines(pc))
          }
          # derived quantities, unit rankings and the draws for trace and rank plots (Dec 18)
          dv <- bayes_derived(b)
          bf <- tryCatch(bayes_factors(b), error = function(e) NULL)
          bfj <- NULL
          if (!is.null(bf)) {
            # the Rao-Blackwellized Bayes factors also at each r of a grid, for the app's prior-SD box
            grid <- c(0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3)
            rows <- tab(bf)
            st_rb <- if (attr(bf, "n_rb") > 0) .bf_rb_stats(b)
            if (!is.null(st_rb)) {
              lg <- function(x) if (is.finite(x)) x else NULL
              for (i in seq_along(rows)) {
                if (!is.finite(bf$log_bf10_rb[i])) next
                z <- lapply(grid, function(r) .bf_rb_one(st_rb, i, r * attr(bf, "outcome_scale") / bf$sd_x[i], attr(bf, "gamma_sd")))
                l10 <- vapply(z, function(a) a[["lbf"]], 1); pp <- vapply(z, function(a) a[["pplus"]], 1)
                rows[[i]]$grid_log_bf10_rb <- lapply(l10, lg)
                rows[[i]]$grid_log_bf_plus_rb <- lapply(l10 + log(2 * pp), lg)
                rows[[i]]$grid_log_bf_minus_rb <- lapply(l10 + log(2 * (1 - pp)), lg)
                rows[[i]]$grid_ess_rb <- lapply(vapply(z, function(a) a[["ess"]], 1), lg)
              }
            }
            # and the logspline ones (where 0 lies within the draws)
            all_ <- do.call(rbind, b$draws)
            for (i in seq_along(rows)) if (is.finite(bf$log_bf10_ls[i])) {
              pr <- .bf_ls_prep(unname(all_[, i]))
              if (!is.null(pr)) rows[[i]]$grid_log_bf10_ls <- lapply(grid, function(r) .bf_ls_at(pr, r * attr(bf, "outcome_scale") / bf$sd_x[i], attr(bf, "gamma_sd")))
            }
            bfj <- list(rows = rows, r = attr(bf, "r"), outcome_scale = attr(bf, "outcome_scale"), gamma_sd = attr(bf, "gamma_sd"),
                        grid = grid, n_rb = attr(bf, "n_rb"))
            # several fixed effects together (Dec 19): the default sets now, others by bayes_joint
            bfj$joint <- .bf_joint_rows(b, lapply(.bf_default_sets(bf$parameter), function(k) k), 0.5, grid)
          }
          store$.bayes <- if (!is.null(bf)) b
          derived <- list(table = if (!is.null(dv$table)) tab(dv$table), notes = as.list(dv$notes), trace = dv$trace,
                          bf = bfj,
                          ranks = unname(lapply(names(dv$ranks), function(k) { r <- dv$ranks[[k]]
                            list(label = k, rows = tab(r), draws = attr(r, "draws"), top = attr(r, "top")) })))
          list(fixed = tab(b$fixed), variance = tab(vc), engine = b$engine, seconds = .or(b$seconds, NA), ic = ic, ppc = ppc,
               derived = derived, text = utils::capture.output(print(b)))
        },
        bayes_joint = {
          # joint Bayes factors for sets of fixed effects (positions from 0) of the last Bayesian fit
          b <- store$.bayes
          if (is.null(b)) stop("run a Bayesian model first")
          r <- .or(req$r, 0.5)
          if (!(is.numeric(r) && length(r) == 1 && r > 0)) stop("r must be positive")
          p <- ncol(b$design$X)
          sets <- lapply(req$sets, function(z) {
            k <- suppressWarnings(as.integer(unlist(z)))
            if (!length(k) || anyNA(k) || any(k < 0L | k >= p) || anyDuplicated(k)) stop("each set must name distinct fixed effects of the fit")
            k + 1L
          })
          if (!length(sets)) stop("give the sets of fixed effects to test")
          lab <- if (!is.null(b$fixed$label)) b$fixed$label else colnames(b$design$X)
          names(sets) <- vapply(sets, function(k) paste(lab[k], collapse = "; "), "")
          grid <- c(0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3)
          list(rows = .bf_joint_rows(b, sets, r, grid), r = r, grid = grid)
        },
        impute = {
          spec <- hlm_spec_from_list(req$model, .get_data(store, req$data))
          aux <- unlist(req$aux); if (is.null(aux)) aux <- character(0)
          f <- hlm_impute(spec, m = .or(req$m, 10), method = .or(req$method, "ml"), aux = aux, seed = .or(req$seed, 1))
          r <- hlm_results(f)
          r$imputation <- list(m = .or(req$m, 10), method = .or(req$method, "ml"), aux = as.list(aux))
          r
        },
        load_mm = {
          # multiple-membership data (Dec 5): the level-1 file with the member ID (and weight) columns,
          # optional member and level-2 files
          opt <- function(k) if (!is.null(req[[k]]) && nzchar(req[[k]])) .read_any(req[[k]])
          s1 <- function(k) if (!is.null(req[[k]]) && nzchar(req[[k]])) req[[k]]
          d <- hlm_data_mm(.read_any(req$level1), unlist(req$members), weights = unlist(req$weights), member_data = opt("member_file"),
                           member_id = s1("member_id"), level2 = opt("level2"), id2 = s1("id2"),
                           format = .or(s1("format"), "compact"), links = opt("links"), id1 = s1("id1"),
                           weighting = .or(s1("weighting"), "given"), absent = .or(req$absent, 0),
                           more = lapply(.as_records(req$more), function(m) {
                             o <- function(k) if (!is.null(m[[k]]) && nzchar(m[[k]])) m[[k]]
                             mm_classification(unlist(m$members), weights = unlist(m$weights),
                                               data = if (!is.null(o("member_file"))) .read_any(m$member_file),
                                               id = o("id"), label = o("label"), format = .or(o("format"), "compact"),
                                               links = if (!is.null(o("links"))) .read_any(m$links), id1 = o("id1"),
                                               weighting = .or(o("weighting"), "given"), absent = .or(m$absent, 0)) }))
          assign(.or(req$name, "data"), d, envir = store); store$.fit_key <- NULL
          .mm_describe(d)
        },
        load_crossed = {
          l1 <- .read_any(req$level1)
          rows <- if (!is.null(req$rows) && nzchar(req$rows)) .read_any(req$rows)
          cols <- if (!is.null(req$cols) && nzchar(req$cols)) .read_any(req$cols)
          opt <- function(k) if (!is.null(req[[k]]) && nzchar(req[[k]])) .read_any(req[[k]])
          d <- hlm_data_crossed(l1, rows, cols, row_id = req$row_id, col_id = req$col_id,
                                clusters = opt("clusters"), cluster_id = if (!is.null(req$cluster_id) && nzchar(req$cluster_id)) req$cluster_id,
                                level2 = opt("level2"), id2 = if (!is.null(req$id2) && nzchar(req$id2)) req$id2)
          assign(.or(req$name, "data"), d, envir = store); store$.fit_key <- NULL
          .describe(d)
        },
        run_crossed = crossed_results(crossed_fit_for(req)),
        residuals_crossed = {
          dd <- .get_data(store, req$data)
          lv <- if (inherits(dd, "hlm_data_mm")) c("members", "clusters", names(dd$more)) else c("row", "col", "cluster", "level2", "level1", "cell")
          r <- stats::residuals(crossed_fit_for(req), match.arg(.or(req$level, lv[1]), lv))
          .resid_file(r, req$level, .or(req$format, "csv"))
        },
        equations_crossed = crossed_equations(crossed_spec_from_list(req$model, .get_data(store, req$data))),
        test = {
          f <- if (inherits(.get_data(store, req$data), "hlm_data_crossed")) crossed_fit_for(req) else fit_for(req)
          C <- do.call(rbind, lapply(req$contrasts, function(r) as.numeric(unlist(r))))
          h <- test_fixed(f, C)
          list(estimate = unname(h$estimate), se = unname(h$se), se_robust = unname(h$se_robust),
               chisq = as.list(h$chisq), df = h$df, p = as.list(stats::setNames(h$p, names(h$chisq))),
               ftest = if (!is.null(h$ftest)) h$ftest[c("method", "F", "ndf", "ddf", "p")],
               htz = if (!is.null(h$htz)) h$htz[c("method", "F", "ndf", "ddf", "p")])
        },
        read_command = {
          d <- .get_data(store, req$data)
          occ <- unlist(req$occasion); if (!length(occ)) occ <- d$mdm_occasion
          r <- read_hlm_command(req$text, d, occasion = occ)
          if (isTRUE(r$crossed)) {
            # (checks the model against the data; settings not used are left out, as JSON's
            # empty objects aren't models)
            r$model <- Filter(Negate(is.null), crossed_spec_to_list(crossed_spec_from_list(r$model, d)))
          } else {
            s <- hlm_spec_from_list(r$model, d)   # checks the model against the data
            ml <- Filter(Negate(is.null), hlm_spec_to_list(s))
            if (identical(ml$distribution$family, "normal")) ml$distribution <- NULL
            r$model <- ml
          }
          r
        },
        write_command = {
          d <- .get_data(store, req$data)
          hyp <- lapply(.as_records(req$hypotheses), function(h) lapply(h, function(r) as.numeric(unlist(r))))
          sp <- if (inherits(d, "hlm_data_crossed")) crossed_spec_from_list(req$model, d) else hlm_spec_from_list(req$model, d)
          imp <- if (isTRUE(req$model$imputed_files)) grep("\\.mdm$", store$.imputed_names, ignore.case = TRUE, value = TRUE)
          list(text = paste(write_hlm_command(sp, mdm = req$mdm, title = .or(req$title, "HLMSteps model"), imputation_mdm = imp,
                                              hypotheses = if (length(hyp)) hyp), collapse = "\r\n"),
               program = .cmd_program(sp))
        },
        load_imputed = {
          base <- .get_data(store, req$data)
          if (inherits(base, "hlm_data_crossed") || identical(base$levels, 4)) stop("multiply imputed data files are for two- and three-level data, as in HLM2 and HLM3")
          paths <- unlist(req$paths); nm <- unlist(.or(req$names, basename(paths)))
          sets <- lapply(seq_along(paths), function(i) {
            p <- paths[i]
            if (grepl("\\.mdm$", p, ignore.case = TRUE)) {
              d <- hlm_data_mdm(p)
              if (d$levels != base$levels) stop(nm[i], " has ", d$levels, " levels; the data have ", base$levels)
              need <- c(base$l1vars, base$l2vars, base$l3vars)
              have <- c(d$l1vars, d$l2vars, d$l3vars)
              if (!all(toupper(need) %in% toupper(have))) stop(nm[i], " lacks ", paste(need[!toupper(need) %in% toupper(have)], collapse = ", "))
              # same names as the data the model was set up with
              ren <- function(v, df) { m <- match(toupper(names(df)), toupper(v)); names(df)[!is.na(m)] <- v[m[!is.na(m)]]; df }
              d$l1 <- ren(c(base$l1vars, base$id2, base$id3), d$l1); d$l2 <- ren(c(base$l2vars, base$id2, base$id3), d$l2)
              if (!is.null(d$l3)) d$l3 <- ren(c(base$l3vars, base$id3), d$l3)
              d$l1vars <- base$l1vars[toupper(base$l1vars) %in% toupper(d$l1vars)]; d$l2vars <- base$l2vars; d$l3vars <- base$l3vars
              if (!identical(d$id2, base$id2)) { names(d$l1)[names(d$l1) == d$id2] <- base$id2; names(d$l2)[names(d$l2) == d$id2] <- base$id2; d$id2 <- base$id2 }
              if (!is.null(d$id3) && !identical(d$id3, base$id3)) { for (k in c("l1", "l2", "l3")) names(d[[k]])[names(d[[k]]) == d$id3] <- base$id3; d$id3 <- base$id3 }
              d
            } else hlm_data_imputed(base, list(.read_any(p)), include = FALSE)[[1]]
          })
          store$.imputed <- sets; store$.imputed_names <- nm; store$.fit_key <- NULL
          list(m = length(sets) + 1, files = as.list(nm), n = lapply(sets, function(d) nrow(d$l1)))
        },
        clear_imputed = { store$.imputed <- NULL; store$.imputed_names <- NULL; store$.fit_key <- NULL; list(m = 0) },
        mdmt_info = {
          tp <- read_mdmt(req$path)
          list(levels = tp$levels, program = tp$program, roles = as.list(names(tp$files)),
               labels = as.list(unname(vapply(names(tp$files), .mdmt_label, ""))),
               files = as.list(basename(gsub("\\\\", "/", tp$files))), missing = tp$missing, mdmname = tp$mdmname)
        },
        load_mdmt = {
          w <- character(0)
          d <- withCallingHandlers(hlm_data_mdmt(req$path, files = unlist(req$files), by_level = isTRUE(req$by_level)),
                                   warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
          assign(.or(req$name, "data"), d, envir = store); store$.fit_key <- NULL; store$.imputed <- NULL
          store$.neighbors <- d$mdm_neighbors
          c(.describe(d), list(warnings = as.list(w)))
        },
        save_mdm = {
          d <- .get_data(store, req$data)
          if (inherits(d, "hlm_data_mm")) stop("multiple-membership data have no HLM MDM file (no HLM program reads them)", call. = FALSE)
          # an HLM2 file carries the spatial file's neighbours when they are open, and an
          # HMLM file the occasion indicators the model names
          nb <- if (!inherits(d, "hlm_data_crossed") && identical(d$levels, 2) && !is.null(store$.neighbors)) store$.neighbors
          occ <- unlist(req$occasion); if (!length(occ)) occ <- d$mdm_occasion
          prog <- .mdm_program(d, nb, occ)
          roles <- c(.mdmt_roles(prog), if (length(nb)) c(spatcorr = "spatcorr"))
          src <- unlist(req$sources)
          if (length(src) != length(roles)) {
            src <- if (!is.null(d$mdmt) && length(d$mdmt$files) == length(roles)) d$mdmt$files
                   else if (length(d$mdm_paths) == length(roles) && all(nzchar(d$mdm_paths))) d$mdm_paths
                   else paste0(c(l1 = "level1", l2 = "level2", l3 = "level3", l4 = "level4", row = "rows", col = "columns",
                                 clus = "clusters", spatcorr = "neighbours")[names(roles)], ".csv")
          }
          raw <- .mdm_bytes(d, src, neighbors = nb, occasion = occ)
          tmp <- tempfile(fileext = ".mdmt")
          name <- if (!is.null(req$mdmname) && nzchar(req$mdmname)) req$mdmname else if (!is.null(d$mdmt$mdmname)) basename(gsub("\\\\", "/", d$mdmt$mdmname)) else "data.mdm"
          type <- if (all(grepl("\\.sav$", src, ignore.case = TRUE))) "spss" else if (all(grepl("\\.dta$", src, ignore.case = TRUE))) "stata" else "other"
          write_mdmt(d, tmp, files = src, mdmname = name, type = type, neighbors = nb, occasion = occ)
          tl <- readLines(tmp); unlink(tmp)
          list(mdm = jsonlite::base64_enc(raw), mdmt = paste(tl, collapse = "\r\n"), name = name, levels = d$levels, program = prog)
        },
        lvr = {
          l <- latent_regression(fit_for(req), predictor = unlist(req$predictor), outcome = req$outcome)
          tab <- function(d) lapply(seq_len(nrow(d)), function(i) lapply(as.list(d[i, , drop = FALSE]), function(v) unname(v)))
          list(outcome = l$outcome_label, coefficients = tab(l$coefficients), comparison = tab(l$comparison),
               residual_variance = l$residual_variance, text = utils::capture.output(print(l)))
        },
        profile = {
          p <- profile_likelihood(.graphable(fit_for(req)),
                                  points = .or(req$points, 20), lower = req$lower, upper = req$upper)
          list(tau_hat = p$tau_hat, limits = as.list(p$limits), effect = p$effect, profile = p$profile,
               eb = lapply(seq_len(nrow(p$eb)), function(i) unname(p$eb[i, ])))
        },
        stop("unknown command: ", req$cmd))
    }), error = function(e) structure(conditionMessage(e), class = "serve_error"))
    if (inherits(res, "serve_error")) reply(id, FALSE, err = unclass(res)) else reply(id, TRUE, res)
  }
  invisible(NULL)
}

# HMLM's own tables: the level-1 covariance parameters, Delta and the comparison of structures
.hmlm_results <- function(fit) {
  h <- fit$hmlm
  if (is.null(h)) return(NULL)
  lab <- fit$hmlm_setup$labels
  mat <- function(m) if (length(m)) lapply(seq_len(nrow(m)), function(i) as.list(unname(m[i, ])))
  par <- switch(h$structure,
    homogeneous = list(list(label = "sigma2", estimate = h$u$sig, se = h$u_se$sig)),
    heterogeneous = lapply(seq_along(h$u$sig), function(t) list(label = paste0("sigma2 (", lab[t], ")"), estimate = h$u$sig[t], se = h$u_se$sig[t])),
    loglinear = lapply(seq_along(h$u$sig), function(a) list(label = paste0("alpha", a - 1, " (", colnames(fit$hmlm_setup$C)[a], ")"), estimate = h$u$sig[a], se = h$u_se$sig[a])),
    ar1 = list(list(label = "sigma2", estimate = h$u$sig[1], se = h$u_se$sig[1]), list(label = "rho", estimate = h$u$sig[2], se = h$u_se$sig[2])),
    unrestricted = list())
  mods <- c(list(unrestricted = fit$hmlm_others$unrestricted, homogeneous = fit$hmlm_others$homogeneous), stats::setNames(list(h), h$structure))
  mods <- mods[!vapply(mods, is.null, TRUE)]
  list(structure = h$structure, occasions = as.list(lab), parameters = par,
       delta = mat(h$u$Delta), delta_se = if (h$structure == "unrestricted") mat(h$u_se$Delta),
       tau_se = mat(h$u_se$tau), converged = isTRUE(h$converged),
       comparison = if (length(fit$hmlm_others)) lapply(names(mods), function(k) list(model = k, npar = mods[[k]]$npar, deviance = mods[[k]]$deviance)))
}

# a residual file as CSV text (HLM's level-1, level-2 and level-3 residual files)
.serve_residuals <- function(fit, level, format = "csv") {
  if (inherits(fit, "hlm4_fit")) {
    k <- match(level, paste0("level", 1:4))
    if (is.na(k)) stop("unknown level: ", level)
    # level 1: correct fitted values (HLM4's FITVAL leaves out the level-3 predictors' fixed effects)
    r <- stats::residuals(fit, level = k, compat = if (k == 1) FALSE else isTRUE(fit$spec$settings$compat))
    return(.resid_file(r, level, format))
  }
  # (an ordinal or multinomial fit gave an empty file until Dec 4, 2026)
  if (inherits(fit, "hlm_cat_fit"))
    stop("residual files, graphs and the profile likelihood are available for linear, Bernoulli, binomial and Poisson outcomes")
  three <- isTRUE(fit$spec$levels == 3)
  if (inherits(fit, "hmlm_fit")) {
    # HMLM2 writes one residual file, for the level-3 units; HMLM writes none
    if (!three) stop("two-level HMLM writes no residual file; residual files are for HMLM2 (three-level) models")
    if (level != "level3") stop("HMLM2 writes one residual file, for the level-3 units")
    return(.resid_file(stats::residuals(fit), level, format))
  }
  r <- switch(level,
    level1 = residuals_level1(fit),
    level2 = if (three) residuals3(fit)$level2 else stats::residuals(fit),
    level3 = if (three) residuals3(fit)$level3 else stop("this is a two-level model"),
    stop("unknown level: ", level))
  .resid_file(r, level, format)
}

# A residual file in the format asked for: CSV text, or an SPSS (.sav) or Stata (.dta)
# file as base64. The .sav file is written uncompressed: HLM 8.2 reads byte-compressed
# files only when their instruction bytes run on across cases, as SPSS writes them, and
# stops after the first case of files that start each case on a new block padded with
# zero codes, as haven (ReadStat) writes them; it rejects ZLIB-compressed (.zsav) files.
# The .dta file is Stata 14's format (release 118), which HLM 8.2 reads (as it does
# releases 113 to 117; it rejects 119). Checked Nov 28; internals doc, section 13a.
.resid_file <- function(r, level, format = "csv") {
  format <- match.arg(format, c("csv", "sav", "dta"))
  if (format == "csv") {
    out <- utils::capture.output(utils::write.csv(r, row.names = FALSE, na = ""))
    return(list(level = level, rows = nrow(r), format = "csv", csv = paste(out, collapse = "\n")))
  }
  if (!requireNamespace("haven", quietly = TRUE)) stop("SPSS and Stata residual files need the R package haven")
  r <- as.data.frame(r)
  nm <- gsub("[^A-Za-z0-9_]", "_", names(r)); nm <- ifelse(grepl("^[A-Za-z]", nm), nm, paste0("V", nm))
  names(r) <- make.unique(substr(nm, 1, 32), sep = "_")
  for (k in seq_along(r)) if (is.factor(r[[k]])) r[[k]] <- as.character(r[[k]])
  f <- tempfile(fileext = paste0(".", format)); on.exit(unlink(f))
  if (format == "sav") haven::write_sav(r, f, compress = "none") else haven::write_dta(r, f, version = 14)
  list(level = level, rows = nrow(r), format = format, b64 = jsonlite::base64_enc(readBin(f, "raw", file.size(f))))
}

# a level-2 model graph (plot_level2()) as data: one line per combination of `at`
.serve_graph <- function(fit, x, at, n) {
  at <- if (is.null(at)) list() else lapply(at, function(a) if (identical(a, "quartiles")) a else unlist(a))
  g <- plot_level2(fit, x, at = at, n = n, plot = FALSE)
  yname <- intersect(c("probability", "rate", "predicted"), names(g))[1]
  scale <- switch(yname, probability = paste0("Prob(", toupper(fit$spec$outcome), " = 1)"),
                  rate = paste0("Expected ", toupper(fit$spec$outcome)), toupper(fit$spec$outcome))
  lines <- lapply(unique(g$line), function(l) { r <- g[g$line == l, ]; list(label = l, x = r[[x]], y = r[[yname]]) })
  cen <- fit$spec$l1$center[match(x, fit$spec$l1$var)]
  xl <- paste0(toupper(x), switch(.or(cen, "none"), group = " (group-mean centered)", ""))
  list(x = xl, y = scale, lines = lines)
}

# one line per level-2 unit: the data ("data": `y` against `x`, plot_data()) or the
# units' fitted level-1 equations from their EB coefficients ("level1", plot_level1())
# the graphs that use a model's residuals need an estimated level-1 variance
.graphable <- function(f) {
  if (!is.null(f$spec$settings$vknown)) stop("these graphs are for models with an estimated level-1 variance")
  f
}

.serve_graph_units <- function(store, req, fit_for) {
  n <- .or(req$n, 12); x <- req$x
  if (identical(req$kind, "level1")) {
    f <- .graphable(fit_for(req))
    if (!isTRUE(f$spec$levels == 2) || !identical(.or(f$family, "normal"), "normal")) stop("the level-1 equation graph is for two-level linear models")
    id <- f$spec$data$id2
    us <- .pick_units(f$build$u2[[id]], NULL, n)
    g <- plot_level1(f, x, units = us, points = FALSE, plot = FALSE)
    lines <- lapply(us, function(u) { r <- g[g$unit == u, ]; list(label = paste(toupper(id), u), x = r[[x]], y = r$fitted) })
    out <- list(x = toupper(x), y = toupper(f$spec$outcome), lines = lines)
    # the grouping variable from the data's level-2 file, over the units in the analysis
    d2 <- .get_data(store, req$data)$l2; u2 <- d2[d2[[id]] %in% f$build$u2[[id]], , drop = FALSE]
  } else {
    d <- .get_data(store, req$data)
    g <- plot_data(d, x, req$y, n = n, plot = FALSE)
    id <- d$id2; us <- unique(g[[id]])
    lines <- lapply(us, function(u) { r <- g[g[[id]] == u, ]; list(label = paste(toupper(id), u), x = r[[x]], y = r[[req$y]]) })
    out <- list(x = toupper(x), y = toupper(req$y), lines = lines)
    u2 <- d$l2
  }
  if (!is.null(req$by) && nzchar(req$by)) out <- .group_lines(out, us, u2, id, req$by)
  out
}

# HLM's level-1 graphs by a level-2 variable: each unit's line labelled with its group, the
# variable's values for a 0/1 (two-valued) variable, else its lower quartile, middle half and
# upper quartile over the units (R's quantile(), type 7), so 25th and 75th percentile units
# can be told apart (Dec 4, 2026)
.group_lines <- function(out, us, u2, id, by) {
  k <- match(tolower(by), tolower(names(u2)))
  if (is.na(k) || tolower(by) == tolower(id)) stop("'", by, "' is not a level-2 variable")
  all <- u2[[k]]; v <- all[match(us, u2[[id]])]; B <- toupper(names(u2)[k])
  vals <- sort(unique(all[!is.na(all)]))
  if (length(vals) <= 2) {
    groups <- paste(B, "=", format(vals, trim = TRUE)); grp <- match(v, vals) - 1L
  } else {
    q <- stats::quantile(all, c(0.25, 0.75), na.rm = TRUE, names = FALSE)
    groups <- c(sprintf("%s at or below its 25th percentile (%.3f)", B, q[1]), sprintf("%s between its 25th and 75th percentiles", B),
                sprintf("%s at or above its 75th percentile (%.3f)", B, q[2]))
    grp <- ifelse(v <= q[1], 0L, ifelse(v >= q[2], 2L, 1L))
  }
  for (i in seq_along(out$lines)) out$lines[[i]]$group <- if (is.na(grp[i])) NULL else grp[i]
  out$by <- B; out$groups <- as.list(groups)
  out
}

# box-and-whisker plots by unit: a level-1 variable (HLM's data box plots) or the
# level-1 residuals of the model just run; Tukey's boxes, as grDevices::boxplot.stats
.serve_box <- function(store, req, fit_for) {
  n <- .or(req$n, 30)
  if (identical(req$kind, "residuals")) {
    f <- .graphable(fit_for(req)); r <- .l1_resid(f); unit <- r$unit; y <- r$residual
    ylab <- "Level-1 residual"; id <- f$spec$data$id2
  } else {
    d <- .get_data(store, req$data); id <- d$id2
    if (!req$y %in% names(d$l1)) stop("'", req$y, "' is not a level-1 variable")
    unit <- d$l1[[id]]; y <- d$l1[[req$y]]; ylab <- toupper(req$y)
  }
  us <- .pick_units(unit, NULL, n)
  boxes <- lapply(us, function(u) { v <- y[unit == u & !is.na(y)]; st <- grDevices::boxplot.stats(v)
    list(unit = as.character(u), stats = as.list(st$stats), out = as.list(st$out), n = length(v)) })
  if (identical(req$order, "median")) boxes <- boxes[order(vapply(boxes, function(b) b$stats[[3]], 0))]
  list(x = toupper(id), y = ylab, boxes = boxes)
}

.get_data <- function(store, name) {
  name <- .or(name, "data")
  if (!exists(name, envir = store, inherits = FALSE)) stop("no data loaded under the name '", name, "'")
  get(name, envir = store)
}

# the power request: design_power() with the request's parameters, its text and a power curve
.serve_power <- function(req) {
  prm <- if (is.null(req$params)) list() else req$params
  num <- function(v) if (is.null(v)) NULL else if (is.list(v)) as.numeric(unlist(v)) else v
  prm <- lapply(prm, function(v) if (is.character(v)) v else num(v))
  args <- c(list(req$design), prm, list(delta = num(req$delta), power = num(req$power), alpha = .or(num(req$alpha), 0.05), P = .or(num(req$P), 0.5)))
  if (!is.null(req$phi_e)) args$phi_e <- num(req$phi_e)
  x <- do.call(design_power, args)
  out <- unclass(x)
  out$text <- utils::capture.output(print(x))
  if (!is.null(req$curve) && length(req$curve$values)) {
    cv <- power_curve(x, req$curve$vary, as.numeric(unlist(req$curve$values)))
    out$curve <- list(vary = req$curve$vary, values = as.list(cv[[1]]), power = as.list(cv$power))
  }
  out
}

# Reliability of a setting-level measure (Shin & Raudenbush, 2012): planning from variance
# components ("plan") or the analysis of a G study's ratings in the loaded data ("gstudy").
.serve_reliability <- function(store, req) {
  num <- function(v, d = NULL) if (is.null(v)) d else as.numeric(unlist(v))
  if (identical(req$mode, "gstudy")) {
    d <- .get_data(store, .or(req$data, "data"))
    x <- reliability_gstudy(d, req$score, req$setting, req$rater, req$block, lambda0 = num(req$lambda0, 0.5),
                            conf = num(req$conf, 0.95), alpha = num(req$alpha, 0.05),
                            n_d = num(req$n_d, c(5, 10, 15)), K_d = num(req$K_d, c(1, 2, 3, 4, 8)))
    out <- list(mode = "gstudy", n = x$n, J = x$J, K = x$K, B = x$B, components = as.list(x$components),
                reliability = x$reliability, ci = x$ci, df1 = x$df1, df2 = x$df2, F = x$F, p = x$p)
  } else {
    args <- list(sa2 = num(req$sa2), sab2 = num(req$sab2), s2 = num(req$s2), n = num(req$n), K = num(req$K), J = num(req$J),
                 B = num(req$B, 1), K_test = num(req$K_test), lambda0 = num(req$lambda0, 0.5),
                 alpha = num(req$alpha, 0.05), conf = num(req$conf, 0.95), power = num(req$power, 0.8))
    # the size to solve for ("solve": n, K, J or B; otherwise the power)
    if (!is.null(req$solve) && req$solve %in% c("n", "K", "J", "B")) args[req$solve] <- list(NULL)
    for (s in c("n", "K", "J")) if (is.null(args[[s]]) && !identical(req$solve, s)) stop("give ", s, call. = FALSE)
    x <- do.call(reliability_plan, args)
    out <- list(mode = "plan", n = x$n, K = x$K, J = x$J, B = x$B, K_test = x$K_test, reliability = x$lambda,
                power = x$power, detectable = x$detectable, expected_ci = x$expected_ci, df1 = x$df1, df2 = x$df2,
                solved = x$solved)
    if (!is.null(req$curve) && length(req$curve$values)) {
      vary <- req$curve$vary; vals <- as.numeric(unlist(req$curve$values))
      pts <- lapply(vals, function(v) { a <- list(sa2 = x$sa2, sab2 = x$sab2, s2 = x$s2, n = x$n, K = x$K, J = x$J, B = x$B,
        K_test = num(req$K_test), lambda0 = x$lambda0, alpha = x$alpha, conf = x$conf, power = x$target); a[[vary]] <- v
        y <- do.call(reliability_plan, a); c(y$lambda, y$power, y$expected_ci) })
      out$curve <- list(vary = vary, values = as.list(vals), reliability = lapply(pts, `[`, 1), power = lapply(pts, `[`, 2),
                        lower = lapply(pts, `[`, 3), upper = lapply(pts, `[`, 4))
    }
  }
  out$text <- utils::capture.output(print(x))
  out
}

# A model list's variable names written in the data's own case (SPSS's names are
# case-insensitive, and the built-in engine matches them so): the outcome, level-1
# variables and coefficients, and each level's predictors.
.canon_names <- function(x, data) {
  if (!inherits(data, "hlm_data")) return(x)
  canon <- function(v, pool) {
    if (is.null(v) || !is.character(v)) return(v)
    vapply(v, function(a) { if (a %in% pool) return(a); i <- which(tolower(pool) == tolower(a)); if (length(i) == 1) pool[i] else a }, "", USE.NAMES = FALSE)
  }
  l1 <- data$l1vars; l2 <- data$l2vars; l3 <- data$l3vars
  x$outcome <- canon(x$outcome, l1)
  fix <- function(recs, fields_l1, pred_pool) lapply(recs, function(e) {
    for (f in fields_l1) if (!is.null(e[[f]])) e[[f]] <- canon(unlist(e[[f]]), c(l1, if (f == "l2coef") l2))
    if (!is.null(e$predictors)) e$predictors <- as.list(canon(unlist(e$predictors), pred_pool))
    e
  })
  if (length(x$level1)) x$level1 <- fix(.as_records(x$level1), "var", NULL)
  if (length(x$level2)) x$level2 <- fix(.as_records(x$level2), "coef", l2)
  if (length(x$level3)) x$level3 <- fix(.as_records(x$level3), c("coef", "l2coef"), l3)
  x
}

# JSON shapes of the Dec 8, 2026 additions (the built-in engine returns the same)
.json_rows <- function(d) lapply(seq_len(nrow(d)), function(i) lapply(as.list(d[i, , drop = FALSE]), function(v) unname(v)))

.vt_json <- function(v) {
  smp <- v$exact_sample
  list(statistic = v$statistic, df = v$df, deviance = as.list(v$deviance), npar = as.list(v$npar), method = v$method, against_ols = v$against_ols,
       level = v$level, effect = as.list(v$effect), p_chisq = v$p_chisq, p_mixture = v$p_mixture, mixture_df = if (!is.null(v$mixture_df)) as.list(v$mixture_df),
       p_exact = v$p_exact, nsim = v$nsim, exact_zero = if (length(smp)) mean(smp == 0),
       exact_sample = if (length(smp)) as.list(smp[seq_len(min(length(smp), 2000))]),
       p_boot = v$p_boot, bootstrap = v$bootstrap, boot = if (length(v$boot)) as.list(v$boot), boot_extreme = v$boot_extreme,
       boot_positive = v$boot_positive, boot_failed = v$boot_failed, seed = v$seed, notes = as.list(v$notes), text = as.list(.vt_lines(v)))
}

.pci_json <- function(x) list(rows = .json_rows(x$table), likelihood = x$likelihood, level = x$level, method = x$method, text = as.list(.pci_lines(x)))

.inf_json <- function(x) {
  u <- x$units
  list(units = .json_rows(u[, c("id", "n", "cooksd", "mdffits", "covtrace", "covratio", "leverage", "leverage_fixef", "leverage_ranef", "flagged")]),
       rvc_names = as.list(sub("^rvc\\.", "", grep("^rvc\\.", names(u), value = TRUE))),
       rvc = lapply(seq_len(nrow(u)), function(i) as.list(unname(unlist(u[i, grep("^rvc\\.", names(u))])))),
       fixed = as.list(unname(x$fixed)), fixed_labels = as.list(x$labels),
       fixed_deleted = lapply(seq_len(nrow(x$fixed_deleted)), function(i) as.list(unname(x$fixed_deleted[i, ]))),
       cutoff = x$cutoff, level = x$level, method = x$method, failed = x$failed, text = as.list(.inf_lines(x)))
}

.vm_json <- function(x) list(components = as.list(x$components), r2_marginal = x$r2_marginal, r2_conditional = x$r2_conditional,
                             icc_adjusted = x$icc_adjusted, icc_unadjusted = x$icc_unadjusted, levels = .json_rows(x$levels),
                             family = x$family, method = x$method, null = x$null, text = as.list(.vm_lines(x)))

.boot_json <- function(x) list(table = .json_rows(x$table), names = as.list(colnames(x$replicates)),
                               replicates = lapply(seq_len(ncol(x$replicates)), function(j) as.list(unname(x$replicates[, j]))),
                               draws = lapply(x$draws, function(d) as.list(as.integer(d))), units = .json_rows(x$units),
                               B = x$B, type = x$type, level = x$level, seed = x$seed, failed = x$failed, K = x$K, n = x$n,
                               method = x$method, text = as.list(.boot_lines(x)))

.shr_json <- function(x) {
  co <- x$coefs; u <- x$units
  num <- function(v) if (is.finite(v)) v else NULL
  rows <- lapply(seq_len(nrow(u)), function(j) {
    g <- function(pre) unname(vapply(co, function(k) u[[paste0(pre, k)]][j], 0))
    ols <- g("ols_")
    list(id = u$id[j], n = u$n[j], fv = as.list(g("fv_")), ols = if (all(is.finite(ols))) as.list(ols) else NULL,
         eb = as.list(g("eb_")), rel = lapply(g("rel_"), num), A = as.list(as.vector(t(x$A[[j]]))), c = as.list(unname(x$c[[j]])))
  })
  list(coefs = as.list(co), tau = lapply(seq_len(nrow(x$tau)), function(k) as.list(unname(x$tau[k, ]))), sigma2 = x$sigma2,
       tau_scale = x$tau_scale, units = rows, text = as.list(.shr_lines(x)))
}

.cs_json <- function(x) list(slopes = .json_rows(x$slopes), units = .json_rows(x$units), grand = as.list(x$grand),
                             total_intercept = x$total_intercept, between_intercept = x$between_intercept, x = x$x, outcome = x$outcome,
                             method = x$method, text = as.list(.cs_lines(x)))

.pa_json <- function(x) list(x = as.list(x$x), typical = as.list(x$typical), average = as.list(x$average),
                             units = lapply(seq_len(nrow(x$units)), function(j) as.list(x$units[j, ])), var = x$var, level = x$level,
                             center = x$center, family = x$family, gamma_x = x$gamma_x, gamma_0 = x$gamma_0, pa_slope = x$pa_slope,
                             random_slope = x$random_slope, method = x$method, text = as.list(.pa_lines(x)))
