# Guided mode: asks for each modeling choice in turn, in HLM's order, and
# shows the equations as they grow. Useful for students who are new to R.

.ask_default <- function(type, prompt, choices = NULL, multiple = FALSE) {
  if (type == "select") {
    if (multiple) return(utils::select.list(choices, multiple = TRUE, title = prompt, graphics = FALSE))
    i <- utils::menu(choices, title = prompt); if (i == 0) stop("stopped") else return(choices[i])
  }
  if (type == "yesno") return(utils::menu(c("Yes", "No"), title = prompt) == 1)
}

#' Guided model building (asks one question at a time)
#'
#' Walks through HLM's sequence of choices: the outcome and its type; the level-1
#' predictors and their centering; for each level-1 coefficient, its level-2
#' predictors (and their centering) and whether it varies randomly; then the
#' estimation method. The equations are printed after each step. Returns the
#' specification, ready for [run_model()].
#' @param data object from [hlm_data()] (two-level).
#' @param ask function used to ask questions (for testing); the default uses
#'   console menus.
#' @export
hlm_guide <- function(data, ask = .ask_default) {
  stopifnot(inherits(data, "hlm_data"))
  if (data$levels != 2) stop("the guided mode handles two-level models; use level3() for three-level models")
  show <- function(s) { cat("\n"); cat(.equations(s), sep = "\n"); cat("\n") }
  outcome <- ask("select", "Which level-1 variable is the outcome?", data$l1vars)
  spec <- hlm_model(data, outcome)
  yv <- spec$data$l1[[outcome]]; k <- length(unique(yv[!is.na(yv)]))
  types <- c("Normal (continuous)" = "normal", "Bernoulli (0 or 1)" = "bernoulli",
             "Poisson (a count)" = "poisson", "Binomial (successes out of a number of trials)" = "binomial",
             "Multinomial (unordered categories)" = "multinomial", "Ordinal (ordered categories)" = "ordinal")
  ok <- c(TRUE, all(yv %in% c(0, 1, NA)), all(yv >= 0 & yv == round(yv), na.rm = TRUE),
          all(yv >= 0 & yv == round(yv), na.rm = TRUE), k >= 3 && k <= 10, k >= 3 && k <= 10)
  ty <- types[[ask("select", paste0("What type of outcome is ", toupper(outcome), " (", k, " distinct values)?"), names(types)[ok])]]
  if (ty == "binomial") {
    tr <- ask("select", "Which level-1 variable gives the number of trials?", setdiff(data$l1vars, outcome))
    spec <- outcome_distribution(spec, "binomial", trials = tr)
  } else if (ty == "poisson") {
    ex <- if (ask("yesno", "Does the exposure vary (for example, different lengths of time)?"))
      ask("select", "Which level-1 variable gives the exposure?", setdiff(data$l1vars, outcome)) else NULL
    spec <- outcome_distribution(spec, "poisson", exposure = ex)
  } else if (ty != "normal") spec <- outcome_distribution(spec, ty)
  show(spec)
  preds <- ask("select", "Level-1 predictors (choose any; none is fine):", setdiff(data$l1vars, outcome), multiple = TRUE)
  for (v in preds) {
    ctr <- ask("select", paste("How should", toupper(v), "be centered?"),
               c("uncentered", "group-mean centered", "grand-mean centered"))
    spec <- level1(spec, v, center = c(uncentered = "none", `group-mean centered` = "group", `grand-mean centered` = "grand")[[ctr]])
  }
  show(spec)
  for (k in c("intercept", preds)) {
    lab <- if (k == "intercept") "the intercept (b0)" else paste("the", toupper(k), "slope")
    l2 <- ask("select", paste("Level-2 predictors of", lab, "(choose any; none is fine):"), data$l2vars, multiple = TRUE)
    ctr <- vapply(l2, function(v) {
      a <- ask("select", paste("How should", toupper(v), "be centered?"), c("uncentered", "grand-mean centered"))
      if (a == "uncentered") "none" else "grand" }, "")
    rnd <- ask("yesno", paste("Does", lab, "vary randomly across level-2 units (add a random effect)?"))
    spec <- level2(spec, k, l2, if (length(ctr)) ctr else "none", random = rnd)
    show(spec)
  }
  fam <- spec$settings$family
  if (identical(fam, "bernoulli")) {
    m <- ask("select", "Estimation method:", c("PQL (HLM's default)", "Adaptive Gauss-Hermite quadrature (full ML)",
                                               "Sixth-order Laplace approximation (HLM's Laplace-6; full ML)"))
    spec <- estimation(spec, if (startsWith(m, "PQL")) "PQL" else if (startsWith(m, "Adaptive")) "AGQ" else "Laplace6")
  } else if (isTRUE(fam %in% c("binomial", "poisson"))) {
    m <- ask("select", "Estimation method:", c("PQL (HLM's default)", "Adaptive Gauss-Hermite quadrature (full ML)"))
    spec <- estimation(spec, if (startsWith(m, "PQL")) "PQL" else "AGQ")
  } else if (isTRUE(fam %in% c("multinomial", "ordinal"))) {
    cat("Estimation: PQL (the only method HLM offers for this outcome type).\n")
  } else {
    m <- ask("select", "Estimation method:", c("REML (restricted maximum likelihood; HLM's default)", "Full maximum likelihood"))
    spec <- estimation(spec, if (startsWith(m, "REML")) "REML" else "ML")
  }
  cat("Model specified. Run it with run_model().\n")
  spec
}
