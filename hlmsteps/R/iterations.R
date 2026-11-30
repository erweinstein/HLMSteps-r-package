# Iteration counts of the fits, for the output and the HLMSteps app.
#
# HLM prints how many iterations it took. hlmsteps' fits mostly maximize the
# likelihood directly with a quasi-Newton search (nlminb, then a BFGS check) rather than
# by HLM's EM and Fisher-scoring steps, so their counts are recorded here as what they are:
# search iterations and likelihood evaluations; PQL fits record their macro iterations
# (updates of the working model) and micro iterations (searches within them), as HLM does.

# iterations and function evaluations of an nlminb() or optim() result
.oc <- function(r) {
  if (is.null(r)) return(c(it = 0, ev = 0))
  if (!is.null(r$iterations) || !is.null(r$evaluations))
    return(c(it = as.numeric(.or(r$iterations, NA)), ev = as.numeric(.or(r$evaluations[["function"]], NA))))
  cn <- r$counts
  if (is.null(cn)) return(c(it = NA, ev = NA))
  g <- if ("gradient" %in% names(cn)) cn[["gradient"]] else NA
  c(it = as.numeric(if (is.na(g)) cn[["function"]] else g), ev = as.numeric(cn[["function"]]))
}

# record of a direct maximization: `search` = the main nlminb() result, `check` = the
# optim() refinement after it, `starts` = number of starting values tried, `newton` =
# Newton polishing steps taken
.iter_opt <- function(search, check = NULL, starts = 1, newton = 0, evaluations = NULL, what = "likelihood") {
  a <- .oc(search); b <- .oc(check)
  list(kind = "search", what = what, iterations = unname(a[["it"]]), check = if (!is.null(check)) unname(b[["it"]]),
       newton = if (newton) newton, starts = starts,
       evaluations = if (!is.null(evaluations)) evaluations else unname(sum(a[["ev"]], b[["ev"]], na.rm = TRUE)))
}

.iter_em <- function(it, label = "EM iterations", max = NULL)
  list(kind = "em", iterations = it, label = label, max = max)

.iter_pql <- function(macro, micro = NULL, max = NULL)
  list(kind = "pql", iterations = macro, micro = micro, max = max)

#' How many iterations a fit took
#'
#' Returns the iteration counts recorded by the fit, with a sentence describing them.
#' Most `hlmsteps` fits find the maximum of the (restricted) likelihood by a direct
#' quasi-Newton search, followed by a BFGS check, and iterate until the estimates stop
#' changing to about ten significant digits. Their counts are therefore not comparable
#' with HLM's, which come from EM and Fisher-scoring steps with a looser default
#' stopping rule. PQL fits report macro iterations (updates of the working variate)
#' and micro iterations (the likelihood searches within them), as HLM does.
#' @param fit a fitted model.
#' @return a list with `text` and the counts (`iterations`, and where they apply
#'   `micro`, `check`, `starts`, `evaluations`), or `NULL` when the fit didn't record them.
#' @export
iteration_info <- function(fit) {
  r <- fit$iter_info
  if (is.null(r)) {
    # older fits or methods that keep only a count
    it <- .or(fit$iterations, fit$em_iterations)
    if (is.null(it)) return(NULL)
    r <- if (identical(fit$method, "PQL")) .iter_pql(it) else .iter_em(it, "iterations")
  }
  conv <- !isFALSE(fit$converged)
  n <- function(x, one, many) paste(format(x, big.mark = ","), if (isTRUE(x == 1)) one else many)
  txt <- switch(r$kind,
    search = {
      parts <- c(paste0(r$iterations, " of a quasi-Newton search on the ", r$what,
                        if (isTRUE(r$starts > 1)) paste0(" (from the best of ", r$starts, " starting values)")),
                 if (isTRUE(r$check > 0)) paste0(r$check, " of a BFGS check"),
                 if (isTRUE(r$newton > 0)) paste0(r$newton, if (r$newton == 1) " Newton step" else " Newton steps"))
      tot <- sum(r$iterations, r$check, r$newton, na.rm = TRUE)
      s <- n(tot, "iteration", "iterations")
      s <- paste0(s, ": ", paste(parts, collapse = if (length(parts) > 2) ", " else " and "))
      if (length(parts) > 2) s <- sub(", ([^,]*)$", ", and \\1", s)
      if (isTRUE(is.finite(r$evaluations))) s <- paste0(s, " (", n(r$evaluations, "evaluation", "evaluations"), " of the ", r$what, " in all)")
      s
    },
    pql = paste0(n(r$iterations, "macro iteration", "macro iterations"), " (updates of the working model)",
                 if (!is.null(r$micro)) paste0(" and ", n(r$micro, "micro iteration", "micro iterations"), " within them")),
    em = n(r$iterations, sub("s$", "", r$label), r$label))
  if (is.null(txt) || is.na(r$iterations)) return(NULL)
  if (r$kind == "search") r$total <- sum(r$iterations, r$check, r$newton, na.rm = TRUE)
  txt <- paste0(if (conv) "Converged after " else "Stopped without converging after ", txt, ".")
  out <- c(list(text = txt, converged = conv), r[setdiff(names(r), "kind")], list(kind = r$kind))
  out[!vapply(out, is.null, TRUE)]
}
