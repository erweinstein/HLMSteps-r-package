# New variables computed from a level's variables (HLMSteps' Compute variable dialog;
# HLM itself leaves this to SPSS): arithmetic with + - * / ^ and parentheses, numbers, and
# log(), log10(), exp(), sqrt() and abs(), on the variables of the same level, named in any
# case. Missing values stay missing; a value the formula leaves undefined (log of zero, say)
# for a record whose variables are present is an error.

.compute_funs <- c("log", "log10", "exp", "sqrt", "abs")
# summaries, over each unit's records at the level below, of a formula in that level's
# variables (missing values left out): the unit means behind within- and between-unit
# effects, T-bar as a covariate, and so on
.compute_aggs <- c("mean", "sum", "sd", "min", "max", "count")

.compute_rule <- function(aggs, lag = FALSE) paste0("the formula may use + - * / ^, parentheses, numbers, the level's variables and ",
  paste0(c(.compute_funs, if (lag) "lag"), "()", collapse = ", "), if (aggs) paste0(", and ", paste0(.compute_aggs, "()", collapse = ", "),
  " of the level below"))

.compute_lag_top <- "lag() takes an earlier record within each unit of the level above: compute it below the top level"
.compute_lag_k <- "lag()'s second number, how many records back, must be a whole number of 1 or more"

# the expression checked and its variables resolved to the level's names; `child`, the
# variables of the level below (NULL at level 1), allows the summaries, whose formulas
# are kept in `aggs` and replaced by the names .agg1, .agg2, ...; `lag` TRUE (below the
# top level) allows lag(formula) and lag(formula, k), the formula's value k records back
# within the unit above, kept in `lags` and replaced by .lag1, .lag2, ... (FALSE: the top
# level; NA: inside a summary or a lag, where lag() is not one of the functions)
.compute_parse <- function(expr, vars, child = NULL, where = "at this level", lag = NA) {
  e <- tryCatch(str2lang(expr), error = function(err) stop("the formula can't be read", call. = FALSE))
  used <- character(0); aggs <- list(); lags <- list()
  rule <- .compute_rule(!is.null(child), isTRUE(lag))
  walk <- function(x) {
    if (is.call(x) && identical(as.character(x[[1]]), "lag") && !is.na(lag)) {
      if (!lag) stop(.compute_lag_top, call. = FALSE)
      if (!length(x) %in% 2:3) stop(rule, call. = FALSE)
      k <- 1
      if (length(x) == 3) {
        k <- x[[3]]
        if (!is.numeric(k) || length(k) != 1 || k < 1 || k != round(k)) stop(.compute_lag_k, call. = FALSE)
      }
      inner <- .compute_parse(paste(deparse(x[[2]]), collapse = " "), vars, where = where)
      lags[[length(lags) + 1]] <<- list(expr = inner$expr, vars = inner$vars, k = as.integer(k))
      return(as.name(paste0(".lag", length(lags))))
    }
    if (is.call(x) && as.character(x[[1]]) %in% .compute_aggs) {
      if (is.null(child)) stop(paste0(.compute_aggs, "()", collapse = ", "), " summarize the level below: compute them at level 2 or above", call. = FALSE)
      if (length(x) != 2) stop(rule, call. = FALSE)
      inner <- .compute_parse(paste(deparse(x[[2]]), collapse = " "), child, where = "at the level below")
      aggs[[length(aggs) + 1]] <<- list(fun = as.character(x[[1]]), expr = inner$expr, vars = inner$vars)
      return(as.name(paste0(".agg", length(aggs))))
    }
    if (is.numeric(x) && length(x) == 1) return(x)
    if (is.name(x)) {
      nm <- as.character(x); k <- match(tolower(nm), tolower(vars))
      if (is.na(k)) stop("no variable named ", nm, " ", where, call. = FALSE)
      used <<- c(used, vars[k]); return(as.name(vars[k]))
    }
    if (is.call(x)) {
      f <- as.character(x[[1]])
      ok <- (f %in% c("+", "-") && length(x) %in% 2:3) || (f %in% c("*", "/", "^") && length(x) == 3) ||
            (f == "(" && length(x) == 2) || (f %in% .compute_funs && length(x) == 2)
      if (!ok) stop(rule, call. = FALSE)
      for (i in seq_along(x)[-1]) x[[i]] <- walk(x[[i]])
      return(x)
    }
    stop(rule, call. = FALSE)
  }
  out <- walk(e)
  list(expr = out, vars = unique(used), aggs = aggs, lags = lags)
}

# the value k records back within each unit (records in file order; missing for a unit's
# first k records)
.compute_lag <- function(v, unit, k) {
  out <- rep(NA_real_, length(v))
  for (u in unique(unit)) {
    r <- which(unit == u)
    if (length(r) > k) out[r[(k + 1):length(r)]] <- v[r[seq_len(length(r) - k)]]
  }
  out
}

# one summary over each unit's records at the level below (NA for a unit with no values)
.compute_agg <- function(fun, v, unit, n_units) {
  ok <- !is.na(v)
  vapply(seq_len(n_units), function(u) {
    x <- v[ok & unit == u]
    if (fun == "count") return(as.numeric(length(x)))
    if (!length(x) || (fun == "sd" && length(x) < 2)) return(NA_real_)
    switch(fun, mean = mean(x), sum = sum(x), sd = stats::sd(x), min = min(x), max = max(x))
  }, 0)
}

#' Add a variable computed from others at the same level
#'
#' HLMSteps' Compute variable step: for example `age - 19` and `(age - 19)^2` for a growth
#' model centered at 19 months, or `log(momspeak)`. At level 2 and above a formula may also
#' summarize the level below within each unit: `mean(ses)` (a school's mean SES, for
#' within- and between-school effects), `mean(treat)` (the share treated, T-bar), `sd()`,
#' `sum()`, `min()`, `max()` and `count()` (records with a value), missing values left out.
#' Below the top level, `lag(y)` is the value of `y` (or of a formula) on the record before
#' within the same unit of the level above, and `lag(y, k)` the value k records back, with
#' the records in the order of the data file (so sort a longitudinal file by occasion within
#' person): `y - lag(y)` is the change since the last occasion, and `lag(y)` a lagged
#' outcome. A unit's first k records get a missing value.
#' @param data data from [hlm_data()] (two to four levels).
#' @param level the level (1 to 4) whose data get the variable.
#' @param name the new variable's name: letters, digits and underscores, starting with a
#'   letter, not already a variable at any level.
#' @param expr the formula, a character string: + - * / ^, parentheses, numbers, the
#'   level's variables (in any case) and `log()` (natural), `log10()`, `exp()`, `sqrt()`,
#'   `abs()`.
#' @return `data` with the new variable.
#' @examples
#' x <- function(f) system.file("extdata", f, package = "hlmsteps")
#' d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
#' d <- add_variable(d, 1, "ses2", "ses^2")
#' @export
add_variable <- function(data, level, name, expr) {
  if (!inherits(data, "hlm_data")) stop("data must come from hlm_data()")
  if (inherits(data, "hlm_data_crossed")) stop("new variables can be computed for nested data (two to four levels), as yet")
  nl <- data$levels
  if (!is.numeric(level) || length(level) != 1 || !level %in% seq_len(nl)) stop("level must be 1 to ", nl)
  if (!is.character(name) || length(name) != 1 || !grepl("^[A-Za-z][A-Za-z0-9_]*$", name))
    stop("the new variable's name must start with a letter and hold only letters, digits and underscores")
  tab <- paste0("l", level); vv <- paste0("l", level, "vars")
  allv <- unlist(lapply(seq_len(nl), function(k) names(data[[paste0("l", k)]])))
  if (tolower(name) %in% tolower(allv)) stop("there is already a variable named ", name)
  df <- data[[tab]]
  # the level below, and each of its records' unit at this level
  child <- NULL
  if (level >= 2) {
    cdf <- data[[paste0("l", level - 1)]]; idn <- data[[paste0("id", level)]]
    if (!is.null(idn) && idn %in% names(cdf) && idn %in% names(df)) child <- data[[paste0("l", level - 1, "vars")]]
  }
  idp <- if (level < nl) data[[paste0("id", level + 1)]] else NULL
  p <- .compute_parse(expr, data[[vv]], child, lag = !is.null(idp) && idp %in% names(df))
  for (k in seq_along(p$lags)) {
    a <- p$lags[[k]]
    inner <- suppressWarnings(as.numeric(eval(a$expr, df, baseenv())))
    if (length(inner) == 1) inner <- rep(inner, nrow(df))
    pres <- if (length(a$vars)) stats::complete.cases(df[, a$vars, drop = FALSE]) else rep(TRUE, nrow(df))
    bad <- sum(pres & !is.finite(inner))
    if (bad) stop("the formula is undefined (", if (bad == 1) "1 record" else paste(bad, "records"),
                  ", e.g. the log or square root of a value at or below zero, or division by zero)")
    inner[!pres] <- NA
    df[[paste0(".lag", k)]] <- .compute_lag(inner, df[[idp]], a$k)
  }
  for (k in seq_along(p$aggs)) {
    a <- p$aggs[[k]]
    inner <- suppressWarnings(as.numeric(eval(a$expr, cdf, baseenv())))
    if (length(inner) == 1) inner <- rep(inner, nrow(cdf))
    pres <- if (length(a$vars)) stats::complete.cases(cdf[, a$vars, drop = FALSE]) else rep(TRUE, nrow(cdf))
    bad <- sum(pres & !is.finite(inner))
    if (bad) stop("the formula is undefined (", if (bad == 1) "1 record" else paste(bad, "records"),
                  " at the level below, e.g. the log or square root of a value at or below zero, or division by zero)")
    inner[!pres] <- NA
    df[[paste0(".agg", k)]] <- .compute_agg(a$fun, inner, match(cdf[[idn]], df[[idn]]), nrow(df))
  }
  val <- suppressWarnings(eval(p$expr, df, baseenv()))
  if (length(val) == 1) val <- rep(val, nrow(df))
  val <- as.numeric(val)
  pv <- c(p$vars, if (length(p$aggs)) paste0(".agg", seq_along(p$aggs)),
          if (length(p$lags)) paste0(".lag", seq_along(p$lags)))
  present <- if (length(pv)) stats::complete.cases(df[, pv, drop = FALSE]) else rep(TRUE, nrow(df))
  bad <- sum(present & !is.finite(val))
  if (bad) stop("the formula is undefined (", if (bad == 1) "1 record" else paste(bad, "records"),
                ", e.g. the log or square root of a value at or below zero, or division by zero)")
  val[!present] <- NA
  data[[tab]][[name]] <- val
  data[[vv]] <- c(data[[vv]], name)
  data
}
