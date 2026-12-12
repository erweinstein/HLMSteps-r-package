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

.compute_rule <- function(aggs, lag = FALSE) paste0("the formula may use + - * / ^, comparisons (< <= > >= == !=, giving 1 or 0), & | !, parentheses, numbers, the level's variables and ",
  paste0(c(.compute_funs, if (lag) c("lag", "others")), "()", collapse = ", "), if (aggs) paste0(", and ", paste0(.compute_aggs, "()", collapse = ", "),
  " of the level below"))
.compute_cmp <- c("<", "<=", ">", ">=", "==", "!=", "&", "|")
.compute_others_top <- "others() averages the other records within each unit of the level above: compute it below the top level"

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
  used <- character(0); aggs <- list(); lags <- list(); others <- list()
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
    if (is.call(x) && identical(as.character(x[[1]]), "others") && !is.na(lag)) {
      if (!lag) stop(.compute_others_top, call. = FALSE)
      if (length(x) != 2) stop(rule, call. = FALSE)
      inner <- .compute_parse(paste(deparse(x[[2]]), collapse = " "), vars, where = where)
      others[[length(others) + 1]] <<- list(expr = inner$expr, vars = inner$vars)
      return(as.name(paste0(".oth", length(others))))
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
            (f == "(" && length(x) == 2) || (f %in% .compute_funs && length(x) == 2) ||
            (f %in% .compute_cmp && length(x) == 3) || (f == "!" && length(x) == 2)
      if (!ok) stop(rule, call. = FALSE)
      for (i in seq_along(x)[-1]) x[[i]] <- walk(x[[i]])
      return(x)
    }
    stop(rule, call. = FALSE)
  }
  out <- walk(e)
  list(expr = out, vars = unique(used), aggs = aggs, lags = lags, others = others)
}

# the mean of v over the other records of the same unit with a value (missing when there are none)
.compute_others <- function(v, unit) {
  ok <- !is.na(v); s <- stats::ave(ifelse(ok, v, 0), unit, FUN = sum); n <- stats::ave(as.numeric(ok), unit, FUN = sum)
  s <- s - ifelse(ok, v, 0); n <- n - ok
  ifelse(n > 0, s / n, NA_real_)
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
#' outcome. A unit's first k records get a missing value. Below the top level, `others(x)` is
#' the mean of `x` over the other records of the same unit of the level above (a child's
#' peers): `others(retained)` is the share of a child's schoolmates who were retained, the
#' peers' treatment as a variable (Hong & Raudenbush, 2006). Comparisons (`<`, `<=`, `>`,
#' `>=`, `==`, `!=`) give 1 or 0 and combine with `&`, `|` and `!`: `ses > 0 & minority == 1`.
#' @param data data from [hlm_data()] (two to four levels).
#' @param level the level (1 to 4) whose data get the variable.
#' @param name the new variable's name: letters, digits and underscores, starting with a
#'   letter, not already a variable at any level.
#' @param expr the formula, a character string: + - * / ^, parentheses, numbers, the
#'   level's variables (in any case), comparisons, `&`, `|`, `!` and `log()` (natural),
#'   `log10()`, `exp()`, `sqrt()`, `abs()`.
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
  for (k in seq_along(p$others)) {
    a <- p$others[[k]]
    inner <- suppressWarnings(as.numeric(eval(a$expr, df, baseenv())))
    if (length(inner) == 1) inner <- rep(inner, nrow(df))
    pres <- if (length(a$vars)) stats::complete.cases(df[, a$vars, drop = FALSE]) else rep(TRUE, nrow(df))
    bad <- sum(pres & !is.finite(inner))
    if (bad) stop("the formula is undefined (", if (bad == 1) "1 record" else paste(bad, "records"),
                  ", e.g. the log or square root of a value at or below zero, or division by zero)")
    inner[!pres] <- NA
    df[[paste0(".oth", k)]] <- .compute_others(inner, df[[idp]])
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
          if (length(p$lags)) paste0(".lag", seq_along(p$lags)), if (length(p$others)) paste0(".oth", seq_along(p$others)))
  present <- if (length(pv)) stats::complete.cases(df[, pv, drop = FALSE]) else rep(TRUE, nrow(df))
  bad <- sum(present & !is.finite(val))
  if (bad) stop("the formula is undefined (", if (bad == 1) "1 record" else paste(bad, "records"),
                ", e.g. the log or square root of a value at or below zero, or division by zero)")
  val[!present] <- NA
  data[[tab]][[name]] <- val
  data[[vv]] <- c(data[[vv]], name)
  data
}

#' Select cases
#'
#' Keeps the records (or units) of one level for which a condition holds, as SPSS's Select
#' Cases does before HLM's MDM step: for example the children at risk of retention, or the
#' schools of one type. The condition is a formula as in [add_variable()] (comparisons give 1
#' or 0); records where it is 0 or missing are dropped. Dropping a unit drops its records at
#' the levels below, and a unit left with no records below is dropped too.
#' @param data two- or three-level data from [hlm_data()].
#' @param level the level (1 to 3) the condition is about.
#' @param expr the condition, a character string: `"ses > -1 & minority == 1"`.
#' @return `data` with the cases selected; `$selected` records the condition and how many
#'   records and units each level kept.
#' @export
select_cases <- function(data, level, expr) {
  if (!inherits(data, "hlm_data") || inherits(data, "hlm_data_crossed") || !data$levels %in% 2:3)
    stop("selecting cases is for two- and three-level nested data, as yet")
  nl <- data$levels
  if (!is.numeric(level) || length(level) != 1 || !level %in% seq_len(nl)) stop("level must be 1 to ", nl)
  tmp <- "ZZSELECTZZ"
  crit <- add_variable(data, level, tmp, expr)[[paste0("l", level)]][[tmp]]
  keep <- !is.na(crit) & crit != 0
  before <- c(nrow(data$l1), nrow(data$l2), if (nl == 3) nrow(data$l3))
  id2 <- data$id2; id3 <- data$id3
  if (level == 1) data$l1 <- data$l1[keep, , drop = FALSE]
  if (level == 2) { data$l2 <- data$l2[keep, , drop = FALSE]; data$l1 <- data$l1[data$l1[[id2]] %in% data$l2[[id2]], , drop = FALSE] }
  if (level == 3) {
    data$l3 <- data$l3[keep, , drop = FALSE]
    data$l2 <- data$l2[data$l2[[id3]] %in% data$l3[[id3]], , drop = FALSE]
    data$l1 <- data$l1[data$l1[[id2]] %in% data$l2[[id2]], , drop = FALSE]
  }
  data$l2 <- data$l2[data$l2[[id2]] %in% data$l1[[id2]], , drop = FALSE]
  if (nl == 3) data$l3 <- data$l3[data$l3[[id3]] %in% data$l2[[id3]], , drop = FALSE]
  if (!nrow(data$l1)) stop("no records meet the condition")
  rownames(data$l1) <- rownames(data$l2) <- NULL
  if (nl == 3) rownames(data$l3) <- NULL
  after <- c(nrow(data$l1), nrow(data$l2), if (nl == 3) nrow(data$l3))
  data$selected <- c(data$selected, list(list(level = level, expr = expr, before = before, after = after)))
  data
}
