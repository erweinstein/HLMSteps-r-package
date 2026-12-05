# New variables computed from a level's variables (HLMSteps' Compute variable dialog;
# HLM itself leaves this to SPSS): arithmetic with + - * / ^ and parentheses, numbers, and
# log(), log10(), exp(), sqrt() and abs(), on the variables of the same level, named in any
# case. Missing values stay missing; a value the formula leaves undefined (log of zero, say)
# for a record whose variables are present is an error.

.compute_funs <- c("log", "log10", "exp", "sqrt", "abs")

# the expression checked and its variables resolved to the level's names
.compute_parse <- function(expr, vars) {
  e <- tryCatch(str2lang(expr), error = function(err) stop("the formula can't be read", call. = FALSE))
  used <- character(0)
  walk <- function(x) {
    if (is.numeric(x) && length(x) == 1) return(x)
    if (is.name(x)) {
      nm <- as.character(x); k <- match(tolower(nm), tolower(vars))
      if (is.na(k)) stop("no variable named ", nm, " at this level", call. = FALSE)
      used <<- c(used, vars[k]); return(as.name(vars[k]))
    }
    if (is.call(x)) {
      f <- as.character(x[[1]])
      ok <- (f %in% c("+", "-") && length(x) %in% 2:3) || (f %in% c("*", "/", "^") && length(x) == 3) ||
            (f == "(" && length(x) == 2) || (f %in% .compute_funs && length(x) == 2)
      if (!ok) stop("the formula may use + - * / ^, parentheses, numbers, the level's variables and ",
                    paste0(.compute_funs, "()", collapse = ", "), call. = FALSE)
      for (i in seq_along(x)[-1]) x[[i]] <- walk(x[[i]])
      return(x)
    }
    stop("the formula may use + - * / ^, parentheses, numbers, the level's variables and ",
         paste0(.compute_funs, "()", collapse = ", "), call. = FALSE)
  }
  list(expr = walk(e), vars = unique(used))
}

#' Add a variable computed from others at the same level
#'
#' HLMSteps' Compute variable step: for example `age - 19` and `(age - 19)^2` for a growth
#' model centered at 19 months, or `log(momspeak)`.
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
  p <- .compute_parse(expr, data[[vv]])
  val <- suppressWarnings(eval(p$expr, df, baseenv()))
  if (length(val) == 1) val <- rep(val, nrow(df))
  val <- as.numeric(val)
  present <- if (length(p$vars)) stats::complete.cases(df[, p$vars, drop = FALSE]) else rep(TRUE, nrow(df))
  bad <- sum(present & !is.finite(val))
  if (bad) stop("the formula is undefined (", if (bad == 1) "1 record" else paste(bad, "records"),
                ", e.g. the log or square root of a value at or below zero, or division by zero)")
  val[!present] <- NA
  data[[tab]][[name]] <- val
  data[[vv]] <- c(data[[vv]], name)
  data
}
