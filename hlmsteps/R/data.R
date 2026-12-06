# Step 1: the multilevel data file (HLM's "MDM").
# The user names the files, the ID variables and the variables at each level.

#' Make the multilevel data object (step 1)
#'
#' Combines a level-1 data frame and (optionally) a level-2 and a level-3 data
#' frame, linked by ID variables, the way HLM's MDM file does. Prints the
#' descriptive statistics for each level, as HLM does when it makes an MDM file.
#' Level-1 records whose level-2 ID isn't in the level-2 file are left out with a note,
#' as HLM's MDM step does ("Group ... not in level-2 file").
#'
#' @param level1 data frame with one row per level-1 unit.
#' @param level2 data frame with one row per level-2 unit (optional: if omitted,
#'   level-2 variables are taken from `level1` and must be constant within units).
#' @param level3 data frame with one row per level-3 unit (three-level models only).
#' @param id2 name of the level-2 ID variable (in `level1` and `level2`).
#' @param id3 name of the level-3 ID variable (three-level models only; in all files).
#' @param level4,id4 four-level models (HLM4): data frame with one row per level-4 unit, and the
#'   level-4 ID (in the level-3 and level-4 files).
#' @param l1vars,l2vars,l3vars variables to keep at each level (default: all others).
#' @param missing what to do with rows that have missing values in the kept
#'   variables: "delete now" (as HLM's "delete missing data when making MDM": level-1
#'   records, and level-2 and level-3 units with their records) or "keep" (rows are
#'   then deleted model by model when the model is run). As in HLM3, three-level data
#'   always lose level-2 and level-3 units with missing values; as in HLM2, two-level
#'   data with "keep" keep them until a model uses the variable.
#' @export
hlm_data <- function(level1, level2 = NULL, level3 = NULL, id2, id3 = NULL,
                     l1vars = NULL, l2vars = NULL, l3vars = NULL,
                     missing = c("delete now", "keep"), level4 = NULL, id4 = NULL) {
  level1 <- as.data.frame(level1)
  # the level-2 ID may have another name in the level-2 file, as HLM's MDM step allows:
  # id2 = c(level-1 file's name, level-2 file's name)
  if (length(id2) == 2) {
    if (!is.null(level2)) {
      level2 <- as.data.frame(level2)
      if (!id2[2] %in% names(level2)) stop("the level-2 file has no column ", id2[2], call. = FALSE)
      if (id2[1] != id2[2] && id2[1] %in% names(level2)) stop("the level-2 file has both ", id2[1], " and ", id2[2], call. = FALSE)
      names(level2)[names(level2) == id2[2]] <- id2[1]
    }
    id2 <- id2[1]
  }
  # ID columns match case-insensitively across files (SPSS names do: SCHOOL_ID and school_id)
  fix_id <- function(df, id) {
    if (is.null(df) || is.null(id) || id %in% names(df)) return(df)
    df <- as.data.frame(df); i <- which(tolower(names(df)) == tolower(id))
    if (length(i) == 1) names(df)[i] <- id
    df
  }
  for (id in c(id2, id3, id4)) { level1 <- fix_id(level1, id); level2 <- fix_id(level2, id); level3 <- fix_id(level3, id); level4 <- fix_id(level4, id) }
  # columns with no data at all (SPSS's empty VAR00001 ...) are left out, as a student would
  # leave them out of HLM's MDM step, unless they are asked for
  empty <- character(0)
  drop_empty <- function(df, keep_named) {
    if (is.null(df)) return(df)
    df <- as.data.frame(df)
    e <- setdiff(names(df)[vapply(df, function(x) all(is.na(x) | (is.character(x) & !nzchar(trimws(x)))), TRUE)], c(id2, id3, id4, keep_named))
    if (length(e)) { empty <<- unique(c(empty, e)); df <- df[, setdiff(names(df), e), drop = FALSE] }
    df
  }
  level1 <- drop_empty(level1, l1vars); level2 <- drop_empty(level2, l2vars); level3 <- drop_empty(level3, l3vars); level4 <- drop_empty(level4, NULL)
  if (!is.null(id4)) { x <- .hlm4_data(level1, level2, level3, level4, id2, id3, id4); if (length(empty)) x$empty <- empty; return(x) }
  missing <- match.arg(missing)
  if (!id2 %in% names(level1)) stop("the level-1 file has no column ", id2, call. = FALSE)
  three <- !is.null(id3)
  if (three) stopifnot(id3 %in% names(level1))
  if (is.null(level2)) {
    if (is.null(l2vars)) l2vars <- character(0)
    level2 <- unique(level1[, c(if (three) id3, id2, l2vars), drop = FALSE])
    if (anyDuplicated(level2[[id2]])) stop("level-2 variables vary within level-2 units: ",
                                           paste(l2vars, collapse = ", "))
  }
  level2 <- as.data.frame(level2)
  if (!id2 %in% names(level2)) stop("the level-2 file has no column ", id2, call. = FALSE)
  # IDs match as HLM matches them: text IDs without the blanks SPSS pads them with, and a
  # numeric ID in one file matches the same number written as text in the other
  k <- .id_match(level1[[id2]], level2[[id2]]); level1[[id2]] <- k[[1]]; level2[[id2]] <- k[[2]]
  if (three) {
    if (is.null(level3)) {
      if (is.null(l3vars)) l3vars <- character(0)
      level3 <- unique(level1[, c(id3, l3vars), drop = FALSE])
      if (anyDuplicated(level3[[id3]])) stop("level-3 variables vary within level-3 units")
    }
    level3 <- as.data.frame(level3)
    if (!id3 %in% names(level2)) {
      map <- unique(level1[, c(id2, id3)])
      level2 <- merge(map, level2, by = id2)
    }
  }
  drop_ids <- c(id2, id3)
  if (is.null(l1vars)) l1vars <- setdiff(names(level1), drop_ids)
  l1vars <- setdiff(l1vars, drop_ids)
  if (is.null(l2vars)) l2vars <- setdiff(names(level2), drop_ids)
  l2vars <- setdiff(l2vars, drop_ids)
  if (three && is.null(l3vars)) l3vars <- setdiff(names(level3), drop_ids)
  if (three) l3vars <- setdiff(l3vars, drop_ids)

  d1 <- level1[, c(if (three) id3, id2, l1vars), drop = FALSE]
  d2 <- level2[, c(if (three) id3, id2, l2vars), drop = FALSE]
  d2 <- d2[!duplicated(d2[[id2]]), , drop = FALSE]
  d3 <- if (three) level3[, c(id3, l3vars), drop = FALSE] else NULL
  for (v in c(l1vars)) if (!is.numeric(d1[[v]])) stop("level-1 variable ", v, " is not numeric")
  for (v in c(l2vars)) if (!is.numeric(d2[[v]])) stop("level-2 variable ", v, " is not numeric")

  # keep units present at both levels, in the order of the level-2 (and level-3) file, as
  # HLM's MDM step does, and match the records by ID (HLM 8.2 pairs the n-th run of
  # level-1 records with the n-th level-2 record whatever their IDs, warning only of "a
  # sorting issue", so its files must be sorted alike; checked Nov 28)
  # level-1 records whose level-2 ID isn't in the level-2 file are left out, as HLM's MDM step
  # does ("Group 102 not in level-2 file."; HLM 8.2, checked Dec 5 on the course's violv files)
  miss_l2 <- setdiff(unique(d1[[id2]]), d2[[id2]])
  unmatched <- if (length(miss_l2)) list(ids = miss_l2, records = sum(d1[[id2]] %in% miss_l2))
  if (length(miss_l2)) d1 <- d1[!d1[[id2]] %in% miss_l2, , drop = FALSE]
  d2 <- d2[d2[[id2]] %in% d1[[id2]], , drop = FALSE]
  if (three) {
    d3 <- d3[d3[[id3]] %in% d2[[id3]], , drop = FALSE]
    d2 <- d2[order(match(d2[[id3]], d3[[id3]])), , drop = FALSE]
    d1 <- d1[order(match(d1[[id2]], d2[[id2]])), , drop = FALSE]
  } else {
    d1 <- d1[order(match(d1[[id2]], d2[[id2]])), , drop = FALSE]
  }
  n_deleted <- 0; n_deleted2 <- 0; n_deleted3 <- 0
  # Level-2 and level-3 units with missing values are dropped, with their level-1
  # records, when HLM makes the MDM file: with deletion "now" in HLM2, and always in
  # HLM3 (checked Nov 28). HLM2 with deletion when running analyses keeps them.
  if (missing == "delete now" || three) {
    if (three) {
      bad3 <- d3[[id3]][!stats::complete.cases(d3[, l3vars, drop = FALSE])]
      n_deleted3 <- length(bad3); d3 <- d3[!d3[[id3]] %in% bad3, , drop = FALSE]
      d2 <- d2[d2[[id3]] %in% d3[[id3]], , drop = FALSE]
    }
    bad2 <- d2[[id2]][!stats::complete.cases(d2[, l2vars, drop = FALSE])]
    n_deleted2 <- length(bad2); d2 <- d2[!d2[[id2]] %in% bad2, , drop = FALSE]
    d1 <- d1[d1[[id2]] %in% d2[[id2]], , drop = FALSE]
  }
  if (missing == "delete now") {
    ok <- stats::complete.cases(d1[, l1vars, drop = FALSE])
    n_deleted <- sum(!ok); d1 <- d1[ok, , drop = FALSE]
    d2 <- d2[d2[[id2]] %in% d1[[id2]], , drop = FALSE]
    if (three) d3 <- d3[d3[[id3]] %in% d2[[id3]], , drop = FALSE]
  }
  rownames(d1) <- rownames(d2) <- NULL
  if (three) rownames(d3) <- NULL
  out <- list(l1 = d1, l2 = d2, l3 = d3, id2 = id2, id3 = id3, levels = if (three) 3 else 2,
              l1vars = l1vars, l2vars = l2vars, l3vars = if (three) l3vars else character(0),
              n_deleted = n_deleted, n_deleted2 = n_deleted2, n_deleted3 = n_deleted3, missing = missing)
  if (length(empty)) out$empty <- empty
  if (!is.null(unmatched)) out$unmatched <- unmatched
  class(out) <- "hlm_data"
  out
}

.desc_table <- function(d, vars) {
  if (!length(vars)) return(NULL)
  data.frame(VARIABLE = toupper(vars),
             N = vapply(vars, function(v) sum(!is.na(d[[v]])), 1),
             MEAN = vapply(vars, function(v) mean(d[[v]], na.rm = TRUE), 1),
             SD = vapply(vars, function(v) stats::sd(d[[v]], na.rm = TRUE), 1),
             MINIMUM = vapply(vars, function(v) min(d[[v]], na.rm = TRUE), 1),
             MAXIMUM = vapply(vars, function(v) max(d[[v]], na.rm = TRUE), 1),
             row.names = NULL, check.names = FALSE)
}

#' @export
print.hlm_data <- function(x, ...) {
  cat("Multilevel data:", nrow(x$l1), "level-1 units in", nrow(x$l2), "level-2 units")
  if (x$levels == 3) cat(" in", nrow(x$l3), "level-3 units")
  cat("\n")
  if (length(x$unmatched)) cat("Level-2 ID", if (length(x$unmatched$ids) > 1) "s", " ", paste(utils::head(x$unmatched$ids, 5), collapse = ", "),
                              if (length(x$unmatched$ids) > 5) ", ...", " not in the level-2 file: ", x$unmatched$records, " level-1 record",
                              if (x$unmatched$records != 1) "s", " left out, as HLM does.\n", sep = "")
  if (x$n_deleted) cat(x$n_deleted, "level-1 records with missing values were deleted.\n")
  if (isTRUE(x$n_deleted2 > 0)) cat(x$n_deleted2, "level-2 units with missing values were deleted, with their level-1 records.\n")
  if (isTRUE(x$n_deleted3 > 0)) cat(x$n_deleted3, "level-3 units with missing values were deleted, with their level-2 units.\n")
  show <- function(lab, d, v) {
    t <- .desc_table(d, v); if (is.null(t)) return()
    cat("\n                     ", lab, " DESCRIPTIVE STATISTICS\n\n", sep = "")
    t[, 3:6] <- lapply(t[, 3:6], function(z) formatC(z, format = "f", digits = 2))
    print(t, row.names = FALSE, right = TRUE)
  }
  show("LEVEL-1", x$l1, x$l1vars); show("LEVEL-2", x$l2, x$l2vars)
  if (x$levels == 3) show("LEVEL-3", x$l3, x$l3vars)
  invisible(x)
}

# Two files' ID columns made comparable: text trimmed of blanks; text holding numbers
# compared as numbers with a numeric ID in the other file.
.id_match <- function(a, b) {
  tr <- function(x) if (is.character(x) || is.factor(x)) trimws(as.character(x)) else x
  a <- tr(a); b <- tr(b)
  num_ok <- function(x) is.numeric(x) || all(is.na(x) | !is.na(suppressWarnings(as.numeric(x))))
  if (is.numeric(a) != is.numeric(b)) {
    if (num_ok(a) && num_ok(b)) { a <- as.numeric(a); b <- as.numeric(b) }
    else { a <- as.character(a); b <- as.character(b) }
  }
  list(a, b)
}
