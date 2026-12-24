# Multiple-membership models (Dec 5, 2026): each level-1 unit (a patient, say) belongs to one or
# more units of one classification (the nurses who saw the patient), with weights w_ij >= 0 that sum
# to 1, and possibly to one unit of a second, ordinary classification (the patient's clinic or
# hospital). Hill & Goldstein (1998); Browne, Goldstein & Rasbash (2001); Leckie (2019).
#
#   level 1:  Y_ik = pi_0ik + sum_p pi_pik a_pik + e_ik                         e ~ N(0, sigma^2)
#   level 2:  pi_pik = theta_p + sum_q beta_pq W_q,N(i) + sum_r gamma_pr X_rk
#                      + sum_{j in N(i)} w_ij b_pj + c_pk                          b ~ N(0, T_b), c ~ N(0, T_c)
#
# with N(i) the member units of level-1 unit i and W_q,N(i) = sum_{j in N(i)} w_ij W_qj the weighted
# mean of a member characteristic. The random-effect design of the member classification has, in
# record i's row, w_ij a_pi in the column of coefficient p and member j, so the model is one of
# .xc_fit()'s classifications of random effects (full ML, sparse Cholesky; PQL for Bernoulli,
# binomial and Poisson outcomes) and of .run_bayes_xc()'s (Bayesian estimation).

.mm_idstr <- function(v) {
  s <- if (is.numeric(v)) ifelse(is.na(v), NA_character_, sprintf("%.15g", v)) else trimws(as.character(v))
  s[!is.na(s) & s == ""] <- NA_character_
  s
}

# The ID of each wide-form column: the digits after a common prefix (p1, p2, ..., p25 -> 1, 2, ..., 25),
# otherwise the column name itself.
.mm_wide_ids <- function(cols) {
  if (length(cols) > 1) {
    ch <- strsplit(cols, ""); k <- 0L; m <- min(lengths(ch))
    while (k < m && length(unique(vapply(ch, `[`, "", k + 1L))) == 1L) k <- k + 1L
    pre <- sub("[0-9]+$", "", substr(cols[1], 1, k))
    rest <- substring(cols, nchar(pre) + 1L)
    if (nzchar(pre) && all(grepl("^[0-9]+$", rest))) return(.mm_idstr(as.numeric(rest)))
  }
  cols
}

# Each record's member units and raw weights (NA when the data give none), one column per membership,
# from the compact, wide or long layout.
.mm_memberships <- function(l1, members, weights, format, links, id1, absent) {
  n <- nrow(l1)
  if (format == "compact") {
    if (!is.null(weights) && length(weights) != length(members)) stop("give one weight column per member column")
    ids <- matrix(vapply(members, function(v) .mm_idstr(l1[[v]]), character(n)), n, length(members))
    ids[!is.na(ids) & ids %in% .mm_idstr(absent)] <- NA
    W <- if (is.null(weights)) matrix(NA_real_, n, length(members)) else matrix(vapply(weights, function(v) as.numeric(l1[[v]]), numeric(n)), n, length(members))
    if (!is.null(weights)) {
      bad <- which(!is.na(ids) & is.na(W), arr.ind = TRUE)
      if (nrow(bad)) stop("record ", bad[1, 1], " has a member without a weight (", weights[bad[1, 2]], ")")
    }
    return(list(ids = ids, W = W))
  }
  if (format == "wide") {
    if (!is.null(weights)) stop("in the wide layout the member columns hold the weights; leave weights empty")
    uid <- .mm_wide_ids(members)
    if (anyDuplicated(uid)) stop("two wide-form columns name the same member unit")
    V <- matrix(vapply(members, function(v) as.numeric(l1[[v]]), numeric(n)), n, length(members))
    V[is.na(V)] <- 0
    k <- lapply(seq_len(n), function(i) which(V[i, ] != 0))
    M <- max(1L, lengths(k))
    ids <- matrix(NA_character_, n, M); W <- matrix(NA_real_, n, M)
    for (i in seq_len(n)) if (length(k[[i]])) { ids[i, seq_along(k[[i]])] <- uid[k[[i]]]; W[i, seq_along(k[[i]])] <- V[i, k[[i]]] }
    return(list(ids = ids, W = W))
  }
  # long: one row per record and member unit in `links` (rows for the same pair are added up)
  if (is.null(links)) stop("the long layout needs the membership file (links)")
  if (is.null(id1) || !nzchar(id1)) stop("give id1, the record ID column of the level-1 and membership files")
  lk <- as.data.frame(links)
  if (length(members) != 1) stop("in the long layout give one member ID column")
  if (length(weights) > 1) stop("in the long layout give at most one weight column")
  miss <- setdiff(c(id1, members, weights), names(lk))
  if (length(miss)) stop("not in the membership file: ", paste(miss, collapse = ", "))
  if (!id1 %in% names(l1)) stop(id1, " is not in the level-1 file")
  rid <- .mm_idstr(l1[[id1]]); if (anyNA(rid)) stop("record ", which(is.na(rid))[1], " has no ", id1)
  if (anyDuplicated(rid)) stop("the level-1 file must have one row per ", id1)
  lr <- .mm_idstr(lk[[id1]]); lm <- .mm_idstr(lk[[members]])
  lw <- if (length(weights)) as.numeric(lk[[weights]]) else rep(NA_real_, nrow(lk))
  keep <- !is.na(lr) & !is.na(lm) & !(lm %in% .mm_idstr(absent))
  if (length(weights)) {
    bad <- which(keep & is.na(lw)); if (length(bad)) stop("membership row ", bad[1], " has no weight (", weights, ")")
  }
  lr <- lr[keep]; lm <- lm[keep]; lw <- lw[keep]
  out <- setdiff(unique(lr), rid)
  if (length(out)) stop(id1, " ", out[1], " is in the membership file but not the level-1 file")
  pair <- paste(lr, lm, sep = "\r"); first <- !duplicated(pair)
  sw <- if (length(weights)) as.vector(tapply(lw, factor(pair, levels = unique(pair)), sum)) else rep(NA_real_, sum(first))
  pr <- lr[first]; pm <- lm[first]
  rec <- match(pr, rid); k <- split(seq_along(pr), factor(rec, levels = seq_along(rid)))
  M <- max(1L, lengths(k))
  ids <- matrix(NA_character_, length(rid), M); W <- matrix(NA_real_, length(rid), M)
  for (i in seq_along(rid)) if (length(k[[i]])) { ids[i, seq_along(k[[i]])] <- pm[k[[i]]]; W[i, seq_along(k[[i]])] <- sw[k[[i]]] }
  list(ids = ids, W = W)
}

# One classification's memberships: the IDs and weights of each record's units, packed into the
# first columns, weighted and normalized to sum to 1; the units in the order they first appear; and
# the units' own data (one row per unit) if given.
.mm_class <- function(l1, members, weights, format, links, id1, weighting, absent, data, id, label, what = label) {
  ms <- .mm_memberships(l1, members, weights, format, links, id1, absent)
  ids <- ms$ids; Wr <- ms$W; n <- nrow(l1)
  if (any(Wr < 0, na.rm = TRUE)) stop("weights can't be negative")
  ids[!is.na(Wr) & Wr == 0] <- NA                       # weight 0: not a member
  has <- !is.na(ids); Wr[!has] <- NA
  cnt <- rowSums(has)
  if (any(cnt == 0)) stop("record ", which(cnt == 0)[1], " has no ", what, " unit (", sum(cnt == 0), " record", if (sum(cnt == 0) > 1) "s", " in all)")
  given <- any(!is.na(Wr))
  # pack each record's members into the first columns
  if (ncol(has) > 1 && any(has[, -1] & !has[, -ncol(has)])) {
    o <- t(apply(has, 1, function(h) c(which(h), which(!h))))
    ids <- matrix(ids[cbind(rep(seq_len(n), ncol(o)), as.vector(o))], n); Wr <- matrix(Wr[cbind(rep(seq_len(n), ncol(o)), as.vector(o))], n)
    has <- !is.na(ids)
  }
  W <- switch(weighting,
              given = if (given) { x <- Wr; x[!has] <- 0; x } else has * 1,
              equal = has * 1,
              first = { x <- matrix(0, n, ncol(has)); x[, 1] <- 1; x },
              largest = {
                if (!given) stop("the largest weighting needs weights")
                x <- matrix(0, n, ncol(has)); x[cbind(seq_len(n), max.col(replace(Wr, !has, -Inf), "first"))] <- 1; x
              })
  if (weighting %in% c("first", "largest")) { ids <- matrix(ids[cbind(seq_len(n), max.col(W, "first"))], n, 1); W <- matrix(1, n, 1); has <- !is.na(ids) }
  cnt <- rowSums(has)
  s <- rowSums(W)
  if (any(s <= 0)) stop("record ", which(s <= 0)[1], "'s weights sum to 0")
  rescaled <- weighting == "given" && given && any(abs(s - 1) > 1e-6)
  W <- W / s
  wcols <- if (format == "wide") "the wide-form member columns" else if (length(weights)) paste(toupper(weights), collapse = ", ")
  wdesc <- if (max(cnt) == 1 && weighting %in% c("given", "equal")) "one unit per record" else switch(weighting,
                  given = if (given) paste0(wcols, if (rescaled) " (rescaled to sum to 1)") else "equal",
                  equal = "equal (1 / the number of members)",
                  first = "the first member only",
                  largest = paste0("the member with the largest weight only (", wcols, ")"))
  units <- unique(as.vector(t(ids))); units <- units[!is.na(units)]
  mdat <- data.frame(row.names = seq_along(units)); mvars <- character(0)
  if (!is.null(data)) {
    if (is.null(id) || !nzchar(id)) stop("give the ID column of the ", what, " file")
    md <- as.data.frame(data); if (!id %in% names(md)) stop(id, " is not in the ", what, " file")
    key <- .mm_idstr(md[[id]])
    if (anyDuplicated(key[!is.na(key)])) stop("the ", what, " file must have one row per ", what, " unit")
    m <- match(units, key)
    if (anyNA(m)) stop(what, " unit", if (sum(is.na(m)) > 1) "s", " ", paste(utils::head(units[is.na(m)], 5), collapse = ", "),
                       if (sum(is.na(m)) > 5) ", ...", " not in the ", what, " file")
    mvars <- setdiff(names(md), id); mdat <- md[m, mvars, drop = FALSE]; rownames(mdat) <- NULL
  }
  list(label = label, ids = ids, W = W, units = units, unit = matrix(match(ids, units), n, ncol(ids)), member_data = mdat, memvars = mvars,
       id = id, members = members, weights = weights, rescaled = rescaled, n_members = cnt, format = format, weighting = weighting, wdesc = wdesc,
       used = if (format == "long") id1 else c(members, weights))
}

#' A further classification for a multiple-membership model
#'
#' Describes one more classification of the level-1 records for [hlm_data_mm()]'s `more`
#' argument: another multiple-membership classification (the local authorities or
#' neighbourhoods a student belonged to, with weights), or an ordinary one (give one ID column
#' as `members`). Several such classifications, crossed or nested, make a multiple-membership
#' multiple-classification model (Browne, Goldstein & Rasbash, 2001; Leckie, 2013, C13.6).
#' @param members the classification's member columns, in any of [hlm_data_mm()]'s layouts
#'   (one ID column for an ordinary classification).
#' @param weights weight columns, or NULL for equal weights.
#' @param data a data frame of the units' characteristics (one row per unit), or NULL.
#' @param id the ID column of `data`.
#' @param label the classification's name in the output (by default `id`, or the first member
#'   column, in capitals).
#' @param format,links,id1,weighting,absent as in [hlm_data_mm()].
#' @return a description for `hlm_data_mm(more = list(...))`.
#' @export
mm_classification <- function(members, weights = NULL, data = NULL, id = NULL, label = NULL, format = c("compact", "wide", "long"),
                               links = NULL, id1 = NULL, weighting = c("given", "equal", "first", "largest"), absent = 0) {
  structure(list(members = as.character(unlist(members)), weights = if (length(weights)) as.character(unlist(weights)), data = data,
                 id = if (length(id) && nzchar(id)) id, label = label, format = match.arg(format), links = links,
                 id1 = if (length(id1) && nzchar(id1)) id1, weighting = match.arg(weighting), absent = absent),
            class = "mm_classification")
}

#' Multiple-membership data
#'
#' Data for a multiple-membership model ([hlm_model_mm()]): each level-1 record (a patient,
#' say) belongs to one or more units of one classification (the nurses who saw the patient),
#' with weights that sum to 1 within each record. Records can also belong to one unit of a
#' second, ordinary classification (`id2`: the patient's clinic or hospital).
#'
#' The memberships can come in three layouts:
#' \describe{
#'   \item{compact}{(the default) one ID column per membership in the level-1 file (`members`:
#'     nurse1, nurse2, ...), blank, missing or `absent` (0) where a record has fewer members,
#'     with matching weight columns (`weights`).}
#'   \item{wide}{one column per member unit (`members`: p1, p2, ..., p25), holding the record's
#'     weight for that unit (0 or blank when the record doesn't belong to it). The unit IDs are
#'     the digits after the columns' common prefix (1, 2, ..., 25), otherwise the column names.}
#'   \item{long}{a separate membership file (`links`) with one row per record and member unit:
#'     the record ID (`id1`, also in the level-1 file), the member ID (`members`) and, optionally,
#'     a weight (`weights`), such as days of care. Rows for the same record and unit are added up.}
#' }
#' Members with weight 0 count as absent.
#' @param level1 data frame of level-1 records.
#' @param members the member columns: the compact layout's ID columns, the wide layout's
#'   weight columns (one per unit), or the long layout's member ID column (in `links`).
#' @param weights the compact layout's weight columns (one per member column) or the long
#'   layout's weight column, or NULL for equal weights (1 / the number of members).
#' @param member_data data frame of the member units' characteristics (one row per unit), or NULL.
#' @param member_id the ID column of `member_data`; also names the classification in the output.
#' @param level2 data frame of the second classification's units (one row per unit), or NULL.
#' @param id2 the second classification's ID column (in `level1`, and in `level2` if given).
#' @param format "compact", "wide" or "long".
#' @param links for the long layout, the membership file.
#' @param id1 for the long layout, the record ID column of `level1` and `links`.
#' @param weighting how to weight each record's members: "given" (the data's weights, rescaled
#'   to sum to 1 if they don't), "equal" (1 / the number of members), "first" (all weight on
#'   the first member listed: the naive two-level model) or "largest" (all weight on the member
#'   with the largest given weight, the first of any ties). Weightings aren't nested, so
#'   compare their fits by AIC or BIC rather than likelihood-ratio tests (Leckie, 2013).
#' @param absent member IDs that mean "no member" (default 0).
#' @param more further classifications, each from [mm_classification()]: another
#'   multiple-membership classification, or an ordinary one, crossed with the others or nested
#'   in them (Leckie's three-way multiple-membership multiple-classification model).
#' @return data for [hlm_model_mm()].
#' @references Browne, W. J., Goldstein, H., & Rasbash, J. (2001). Multiple membership multiple
#'   classification (MMMC) models. Statistical Modelling, 1(2), 103-124.
#'
#'   Leckie, G. (2013). Multiple membership multilevel models. LEMMA VLE Module 13. Centre for
#'   Multilevel Modelling, University of Bristol.
#'
#'   Leckie, G. (2019). Multiple membership multilevel models. arXiv:1907.04148.
#' @export
hlm_data_mm <- function(level1, members, weights = NULL, member_data = NULL, member_id = NULL, level2 = NULL, id2 = NULL,
                        format = c("compact", "wide", "long"), links = NULL, id1 = NULL,
                        weighting = c("given", "equal", "first", "largest"), absent = 0, more = NULL) {
  format <- match.arg(format); weighting <- match.arg(weighting)
  l1 <- as.data.frame(level1); members <- as.character(unlist(members)); weights <- if (length(weights)) as.character(unlist(weights))
  if (!length(members)) stop("give the member columns (members)")
  if (!is.null(id2) && !nzchar(id2)) id2 <- NULL
  if (format == "long") {
    if (!is.null(id1) && !nzchar(id1)) id1 <- NULL
    used <- c(id1, id2); miss <- setdiff(id2, names(l1))
  } else {
    used <- c(members, weights, id2); miss <- setdiff(used, names(l1))
  }
  if (length(miss)) stop("not in the level-1 file: ", paste(miss, collapse = ", "))
  if (anyDuplicated(used) || (format == "long" && identical(id1, id2))) stop("the member, weight and ID columns must be different columns")
  if (!is.null(member_data) && (is.null(member_id) || !nzchar(member_id))) stop("give member_id, the member file's ID column")
  label <- toupper(.or(member_id, "member"))
  pm <- .mm_class(l1, members, weights, format, links, id1, weighting, absent, member_data, member_id, label, what = "member")
  n <- nrow(l1)
  # further classifications (multiple membership or ordinary), each with its own units and weights
  if (inherits(more, "mm_classification")) more <- list(more)
  if (length(more) > 7) stop("give at most 7 further classifications")
  xs <- list(); taken <- c(label, if (!is.null(id2)) toupper(id2), "MEMBERS", "CLUSTERS"); xused <- character(0)
  for (k in seq_along(more)) {
    m <- more[[k]]; if (!inherits(m, "mm_classification")) stop("give each further classification with mm_classification()")
    lb <- toupper(.or(m$label, .or(m$id, m$members[1])))
    if (lb %in% taken) stop("two classifications are both called ", lb, "; give a label")
    if (m$format != "long") { mi <- setdiff(c(m$members, m$weights), names(l1)); if (length(mi)) stop("not in the level-1 file: ", paste(mi, collapse = ", ")) }
    xs[[lb]] <- .mm_class(l1, m$members, m$weights, m$format, m$links, .or(m$id1, id1), m$weighting, m$absent, m$data, m$id, lb)
    taken <- c(taken, lb); xused <- c(xused, xs[[lb]]$used)
  }
  d <- l1; l2vars <- character(0); cunits <- NULL; cid <- NULL
  if (!is.null(id2)) {
    cid <- .mm_idstr(l1[[id2]]); if (anyNA(cid)) stop("record ", which(is.na(cid))[1], " has no ", id2)
    cunits <- unique(cid)
    if (!is.null(level2)) {
      l2 <- as.data.frame(level2); if (!id2 %in% names(l2)) stop(id2, " is not in the level-2 file")
      key <- .mm_idstr(l2[[id2]]); if (anyDuplicated(key)) stop("the level-2 file must have one row per ", id2, " unit")
      m <- match(cunits, key); if (anyNA(m)) stop(id2, " unit ", cunits[is.na(m)][1], " is not in the level-2 file")
      l2vars <- setdiff(names(l2), id2)
      clash <- intersect(l2vars, names(l1)); if (length(clash)) stop("in both the level-1 and level-2 files: ", paste(clash, collapse = ", "))
      d <- cbind(d, l2[match(cid, key), l2vars, drop = FALSE]); rownames(d) <- NULL
    }
  }
  structure(list(l1 = d, members = members, weights = weights, member_id = member_id, label = label, ids = pm$ids, W = pm$W,
                 units = pm$units, unit = pm$unit, member_data = pm$member_data, memvars = pm$memvars,
                 id2 = id2, cid = cid, clusters = cunits, cluster = if (!is.null(cid)) match(cid, cunits), l2vars = l2vars,
                 l1vars = setdiff(names(l1), c(if (format == "long") c(id1, id2) else c(members, weights, id2), xused)), rescaled = pm$rescaled,
                 n_members = pm$n_members, levels = "mm", format = format, weighting = weighting, wdesc = pm$wdesc, id1 = id1,
                 more = if (length(xs)) xs),
            class = c("hlm_data_mm", "hlm_data_crossed", "hlm_data"))
}

#' @export
print.hlm_data_mm <- function(x, ...) {
  cat("Multiple-membership data:", nrow(x$l1), "level-1 records,", length(x$units), x$label, "units",
      if (!is.null(x$id2)) paste0("and ", length(x$clusters), " ", toupper(x$id2), " units"), "\n")
  cat(sprintf("Members per record: %d to %d (mean %.2f); weights: %s\n", min(x$n_members), max(x$n_members), mean(x$n_members),
              .or(x$wdesc, "equal")))
  for (m in x$more) cat(sprintf("%s: %d units; units per record: %d to %d (mean %.2f); weights: %s\n", m$label, length(m$units),
                                min(m$n_members), max(m$n_members), mean(m$n_members), m$wdesc))
  invisible(x)
}

.mm_eq <- function(mr, cr, D = NULL, xr = FALSE) {
  e <- list(members = character(0), clusters = character(0), members_random = mr, clusters_random = cr)
  # further classifications: each one's unit characteristics (as weighted means) and random flag
  if (length(D$more)) e$more <- lapply(D$more, function(m) list(predictors = character(0), random = xr))
  e
}
# further classifications' random-effect letters and index letters
.mm_xletter <- function(k) c("d", "f", "g", "h", "r", "s", "v")[k]
.mm_xindex <- function(k) c("l", "m", "o", "q", "t", "x", "z")[k]
.mm_key <- function(coef) if (tolower(coef) %in% c("intercept", "intrcpt1", "intrcpt")) "INTRCPT1" else toupper(coef)

#' Multiple-membership model
#'
#' Starts a multiple-membership model for data from [hlm_data_mm()]: by default the intercept
#' varies randomly over the member units (and over the units of the second classification,
#' if the data have one). Add level-1 predictors with [level1_mm()] and set each coefficient's
#' predictors and random effects with [level2_mm()]; fit with [run_mm()] (full ML, or PQL for
#' non-normal outcomes) or [bayesian()] and [run_mm()].
#' @param data data from [hlm_data_mm()].
#' @param outcome the level-1 outcome.
#' @param family "normal" (default), "bernoulli", "binomial" (with `trials`) or "poisson"
#'   (PQL by default, or full ML by `run_mm(method = "Laplace")`), or, by full ML with the
#'   sparse Laplace approximation, "ordinal", "multinomial", "negbin", "zip" or "zinb" (see
#'   [zero_inflation()] for the model of the excess zeros).
#' @param trials for binomial outcomes, the level-1 variable holding the number of trials.
#' @export
hlm_model_mm <- function(data, outcome, family = "normal", trials = NULL) {
  if (!inherits(data, "hlm_data_mm")) stop("give data from hlm_data_mm()")
  if (!outcome %in% data$l1vars) stop(outcome, " is not a level-1 variable")
  family <- match.arg(family, c("normal", "bernoulli", "binomial", "poisson", "ordinal", "multinomial", "negbin", "zip", "zinb"))
  y <- data$l1[[outcome]]
  if (family %in% c("poisson", "negbin", "zip", "zinb") && any(y[!is.na(y)] < 0 | y[!is.na(y)] != round(y[!is.na(y)]))) stop("a count outcome must be a count (0, 1, 2, ...)")
  if (family %in% c("ordinal", "multinomial") && length(unique(y[!is.na(y)])) < 3) stop("use family = \"bernoulli\" for two categories")
  if (family == "binomial" && is.null(trials)) stop("binomial outcomes need trials")
  structure(list(data = data, outcome = outcome, l1 = data.frame(var = character(0), center = character(0), stringsAsFactors = FALSE),
                 eq = list(INTRCPT1 = .mm_eq(TRUE, !is.null(data$id2), data, TRUE)),
                 settings = list(method = "ML", family = if (family != "normal") family, trials = trials,
                                 zi = if (family %in% c("zip", "zinb")) list(predictors = character(0), random = FALSE))),
            class = c("hlm_spec_mm", "hlm_spec_crossed"))
}

#' @rdname hlm_model_mm
#' @param spec the model so far.
#' @param var a level-1 predictor.
#' @param center "none" or "grand".
#' @export
level1_mm <- function(spec, var, center = c("none", "grand")) {
  center <- match.arg(center)
  if (!var %in% spec$data$l1vars || var == spec$outcome) stop(var, " is not a level-1 predictor")
  if (var %in% spec$l1$var) stop(var, " is already in the model")
  spec$l1 <- rbind(spec$l1, data.frame(var = var, center = center, stringsAsFactors = FALSE))
  spec$eq[[toupper(var)]] <- .mm_eq(FALSE, FALSE, spec$data, FALSE)
  spec
}

#' @rdname hlm_model_mm
#' @param coef "intercept" or a level-1 predictor in the model.
#' @param members member-unit characteristics (each enters as its weighted mean over the record's members).
#' @param clusters characteristics of the second classification's units.
#' @param members_random,clusters_random whether the coefficient varies randomly over the
#'   member units and over the second classification's units (NULL: unchanged).
#' @param more for further classifications ([mm_classification()]), a list named by their
#'   labels, each a list of `predictors` (the units' characteristics, as weighted means) and
#'   `random` (whether the coefficient varies over them); classifications left out are unchanged.
#' @export
level2_mm <- function(spec, coef = "intercept", members = character(0), clusters = character(0), members_random = NULL, clusters_random = NULL,
                      more = NULL) {
  key <- .mm_key(coef); eq <- spec$eq[[key]]; if (is.null(eq)) stop("add ", coef, " with level1_mm() first")
  D <- spec$data
  for (v in members) if (!v %in% D$memvars) stop(v, " is not a variable of the member file")
  for (v in clusters) if (!v %in% D$l2vars) stop(v, " is not a variable of the level-2 file")
  eq$members <- as.character(members); eq$clusters <- as.character(clusters)
  if (!is.null(members_random)) eq$members_random <- isTRUE(members_random)
  if (!is.null(clusters_random)) {
    if (isTRUE(clusters_random) && is.null(D$id2)) stop("random effects over a second classification need id2 in hlm_data_mm()")
    eq$clusters_random <- isTRUE(clusters_random)
  }
  for (lb in names(more)) {
    m <- D$more[[toupper(lb)]]; if (is.null(m)) stop("the data have no classification called ", lb)
    x <- more[[lb]]; cur <- .or(eq$more[[m$label]], list(predictors = character(0), random = FALSE))
    if (!is.null(x$predictors)) { pv <- as.character(unlist(x$predictors))
      for (v in pv) if (!v %in% m$memvars) stop(v, " is not a variable of the ", m$label, " file")
      cur$predictors <- pv }
    if (!is.null(x$random)) cur$random <- isTRUE(x$random)
    eq$more[[m$label]] <- cur
  }
  spec$eq[[key]] <- eq
  spec
}

# subscripts: i the level-1 unit, j a member unit, k the second classification's unit
.mm_sub <- function(spec) if (is.null(spec$data$id2)) "i" else "ik"

#' @export
print.hlm_spec_mm <- function(x, ...) {
  cat("Multiple-membership model:", nrow(x$data$l1), "level-1 records,", length(x$data$units), x$data$label, "units",
      if (!is.null(x$data$id2)) paste0("and ", length(x$data$clusters), " ", toupper(x$data$id2), " units"), "\n")
  cat(.mm_equations(x), sep = "\n")
  invisible(x)
}

.mm_equations <- function(spec) {
  G <- .greek(); P <- names(spec$eq); s1 <- .mm_sub(spec); D <- spec$data; nn <- !identical(.or(spec$settings$family, "normal"), "normal")
  lab <- D$label; cl <- if (!is.null(D$id2)) toupper(D$id2)
  xv <- function(p) { v <- toupper(spec$l1$var[p]); if (spec$l1$center[p] == "grand") paste0("(", v, "_", s1, " - mean)") else paste0(v, "_", s1) }
  t1 <- paste0(G$p, "0", s1); for (p in seq_len(nrow(spec$l1))) t1 <- c(t1, paste0(G$p, p, s1, "*", xv(p)))
  lhs <- if (nn) paste0("\u03b7_", s1) else paste0(toupper(spec$outcome), "_", s1)
  XL <- names(D$more)
  xdesc <- vapply(seq_along(XL), function(k) paste0("; ", .mm_xindex(k), " = ", XL[k], ", ", XL[k], "(i) its units of level-1 unit i (weights w_i", .mm_xindex(k), ")"), "")
  out <- c("Level-1 model", paste0("    ", lhs, " = ", paste(c(t1, if (!nn) paste0("e_", s1)), collapse = " + ")),
           paste0("Level-2 model (j = ", lab, if (!is.null(cl)) paste0(", k = ", cl), "; N(i) = the ", lab, " units of level-1 unit i, with weights w_ij",
                  paste(xdesc, collapse = ""), ")"))
  comb <- character(0); rnd <- character(0)
  for (p in seq_along(P) - 1) {
    e <- spec$eq[[P[p + 1]]]
    tt <- paste0("\u03b8", p)
    for (q in seq_along(e$members)) tt <- c(tt, paste0(G$b, p, q, "*", toupper(e$members[q]), "_N(i)"))
    for (r in seq_along(e$clusters)) tt <- c(tt, paste0(G$g, p, r, "*", toupper(e$clusters[r]), "_k"))
    # (the further classifications' coefficients numbered on across the classifications)
    nd <- 0
    for (k in seq_along(XL)) for (r in seq_along(e$more[[XL[k]]]$predictors)) { nd <- nd + 1
      tt <- c(tt, paste0("\u03b4", p, nd, "*", toupper(e$more[[XL[k]]]$predictors[r]), "_", XL[k], "(i)")) }
    rr <- c(if (isTRUE(e$members_random)) paste0("\u03a3_j\u2208N(i) w_ij b", p, "j"), if (isTRUE(e$clusters_random)) paste0("c", p, "k"))
    for (k in seq_along(XL)) if (isTRUE(e$more[[XL[k]]]$random)) { ix <- .mm_xindex(k)
      rr <- c(rr, paste0("\u03a3_", ix, "\u2208", XL[k], "(i) w_i", ix, " ", .mm_xletter(k), p, ix)) }
    out <- c(out, paste0("    ", G$p, p, s1, " = ", paste(c(tt, rr), collapse = " + ")))
    x <- if (p > 0) xv(p)
    comb <- c(comb, if (is.null(x)) tt else paste0(tt, "*", x))
    rnd <- c(rnd, if (is.null(x) || !length(rr)) rr else paste0(rr, "*", x))
  }
  out <- c(out, "Combined model", paste0("    ", lhs, " = ", paste(c(comb, rnd, if (!nn) paste0("e_", s1)), collapse = " + ")))
  mv <- unique(unlist(lapply(spec$eq, `[[`, "members")))
  if (length(mv)) out <- c(out, paste0("    (", paste(paste0(toupper(mv), "_N(i)"), collapse = ", "), ": the weighted mean over level-1 unit i's ",
                                     lab, " units, ", "\u03a3_j\u2208N(i) w_ij ", toupper(mv[1]), "_j", if (length(mv) > 1) ", ..." , ")"))
  out
}

# design: y, X, the member and cluster classifications of random effects (sparse Z, coefficient-major), d.f.
.mm_build <- function(spec) {
  D <- spec$data; d <- D$l1; P <- names(spec$eq); l1 <- spec$l1
  fam <- .or(spec$settings$family, "normal")
  used <- c(spec$outcome, l1$var, unlist(lapply(spec$eq, `[[`, "clusters")), spec$settings$trials)
  for (v in used) if (!is.numeric(d[[v]])) stop(v, " is not numeric")
  mvars <- unique(unlist(lapply(spec$eq, `[[`, "members")))
  for (v in mvars) if (!is.numeric(D$member_data[[v]])) stop(v, " is not numeric")
  # records with missing values of the model's level-1 or level-2 variables are left out, as are
  # members whose characteristics are missing (with the record's other weights rescaled? no: the record)
  mvbad <- if (length(mvars)) { b <- !stats::complete.cases(D$member_data[, mvars, drop = FALSE]); rowSums(matrix(b[D$unit], nrow(D$unit)) & !is.na(D$unit), na.rm = TRUE) > 0 } else rep(FALSE, nrow(d))
  # (further classifications: a record whose unit lacks a characteristic in the model is left out too)
  XL <- names(D$more)
  for (lb in XL) {
    m <- D$more[[lb]]; xv <- unique(unlist(lapply(spec$eq, function(e) e$more[[lb]]$predictors)))
    for (v in xv) if (!is.numeric(m$member_data[[v]])) stop(v, " is not numeric")
    if (length(xv)) { bb <- !stats::complete.cases(m$member_data[, xv, drop = FALSE]); mvbad <- mvbad | rowSums(matrix(bb[m$unit], nrow(m$unit)) & !is.na(m$unit), na.rm = TRUE) > 0 }
  }
  keep <- stats::complete.cases(d[, unique(used), drop = FALSE]) & !mvbad
  if (!any(keep)) stop("no records with complete data")
  d <- d[keep, , drop = FALSE]; unit <- D$unit[keep, , drop = FALSE]; W <- D$W[keep, , drop = FALSE]
  # units left after the deletion, in their order
  ul <- sort(unique(unit[!is.na(unit)])); umap <- match(seq_along(D$units), ul); unit <- matrix(umap[unit], nrow(unit))
  U <- length(ul); n <- nrow(d)
  # further classifications after the deletion: units, their unit matrix and weights
  xc <- lapply(D$more, function(m) { un <- m$unit[keep, , drop = FALSE]; ul2 <- sort(unique(un[!is.na(un)]))
    list(m = m, ul = ul2, unit = matrix(match(un, ul2), nrow(un)), W = m$W[keep, , drop = FALSE], U = length(ul2)) })
  cu <- NULL; K <- 0
  if (!is.null(D$id2)) { ck <- D$cluster[keep]; cl <- sort(unique(ck)); cu <- match(ck, cl); K <- length(cl) }
  y <- d[[spec$outcome]]
  a <- function(p) if (p == 0) rep(1, n) else { x <- d[[l1$var[p]]]; if (l1$center[p] == "grand") x - mean(x) else x }
  # the weighted mean of a member characteristic over each record's members
  wmean <- function(mv, unit, W) { x <- numeric(n); for (m in seq_len(ncol(unit))) { u <- unit[, m]; ok <- !is.na(u); x[ok] <- x[ok] + W[ok, m] * mv[u[ok]] }; x }
  mvar <- function(v) wmean(D$member_data[[v]][ul], unit, W)
  X <- NULL; lab <- character(0); info <- list(); zm <- list(); zc <- list(); zx <- lapply(xc, function(z) list())
  for (p in seq_along(P) - 1) {
    e <- spec$eq[[P[p + 1]]]; ap <- a(p)
    X <- cbind(X, ap); lab <- c(lab, paste0(P[p + 1], "/INTRCPT")); info[[length(info) + 1]] <- list(coef = P[p + 1], term = "INTRCPT", type = "intercept")
    for (v in e$members) { X <- cbind(X, ap * mvar(v)); lab <- c(lab, paste0(P[p + 1], "/", D$label, ":", toupper(v)))
      info[[length(info) + 1]] <- list(coef = P[p + 1], term = toupper(v), type = "member") }
    for (v in e$clusters) { X <- cbind(X, ap * d[[v]]); lab <- c(lab, paste0(P[p + 1], "/", toupper(D$id2), ":", toupper(v)))
      info[[length(info) + 1]] <- list(coef = P[p + 1], term = toupper(v), type = "cluster") }
    for (lb in XL) for (v in e$more[[lb]]$predictors) { z <- xc[[lb]]
      X <- cbind(X, ap * wmean(z$m$member_data[[v]][z$ul], z$unit, z$W)); lab <- c(lab, paste0(P[p + 1], "/", lb, ":", toupper(v)))
      info[[length(info) + 1]] <- list(coef = P[p + 1], term = toupper(v), type = paste0("more:", lb)) }
    if (isTRUE(e$members_random)) zm[[P[p + 1]]] <- ap
    if (isTRUE(e$clusters_random)) zc[[P[p + 1]]] <- ap
    for (lb in XL) if (isTRUE(e$more[[lb]]$random)) zx[[lb]][[P[p + 1]]] <- ap
  }
  colnames(X) <- lab
  mfac <- function(z, unit, W, U) {
    q <- length(z); if (!q) return(list(Z = Matrix::Matrix(0, n, 0, sparse = TRUE), q = 0, U = U, cov = matrix(0, n, 0), names = character(0)))
    ii <- integer(0); jj <- integer(0); xx <- numeric(0)
    for (k in seq_len(q)) for (m in seq_len(ncol(unit))) { u <- unit[, m]; ok <- !is.na(u)
      ii <- c(ii, which(ok)); jj <- c(jj, (k - 1) * U + u[ok]); xx <- c(xx, W[ok, m] * z[[k]][ok]) }
    list(Z = Matrix::sparseMatrix(ii, jj, x = xx, dims = c(n, q * U)), q = q, U = U, cov = do.call(cbind, z), names = names(z))
  }
  cfac <- function(z) {
    q <- length(z); if (!q) return(list(Z = Matrix::Matrix(0, n, 0, sparse = TRUE), q = 0, U = K, cov = matrix(0, n, 0), names = character(0)))
    list(Z = Matrix::sparseMatrix(rep(seq_len(n), q), unlist(lapply(seq_len(q), function(k) (k - 1) * K + cu)), x = unlist(z), dims = c(n, q * K)),
         q = q, U = K, cov = do.call(cbind, z), names = names(z))
  }
  facs <- list(members = mfac(zm, unit, W, U), clusters = cfac(zc))
  if (is.null(D$id2)) facs$clusters <- NULL
  for (lb in XL) facs[[lb]] <- mfac(zx[[lb]], xc[[lb]]$unit, xc[[lb]]$W, xc[[lb]]$U)
  nt <- if (fam == "binomial") d[[spec$settings$trials]] else NULL
  # d.f. (approximate, after HLM's): a member predictor's coefficient in an equation random over member
  # units, U - (member predictors) - 1; a cluster predictor's in one random over clusters, K - (cluster
  # predictors) - 1; an intercept: the smaller such count where its equation is random; else N - p
  df <- vapply(info, function(z) { e <- spec$eq[[z$coef]]; p <- ncol(X)
    dm <- if (isTRUE(e$members_random)) U - length(e$members) - 1; dc <- if (isTRUE(e$clusters_random)) K - length(e$clusters) - 1
    dx <- lapply(XL, function(lb) if (isTRUE(e$more[[lb]]$random)) xc[[lb]]$U - length(e$more[[lb]]$predictors) - 1); names(dx) <- XL
    if (startsWith(z$type, "more:")) return(.or(dx[[sub("^more:", "", z$type)]], n - p))
    switch(z$type, member = .or(dm, n - p), cluster = .or(dc, n - p), intercept = { all <- unlist(c(list(dm, dc), dx)); if (is.null(all)) n - p else min(all) }) }, 1)
  list(d = d, y = y, X = X, n = n, U = U, K = K, facs = facs, info = info, df = df, keep = keep,
       member_ids = D$units[ul], cluster_ids = if (K) D$clusters[sort(unique(D$cluster[keep]))], unit = unit, W = W, cluster = cu, nt = nt,
       more = lapply(xc, function(z) list(U = z$U, ids = z$m$units[z$ul], unit = z$unit, W = z$W)))
}

#' @rdname hlm_model_mm
#' @param method "ML" (the only method for linear models), "PQL" (Bernoulli, binomial and Poisson
#'   outcomes; their default), "Laplace" (full ML by the sparse Laplace approximation, the method
#'   for ordinal, multinomial and count outcomes) or "SNUTS" (Bayesian: the Laplace fit, then
#'   [snuts()]); by default the first the outcome can use.
#' @return `run_mm()`: a fitted model; `residuals()` gives the empirical Bayes estimates of each
#'   member unit's (`level = "members"`) or cluster's (`"clusters"`) random effects.
#' @export
run_mm <- function(spec, method = NULL, lrt = TRUE, df = NULL) {
  if (!inherits(spec, "hlm_spec_mm")) stop("give a model from hlm_model_mm()")
  method <- .xc_method(spec, method)
  dfm <- .ssx_df_check(df, method, spec)
  if (!is.null(spec$settings$bayes)) return(.run_bayes_xc(spec))
  # full ML by the sparse Laplace approximation (R/slap.R): ordinal, multinomial and count
  # outcomes always, Bernoulli, binomial and Poisson outcomes when asked
  fam <- .or(spec$settings$family, "normal")
  if (identical(method, "SNUTS")) return(.snuts_from(.run_mm_lap(spec), spec))
  if (fam %in% c("ordinal", "multinomial", "negbin", "zip", "zinb") || (identical(method, "Laplace") && fam != "normal")) return(.run_mm_lap(spec))
  b <- .mm_build(spec)
  if (!sum(vapply(b$facs, `[[`, 1, "q"))) stop("the model has no random effects")
  dg <- rep(FALSE, length(b$facs))
  nn <- !identical(.or(spec$settings$family, "normal"), "normal")
  f <- if (nn) .pql_xc(spec, b, b$facs, dg) else .xc_fit(b$y, b$X, b$facs, dg)
  lab <- colnames(b$X); g <- stats::setNames(drop(f$gamma), lab); V <- as.matrix(f$V); dimnames(V) <- list(lab, lab)
  Tm <- lapply(seq_along(b$facs), function(k) { Tk <- as.matrix(f$T[[k]]); dimnames(Tk) <- list(b$facs[[k]]$names, b$facs[[k]]$names); Tk })
  names(Tm) <- names(b$facs)
  XL <- names(spec$data$more)
  fit <- structure(list(spec = spec, gamma = g, vcov = V, sigma2 = f$s2, tau_members = Tm$members, tau_clusters = Tm$clusters,
                        tau_more = if (length(XL)) Tm[XL], more_units = if (length(XL)) vapply(b$more, `[[`, 1, "U"),
                        deviance = f$dev, df = stats::setNames(b$df, lab), n = b$n, members = b$U, clusters = b$K, method = "ML",
                        npar = length(g) + 1 + f$npar_tau, build = b, fin = f, n_deleted = sum(!b$keep)),
                   class = c("hlm_mm_fit", "hlm_crossed_fit"))
  fit$iter_info <- f$iter
  if (nn) fit <- .nn_finish(fit, spec, f) else if (lrt) fit$lrt <- .mm_lrt(fit)
  if (!is.null(dfm)) fit$small_sample <- .ss_attach(fit, dfm)
  fit
}

# Likelihood-ratio tests of each classification's random effects (normal outcomes, full ML): the
# model refitted without them (a single-level regression when no random effects are left). With one
# variance dropped the statistic is referred to a 50:50 mixture of chi-squares with 0 and 1 d.f.
# (the null value is on the boundary); with more, to a chi-square with as many d.f. as dropped
# parameters, which is conservative (Snijders & Bosker, 2012, sec. 6.2.1; Leckie, 2013, C13.2.3).
.mm_lrt <- function(fit) {
  spec <- fit$spec; out <- list()
  rnd <- function(e, side) if (side %in% c("members", "clusters")) isTRUE(e[[paste0(side, "_random")]]) else isTRUE(e$more[[side]]$random)
  sides <- c("members", "clusters", names(spec$data$more))
  for (side in sides) {
    q <- sum(vapply(spec$eq, rnd, TRUE, side)); if (!q) next
    s0 <- spec
    for (p in names(s0$eq)) if (side %in% c("members", "clusters")) s0$eq[[p]][[paste0(side, "_random")]] <- FALSE else s0$eq[[p]]$more[[side]]$random <- FALSE
    left <- any(vapply(s0$eq, function(e) any(vapply(sides, function(sd) rnd(e, sd), TRUE)), TRUE))
    d0 <- if (left) run_mm(s0, lrt = FALSE)$deviance else {
      r <- stats::lm.fit(fit$build$X, fit$build$y)$residuals; n <- length(r); n * (log(2 * pi * sum(r^2) / n) + 1) }
    df <- q * (q + 1) / 2; lr <- max(0, d0 - fit$deviance)
    out[[side]] <- list(side = side, label = switch(side, members = spec$data$label, clusters = toupper(spec$data$id2), side), deviance0 = d0,
                        lr = lr, df = df, p = if (df == 1) 0.5 * stats::pchisq(lr, 1, lower.tail = FALSE) else stats::pchisq(lr, df, lower.tail = FALSE),
                        mixture = df == 1)
  }
  out
}

# Coverage intervals, variance partition coefficients by care profile, and intraclass correlations
# (Leckie, 2013, C13.2.4). VPCs and ICCs use the intercepts' random effects with level-1 predictors
# at 0; for logit models on the latent scale (level-1 variance pi^2 / 3).
.mm_interpret <- function(fit) {
  D <- fit$spec$data; fam <- .or(fit$family, "normal"); g <- fit$gamma; info <- fit$build$info
  s2 <- if (fam == "normal") fit$sigma2 else if (fam %in% c("bernoulli", "binomial")) pi^2 / 3 else NA_real_
  cov <- list()
  XL <- names(D$more)
  for (side in c("members", "clusters", XL)) {
    Tm <- switch(side, members = fit$tau_members, clusters = fit$tau_clusters, fit$tau_more[[side]])
    for (k in seq_len(NROW(Tm))) {
      p <- rownames(Tm)[k]; j <- which(vapply(info, function(z) z$coef == p && z$type == "intercept", TRUE))[1]
      ctr <- if (is.na(j)) 0 else unname(g[j]); sd <- sqrt(Tm[k, k])
      cov[[length(cov) + 1]] <- list(side = side, label = switch(side, members = D$label, clusters = toupper(D$id2), side), effect = p,
                                     center = ctr, sd = sd, lower = ctr - 1.96 * sd, upper = ctr + 1.96 * sd)
    }
  }
  if (fam == "normal") cov[[length(cov) + 1]] <- list(side = "level1", label = "level 1", effect = "e", center = 0, sd = sqrt(s2),
                                                       lower = -1.96 * sqrt(s2), upper = 1.96 * sqrt(s2))
  tb <- if (length(fit$tau_members) && rownames(fit$tau_members)[1] == "INTRCPT1") fit$tau_members[1, 1] else 0
  tc <- if (length(fit$tau_clusters) && rownames(fit$tau_clusters)[1] == "INTRCPT1") fit$tau_clusters[1, 1] else 0
  out <- list(coverage = cov, family = fam, level1_variance = s2, latent = fam != "normal")
  if (is.na(s2) || tb <= 0) return(out)
  b <- fit$build; sw2 <- rowSums(b$W^2, na.rm = TRUE)
  mx <- min(4, max(rowSums(!is.na(b$unit))))
  # further classifications: their intercept variances at this sample's mean sum of squared weights
  xv <- vapply(XL, function(lb) { Tm <- fit$tau_more[[lb]]; if (length(Tm) && rownames(Tm)[1] == "INTRCPT1") Tm[1, 1] * mean(rowSums(b$more[[lb]]$W^2, na.rm = TRUE)) else 0 }, 1)
  xo <- sum(xv)
  prof <- function(lab, s) { tot <- tb * s + tc + xo + s2
    list(profile = lab, sum_w2 = s, members = tb * s / tot, clusters = if (fit$clusters) tc / tot, more = if (length(XL)) as.list(xv / tot), level1 = s2 / tot) }
  vpc <- c(lapply(seq_len(mx), function(m) prof(if (m == 1) "1" else paste0(m, ", equally weighted"), 1 / m)),
           list(prof(sprintf("this sample's mean sum of w^2 (%.3f)", mean(sw2)), mean(sw2))))
  icc <- function(pair, num, s1) list(pair = pair, value = num / (tb * s1 + tc + xo + s2))
  same <- if (fit$clusters) paste0(" (in the same ", toupper(D$id2), ")") else ""
  ic <- list(icc(paste0("the same single ", D$label, " unit", same), tb + tc, 1),
             icc(paste0("the same two ", D$label, " units, half each", same), 0.5 * tb + tc, 0.5),
             icc(paste0("one of two ", D$label, " units in common, half each", same), 0.25 * tb + tc, 0.5))
  if (fit$clusters) ic[[4]] <- icc(paste0("no ", D$label, " unit in common, the same ", toupper(D$id2), " (one ", D$label, " unit each)"), tc, 1)
  out$vpc <- vpc; out$icc <- ic; out
}

.mm_interp_lines <- function(fit) {
  D <- fit$spec$data; o <- character(0); add <- function(...) o <<- c(o, sprintf(...))
  if (length(fit$lrt)) {
    add("Likelihood-ratio tests of each classification (the model refitted without its random effects)")
    for (t in fit$lrt) add("  %-12s deviance without %s, LR = %.3f, d.f. = %d, p %s%s", t$label, formatC(t$deviance0, format = "f", digits = 3), t$lr, as.integer(t$df),
                           if (t$p < 0.001) "< 0.001" else paste0("= ", formatC(t$p, format = "f", digits = 3)),
                           if (t$mixture) " (50:50 mixture of chi-squares with 0 and 1 d.f.)" else " (conservative)")
    add("")
  }
  I <- .mm_interpret(fit)
  add("95%% coverage intervals (the fixed effect +/- 1.96 SD%s)", if (I$latent) "; logit scale" else "")
  for (c in I$coverage) add("  %-24s %10s +/- 1.96 x %-9s = (%s, %s)", paste(c$label, if (c$side != "level1") c$effect), .fmt(c$center), formatC(c$sd, format = "f", digits = 5),
                            formatC(c$lower, format = "f", digits = 3), formatC(c$upper, format = "f", digits = 3))
  if (length(I$vpc)) {
    add(""); add("Variance partition by care profile (intercepts' random effects, level-1 predictors at 0%s)", if (I$latent) "; latent scale, level-1 variance pi^2/3" else "")
    XL <- names(D$more)
    add("  %-44s %9s%s%s %9s", paste(D$label, "units per level-1 unit"), D$label, if (fit$clusters) sprintf(" %9s", toupper(D$id2)) else "",
        paste(sprintf(" %9s", XL), collapse = ""), "level 1")
    for (v in I$vpc) add("  %-44s %9.3f%s%s %9.3f", v$profile, v$members, if (fit$clusters) sprintf(" %9.3f", v$clusters) else "",
                         paste(sprintf(" %9.3f", unlist(v$more)), collapse = ""), v$level1)
    if (length(XL)) add("  (%s at this sample's mean sum of squared weights)", paste(XL, collapse = ", "))
    add(""); add("Intraclass correlations of two level-1 units' outcomes%s", if (length(XL)) paste0(" (with no ", paste(XL, collapse = " or "), " unit in common)") else "")
    for (v in I$icc) add("  %-68s %7.3f", v$pair, v$value)
  }
  o
}

#' @export
print.hlm_mm_fit <- function(x, ...) {
  G <- .greek(); D <- x$spec$data; b <- x$build
  cat("Multiple-membership model,", if (isTRUE(x$method == "PQL")) paste(x$family, "outcome, unit-specific model, full PQL") else "full maximum likelihood", "\n")
  cat("Level-1 units: ", x$n, "  ", D$label, " units: ", x$members, if (x$clusters) paste0("  ", toupper(D$id2), " units: ", x$clusters),
      if (length(x$more_units)) paste0("  ", names(x$more_units), " units: ", x$more_units, collapse = ""), "\n", sep = "")
  nm <- rowSums(!is.na(b$unit))
  cat(sprintf("%s units per level-1 unit: %d to %d (mean %.2f); weights: %s\n", D$label, min(nm), max(nm), mean(nm),
              .or(D$wdesc, "equal")))
  if (isTRUE(x$n_deleted > 0)) cat(x$n_deleted, "level-1 records with missing values left out\n")
  cat("\n"); cat(.mm_equations(x$spec), sep = "\n")
  if (is.numeric(x$sigma2) && !is.na(x$sigma2)) cat("\n", G$s, " = ", formatC(x$sigma2, format = "f", digits = 5), "\n", sep = "")
  pr <- function(Tm, nm) { if (!length(Tm)) return(); cat("\n", nm, "\n", sep = ""); for (i in seq_len(nrow(Tm)))
    cat(sprintf("  %-24s", rownames(Tm)[i]), paste(formatC(Tm[i, ], format = "f", digits = 5, width = 12), collapse = ""), "\n", sep = "") }
  pr(x$tau_members, paste0(G$t, " (", D$label, ", b)")); if (x$clusters) pr(x$tau_clusters, paste0(G$t, " (", toupper(D$id2), ", c)"))
  for (k in seq_along(x$tau_more)) pr(x$tau_more[[k]], paste0(G$t, " (", names(x$tau_more)[k], ", ", .mm_xletter(k), ")"))
  if (!is.na(x$deviance)) cat("\nDeviance =", formatC(x$deviance, format = "f", digits = 6), "\nNumber of estimated parameters =", x$npar,
                              sprintf("\nAIC = %.3f, BIC = %.3f", x$deviance + 2 * x$npar, x$deviance + log(x$n) * x$npar), "\n\n") else cat("\n")
  se <- sqrt(diag(x$vcov)); z <- x$gamma / se
  ss <- x$small_sample
  if (!is.null(ss)) { se <- ss$se; z <- x$gamma / se }
  cat(sprintf("%-32s %12s %12s %9s %8s %8s\n", "Fixed effect", "Coefficient", "SE", "t-ratio", if (is.null(ss)) "d.f." else .ssx_head(ss), "p-value"))
  for (i in seq_along(x$gamma)) cat(sprintf("%s %12s %12s %9.3f %8s %8s\n", format(names(x$gamma)[i], width = 32), .fmt(x$gamma[i]), .fmt(se[i]), z[i],
                                            if (is.null(ss)) as.character(as.integer(x$df[i])) else sprintf("%.2f", ss$df[i]), .fmt_p(p_t(z[i], if (is.null(ss)) x$df[i] else ss$df[i]))))
  if (!is.null(ss)) cat(.ssx_notes(ss), sep = "\n")
  cat("\n"); cat(.mm_interp_lines(x), sep = "\n")
  .print_boundary(x)
  invisible(x)
}

#' @export
residuals.hlm_mm_fit <- function(object, level = c("members", "clusters"), ...) {
  b <- object$build; f <- object$fin; XL <- names(object$spec$data$more)
  level <- if (length(level) == 1 && toupper(level) %in% XL) toupper(level) else match.arg(level, c("members", "clusters"))
  k <- match(level, names(b$facs)); if (is.na(k) || !b$facs[[k]]$q) stop("no random effects over ", switch(level, members = object$spec$data$label, clusters = "clusters", level))
  off <- c(0, cumsum(vapply(b$facs, function(z) z$q * z$U, 1)))[k]; q <- b$facs[[k]]$q; U <- b$facs[[k]]$U
  # posterior covariance of the random effects: s2 Lam A^-1 Lam' (the PQL working model's, for non-normal outcomes)
  m <- ncol(f$Lam); s2 <- if (is.null(object$family) || isTRUE(f$od)) f$s2 else 1
  idx <- off + seq_len(q * U)
  E <- Matrix::sparseMatrix(idx, seq_along(idx), x = 1, dims = c(m, length(idx)))
  LtE <- Matrix::crossprod(f$Lam, E); S <- Matrix::solve(f$ch, LtE, system = "A")
  pv <- s2 * Matrix::colSums(LtE * S)
  xm <- if (level %in% XL) b$more[[level]]
  ids <- switch(level, members = b$member_ids, clusters = b$cluster_ids, xm$ids)
  nid <- suppressWarnings(as.numeric(ids)); if (!anyNA(nid)) ids <- nid   # numeric IDs as numbers
  out <- data.frame(id = ids, stringsAsFactors = FALSE)
  names(out) <- switch(level, members = .or(object$spec$data$member_id, "member"), clusters = object$spec$data$id2,
                       .or(object$spec$data$more[[level]]$id, tolower(level)))
  uw <- switch(level, members = list(b$unit, b$W), clusters = NULL, list(xm$unit, xm$W))
  out$n <- if (is.null(uw)) as.vector(table(factor(b$cluster, levels = seq_len(U)))) else as.vector(table(factor(uw[[1]][!is.na(uw[[1]])], levels = seq_len(U))))
  if (!is.null(uw)) out$n_weighted <- as.vector(tapply(uw[[2]][!is.na(uw[[1]])], factor(uw[[1]][!is.na(uw[[1]])], levels = seq_len(U)), sum))
  for (a in seq_len(q)) { nm <- toupper(gsub("[^A-Za-z0-9]", "", b$facs[[k]]$names[a])); i <- (a - 1) * U + seq_len(U)
    out[[paste0("EB", nm)]] <- f$u[off + i]; out[[paste0("PSD", nm)]] <- sqrt(pv[i]) }
  out
}

# ------------------------------------------------------------------ JSON interface

#' Multiple-membership model specification from a plain list
#'
#' `outcome`; optional `distribution` (`family`, `trials`); `level1` (a list of `var`,
#' `center`); `equations` (one per coefficient: `coef`, `members` and `clusters` predictors,
#' `members_random`, `clusters_random`).
#' @param x list (for example from `jsonlite::fromJSON(..., simplifyVector = FALSE)`).
#' @param data data from [hlm_data_mm()].
#' @return a specification for [run_mm()]; `mm_spec_to_list()` turns one back into a list.
#' @export
mm_spec_from_list <- function(x, data) {
  if (is.null(x$outcome)) stop("choose the outcome")
  ds <- x$distribution
  spec <- hlm_model_mm(data, x$outcome, family = .or(ds$family, "normal"), trials = ds$trials)
  if (!is.null(x$estimation$snuts)) spec$settings$snuts <- x$estimation$snuts
  if (isTRUE(ds$family %in% c("zip", "zinb")) && !is.null(ds$zero_inflation))
    spec <- zero_inflation(spec, predictors = as.character(unlist(ds$zero_inflation$predictors)), random = isTRUE(ds$zero_inflation$random))
  for (v in .as_records(x$level1)) spec <- level1_mm(spec, v$var, center = .or(v$center, "none"))
  ch <- function(z) as.character(unlist(z))
  # (the app's cross-classified model pane writes row and col for the member units and the second
  # classification; without a second classification its random effects are left out)
  for (e in .as_records(x$equations)) {
    cr <- .or(e[["clusters_random"]], e[["col_random"]]); if (is.null(data$id2)) cr <- FALSE
    mo <- e[["more"]]; if (length(mo)) { mo <- lapply(mo, function(z) list(predictors = ch(z$predictors), random = z$random)); names(mo) <- toupper(names(mo)) }
    spec <- level2_mm(spec, .or(e[["coef"]], "intercept"), members = ch(.or(e[["members"]], e[["row"]])), clusters = ch(.or(e[["clusters"]], e[["col"]])),
                      members_random = .or(e[["members_random"]], e[["row_random"]]), clusters_random = cr,
                      more = if (length(mo)) mo[intersect(toupper(names(mo)), names(data$more))])
  }
  spec
}

#' @rdname mm_spec_from_list
#' @param spec a multiple-membership specification.
#' @export
mm_spec_to_list <- function(spec) {
  nm <- function(k) if (k == "INTRCPT1") "intercept" else tolower(k)
  st <- spec$settings
  list(outcome = spec$outcome, distribution = if (!identical(.or(st$family, "normal"), "normal")) Filter(Negate(is.null), list(family = st$family, trials = st$trials,
         zero_inflation = if (!is.null(st$zi)) list(predictors = as.list(st$zi$predictors), random = isTRUE(st$zi$random)))),
       level1 = lapply(seq_len(nrow(spec$l1)), function(i) list(var = spec$l1$var[i], center = spec$l1$center[i])),
       equations = lapply(names(spec$eq), function(k) { e <- spec$eq[[k]]
         c(list(coef = nm(k), members = as.list(e$members), clusters = as.list(e$clusters), members_random = isTRUE(e$members_random),
              clusters_random = isTRUE(e$clusters_random)),
           if (length(e$more)) list(more = lapply(e$more, function(z) list(predictors = as.list(z$predictors), random = isTRUE(z$random))))) }),
       estimation = list(method = "ML"))
}

#' Results of a multiple-membership fit as plain lists
#' @param fit a fit from [run_mm()].
#' @export
mm_results <- function(fit) {
  D <- fit$spec$data; info <- fit$build$info
  # ordinal: the thresholds after the fixed effects; multinomial: each category's fixed effects in
  # turn (as crossed_results())
  if (!is.null(fit$categories) && fit$family %in% c("ordinal", "multinomial")) {
    Cc <- fit$categories - 1
    info <- if (identical(fit$family, "multinomial")) unlist(lapply(seq_len(Cc) - 1, function(m) lapply(info, function(z) c(z, list(category = m)))), recursive = FALSE)
            else c(info, lapply(seq_len(Cc - 1) + 1, function(m) list(coef = "THRESHOLD", term = paste0("THOLD", m), type = "threshold")))
  }
  se <- sqrt(diag(fit$vcov)); dfx <- fit$df; ss <- fit$small_sample
  if (!is.null(ss)) { se <- ss$se; dfx <- ss$df }
  z <- fit$gamma / se
  fixed <- lapply(seq_along(fit$gamma), function(i) c(info[[i]], list(effect = names(fit$gamma)[i], coefficient = unname(fit$gamma[i]),
    se = unname(se[i]), t = unname(z[i]), df = unname(dfx[i]), p = unname(p_t(z[i], dfx[i])))))
  mat <- function(m) if (length(m)) list(names = as.list(rownames(m)), values = lapply(seq_len(nrow(m)), function(i) as.list(unname(m[i, ]))))
  vc <- list()
  add <- function(Tm, side) if (length(Tm)) for (k in seq_len(nrow(Tm)))
    vc[[length(vc) + 1]] <<- list(effect = rownames(Tm)[k], side = side, variance = Tm[k, k], sd = sqrt(Tm[k, k]))
  add(fit$tau_members, "members"); add(fit$tau_clusters, "clusters"); for (lb in names(fit$tau_more)) add(fit$tau_more[[lb]], lb)
  list(model = "MM", method = fit$method, family = .or(fit$family, "normal"), n = fit$n, members = fit$members, clusters = fit$clusters,
       member_label = D$label, cluster_label = if (!is.null(D$id2)) toupper(D$id2), n_deleted = fit$n_deleted,
       equations = .mm_equations(fit$spec), fixed = fixed, sigma2 = if (isTRUE(is.finite(fit$sigma2))) fit$sigma2,
       tau_members = mat(fit$tau_members), tau_clusters = mat(fit$tau_clusters), variance = vc,
       more = if (length(fit$more_units)) lapply(names(fit$more_units), function(lb) list(label = lb, units = unname(fit$more_units[lb]), tau = mat(fit$tau_more[[lb]]),
                                                                                  sum_w2 = mean(rowSums(fit$build$more[[lb]]$W^2, na.rm = TRUE)))),
       deviance = if (isTRUE(is.finite(fit$deviance))) fit$deviance, npar = if (isTRUE(is.finite(fit$npar))) fit$npar,
       df_method = if (!is.null(ss)) ss$method, df_boundary = if (!is.null(ss)) isTRUE(ss$boundary),
       lrt = if (length(fit$lrt)) unname(fit$lrt), interpretation = tryCatch(.mm_interpret(fit), error = function(e) NULL),
       laplace = if (inherits(fit, "hlm_mm_lap_fit")) .slap_results(fit),
       text = utils::capture.output(print(fit)))
}

#' @rdname mm_spec_from_list
#' @return `mm_equations()`: the level-1, level-2 and combined equations as MathML.
#' @export
mm_equations <- function(spec) {
  G <- .greek(); P <- names(spec$eq); l1 <- spec$l1; s1 <- .mm_sub(spec); D <- spec$data
  fam <- .or(spec$settings$family, "normal")
  Y <- if (fam == "normal") list(sym = toupper(spec$outcome), sub = s1, var = TRUE) else list(sym = "\u03b7", sub = s1)
  xvar <- function(p) if (p > 0) list(var = toupper(l1$var[p]), vsub = s1, center = l1$center[p])
  t1 <- c(list(list(sym = G$p, sub = paste0("0", s1))), lapply(seq_len(nrow(l1)), function(p) c(list(sym = G$p, sub = paste0(p, s1)), xvar(p))))
  if (fam == "normal") t1 <- c(t1, list(list(sym = "e", sub = s1)))
  # the sum over the record's member units, with their weights
  sw <- paste0("<munder><mo>\u2211</mo><mrow><mi>j</mi><mo>\u2208</mo><mi>N</mi><mo>(</mo><mi>i</mi><mo>)</mo></mrow></munder>",
               "<msub><mi>w</mi><mi>ij</mi></msub>")
  l2 <- list(); comb <- list(); rnd <- list()
  for (p in seq_along(P) - 1) {
    e <- spec$eq[[P[p + 1]]]; xt <- xvar(p)
    tt <- list(list(sym = "\u03b8", sub = as.character(p)))
    for (q in seq_along(e$members)) tt[[length(tt) + 1]] <- list(sym = G$b, sub = paste0(p, q), var = toupper(e$members[q]), vsub = "N(i)", center = "none")
    for (r in seq_along(e$clusters)) tt[[length(tt) + 1]] <- list(sym = G$g, sub = paste0(p, r), var = toupper(e$clusters[r]), vsub = "k", center = "none")
    rr <- list()
    if (isTRUE(e$members_random)) rr[[length(rr) + 1]] <- list(sym = "b", sub = paste0(p, "j"), pre = sw)
    if (isTRUE(e$clusters_random)) rr[[length(rr) + 1]] <- list(sym = "c", sub = paste0(p, "k"))
    XL <- names(D$more)
    nd <- 0
    for (k in seq_along(XL)) { z <- e$more[[XL[k]]]; ix <- .mm_xindex(k)
      for (r in seq_along(z$predictors)) { nd <- nd + 1
        tt[[length(tt) + 1]] <- list(sym = "\u03b4", sub = paste0(p, nd), var = toupper(z$predictors[r]), vsub = paste0(XL[k], "(i)"), center = "none") }
      if (isTRUE(z$random)) rr[[length(rr) + 1]] <- list(sym = .mm_xletter(k), sub = paste0(p, ix),
        pre = paste0("<munder><mo>\u2211</mo><mrow><mi>", ix, "</mi><mo>\u2208</mo><mi>", XL[k], "</mi><mo>(</mo><mi>i</mi><mo>)</mo></mrow></munder><msub><mi>w</mi><mi>i", ix, "</mi></msub>")) }
    l2[[length(l2) + 1]] <- list(lhs = list(sym = G$p, sub = paste0(p, s1)), terms = c(tt, rr))
    withx <- function(t) { if (!is.null(xt)) { if (is.null(t$var)) { t$var <- xt$var; t$vsub <- xt$vsub; t$center <- xt$center } else t$times <- list(xt) }; t }
    comb <- c(comb, lapply(tt, withx)); rnd <- c(rnd, lapply(rr, withx))
  }
  all <- c(comb, rnd); if (fam == "normal") all <- c(all, list(list(sym = "e", sub = s1)))
  list(levels = list(list(level = 1, mathml = .mml_block(list(list(lhs = Y, terms = t1)))), list(level = 2, mathml = .mml_block(l2))),
       combined = .mml_wrapped(list(lhs = Y, terms = all), per = 3),
       text = .mm_equations(spec))
}

# the load_mm request's data description
.mm_describe <- function(d) {
  one <- function(df, vars) list(n = nrow(df), variables = lapply(vars, function(v) { x <- df[[v]]
    if (is.numeric(x)) list(name = v, n = sum(!is.na(x)), mean = mean(x, na.rm = TRUE), sd = stats::sd(x, na.rm = TRUE), min = min(x, na.rm = TRUE), max = max(x, na.rm = TRUE))
    else list(name = v, n = sum(!is.na(x))) }))
  cl <- if (!is.null(d$id2)) d$l1[!duplicated(d$cid), , drop = FALSE]
  mem <- one(d$member_data, d$memvars); clu <- if (!is.null(cl)) one(cl, d$l2vars)
  # (rows and cols as well, for the app's cross-classified panes: the member units and the second classification)
  list(level1 = one(d$l1, d$l1vars), members = mem, clusters = clu, rows = mem, cols = .or(clu, list(n = 0, variables = list())),
       kind = "mm", crossed = TRUE, mm = TRUE, member_id = d$member_id, member_label = d$label, id2 = d$id2, row_id = d$label, col_id = d$id2,
       member_columns = as.list(d$members), weight_columns = if (length(d$weights)) as.list(d$weights), rescaled = d$rescaled,
       format = .or(d$format, "compact"), weighting = .or(d$weighting, "given"), weights_text = .or(d$wdesc, "equal"),
       n_members = list(min = min(d$n_members), max = max(d$n_members), mean = mean(d$n_members)),
       units = list(members = length(d$units), clusters = length(d$clusters)),
       more = if (length(d$more)) unname(lapply(d$more, function(m) c(list(label = m$label, id = m$id, units = length(m$units), weights_text = m$wdesc,
         n_members = list(min = min(m$n_members), max = max(m$n_members), mean = mean(m$n_members))), list(variables = one(m$member_data, m$memvars)$variables)))))
}
