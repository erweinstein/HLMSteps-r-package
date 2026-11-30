# Writing HLM's MDM files and reading MDM templates (.mdmt), Nov 27, 2026.
# The layout is the one read_mdm() reads (HLM internals doc, section 13a).

#' Write data as an HLM MDM file
#'
#' Writes data in the binary MDM format of HLM 8's programs, so HLM for Windows can
#' open it ("Edit/Run old MDM file", or a command file's `#WHLM CMD FILE FOR` line)
#' without going through its MDM step. The program follows from the data: HLM2 or
#' HLM3 for [hlm_data()] data (HLM2 with a spatial dependence file when `neighbors` is
#' given; HMLM or HMLM2 when `occasion` is given), HLM4 for four-level data, and HCM2,
#' HCM3 or HLMHCM for [hlm_data_crossed()] data.
#' @param data data from [hlm_data()], [hlm_data_crossed()] or [hlm_data_mdm()].
#' @param path the `.mdm` file to write.
#' @param sources optional names of the source files, stored in the file as HLM
#'   does (one per file; shown by HLM, not used).
#' @param neighbors for an HLM2 file with a spatial dependence file: each level-2
#'   unit's neighbours, as for [spatial()] (default: those read from an MDM file).
#' @param occasion for an HMLM or HMLM2 file: the names of the level-1 indicator
#'   variables of the occasions (default: those read from an MDM file).
#' @details IDs may be numbers or text (at most 12 characters, as in HLM). Variable
#'   names are written in capitals and may have at most 8 characters.
#' @return `path`, invisibly.
#' @seealso [read_mdm()], [write_mdmt()]
#' @export
write_mdm <- function(data, path, sources = NULL, neighbors = data$mdm_neighbors, occasion = data$mdm_occasion) {
  writeBin(.mdm_bytes(data, sources, neighbors = neighbors, occasion = occasion), path)
  invisible(path)
}

# writing helpers: e$add(raw), e$i32(), e$f64() (NA as -1e36), e$i16(), e$id() (numbers
# or 13-byte text IDs), e$name(), e$paths(); e$bytes() joins what was added
.mdm_writer <- function(chr, data = NULL) {
  e <- new.env(); e$out <- list(); e$chr <- chr
  e$add <- function(x) e$out[[length(e$out) + 1]] <- x
  e$i32 <- function(x) e$add(writeBin(as.integer(x), raw(), size = 4, endian = "little"))
  e$i16 <- function(x) e$add(writeBin(as.integer(x), raw(), size = 2, endian = "little"))
  e$f64 <- function(x) { x <- as.numeric(x); x[is.na(x)] <- -1e36; e$add(writeBin(x, raw(), size = 8, endian = "little")) }
  e$left <- FALSE                                 # Stata's text IDs: left-justified and null-padded
  e$id <- function(x) {
    if (!e$chr) return(e$f64(x))
    for (s in as.character(x)) e$add(if (e$left) { b <- charToRaw(s); c(b, raw(13 - length(b))) } else c(charToRaw(formatC(s, width = 12)), as.raw(0)))
  }
  e$name <- function(v) for (s in v) e$add(c(charToRaw(formatC(toupper(s), width = 8)), charToRaw("    "), as.raw(0)))
  e$paths <- function(src, k) {
    src <- if (is.null(src)) rep("", k) else rep_len(as.character(src), k)
    e$i32(260)
    for (s in src) { b <- charToRaw(enc2native(s)); b <- b[seq_len(min(length(b), 259))]; e$add(c(b, raw(260 - length(b)))) }
  }
  e$bytes <- function() do.call(c, e$out)
  e$left <- isTRUE(abs(.or(data$mdm_source_code, -9L)) == 8L)
  e
}

# checks common to every program: numeric variables with HLM's 8-character names, and
# IDs that are all numbers or all text of at most 12 characters (HLM cuts longer text
# IDs and then merges units that share their first 12 characters)
.mdm_check <- function(frames, vars, ids) {
  for (k in seq_along(frames)) for (v in vars[[k]]) {
    if (!is.numeric(frames[[k]][[v]])) stop("variable ", v, " is not numeric; MDM files hold numbers only")
    if (nchar(v) > 8) stop("HLM's variable names have at most 8 characters: ", v)
  }
  idv <- unlist(lapply(seq_along(frames), function(k) lapply(intersect(ids, names(frames[[k]])), function(i) frames[[k]][[i]])), recursive = FALSE)
  chr <- any(vapply(idv, function(x) is.character(x) || is.factor(x), NA))
  if (chr) {
    long <- unique(unlist(lapply(idv, function(x) as.character(x)[nchar(as.character(x)) > 12])))
    if (length(long)) stop("HLM's text IDs have at most 12 characters: ", paste(utils::head(long, 3), collapse = ", "))
  }
  chr
}
.mdm_src_code <- function(chr, data = NULL) { k <- abs(.or(data$mdm_source_code, -9L)); if (chr) k else -k }
.mdm_flags <- function(keep, anymiss, data) c(as.integer(keep || anymiss || isTRUE(data$n_deleted > 0) || isTRUE(data$n_deleted2 > 0) ||
                                                          isTRUE(data$n_deleted3 > 0) || isTRUE(data$mdm_had_missing)), if (keep) 0L else 1L)
# HLM's stored means: level-1 variables over their observed values; higher levels the
# sum of the observed values over all units (found Nov 28; the same when nothing is missing)
# HLM adds in double precision, one value after another (R's sum() and mean() use
# extended precision, which changes the last bit of some means)
.dsum <- function(x) { s <- 0; for (v in x) s <- s + v; s }
.mdm_mean_l1 <- function(x) { o <- x[!is.na(x)]; .dsum(o) / length(o) }
.mdm_mean_up <- function(x) .dsum(x[!is.na(x)]) / length(x)
# (HCM2, HCM3 and HLMHCM add up each unit's sum first: rows, or HLMHCM's level-2 units)
.mdm_mean_grouped <- function(x, g) { ok <- !is.na(x); .dsum(vapply(split(x[ok], factor(g[ok], levels = unique(g))), .dsum, 0)) / sum(ok) }
# a unit's stored means of its level-1 variables: the sum of the observed values over all
# its records (HLM 8.2, with missing values kept)
# (HLM4, HCM2, HCM3 and HLMHCM multiply the sum by 1/n instead of dividing, recip = TRUE)
.mdm_unit_means <- function(r, vars, recip = FALSE) vapply(vars, function(v) { s <- .dsum(r[[v]][!is.na(r[[v]])]); if (recip) s * (1 / nrow(r)) else s / nrow(r) }, 0)
.mdm_rows_raw <- function(r, vars) t(as.matrix(r[, vars, drop = FALSE]))

.mdm_bytes <- function(data, sources = NULL, neighbors = NULL, occasion = NULL) {
  if (inherits(data, "hlm_data_crossed")) {
    return(switch(.or(data$levels, "crossed"), crossed = .mdm_bytes_hcm2(data, sources), hcm3 = .mdm_bytes_hcm3(data, sources),
                  hlmhcm = .mdm_bytes_hlmhcm(data, sources)))
  }
  if (inherits(data, "hlm4_data")) return(.mdm_bytes_hlm4(data, sources))
  if (!inherits(data, "hlm_data")) stop("write_mdm() needs data from hlm_data() or hlm_data_crossed()")
  if (length(occasion)) return(.mdm_bytes_hmlm(data, sources, occasion))
  .mdm_bytes_hlm23(data, sources, neighbors)
}

.mdm_bytes_hlm23 <- function(data, sources = NULL, neighbors = NULL) {
  lv <- data$levels
  if (!lv %in% 2:3) stop("MDM files of HLM2 and HLM3 hold two- or three-level data")
  if (!is.null(neighbors) && lv != 2) stop("spatial dependence files are for two-level (HLM2) files")
  keep <- identical(data$missing, "keep")
  l1v <- data$l1vars; l2v <- data$l2vars; l3v <- if (lv == 3) data$l3vars else character(0)
  d1 <- data$l1; d2 <- data$l2; d3 <- if (lv == 3) data$l3
  id2 <- data$id2; id3 <- data$id3
  chr <- .mdm_check(list(d1, d2, d3), list(l1v, l2v, l3v), c(id2, id3))
  # level-2 units in the order of the level-2 file, keeping those with level-1 records
  u2 <- d2[[id2]][d2[[id2]] %in% d1[[id2]]]
  if (lv == 3) u3 <- d3[[id3]][d3[[id3]] %in% d2[[id3]][d2[[id2]] %in% u2]]
  w <- .mdm_writer(chr, data)
  n1 <- sum(d1[[id2]] %in% u2)
  w$add(charToRaw(if (lv == 2) "SSHLM233" else "SSHLM333")); w$add(as.raw(c(0x03, 0x41)))
  anymiss <- any(is.na(d1[l1v])) || any(is.na(d2[l2v])) || (lv == 3 && any(is.na(d3[l3v])))
  flags <- .mdm_flags(keep, anymiss, data)
  # the last header field is the largest number of level-1 records in a level-2 unit (HLM
  # sizes its work arrays from it, and crashes reading a file where it is too small); the
  # one before it is the kind of source file (-9 = delimited text, positive for text IDs)
  nmax <- max(table(factor(d1[[id2]][d1[[id2]] %in% u2], levels = u2)))
  sp <- !is.null(neighbors)
  if (sp) {
    # every column after the ID, as HLM stores them (HLM takes a COUNT column as more
    # neighbour IDs; spatial() leaves it out)
    nb <- as.data.frame(neighbors); nsp <- ncol(nb) - 1L
  }
  hdr <- if (lv == 2) c(length(l1v), length(l2v), n1, length(u2), flags, 0, 0, if (sp) c(1, nsp) else 0, .mdm_src_code(chr, data), nmax)
         else c(length(l1v), length(l2v), length(l3v), n1, length(u2), length(u3), flags, 0, .mdm_src_code(chr, data), nmax)
  w$i32(hdr)
  w$name(c("INTRCPT1", l1v, "INTRCPT2", l2v, if (lv == 3) c("INTRCPT3", l3v)))
  w$paths(sources, lv + sp)
  rows1 <- d1[d1[[id2]] %in% u2, , drop = FALSE]
  rows2 <- d2[match(u2, d2[[id2]]), , drop = FALSE]
  rows3 <- if (lv == 3) d3[match(u3, d3[[id3]]), , drop = FALSE]
  m1 <- lapply(l1v, function(v) rows1[[v]]); mu <- c(lapply(l2v, function(v) rows2[[v]]), lapply(l3v, function(v) rows3[[v]]))
  w$f64(c(vapply(m1, .mdm_mean_l1, 0), vapply(mu, .mdm_mean_up, 0)))
  if (lv == 2) {
    # SDs: sqrt((sum x^2 - n m^2)/(n - 1)) over the n observed values, with m the stored mean
    # (HLM 8.2's one-pass formula, summed in double precision)
    sdh <- function(x, m) { o <- x[!is.na(x)]; sqrt((.dsum(o * o) - length(o) * m * m) / (length(o) - 1)) }
    w$f64(c(vapply(m1, function(x) sdh(x, .mdm_mean_l1(x)), 0), vapply(mu, function(x) sdh(x, .mdm_mean_up(x)), 0)))
  }
  unit <- function(j) {
    r <- rows1[rows1[[id2]] == u2[j], l1v, drop = FALSE]
    w$i32(nrow(r)); w$f64(.mdm_unit_means(r, l1v)); w$f64(.mdm_rows_raw(r, l1v))
  }
  if (lv == 2) {
    w$id(u2); w$f64(.mdm_rows_raw(rows2, l2v))
    if (sp) {
      # each unit's neighbours as 0-based positions (-1e36 for none), then the smallest and
      # largest eigenvalue of the row-standardized matrix, neighbours taken as mutual
      k <- matrix(NA_real_, length(u2), nsp)
      for (i in seq_len(nrow(nb))) { j <- match(nb[[1]][i], u2); if (is.na(j)) next
        v <- unlist(nb[i, -1]); k[j, ] <- match(v, u2) - 1 }
      w$f64(t(k))
      # (HLM's own eigenvalues differ from R's in the last bits; for neighbours read from
      # an MDM file, its stored values are written back)
      if (!is.null(data$mdm_spatial_bounds) && identical(neighbors, data$mdm_neighbors)) w$f64(data$mdm_spatial_bounds)
      else { W <- .spatial_W(nb[, !tolower(names(nb)) %in% "count", drop = FALSE], u2); w$f64(range(Re(eigen(W, only.values = TRUE)$values))) }
    }
    for (j in seq_along(u2)) unit(j)
  } else {
    w$id(u3); w$f64(.mdm_rows_raw(rows3, l3v))
    for (k in seq_along(u3)) for (j in which(rows2[[id3]] == u3[k])) {
      unit(j); w$id(u3[k]); w$id(u2[j]); w$f64(unlist(rows2[j, l2v]))
    }
  }
  w$bytes()
}

# HMLM and HMLM2 (persons with T occasions; the indicators are level-1 variables)
.mdm_bytes_hmlm <- function(data, sources, occasion) {
  lv <- data$levels
  if (!lv %in% 2:3) stop("HMLM files hold two- or three-level data (HMLM, HMLM2)")
  l1v <- data$l1vars; l2v <- data$l2vars; l3v <- if (lv == 3) data$l3vars else character(0)
  occ <- l1v[match(toupper(occasion), toupper(l1v))]
  if (anyNA(occ)) stop("the occasion indicators must be level-1 variables: ", paste(occasion[is.na(occ)], collapse = ", "))
  occ <- l1v[l1v %in% occ]                                  # in the data's column order, as HMLM keeps them
  Tn <- length(occ)
  d1 <- data$l1; d2 <- data$l2; d3 <- if (lv == 3) data$l3; id2 <- data$id2; id3 <- data$id3
  chr <- .mdm_check(list(d1, d2, d3), list(l1v, l2v, l3v), c(id2, id3))
  keep <- identical(data$missing, "keep")
  u2 <- d2[[id2]][d2[[id2]] %in% d1[[id2]]]
  if (lv == 3) u3 <- d3[[id3]][d3[[id3]] %in% d2[[id3]][d2[[id2]] %in% u2]]
  rows1 <- d1[d1[[id2]] %in% u2, , drop = FALSE]; rows2 <- d2[match(u2, d2[[id2]]), , drop = FALSE]
  rows3 <- if (lv == 3) d3[match(u3, d3[[id3]]), , drop = FALSE]
  I <- as.matrix(rows1[, occ, drop = FALSE])
  if (any(rowSums(I == 1, na.rm = TRUE) != 1)) stop("each level-1 record must have exactly one occasion indicator equal to 1")
  t_of <- max.col(I == 1, ties.method = "first")
  w <- .mdm_writer(chr, data)
  w$add(charToRaw(if (lv == 2) "SSHMLM33" else "SSHML233")); w$add(as.raw(c(0x03, 0x41)))
  anymiss <- any(is.na(d1[l1v])) || any(is.na(d2[l2v])) || (lv == 3 && any(is.na(d3[l3v])))
  w$i32(c(length(l1v), length(l2v), if (lv == 3) length(l3v), nrow(rows1), length(u2), if (lv == 3) length(u3),
          .mdm_flags(keep, anymiss, data), .mdm_src_code(chr, data), Tn))
  # one int16 per column of the occasion rows (the intercept, then each level-1 variable):
  # 1 if it has the same value for every record at an occasion; then one row per occasion:
  # 1, and each variable's value at the occasion, or, for a variable that varies within an
  # occasion (the outcome), its mean over the persons observed at every occasion
  const <- vapply(l1v, function(v) all(tapply(rows1[[v]], t_of, function(z) length(unique(z[!is.na(z)])) <= 1)), NA)
  w$i16(c(1L, as.integer(const)))
  full <- names(which(table(factor(rows1[[id2]], levels = u2)) == Tn))
  inf <- as.character(rows1[[id2]]) %in% full
  for (t in seq_len(Tn)) {
    w$f64(c(1, vapply(l1v, function(v) {
      z <- if (const[[v]]) rows1[[v]][t_of == t] else rows1[[v]][inf & t_of == t]
      z <- z[!is.na(z)]; if (!length(z)) 0 else if (const[[v]]) z[1] else .mdm_mean_l1(z) }, 0)))
  }
  w$name(c("INTRCPT1", l1v, "INTRCPT2", l2v, if (lv == 3) c("INTRCPT3", l3v), occ))
  w$paths(sources, lv)
  w$f64(c(vapply(l1v, function(v) .mdm_mean_l1(rows1[[v]]), 0), vapply(l2v, function(v) .mdm_mean_up(rows2[[v]]), 0),
          # (HMLM2 adds x/n for its level-3 variables)
          vapply(l3v, function(v) { x <- rows3[[v]]; n <- length(x); .dsum(x[!is.na(x)] / n) }, 0)))
  if (lv == 2) { w$id(u2); w$f64(.mdm_rows_raw(rows2, l2v)) } else { w$id(u3); w$f64(.mdm_rows_raw(rows3, l3v)) }
  for (j in seq_along(u2)) {
    sel <- rows1[[id2]] == u2[j]; r <- rows1[sel, , drop = FALSE]
    w$i32(nrow(r)); w$f64(.mdm_unit_means(r, l1v))
    w$f64(t(outer(t_of[sel], seq_len(Tn), `==`) * 1)); w$f64(.mdm_rows_raw(r, l1v))
    if (lv == 3) { w$id(rows2[[id3]][j]); w$id(u2[j]); w$f64(unlist(rows2[j, l2v])) }
  }
  w$bytes()
}

# HLM4
.mdm_bytes_hlm4 <- function(data, sources) {
  ids <- c(data$id4, data$id3, data$id2)
  d1 <- data$l1; d2 <- data$l2; d3 <- data$l3; d4 <- data$l4
  vs <- list(data$l1vars, data$l2vars, data$l3vars, data$l4vars)
  chr <- .mdm_check(list(d1, d2, d3, d4), vs, ids)
  id2 <- data$id2; id3 <- data$id3; id4 <- data$id4
  # units nested: level 4, then level 3 within it, then level 2, each in its file's order
  if (!id4 %in% names(d3)) d3[[id4]] <- d1[[id4]][match(d3[[id3]], d1[[id3]])]
  if (!id3 %in% names(d2)) d2[[id3]] <- d1[[id3]][match(d2[[id2]], d1[[id2]])]
  d2[[id4]] <- d3[[id4]][match(d2[[id3]], d3[[id3]])]
  d3 <- d3[order(match(d3[[id4]], d4[[id4]])), , drop = FALSE]
  d2 <- d2[order(match(d2[[id3]], d3[[id3]])), , drop = FALSE]
  d1 <- d1[order(match(d1[[id2]], d2[[id2]])), , drop = FALSE]
  w <- .mdm_writer(chr, data)
  w$add(charToRaw("SSHLM4")); w$add(writeBin(8.2, raw(), size = 8, endian = "little"))
  nmax <- max(table(d1[[id2]]))
  w$i32(c(lengths(vs), nrow(d1), nrow(d2), nrow(d3), nrow(d4), .mdm_flags(FALSE, FALSE, data), .or(data$mdm_mdmtype, 0L), .mdm_src_code(chr, data), nmax))
  w$name(c("INTRCPT1", vs[[1]], "INTRCPT2", vs[[2]], "INTRCPT3", vs[[3]], "INTRCPT4", vs[[4]]))
  w$paths(sources, 4)
  w$f64(c(vapply(vs[[1]], function(v) .mdm_mean_l1(d1[[v]]), 0), vapply(vs[[2]], function(v) .mdm_mean_up(d2[[v]]), 0),
          vapply(vs[[3]], function(v) .mdm_mean_up(d3[[v]]), 0), vapply(vs[[4]], function(v) .mdm_mean_up(d4[[v]]), 0)))
  w$id(d3[[id4]]); w$id(d3[[id3]]); w$f64(.mdm_rows_raw(d3, vs[[3]])); w$id(d4[[id4]]); w$f64(.mdm_rows_raw(d4, vs[[4]]))
  w$i32(as.vector(table(factor(d3[[id4]], levels = unique(d4[[id4]]))))); w$i32(as.vector(table(factor(d2[[id3]], levels = unique(d3[[id3]])))))
  for (j in seq_len(nrow(d2))) {
    r <- d1[d1[[id2]] == d2[[id2]][j], , drop = FALSE]
    w$i32(nrow(r)); w$f64(.mdm_unit_means(r, vs[[1]], TRUE)); w$f64(.mdm_rows_raw(r, vs[[1]]))
    w$id(d2[[id2]][j]); w$id(d2[[id3]][j]); w$f64(unlist(d2[j, vs[[2]]]))
  }
  w$bytes()
}

# the unit tables of cross-classified data, from the merged level-1 data
# (the unit files' own order when the data keep them, as HLM does; otherwise by ID)
.mdm_units <- function(d, id, vars, given = NULL) {
  u <- d[!duplicated(d[[id]]), c(id, vars), drop = FALSE]
  if (!is.null(given) && id %in% names(given)) return(u[match(intersect(given[[id]], u[[id]]), u[[id]]), , drop = FALSE])
  u[order(u[[id]]), , drop = FALSE]
}

# HCM2
.mdm_bytes_hcm2 <- function(data, sources) {
  d <- data$l1; ri <- data$row_id; ci <- data$col_id; l1v <- data$l1vars
  rows <- .mdm_units(d, ri, data$rowvars, data$units$rows); cols <- .mdm_units(d, ci, data$colvars, data$units$cols)
  chr <- .mdm_check(list(d, rows, cols), list(l1v, data$rowvars, data$colvars), c(ri, ci))
  d <- d[order(match(d[[ri]], rows[[ri]]), match(d[[ci]], cols[[ci]])), , drop = FALSE]
  anymiss <- any(is.na(d[l1v]))
  w <- .mdm_writer(chr, data)
  w$add(charToRaw("SSHCM233")); w$add(as.raw(c(0x03, 0x41)))
  w$i32(c(length(l1v), length(data$rowvars), length(data$colvars), nrow(d), nrow(rows), nrow(cols),
          .mdm_flags(anymiss, anymiss, data), .mdm_src_code(chr, data), max(table(d[[ri]]))))
  w$name(c("INTRCPT1", l1v, "ICPTROW", data$rowvars, "ICPTCOL", data$colvars))
  w$paths(sources, 3)
  w$f64(c(vapply(l1v, function(v) .mdm_mean_grouped(d[[v]], d[[ri]]), 0), vapply(data$rowvars, function(v) .mdm_mean_up(rows[[v]]), 0),
          vapply(data$colvars, function(v) .mdm_mean_up(cols[[v]]), 0)))
  w$id(rows[[ri]]); w$f64(.mdm_rows_raw(rows, data$rowvars)); w$id(cols[[ci]]); w$f64(.mdm_rows_raw(cols, data$colvars))
  for (j in seq_len(nrow(rows))) {
    r <- d[d[[ri]] == rows[[ri]][j], , drop = FALSE]
    w$i32(nrow(r)); w$i32(match(r[[ci]], cols[[ci]]) - 1L); w$f64(.mdm_unit_means(r, l1v, TRUE)); w$f64(.mdm_rows_raw(r, l1v))
  }
  w$bytes()
}

# HCM3 (records kept in their order within each row, as HCM3's cumulative option needs)
.mdm_bytes_hcm3 <- function(data, sources) {
  d <- data$l1; ri <- data$row_id; ci <- data$col_id; ki <- data$clus_id; l1v <- data$l1vars
  rows <- .mdm_units(d, ri, data$rowvars, data$units$rows); cols <- .mdm_units(d, ci, c(ki, data$colvars), data$units$cols)
  clus <- .mdm_units(d, ki, data$clusvars, data$units$clusters)
  chr <- .mdm_check(list(d, rows, cols, clus), list(l1v, data$rowvars, data$colvars, data$clusvars), c(ri, ci, ki))
  d <- d[order(match(d[[ri]], rows[[ri]])), , drop = FALSE]
  anymiss <- any(is.na(d[l1v]))
  w <- .mdm_writer(chr, data)
  w$add(charToRaw("SSHCM3")); w$add(writeBin(8.2, raw(), size = 8, endian = "little"))
  w$i32(c(length(l1v), length(data$rowvars), length(data$colvars), length(data$clusvars), nrow(d), nrow(rows), nrow(cols), nrow(clus),
          .mdm_flags(anymiss, anymiss, data), .mdm_src_code(chr, data), max(table(d[[ri]])),
          # 1 when every row unit stays in one cluster: HCM3 reads the data design ("(row by column) within
          # clusters") and so its Z-structure from this flag
          as.integer(all(tapply(d[[ki]], d[[ri]], function(x) length(unique(x)) == 1L)))))
  w$name(c("INTRCPT1", l1v, "ICPTROW", data$rowvars, "ICPTCOL", data$colvars, "ICPTCLUS", data$clusvars))
  w$paths(sources, 4)
  w$f64(c(vapply(l1v, function(v) .mdm_mean_grouped(d[[v]], d[[ri]]), 0), vapply(data$rowvars, function(v) .mdm_mean_up(rows[[v]]), 0),
          vapply(data$colvars, function(v) .mdm_mean_up(cols[[v]]), 0), vapply(data$clusvars, function(v) .mdm_mean_up(clus[[v]]), 0)))
  w$id(cols[[ci]]); w$id(cols[[ki]]); w$f64(.mdm_rows_raw(cols, data$colvars)); w$id(clus[[ki]]); w$f64(.mdm_rows_raw(clus, data$clusvars))
  for (j in seq_len(nrow(rows))) {
    r <- d[d[[ri]] == rows[[ri]][j], , drop = FALSE]
    w$i32(nrow(r)); w$i32(match(r[[ci]], cols[[ci]]) - 1L); w$i32(match(r[[ki]], clus[[ki]]) - 1L)
    w$f64(.mdm_unit_means(r, l1v, TRUE)); w$f64(.mdm_rows_raw(r, l1v)); w$id(rows[[ri]][j]); w$f64(unlist(rows[j, data$rowvars]))
  }
  w$bytes()
}

# HLMHCM
.mdm_bytes_hlmhcm <- function(data, sources) {
  d <- data$l1; ri <- data$row_id; ci <- data$col_id; i2 <- data$id2; l1v <- data$l1vars
  rows <- .mdm_units(d, ri, data$rowvars, data$units$rows); cols <- .mdm_units(d, ci, data$colvars, data$units$cols)
  l2 <- .mdm_units(d, i2, c(ri, ci, data$l2vars), data$units$level2)
  chr <- .mdm_check(list(d, l2, rows, cols), list(l1v, data$l2vars, data$rowvars, data$colvars), c(i2, ri, ci))
  d <- d[order(match(d[[i2]], l2[[i2]])), , drop = FALSE]
  anymiss <- any(is.na(d[l1v]))
  w <- .mdm_writer(chr, data)
  w$add(charToRaw("SSHC3Y")); w$add(writeBin(8.2, raw(), size = 8, endian = "little"))
  w$i32(c(length(l1v), length(data$l2vars), length(data$rowvars), length(data$colvars), nrow(d), nrow(l2), nrow(rows), nrow(cols),
          .mdm_flags(anymiss, anymiss, data), .mdm_src_code(chr, data), max(table(d[[i2]]))))
  w$name(c("INTRCPT1", l1v, "INTRCPT2", data$l2vars, "ICPTROW", data$rowvars, "ICPTCOL", data$colvars))
  w$paths(sources, 4)
  w$f64(c(vapply(l1v, function(v) .mdm_mean_grouped(d[[v]], d[[i2]]), 0), vapply(data$l2vars, function(v) .mdm_mean_up(l2[[v]]), 0),
          vapply(data$rowvars, function(v) .mdm_mean_up(rows[[v]]), 0), vapply(data$colvars, function(v) .mdm_mean_up(cols[[v]]), 0)))
  w$id(rows[[ri]]); w$f64(.mdm_rows_raw(rows, data$rowvars)); w$id(cols[[ci]]); w$f64(.mdm_rows_raw(cols, data$colvars))
  for (j in seq_len(nrow(l2))) {
    r <- d[d[[i2]] == l2[[i2]][j], , drop = FALSE]
    w$i32(c(nrow(r), match(l2[[ri]][j], rows[[ri]]) - 1L, match(l2[[ci]][j], cols[[ci]]) - 1L))
    w$f64(.mdm_unit_means(r, l1v, TRUE)); w$f64(.mdm_rows_raw(r, l1v)); w$id(l2[[i2]][j]); w$f64(unlist(l2[j, data$l2vars]))
  }
  w$bytes()
}

#' Read an HLM MDM template (.mdmt)
#'
#' Reads the text template HLM's MDM dialog saves ("Save mdmt file") and that HLM's
#' programs build MDM files from (`hlm2 -r`, `hcm2 -r`, ...): the source files, the
#' ID and other variables of each file and the missing-data choices. Templates of all
#' of HLM 8's programs are read: HLM2 (with a spatial dependence file), HLM3, HLM4,
#' HMLM, HMLM2, HCM2, HCM3 and HLMHCM.
#' @param x a `.mdmt` file, or its lines.
#' @return a list: `program` ("hlm2", ..., "hlmhcm"), `levels` (the number of nested
#'   levels: 2 to 4; for the cross-classified programs 2 or 3), `type` (`rawdattype`),
#'   `files` (one per source file, named by role: "l1" to "l4", "row", "col", "clus",
#'   "spatcorr"; as written in the template), `delim` (whether each is a delimited text
#'   file), `vars` (the variables kept from each file), `ids` (the ID variables named
#'   in each block), `occasion` (HMLM's indicator variables), `missing` ("delete now"
#'   or "keep") and `mdmname`.
#' @seealso [hlm_data_mdmt()], [write_mdmt()]
#' @export
read_mdmt <- function(x) {
  lines <- if (length(x) == 1 && !grepl("\n", x) && file.exists(x)) readLines(x, warn = FALSE) else unlist(strsplit(x, "\r?\n"))
  lines <- trimws(lines); lines <- lines[nzchar(lines)]
  hd <- if (length(lines)) regmatches(lines[1], regexec("^#(HLM[234]|HMLM2?|HCM[23]|HLMHCM) MDM CREATION TEMPLATE", lines[1], ignore.case = TRUE))[[1]] else character(0)
  if (length(hd) < 2) stop("not an HLM MDM template")
  prog <- tolower(hd[2])
  roles <- .mdmt_roles(prog)
  kv <- function(k) { v <- grep(paste0("^", k, ":"), lines, ignore.case = TRUE, value = TRUE); if (length(v)) trimws(sub("^[^:]*:", "", v[1])) else NULL }
  block <- function(nm) {
    b <- grep(paste0("^\\*begin ", nm, "\\b"), lines, ignore.case = TRUE); e <- grep(paste0("^\\*end ", nm, "\\b"), lines, ignore.case = TRUE)
    if (!length(b) || !length(e)) return(NULL)
    lines[seq.int(b[1] + 1, length.out = max(0, e[1] - b[1] - 1))]
  }
  if (prog == "hlm2" && !is.null(kv("spatcorrfname"))) roles <- c(roles, spatcorr = "spatcorr")
  files <- character(0); delim <- logical(0); vars <- list(); ids <- list()
  for (r in names(roles)) {
    f <- .or(kv(paste0(roles[[r]], "fname")), "")
    if (!nzchar(f)) stop("the template has no ", roles[[r]], "fname line")
    delim[r] <- grepl("/delim\\s*$", f, ignore.case = TRUE)
    files[r] <- trimws(sub("/delim\\s*$", "", f, ignore.case = TRUE))
    blk <- block(paste0(roles[[r]], "vars"))
    if (is.null(blk)) stop("the template has no ", roles[[r]], "vars block")
    isid <- grepl("^(level[234]id|rowid|colid|clusid):", blk, ignore.case = TRUE)
    ids[[r]] <- stats::setNames(trimws(sub("^[^:]*:", "", blk[isid])), tolower(sub(":.*", "", blk[isid])))
    vars[[r]] <- blk[!isid]
  }
  occ <- block("indicvars")
  miss <- tolower(.or(kv("l1missing"), "n")) %in% c("y", "yes")
  del <- tolower(.or(kv("timeofdeletion"), "now"))
  lv <- switch(prog, hlm2 = 2L, hlm3 = 3L, hlm4 = 4L, hmlm = 2L, hmlm2 = 3L, hcm2 = 2L, hcm3 = 3L, hlmhcm = 3L)
  list(program = prog, levels = lv, type = .or(kv("rawdattype"), "other"), files = files, delim = delim, vars = vars, ids = ids,
       occasion = occ, missing = if (miss && del == "analysis") "keep" else "delete now", had_missing = miss, mdmname = kv("mdmname"),
       mdmtype = suppressWarnings(as.integer(.or(kv("mdmtype"), "0"))))
}

# the source files of each program's template: role = prefix of "<prefix>fname" and "<prefix>vars"
.mdmt_roles <- function(prog) switch(prog,
  hlm2 = c(l1 = "l1", l2 = "l2"), hlm3 = c(l1 = "l1", l2 = "l2", l3 = "l3"), hlm4 = c(l1 = "l1", l2 = "l2", l3 = "l3", l4 = "l4"),
  hmlm = c(l1 = "l1", l2 = "l2"), hmlm2 = c(l1 = "l1", l2 = "l2", l3 = "l3"),
  hcm2 = c(l1 = "l1", row = "row", col = "col"), hcm3 = c(l1 = "l1", row = "row", col = "col", clus = "clus"),
  hlmhcm = c(l1 = "l1", l2 = "l2", row = "row", col = "col"), stop("unknown HLM program ", prog))

#' Make data from an HLM MDM template
#'
#' Reads the source files an MDM template names and keeps its variables and missing-data
#' choices, as HLM's programs do when they build an MDM file from the template
#' (`hlm2 -r`, `hcm2 -r`, ...).
#' @param template a `.mdmt` file (or its lines), or the result of [read_mdmt()].
#' @param files paths of the source files, if they aren't where the template says
#'   (matched to the template's files by name).
#' @param dir a folder to look for the source files in.
#' @param by_level if `TRUE`, `files` are taken in the template's order (level 1,
#'   level 2, ... or level 1, rows, columns, ...) whatever their names.
#' @return data from [hlm_data()] or [hlm_data_crossed()], with the template in `$mdmt`
#'   (and, as for [hlm_data_mdm()], `$mdm_occasion` for HMLM templates and
#'   `$mdm_neighbors` for HLM2 templates with a spatial file).
#' @details HLM 8.2 stores the variables in the order of the source file's columns but
#'   names them in the order of the template's lists, so a template that lists them in
#'   another order makes HLM mislabel them (found Nov 28). HLM also pairs the level-1
#'   records with the level-2 (or row) units by their order in the files, not by ID, so the
#'   files must be sorted alike. Both are warned about here; these data are matched by ID.
#' @seealso [read_mdmt()], [write_mdmt()]
#' @export
hlm_data_mdmt <- function(template, files = NULL, dir = NULL, by_level = FALSE) {
  tp <- if (is.list(template) && !is.null(template$vars)) template else read_mdmt(template)
  base <- function(p) basename(gsub("\\\\", "/", p))
  find <- function(p) {
    b <- tolower(base(p))
    hit <- files[tolower(base(files)) == b]
    if (length(hit)) return(hit[1])
    if (!is.null(dir)) { cand <- list.files(dir, full.names = TRUE); hit <- cand[tolower(basename(cand)) == b]; if (length(hit)) return(hit[1]) }
    if (file.exists(p)) return(p)
    stop("the template's file ", base(p), " wasn't found; open it too")
  }
  roles <- names(tp$files)
  if (by_level && length(files) < length(roles)) stop("give the template's ", length(roles), " source files, in its order")
  dd <- lapply(seq_along(roles), function(k) .read_any_mdmt(if (by_level) files[k] else find(tp$files[k]), tp$delim[k]))
  names(dd) <- roles
  pick <- function(r) {
    d <- dd[[r]]; want <- c(unname(tp$ids[[r]]), tp$vars[[r]])
    nm <- names(d); m <- match(tolower(want), tolower(nm))
    if (anyNA(m)) stop(.mdmt_label(r), " file: ", paste(want[is.na(m)], collapse = ", "), " not found")
    v <- m[-seq_along(tp$ids[[r]])]
    if (length(v) > 1 && is.unsorted(v)) warning("the template lists the ", .mdmt_label(r), " variables in another order than the file (",
      paste(nm[sort(v)], collapse = ", "), "); HLM 8.2 would store them in the file's order under the template's names, mislabeling them", call. = FALSE)
    out <- d[, m, drop = FALSE]; names(out) <- tolower(want); out
  }
  P <- lapply(stats::setNames(roles, roles), pick)
  idn <- function(r, k) tolower(unname(tp$ids[[r]][k]))
  l1id <- function(k) { v <- idn("l1", k); if (!length(v) || is.na(v)) stop("the template doesn't name the ", k); v }
  # HLM pairs the n-th run of level-1 records with the n-th unit of the next file by
  # position, whatever their IDs (checked Nov 28 with HLM2)
  grp <- switch(tp$program, hcm2 = , hcm3 = l1id("rowid"), l1id("level2id"))
  up <- switch(tp$program, hcm2 = , hcm3 = "row", "l2")
  g <- P$l1[[grp]]; runs <- g[c(TRUE, g[-1] != g[-length(g)])]
  u <- P[[up]][[grp]]; u <- u[u %in% g]
  if (anyDuplicated(runs) || !identical(as.character(runs), as.character(u)))
    warning("the level-1 file isn't sorted like the ", .mdmt_label(up), " file (each unit's records together, in the same order); ",
            "HLM 8.2 would pair the records with the wrong units, warning only of \"a sorting issue\". These data match them by ID.", call. = FALSE)
  d <- switch(tp$program,
    hcm2 = hlm_data_crossed(P$l1, P$row, P$col, row_id = l1id("rowid"), col_id = l1id("colid")),
    hcm3 = hlm_data_crossed(P$l1, P$row, P$col, row_id = l1id("rowid"), col_id = l1id("colid"), clusters = P$clus, cluster_id = l1id("clusid")),
    hlmhcm = hlm_data_crossed(P$l1, P$row, P$col, row_id = idn("l2", "rowid"), col_id = idn("l2", "colid"), level2 = P$l2, id2 = l1id("level2id")),
    hlm4 = hlm_data(P$l1, P$l2, P$l3, id2 = l1id("level2id"), id3 = l1id("level3id"), level4 = P$l4, id4 = l1id("level4id")),
    hlm_data(P$l1, P$l2, P$l3, id2 = l1id("level2id"), id3 = if (tp$levels == 3) l1id("level3id"), missing = tp$missing))
  if (length(tp$occasion)) d$mdm_occasion <- tolower(tp$occasion)
  # what HLM would record in the MDM file's header: the kind of source file, the
  # template's mdmtype and its missing-data answer
  d$mdm_source_code <- -unname(c(ascii = 2L, sas = 5L, spss = 6L, stata = 8L, other = 9L)[tolower(tp$type)]) ; if (is.na(d$mdm_source_code)) d$mdm_source_code <- -9L
  d$mdm_mdmtype <- .or(tp$mdmtype, 0L)
  d$mdm_had_missing <- tp$had_missing; d$mdm_type <- tp$program
  if (!is.null(P$spatcorr)) { nb <- P$spatcorr; nb[nb == 0] <- NA; d$mdm_neighbors <- nb }
  d$mdmt <- tp
  d
}
.mdmt_label <- function(r) switch(r, l1 = "level-1", l2 = "level-2", l3 = "level-3", l4 = "level-4", row = "row", col = "column",
                                  clus = "cluster", spatcorr = "spatial", r)

.read_any_mdmt <- function(path, delim) {
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("sav", "dta", "csv")) return(.read_any(path))
  if (ext == "xpt") { if (!requireNamespace("haven", quietly = TRUE)) stop("reading .xpt files needs the haven package"); return(as.data.frame(haven::zap_labels(haven::read_xpt(path)))) }
  if (!delim) stop(basename(path), " is a fixed-format text file; HLMSteps reads delimited text files (with a header line), .sav and .dta")
  .read_delim(path)
}

#' Write an HLM MDM template (.mdmt)
#'
#' Writes the template HLM's MDM dialog would save for these data, naming the
#' source files given. With `hlm2 -r` (`hlm3 -r`, `hcm2 -r`, ...) or HLM's "Make new
#' MDM file from template", HLM then rebuilds the MDM file from the source files. The
#' program follows from the data, as for [write_mdm()].
#' @param data data from [hlm_data()], [hlm_data_crossed()] or [hlm_data_mdm()].
#' @param path the `.mdmt` file to write.
#' @param files the source files' paths as HLM should find them, one per file in the
#'   template's order: level 1, level 2, ... (HLM4: four); HCM2 level 1, rows, columns;
#'   HCM3 then clusters; HLMHCM level 1, level 2, rows, columns; and a spatial file last.
#' @param mdmname the MDM file HLM should make.
#' @param type HLM's `rawdattype`: "other" (delimited text), "spss" or "stata".
#' @param neighbors,occasion as for [write_mdm()]: a spatial file's columns (its ID and
#'   neighbour columns are named as in `neighbors`) and HMLM's occasion indicators.
#' @return `path`, invisibly.
#' @export
write_mdmt <- function(data, path, files, mdmname, type = c("other", "spss", "stata"),
                       neighbors = data$mdm_neighbors, occasion = data$mdm_occasion) {
  type <- match.arg(type)
  prog <- .mdm_program(data, neighbors, occasion)
  roles <- .mdmt_roles(prog)
  sp <- prog == "hlm2" && length(neighbors)
  if (sp) roles <- c(roles, spatcorr = "spatcorr")
  files <- rep_len(files, length(roles))
  fl <- function(k) paste0(roles[[k]], "fname:", files[k], if (type == "other") " /delim" else "")
  idl <- function(kind, v) if (length(v) && !is.null(v)) paste0(kind, ":", v)
  cr <- inherits(data, "hlm_data_crossed")
  blocks <- switch(prog,
    hcm2 = list(l1 = c(idl("rowid", data$row_id), idl("colid", data$col_id), data$l1vars),
                row = c(idl("rowid", data$row_id), data$rowvars), col = c(idl("colid", data$col_id), data$colvars)),
    hcm3 = list(l1 = c(idl("rowid", data$row_id), idl("colid", data$col_id), idl("clusid", data$clus_id), data$l1vars),
                row = c(idl("rowid", data$row_id), data$rowvars), col = c(idl("colid", data$col_id), idl("clusid", data$clus_id), data$colvars),
                clus = c(idl("clusid", data$clus_id), data$clusvars)),
    hlmhcm = list(l1 = c(idl("level2id", data$id2), data$l1vars),
                  l2 = c(idl("level2id", data$id2), idl("rowid", data$row_id), idl("colid", data$col_id), data$l2vars),
                  row = c(idl("rowid", data$row_id), data$rowvars), col = c(idl("colid", data$col_id), data$colvars)),
    hlm4 = list(l1 = c(idl("level4id", data$id4), idl("level3id", data$id3), idl("level2id", data$id2), data$l1vars),
                l2 = c(idl("level4id", data$id4), idl("level3id", data$id3), idl("level2id", data$id2), data$l2vars),
                l3 = c(idl("level4id", data$id4), idl("level3id", data$id3), data$l3vars), l4 = c(idl("level4id", data$id4), data$l4vars)),
    {
      lv <- data$levels; three <- lv == 3
      b <- list(l1 = c(if (three) idl("level3id", data$id3), idl("level2id", data$id2), data$l1vars),
                l2 = c(if (three) idl("level3id", data$id3), idl("level2id", data$id2), data$l2vars))
      if (three) b$l3 <- c(idl("level3id", data$id3), data$l3vars)
      b
    })
  if (sp) { nb <- as.data.frame(neighbors); blocks$spatcorr <- c(idl("level2id", data$id2), names(nb)[-1]) }
  keep <- identical(data$missing, "keep")
  out <- c(paste0("#", toupper(prog), " MDM CREATION TEMPLATE"), paste0("mdmtype:", .or(data$mdm_mdmtype, 0L)), paste0("rawdattype:", type),
           vapply(seq_along(roles), fl, ""),
           paste0("l1missing:", if (keep || isTRUE(data$n_deleted > 0) || (cr && anyNA(data$l1[data$l1vars]))) "y" else "n"),
           paste0("timeofdeletion:", if (keep || (cr && anyNA(data$l1[data$l1vars]))) "analysis" else "now"),
           paste0("mdmname:", mdmname))
  for (r in names(roles)) out <- c(out, paste0("*begin ", roles[[r]], "vars"), blocks[[r]], paste0("*end ", roles[[r]], "vars"))
  if (prog %in% c("hmlm", "hmlm2")) out <- c(out, "*begin indicvars", data$l1vars[toupper(data$l1vars) %in% toupper(occasion)], "*end indicvars")
  writeLines(out, path)
  invisible(path)
}

# which of HLM's programs a data set's MDM file belongs to
.mdm_program <- function(data, neighbors = NULL, occasion = NULL) {
  if (inherits(data, "hlm_data_crossed")) return(switch(.or(data$levels, "crossed"), crossed = "hcm2", hcm3 = "hcm3", hlmhcm = "hlmhcm"))
  if (inherits(data, "hlm4_data")) return("hlm4")
  if (length(occasion)) return(if (data$levels == 3) "hmlm2" else "hmlm")
  if (data$levels == 3) "hlm3" else "hlm2"
}
