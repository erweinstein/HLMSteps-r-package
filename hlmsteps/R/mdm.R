# Reading HLM's MDM files (the binary data files HLM's modules make in their first
# step). HLM2 and HLM3 are described here; the other modules' layouts (worked out
# the same way, Nov 27, 2026) are described above each reader below and in the
# internals doc. Format worked out Nov 27, 2026, from files made by HLM 8.2 (see the HLM
# internals doc, section "MDM and MDMT files"):
#   "SSHLM233" (two levels) or "SSHLM333" (three levels), two bytes (03 41), then
#   eleven int32: the number of variables at each level, the number of units at
#   each level, the missing-data flag, the time of deletion (1 = when making the
#   MDM file, 0 = when running analyses) and settings not needed here;
#   the variable names (INTRCPT1, level-1 names, INTRCPT2, ...; 12 characters,
#   right-justified to 8, plus a null byte); int32 260 and one 260-byte path per
#   source file; the means of all variables (two levels: then their SDs);
#   then doubles: two levels: the level-2 IDs, the level-2 variables (row by
#   row), and for each level-2 unit an int32 count n, its means of the level-1
#   variables and its n level-1 records; three levels: the level-3 IDs and
#   variables, then for each level-2 unit the count, means and records followed
#   by its level-3 ID, its level-2 ID and its level-2 variables.
#   Missing values (deletion when running analyses) are stored as -1e36.

#' Read an HLM MDM file
#'
#' Reads the binary MDM files that HLM 8's modules make from the data files (the
#' "Make new MDM file" step): HLM2 (with or without a spatial dependence file), HLM3,
#' HLM4, HMLM, HMLM2, HCM2, HCM3 and HLMHCM. Level-1 IDs and the names of the ID
#' variables aren't stored in MDM files, so the IDs are called `L2ID`, `L3ID`, `L4ID`,
#' `ROWID`, `COLID` and `CLUSID`.
#' @param path an `.mdm` file made by one of HLM's modules.
#' @return a list with `type` (the module: "hlm2", "hlm3", "hlm4", "hmlm", "hmlm2",
#'   "hcm2", "hcm3" or "hlmhcm"), the data frames (`level1`, `level2`, `level3`,
#'   `level4`; for the cross-classified modules `rows`, `cols`, `clusters`), the ID
#'   names (`id2`, `id3`, `id4`, `row_id`, `col_id`, `cluster_id`), `missing`
#'   ("delete now" or "keep", from the file's setting), `paths` (the source files the
#'   MDM file was made from), for HMLM files `occasion` (the names of the occasion
#'   indicators) and for HLM2 files with a spatial file `neighbors` (each level-2
#'   unit's neighbours, as for [spatial()]).
#' @seealso [hlm_data_mdm()]
#' @export
read_mdm <- function(path) {
  n <- file.size(path)
  raw <- readBin(path, "raw", n)
  # the first six bytes name the module; for most modules the next four are the version of HLM that
  # wrote the file, as a 4-byte float (8.2 in HLM 8.2's files, which reads as "33\003A"; SSI's
  # example files were written by versions 5.4 to 8.2)
  if (n < 10) stop("not an HLM MDM file (", path, ")")
  magic <- rawToChar(raw[1:6][raw[1:6] != as.raw(0)])
  kind <- switch(magic, SSHLM2 = "hlm2", SSHLM3 = "hlm3", SSHMLM = "hmlm", SSHML2 = "hmlm2", SSHCM2 = "hcm2",
                 SSHLM4 = "hlm4", SSHCM3 = "hcm3", SSHC3Y = "hlmhcm", NA_character_)
  if (is.na(kind)) stop("not an HLM MDM file (", path, ")")
  version <- readBin(raw[7:10], "double", 1, size = 4, endian = "little")
  if (!(is.finite(version) && version > 1 && version < 20))   # HCM3 (and others) store it as an 8-byte double
    version <- readBin(raw[7:14], "double", 1, size = 8, endian = "little")
  # HLM 5.x's HLM2 files (SSI's older examples) lack two of the header's fields, the second of
  # them the spatial flag; the rest is laid out as in HLM 8 (Dec 4, 2026)
  old <- is.finite(version) && version > 1 && version < 6
  if (old && kind != "hlm2")
    stop("this MDM file was made by HLM ", round(version, 1), ", whose layout isn't read yet; rebuild it in HLM 8 from its .mdmt template or open the source files (", path, ")")
  r <- .mdm_cursor(raw)
  out <- switch(kind, hlm2 = , hlm3 = .mdm_hlm23(r, kind, old), hmlm = , hmlm2 = .mdm_hmlm(r, kind), hlm4 = .mdm_hlm4(r),
                hcm2 = .mdm_hcm2(r), hcm3 = .mdm_hcm3(r), hlmhcm = .mdm_hlmhcm(r))
  if (r$p != n) warning("read ", r$p, " of ", n, " bytes: the file may use a layout not seen yet")
  out$type <- kind
  if (is.finite(version) && version > 1 && version < 20) out$version <- round(version, 2)
  out
}

# a cursor over the file's bytes: r$int(k), r$dbl(k), r$skip(k), r$names(k), r$paths(k)
.mdm_cursor <- function(raw) {
  e <- new.env(); e$p <- 0; e$raw <- raw
  e$int <- function(k = 1) { if (k == 0) return(integer(0)); v <- readBin(raw[e$p + seq_len(4 * k)], "integer", k, size = 4, endian = "little"); e$p <- e$p + 4 * k; v }
  e$dbl <- function(k) { if (k == 0) return(numeric(0)); v <- readBin(raw[e$p + seq_len(8 * k)], "double", k, size = 8, endian = "little"); e$p <- e$p + 8 * k; v[v <= -1e35] <- NA; v }
  e$skip <- function(k) e$p <- e$p + k
  e$chr <- FALSE
  # IDs: doubles, or (text IDs) 13 bytes each, right-justified in 12 characters and a null
  e$id <- function(k) {
    if (k == 0) return(if (e$chr) character(0) else numeric(0))
    if (!e$chr) return(e$dbl(k))
    v <- vapply(seq_len(k), function(j) trimws(rawToChar(raw[e$p + (j - 1) * 13 + 1:12][raw[e$p + (j - 1) * 13 + 1:12] != as.raw(0)])), "")
    e$p <- e$p + 13 * k; v }
  e$names <- function(k) { v <- vapply(seq_len(k), function(j) trimws(rawToChar(raw[e$p + (j - 1) * 13 + 1:12])), ""); e$p <- e$p + 13 * k; v }
  e$paths <- function(k) {
    flen <- e$int()
    v <- vapply(seq_len(k), function(j) { b <- raw[e$p + (j - 1) * flen + seq_len(flen)]
      rawToChar(b[seq_len(max(0, match(as.raw(0), b, nomatch = flen + 1) - 1))]) }, "")
    e$p <- e$p + k * flen; v }
  e
}

# where the variable names start (each file's first name is INTRCPT1)
.mdm_names_at <- function(r) {
  at <- grepRaw("INTRCPT1", r$raw, fixed = TRUE)
  if (!length(at)) stop("no variable names found in the MDM file")
  at - 1
}

# the variable names, level by level, without each level's intercept
.mdm_split <- function(nm, nv) {
  out <- vector("list", length(nv)); k <- 0
  for (i in seq_along(nv)) { out[[i]] <- nm[k + 1 + seq_len(nv[i])]; k <- k + 1 + nv[i] }
  out
}
.mdm_rows <- function(x, k, names) { m <- matrix(x, ncol = k, byrow = TRUE); d <- as.data.frame(m); names(d) <- names; d }
.mdm_frame <- function(ids, idname, x, names) {
  d <- data.frame(ids); names(d) <- idname
  if (length(names)) d <- cbind(d, .mdm_rows(x, length(names), names))
  d
}
.mdm_missing <- function(flags) list(missing = if (flags[2] == 0) "keep" else "delete now", had_missing = flags[1] == 1)

# The field before the header's last ("−9" in files made from text files) is the kind of
# source file: 2 fixed-format ASCII, 5 SAS transport, 6 SPSS, 8 Stata, 9 delimited text
# (found Nov 28 by making files from each kind); it is negative when the IDs are numbers
# and positive when they are text. Text IDs take 13 bytes each, right-justified in 12
# characters and a null byte, wherever numeric IDs take 8 (HLM cuts longer IDs to 12).
.mdm_source <- function(code) {
  k <- c(`2` = "ascii", `5` = "sas", `6` = "spss", `8` = "stata", `9` = "text")[as.character(abs(code))]
  list(source = if (is.na(k)) paste0("code ", code) else unname(k), char_ids = code > 0, source_code = code)
}
.mdm_set_ids <- function(r, code) r$chr <- isTRUE(code > 0)

# HLM2 and HLM3 (and HLM2 with a spatial dependence file)
.mdm_hlm23 <- function(r, kind, old = FALSE) {
  lv <- if (kind == "hlm2") 2L else 3L
  r$skip(10)
  if (lv == 2 && old) { h <- c(r$int(7), 0L, 0L); nsp <- 0L; h <- c(h, r$int(2)); nv <- h[1:2]; N <- h[3:4]; flags <- h[5:6] }
  else if (lv == 2) { h <- r$int(9); nsp <- 0L
    if (h[9] == 1) nsp <- r$int()
    h <- c(h, r$int(2)); nv <- h[1:2]; N <- h[3:4]; flags <- h[5:6]
  } else { h <- r$int(11); nv <- h[1:3]; N <- h[4:6]; flags <- h[7:8]; nsp <- 0L }
  src <- h[length(h) - 1]; .mdm_set_ids(r, src)
  nm <- .mdm_split(r$names(sum(nv) + lv), nv)
  paths <- r$paths(lv + (nsp > 0))
  tot <- sum(nv); r$dbl(tot)                      # means
  if (lv == 2 && !old) r$dbl(tot)                 # SDs (two-level files only; not in HLM 5.x files)
  top <- NULL
  if (lv == 2) {
    ids2 <- r$id(N[2]); v2 <- r$dbl(N[2] * nv[2])
  } else {
    top <- .mdm_frame(r$id(N[3]), "L3ID", r$dbl(N[3] * nv[3]), nm[[3]])
    ids2 <- vector("list", N[2]); id23 <- vector("list", N[2]); v2 <- numeric(N[2] * nv[2])
  }
  nb <- NULL
  if (nsp > 0) {                                  # neighbours as 0-based unit indices, then two bounds
    k <- matrix(r$dbl(N[2] * nsp), ncol = nsp, byrow = TRUE); bounds <- r$dbl(2)
    # HLM 8.1 (SSI's spatial example) kept a spatial file's COUNT column in the last slot, stored
    # like an ID, while HLM 8.2 packs each row's values to the left, a COUNT included: drop the last
    # column when it holds each row's number of neighbours (as a 0-based index) in nearly every row
    if (nsp > 1) {
      cnt <- rowSums(!is.na(k[, -nsp, drop = FALSE]))
      if (mean(!is.na(k[, nsp]) & k[, nsp] + 1 == cnt) > 0.9) { k <- k[, -nsp, drop = FALSE]; nsp <- nsp - 1L }
    }
    nb <- data.frame(L2ID = ids2)
    for (s in seq_len(nsp)) nb[[paste0("N", s)]] <- ids2[k[, s] + 1]
  }
  cnt <- integer(N[2]); l1 <- vector("list", N[2])
  for (j in seq_len(N[2])) {
    cnt[j] <- r$int(); r$dbl(nv[1])               # count, then the unit's means
    l1[[j]] <- r$dbl(cnt[j] * nv[1])
    if (lv == 3) { id23[[j]] <- r$id(1); ids2[[j]] <- r$id(1); v2[(j - 1) * nv[2] + seq_len(nv[2])] <- r$dbl(nv[2]) }
  }
  if (lv == 3) { ids2 <- unlist(ids2); id23 <- unlist(id23) }
  L1 <- cbind(data.frame(L2ID = rep(ids2, cnt)), .mdm_rows(unlist(l1), nv[1], nm[[1]]))
  L2 <- .mdm_frame(ids2, "L2ID", v2, nm[[2]])
  if (lv == 3) { L1 <- cbind(data.frame(L3ID = rep(id23, cnt)), L1); L2 <- cbind(data.frame(L3ID = id23), L2) }
  out <- c(list(level1 = L1, level2 = L2, id2 = "L2ID", paths = paths), .mdm_missing(flags), .mdm_source(src))
  if (lv == 3) { out$level3 <- top; out$id3 <- "L3ID" }
  if (!is.null(nb)) { out$neighbors <- nb; out$spatial_bounds <- bounds }
  out
}

# HMLM and HMLM2: as HLM2/HLM3, plus T occasions (indicator variables) and, for each
# level-2 unit, its n x T matrix of indicators before its records
.mdm_hmlm <- function(r, kind) {
  lv <- if (kind == "hmlm") 2L else 3L
  r$skip(10)
  h <- r$int(2 * lv + 4); nv <- h[seq_len(lv)]; N <- h[lv + seq_len(lv)]; flags <- h[2 * lv + 1:2]; Tn <- h[2 * lv + 4]
  src <- h[2 * lv + 3]; .mdm_set_ids(r, src)
  # nv1 + 1 int16 flags (1 for the intercept and for each level-1 variable that is the same
  # for every record at an occasion), then one row of nv1 + 1 doubles per occasion (1, then
  # each variable's value there, or its mean over the persons observed at every occasion
  # for a variable that varies, such as the outcome); the names are found by INTRCPT1
  r$p <- .mdm_names_at(r) - 8 * Tn * (nv[1] + 1)
  r$dbl(Tn * (nv[1] + 1))
  nm <- r$names(sum(nv) + lv + Tn)
  occ <- utils::tail(nm, Tn); nm <- .mdm_split(nm, nv)
  paths <- r$paths(lv)
  r$dbl(sum(nv))                                  # means
  top <- .mdm_frame(r$id(N[lv]), if (lv == 2) "L2ID" else "L3ID", r$dbl(N[lv] * nv[lv]), nm[[lv]])
  cnt <- integer(N[2]); l1 <- vector("list", N[2]); ids2 <- vector("list", N[2]); id23 <- vector("list", N[2]); v2 <- numeric(N[2] * nv[2])
  for (j in seq_len(N[2])) {
    cnt[j] <- r$int(); r$dbl(nv[1]); r$dbl(cnt[j] * Tn)
    l1[[j]] <- r$dbl(cnt[j] * nv[1])
    if (lv == 3) { id23[[j]] <- r$id(1); ids2[[j]] <- r$id(1); v2[(j - 1) * nv[2] + seq_len(nv[2])] <- r$dbl(nv[2]) }
  }
  if (lv == 2) { L2 <- top; ids2 <- L2$L2ID } else {
    ids2 <- unlist(ids2); id23 <- unlist(id23)
    L2 <- cbind(data.frame(L3ID = id23), .mdm_frame(ids2, "L2ID", v2, nm[[2]]))
  }
  L1 <- cbind(data.frame(L2ID = rep(ids2, cnt)), .mdm_rows(unlist(l1), nv[1], nm[[1]]))
  out <- c(list(level1 = L1, level2 = L2, id2 = "L2ID", paths = paths, occasion = occ), .mdm_missing(flags), .mdm_source(src))
  if (lv == 3) { out$level1 <- cbind(data.frame(L3ID = rep(id23, cnt)), L1); out$level3 <- top; out$id3 <- "L3ID" }
  out
}

# HLM4
.mdm_hlm4 <- function(r) {
  r$skip(14)
  h <- r$int(13); nv <- h[1:4]; N <- h[5:8]; flags <- h[9:10]; src <- h[12]; .mdm_set_ids(r, src)
  mdmtype <- h[11]                                # the template's mdmtype (0, or 2 in HLM4's own templates)
  nm <- .mdm_split(r$names(sum(nv) + 4), nv)
  paths <- r$paths(4)
  r$dbl(sum(nv))
  r$id(N[3])                                      # the level-4 ID of each level-3 unit
  id3 <- r$id(N[3]); v3 <- r$dbl(N[3] * nv[3])
  id4 <- r$id(N[4]); v4 <- r$dbl(N[4] * nv[4])
  c3 <- r$int(N[4]); c2 <- r$int(N[3])            # level-3 units per level-4 unit, level-2 units per level-3 unit
  id34 <- rep(id4, c3)
  cnt <- integer(N[2]); l1 <- vector("list", N[2]); id2 <- vector("list", N[2]); v2 <- numeric(N[2] * nv[2])
  for (j in seq_len(N[2])) {
    cnt[j] <- r$int(); r$dbl(nv[1]); l1[[j]] <- r$dbl(cnt[j] * nv[1])
    id2[[j]] <- r$id(1); r$id(1); v2[(j - 1) * nv[2] + seq_len(nv[2])] <- r$dbl(nv[2])
  }
  id2 <- unlist(id2); id23 <- rep(id3, c2); id24 <- rep(id34, c2)
  L1 <- cbind(data.frame(L4ID = rep(id24, cnt), L3ID = rep(id23, cnt), L2ID = rep(id2, cnt)), .mdm_rows(unlist(l1), nv[1], nm[[1]]))
  L2 <- cbind(data.frame(L4ID = id24, L3ID = id23), .mdm_frame(id2, "L2ID", v2, nm[[2]]))
  L3 <- cbind(data.frame(L4ID = id34), .mdm_frame(id3, "L3ID", v3, nm[[3]]))
  L4 <- .mdm_frame(id4, "L4ID", v4, nm[[4]])
  c(list(level1 = L1, level2 = L2, level3 = L3, level4 = L4, id2 = "L2ID", id3 = "L3ID", id4 = "L4ID", paths = paths, mdmtype = mdmtype),
    .mdm_missing(flags), .mdm_source(src))
}

# HCM2: level-1 units in cells of a row x column classification
.mdm_hcm2 <- function(r) {
  r$skip(10)
  h <- r$int(10); nv <- h[1:3]; R <- h[5]; C <- h[6]; flags <- h[7:8]; src <- h[9]; .mdm_set_ids(r, src)
  nm <- .mdm_split(r$names(sum(nv) + 3), nv)
  paths <- r$paths(3)
  r$dbl(sum(nv))
  rid <- r$id(R); rows <- .mdm_frame(rid, "ROWID", r$dbl(R * nv[2]), nm[[2]])
  cid <- r$id(C); cols <- .mdm_frame(cid, "COLID", r$dbl(C * nv[3]), nm[[3]])
  l1 <- vector("list", R); rr <- vector("list", R); cc <- vector("list", R)
  for (j in seq_len(R)) {
    n <- r$int(); ci <- r$int(n); r$dbl(nv[1])
    l1[[j]] <- r$dbl(n * nv[1]); rr[[j]] <- rep(rid[j], n); cc[[j]] <- cid[ci + 1]
  }
  L1 <- cbind(data.frame(ROWID = unlist(rr), COLID = unlist(cc)), .mdm_rows(unlist(l1), nv[1], nm[[1]]))
  c(list(level1 = L1, rows = rows, cols = cols, row_id = "ROWID", col_id = "COLID", paths = paths), .mdm_missing(flags), .mdm_source(src))
}

# HCM3: rows crossed with columns, columns nested in clusters
.mdm_hcm3 <- function(r) {
  r$skip(14)
  h <- r$int(13); nv <- h[1:4]; R <- h[6]; C <- h[7]; L <- h[8]; flags <- h[9:10]; src <- h[11]; .mdm_set_ids(r, src)
  nested <- h[13] == 1L   # rows nested within clusters (set when the MDM file is made; HCM3's "(row by column) within clusters")
  nm <- .mdm_split(r$names(sum(nv) + 4), nv)
  paths <- r$paths(4)
  r$dbl(sum(nv))
  cid <- r$id(C); cl <- r$id(C); cols <- cbind(data.frame(CLUSID = cl), .mdm_frame(cid, "COLID", r$dbl(C * nv[3]), nm[[3]]))
  lid <- r$id(L); clus <- .mdm_frame(lid, "CLUSID", r$dbl(L * nv[4]), nm[[4]])
  l1 <- vector("list", R); cc <- vector("list", R); kk <- vector("list", R); rid <- vector("list", R); rv <- numeric(R * nv[2]); cnt <- integer(R)
  for (j in seq_len(R)) {
    n <- cnt[j] <- r$int(); ci <- r$int(n); li <- r$int(n); r$dbl(nv[1])
    l1[[j]] <- r$dbl(n * nv[1]); cc[[j]] <- cid[ci + 1]; kk[[j]] <- lid[li + 1]
    rid[[j]] <- r$id(1); rv[(j - 1) * nv[2] + seq_len(nv[2])] <- r$dbl(nv[2])
  }
  rid <- unlist(rid)
  L1 <- cbind(data.frame(ROWID = rep(rid, cnt), COLID = unlist(cc), CLUSID = unlist(kk)), .mdm_rows(unlist(l1), nv[1], nm[[1]]))
  c(list(level1 = L1, rows = .mdm_frame(rid, "ROWID", rv, nm[[2]]), cols = cols, clusters = clus,
         row_id = "ROWID", col_id = "COLID", cluster_id = "CLUSID", paths = paths, rows_nested = nested), .mdm_missing(flags), .mdm_source(src))
}

# HLMHCM: level-1 units in level-2 units, each level-2 unit in one cell of a row x column classification
.mdm_hlmhcm <- function(r) {
  r$skip(14)
  h <- r$int(12); nv <- h[1:4]; N2 <- h[6]; R <- h[7]; C <- h[8]; flags <- h[9:10]; src <- h[11]; .mdm_set_ids(r, src)
  nm <- .mdm_split(r$names(sum(nv) + 4), nv)
  paths <- r$paths(4)
  r$dbl(sum(nv))
  rid <- r$id(R); rows <- .mdm_frame(rid, "ROWID", r$dbl(R * nv[3]), nm[[3]])
  cid <- r$id(C); cols <- .mdm_frame(cid, "COLID", r$dbl(C * nv[4]), nm[[4]])
  l1 <- vector("list", N2); cnt <- integer(N2); ri <- integer(N2); ci <- integer(N2); id2 <- vector("list", N2); v2 <- numeric(N2 * nv[2])
  for (j in seq_len(N2)) {
    x <- r$int(3); cnt[j] <- x[1]; ri[j] <- x[2]; ci[j] <- x[3]; r$dbl(nv[1])
    l1[[j]] <- r$dbl(cnt[j] * nv[1])
    id2[[j]] <- r$id(1); v2[(j - 1) * nv[2] + seq_len(nv[2])] <- r$dbl(nv[2])
  }
  id2 <- unlist(id2)
  L1 <- cbind(data.frame(L2ID = rep(id2, cnt)), .mdm_rows(unlist(l1), nv[1], nm[[1]]))
  L2 <- cbind(data.frame(L2ID = id2, ROWID = rid[ri + 1], COLID = cid[ci + 1]), if (nv[2]) .mdm_rows(v2, nv[2], nm[[2]]))
  c(list(level1 = L1, level2 = L2, rows = rows, cols = cols, id2 = "L2ID", row_id = "ROWID", col_id = "COLID", paths = paths),
    .mdm_missing(flags), .mdm_source(src))
}

#' The data of an HLM MDM file, ready for hlm_model() or hlm_model_crossed()
#' @param path an `.mdm` file made by one of HLM's modules (see [read_mdm()]).
#' @return an object from [hlm_data()] (HLM2, HLM3, HLM4, HMLM, HMLM2) or
#'   [hlm_data_crossed()] (HCM2, HCM3, HLMHCM). For HMLM files `mdm_occasion` holds
#'   the occasion indicators (for [level1_covariance()]); for HLM2 files with a spatial
#'   file `mdm_neighbors` holds the neighbours (for [spatial()]).
#' @export
hlm_data_mdm <- function(path) {
  m <- read_mdm(path)
  d <- switch(m$type,
    hcm2 = hlm_data_crossed(m$level1, m$rows, m$cols, row_id = m$row_id, col_id = m$col_id),
    hcm3 = hlm_data_crossed(m$level1, m$rows, m$cols, row_id = m$row_id, col_id = m$col_id,
                            clusters = m$clusters, cluster_id = m$cluster_id),
    hlmhcm = hlm_data_crossed(m$level1, m$rows, m$cols, row_id = m$row_id, col_id = m$col_id, level2 = m$level2, id2 = m$id2),
    hlm4 = hlm_data(m$level1, m$level2, m$level3, id2 = m$id2, id3 = m$id3, level4 = m$level4, id4 = m$id4),
    hlm_data(m$level1, m$level2, m$level3, id2 = m$id2, id3 = m$id3, missing = m$missing))
  d$mdm_had_missing <- isTRUE(m$had_missing); d$mdm_paths <- m$paths; d$mdm_type <- m$type; d$mdm_source_code <- m$source_code
  if (!is.null(m$occasion)) d$mdm_occasion <- m$occasion
  if (!is.null(m$neighbors)) { d$mdm_neighbors <- m$neighbors; d$mdm_spatial_bounds <- m$spatial_bounds }
  if (!is.null(m$mdmtype)) d$mdm_mdmtype <- m$mdmtype
  d
}
