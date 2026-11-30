# Writing the MDM files and templates of all of HLM 8.2's programs (Nov 28). The
# fixtures were made by HLM 8.2 (under Wine) from small simulated data sets (m_*.txt).
fx <- function(f) test_path("fixtures", f)
src <- function(f) read.csv(fx(paste0("m_", f, ".txt")))
# the bytes outside the source-file paths (HLM leaves bytes after each path's null)
outside_paths <- function(path) {
  b <- readBin(path, "raw", file.size(path))
  at <- grepRaw(writeBin(260L, raw(), size = 4, endian = "little"), b, fixed = TRUE)
  np <- length(read_mdm(path)$paths)
  b[-(at + 3 + seq_len(260 * np))]
}
same_bytes <- function(a, b) expect_identical(outside_paths(a), outside_paths(b))

test_that("write_mdm() writes back every program's MDM file byte for byte", {
  for (f in c("shm.mdm", "shm2.mdm", "sh4.mdm", "scc_miss.mdm", "sc3.mdm", "shh.mdm", "ssp.mdm", "ss_txt.mdm", "sm2a.mdm", "sm1_dta.mdm")) {
    out <- withr::local_tempfile(fileext = ".mdm")
    d <- hlm_data_mdm(fx(f)); write_mdm(d, out)
    same_bytes(fx(f), out)
  }
})

test_that("write_mdm() writes the same files as HLM from the source data", {
  out <- withr::local_tempfile(fileext = ".mdm")
  write_mdm(hlm_data(src("hm1")[, -1], src("hm2")[, -1], id2 = "id"), out, occasion = paste0("ind", 1:5)); same_bytes(fx("shm.mdm"), out)
  write_mdm(hlm_data(src("hm1"), src("hm2"), src("hm3"), id2 = "id", id3 = "schid"), out, occasion = paste0("ind", 1:5)); same_bytes(fx("shm2.mdm"), out)
  write_mdm(hlm_data(src("h4l1"), src("h4l2"), src("h4l3"), id2 = "stid", id3 = "clid", level4 = src("h4l4"), id4 = "schid"), out); same_bytes(fx("sh4.mdm"), out)
  write_mdm(hlm_data_crossed(src("c3l1"), src("c3row"), src("c3col"), "studid", "tid", src("c3clus"), "schid"), out); same_bytes(fx("sc3.mdm"), out)
  write_mdm(hlm_data_crossed(src("hh1"), src("hhrow"), src("hhcol"), "schid", "nid", level2 = src("hh2"), id2 = "studid"), out); same_bytes(fx("shh.mdm"), out)
  write_mdm(hlm_data_crossed(src("cc1m"), src("ccr"), src("ccc"), "nb", "sch"), out); same_bytes(fx("scc_miss.mdm"), out)
  # spatial: the same file apart from the last bits of the stored eigenvalue bounds
  nb <- src("spn"); nb[nb == 0] <- NA
  write_mdm(hlm_data(src("sp1"), src("sp2"), id2 = "id"), out, neighbors = nb)
  a <- read_mdm(fx("ssp.mdm")); b <- read_mdm(out)
  expect_equal(b[c("level1", "level2", "neighbors")], a[c("level1", "level2", "neighbors")])
  expect_equal(b$spatial_bounds, a$spatial_bounds, tolerance = 1e-12)
  # text IDs (13 bytes each) and HLM's code for them
  t1 <- src("q1"); t2 <- src("q2"); t1$id <- sprintf("U%03d", t1$id); t2$id <- sprintf("U%03d", t2$id)
  write_mdm(hlm_data(t1, t2, id2 = "id"), out); same_bytes(fx("ss_txt.mdm"), out)
  r <- read_mdm(out); expect_true(r$char_ids); expect_equal(r$level2$L2ID[1:2], c("U101", "U108"))
  t1$id <- paste0("SCHOOLNUMBER", t1$id); t2$id <- paste0("SCHOOLNUMBER", t2$id)
  expect_error(write_mdm(hlm_data(t1, t2, id2 = "id"), out), "at most 12 characters")
})

test_that("write_mdmt() writes templates of every program, and hlm_data_mdmt() reads them", {
  out <- withr::local_tempfile(fileext = ".mdm"); tpl <- withr::local_tempfile(fileext = ".mdmt")
  cases <- list(
    list(f = "shm.mdm", files = c("hm1", "hm2"), prog = "hmlm"), list(f = "shm2.mdm", files = c("hm1", "hm2", "hm3"), prog = "hmlm2"),
    list(f = "sh4.mdm", files = c("h4l1", "h4l2", "h4l3", "h4l4"), prog = "hlm4"), list(f = "sc3.mdm", files = c("c3l1", "c3row", "c3col", "c3clus"), prog = "hcm3"),
    list(f = "shh.mdm", files = c("hh1", "hh2", "hhrow", "hhcol"), prog = "hlmhcm"), list(f = "scc_miss.mdm", files = c("cc1m", "ccr", "ccc"), prog = "hcm2"),
    list(f = "ssp.mdm", files = c("sp1", "sp2", "spn"), prog = "hlm2"))
  for (k in cases) {
    d <- hlm_data_mdm(fx(k$f))
    # the names the data use (L2ID, ...) are what the template names; so rename the source files' IDs
    s <- lapply(k$files, src)
    write_mdmt(d, tpl, files = paste0(k$files, ".txt"), mdmname = "x.mdm")
    tp <- read_mdmt(tpl)
    expect_equal(tp$program, k$prog)
    expect_equal(length(tp$files), length(k$files))
    if (k$prog == "hmlm") expect_equal(tolower(tp$occasion), paste0("ind", 1:5))
  }
  # a template written from data made from the source files rebuilds the same data
  d <- hlm_data_crossed(src("c3l1"), src("c3row"), src("c3col"), "studid", "tid", src("c3clus"), "schid")
  write_mdmt(d, tpl, files = fx(paste0("m_", c("c3l1", "c3row", "c3col", "c3clus"), ".txt")), mdmname = "x.mdm")
  d2 <- hlm_data_mdmt(tpl); write_mdm(d2, out); same_bytes(fx("sc3.mdm"), out)
  d <- hlm_data(src("hm1"), src("hm2"), src("hm3"), id2 = "id", id3 = "schid")
  write_mdmt(d, tpl, files = fx(paste0("m_", c("hm1", "hm2", "hm3"), ".txt")), mdmname = "x.mdm", occasion = paste0("ind", 1:5))
  d2 <- hlm_data_mdmt(tpl); expect_equal(d2$mdm_occasion, paste0("ind", 1:5)); write_mdm(d2, out); same_bytes(fx("shm2.mdm"), out)
})

test_that("hlm_data_mdmt() warns where HLM 8.2 would mislabel or mispair data", {
  t1 <- withr::local_tempfile(fileext = ".txt"); t2 <- withr::local_tempfile(fileext = ".txt"); tpl <- withr::local_tempfile(fileext = ".mdmt")
  a <- src("q1"); b <- src("q2")
  write.csv(a, t1, row.names = FALSE); write.csv(b[nrow(b):1, ], t2, row.names = FALSE)
  writeLines(c("#HLM2 MDM CREATION TEMPLATE", "mdmtype:0", "rawdattype:other", paste0("l1fname:", t1, " /delim"), paste0("l2fname:", t2, " /delim"),
               "l1missing:n", "timeofdeletion:now", "mdmname:x.mdm", "*begin l1vars", "level2id:id", "math", "ses", "*end l1vars",
               "*begin l2vars", "level2id:id", "wealth", "*end l2vars"), tpl)
  w <- character(0); d <- withCallingHandlers(hlm_data_mdmt(tpl), warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_true(any(grepl("another order than the file", w))); expect_true(any(grepl("isn't sorted like the level-2 file", w)))
  expect_equal(d$l1$math[d$l1$id == 101], a$math[a$id == 101])       # matched by ID and name here
  expect_equal(d$l2$id, rev(b$id))                                    # in the level-2 file's order
})

test_that("missing values at level 2, and grand-mean centering with deletion when running analyses, as in HLM2", {
  # HLM2 drops level-2 units with missing values when the deletion is "now" (18 of 20 units here)
  d <- hlm_data(src("q1"), src("qm2"), id2 = "id")
  expect_equal(c(nrow(d$l1), nrow(d$l2), d$n_deleted2), c(201, 18, 2))
  m <- read_mdm(fx("sm2.mdm")); expect_equal(nrow(m$level1), 201)
  # with the deletion at analysis time, HLM2 grand-mean centers with the means stored in
  # the MDM file (HLM2 8.2, models run to convergence: 9.998955 and 9.965380; without
  # the slip, as with the deletion "now": 9.962940 and 9.974645)
  d <- hlm_data_mdm(fx("sm2a.mdm"))
  f <- function(cp) run_model(hlm_model(d, "MATH") |> level1("SES", "grand") |> level2("intercept", "WEALTH", center = "grand") |> estimation("ML", compat = cp))$gamma[1]
  expect_equal(unname(c(f(TRUE), f(FALSE))), c(9.998955, 9.962940), tolerance = 2e-6)
  d <- hlm_data_mdm(fx("sm1_dta.mdm")); expect_equal(read_mdm(fx("sm1_dta.mdm"))$source, "stata")
  f <- function(cp) run_model(hlm_model(d, "MATH") |> level1("SES", "grand") |> estimation("ML", compat = cp))$gamma[1]
  expect_equal(unname(c(f(TRUE), f(FALSE))), c(9.965380, 9.974645), tolerance = 2e-6)
})

test_that("spatial() takes neighbours as mutual, as HLM2 does", {
  # HLM2 8.2 on a one-sided neighbour list (ssp_asym.mdm): deviance 954.115117, rho 0.22689
  d <- hlm_data_mdm(fx("ssp_asym.mdm"))
  a <- run_model(hlm_model(d, "Y") |> level1("X") |> spatial(d$mdm_neighbors))
  expect_equal(a$spatial$deviance, 954.115117, tolerance = 1e-8); expect_equal(a$spatial$rho, 0.22689, tolerance = 1e-4)
  ev <- range(Re(eigen(hlmsteps:::.spatial_W(d$mdm_neighbors, d$l2$L2ID), only.values = TRUE)$values))
  expect_equal(ev, read_mdm(fx("ssp_asym.mdm"))$spatial_bounds, tolerance = 1e-12)
})
