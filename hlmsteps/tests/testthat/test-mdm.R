test_that("read_mdm() reads HLM2 MDM files (made by HLM 8.2), missing values included", {
  m <- read_mdm(test_path("fixtures", "t2.mdm"))
  raw1 <- read.csv(test_path("fixtures", "t2l1.txt")); raw2 <- read.csv(test_path("fixtures", "t2l2.txt"))
  expect_equal(m$missing, "keep")                     # timeofdeletion:analysis
  expect_equal(m$level1$L2ID, raw1$unit)
  expect_equal(m$level1$X, raw1$x)
  expect_equal(m$level1$Y, raw1$y, tolerance = 1e-12) # NA where the file has none
  expect_equal(sum(is.na(m$level1$Y)), 1)
  expect_equal(m$level2$L2ID, raw2$unit); expect_equal(m$level2$W, raw2$w)
  expect_match(m$paths[1], "t2l1.txt")
})

test_that("read_mdm() reads HLM3 MDM files, and hlm_data_mdm() gives the same fit as the raw files", {
  m <- read_mdm(test_path("fixtures", "t3.mdm"))
  r1 <- read.csv(test_path("fixtures", "t3l1.txt")); r2 <- read.csv(test_path("fixtures", "t3l2.txt")); r3 <- read.csv(test_path("fixtures", "t3l3.txt"))
  expect_equal(m$missing, "delete now")
  expect_equal(m$level1$L3ID, r1$sch); expect_equal(m$level1$L2ID, r1$cls)
  expect_equal(m$level1$A, r1$a); expect_equal(m$level1$B, r1$b)
  expect_equal(m$level2$Z, r2$z); expect_equal(m$level3$Q, r3$q)
  d <- hlm_data_mdm(test_path("fixtures", "t3.mdm"))
  expect_equal(d$levels, 3)
  out <- textConnection("om", "w", local = TRUE)
  serve(textConnection(as.character(jsonlite::toJSON(list(cmd = "load_data", id = 1, level1 = test_path("fixtures", "t3.mdm")), auto_unbox = TRUE))), out)
  close(out)
  r <- jsonlite::fromJSON(om[1], simplifyVector = FALSE)
  expect_true(r$ok); expect_equal(r$result$level3$n, 3); expect_equal(r$result$level1$n, 18)
})

test_that("write_mdm() writes the files HLM 8.2 makes", {
  for (f in c("t2", "t3")) {
    p <- test_path("fixtures", paste0(f, ".mdm"))
    hlm <- readBin(p, "raw", file.size(p))
    ours <- .mdm_bytes(hlm_data_mdm(p), read_mdm(p)$paths)
    expect_length(ours, length(hlm))
    # the same header (counts, flags, the largest unit) and names
    expect_identical(ours[1:54], hlm[1:54])
    tmp <- tempfile(fileext = ".mdm"); writeBin(ours, tmp)
    a <- read_mdm(tmp); b <- read_mdm(p)
    expect_identical(a$level1, b$level1); expect_identical(a$level2, b$level2); expect_identical(a$level3, b$level3)
    expect_identical(a$missing, b$missing)
    # the means HLM stores are reproduced to rounding (HLM divides a unit's sum over its observed
    # values by all its records)
    d <- which(ours != hlm)
    pend <- 0x36 + 13 * (if (f == "t2") 5 else 6) + 4 + (if (f == "t2") 2 else 3) * 260
    expect_lte(length(d[d > pend]), 8)
  }
})

test_that("read_mdmt() and hlm_data_mdmt() rebuild HLM's MDM files from their templates", {
  for (f in c("t2", "t3")) {
    tp <- read_mdmt(test_path("fixtures", paste0(f, ".mdmt")))
    expect_equal(tp$levels, if (f == "t2") 2 else 3)
    d <- hlm_data_mdmt(tp, dir = test_path("fixtures"))
    tmp <- tempfile(fileext = ".mdm"); write_mdm(d, tmp)
    a <- read_mdm(tmp); b <- read_mdm(test_path("fixtures", paste0(f, ".mdm")))
    expect_identical(a$level1, b$level1); expect_identical(a$level2, b$level2); expect_identical(a$level3, b$level3)
    expect_identical(a$missing, b$missing)
    # and a template written for the same data reads back the same
    t2 <- tempfile(fileext = ".mdmt")
    write_mdmt(d, t2, files = tp$files, mdmname = paste0(f, ".mdm"))
    tq <- read_mdmt(t2)
    expect_identical(tq[c("levels", "files", "delim", "vars", "missing")], tp[c("levels", "files", "delim", "vars", "missing")])
  }
  expect_error(hlm_data_mdmt(test_path("fixtures", "t2.mdmt"), dir = tempdir()), "wasn't found")
})

test_that("models on multiply imputed data files are combined as HLM2 combines them", {
  # three made-up imputations of the HSB data (900 SES and 400 MATHACH values deleted);
  # HLM2 8.2 was run on them as MDM files (#MULTIPLE IMPUTATION MDM: lines, -mi0..-mi2 -e)
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  m1 <- read.csv(x("hsb1.csv")); h2 <- read.csv(x("hsb2.csv"))
  m1 <- m1[, c("id", "minority", "female", "ses", "mathach")]
  set.seed(9); m1$ses[sample(nrow(m1), 900)] <- NA; m1$mathach[sample(nrow(m1), 400)] <- NA
  set.seed(4)
  imp <- lapply(1:3, function(k) { z <- m1
    for (v in names(z)[colSums(is.na(z)) > 0]) { i <- is.na(z[[v]]); z[[v]][i] <- mean(z[[v]], na.rm = TRUE) + rnorm(sum(i), 0, sd(z[[v]], na.rm = TRUE)) }
    z })
  d1 <- hlm_data(imp[[1]], h2, id2 = "id")
  ds <- hlm_data_imputed(d1, imp[2:3])
  expect_length(ds, 3)
  s <- hlm_spec_from_list(list(outcome = "mathach", level1 = list(list(var = "ses", center = "group")),
         level2 = list(list(coef = "intercept", predictors = list("sector"), random = TRUE), list(coef = "ses", predictors = list("sector"), random = TRUE)),
         estimation = list(method = "REML", compat = TRUE)), d1)
  f <- hlm_combine(s, data = ds)
  expect_equal(unname(f$gamma), c(11.516794, 2.560346, 2.195670, -1.114043), tolerance = 2e-4)
  expect_equal(unname(sqrt(diag(f$vcov))), c(0.280342, 0.419037, 0.206286, 0.268296), tolerance = 1e-3)
  expect_equal(unname(f$df), c(158, 158, 10, 31))
  expect_equal(unname(round(f$fmi, 3)), c(0.020, 0.015, 0.409, 0.248), tolerance = 2e-3)
  expect_equal(f$sigma2, 38.35702, tolerance = 1e-4)
  expect_output(print(f), "3 imputed data sets")
  # the command file names the other MDM files, as HLM's dialogs write it
  cmd <- write_hlm_command(s, mdm = "imp1.mdm", imputation_mdm = c("imp2.mdm", "imp3.mdm"))
  expect_equal(cmd[2:3], c("#MULTIPLE IMPUTATION MDM:imp2.mdm", "#MULTIPLE IMPUTATION MDM:imp3.mdm"))
  expect_equal(unlist(read_hlm_command(paste(cmd, collapse = "\n"), d1)$imputation_mdm), c("imp2.mdm", "imp3.mdm"))
})
