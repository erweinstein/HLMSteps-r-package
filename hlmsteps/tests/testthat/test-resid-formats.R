# Residual files as SPSS and Stata files, in forms HLM 8.2 reads back (checked Nov 28):
# an uncompressed .sav (HLM stops after the first case of haven's byte-compressed
# files, which start each case on a new instruction block padded with zero codes)
# and a Stata 14 (release 118) .dta.
test_that("residual files come as CSV, uncompressed .sav and release-118 .dta", {
  skip_if_not_installed("haven"); skip_if_not_installed("jsonlite")
  r <- data.frame(L2ID = 1:3, EBINTRCPT1 = c(0.5, -1.25, 2), `OL.SES` = c(1, NA, 3), check.names = FALSE)
  a <- .resid_file(r, "level2", "csv")
  expect_match(a$csv, "^\"L2ID\",\"EBINTRCPT1\"")
  s <- .resid_file(r, "level2", "sav"); raw <- jsonlite::base64_dec(s$b64)
  expect_identical(rawToChar(raw[1:4]), "$FL2")
  expect_equal(readBin(raw[73:76], "integer", size = 4, endian = "little"), 0L)   # compression: none
  f <- tempfile(fileext = ".sav"); writeBin(raw, f)
  b <- haven::read_sav(f)
  expect_equal(names(b), c("L2ID", "EBINTRCPT1", "OL_SES"))
  expect_equal(as.numeric(b$OL_SES), c(1, NA, 3))
  d <- .resid_file(r, "level2", "dta"); raw <- jsonlite::base64_dec(d$b64)
  expect_identical(rawToChar(raw[1:37]), "<stata_dta><header><release>118</rele")
  f <- tempfile(fileext = ".dta"); writeBin(raw, f)
  expect_equal(as.numeric(haven::read_dta(f)$EBINTRCPT1), c(0.5, -1.25, 2))
  expect_error(.resid_file(r, "level2", "xlsx"))
})
