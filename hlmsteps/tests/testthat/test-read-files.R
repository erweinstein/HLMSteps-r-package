test_that("delimited text is read as Excel and other programs save it", {
  dir <- tempfile(); dir.create(dir)
  h1 <- utils::read.csv(system.file("extdata", "hsb1.csv", package = "hlmsteps"))
  # Excel's "CSV UTF-8": a byte-order mark and CRLF line ends
  f <- file.path(dir, "bom.csv"); con <- file(f, "wb")
  writeBin(as.raw(c(0xef, 0xbb, 0xbf)), con)
  writeBin(charToRaw(paste0(paste(c(paste(names(h1), collapse = ","), apply(format(h1[1:5, ], trim = TRUE), 1, paste, collapse = ",")), collapse = "\r\n"), "\r\n")), con)
  close(con)
  d <- .read_any(f)
  expect_equal(names(d), names(h1)); expect_equal(d$mathach, h1$mathach[1:5])
  # semicolons with decimal commas; "." and empty fields are missing; names made syntactic
  f <- file.path(dir, "semi.csv")
  writeLines(c("id;ses;Math Ach;grp", "1;0,5;12,25;a", "1;-1,25;;a", "2;.;3;b"), f)
  d <- .read_any(f)
  expect_equal(names(d), c("id", "ses", "Math.Ach", "grp"))
  expect_equal(d$ses, c(0.5, -1.25, NA)); expect_equal(d$Math.Ach, c(12.25, NA, 3)); expect_equal(d$grp, c("a", "a", "b"))
  # tabs and blanks in .txt and .dat files
  f <- file.path(dir, "t.txt"); writeLines(c("a\tb c", "1\t2"), f)
  expect_equal(names(.read_any(f)), c("a", "b.c"))
  f <- file.path(dir, "s.dat"); writeLines(c("x y", "1 2", "3 ."), f)
  expect_equal(.read_any(f)$y, c(2L, NA))
  # a plain .csv reads as read.csv reads it
  f <- system.file("extdata", "hsb1.csv", package = "hlmsteps")
  expect_equal(.read_any(f), utils::read.csv(f))
})

test_that("one file with every level: the level-2 variables are the columns constant within units", {
  h1 <- utils::read.csv(system.file("extdata", "hsb1.csv", package = "hlmsteps"))
  h2 <- utils::read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps"))
  one <- merge(h1, h2, by = "id", sort = FALSE); one <- one[order(match(one$id, unique(h1$id))), ]
  f <- tempfile(fileext = ".csv"); utils::write.csv(one, f, row.names = FALSE)
  l2 <- .l2_from_l1(.read_any(f), "ID")
  expect_equal(names(l2), names(h2)); expect_equal(nrow(l2), 160)
  inp <- function(...) textConnection(vapply(list(...), function(x) as.character(jsonlite::toJSON(x, auto_unbox = TRUE)), ""))
  m <- list(outcome = "mathach", level1 = list(list(var = "ses", center = "group")),
            level2 = list(list(coef = "intercept", predictors = list("sector"), random = TRUE), list(coef = "ses", random = FALSE)))
  out <- textConnection("o1", "w", local = TRUE)
  serve(inp(list(cmd = "load_data", id = 1, level1 = f, level2 = "", id2 = "id"), list(cmd = "run", id = 2, data = "data", model = m),
            list(cmd = "load_data", id = 3, level1 = system.file("extdata", "hsb1.csv", package = "hlmsteps"),
                 level2 = system.file("extdata", "hsb2.csv", package = "hlmsteps"), id2 = "id"), list(cmd = "run", id = 4, data = "data", model = m)), out)
  close(out)
  r <- lapply(o1, jsonlite::fromJSON, simplifyVector = FALSE)
  expect_true(all(vapply(r, `[[`, TRUE, "ok")))
  expect_equal(unlist(r[[1]]$result$level2_from_level1), setdiff(names(h2), "id"))
  expect_equal(r[[1]]$result$level2$n, 160)
  expect_equal(r[[2]]$result$deviance, r[[4]]$result$deviance)
  expect_null(r[[3]]$result$level2_from_level1)
})

test_that("a cross-classified model's command file reads back as the app's model", {
  inp <- function(...) textConnection(vapply(list(...), function(x) as.character(jsonlite::toJSON(x, auto_unbox = TRUE)), ""))
  m <- list(outcome = "x", level1 = list(), equations = list(list(coef = "intercept", row = list(), col = list(), row_random = TRUE, col_random = TRUE)),
            estimation = list(method = "ML"))
  out <- textConnection("o2", "w", local = TRUE)
  serve(inp(list(cmd = "load_example", id = 1, example = "hcm2"), list(cmd = "write_command", id = 2, data = "data", model = m)), out)
  close(out)
  r <- lapply(o2, jsonlite::fromJSON, simplifyVector = FALSE)
  out <- textConnection("o3", "w", local = TRUE)
  serve(inp(list(cmd = "load_example", id = 1, example = "hcm2"), list(cmd = "read_command", id = 2, data = "data", text = r[[2]]$result$text)), out)
  close(out)
  expect_false(grepl("\\{\\}", o3[2]))
  back <- jsonlite::fromJSON(o3[2], simplifyVector = FALSE)$result$model
  expect_equal(back$equations[[1]]$coef, "intercept"); expect_true(back$equations[[1]]$row_random)
})

test_that("Excel .xlsx files: the first sheet's used area, as the built-in engine reads it", {
  for (f in c("tricky.xlsx", "tricky_lo.xlsx")) {   # inline strings (openpyxl); shared strings and cached formulas (LibreOffice)
    d <- .read_any(test_path("xlsx", f))
    expect_equal(names(d), c("id", "Math.Ach", "grp....x.", "flag", "when", "X2019", "calc"))
    expect_equal(nrow(d), 7)                         # rows 4-7, 9, 10 and 20 (a stray cell right of the names)
    expect_equal(d$id, c(1, 1, 2, 2, 3, 4, NA))
    expect_equal(d$Math.Ach[1:3], c(12.25, NA, 3))   # "." is missing
    expect_equal(d$grp....x.[c(2, 3, 5, 6)], c("b \"q\"", "spaced", "ünïcødé", "rich text"))
    expect_equal(d$flag[1:4], c(1L, 0L, NA, 1L))     # TRUE/FALSE as 1/0; #N/A missing
    expect_equal(d$when[c(1, 4)], c(43845, 43845.5)) # dates as Excel's day numbers
    expect_equal(d$X2019[3], 1e-7)
  }
  expect_equal(.read_any(test_path("xlsx", "tricky_lo.xlsx"))$calc[1:2], c(24.5, 0))
  expect_true(all(is.na(.read_any(test_path("xlsx", "tricky.xlsx"))$calc)))  # formulas never calculated
  f <- tempfile(fileext = ".xls"); writeLines("x", f)
  expect_error(.read_any(f), "save the sheet as .xlsx")
})

test_that("multiple-membership data say why they have no MDM file", {
  inp <- function(...) textConnection(vapply(list(...), function(x) as.character(jsonlite::toJSON(x, auto_unbox = TRUE)), ""))
  out <- textConnection("o4", "w", local = TRUE)
  serve(inp(list(cmd = "load_example", id = 1, example = "mm"), list(cmd = "save_mdm", id = 2, data = "data")), out)
  close(out)
  r <- jsonlite::fromJSON(o4[2], simplifyVector = FALSE)
  expect_false(r$ok); expect_match(r$error, "multiple-membership data have no HLM MDM file")
})
