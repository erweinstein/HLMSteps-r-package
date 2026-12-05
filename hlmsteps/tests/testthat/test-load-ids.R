x <- function(f) system.file("extdata", f, package = "hlmsteps")

test_that("the level-2 file may name the ID differently, with padded text IDs", {
  l1 <- read.csv(x("hsb1.csv")); l2 <- read.csv(x("hsb2.csv"))
  l2b <- l2; names(l2b)[names(l2b) == "id"] <- "L2ID"; l2b$L2ID <- sprintf("%-8s", l2b$L2ID)   # SPSS pads text
  a <- hlm_data(l1, l2, id2 = "id"); b <- hlm_data(l1, l2b, id2 = c("id", "L2ID"))
  expect_equal(nrow(b$l2), nrow(a$l2)); expect_equal(b$l2vars, a$l2vars)
  expect_equal(unname(as.matrix(b$l2[a$l2vars])), unname(as.matrix(a$l2[a$l2vars])))
  expect_error(hlm_data(l1, l2b, id2 = c("id", "nope")), "no column nope")
})

test_that("ID columns match case-insensitively and empty columns are left out", {
  l1 <- read.csv(x("hsb1.csv")); l2 <- read.csv(x("hsb2.csv"))
  names(l2)[names(l2) == "id"] <- "ID"; l1$VAR00001 <- NA_real_; l2$VAR00002 <- NA_real_
  d <- hlm_data(l1, l2, id2 = "id")
  expect_equal(nrow(d$l2), 160)
  expect_false("VAR00001" %in% d$l1vars); expect_false("VAR00002" %in% d$l2vars)
  expect_equal(d$empty, c("VAR00001", "VAR00002"))
  # the same file at both levels (one record per unit, as for the homicide data)
  h <- data.frame(ncid = 1:30, y = rpois(30, 3), x = rnorm(30))
  e <- hlm_data(h, h, id2 = "ncid")
  expect_equal(nrow(e$l2), 30)
})
