# Compute's comparisons and others(), and select_cases()
x <- function(f) system.file("extdata", f, package = "hlmsteps")
hsb <- function() hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")

test_that("comparisons give 1 or 0 and combine with & | !", {
  d <- add_variable(hsb(), 1, "hi", "ses > 0 & minority == 0")
  expect_equal(d$l1$hi, as.numeric(d$l1$ses > 0 & d$l1$minority == 0))
  d <- add_variable(d, 1, "q", "!(female == 1) | ses <= -1")
  expect_equal(d$l1$q, as.numeric(!(d$l1$female == 1) | d$l1$ses <= -1))
  d <- add_variable(d, 1, "r", "2 * !female == 1 + (ses != 0)")
  expect_equal(d$l1$r, 2 * !(d$l1$female == 1 + (d$l1$ses != 0)))
  expect_error(add_variable(d, 1, "z", "ses && female"), "comparisons")
  expect_error(add_variable(d, 1, "z", "ses < 1 < 2"), "can't be read")
})

test_that("others() is the mean over the other records of the unit (the peers' treatment)", {
  d <- add_variable(hsb(), 1, "hi", "ses > 0")
  d <- add_variable(d, 1, "peers", "others(hi)")
  l <- d$l1; s <- ave(l$hi, l$id, FUN = sum); n <- ave(l$hi, l$id, FUN = length)
  expect_equal(d$l1$peers, (s - l$hi) / (n - 1))
  expect_error(add_variable(d, 2, "z", "others(size)"), "below the top level")
  # missing values are left out of the peers' mean
  d$l1$hi[1:3] <- NA
  d <- add_variable(d, 1, "p2", "others(hi)")
  i <- which(d$l1$id == d$l1$id[1])
  expect_equal(d$l1$p2[i[1]], mean(d$l1$hi[i][-(1:3)]))
  expect_equal(d$l1$p2[i[5]], mean(d$l1$hi[i][-c(1:3, 5)]))
})

test_that("select_cases() keeps the records and units that meet a condition", {
  d <- select_cases(hsb(), 1, "ses > 0 & minority == 1")
  h <- hsb(); keep <- h$l1$ses > 0 & h$l1$minority == 1
  expect_equal(nrow(d$l1), sum(keep)); expect_equal(nrow(d$l2), length(unique(h$l1$id[keep])))
  expect_equal(d$selected[[1]]$after, c(sum(keep), length(unique(h$l1$id[keep]))))
  d2 <- select_cases(d, 2, "sector == 1")
  expect_true(all(d2$l2$sector == 1)); expect_true(all(d2$l1$id %in% d2$l2$id))
  f <- run_model(hlm_spec_from_list(list(outcome = "mathach", level1 = list(list(var = "ses", center = "group")),
                                          level2 = list(list(coef = "intercept", predictors = list(), random = TRUE),
                                                        list(coef = "ses", predictors = list(), random = FALSE))), d2))
  expect_equal(nrow(residuals_level1(f)), nrow(d2$l1))
  expect_error(select_cases(hsb(), 1, "ses > 100"), "no records")
  eg <- hlm_data(read.csv(x("eg1.csv.gz")), read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  e3 <- select_cases(eg, 3, "lowinc > 80")
  expect_true(all(e3$l3$lowinc > 80)); expect_true(all(e3$l2$schoolid %in% e3$l3$schoolid)); expect_true(all(e3$l1$childid %in% e3$l2$childid))
})
