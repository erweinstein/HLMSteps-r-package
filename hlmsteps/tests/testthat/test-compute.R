x <- function(f) system.file("extdata", f, package = "hlmsteps")
hsb <- function() hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")

test_that("add_variable() computes with R's precedence and the level's variables", {
  d <- add_variable(hsb(), 1, "c2", "(SES - 0.5)^2")
  expect_equal(d$l1$c2, (d$l1$ses - 0.5)^2)
  d <- add_variable(d, 1, "neg", "-ses^2")          # ^ above unary minus, as in R
  expect_equal(d$l1$neg, -d$l1$ses^2)
  d <- add_variable(d, 2, "lsize", "log(size) / 2 + exp(0)")
  expect_equal(d$l2$lsize, log(d$l2$size) / 2 + 1)
  expect_true(all(c("c2", "neg") %in% d$l1vars)); expect_true("lsize" %in% d$l2vars)
})

test_that("add_variable() refuses what it can't compute", {
  d <- hsb()
  expect_error(add_variable(d, 1, "a", "ses +"), "can't be read")
  expect_error(add_variable(d, 1, "a", "mean(ses)"), "may use")
  expect_error(add_variable(d, 1, "a", "size"), "no variable named size")
  expect_error(add_variable(d, 1, "SES", "ses"), "already a variable")
  expect_error(add_variable(d, 1, "a", "log(ses)"), "undefined")
  expect_error(add_variable(d, 3, "a", "ses"), "level must be 1 to 2")
  expect_error(add_variable(d, 1, "1a", "ses"), "start with a letter")
})
