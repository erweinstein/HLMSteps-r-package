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
  expect_error(add_variable(d, 1, "a", "median(ses)"), "may use")
  expect_error(add_variable(d, 1, "a", "size"), "no variable named size")
  expect_error(add_variable(d, 1, "SES", "ses"), "already a variable")
  expect_error(add_variable(d, 1, "a", "log(ses)"), "undefined")
  expect_error(add_variable(d, 3, "a", "ses"), "level must be 1 to 2")
  expect_error(add_variable(d, 1, "1a", "ses"), "start with a letter")
})

test_that("summaries of the level below give unit means, counts and SDs", {
  d <- add_variable(hsb(), 2, "mses", "mean(ses)")
  expect_equal(d$l2$mses, as.numeric(tapply(d$l1$ses, factor(d$l1$id, levels = d$l2$id), mean)))
  d <- add_variable(d, 2, "spread", "sd(mathach) + count(female) - sum(female)")
  g <- factor(d$l1$id, levels = d$l2$id)
  expect_equal(d$l2$spread, as.numeric(tapply(d$l1$mathach, g, sd) + tapply(1 - d$l1$female, g, sum)))
  expect_error(add_variable(d, 1, "z", "mean(ses)"), "level 2 or above")
  expect_error(add_variable(d, 2, "z", "mean(nope)"), "at the level below")
})

test_that("lag() takes earlier records within each unit of the level above", {
  d1 <- data.frame(id = c(1, 1, 1, 2, 2, 3), t = c(0, 1, 2, 0, 1, 0), y = c(5, 7, 8, 2, 4, 9))
  d <- hlm_data(d1, data.frame(id = 1:3, g = c(1, 0, 1)), id2 = "id")
  d <- add_variable(d, 1, "dy", "y - lag(y)")
  d <- add_variable(d, 1, "y2", "lag(y, 2)")
  expect_equal(d$l1$dy, c(NA, 2, 1, NA, 2, NA))
  expect_equal(d$l1$y2, c(NA, NA, 5, NA, NA, NA))
  expect_error(add_variable(d, 2, "z", "lag(g)"), "below the top level")
  expect_error(add_variable(d, 1, "z", "lag(y, 0)"), "whole number of 1 or more")
  expect_error(add_variable(d, 2, "z", "mean(lag(y))"), "may use")
})
