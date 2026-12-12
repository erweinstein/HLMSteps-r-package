# its_did(): difference in differences, event studies and interrupted time series, on the
# simulated school panel (inst/extdata/sim_its.R: 40 schools, 8 years, 20 adopt from year 5)
its_data <- function() {
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  hlm_data(read.csv(x("sim_its_l1.csv")), read.csv(x("sim_its_l2.csv")), id2 = "SCHOOL")
}
panel <- function() {
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  l1 <- read.csv(x("sim_its_l1.csv")); l2 <- read.csv(x("sim_its_l2.csv"))
  l1$ADOPT <- l2$ADOPT[match(l1$SCHOOL, l2$SCHOOL)]; l1$POST <- as.numeric(l1$YEAR >= 5); l1
}

test_that("the multilevel difference in differences is the two-way fixed-effects estimate on a balanced panel", {
  a <- its_did(its_data(), "MATH", "YEAR", "ADOPT", 5, "did")
  p <- panel(); f <- lm(MATH ~ factor(SCHOOL) + factor(YEAR) + I(ADOPT * POST), p)
  expect_equal(a$effects$coefficient, unname(coef(f)[length(coef(f))]), tolerance = 1e-6)
  # CR2 as robust_cr2() gives it
  r <- robust_cr2(a$fit); k <- nrow(r)
  expect_equal(a$effects$se, r$se[k], tolerance = 1e-10)
  expect_equal(sort(toupper(a$created)), sort(c("POST", paste0("P", 2:8))))
  expect_output(print(a), "Difference in differences")
})

test_that("the event study's coefficients are the treated-minus-comparison differences of the period means", {
  e <- its_did(its_data(), "MATH", "YEAR", "ADOPT", 5, "event")
  p <- panel(); dm <- tapply(p$MATH, list(p$YEAR, p$ADOPT), mean); d <- dm[, 2] - dm[, 1]
  # (a balanced panel: each period's difference minus the reference period's)
  expect_equal(e$effects$coefficient, unname(d[-4] - d[4]), tolerance = 1e-6)
  expect_equal(e$pretrend$df, 3)
  expect_true(!is.null(e$pretrend$htz))
  expect_error(its_did(its_data(), "MATH", "YEAR", "ADOPT", 5, "event", ref = -9), "reference period")
})

test_that("interrupted time series: comparative and single group", {
  i <- its_did(its_data(), "MATH", "YEAR", "ADOPT", 5, "its")
  expect_equal(nrow(i$effects), 3)
  g <- its_did(its_data(), "MATH", "YEAR", NULL, 5, "its", prefix = "G")
  expect_equal(toupper(g$created), c("GTIMEC", "GPOST", "GPTIME"))
  expect_error(its_did(its_data(), "MATH", "YEAR", NULL, 5, "did"), "treated units")
  expect_error(its_did(its_data(), "MATH", "YEAR", "ADOPT", 20, "did"), "before and from the start")
})
