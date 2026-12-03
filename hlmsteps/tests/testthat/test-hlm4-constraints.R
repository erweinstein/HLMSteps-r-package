# Equality constraints on a four-level model's fixed effects (Dec 3, 2026). HLM4 8.2 itself
# ignores a constrain: line, so the check is the same model written with one shared
# predictor: delta0001 = delta1001 on SW and TIME*SW is one coefficient on SW*(1 + TIME).
x <- function(f) system.file("extdata", f, package = "hlmsteps")
r <- function(k) read.csv(x(paste0("sim4_l", k, ".csv")))

test_that("four-level constraints give the model with the shared predictor", {
  l1 <- r(1); l4 <- r(4); l1$swt <- l4$sw[match(l1$schid, l4$schid)] * (1 + l1$time)
  d <- hlm_data(l1, r(2), r(3), id2 = "stid", id3 = "clid", level4 = l4, id4 = "schid")
  b <- hlm_model(d, "y") |> level1("time") |> level2("intercept", "female", random = TRUE) |>
    level3("intercept", "intercept", "small", random = TRUE) |> level4("intercept/intercept/intercept", random = TRUE) |>
    level3("time", "intercept", "small")
  fa <- run_model(b |> level1("swt"))
  fc <- run_model(b |> level4("intercept/intercept/intercept", "sw", random = TRUE) |> level4("time/intercept/intercept", "sw") |>
                    constrain_fixed(c("0001", "1001")))
  expect_equal(unname(fc$gamma[c("0000", "0010", "0100", "1000", "1010", "0001", "1001")]),
               unname(fa$gamma[c("0000", "0010", "0100", "1000", "1010", "2000", "2000")]), tolerance = 1e-6)
  expect_equal(deviance(fc), deviance(fa), tolerance = 1e-8)
  expect_equal(unname(sqrt(diag(fc$vcov))[c("0001", "1001")]), rep(unname(sqrt(fa$vcov["2000", "2000"])), 2), tolerance = 1e-5)
  expect_equal(fc$npar, fa$npar)
  fe <- fixed_effects(fc)
  expect_equal(nrow(fe), 6); expect_true("δ0001 *" %in% fe$effect)
  expect_true(any(grepl("^constrain:0,1,0,0,0,1,0$", write_hlm_command(fc$spec))))
})

test_that("four-level constraints with a Bernoulli outcome (PQL)", {
  l1 <- r(1); l1$hi <- as.integer(l1$y > stats::median(l1$y))
  d <- hlm_data(l1, r(2), r(3), id2 = "stid", id3 = "clid", level4 = r(4), id4 = "schid")
  s <- hlm_model(d, "hi") |> outcome_distribution("bernoulli") |> level1("time") |> level2("intercept", "female", random = TRUE) |>
    level3("intercept", "intercept", "small", random = TRUE) |> level4("intercept/intercept/intercept", "sw", random = TRUE) |>
    level3("time", "intercept", "small") |> level4("time/intercept/intercept", "sw") |> constrain_fixed(c("0001", "1001"))
  f <- run_model(s)
  expect_equal(unname(f$gamma["0001"]), unname(f$gamma["1001"]))
  expect_equal(unname(f$gamma[c("0000", "0001", "1000")]), c(-2.863116, 0.090760, 1.287593), tolerance = 1e-5)
})

test_that("a four-level ordinal or multinomial model is refused, not fitted as normal", {
  l1 <- r(1); l1$yc <- findInterval(l1$y, stats::quantile(l1$y, c(1, 2) / 3))
  d <- hlm_data(l1, r(2), r(3), id2 = "stid", id3 = "clid", level4 = r(4), id4 = "schid")
  s <- hlm_model(d, "yc") |> outcome_distribution("ordinal", categories = 3) |> level1("time")
  expect_error(run_model(s), "two- and three-level")
})

test_that("a four-level non-normal model asks for PQL rather than getting it silently", {
  l1 <- r(1); l1$hi <- as.integer(l1$y > stats::median(l1$y))
  d <- hlm_data(l1, r(2), r(3), id2 = "stid", id3 = "clid", level4 = r(4), id4 = "schid")
  s <- hlm_model(d, "hi") |> outcome_distribution("bernoulli") |> level1("time") |> estimation(method = "AGQ")
  expect_error(run_model(s), "fitted by PQL")
})
