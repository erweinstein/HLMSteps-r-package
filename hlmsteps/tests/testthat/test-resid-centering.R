# Residual files write each level-2 and level-3 model variable as it is centered in the model,
# in the data's order, as HLM2 and HLM3 8.2 do (Dec 19, 2026). Values from HLM's own residual
# files: HSB (HLM2, SECTOR centered in one equation only, written centered) and EG (HLM3,
# FEMALE and SIZE grand-mean centered, LOWINC uncentered).

test_that("HLM2 residual files write level-2 variables centered and in the data's order", {
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  d <- hlm_data(utils::read.csv(x("hsb1.csv")), utils::read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "mathach") |> level1("ses", "group") |>
    level2("intercept", c("meanses", "sector"), center = c("grand", "none"), random = TRUE) |>
    level2("ses", "sector", center = "grand", random = TRUE)
  f <- suppressMessages(run_model(s))
  r2 <- residuals(f)
  expect_equal(tail(names(r2), 2), c("SECTOR", "MEANSES"))
  expect_equal(r2$SECTOR[1], -0.4375, tolerance = 1e-12)
  expect_equal(r2$MEANSES[1], -0.4278125, tolerance = 1e-7)
  expect_equal(r2$MEANSES[2], 0.1281875, tolerance = 1e-7)
  r1 <- residuals(f, level = 1)
  expect_equal(tail(names(r1), 2), c("SECTOR", "MEANSES"))
  expect_equal(r1$MEANSES[1], -0.4278125, tolerance = 1e-7)
})

test_that("HLM3 residual files write level-2 and level-3 variables centered as in the model", {
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  d <- hlm_data(utils::read.csv(x("eg1.csv.gz")), utils::read.csv(x("eg2.csv.gz")), utils::read.csv(x("eg3.csv")),
                id2 = "childid", id3 = "schoolid")
  s <- hlm_model(d, "math") |> level1("year") |> level2("intercept", "female", center = "grand", random = TRUE) |>
    level2("year", "female") |> level3("intercept", "intercept", "size", center = "grand", random = TRUE) |>
    level3("year", "intercept", "lowinc", random = TRUE) |> estimation(compat = TRUE)
  r <- residuals3(run_model(s))
  expect_equal(tail(names(r$level2), 3), c("FEMALE", "SIZE", "LOWINC"))
  expect_equal(r$level2$FEMALE[1:2], c(-0.5078442766, -0.5078442766), tolerance = 1e-9)
  expect_equal(r$level2$SIZE[1], -262.5333333, tolerance = 1e-9)
  expect_equal(r$level2$LOWINC[1], 40.3)
  expect_equal(r$level3$SIZE[1:2], c(-262.5333333, -140.5333333), tolerance = 1e-9)
  expect_equal(r$level3$LOWINC[1:2], c(40.3, 83.1))
  # group-mean centering of a level-2 variable: around its level-3 unit's mean
  g <- hlm_model(d, "math") |> level1("year") |> level2("intercept", "female", center = "group", random = TRUE) |>
    level3("intercept", "intercept", random = TRUE) |> level3("year", "intercept")
  rg <- residuals3(run_model(g))$level2
  expect_equal(stats::ave(rg$FEMALE, rg$L3ID), rep(0, nrow(rg)), tolerance = 1e-12)
})

test_that("HLMHCM residual files write grand-mean centered variables centered", {
  # HLMHCM 8.2 (Dec 21, 2026, simulated data): AGE8 (level 1) and FEMALE and BLACK
  # (level 2, centered over the level-2 units) are written centered. HCM2 does the same
  # with a level-1 predictor; HLM4 and HMLM2 write their variables as they are.
  x <- function(f) utils::read.csv(system.file("extdata", f, package = "hlmsteps"))
  d <- hlm_data_crossed(x("sim_hlmhcm_l1.csv"), x("sim_hlmhcm_rows.csv"), x("sim_hlmhcm_cols.csv"), row_id = "schid", col_id = "nid",
                        level2 = x("sim_hlmhcm_l2.csv"), id2 = "studid")
  s <- hlm_model_crossed(d, "math") |> level1_crossed("age8", center = "grand") |>
    level2_within("intercept", c("black", "female"), center = "grand", random = TRUE) |>
    level2_crossed("intercept", row_predictors = "schpov", col_predictors = "disadv", row_random = TRUE, col_random = TRUE, l2coef = "intercept")
  f <- run_crossed(s)
  r1 <- residuals(f, level = "level1"); r2 <- residuals(f, level = "level2")
  expect_equal(r1$AGE8[1:2], c(-1.464161, -0.4641614), tolerance = 1e-6)
  expect_equal(r2$FEMALE[1:2], c(-0.4880952, 0.5119048), tolerance = 1e-6)
  expect_equal(r2$BLACK[1:2], c(-0.3, -0.3), tolerance = 1e-9)
  expect_equal(r1$FEMALE[1], -0.4880952, tolerance = 1e-6)
})
