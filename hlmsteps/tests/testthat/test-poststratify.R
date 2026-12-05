x <- function(f) system.file("extdata", f, package = "hlmsteps")

test_that("poststratify() weights the cells' EB predictions up to each unit", {
  h1 <- read.csv(x("hsb1.csv")); h2 <- read.csv(x("hsb2.csv"))
  d <- hlm_data(h1, h2, id2 = "id")
  f <- run_model(hlm_model(d, "mathach") |> level1("female") |> level2("intercept", "sector", random = TRUE))
  cells <- aggregate(list(N = h1$mathach), list(id = h1$id, female = h1$female), length)
  cells <- rbind(cells, data.frame(id = 99999, female = c(0, 1), N = c(30, 70)))
  cells$sector <- h2$sector[match(cells$id, h2$id)]; cells$sector[cells$id == 99999] <- 0
  p <- poststratify(f, cells)
  r <- residuals(f)
  # a unit's estimate is its EB intercept plus its slope times its share of girls
  i <- match(1224, p$unit); j <- match(1224, r$L2ID); share <- with(cells[cells$id == 1224, ], sum(N * female) / sum(N))
  expect_equal(p$estimate[i], r$ECINTRCPT1[j] + share * r$ECFEMALE[j])
  # a unit with no one in the sample: the level-2 model's prediction
  k <- match(99999, p$unit)
  expect_false(p$sampled[k])
  expect_equal(p$estimate[k], unname(f$gamma[1] + 0.7 * f$gamma[3]))
  expect_true(all(p$lower < p$estimate & p$estimate < p$upper))
  expect_error(poststratify(f, cells, count = "pop"), "no column pop")
  g <- run_model(hlm_model(d, "mathach") |> level1("ses", center = "group") |> level2("intercept", random = TRUE))
  expect_error(poststratify(g, cells), "uncentered")
})
