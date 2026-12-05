x <- function(f) system.file("extdata", f, package = "hlmsteps")
hsb <- function() hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")

test_that("level-2 propensity scores, strata and MMW-S weights follow Hong (2010)", {
  d <- propensity_weights(hsb(), "sector", c("meanses", "size", "himinty"))
  ps <- attr(d, "propensity")
  # the propensity model is glm's logistic regression
  g <- glm(sector ~ meanses + size + himinty, binomial, data = hsb()$l2)
  expect_equal(ps$coefficients$estimate, unname(coef(g)), tolerance = 1e-8)
  expect_equal(ps$coefficients$se, unname(sqrt(diag(vcov(g)))), tolerance = 1e-6)
  expect_equal(d$l2$PS_LOGIT, unname(predict(g)), tolerance = 1e-8)
  # 160 schools in 5 strata of 32; ATE weight = n_s Pr(Z = z) / n_zs
  expect_equal(ps$strata$n0 + ps$strata$n1, rep(32, 5))
  pz <- mean(d$l2$sector)
  expect_equal(ps$strata$w1, 32 * pz / ps$strata$n1)
  expect_equal(ps$strata$w0, 32 * (1 - pz) / ps$strata$n0)
  # the weights sum to the groups' sizes, and weighting improves balance
  expect_equal(sum(d$l2$PS_W[d$l2$sector == 1]), sum(d$l2$sector == 1))
  expect_true(all(abs(ps$balance$wstd[1:3]) < abs(ps$balance$std[1:3])))   # the score, MEANSES, SIZE
  expect_equal(d$l2vars[length(d$l2vars) - 2:0], c("PS_LOGIT", "PS_STRATUM", "PS_W"))
})

test_that("ATT weights, a level-1 treatment and the random-intercept model", {
  d <- propensity_weights(hsb(), "minority", c("ses", "female", "meanses"), k = 4, estimand = "ATT", prefix = "M")
  ps <- attr(d, "propensity")
  expect_true(all(d$l1$M_W[d$l1$minority == 1] == 1))
  # controls' ATT weights sum to the treated in strata with both groups, times Pr(Z = 0) / Pr(Z = 1)
  pz <- mean(d$l1$minority)
  expect_equal(sum(d$l1$M_W[d$l1$minority == 0]), sum(ps$strata$n1 * (ps$strata$n0 > 0)) * (1 - pz) / pz)
  r <- propensity_weights(hsb(), "female", c("ses", "minority"), random = TRUE, prefix = "F")
  pr <- attr(r, "propensity")
  expect_equal(pr$coefficients$name, c("INTRCPT", "SES", "MINORITY"))
  expect_match(pr$text[4], "random intercept")
  expect_equal(length(r$l1$F_LOGIT), 7185)
})

test_that("propensity_weights() refuses what it can't do", {
  d <- hsb()
  expect_error(propensity_weights(d, "sector", "ses"), "ses is at level 1")
  expect_error(propensity_weights(d, "sector", "meanses", random = TRUE), "level-1 treatment")
  expect_error(propensity_weights(d, "size", "meanses"), "coded 0 and 1")
  expect_error(propensity_weights(d, "sector", "sector"), "can't be a covariate")
  expect_error(propensity_weights(d, "sector", "meanses", k = 30), "1 to 20")
  expect_error(propensity_weights(propensity_weights(d, "sector", "meanses"), "sector", "meanses"), "PS_LOGIT")
})
