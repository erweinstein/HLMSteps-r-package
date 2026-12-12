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
  expect_error(propensity_weights(d, "size", "meanses"), "coded 0 and 1, or 0, 1, 2")
  expect_error(propensity_weights(d, "sector", "sector"), "can't be a covariate")
  expect_error(propensity_weights(d, "sector", "meanses", k = 30), "1 to 20")
  expect_error(propensity_weights(propensity_weights(d, "sector", "meanses"), "sector", "meanses"), "PS_LOGIT")
})

hsb_tri <- function() {
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  l1 <- read.csv(x("hsb1.csv")); l2 <- read.csv(x("hsb2.csv"))
  set.seed(42); m <- l2$meanses[match(l1$id, l2$id)]
  u <- cbind(0, 0.5 * l1$minority + 0.8 * m + rnorm(nrow(l1)), -0.3 * l1$female + 1.2 * m + rnorm(nrow(l1)))
  l1$tri <- max.col(u + matrix(-log(-log(runif(3 * nrow(l1)))), ncol = 3)) - 1
  hlm_data(l1, l2, id2 = "id")
}

test_that("a multivalued treatment gets Hong's (2012) MMW-S, as mmwsteps' mmws_multi()", {
  skip_if_not_installed("mmwsteps")
  d <- propensity_weights(hsb_tri(), "tri", c("minority", "female", "meanses"), k = 5)
  ps <- attr(d, "propensity")
  expect_equal(ps$variables, c("PS_LOGIT0", "PS_LOGIT1", "PS_LOGIT2", "PS_STRATUM", "PS_W"))
  dd <- d$l1; dd$meanses <- d$l2$meanses[match(dd$id, d$l2$id)]; dd$y <- dd$mathach
  m <- mmwsteps::mmws_multi(dd, "y", "tri", c("minority", "female", "meanses"), k = 5)
  expect_equal(d$l1$PS_W, m$weights, tolerance = 1e-10)
  expect_equal(unname(as.matrix(d$l1[, c("PS_LOGIT0", "PS_LOGIT1", "PS_LOGIT2")])), unname(m$score), tolerance = 1e-8)
  expect_equal(ps$coefficients$estimate, m$propensity$Coefficient, tolerance = 1e-8)
  expect_equal(ps$balance$after, m$covariate_balance$MaxDiffAfter, tolerance = 1e-10)
  # each group's weights add up to its size (n_s Pr(Z = z) summed over the strata)
  expect_equal(as.vector(tapply(d$l1$PS_W, d$l1$tri, sum)), as.vector(table(d$l1$tri)), tolerance = 1e-10)
  expect_error(propensity_weights(hsb_tri(), "tri", "minority", random = TRUE), "binary treatment")
  expect_error(propensity_weights(hsb_tri(), "tri", "minority", estimand = "ATT"), "for the ATE")
})

test_that("the two-stage design: strata and weights within groups, times a first-stage weight", {
  d <- hsb()
  d <- add_variable(d, 1, "hi", "ses > 0")
  d2 <- propensity_weights(d, "sector", "meanses", prefix = "SCH")
  d3 <- propensity_weights(d2, "hi", c("minority", "female"), within = "sector", times = "SCH_W", prefix = "KID")
  l1 <- d3$l1; sec <- d3$l2$sector[match(l1$id, d3$l2$id)]; sw <- d3$l2$SCH_W[match(l1$id, d3$l2$id)]
  for (g in 0:1) {
    i <- sec == g
    s1 <- hlmsteps:::.ps_strata(l1$KID_LOGIT[i], l1$hi[i], 5, "ATE")
    expect_equal(l1$KID_STRATUM[i], s1$st); expect_equal(l1$KID_W[i], s1$wt * sw[i], tolerance = 1e-12)
    # within each kind of school, the stage weights keep each treatment group's size
    expect_equal(as.vector(tapply(s1$wt, l1$hi[i], sum)), as.vector(table(l1$hi[i])), tolerance = 1e-10)
  }
  expect_true(any(grepl("Two-stage design", attr(d3, "propensity")$text)))
  expect_error(propensity_weights(d2, "sector", "meanses", within = "hi", prefix = "X"), "level-1 treatment")
})
