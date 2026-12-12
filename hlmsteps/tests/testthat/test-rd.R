# Regression discontinuity (rd_multilevel()), on the simulated double-dose data
# (inst/extdata/sim_rd.R: 60 schools, assigned when the pretest percentile is below 50).
rd_l1 <- function() { l1 <- read.csv(system.file("extdata", "sim_rd_l1.csv", package = "hlmsteps")); names(l1) <- tolower(names(l1)); l1 }
rd_data <- function() {
  l2 <- read.csv(system.file("extdata", "sim_rd_l2.csv", package = "hlmsteps")); names(l2) <- tolower(names(l2))
  hlm_data(rd_l1(), l2, id2 = "school")
}
cr1 <- function(f, cl) {
  X <- model.matrix(f); w <- if (is.null(f$weights)) rep(1, nrow(X)) else f$weights
  A <- solve(crossprod(X, w * X)); e <- resid(f); n <- nrow(X); k <- ncol(X)
  if (is.null(cl)) { S <- X * (w * e); fac <- n / (n - k) } else { J <- length(unique(cl)); S <- rowsum(X * (w * e), cl); fac <- J / (J - 1) * (n - 1) / (n - k) }
  fac * A %*% crossprod(S) %*% A
}

test_that("the pooled fuzzy RD matches lm with school dummies, CR1 SEs and 2SLS", {
  r <- rd_multilevel(rd_data(), "semesters", "pretest", cutoff = 50, treatment = "double", bandwidth = 20, order = 2)
  dd <- rd_l1(); dd$x <- dd$pretest - 50; dd <- dd[abs(dd$x) <= 20, ]; dd$z <- as.numeric(dd$x < 0)
  fm <- ~ factor(school) + z + x + I(z * x) + I(x^2) + I(z * x^2)
  fy <- lm(update(fm, semesters ~ .), dd); fd <- lm(update(fm, double ~ .), dd)
  expect_equal(r$pooled$estimate[1:2], unname(c(coef(fy)["z"], coef(fd)["z"])), tolerance = 1e-10)
  expect_equal(r$pooled$se[1:2], sqrt(c(cr1(fy, dd$school)["z", "z"], cr1(fd, dd$school)["z", "z"])), tolerance = 1e-10)
  # the CACE is the 2SLS estimate
  X <- model.matrix(fy); X[, "z"] <- fitted(fd); b <- solve(crossprod(X), crossprod(X, dd$semesters))
  expect_equal(r$pooled$estimate[3], b[which(colnames(X) == "z")], tolerance = 1e-10)
  expect_equal(r$n, nrow(dd)); expect_equal(r$pooled$df[1], 59)
  expect_output(print(r), "Complier average causal effect")
})

test_that("a sharp local-linear RD with triangular weights matches weighted lm (HC1)", {
  r <- rd_multilevel(rd_l1(), "semesters", "pretest", cutoff = 50, bandwidth = 10, order = 1, kernel = "triangular")
  dd <- rd_l1(); dd$x <- dd$pretest - 50; dd <- dd[abs(dd$x) <= 10, ]; dd$z <- as.numeric(dd$x < 0); dd$w <- 1 - abs(dd$x) / 10
  f <- lm(semesters ~ z * x, dd, weights = w)
  expect_equal(r$pooled$estimate, unname(coef(f)["z"]), tolerance = 1e-10)
  expect_equal(r$pooled$se, sqrt(cr1(f, NULL)["z", "z"]), tolerance = 1e-10)
  expect_equal(r$pooled$df, nrow(dd) - 4)
  expect_error(rd_multilevel(rd_l1(), "semesters", "pretest", cutoff = 50, kernel = "triangular"), "finite bandwidth")
})

test_that("the school-specific estimates, their summaries and Nomi et al.'s Eq. 3-4 match direct computation", {
  r <- rd_multilevel(rd_data(), "semesters", "pretest", cutoff = 50, treatment = "double", bandwidth = 20, order = 2, peer = "peers")
  dd <- rd_l1(); dd$x <- dd$pretest - 50; dd <- dd[abs(dd$x) <= 20, ]; dd$z <- as.numeric(dd$x < 0)
  fm <- ~ z + x + I(z * x) + I(x^2) + I(z * x^2)
  sp <- split(dd, factor(dd$school, levels = unique(dd$school)))
  one <- function(v) t(vapply(sp, function(s) { f <- lm(update(fm, as.formula(paste(v, "~ ."))), s); c(coef(f)["z"], sum(resid(f)^2), solve(crossprod(model.matrix(f)))["z", "z"]) }, numeric(3)))
  Y <- one("semesters"); D <- one("double"); P <- one("peers"); n <- vapply(sp, nrow, 0)
  s2 <- sum(Y[, 2]) / (sum(n) - 6 * length(n))
  s <- r$schools
  expect_equal(s$itt$b, unname(Y[, 1]), tolerance = 1e-9); expect_equal(s$itt$v, unname(s2 * Y[, 3]), tolerance = 1e-9)
  expect_equal(s$itt_est$table$estimate[1], mean(Y[, 1]), tolerance = 1e-10)
  expect_equal(s$itt_est$table$estimate[4], sum(n * Y[, 1]) / sum(n), tolerance = 1e-10)
  f <- lm(Y[, 1] ~ 0 + D[, 1]); expect_equal(s$cace["sites", 1], unname(coef(f)), tolerance = 1e-10)
  f3 <- lm(P[, 1] ~ 0 + D[, 1]); expect_equal(s$lambda["sites", 1], unname(coef(f3)), tolerance = 1e-10)
  f4 <- lm(Y[, 1] ~ 0 + D[, 1] + P[, 1]); e <- resid(f4); G <- cbind(D[, 1], P[, 1]); A <- solve(crossprod(G))
  expect_equal(s$eq4$sites[, 1], unname(coef(f4)), tolerance = 1e-9)
  expect_equal(s$eq4$sites[, 2], sqrt(diag(60 / 58 * A %*% crossprod(G * e) %*% A)), tolerance = 1e-9)
  f4w <- lm(Y[, 1] ~ 0 + D[, 1] + P[, 1], weights = n); expect_equal(s$eq4$persons[, 1], unname(coef(f4w)), tolerance = 1e-9)
  expect_output(print(r), "Eq. 3-4")
})

test_that("the checks: covariates and the density of the running variable", {
  r <- rd_multilevel(rd_data(), "semesters", "pretest", cutoff = 50, bandwidth = 20, order = 1, covariates = c("female", "lunch"))
  dd <- rd_l1(); dd$x <- dd$pretest - 50; dd <- dd[abs(dd$x) <= 20, ]; dd$z <- as.numeric(dd$x < 0)
  f <- lm(lunch ~ factor(school) + z * x, dd)
  expect_equal(r$covariates$estimate[2], unname(coef(f)["z"]), tolerance = 1e-10)
  dn <- r$density
  expect_equal(dn$width, 1); expect_equal(sum(dn$counts$n), nrow(dd))
  cnt <- table(factor(dd$pretest, levels = 30:70)); mid <- 30:70 - 50 + 0.5; zb <- as.numeric(mid < 0)
  fb <- lm(as.vector(cnt) ~ zb * mid)
  expect_equal(dn$jump, unname(coef(fb)["zb"]), tolerance = 1e-10)
  expect_output(print(r), "McCrary")
})

test_that("plot.hlm_rd() and the binned means", {
  r <- rd_multilevel(rd_data(), "semesters", "pretest", cutoff = 50, treatment = "double")
  expect_equal(sum(r$bins$n), r$n)
  pdf(NULL); on.exit(dev.off()); expect_silent(plot(r)); expect_silent(plot(r, "treatment"))
})

test_that("rd_multilevel() checks its arguments and skips schools without enough cases", {
  expect_error(rd_multilevel(rd_l1(), "semesters", "pretest", cutoff = 50, kernel = "epanechnikov"), "uniform or triangular")
  expect_error(rd_multilevel(rd_l1(), "semesters", "pretest", cutoff = 50, side = "left"), "below or above")
  expect_error(rd_multilevel(rd_l1(), "semesters", "pretest", cutoff = 0), "one side")
  r <- rd_multilevel(rd_data(), "semesters", "pretest", cutoff = 50, bandwidth = 3, order = 2)
  expect_lt(r$schools$J, 60); expect_equal(r$schools$J_all, 60)
  expect_null(r$density)   # too few bins on each side for a quadratic
})
