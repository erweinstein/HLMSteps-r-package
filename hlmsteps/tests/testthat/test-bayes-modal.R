# Bayes modal (penalized ML) estimates of Chung et al. (2013, 2015): checked against
# a direct dense maximization of loglik + 1/2 log|T| (vocabulary-growth model,
# Nov 16, 2026: same optimum to 1e-6). Here: simulated data with a small slope
# variance (ML eigenvalues 0.47, 0.06).
test_that("bayes_modal keeps T off the boundary and maximizes the penalized likelihood", {
  set.seed(7); J <- 10; n <- 8; g <- rep(seq_len(J), each = n); x <- rnorm(J * n)
  y <- 2 + 0.5 * x + rnorm(J, sd = 1)[g] + rnorm(J * n, sd = 2)
  l1 <- data.frame(id = g, y = y, x = x); l2 <- data.frame(id = seq_len(J))
  s <- hlm_model(hlm_data(l1, l2, id2 = "id"), "y") |> level1("x") |> level2("intercept", random = TRUE) |> level2("x", random = TRUE)
  fm <- run_model(estimation(s, "ML")); fb <- run_model(estimation(s, bayes_modal = TRUE))
  expect_gt(min(eigen(fb$tau2)$values), 1e-3)
  expect_match(paste(capture.output(print(fb)), collapse = "\n"), "Bayes modal")
  X <- fb$build$X; Z <- fb$build$Z2
  pdev <- function(be, s2, Tm) { d <- 0
    for (j in seq_len(J)) { i <- g == j; V <- Z[i, ] %*% Tm %*% t(Z[i, ]) + diag(s2, n); e <- y[i] - X[i, ] %*% be
      d <- d + n * log(2 * pi) + as.numeric(determinant(V)$modulus) + sum(e * solve(V, e)) }
    d - as.numeric(determinant(Tm)$modulus) }
  at <- pdev(coef(fb), fb$sigma2, fb$tau2)
  set.seed(1)
  for (k in 1:20) { L <- t(chol(fb$tau2)); L[lower.tri(L, TRUE)] <- L[lower.tri(L, TRUE)] * exp(rnorm(3, 0, 0.05))
    expect_lt(at, pdev(coef(fb) + rnorm(2, 0, 0.05), fb$sigma2 * exp(rnorm(1, 0, 0.05)), tcrossprod(L)) + 1e-8) }
  # the printed deviance is the ordinary one, so it is at least the ML deviance
  expect_gte(deviance(fb), deviance(fm) - 1e-6)
  expect_error(estimation(s, method = "REML", bayes_modal = TRUE), "full ML")
})
