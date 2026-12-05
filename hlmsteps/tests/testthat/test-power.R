# Power and MDES (design_power(), Dec 4, 2026): the Optimal Design manual's worked examples
# (Spybrook et al., 2011), to the precision of its graphs, and the formulas by simulation.

test_that("Optimal Design's examples", {
  expect_equal(design_power("single", delta = 0.25, power = 0.8)$N, 505)                 # "about 504"
  expect_equal(design_power("mst", n = 20, sd2 = 0.01, B = 0.3, delta = 0.25, power = 0.8)$J, 21)
  expect_equal(design_power("mst", n = 20, sd2 = 0.01, B = 0.3, R2 = 0.5, delta = 0.25, power = 0.8)$J, 13)
  expect_equal(round(design_power("mst", J = 20, n = 20, sd2 = 0.01, B = 0.3, power = 0.8)$delta, 2), 0.26)
  expect_equal(round(design_power("mst", J = 20, n = 20, sd2 = 0.01, B = 0.3, R2 = 0.5, power = 0.8)$delta, 2), 0.19)
  expect_equal(design_power("growth", occasions = 6, duration = 5, tau = 0.1, sigma2 = 1, delta = 0.25, power = 0.8)$N, 792)  # "about 790"
  expect_equal(design_power("crt2", n = 20, rho = 0.2, R2 = 0.49, delta = 0.25, power = 0.8)$J, 74)
  expect_equal(round(design_power("crt2", J = 60, n = 20, rho = 0.2, power = 0.8)$delta, 2), 0.36)
  expect_equal(round(design_power("crt2", J = 60, n = 20, rho = 0.2, R2 = 0.49, power = 0.8)$delta, 2), 0.28)
  expect_equal(design_power("crt3", J = 12, n = 20, rho2 = 0.07, rho3 = 0.13, delta = 0.25, power = 0.8)$K, 72)
  expect_equal(design_power("crt3", J = 12, n = 20, rho2 = 0.07, rho3 = 0.13, R2 = 0.49, delta = 0.25, power = 0.8)$K, 40)
  expect_equal(design_power("mscrt", J = 10, n = 200, rho = 0.25, B = 0.4, sd2 = 0.01, R2 = 0.49, delta = 0.25, power = 0.8)$K, 8)
  expect_equal(design_power("crt3b", n = 25, J = 6, phi_c = 0.6, phi_e = 0.75, tau_range = c(0.2, 0.8), share = 0.33, power = 0.8)$K, 28)
})

test_that("solving for each unknown is consistent", {
  x <- design_power("crt2", J = 40, n = 15, rho = 0.1, delta = 0.3)
  expect_equal(design_power("crt2", J = 40, n = 15, rho = 0.1, power = x$power)$delta, 0.3, tolerance = 1e-8)
  expect_equal(x$mdes, design_power("crt2", J = 40, n = 15, rho = 0.1, power = 0.8)$delta, tolerance = 1e-10)
  y <- design_power("crt2", n = 15, rho = 0.1, delta = 0.3, power = 0.8)
  expect_gte(y$power, 0.8)
  expect_lt(design_power("crt2", J = y$J - 1, n = 15, rho = 0.1, delta = 0.3)$power, 0.8)
  expect_equal(nrow(power_curve(x, "J", c(20, 40, 60))), 3)
  expect_equal(power_curve(x, "J", 40)$power, x$power)
  expect_error(design_power("crt2", J = 40, n = 15, delta = 0.3), "give rho")
  expect_error(design_power("crt2", n = 15, rho = 0.1, delta = 0.3), "unknown now: power, J")
})

test_that("the formulas agree with simulation", {
  set.seed(11); R <- 3000
  J <- 30; n <- 20; rho <- 0.15; d <- 0.35
  rej <- replicate(R, { tr <- rep(0:1, each = J / 2); m <- d * tr + rnorm(J, 0, sqrt(rho)) + rnorm(J, 0, sqrt((1 - rho) / n))
    t.test(m[tr == 1], m[tr == 0], var.equal = TRUE)$p.value < 0.05 })
  expect_equal(mean(rej), design_power("crt2", J = J, n = n, rho = rho, delta = d)$power, tolerance = 0.03)
  J <- 15; n <- 16; sd2 <- 0.05; B <- 0.2
  rej <- replicate(R, t.test(0.3 + rnorm(J, 0, sqrt(sd2)) + rnorm(J, 0, sqrt((1 - B) * 4 / n)))$p.value < 0.05)
  expect_equal(mean(rej), design_power("mst", J = J, n = n, sd2 = sd2, B = B, delta = 0.3)$power, tolerance = 0.03)
})

test_that("serve() answers power requests", {
  out <- tempfile(); inp <- tempfile()
  writeLines(jsonlite::toJSON(list(id = 1, cmd = "power", design = "crt2", params = list(n = 20, rho = 0.2), delta = 0.25, power = 0.8,
                                   curve = list(vary = "J", values = c(40, 80, 120))), auto_unbox = TRUE), inp)
  serve(file(inp), file(out, "w"))
  r <- jsonlite::fromJSON(readLines(out)[1])
  expect_true(r$ok); expect_equal(r$result$J, 123); expect_length(r$result$curve$power, 3)
  expect_true(any(grepl("Power = ", r$result$text)))
})

test_that("type S and M errors match Gelman and Carlin (2014) and a simulation", {
  r <- hlmsteps:::.pw_retro(2, 8.1, Inf, 0.05)
  expect_equal(unname(round(r, 2)), c(0.24, 9.54))
  x <- design_power("crt2", J = 20, n = 20, rho = 0.2, delta = 0.25)
  set.seed(1); e <- x$delta + x$se * rt(1e6, x$df); sig <- abs(e) > qt(0.975, x$df) * x$se
  expect_equal(x$type_s, mean(e[sig] < 0), tolerance = 0.05)
  expect_equal(x$exaggeration, mean(abs(e[sig])) / x$delta, tolerance = 0.01)
  expect_lt(design_power("crt2", J = 200, n = 20, rho = 0.2, delta = 0.25)$exaggeration, 1.05)
})
