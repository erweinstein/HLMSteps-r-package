# A simulated regression discontinuity in the spirit of Nomi, Raudenbush & Smith (2021): ninth
# graders in 60 schools, assigned to double-dose algebra when their eighth-grade math percentile
# (pretest) is below 50. Compliance (gamma_j) and the change in classroom peers' skill per complier
# (lambda_j) vary across schools; the outcome (semesters of college) depends on the double dose
# (delta_1 = 0.5) and on the peers' skill (delta_2 = 0.03 per percentile point).
set.seed(2027)
J <- 60; n <- sample(60:200, J, TRUE); school <- rep(1:J, n); N <- sum(n)
mu <- rnorm(J, 0, 10); a <- rnorm(J, 0, 0.8)
pretest <- pmin(99, pmax(1, round(50 + mu[school] + rnorm(N, 0, 22))))
x <- pretest - 50; Z <- as.numeric(x < 0)
gam <- runif(J, 0.15, 0.95); lam <- rnorm(J, -12, 6)
D <- ifelse(Z == 1, rbinom(N, 1, gam[school]), rbinom(N, 1, 0.03))
peers <- round(50 + 0.35 * x + lam[school] * D + rnorm(N, 0, 6), 2)
Y <- round(2 + a[school] + 0.04 * x + 0.5 * D + 0.03 * (peers - 50 - 0.35 * x) + rnorm(N, 0, 1.5), 3)
female <- rbinom(N, 1, 0.5); lunch <- rbinom(N, 1, plogis(-0.02 * x))
l1 <- data.frame(SCHOOL = school, PRETEST = pretest, DOUBLE = D, PEERS = peers, SEMESTERS = Y, FEMALE = female, LUNCH = lunch)
l2 <- data.frame(SCHOOL = 1:J, SIZE = n)
write.csv(l1, "sim_rd_l1.csv", row.names = FALSE); write.csv(l2, "sim_rd_l2.csv", row.names = FALSE)
