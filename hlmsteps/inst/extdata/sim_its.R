# A simulated comparative interrupted time series / difference in differences: a school's
# mean test score (MATH) in each of 8 years, for 40 schools, 20 of which adopt a program
# (ADOPT = 1) from year 5 on. Schools differ in level and slightly in trend; the program
# raises scores by 0.25 in its first year and 0.10 more each year after.
set.seed(2028)
J <- 40; years <- 1:8; start <- 5
adopt <- rep(0:1, each = J / 2); poverty <- round(rnorm(J, 50 + 8 * adopt, 12), 1)
a <- rnorm(J, 0, 0.5) - 0.01 * (poverty - 50); b <- rnorm(J, 0.05, 0.03)
yr <- rnorm(length(years), 0, 0.08)
l1 <- expand.grid(YEAR = years, SCHOOL = 1:J)[, c("SCHOOL", "YEAR")]
s <- l1$SCHOOL; t <- l1$YEAR; post <- as.numeric(t >= start)
l1$MATH <- round(a[s] + b[s] * (t - start) + yr[t] + adopt[s] * post * (0.25 + 0.10 * (t - start)) + rnorm(nrow(l1), 0, 0.15), 3)
l2 <- data.frame(SCHOOL = 1:J, ADOPT = adopt, POVERTY = poverty)
write.csv(l1, "sim_its_l1.csv", row.names = FALSE); write.csv(l2, "sim_its_l2.csv", row.names = FALSE)
