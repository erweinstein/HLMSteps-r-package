set.seed(2026)
J <- 60; n <- 40
site <- rep(1:J, each = n)
a <- rnorm(J, 0, 1); b <- 0.4 + rnorm(J, 0, 0.3)          # site intercepts and effects of receipt
pc <- plogis(rnorm(J, 0.8, 0.8))                           # site compliance rates
Z <- unlist(lapply(1:J, function(j) sample(rep(0:1, n/2))))
X <- rnorm(J*n)
D <- ifelse(Z == 1, rbinom(J*n, 1, pc[site]), rbinom(J*n, 1, 0.05))
Y <- a[site] + b[site] * D + 0.3 * X + rnorm(J*n)
l1 <- data.frame(SITE = site, Z = Z, D = D, X = round(X, 4), Y = round(Y, 4))
l2 <- data.frame(SITE = 1:J, W = round(rnorm(J), 4))
foreign::write.dta(l1, "ms1.dta"); foreign::write.dta(l2, "ms2.dta")
write.csv(l1, "sim_multisite_l1.csv", row.names = FALSE); write.csv(l2, "sim_multisite_l2.csv", row.names = FALSE)
cat(mean(D[Z==1]), mean(D[Z==0]), "\n")
