# Simulated data for a three-way multiple-membership multiple-classification model, after
# Leckie's (2013, C13.6) example: students who may change secondary school, local authority (the
# LA of the school) and neighbourhood during secondary schooling, each weighted by the share of
# time spent there. Written Dec 6, 2026.
set.seed(20261206)
nla <- 12; nsch <- 60; nnb <- 150; n <- 2400
sch_la <- rep(seq_len(nla), each = nsch / nla)
schools <- data.frame(school = seq_len(nsch), la = sch_la, selective = rbinom(nsch, 1, 0.2))
las <- data.frame(la = seq_len(nla), urban = rbinom(nla, 1, 0.5))
nbhds <- data.frame(nbhd = seq_len(nnb), deprive = round(rnorm(nnb), 3))
u_sch <- rnorm(nsch, 0, sqrt(6)); u_la <- rnorm(nla, 0, sqrt(2)); u_nb <- rnorm(nnb, 0, sqrt(3))
st <- data.frame(student = seq_len(n), female = rbinom(n, 1, 0.5), ks2 = round(rnorm(n), 3))
s1 <- sample(nsch, n, TRUE); mv_s <- runif(n) < 0.13
s2 <- ifelse(mv_s, ifelse(runif(n) < 0.3, sample(nsch, n, TRUE), (s1 %% nsch) + 1), NA)   # (most moves are to a school in the same LA)
s2[!is.na(s2) & s2 == s1] <- NA
ws1 <- ifelse(is.na(s2), 1, round(runif(n, 0.2, 0.8), 2)); ws2 <- ifelse(is.na(s2), NA, 1 - ws1)
nb <- matrix(NA, n, 3); wn <- matrix(NA, n, 3); nb[, 1] <- sample(nnb, n, TRUE); k <- 1 + rbinom(n, 1, 0.22) + rbinom(n, 1, 0.05)
for (i in seq_len(n)) { m <- k[i]; if (m > 1) nb[i, 2:m] <- sample(setdiff(seq_len(nnb), nb[i, 1]), m - 1); w <- if (m == 1) 1 else round(prop.table(rgamma(m, 2)), 2); w[m] <- 1 - sum(w[-m]); wn[i, seq_len(m)] <- w }
la1 <- sch_la[s1]; la2 <- ifelse(is.na(s2), NA, sch_la[s2])
same <- !is.na(la2) & la2 == la1
wl1 <- ifelse(is.na(la2) | same, 1, ws1); wl2 <- ifelse(is.na(la2) | same, NA, ws2); la2[same] <- NA
eff <- ws1 * u_sch[s1] + ifelse(is.na(s2), 0, ws2 * u_sch[s2]) + wl1 * u_la[la1] + ifelse(is.na(la2), 0, wl2 * u_la[la2])
for (m in 1:3) eff <- eff + ifelse(is.na(nb[, m]), 0, wn[, m] * u_nb[pmax(nb[, m], 1)])
dep <- rowSums(wn * matrix(nbhds$deprive[pmax(nb, 1)], n), na.rm = TRUE)
st$score <- round(50 + 6 * st$ks2 + 1.5 * st$female - 1.2 * dep + eff + rnorm(n, 0, sqrt(40)), 2)
st$school1 <- s1; st$school2 <- s2; st$wsch1 <- ws1; st$wsch2 <- ws2
st$la1 <- la1; st$la2 <- la2; st$wla1 <- wl1; st$wla2 <- wl2
for (m in 1:3) { st[[paste0("nbhd", m)]] <- nb[, m]; st[[paste0("wnb", m)]] <- wn[, m] }
write.csv(st, "mmmc_students.csv", row.names = FALSE, na = "")
write.csv(schools[c("school", "selective")], "mmmc_schools.csv", row.names = FALSE)
write.csv(las, "mmmc_las.csv", row.names = FALSE)
write.csv(nbhds, "mmmc_neighbourhoods.csv", row.names = FALSE)
