set.seed(1112)
R <- 30; C <- 25; n2 <- 420
rows <- data.frame(schid = 1:R, schpov = round(rnorm(R), 3)); cols <- data.frame(nid = 1:C, disadv = round(rnorm(C), 3))
b <- MASS::mvrnorm(R, c(0, 0), matrix(c(.10, -.01, -.01, .006), 2)); cc <- MASS::mvrnorm(C, c(0, 0), matrix(c(.05, .012, .012, .008), 2))
bd <- rnorm(R, 0, .08)
l2 <- list(); l1 <- list()
for (i in 1:n2) {
  j <- sample(R, 1); k <- if (runif(1) < .7) ((j - 1) %% C) + 1 else sample(C, 1)
  fem <- rbinom(1, 1, .5); blk <- rbinom(1, 1, .3)
  e <- MASS::mvrnorm(1, c(0, 0), matrix(c(.28, .08, .08, .035), 2))
  l2[[i]] <- data.frame(studid = i, schid = j, nid = k, female = fem, black = blk)
  nobs <- sample(2:5, 1); ages <- sort(sample(0:5, nobs)) - 1
  for (a in ages) l1[[length(l1) + 1]] <- data.frame(studid = i, age8 = a,
    math = round(2.3 - 0.4 * blk + 0.1 * rows$schpov[j] - 0.05 * cols$disadv[k] + b[j, 1] + cc[k, 1] + (bd[j]) * cols$disadv[k] + e[1] +
                 (0.9 - 0.1 * blk - 0.05 * cols$disadv[k] + b[j, 2] + cc[k, 2] + e[2]) * a + rnorm(1, 0, .4), 4))
}
d1 <- do.call(rbind, l1); d2 <- do.call(rbind, l2)
D <- "/root/wineprefix/drive_c/data/"
write.csv(d1, paste0(D, "hh1.txt"), row.names = FALSE, quote = FALSE); write.csv(d2, paste0(D, "hh2.txt"), row.names = FALSE, quote = FALSE)
write.csv(rows, paste0(D, "hhrow.txt"), row.names = FALSE, quote = FALSE); write.csv(cols, paste0(D, "hhcol.txt"), row.names = FALSE, quote = FALSE)
cat(nrow(d1), nrow(d2), "cells:", nrow(unique(d2[, 2:3])), "\n")
