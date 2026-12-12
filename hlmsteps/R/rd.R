#' Regression discontinuity in a multilevel setting
#'
#' A sharp or fuzzy regression discontinuity design with students in schools, as in Nomi,
#' Raudenbush & Smith (2021): assignment Z_ij = 1 when the running variable is below (or above)
#' the cut-off, x_ij the running variable minus the cut-off, a polynomial in x_ij of the chosen
#' order on each side of the cut-off, and the cases within the bandwidth.
#'
#' Level 1: Y_ij = alpha_j + beta_j Z_ij + sum_k (pi_kj x_ij^k + pi*_kj Z_ij x_ij^k) + e_ij
#'
#' Level 2: beta_j = beta + u_j
#'
#' Combined: Y_ij = alpha_j + beta Z_ij + sum_k (pi_kj x_ij^k + pi*_kj Z_ij x_ij^k) + u_j Z_ij + e_ij
#'
#' The pooled analysis holds the polynomial's coefficients equal across schools and the school
#' intercepts alpha_j fixed (no schools: one intercept), with SEs robust to clustering in schools
#' (CR1). It gives the ITT effect beta (the discontinuity in Y), the first stage gamma (the
#' discontinuity in the treatment received D, the compliance) and the complier average causal
#' effect delta = beta / gamma, with its delta-method SE (a sharp design has gamma = 1). The
#' school-specific analysis fits the same model within each school that has cases on both sides
#' of the cut-off, and summarizes the schools' estimates as [multisite_itt()] does: the four
#' estimators of the average and the variance across schools (Raudenbush & Schwartz, 2020); the
#' regression of the schools' ITT effects on their compliance with no intercept, delta = sum
#' gamma_j beta_j / sum gamma_j^2; and, given a peer variable (such as the mean pretest of a
#' student's classmates), its discontinuity theta_j in each school, with Nomi et al.'s
#' theta_j = gamma_j lambda_j (their Eq. 3) and beta_j = gamma_j delta_1j + theta_j delta_2j (Eq. 4)
#' fitted across schools with no intercept.
#'
#' The checks: the discontinuity in each covariate (none expected), and the discontinuity in the
#' density of the running variable at the cut-off, from the counts in bins on each side fitted with
#' the same polynomial (a simple version of McCrary's, 2008, test).
#' @param data two-level `hlm_data` (students in schools), or a data frame.
#' @param outcome,running level-1 variable names: the outcome and the running variable.
#' @param cutoff the cut-off on the running variable.
#' @param treatment the treatment received, for a fuzzy design; `NULL` for a sharp design.
#' @param side `"below"`: assigned to treatment when the running variable is below the cut-off;
#'   `"above"`: at or above it.
#' @param bandwidth half-width of the window around the cut-off (`Inf`: all the data).
#' @param order the polynomial's order on each side (1 local linear, 2 piecewise quadratic).
#' @param kernel `"uniform"`, or `"triangular"` (weights 1 - |x| / bandwidth; finite bandwidth).
#' @param site for a data frame, the name of the school ID (or `NULL`).
#' @param peer a level-1 peer variable for Nomi et al.'s Eq. 3-4, or `NULL`.
#' @param covariates level-1 covariates to check for discontinuities.
#' @param bins the number of bins on each side for the plot and the density check.
#' @return an object of class `hlm_rd`; `$bins` and `$curve` hold the plot's points and fitted
#'   curves ([plot.hlm_rd()]).
#' @references Nomi, T., Raudenbush, S. W., & Smith, J. J. (2021). Effects of double-dose algebra
#'   on college persistence and degree attainment. *Proceedings of the National Academy of
#'   Sciences, 118*(27), e2019030118. \doi{10.1073/pnas.2019030118}
#'
#'   Raudenbush, S. W., & Schwartz, D. (2020). Randomized experiments in education, with
#'   implications for multilevel causal inference. *Annual Review of Statistics and Its
#'   Application, 7*, 177-208. \doi{10.1146/annurev-statistics-031219-041205}
#'
#'   McCrary, J. (2008). Manipulation of the running variable in the regression discontinuity
#'   design: A density test. *Journal of Econometrics, 142*(2), 698-714.
#'   \doi{10.1016/j.jeconom.2007.05.005}
#' @export
rd_multilevel <- function(data, outcome, running, cutoff = 0, treatment = NULL, side = c("below", "above"),
                          bandwidth = Inf, order = 2, kernel = c("uniform", "triangular"), site = NULL,
                          peer = NULL, covariates = NULL, bins = 20) {
  if (length(side) == 1 && !side %in% c("below", "above")) stop("side must be below or above")
  if (length(kernel) == 1 && !kernel %in% c("uniform", "triangular")) stop("kernel must be uniform or triangular")
  side <- match.arg(side); kernel <- match.arg(kernel)
  order <- as.integer(order); if (is.na(order) || order < 0 || order > 4) stop("order must be 0 to 4")
  if (!is.numeric(bandwidth) || length(bandwidth) != 1 || is.na(bandwidth) || bandwidth <= 0) stop("bandwidth must be a positive number (Inf for all the data)")
  if (kernel == "triangular" && !is.finite(bandwidth)) stop("the triangular kernel needs a finite bandwidth")
  if (inherits(data, "hlm_data")) {
    if (!identical(data$levels, 2)) stop("rd_multilevel() needs two-level data (students in schools)")
    df <- data$l1; site <- data$id2
  } else df <- as.data.frame(data)
  vars <- c(outcome, running, treatment, peer)
  miss <- setdiff(c(vars, covariates, site), names(df)); if (length(miss)) stop("not level-1 variables: ", paste(miss, collapse = ", "))
  df <- df[stats::complete.cases(df[, vars, drop = FALSE]), , drop = FALSE]
  x <- df[[running]] - cutoff
  keep <- abs(x) <= bandwidth; df <- df[keep, , drop = FALSE]; x <- x[keep]
  z <- as.numeric(if (side == "below") x < 0 else x >= 0)
  if (length(unique(z)) < 2) stop("no cases on one side of the cut-off within the bandwidth")
  w <- if (kernel == "triangular") 1 - abs(x) / bandwidth else rep(1, length(x))
  g <- if (is.null(site)) rep(1L, length(x)) else match(df[[site]], unique(df[[site]]))
  X <- .rd_X(x, z, order)
  ys <- list(Y = df[[outcome]]); if (!is.null(treatment)) ys$D <- df[[treatment]]; if (!is.null(peer)) ys$P <- df[[peer]]
  pooled <- .rd_pooled(ys, X, w, g, clusters = !is.null(site))
  fit <- pooled$b; V <- pooled$V
  est <- data.frame(name = character(), estimate = numeric(), se = numeric())
  est[1, ] <- list("ITT effect on the outcome (beta)", fit$Y, sqrt(V["Y", "Y"]))
  if (!is.null(treatment)) {
    b <- fit$Y; gm <- fit$D; d <- b / gm
    vd <- (V["Y", "Y"] - 2 * d * V["Y", "D"] + d^2 * V["D", "D"]) / gm^2
    est[2, ] <- list("First stage: effect on treatment received (gamma)", gm, sqrt(V["D", "D"]))
    est[3, ] <- list("Complier average causal effect (delta = beta / gamma)", d, sqrt(vd))
  }
  if (!is.null(peer)) est[nrow(est) + 1, ] <- list("Change in the peer variable (theta)", fit$P, sqrt(V["P", "P"]))
  dfree <- if (is.null(site)) pooled$n - ncol(X) - 1 else max(g) - 1
  est$df <- dfree; est$p <- 2 * stats::pt(-abs(est$estimate / est$se), dfree)
  out <- list(outcome = outcome, running = running, cutoff = cutoff, treatment = treatment, side = side,
              bandwidth = bandwidth, order = order, kernel = kernel, site = site, peer = peer,
              n = length(x), n_assigned = sum(z), J = max(g), pooled = est)
  if (!is.null(site)) out$schools <- .rd_schools(ys, x, z, X, w, g, order)
  if (length(covariates)) {
    cv <- do.call(rbind, lapply(covariates, function(v) {
      ok <- !is.na(df[[v]])
      if (sum(ok & z == 1) < ncol(X) || sum(ok & z == 0) < ncol(X)) return(data.frame(covariate = v, estimate = NA, se = NA, p = NA))
      gk <- match(g[ok], unique(g[ok]))
      r <- .rd_pooled(list(C = df[[v]][ok]), X[ok, , drop = FALSE], w[ok], gk, clusters = !is.null(site))
      dfc <- if (is.null(site)) r$n - ncol(X) - 1 else length(unique(g[ok])) - 1
      data.frame(covariate = v, estimate = r$b$C, se = sqrt(r$V[1, 1]), p = 2 * stats::pt(-abs(r$b$C / sqrt(r$V[1, 1])), dfc))
    }))
    out$covariates <- cv
  }
  out$density <- .rd_density(x, side == "below", order, bandwidth, bins)
  pl <- .rd_bins(x, ys$Y, if (!is.null(treatment)) ys$D, z, bins)
  out$bins <- pl
  out$curve <- .rd_curve(pooled, X, x, z, order, cutoff, ys)
  out$bins$x <- out$bins$x + cutoff
  structure(out, class = "hlm_rd")
}

# the design: assignment, then x^k and Z x^k (k = 1..order)
.rd_X <- function(x, z, order) {
  X <- cbind(z = z)
  for (k in seq_len(order)) X <- cbind(X, x^k, z * x^k)
  colnames(X) <- c("z", if (order) paste0(rep(c("x", "zx"), order), rep(seq_len(order), each = 2)))
  X
}

# Weighted least squares with the schools' intercepts swept out (or one intercept), every
# outcome in ys on the same design; CR1 covariance of the assignment coefficients across
# outcomes, clustered by school (by case with one school: HC1).
.rd_pooled <- function(ys, X, w, g, clusters) {
  J <- max(g); f <- factor(g, levels = seq_len(J))
  sw <- as.vector(tapply(w, f, sum))
  dm <- function(v) { m <- as.vector(tapply(w * v, f, sum)) / sw; v - m[g] }
  Xc <- apply(X, 2, dm); if (!is.matrix(Xc)) Xc <- matrix(Xc, ncol = ncol(X))
  XtWX <- crossprod(Xc, w * Xc); A <- solve(XtWX)
  n <- length(w); k <- ncol(X) + J
  E <- sapply(ys, function(y) { yc <- dm(y); b <- A %*% crossprod(Xc, w * yc); as.vector(yc - Xc %*% b) })
  if (!is.matrix(E)) E <- matrix(E, ncol = length(ys))
  B <- sapply(ys, function(y) as.vector(A %*% crossprod(Xc, w * dm(y)))[1])
  a1 <- A[1, ]
  # score of the assignment coefficient for each case: a1' x_i w_i e_i
  s <- as.vector(Xc %*% a1) * w
  S <- s * E
  if (clusters) { S <- rowsum(S, g, reorder = FALSE); cfac <- J / (J - 1) * (n - 1) / (n - k) }
  else cfac <- n / (n - k)
  V <- cfac * crossprod(S); dimnames(V) <- list(names(ys), names(ys))
  list(b = as.list(stats::setNames(B, names(ys))), V = V, n = n, A = A, Xc = Xc, coef = lapply(ys, function(y) as.vector(A %*% crossprod(Xc, w * dm(y)))),
       ymean = lapply(ys, function(y) sum(w * y) / sum(w)), xmean = colSums(w * X) / sum(w))
}

# Each school's own fit (enough cases and distinct values of x on each side), the
# residual variance pooled over schools; then the summaries across schools.
.rd_schools <- function(ys, x, z, X, w, g, order) {
  J <- max(g); p <- ncol(X) + 1; need <- order + 1
  res <- lapply(seq_len(J), function(j) {
    k <- which(g == j)
    # each side: more cases than coefficients, and enough distinct values of x (with weight)
    for (s in 0:1) { ks <- k[z[k] == s]; if (length(ks) <= need || length(unique(x[ks][w[ks] > 0])) < need) return(NULL) }
    Xj <- cbind(1, X[k, , drop = FALSE]); wj <- w[k]
    A <- solve(crossprod(Xj, wj * Xj))
    lapply(ys, function(y) { b <- A %*% crossprod(Xj, wj * y[k]); list(b = b[2], a = A[2, 2], rss = sum(wj * (y[k] - Xj %*% b)^2), n = length(k)) })
  })
  ok <- !vapply(res, is.null, TRUE); r <- res[ok]
  if (sum(ok) < 3) return(list(J = sum(ok), J_all = J, note = "fewer than three schools have cases on both sides of the cut-off"))
  n <- vapply(r, function(e) e$Y$n, 0)
  get <- function(v) {
    b <- vapply(r, function(e) e[[v]]$b, 0); a <- vapply(r, function(e) e[[v]]$a, 0)
    s2 <- sum(vapply(r, function(e) e[[v]]$rss, 0)) / (sum(n) - p * length(r))
    list(b = b, v = s2 * a)
  }
  Y <- get("Y")
  out <- list(J = length(r), J_all = J, n = n, ids = which(ok), itt = Y, itt_est = .ms_estimators(Y$b, Y$v, n, .rd_tau(Y$b, Y$v)))
  if (!is.null(ys$D)) {
    D <- get("D"); out$compliance <- D; out$comp_est <- .ms_estimators(D$b, D$v, n, .rd_tau(D$b, D$v))
    out$cace <- rbind(sites = .ms_regress(Y$b, D$b, rep(1, length(n))), persons = .ms_regress(Y$b, D$b, n))
    out$wald <- c(sites = mean(Y$b) / mean(D$b), persons = sum(n * Y$b) / sum(n * D$b))
    if (!is.null(ys$P)) {
      P <- get("P"); out$peer <- P
      out$lambda <- rbind(sites = .ms_regress(P$b, D$b, rep(1, length(n))), persons = .ms_regress(P$b, D$b, n))
      out$eq4 <- list(sites = .rd_regress2(Y$b, D$b, P$b, rep(1, length(n))), persons = .rd_regress2(Y$b, D$b, P$b, n))
    }
  }
  out
}

# the moment estimate of the variance across schools (Eq. 20), as the FIRC weights' tau
.rd_tau <- function(b, v) max(0, mean((b - mean(b))^2 - v))

# beta_j = gamma_j delta_1 + theta_j delta_2, no intercept, weights w; robust SEs with J/(J - 2)
.rd_regress2 <- function(b, gm, th, w) {
  G <- cbind(gm, th); J <- length(b)
  A <- solve(crossprod(G, w * G)); d <- as.vector(A %*% crossprod(G, w * b)); e <- as.vector(b - G %*% d)
  M <- crossprod(G * (w * e)); V <- J / (J - 2) * A %*% M %*% A
  unname(cbind(estimate = d, se = sqrt(diag(V))))
}

# the density check: counts in equal bins on each side (a bin edge at the cut-off; whole
# bins inside the data's range), the same polynomial on each side (order 2 at most), the
# discontinuity in the count per bin and its ratio to the fitted count on the other side
.rd_density <- function(x, below, order, h, bins) {
  lo <- if (is.finite(h)) -h else min(x); hi <- if (is.finite(h)) h else max(x)
  wb <- max(-lo, hi) / bins
  int <- all(abs(x - round(x)) < 1e-9)
  if (int) wb <- max(1, ceiling(wb - 1e-9))
  top <- hi + if (int) 1 else 0
  br <- seq(-ceiling(-lo / wb - 1e-9) * wb, ceiling(top / wb - 1e-9) * wb, by = wb)
  cnt <- tabulate(findInterval(x, br, rightmost.closed = !int), length(br) - 1)
  left <- br[-length(br)]; right <- br[-1]; mid <- (left + right) / 2
  ok <- left >= lo - 1e-9 & right <= top + 1e-9
  zb <- as.numeric(if (below) mid < 0 else mid >= 0)
  ob <- min(order, 2)
  if (sum(ok & zb == 1) <= ob + 1 || sum(ok & zb == 0) <= ob + 1) return(NULL)
  Xb <- cbind(1, .rd_X(mid[ok], zb[ok], ob)); cb <- cnt[ok]
  A <- solve(crossprod(Xb)); b <- as.vector(A %*% crossprod(Xb, cb)); e <- cb - as.vector(Xb %*% b)
  dfr <- length(cb) - ncol(Xb); se <- sqrt(sum(e^2) / dfr * A[2, 2])
  list(jump = b[2], se = se, p = 2 * stats::pt(-abs(b[2] / se), dfr), base = b[1], width = wb,
       ratio = b[2] / b[1], counts = data.frame(x = mid[ok], n = cb))
}

# binned means for the plot
.rd_bins <- function(x, y, d, z, bins) {
  side <- z == 1
  out <- NULL
  for (s in c(FALSE, TRUE)) {
    k <- which(side == s); if (!length(k)) next
    r <- range(x[k]); br <- seq(r[1], r[2], length.out = bins + 1); if (r[1] == r[2]) br <- c(r[1], r[1] + 1)
    i <- pmin(findInterval(x[k], br, rightmost.closed = TRUE), length(br) - 1)
    f <- factor(i, levels = seq_len(length(br) - 1))
    m <- data.frame(x = as.vector(tapply(x[k], f, mean)), y = as.vector(tapply(y[k], f, mean)),
                    d = if (!is.null(d)) as.vector(tapply(d[k], f, mean)) else NA, n = tabulate(i, length(br) - 1), assigned = s)
    out <- rbind(out, m[m$n > 0, ])
  }
  rownames(out) <- NULL; out
}

# the pooled fit's curves on each side (schools' intercepts at their weighted average)
.rd_curve <- function(pooled, X, x, z, order, cutoff, ys) {
  out <- NULL
  for (s in c(0, 1)) {
    k <- which(z == s); if (!length(k)) next
    gx <- seq(min(x[k]), max(x[k]), length.out = 40)
    Xg <- .rd_X(gx, rep(s, length(gx)), order)
    cy <- lapply(names(ys), function(v) pooled$ymean[[v]] + as.vector(sweep(Xg, 2, pooled$xmean) %*% pooled$coef[[v]]))
    names(cy) <- names(ys)
    out <- rbind(out, data.frame(x = gx + cutoff, y = cy$Y, d = if (!is.null(cy$D)) cy$D else NA, assigned = s == 1))
  }
  out
}

#' @export
print.hlm_rd <- function(x, digits = 6, ...) {
  G <- .greek()
  cat("Regression discontinuity (Nomi, Raudenbush & Smith, 2021)\n")
  cat(sprintf("Running variable: %s, cut-off %s; assigned (Z = 1) when %s the cut-off\n", x$running, format(x$cutoff),
              if (x$side == "below") "below" else "at or above"))
  pol <- switch(as.character(x$order), "0" = "none (difference in means)", "1" = "linear on each side", "2" = "quadratic on each side",
                paste0("order ", x$order, " on each side"))
  cat(sprintf("Bandwidth: %s; polynomial: %s; %s weights\n", if (is.finite(x$bandwidth)) paste0("\u00b1", format(x$bandwidth)) else "all the data",
              pol, x$kernel))
  cat(sprintf("Cases: %d (%d assigned, %d not)%s\n", x$n, x$n_assigned, x$n - x$n_assigned, if (!is.null(x$site)) sprintf(" in %d schools", x$J) else ""))
  cat(if (is.null(x$treatment)) "Sharp design: assignment is the treatment\n" else sprintf("Fuzzy design: %s is the treatment received, assignment its instrument\n", x$treatment))
  cat("\nx = ", x$running, " - ", format(x$cutoff), if (x$order > 0) paste0("; the polynomial terms are x^k and Z x^k (k = 1 to ", x$order, ")") else "; no polynomial terms", "\n", sep = "")
  al <- if (isTRUE(getOption("hlmsteps.ascii"))) "alpha" else "\u03b1"
  if (is.null(x$site)) {
    cat("Model: ", x$outcome, "_i = ", al, " + ", G$b, "*Z_i + polynomial + e_i\n", sep = "")
    if (!is.null(x$treatment)) cat("First stage, the same form: ", x$treatment, "_i = ", al, "* + ", G$g, "*Z_i + polynomial + e*_i\n", sep = "")
  } else {
    cat("Level 1: ", x$outcome, "_ij = ", al, "_j + ", G$b, "_j*Z_ij + polynomial + e_ij\n", sep = "")
    cat("Level 2: ", al, "_j fixed (school intercepts); ", G$b, "_j = ", G$b, " + u_j\n", sep = "")
    cat("Combined: ", x$outcome, "_ij = ", al, "_j + ", G$b, "*Z_ij + polynomial + u_j*Z_ij + e_ij\n", sep = "")
    if (!is.null(x$treatment)) cat("First stage, the same form: ", x$treatment, "_ij = ", al, "*_j + ", G$g, "_j*Z_ij + polynomial + e*_ij, ",
                                   G$g, "_j = ", G$g, " + v_j\n", sep = "")
  }
  cat(sprintf("\nPooled across %s (%s)\n", if (is.null(x$site)) "cases" else "schools",
              if (is.null(x$site)) "robust SEs, HC1" else "school intercepts fixed; SEs robust to clustering in schools, CR1"))
  cat(sprintf("  %-56s %12s %10s %8s %6s %8s\n", "", "Estimate", "SE", "t-ratio", "d.f.", "p-value"))
  for (i in seq_len(nrow(x$pooled))) with(x$pooled[i, ], cat(sprintf("  %-56s %12.6f %10.6f %8.3f %6d %8s\n", name, estimate, se, estimate / se, as.integer(df), .fmt_p(p))))
  s <- x$schools
  if (!is.null(s)) {
    cat(sprintf("\nSchool by school: %d of %d schools have cases on both sides of the cut-off\n", s$J, s$J_all))
    if (!is.null(s$note)) cat("  ", s$note, "\n", sep = "")
    else {
      .rd_print_est(s$itt_est, "ITT effects")
      if (!is.null(s$comp_est)) {
        .rd_print_est(s$comp_est, "Compliance (first stage)")
        cat("\nComplier average effect across schools\n")
        cat(sprintf("  %-50s %12s %10s\n", "", "Estimate", "SE"))
        cat(sprintf("  %-50s %12.6f %10.6f\n", "Regression of ITT on compliance, no intercept", s$cace["sites", 1], s$cace["sites", 2]))
        cat(sprintf("  %-50s %12.6f %10.6f\n", "  the same, schools weighted by their size", s$cace["persons", 1], s$cace["persons", 2]))
        cat(sprintf("  %-50s %12.6f\n", "Ratio of the average ITT to the average compliance", s$wald["sites"]))
        cat(sprintf("  Correlation of the schools' ITT effects with their compliance: %.3f\n", stats::cor(s$itt$b, s$compliance$b)))
      }
      if (!is.null(s$eq4)) {
        cat("\nPeers (Nomi et al., 2021, Eq. 3-4): theta_j = gamma_j lambda_j; beta_j = gamma_j delta_1j + theta_j delta_2j\n")
        cat(sprintf("  %-50s %12s %10s\n", "Schools weighted equally", "Estimate", "SE"))
        cat(sprintf("  %-50s %12.6f %10.6f\n", "lambda (change in peers per complier)", s$lambda["sites", 1], s$lambda["sites", 2]))
        cat(sprintf("  %-50s %12.6f %10.6f\n", "delta_1 (the treatment, peers held)", s$eq4$sites[1, 1], s$eq4$sites[1, 2]))
        cat(sprintf("  %-50s %12.6f %10.6f\n", "delta_2 (per unit of peer change)", s$eq4$sites[2, 1], s$eq4$sites[2, 2]))
        cat(sprintf("  %-50s\n", "Schools weighted by their size"))
        cat(sprintf("  %-50s %12.6f %10.6f\n", "lambda", s$lambda["persons", 1], s$lambda["persons", 2]))
        cat(sprintf("  %-50s %12.6f %10.6f\n", "delta_1", s$eq4$persons[1, 1], s$eq4$persons[1, 2]))
        cat(sprintf("  %-50s %12.6f %10.6f\n", "delta_2", s$eq4$persons[2, 1], s$eq4$persons[2, 2]))
      }
    }
  }
  if (!is.null(x$covariates)) {
    cat("\nChecks: discontinuities in the covariates (none expected)\n")
    cat(sprintf("  %-20s %12s %10s %8s\n", "Covariate", "Estimate", "SE", "p-value"))
    for (i in seq_len(nrow(x$covariates))) with(x$covariates[i, ], cat(sprintf("  %-20s %12.6f %10.6f %8s\n", covariate, estimate, se, if (is.na(p)) "" else .fmt_p(p))))
  }
  if (!is.null(x$density)) {
    dn <- x$density
    cat(sprintf("\nCheck: the density of %s at the cut-off (counts in bins of width %s; McCrary, 2008)\n", x$running, format(signif(dn$width, 4))))
    cat(sprintf("  Jump in the count per bin: %.3f (SE %.3f, p %s); %.1f%% of the fitted count on the other side\n",
                dn$jump, dn$se, .fmt_p(dn$p), 100 * dn$ratio))
  }
  invisible(x)
}

.rd_print_est <- function(e, what) {
  cat(sprintf("  %s: average over schools, four ways\n", what))
  lab <- sub("site", "school", e$table$estimator)
  for (i in seq_len(nrow(e$table))) cat(sprintf("    %-38s %12.6f %10.6f\n", lab[i], e$table$estimate[i], e$table$se[i]))
  cat(sprintf("    Variance across schools (moment estimate): %.5f (SD %.5f)\n", e$tau_sites, sqrt(e$tau_sites)))
}

#' Plot a regression discontinuity
#'
#' Binned means of the outcome (and of the treatment received) against the running variable, with
#' the pooled fit's curves on each side of the cut-off.
#' @param x an `hlm_rd` object.
#' @param what `"outcome"` or `"treatment"` (fuzzy designs).
#' @param ... passed to [graphics::plot()].
#' @export
plot.hlm_rd <- function(x, what = c("outcome", "treatment"), ...) {
  what <- match.arg(what); v <- if (what == "outcome") "y" else "d"
  if (v == "d" && is.null(x$treatment)) stop("a sharp design has no treatment received to plot")
  b <- x$bins; cu <- x$curve
  graphics::plot(b$x, b[[v]], pch = 19, cex = 0.4 + sqrt(b$n / max(b$n)), xlab = x$running,
                 ylab = if (v == "y") x$outcome else x$treatment, col = ifelse(b$assigned, "#2b6cb0", "#c05621"), ...)
  for (s in c(FALSE, TRUE)) { k <- cu$assigned == s; graphics::lines(cu$x[k], cu[[v]][k], lwd = 2, col = if (s) "#2b6cb0" else "#c05621") }
  graphics::abline(v = x$cutoff, lty = 2)
  invisible(x)
}
