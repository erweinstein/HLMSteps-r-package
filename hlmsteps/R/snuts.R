# Bayesian estimation of cross-classified and multiple-membership models with non-normal
# outcomes by the No-U-Turn sampler (NUTS; Hoffman & Gelman, 2014, with Stan's multinomial
# trajectory sampling, Betancourt, 2017), preconditioned by the sparse Laplace approximation as
# in SparseNUTS (Monnahan, Kristensen, Thorson & Carpenter, 2026): the joint precision Q of the
# random effects and the parameters at the Laplace estimates, Q = P'LL'P (sparse Cholesky,
# fill-reducing permutation P), turns the parameters q into q' = L'P(q - q_hat), whose
# posterior is close to N(0, I) where the Laplace approximation is good, and NUTS runs with a
# unit metric on q' (no metric adaptation; the step size adapts by dual averaging). Chains
# start from draws of N(q_hat, Q^-1).
#
# The sampled parameters are the random effects in their standardized form v (u = L_k v for
# each class k), the fixed parameters, and each class's Cholesky factor with its diagonal on the
# log scale. Priors: normal with SD sd_fixed on the fixed parameters, uniform on the factor's
# diagonal (uniform on the SD with one random effect; Gelman, 2006), flat on the rest.
# The log posterior and its gradient come from slap.rs (Rust) or .slap_lp_r() (R).

.slap_lp_r <- function(D, x, sd_fixed) {
  m <- ncol(D$Z); nf <- D$nf; v <- x[seq_len(m)]; par <- x[m + seq_len(length(x) - m)]
  lp <- 0; o <- nf; di <- integer(0)
  for (cl in D$classes) { pr <- .vech_pairs(cl[1]); for (a in seq_len(nrow(pr))) { if (pr[a, 1] == pr[a, 2]) { lp <- lp + par[o + a]; par[o + a] <- exp(par[o + a]); di <- c(di, o + a) } }; o <- o + nrow(pr) }
  Lam <- .slap_lambda(D, c(par)); A <- methods::as(D$Z %*% Lam, "CsparseMatrix")
  fe <- D$c0 + drop(D$jf %*% par[seq_len(nf)])
  n <- length(D$y); nch <- D$nch
  o2 <- suppressWarnings(.chan_obs(D$fam, D$link, D$y, D$nt, D$kind, matrix(fe + as.numeric(A %*% v), n, nch, byrow = TRUE)))
  lp <- lp + sum(D$w1 * o2$l) - 0.5 * sum(v^2) - 0.5 * sum(par[seq_len(nf)]^2) / sd_fixed^2
  wd <- as.numeric(t(D$w1 * o2$d))
  g <- numeric(length(x))
  g[seq_len(m)] <- as.numeric(Matrix::crossprod(A, wd)) - v
  g[m + seq_len(nf)] <- drop(crossprod(D$jf, wd)) - par[seq_len(nf)] / sd_fixed^2
  # the factors: d ch / d L_k[a, b] = sum over units j of Z[, (j, a)] v[(j, b)]
  o <- nf; off <- 0
  for (cl in D$classes) {
    q <- cl[1]; J <- cl[2]; pr <- .vech_pairs(q)
    for (a in seq_len(nrow(pr))) {
      ca <- off + (seq_len(J) - 1) * q + pr[a, 1]; cb <- off + (seq_len(J) - 1) * q + pr[a, 2]
      g[m + o + a] <- sum(wd * as.numeric(D$Z[, ca, drop = FALSE] %*% v[cb]))
    }
    o <- o + nrow(pr); off <- off + q * J
  }
  g[m + di] <- g[m + di] * par[di] + 1
  list(lp = lp, grad = g)
}

.snuts_lp <- function(D, state) {
  if (.use_rust() && !is.null(state$ptr)) return(function(x, sd) .Call("wrap__rs_slap_logpost", state$ptr, as.double(x), as.double(sd), PACKAGE = "hlmsteps"))
  function(x, sd) .slap_lp_r(D, x, sd)
}

.snuts_state <- function(D) {
  if (!.use_rust()) return(list())
  Zt <- methods::as(D$Z, "RsparseMatrix")
  list(ptr = .Call("wrap__rs_slap_setup", .chan_fam_code(D$fam), .chan_link_code(D$link), as.integer(D$nch), as.integer(D$nf),
                   as.double(D$y), as.double(D$nt), as.integer(D$kind), as.double(D$w1), as.double(D$c0), as.double(t(D$jf)),
                   as.integer(Zt@p), as.integer(Zt@j), as.double(Zt@x), as.integer(vapply(D$classes, `[`, 1, 1)),
                   as.integer(vapply(D$classes, `[`, 1, 2)), PACKAGE = "hlmsteps"))
}

# the joint precision at the Laplace estimates, in the sampled parameters (v, fixed, factors with
# log diagonal): H_vv, H_v,theta by differences of the gradient, and H_theta = H_theta,v H_vv^-1
# H_v,theta + the Laplace approximation's own information (Monnahan et al., eq. 5)
.snuts_precision <- function(D, sl, lpf, sd_fixed) {
  m <- ncol(D$Z); nf <- D$nf; par <- sl$par; np <- length(par)
  # a standard deviation at zero (the estimates on the boundary) has no log: the sampler centers it
  # at 0.1 / (the RMS of its effect's z) instead, with unit precision on the log scale, apart from
  # the other parameters (as are that class's off-diagonal factors without a variance)
  Zt <- methods::as(D$Z, "TsparseMatrix"); offs <- c(0, cumsum(vapply(D$classes, function(cl) cl[1] * cl[2], 1)))
  s <- par; jd <- rep(1, np); loose <- rep(FALSE, np); o <- nf
  for (k in seq_along(D$classes)) { q <- D$classes[[k]][1]; pr <- .vech_pairs(q); bnd <- FALSE
    for (a in seq_len(nrow(pr))) if (pr[a, 1] == pr[a, 2]) {
      if (par[o + a] <= 1e-8) {
        sel <- Zt@j >= offs[k] & Zt@j < offs[k + 1] & Zt@x != 0 & (Zt@j - offs[k]) %% q == pr[a, 1] - 1
        sd0 <- if (any(sel)) 0.1 / sqrt(mean(Zt@x[sel]^2)) else 0.1
        s[o + a] <- log(sd0); par[o + a] <- sd0; loose[o + a] <- TRUE; bnd <- TRUE
      } else { s[o + a] <- log(par[o + a]); jd[o + a] <- par[o + a] } }
    if (bnd) for (a in seq_len(nrow(pr))) if (pr[a, 1] != pr[a, 2] && sl$vcov_par[o + a, o + a] <= 0) loose[o + a] <- TRUE
    o <- nrow(pr) + o }
  x0 <- c(sl$v, s)
  Lam <- .slap_lambda(D, par); A <- methods::as(D$Z %*% Lam, "CsparseMatrix"); fe <- D$c0 + drop(D$jf %*% par[seq_len(nf)])
  Hvv <- .slap_joint(D, A, fe, sl$v, 2)$H
  Hvt <- matrix(0, m, np)
  for (k in seq_len(np)) {
    h <- 1e-5 * max(1, abs(x0[m + k])); xp <- x0; xp[m + k] <- xp[m + k] + h; xm <- x0; xm[m + k] <- xm[m + k] - h
    Hvt[, k] <- -(lpf(xp, sd_fixed)$grad[seq_len(m)] - lpf(xm, sd_fixed)$grad[seq_len(m)]) / (2 * h)
  }
  Hvt[, loose] <- 0
  free <- which(!loose & diag(sl$vcov_par) > 0)
  ch0 <- Matrix::Cholesky(Hvv, perm = TRUE, LDL = FALSE)
  # (the Laplace information in the sampled parameters: J' H J with J = diag(d par / d s))
  Htt <- crossprod(Hvt, as.matrix(Matrix::solve(ch0, Hvt, system = "A"))) + diag(jd) %*% (if (length(free)) { M <- matrix(0, np, np); M[free, free] <- solve(sl$vcov_par[free, free, drop = FALSE]); M } else matrix(0, np, np)) %*% diag(jd)
  # parameters fixed at zero (a diagonal covariance matrix's off-diagonal factors) get unit precision
  nf0 <- setdiff(seq_len(np), free); if (length(nf0)) Htt[cbind(nf0, nf0)] <- 1
  fixed0 <- setdiff(nf0, which(loose))
  Q <- rbind(cbind(Hvv, Matrix::Matrix(Hvt, sparse = TRUE)), cbind(Matrix::Matrix(t(Hvt), sparse = TRUE), Matrix::Matrix((Htt + t(Htt)) / 2, sparse = TRUE)))
  list(Q = Matrix::forceSymmetric(methods::as(Q, "CsparseMatrix")), x0 = x0, fixed0 = m + fixed0, boundary = any(loose))
}

.logaddexp <- function(a, b) if (a > b) a + log1p(exp(b - a)) else b + log1p(exp(a - b))

#' Bayesian estimation by sparse-preconditioned NUTS
#'
#' Samples the posterior of a cross-classified or multiple-membership model with a non-normal
#' outcome, fitted first by the sparse Laplace approximation (`run_crossed(method =
#' "Laplace")`, `run_mm(method = "Laplace")`, or any count, ordinal or multinomial fit of
#' those models), by the No-U-Turn sampler preconditioned with the joint precision of the
#' random effects and parameters at the Laplace estimates, as SparseNUTS does (Monnahan,
#' Kristensen, Thorson & Carpenter, 2026): the posterior is transformed to be close to
#' N(0, I), so NUTS needs no metric adaptation and short warmups.
#' @param fit a sparse Laplace fit.
#' @param chains,iter,warmup chains, and iterations per chain in all and in warmup (the step
#'   size adapts by dual averaging during warmup).
#' @param seed random seed (R's generator).
#' @param sd_fixed the prior SD of the fixed parameters (normal, mean 0).
#' @param adapt_delta target acceptance statistic; `max_treedepth` caps each trajectory at
#'   2^max_treedepth leapfrog steps.
#' @param max_treedepth see `adapt_delta`.
#' @return an object of class `hlm_snuts_fit` with the draws (`draws`, iterations by
#'   parameters by chains), a summary table, and the sampler's diagnostics.
#' @references Betancourt, M. (2017). A conceptual introduction to Hamiltonian Monte Carlo.
#'   arXiv:1701.02434.
#'
#'   Hoffman, M. D., & Gelman, A. (2014). The No-U-Turn sampler: Adaptively setting path lengths
#'   in Hamiltonian Monte Carlo. Journal of Machine Learning Research, 15, 1593-1623.
#'
#'   Monnahan, C. C., Kristensen, K., Thorson, J. T., & Carpenter, B. (2026). Leveraging sparsity
#'   to improve No-U-Turn sampling efficiency for hierarchical Bayesian models. arXiv:2603.02437.
#' @export
snuts <- function(fit, chains = 4, iter = 1000, warmup = 250, seed = 1, sd_fixed = 1000, adapt_delta = 0.8, max_treedepth = 10) {
  sl <- fit$slap
  if (is.null(sl)) stop("give a fit by the sparse Laplace approximation (run_crossed() or run_mm() with method = \"Laplace\")")
  D <- sl$D; m <- ncol(D$Z)
  st <- .snuts_state(D); lpf <- .snuts_lp(D, st)
  set.seed(seed)
  keep <- iter - warmup
  pnames <- c(sl$labels$fixed, sl$labels$tau)
  t0 <- proc.time()[["elapsed"]]
  if (!is.null(st$ptr)) {
    # the sampler in Rust (slap.rs), drawing from R's generator as below; its fill-reducing
    # ordering of the precision differs from CHOLMOD's, so its chains differ from the R twin's
    # draw by draw though not in distribution
    r <- .Call("wrap__rs_snuts", st$ptr, as.double(sl$par), as.double(sl$v), as.double(sl$vcov_par), as.integer(chains), as.integer(iter),
               as.integer(warmup), as.double(sd_fixed), as.double(adapt_delta), as.integer(max_treedepth), PACKAGE = "hlmsteps")
    draws <- array(r$draws, c(keep, length(pnames), chains), dimnames = list(NULL, pnames, paste0("chain", seq_len(chains))))
    diag_ <- list(divergent = r$divergent, treedepth = r$treedepth, stepsize = r$stepsize, accept = r$accept, leapfrog = r$leapfrog)
    return(.snuts_finish(draws, diag_, proc.time()[["elapsed"]] - t0, fit, chains, iter, warmup, seed, sd_fixed, adapt_delta, max_treedepth, r$dim, r$boundary))
  }
  pq <- .snuts_precision(D, sl, lpf, sd_fixed)
  ch <- Matrix::Cholesky(pq$Q, perm = TRUE, LDL = FALSE)
  x0 <- pq$x0; dim_ <- length(x0)
  to_q <- function(z) x0 + as.numeric(Matrix::solve(ch, Matrix::solve(ch, z, system = "Lt"), system = "Pt"))
  to_g <- function(g) as.numeric(Matrix::solve(ch, Matrix::solve(ch, g, system = "P"), system = "L"))
  fz <- function(z) { r <- lpf(to_q(z), sd_fixed); g <- r$grad; g[pq$fixed0] <- 0; list(lp = r$lp, g = to_g(g)) }
  # the parameters reported: the fixed parameters and each class's covariance matrix
  nf <- D$nf; o <- nf; tl <- character(0); lab <- c(sl$labels$fixed)
  out_par <- function(x) {
    s <- x[m + seq_along(sl$par)]; par <- s; o <- nf; tv <- numeric(0)
    for (k in seq_along(D$classes)) { q <- D$classes[[k]][1]; pr <- .vech_pairs(q); L <- matrix(0, q, q)
      for (a in seq_len(nrow(pr))) L[pr[a, 1], pr[a, 2]] <- if (pr[a, 1] == pr[a, 2]) exp(s[o + a]) else s[o + a]
      Tm <- tcrossprod(L); tv <- c(tv, Tm[pr]); o <- o + nrow(pr) }
    c(s[seq_len(nf)], tv)
  }
  draws <- array(NA_real_, c(keep, length(pnames), chains), dimnames = list(NULL, pnames, paste0("chain", seq_len(chains))))
  diag_ <- list(divergent = 0L, treedepth = numeric(0), stepsize = numeric(chains), accept = numeric(0), leapfrog = 0L)
  for (c_ in seq_len(chains)) {
    z <- stats::rnorm(dim_); cur <- fz(z)
    tries <- 0; while (!is.finite(cur$lp) && tries < 100) { z <- stats::rnorm(dim_) * 0.5; cur <- fz(z); tries <- tries + 1 }
    if (!is.finite(cur$lp)) stop("no finite starting point found")
    eps <- 1
    # step size: Stan's heuristic (double or halve until the acceptance of one step crosses 0.5)
    lf <- function(z, p, g, e) { p <- p + e / 2 * g; z <- z + e * p; r <- fz(z); p <- p + e / 2 * r$g; list(z = z, p = p, g = r$g, lp = r$lp) }
    p0 <- stats::rnorm(dim_); s1 <- lf(z, p0, cur$g, eps); dh <- s1$lp - 0.5 * sum(s1$p^2) - (cur$lp - 0.5 * sum(p0^2))
    dirn <- if (is.finite(dh) && dh > log(0.8)) 1 else -1
    for (k in 1:50) { eps <- eps * 2^dirn; s1 <- lf(z, p0, cur$g, eps); dh <- s1$lp - 0.5 * sum(s1$p^2) - (cur$lp - 0.5 * sum(p0^2))
      if (dirn == 1 && !(is.finite(dh) && dh > log(0.8))) break; if (dirn == -1 && is.finite(dh) && dh > log(0.8)) break }
    mu <- log(10 * eps); hbar <- 0; leps_bar <- 0; gamma <- 0.05; t0_ <- 10; kappa <- 0.75
    for (it in seq_len(iter)) {
      p0 <- stats::rnorm(dim_); H0 <- cur$lp - 0.5 * sum(p0^2)
      zm <- zp <- z; pm <- pp <- p0; gm <- gp <- cur$g
      zs <- z; lps <- cur$lp; gs <- cur$g; lsw <- 0; rho <- p0; depth <- 0; div <- FALSE; acc_sum <- 0; nleap <- 0
      build <- function(z, p, g, dir, depth) {
        if (depth == 0) {
          s1 <- lf(z, p, g, dir * eps); H <- s1$lp - 0.5 * sum(s1$p^2); nleap <<- nleap + 1
          if (!is.finite(H)) H <- -Inf
          acc_sum <<- acc_sum + (if (is.finite(H)) min(1, exp(H - H0)) else 0)
          return(list(zm = s1$z, pm = s1$p, gm = s1$g, zp = s1$z, pp = s1$p, gp = s1$g, zs = s1$z, lps = s1$lp, gs = s1$g,
                      lsw = H - H0, rho = s1$p, ok = is.finite(H) && (H0 - H) < 1000, div = !is.finite(H) || (H0 - H) >= 1000))
        }
        a <- build(z, p, g, dir, depth - 1); if (!a$ok) return(a)
        b <- if (dir == 1) build(a$zp, a$pp, a$gp, dir, depth - 1) else build(a$zm, a$pm, a$gm, dir, depth - 1)
        if (!b$ok) return(b)
        out <- a
        if (dir == 1) { out$zp <- b$zp; out$pp <- b$pp; out$gp <- b$gp } else { out$zm <- b$zm; out$pm <- b$pm; out$gm <- b$gm }
        lt <- .logaddexp(a$lsw, b$lsw)
        if (log(stats::runif(1)) < b$lsw - lt) { out$zs <- b$zs; out$lps <- b$lps; out$gs <- b$gs }
        out$lsw <- lt; out$rho <- a$rho + b$rho
        out$ok <- sum(out$pp * out$rho) > 0 && sum(out$pm * out$rho) > 0
        out
      }
      while (depth < max_treedepth) {
        dir <- if (stats::runif(1) < 0.5) -1 else 1
        t_ <- if (dir == 1) build(zp, pp, gp, 1, depth) else build(zm, pm, gm, -1, depth)
        if (dir == 1) { zp <- t_$zp; pp <- t_$pp; gp <- t_$gp } else { zm <- t_$zm; pm <- t_$pm; gm <- t_$gm }
        if (!t_$ok) { div <- isTRUE(t_$div); break }
        if (log(stats::runif(1)) < t_$lsw - lsw) { zs <- t_$zs; lps <- t_$lps; gs <- t_$gs }
        lsw <- .logaddexp(lsw, t_$lsw); rho <- rho + t_$rho
        depth <- depth + 1
        if (!(sum(pp * rho) > 0 && sum(pm * rho) > 0)) break
      }
      z <- zs; cur <- list(lp = lps, g = gs)
      acc <- acc_sum / max(1, nleap)
      if (it <= warmup) {
        # dual averaging (Hoffman & Gelman, 2014, Algorithm 6)
        w <- 1 / (it + t0_); hbar <- (1 - w) * hbar + w * (adapt_delta - acc)
        leps <- mu - sqrt(it) / gamma * hbar; eps <- exp(leps)
        wb <- it^(-kappa); leps_bar <- wb * leps + (1 - wb) * leps_bar
        if (it == warmup) eps <- exp(leps_bar)
      } else {
        draws[it - warmup, , c_] <- out_par(to_q(z))
        diag_$divergent <- diag_$divergent + div; diag_$treedepth <- c(diag_$treedepth, depth); diag_$accept <- c(diag_$accept, acc)
        diag_$leapfrog <- diag_$leapfrog + nleap
      }
    }
    diag_$stepsize[c_] <- eps
  }
  .snuts_finish(draws, diag_, proc.time()[["elapsed"]] - t0, fit, chains, iter, warmup, seed, sd_fixed, adapt_delta, max_treedepth, dim_, pq$boundary)
}

.snuts_finish <- function(draws, diag_, secs, fit, chains, iter, warmup, seed, sd_fixed, adapt_delta, max_treedepth, dim_, boundary) {
  pnames <- dimnames(draws)[[2]]
  summ <- do.call(rbind, lapply(seq_along(pnames), function(k) {
    x <- draws[, k, ]; chs <- lapply(seq_len(chains), function(c_) draws[, k, c_])
    data.frame(parameter = pnames[k], mean = mean(x), sd = stats::sd(x), q2.5 = unname(stats::quantile(x, 0.025)), q97.5 = unname(stats::quantile(x, 0.975)),
               rhat = .rhat(chs), ess_bulk = .ess(chs), ess_tail = .ess_tail(chs), stringsAsFactors = FALSE)
  }))
  structure(list(draws = draws, summary = summ, diagnostics = diag_, seconds = secs, fit = fit, chains = chains, iter = iter, warmup = warmup,
                 seed = seed, sd_fixed = sd_fixed, adapt_delta = adapt_delta, max_treedepth = max_treedepth, dim = dim_, boundary = isTRUE(boundary)),
            class = "hlm_snuts_fit")
}

#' @export
print.hlm_snuts_fit <- function(x, ...) {
  f <- x$fit; dg <- x$diagnostics
  fl <- switch(f$family, negbin = "negative binomial", zip = "zero-inflated Poisson", zinb = "zero-inflated negative binomial", f$family)
  cat(if (inherits(f, "hlm_mm_fit")) "Multiple-membership model," else "Cross-classified model,", fl,
      "outcome, Bayesian estimation by NUTS preconditioned with the sparse Laplace approximation (SparseNUTS)\n")
  cat(sprintf("%d chains of %d iterations (%d warmup, no metric adaptation); %d parameters sampled, the random effects included\n", x$chains, x$iter, x$warmup, x$dim))
  cat(sprintf("Priors: fixed effects N(0, %g^2); uniform on each standard deviation (the covariance matrices' Cholesky factors flat)\n", x$sd_fixed))
  if (isTRUE(x$boundary)) cat("A standard deviation was at zero at the Laplace estimates: the chains start it near zero, preconditioned on the log scale apart from the rest\n")
  cat("\nPosterior summaries\n")
  s <- x$summary
  cat(sprintf("%-28s %12s %10s %12s %12s %7s %8s %8s\n", "Parameter", "Mean", "SD", "2.5%", "97.5%", "R-hat", "ESS", "Tail ESS"))
  for (i in seq_len(nrow(s))) cat(sprintf("%s %12.6f %10.6f %12.6f %12.6f %7.3f %8.0f %8.0f\n", paste0(s$parameter[i], strrep(" ", max(0, 28 - nchar(s$parameter[i])))),
                                          s$mean[i], s$sd[i], s$q2.5[i], s$q97.5[i], s$rhat[i], s$ess_bulk[i], s$ess_tail[i]))
  nk <- length(dg$treedepth)
  cat(sprintf("\nStep sizes: %s; mean tree depth %.2f; %d leapfrog steps after warmup (%.1f per draw); %d divergent transitions\n",
              paste(sprintf("%.3f", dg$stepsize), collapse = ", "), mean(dg$treedepth), dg$leapfrog, dg$leapfrog / max(1, nk), dg$divergent))
  cat(sprintf("Sampling took %.1f seconds\n", x$seconds))
  invisible(x)
}

# run_crossed(method = "SNUTS") and run_mm(method = "SNUTS"): the sampler's settings from the
# specification (crossed_spec_from_list()'s estimation$snuts: chains, iter, warmup, seed)
.snuts_from <- function(fit, spec) {
  o <- .or(spec$settings$snuts, list())
  snuts(fit, chains = .or(o$chains, 4), iter = .or(o$iter, 1000), warmup = .or(o$warmup, 250), seed = .or(o$seed, 1),
        sd_fixed = .or(o$sd_fixed, 1000), adapt_delta = .or(o$adapt_delta, 0.8))
}

.snuts_results <- function(x) {
  f <- x$fit; s <- x$summary
  rows <- lapply(seq_len(nrow(s)), function(i) lapply(as.list(s[i, ]), unname))
  list(model = if (inherits(f, "hlm_mm_fit")) "MM" else "HCM2", method = "SNUTS", family = f$family, n = f$n,
       posterior = rows, divergent = x$diagnostics$divergent, stepsize = x$diagnostics$stepsize, seconds = x$seconds,
       chains = x$chains, iter = x$iter, warmup = x$warmup, laplace_deviance = f$deviance, boundary = isTRUE(x$boundary),
       text = utils::capture.output(print(x)))
}
