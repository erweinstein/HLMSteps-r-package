# Generalized estimating equations (Liang & Zeger, 1986; Zeger, Liang & Albert, 1988): the
# population-average (marginal) model for clustered data, the level-2 units as clusters, an
# exchangeable or independence working correlation, and sandwich (robust) standard errors.
# The scale and the exchangeable correlation by Liang and Zeger's moment estimators:
#   phi = sum(e^2) / (N - p),   alpha = sum_j sum_{i<k} e_ij e_ik / (phi (M - p)),
# e the Pearson residuals and M the number of within-cluster pairs. HLMSteps' built-in
# engine takes the same steps.

.gee_refuse <- "GEE is for two-level data with a linear, Bernoulli or Poisson outcome, without weights, FIRC, known variances, constraints or a level-1 variance model, as yet"

.gee_fam <- function(family) switch(.or(family, "normal"),
  normal = list(mu = identity, dmu = function(e) rep(1, length(e)), v = function(m) rep(1, length(m)), start = function(y) y),
  bernoulli = list(mu = stats::plogis, dmu = function(e) stats::plogis(e) * (1 - stats::plogis(e)), v = function(m) m * (1 - m),
                   start = function(y) stats::qlogis((y + 0.5) / 2)),
  poisson = list(mu = exp, dmu = exp, v = function(m) m, start = function(y) log(y + 0.5)),
  stop(.gee_refuse, call. = FALSE))

# R^-1 for an exchangeable correlation alpha among n records: (I - c 11') / (1 - alpha)
.gee_rinv <- function(n, alpha) (diag(n) - alpha / (1 + (n - 1) * alpha)) / (1 - alpha)

# the GEE fit: beta, the scale, alpha, the model-based and robust covariances
.gee_fit <- function(y, X, idx, fam, corstr, tol = 1e-10, maxit = 200) {
  p <- ncol(X); N <- length(y)
  # starting values: the independence GLM by IRLS
  eta <- fam$start(y); beta <- numeric(p)
  for (it in 1:100) {
    m <- fam$mu(eta); dm <- fam$dmu(eta); w <- dm^2 / fam$v(m); z <- eta + (y - m) / dm
    bn <- drop(solve(crossprod(X, X * w), crossprod(X, w * z)))
    done <- max(abs(bn - beta)) < tol; beta <- bn; eta <- drop(X %*% beta)
    if (done) break
  }
  M <- sum(vapply(idx, function(i) length(i) * (length(i) - 1) / 2, 0)); nmax <- max(lengths(idx))
  moments <- function(beta) {
    eta <- drop(X %*% beta); m <- fam$mu(eta); e <- (y - m) / sqrt(fam$v(m))
    phi <- sum(e^2) / (N - p)
    alpha <- 0
    if (corstr == "exchangeable" && M > 0) {
      s <- sum(vapply(idx, function(i) (sum(e[i])^2 - sum(e[i]^2)) / 2, 0))
      alpha <- s / (phi * (if (M > p) M - p else M))
      alpha <- min(max(alpha, -1 / (nmax - 1) + 1e-6), 0.999)
    }
    list(eta = eta, m = m, phi = phi, alpha = alpha)
  }
  sums <- function(beta, mo, robust = FALSE) {
    H <- matrix(0, p, p); U <- numeric(p); B <- matrix(0, p, p)
    for (i in idx) {
      a <- fam$v(mo$m[i]); D <- X[i, , drop = FALSE] * fam$dmu(mo$eta[i])
      Vi <- .gee_rinv(length(i), mo$alpha) / outer(sqrt(a), sqrt(a)) / mo$phi
      DV <- crossprod(D, Vi); r <- y[i] - mo$m[i]
      H <- H + DV %*% D; u <- drop(DV %*% r); U <- U + u
      if (robust) B <- B + tcrossprod(u)
    }
    list(H = H, U = U, B = B)
  }
  conv <- FALSE
  for (it in seq_len(maxit)) {
    mo <- moments(beta); s <- sums(beta, mo)
    step <- drop(solve(s$H, s$U)); beta <- beta + step
    if (max(abs(step)) < tol) { conv <- TRUE; break }
  }
  mo <- moments(beta); s <- sums(beta, mo, robust = TRUE)
  Hi <- solve(s$H)
  list(beta = beta, phi = mo$phi, alpha = mo$alpha, vcov = Hi, vcov_robust = Hi %*% s$B %*% Hi, iterations = it, converged = conv)
}

#' Generalized estimating equations (GEE)
#'
#' The population-average model (Liang & Zeger, 1986; Zeger, Liang & Albert, 1988) for a
#' two-level specification's fixed effects: the level-2 units as clusters, an exchangeable
#' (or independence) working correlation, and sandwich standard errors, which stay valid
#' when the working correlation is wrong. For a linear outcome the estimates are close to
#' the mixed model's (they estimate the same averages); for a Bernoulli or Poisson outcome
#' they estimate the population-average effects, which are smaller than the mixed model's
#' unit-specific ones (compare HLM's population-average model). The model's random effects
#' are ignored: GEE models only the mean.
#'
#' @param spec a two-level specification from [hlm_model()] (or a fit from [run_model()]):
#'   a linear, Bernoulli or Poisson outcome.
#' @param corstr the working correlation: `"exchangeable"` or `"independence"`.
#' @return An object of class `hlm_gee`: `fixed` (estimates, model-based and robust SEs, z
#'   and p from the robust SE), `phi` (the scale), `alpha` (the working correlation),
#'   `iterations`, `converged`, `n`, `J`.
#' @references
#' Liang, K.-Y., & Zeger, S. L. (1986). Longitudinal data analysis using generalized linear
#' models. Biometrika, 73(1), 13-22.
#'
#' Zeger, S. L., Liang, K.-Y., & Albert, P. S. (1988). Models for longitudinal data: A
#' generalized estimating equation approach. Biometrics, 44(4), 1049-1060.
#' @export
gee <- function(spec, corstr = c("exchangeable", "independence")) {
  corstr <- match.arg(corstr)
  if (inherits(spec, "hlm_fit")) spec <- spec$spec
  st <- spec$settings
  if (!inherits(spec, "hlm_spec") || inherits(spec, "hlm4_spec") || spec$levels != 2 || !is.null(st$weights) || !is.null(st$hetero) ||
      isTRUE(st[["firc"]]) || !is.null(st$vknown) || length(st$constraints) || !is.null(st$autoimpute) || !is.null(st$bayes) ||
      !is.null(st$hmlm) || !is.null(st$mhlm) || !is.null(st$spatial) || !is.null(st$trials) || !is.null(st$exposure))
    stop(.gee_refuse, call. = FALSE)
  fam <- .gee_fam(st$family)
  b <- .build(spec)
  idx <- split(seq_along(b$y), b$g2)
  r <- .gee_fit(b$y, b$X, idx, fam, corstr)
  se_m <- sqrt(pmax(diag(r$vcov), 0)); se_r <- sqrt(pmax(diag(r$vcov_robust), 0)); z <- r$beta / se_r
  fixed <- data.frame(effect = paste(b$st$l1, b$st$l2, sep = ", "), estimate = r$beta, se_model = se_m, se_robust = se_r,
                      z = z, p = 2 * stats::pnorm(-abs(z)), stringsAsFactors = FALSE, row.names = NULL)
  structure(list(fixed = fixed, phi = r$phi, alpha = r$alpha, iterations = r$iterations, converged = r$converged,
                 corstr = corstr, family = .or(st$family, "normal"), n = length(b$y), J = length(idx), outcome = spec$outcome),
            class = "hlm_gee")
}

# the printout, line by line (the built-in engine writes the same lines)
.gee_lines <- function(x) {
  f <- function(v, d = 5) ifelse(is.finite(v), formatC(v, format = "f", digits = d, width = 11), formatC("", width = 11))
  w <- max(nchar(x$fixed$effect), 12)
  c(paste0("GEE (population-average model): ", toupper(x$outcome), ", ", x$n, " records in ", x$J, " clusters, ",
           switch(x$family, normal = "linear", bernoulli = "Bernoulli (logit link)", poisson = "Poisson (log link)")),
    paste0("Working correlation: ", x$corstr, if (x$corstr == "exchangeable") paste0(" (alpha = ", formatC(x$alpha, format = "f", digits = 5), ")"),
           "; scale ", formatC(x$phi, format = "f", digits = 5), "; ", x$iterations, " iterations", if (!x$converged) " (didn't converge)"),
    "", paste0(formatC("", width = -w), "    estimate    model SE   robust SE   z (robust)       p"),
    vapply(seq_len(nrow(x$fixed)), function(i) with(x$fixed[i, ], paste0(formatC(effect, width = -w), f(estimate), f(se_model), f(se_robust),
                                                                        f(z, 3), formatC(p, format = "f", digits = 3, width = 8))), ""),
    "", "Robust (sandwich) SEs stay valid if the working correlation is wrong; z and p use them.")
}

#' @export
print.hlm_gee <- function(x, ...) {
  cat(.gee_lines(x), sep = "\n")
  invisible(x)
}
