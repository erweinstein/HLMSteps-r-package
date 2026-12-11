# The compiled core (Rust, src/rust) and its pure-R twins.
#
# Several parts of the package have a Rust version: the adaptive quadrature
# likelihoods (two-level AGQ, Laplace and Laplace-6; three-level AGQ), the
# Polya-Gamma draws and the Gibbs sampler's joint draw of the fixed and random
# effects, the per-unit loops behind the chi-square tests, reliabilities and
# residual files, and (since Dec 11, 2026) the profiled likelihood of linear models
# and of each PQL working model, and two-level PQL's empirical Bayes step. Each keeps its R version (the functions ending in "_r"), which
# is used when
#   * options(hlmsteps.backend = "r") is set, or
#   * the package was installed without a Rust toolchain (or with the
#     environment variable HLMSTEPS_NO_RUST set when it was installed).
# The two give the same results to rounding error (the Gibbs sampler's draws
# differ, since they are made in a different order, but not its distribution);
# the tests run both. options(hlmsteps.cores = k) spreads the Rust loops over k
# threads (and the R version of three-level AGQ over k forked processes).

#' @useDynLib hlmsteps, .registration = TRUE
NULL

.rs_env <- new.env(parent = emptyenv())

.rust_available <- function() {
  if (is.null(.rs_env$ok)) .rs_env$ok <- isTRUE(tryCatch(.Call("wrap__rs_ok", PACKAGE = "hlmsteps"), error = function(e) FALSE))
  .rs_env$ok
}

# TRUE when the Rust versions are to be used
.use_rust <- function() .rust_available() && !identical(getOption("hlmsteps.backend", "rust"), "r")

.cores <- function() max(1L, as.integer(getOption("hlmsteps.cores", 1L)))

#' Which implementation hlmsteps is using
#'
#' hlmsteps' slowest computations (adaptive quadrature, the native Gibbs sampler
#' and its Polya-Gamma draws, and the per-unit loops behind chi-square tests,
#' reliabilities and residual files) have a compiled version in Rust and a
#' pure-R version, which give the same results. The Rust one is used when the
#' package was installed with a Rust toolchain, unless
#' `options(hlmsteps.backend = "r")` is set. `options(hlmsteps.cores = k)` runs
#' the compiled loops on k threads.
#' @return "rust" or "r", invisibly, after printing a line saying which is in use
#'   and whether the compiled core is installed.
#' @export
hlm_backend <- function() {
  b <- if (.use_rust()) "rust" else "r"
  cat(sprintf("hlmsteps backend: %s (compiled Rust core %s; %d core%s)\n", b,
              if (.rust_available()) "installed" else "not installed", .cores(), if (.cores() == 1) "" else "s"))
  invisible(b)
}

# unit structure for the kernels: 0-based case order and offsets, from a list of
# case indices (split(seq_along(y), g))
.units0 <- function(idx) list(ord = as.integer(unlist(idx, use.names = FALSE) - 1L), ptr = as.integer(c(0L, cumsum(lengths(idx)))))

# family code and per-case constant of the log-likelihood
.fam_code <- function(fam) match(fam$name, c("bernoulli", "binomial", "poisson")) - 1L
.fam_const <- function(fam, y, nt) switch(fam$name, bernoulli = rep(0, length(y)), binomial = lchoose(nt, y), poisson = -lgamma(y + 1))
