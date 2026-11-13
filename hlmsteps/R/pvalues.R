# p-values. Exact by default; HLM's methods when compat = TRUE.

# Abramowitz & Stegun 26.2.19: upper-tail normal probability approximation
# (used by HLM and MMWS; absolute error up to about 2.5e-4).
.as26219 <- function(z) {
  a <- abs(z)
  q <- 0.5 * (1 + 0.196854 * a + 0.115194 * a^2 + 0.000344 * a^3 + 0.019527 * a^4)^-4
  ifelse(z >= 0, q, 1 - q)
}

#' Upper-tail chi-square p-value
#' @param x statistic.
#' @param df degrees of freedom.
#' @param compat TRUE for HLM's method: the Wilson-Hilferty normal approximation
#'   followed by the Abramowitz & Stegun 26.2.19 normal approximation.
#' @export
p_chisq <- function(x, df, compat = FALSE) {
  if (!compat) return(stats::pchisq(x, df, lower.tail = FALSE))
  z <- ((x / df)^(1 / 3) - (1 - 2 / (9 * df))) / sqrt(2 / (9 * df))
  .as26219(z)
}

#' Two-sided p-value for a t-ratio (exact; HLM's t p-values are also exact)
#' @param t t-ratio.
#' @param df degrees of freedom.
#' @export
p_t <- function(t, df) 2 * stats::pt(-abs(t), df)

.fmt_p <- function(p, chisq = NULL, df = NULL, compat = FALSE) {
  out <- ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3))
  if (compat && !is.null(chisq)) out[chisq < df] <- ">0.500"
  out
}

.fmt <- function(x, d = 6) formatC(x, format = "f", digits = d)
