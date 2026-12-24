#' Variance components on the boundary of the parameter space
#'
#' Checks each covariance matrix of the random effects in a fit (level 2, 3 and 4 in nested
#' models; rows, columns, cells and clusters in cross-classified models; member units and
#' clusters in multiple-membership models) for a variance at or near zero and for a random
#' effect that is almost a linear combination of the ones before it: two effects almost
#' perfectly correlated, or, with three or more, one almost determined by the others. On
#' such a boundary the likelihood is nearly flat in some direction, so the variances and
#' covariances are poorly determined, and programs (and the two engines of the HLMSteps app)
#' can stop at somewhat different values while their deviances agree closely.
#'
#' A variance counts as at or near zero when its standard deviation is below `tol` times the
#' level-1 standard deviation (linear models) or below `tol` (other outcomes, on the scale of
#' the linear predictor): lme4's `isSingular()` uses the same tolerance on its relative
#' covariance factor. A random effect counts as almost a linear combination of those before it
#' (in the order of the matrix, those already flagged left out) when its multiple correlation
#' with them is above `r`. The app shows the same notes, worked out from the same rules.
#' @param fit a fit from [run_model()], [run_crossed()] or [run_mm()].
#' @param tol tolerance for a variance at zero.
#' @param r multiple correlation above which a random effect counts as redundant.
#' @return a character vector of notes, empty if no covariance matrix is on the boundary.
#' @export
boundary_check <- function(fit, tol = 1e-4, r = 0.995) {
  mats <- .tau_matrices(fit)
  s <- 1
  if (identical(.or(fit$family, "normal"), "normal") && length(fit$sigma2) == 1 && isTRUE(is.finite(fit$sigma2)) && fit$sigma2 > 0)
    s <- sqrt(fit$sigma2)
  notes <- character(0)
  for (lab in names(mats)) {
    Tm <- mats[[lab]]; q <- nrow(Tm)
    nm <- if (is.null(rownames(Tm))) paste0("effect ", seq_len(q)) else rownames(Tm)
    sd <- sqrt(pmax(diag(Tm), 0))
    zero <- !is.finite(sd) | sd < tol * s
    for (k in which(zero)) notes <- c(notes, sprintf("the %s variance of %s is at or near zero", lab, nm[k]))
    kept <- integer(0)
    for (k in which(!zero)) {
      if (length(kept)) {
        a <- Tm[kept, k]
        R2 <- tryCatch(sum(a * solve(Tm[kept, kept, drop = FALSE], a)) / Tm[k, k], error = function(e) NA)
        if (isTRUE(is.finite(R2)) && sqrt(min(max(R2, 0), 1)) > r) {
          notes <- c(notes, if (length(kept) == 1)
            sprintf("the %s random effects of %s and %s are almost perfectly correlated (r = %.4f)", lab, nm[kept], nm[k], Tm[kept, k] / (sd[kept] * sd[k]))
          else sprintf("the %s random effect of %s is almost a linear combination of those of %s (multiple correlation %.4f)",
                       lab, nm[k], paste(nm[kept], collapse = ", "), sqrt(min(max(R2, 0), 1))))
          next
        }
      }
      kept <- c(kept, k)
    }
  }
  notes
}

# The fit's covariance matrices of random effects, named by what they're for
.tau_matrices <- function(fit) {
  lab <- c(tau2 = "level-2", tau3 = "level-3", tau4 = "level-4", tau_row = "row", tau_col = "column", tau_cell = "cell",
           tau_clus = "cluster", tau_clusters = "cluster", tau_members = "member")
  ok <- function(m) is.matrix(m) && is.numeric(m) && nrow(m) == ncol(m) && nrow(m) > 0
  out <- list()
  for (k in names(lab)) if (ok(fit[[k]])) out[[lab[[k]]]] <- fit[[k]]
  # (HLMHCM fits: tau at level 2, omega for rows, delta for columns)
  if (inherits(fit, "hlm_hlmhcm_fit")) { hh <- c(tau = "level-2", omega = "row", delta = "column")
    for (k in names(hh)) if (ok(fit[[k]])) out[[hh[[k]]]] <- fit[[k]] }
  if (is.list(fit$tau_more)) for (k in names(fit$tau_more)) if (ok(fit$tau_more[[k]])) out[[k]] <- fit$tau_more[[k]]
  out
}

# The notes as one paragraph (the fits' printed output, and the app's note)
.boundary_text <- function(notes) {
  if (!length(notes)) return(character(0))
  paste0("Note: on the boundary of the parameter space: ", paste(notes, collapse = "; "),
         ". The likelihood is nearly flat there, so these variances and covariances are poorly determined, ",
         "and other programs may stop at somewhat different values; a simpler random part (dropping that random effect, ",
         "or its covariances) usually fits about as well.")
}

# (serve() turns it off: the app shows the note under the results, for both engines)
.print_boundary <- function(x) {
  if (isFALSE(getOption("hlmsteps.print_boundary"))) return(invisible(NULL))
  b <- tryCatch(.boundary_text(boundary_check(x)), error = function(e) character(0))
  if (length(b)) cat("\n", paste(strwrap(b, width = 90), collapse = "\n"), "\n", sep = "")
  invisible(NULL)
}
