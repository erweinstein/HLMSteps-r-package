# JSON interface for cross-classified (HCM2) models, used by the HLMSteps app.

#' Cross-classified (HCM2) model specification from a plain list
#'
#' The cross-classified counterpart of [hlm_spec_from_list()]: `outcome`;
#' optional `distribution` (`family`); `level1` (a list of `var`, `center`);
#' `equations` (one per coefficient: `coef`, `row` and `col` predictors,
#' `row_random`, `col_random`, and optionally `row_random_predictors`,
#' `col_random_predictors`); `estimation` (`method`, "ML" or "REML").
#'
#' HCM3 data (with clusters): each equation may also have `l3`, a list of
#' cluster equations (`l2coef`, "intercept" or a row or column predictor of
#' that equation; `predictors`; `random`; `predictors_random`), and
#' `estimation` may have `cumulative`. HLMHCM data (with a level-2 file): each
#' equation has `l2` (level-2 predictors), `l2_center` and `l2_random`; its
#' `row`, `col` and random flags then belong to the level-2 intercept, and `rc`
#' lists the row/column equations of the level-2 predictors' coefficients
#' (`l2coef`, `row`, `col`, `row_random`, `col_random`). HCM3 and HLMHCM use full ML.
#' @param x list (for example from `jsonlite::fromJSON(..., simplifyVector = FALSE)`).
#' @param data data from [hlm_data_crossed()].
#' @return A specification for [run_crossed()]; `crossed_spec_to_list()`
#'   turns one back into a list.
#' @export
crossed_spec_from_list <- function(x, data) {
  if (identical(data$levels, "mm")) return(mm_spec_from_list(x, data))
  if (is.null(x$outcome)) stop("choose the outcome")
  kind <- .or(data$levels, "crossed")
  spec <- hlm_model_crossed(data, x$outcome)
  ds <- x$distribution; fam <- ds$family
  if (!is.null(fam) && !identical(fam, "normal"))
    spec <- outcome_distribution(spec, fam, exposure = ds$exposure, trials = ds$trials,
                                 categories = ds$categories, overdispersion = isTRUE(ds$overdispersion))
  if (isTRUE(fam %in% c("zip", "zinb")) && !is.null(ds$zero_inflation))
    spec <- zero_inflation(spec, predictors = as.character(unlist(ds$zero_inflation$predictors)), random = isTRUE(ds$zero_inflation$random))
  if (!is.null(x$estimation$snuts)) spec$settings$snuts <- x$estimation$snuts
  for (v in .as_records(x$level1)) spec <- level1_crossed(spec, v$var, center = .or(v$center, "none"))
  ch <- function(z) as.character(unlist(z))
  rc <- function(spec, coef, e, l2coef = NULL)
    level2_crossed(spec, coef, row_predictors = ch(e[["row"]]), col_predictors = ch(e[["col"]]),
                   row_random = e[["row_random"]], col_random = e[["col_random"]],
                   row_predictors_random = ch(e[["row_random_predictors"]]), col_predictors_random = ch(e[["col_random_predictors"]]),
                   l2coef = l2coef)
  for (e in .as_records(x$equations)) {
    coef <- .or(e[["coef"]], "intercept")
    if (kind == "hlmhcm") {
      # HLMHCM: the level-2 (within-cell) equation first, then a row/column equation for each of its coefficients
      spec <- level2_within(spec, coef, predictors = ch(e[["l2"]]), center = .or(e[["l2_center"]], "none"), random = e[["l2_random"]])
      spec <- rc(spec, coef, e)
      for (r in .as_records(e[["rc"]])) spec <- rc(spec, coef, r, l2coef = .or(r[["l2coef"]], "intercept"))
    } else {
      spec <- rc(spec, coef, e)
      if (kind == "hcm3") for (l3 in .as_records(e[["l3"]]))
        spec <- level3_crossed(spec, coef, .or(l3[["l2coef"]], "intercept"), predictors = ch(l3[["predictors"]]), random = isTRUE(l3[["random"]]),
                               predictors_random = ch(l3[["predictors_random"]]))
    }
  }
  uc <- ch(x$unit_center)
  if (length(uc)) spec <- center_units_crossed(spec, uc)
  spec$settings$method <- if (kind == "crossed") .or(x$estimation$method, "ML") else "ML"
  if (kind == "hcm3") spec$settings$cumulative <- isTRUE(x$estimation$cumulative)
  if (isTRUE(x$cells_random)) spec <- interaction_crossed(spec)
  spec
}

#' @rdname crossed_spec_from_list
#' @param spec a cross-classified specification.
#' @export
crossed_spec_to_list <- function(spec) {
  if (inherits(spec, "hlm_spec_mm")) return(mm_spec_to_list(spec))
  nm <- function(k) if (k == "INTRCPT") "intercept" else tolower(k)
  kind <- .or(spec$data$levels, "crossed")
  rcl <- function(e) list(row = as.list(e$row), col = as.list(e$col), row_random = isTRUE(e$row_random), col_random = isTRUE(e$col_random),
                          row_random_predictors = as.list(e$row_pr), col_random_predictors = as.list(e$col_pr))
  eqs <- lapply(names(spec$eq), function(k) { e <- spec$eq[[k]]
    if (kind == "hlmhcm") {
      out <- c(list(coef = nm(k), l2 = as.list(e$l2), l2_center = if (length(e$center)) unname(e$center[1]) else "none",
                    l2_random = isTRUE(e$random)), rcl(e$rc[["INTRCPT2"]]))
      others <- setdiff(names(e$rc), "INTRCPT2")
      out$rc <- lapply(others, function(q) c(list(l2coef = tolower(q)), rcl(e$rc[[q]])))
      return(out)
    }
    out <- c(list(coef = nm(k)), rcl(e))
    if (kind == "hcm3") out$l3 <- lapply(names(e$l3), function(q) { z <- e$l3[[q]]
      list(l2coef = if (q == "THETA") "intercept" else tolower(q), predictors = as.list(z$preds), random = isTRUE(z$random),
           predictors_random = as.list(z$preds_random)) })
    out })
  st <- spec$settings
  dist <- if (!is.null(st$family)) Filter(Negate(is.null), list(family = st$family, trials = st$trials, exposure = st$exposure,
                                                              categories = st$categories, overdispersion = st$overdispersion,
                                                              zero_inflation = if (!is.null(st$zi)) list(predictors = as.list(st$zi$predictors), random = isTRUE(st$zi$random))))
  list(outcome = spec$outcome, distribution = dist,
       level1 = lapply(seq_len(nrow(spec$l1)), function(i) list(var = spec$l1$var[i], center = spec$l1$center[i])),
       equations = eqs, unit_center = if (length(spec$settings$unit_center)) as.list(spec$settings$unit_center),
       cells_random = if (isTRUE(spec$settings$cells)) TRUE,
       estimation = c(list(method = spec$settings$method), if (kind == "hcm3") list(cumulative = isTRUE(spec$settings$cumulative))))
}

#' Results of a cross-classified fit as plain lists
#'
#' @param fit a fit from [run_crossed()] (HCM2, HCM3 or HLMHCM).
#' @return A list: the equations (as text lines), the fixed effects (each with
#'   its coefficient, term and level), sigma^2, the row and column tau matrices,
#'   the variance-component chi-squares, deviance, counts and the printed output.
#' @export
crossed_results <- function(fit) {
  if (inherits(fit, "hlm_snuts_fit")) return(.snuts_results(fit))
  if (inherits(fit, "hlm_mm_fit")) return(mm_results(fit))
  if (inherits(fit, "hlm_hcm3_fit") || inherits(fit, "hlm_hlmhcm_fit")) return(.xc_results(fit))
  sp <- fit$spec; P <- names(sp$eq)
  info <- list()
  for (p in seq_along(P)) { e <- sp$eq[[P[p]]]
    info[[length(info) + 1]] <- list(coef = P[p], term = "INTRCPT", type = "intercept")
    for (v in e$row) info[[length(info) + 1]] <- list(coef = P[p], term = toupper(v), type = "row")
    for (v in e$col) info[[length(info) + 1]] <- list(coef = P[p], term = toupper(v), type = "col") }
  if (inherits(fit, "hlm_crossed_cat_fit")) {
    # ordinal: the thresholds after the fixed effects; multinomial: each category's fixed effects in turn
    Cc <- fit$categories - 1
    info <- if (identical(fit$family, "multinomial")) unlist(lapply(seq_len(Cc) - 1, function(m) lapply(info, function(z) c(z, list(category = m)))), recursive = FALSE)
            else c(info, lapply(seq_len(Cc - 1) + 1, function(m) list(coef = "THRESHOLD", term = paste0("THOLD", m), type = "threshold")))
  }
  se <- sqrt(diag(fit$vcov)); dfx <- fit$df; ss <- fit$small_sample
  if (!is.null(ss)) { se <- ss$se; dfx <- ss$df }
  z <- fit$gamma / se
  fixed <- lapply(seq_along(fit$gamma), function(i) c(info[[i]], list(effect = names(fit$gamma)[i], coefficient = unname(fit$gamma[i]),
    se = unname(se[i]), t = unname(z[i]), df = unname(dfx[i]), p = unname(p_t(z[i], dfx[i])))))
  mat <- function(m) if (length(m)) list(names = as.list(rownames(m)), values = lapply(seq_len(nrow(m)), function(i) as.list(unname(m[i, ]))))
  vc <- list()
  add <- function(Tm, chi, dfs, side) if (length(Tm)) for (k in seq_len(nrow(Tm)))
    vc[[length(vc) + 1]] <<- list(effect = rownames(Tm)[k], side = side, variance = Tm[k, k], sd = sqrt(Tm[k, k]),
                                  df = if (!is.null(dfs)) unname(dfs[k]), chisq = if (!is.null(chi)) unname(chi[k]),
                                  p = if (!is.null(chi)) unname(p_chisq(chi[k], dfs[k])))
  add(fit$tau_row, fit$chisq$row, fit$chisq$row_dfs, "row"); add(fit$tau_col, fit$chisq$col, fit$chisq$col_dfs, "col"); add(fit$tau_cell, NULL, NULL, "cell")
  list(model = "HCM2", method = fit$method, family = .or(fit$family, "normal"), categories = fit$categories, n = fit$n, rows = fit$rows, cols = fit$cols,
       iterations = iteration_info(fit),
       equations = .cc_equations(sp), fixed = fixed, sigma2 = if (isTRUE(is.finite(fit$sigma2))) fit$sigma2,
       tau_row = mat(fit$tau_row), tau_col = mat(fit$tau_col), tau_cell = mat(fit$tau_cell), cells = fit$cells, variance = vc,
       lrt = if (length(fit$lrt)) unname(fit$lrt), df_method = if (!is.null(ss)) ss$method, df_boundary = if (!is.null(ss)) isTRUE(ss$boundary),
       interpretation = if (fit$method %in% c("ML", "REML") && isTRUE(is.finite(fit$sigma2))) .cc_interpret(fit),
       deviance = if (isTRUE(is.finite(fit$deviance))) fit$deviance, npar = fit$npar,
       laplace = if (inherits(fit, "hlm_crossed_lap_fit")) .slap_results(fit),
       text = utils::capture.output(print(fit)))
}

#' @rdname crossed_spec_from_list
#' @return `crossed_equations()`: the level-1, level-2 (row and column) and
#'   combined equations as MathML, like [hlm_equations()].
#' @export
crossed_equations <- function(spec) {
  if (inherits(spec, "hlm_spec_mm")) return(mm_equations(spec))
  if (identical(spec$data$levels, "hcm3")) return(.h3_equations_mml(spec))
  if (identical(spec$data$levels, "hlmhcm")) return(.hh_equations_mml(spec))
  G <- .greek(); P <- names(spec$eq); l1 <- spec$l1
  Y <- list(sym = toupper(spec$outcome), sub = "ijk", var = TRUE)
  fam <- .or(spec$settings$family, "normal")
  if (fam != "normal") Y <- list(sym = "\u03b7", sub = "ijk")
  pi_t <- function(p) list(sym = G$p, sub = paste0(p, "jk"))
  xvar <- function(p) if (p > 0) list(var = toupper(l1$var[p]), vsub = "ijk", center = l1$center[p])
  t1 <- c(list(pi_t(0)), lapply(seq_len(nrow(l1)), function(p) c(pi_t(p), xvar(p))))
  if (fam == "normal") t1 <- c(t1, list(list(sym = "e", sub = "ijk")))
  lev1 <- list(lhs = Y, terms = t1)
  l2 <- list(); comb <- list(); rnd <- list()
  for (p in seq_along(P) - 1) {
    e <- spec$eq[[P[p + 1]]]; xt <- xvar(p)
    times <- if (!is.null(xt)) list(xt) else list()
    tt <- list(list(sym = "\u03b8", sub = as.character(p)))
    rr <- list()
    for (s in seq_along(e$row)) {
      w <- list(var = toupper(e$row[s]), vsub = "j", center = "none")
      tt[[length(tt) + 1]] <- c(list(sym = G$g, sub = paste0(p, s)), w)
      if (e$row[s] %in% e$row_pr) rr[[length(rr) + 1]] <- c(list(sym = "c", sub = paste0(p, s, "k")), w)
    }
    for (s in seq_along(e$col)) {
      w <- list(var = toupper(e$col[s]), vsub = "k", center = "none")
      tt[[length(tt) + 1]] <- c(list(sym = G$b, sub = paste0(p, s)), w)
      if (e$col[s] %in% e$col_pr) rr[[length(rr) + 1]] <- c(list(sym = "b", sub = paste0(p, s, "j")), w)
    }
    if (isTRUE(e$row_random)) rr[[length(rr) + 1]] <- list(sym = "b", sub = paste0(p, "0j"))
    if (isTRUE(e$col_random)) rr[[length(rr) + 1]] <- list(sym = "c", sub = paste0(p, "0k"))
    if (p == 0 && isTRUE(spec$settings$cells)) rr[[length(rr) + 1]] <- list(sym = "d", sub = "0jk")
    l2[[length(l2) + 1]] <- list(lhs = pi_t(p), terms = c(tt, rr))
    # combined: each level-2 term times the level-1 predictor it belongs to
    withx <- function(t) { if (!is.null(xt)) { if (is.null(t$var)) { t$var <- xt$var; t$vsub <- xt$vsub; t$center <- xt$center } else t$times <- list(xt) }; t }
    comb <- c(comb, lapply(tt, withx)); rnd <- c(rnd, lapply(rr, withx))
  }
  all <- c(comb, rnd); if (fam == "normal") all <- c(all, list(list(sym = "e", sub = "ijk")))
  list(levels = list(list(level = 1, mathml = .mml_block(list(lev1))), list(level = 2, mathml = .mml_block(l2))),
       combined = .mml_wrapped(list(lhs = Y, terms = all), per = 3),
       text = .cc_equations(spec))
}
