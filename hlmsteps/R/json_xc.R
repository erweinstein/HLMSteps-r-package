# JSON interface for HCM3 (rows crossed with columns nested in clusters) and HLMHCM
# (level-2 units within cells of rows by columns) fits, used by the HLMSteps app.
# (Non-ASCII characters are written as \u escapes.)

# a term of an equation: symbol, subscript and the variables it multiplies
.xt <- function(sym, sub, vars = list()) {
  vars <- Filter(Negate(is.null), vars)
  t <- list(sym = sym, sub = sub)
  if (length(vars)) { t$var <- vars[[1]]$var; t$vsub <- vars[[1]]$vsub; t$center <- vars[[1]]$center
    if (length(vars) > 1) t$times <- vars[-1] }
  t
}
.xv <- function(var, vsub, center = "none") list(var = toupper(var), vsub = vsub, center = .or(center, "none"))

# HCM3: level-1, level-2 (j = row, k = column, l = cluster), level-3 and combined equations as MathML
.h3_equations_mml <- function(spec) {
  G <- .greek(); P <- names(spec$eq); l1 <- spec$l1; d <- "\u03b4"; th <- "\u03b8"
  fam <- .or(spec$settings$family, "normal")
  Y <- if (fam == "normal") list(sym = toupper(spec$outcome), sub = "ijkl", var = TRUE) else list(sym = "\u03b7", sub = "ijkl")
  xvar <- function(p) if (p > 0) .xv(l1$var[p], "ijkl", l1$center[p])
  t1 <- c(list(.xt(G$p, "0jkl")), lapply(seq_len(nrow(l1)), function(p) .xt(G$p, paste0(p, "jkl"), list(xvar(p)))))
  if (fam == "normal") t1 <- c(t1, list(.xt("e", "ijkl")))
  l2 <- list(); l3 <- list(); comb <- list(); rnd <- list()
  for (p in seq_along(P) - 1) {
    eq <- spec$eq[[P[p + 1]]]; tm <- .h3_terms(eq); x <- xvar(p)
    rhs <- list(); ir <- 0; ic <- 0
    for (t in seq_len(nrow(tm))) {
      kind <- tm$kind[t]
      w <- if (kind == "row") .xv(tm$var[t], "j") else if (kind == "col") .xv(tm$var[t], "kl")
      if (kind == "theta") { lhs <- list(sym = th, sub = paste0(p, "l")); rhs <- c(rhs, list(.xt(th, paste0(p, "l")))) }
      else if (kind == "row") { ir <- ir + 1; lhs <- list(sym = G$g, sub = paste0(p, ir, "l")); rhs <- c(rhs, list(.xt(G$g, paste0(p, ir, "l"), list(w))))
        if (tm$var[t] %in% eq$row_pr) { rr <- .xt("c", paste0(p, ir, "kl"), list(w)); rhs <- c(rhs, list(rr)); rnd <- c(rnd, list(.xt("c", paste0(p, ir, "kl"), list(w, x)))) } }
      else { ic <- ic + 1; lhs <- list(sym = G$b, sub = paste0(p, ic, "l")); rhs <- c(rhs, list(.xt(G$b, paste0(p, ic, "l"), list(w))))
        if (tm$var[t] %in% eq$col_pr) { rr <- .xt("b", paste0(p, ic, "j"), list(w)); rhs <- c(rhs, list(rr)); rnd <- c(rnd, list(.xt("b", paste0(p, ic, "j"), list(w, x)))) } }
      e3 <- .h3_l3(eq, tm$name[t]); ti <- t - 1
      r3 <- list(.xt(d, paste0(p, ti, "0"))); comb <- c(comb, list(.xt(d, paste0(p, ti, "0"), list(w, x))))
      for (s in seq_along(e3$preds)) {
        z <- .xv(e3$preds[s], "l")
        r3 <- c(r3, list(.xt(d, paste0(p, ti, s), list(z)))); comb <- c(comb, list(.xt(d, paste0(p, ti, s), list(z, w, x))))
        if (e3$preds[s] %in% e3$preds_random) { r3 <- c(r3, list(.xt("b", paste0(p, ti, s, "j"), list(z)))); rnd <- c(rnd, list(.xt("b", paste0(p, ti, s, "j"), list(z, w, x)))) }
      }
      if (isTRUE(e3$random)) { r3 <- c(r3, list(.xt("d", paste0(p, ti, "l")))); rnd <- c(rnd, list(.xt("d", paste0(p, ti, "l"), list(w, x)))) }
      l3[[length(l3) + 1]] <- list(lhs = lhs, terms = r3)
    }
    if (isTRUE(eq$row_random)) { rhs <- c(rhs, list(.xt("b", paste0(p, "0j")))); rnd <- c(rnd, list(.xt("b", paste0(p, "0j"), list(x)))) }
    if (isTRUE(eq$col_random)) { rhs <- c(rhs, list(.xt("c", paste0(p, "0kl")))); rnd <- c(rnd, list(.xt("c", paste0(p, "0kl"), list(x)))) }
    l2[[length(l2) + 1]] <- list(lhs = list(sym = G$p, sub = paste0(p, "jkl")), terms = rhs)
  }
  all <- c(comb, rnd); if (fam == "normal") all <- c(all, list(.xt("e", "ijkl")))
  list(levels = list(list(level = 1, mathml = .mml_block(list(list(lhs = Y, terms = t1)))),
                     list(level = 2, mathml = .mml_block(l2)), list(level = 3, mathml = .mml_block(l3))),
       combined = .mml_wrapped(list(lhs = Y, terms = all), per = 3),
       text = .h3_equations(spec))
}

# HLMHCM: level-1 (m), level-2 (i, within cells), row/column (j = row, k = column) and combined equations
.hh_equations_mml <- function(spec) {
  G <- .greek(); P <- names(spec$eq); l1 <- spec$l1; ps <- "\u03c8"; th <- "\u03b8"
  fam <- .or(spec$settings$family, "normal")
  Y <- if (fam == "normal") list(sym = toupper(spec$outcome), sub = "mijk", var = TRUE) else list(sym = "\u03b7", sub = "mijk")
  xvar <- function(p) if (p > 0) .xv(l1$var[p], "mijk", l1$center[p])
  t1 <- c(list(.xt(ps, "0ijk")), lapply(seq_len(nrow(l1)), function(p) .xt(ps, paste0(p, "ijk"), list(xvar(p)))))
  if (fam == "normal") t1 <- c(t1, list(.xt("\u03b5", "mijk")))
  l2 <- list(); l3 <- list(); comb <- list(); rnd <- list()
  for (p in seq_along(P) - 1) {
    eq <- spec$eq[[P[p + 1]]]; x <- xvar(p)
    cen <- function(v) if (length(eq$center) && !is.na(eq$center[v])) eq$center[v] else "none"
    q2 <- c(list(NULL), lapply(eq$l2, function(v) .xv(v, "ijk", cen(v))))
    rhs <- lapply(seq_along(q2) - 1, function(q) .xt(G$p, paste0(p, q, "jk"), list(q2[[q + 1]])))
    if (isTRUE(eq$random)) { rhs <- c(rhs, list(.xt("e", paste0(p, "ijk")))); rnd <- c(rnd, list(.xt("e", paste0(p, "ijk"), list(x)))) }
    l2[[length(l2) + 1]] <- list(lhs = list(sym = ps, sub = paste0(p, "ijk")), terms = rhs)
    for (q in seq_along(eq$rc) - 1) {
      rc <- eq$rc[[q + 1]]; w <- q2[[q + 1]]
      r3 <- list(.xt(th, paste0(p, q))); comb <- c(comb, list(.xt(th, paste0(p, q), list(w, x))))
      for (s in seq_along(rc$row)) { z <- .xv(rc$row[s], "j")
        r3 <- c(r3, list(.xt(G$g, paste0(p, q, s), list(z)))); comb <- c(comb, list(.xt(G$g, paste0(p, q, s), list(z, w, x))))
        if (rc$row[s] %in% rc$row_pr) { r3 <- c(r3, list(.xt("c", paste0(p, q, s, "k"), list(z)))); rnd <- c(rnd, list(.xt("c", paste0(p, q, s, "k"), list(z, w, x)))) } }
      for (s in seq_along(rc$col)) { z <- .xv(rc$col[s], "k")
        r3 <- c(r3, list(.xt(G$b, paste0(p, q, s), list(z)))); comb <- c(comb, list(.xt(G$b, paste0(p, q, s), list(z, w, x))))
        if (rc$col[s] %in% rc$col_pr) { r3 <- c(r3, list(.xt("b", paste0(p, q, s, "j"), list(z)))); rnd <- c(rnd, list(.xt("b", paste0(p, q, s, "j"), list(z, w, x)))) } }
      if (isTRUE(rc$row_random)) { r3 <- c(r3, list(.xt("b", paste0(p, q, "0j")))); rnd <- c(rnd, list(.xt("b", paste0(p, q, "0j"), list(w, x)))) }
      if (isTRUE(rc$col_random)) { r3 <- c(r3, list(.xt("c", paste0(p, q, "0k")))); rnd <- c(rnd, list(.xt("c", paste0(p, q, "0k"), list(w, x)))) }
      l3[[length(l3) + 1]] <- list(lhs = list(sym = G$p, sub = paste0(p, q, "jk")), terms = r3)
    }
  }
  all <- c(comb, rnd); if (fam == "normal") all <- c(all, list(.xt("\u03b5", "mijk")))
  list(levels = list(list(level = 1, mathml = .mml_block(list(list(lhs = Y, terms = t1)))),
                     list(level = 2, mathml = .mml_block(l2)), list(level = 3, mathml = .mml_block(l3))),
       combined = .mml_wrapped(list(lhs = Y, terms = all), per = 3),
       text = .hh_equations(spec))
}

# results of an HCM3 or HLMHCM fit as plain lists: fixed effects with HLM-style
# headings and labels, variance components by classification, the tau matrices
.xc_results <- function(fit) {
  sp <- fit$spec; P <- names(sp$eq); hh <- inherits(fit, "hlm_hlmhcm_fit"); G <- .greek()
  se <- sqrt(diag(fit$vcov)); z <- fit$gamma / se
  coefname <- function(k) if (k == "INTRCPT") "INTRCPT1" else k
  prev <- ""; fixed <- list()
  for (i in seq_along(fit$gamma)) {
    nm <- names(fit$gamma)[i]; parts <- strsplit(nm, "/", fixed = TRUE)[[1]]
    p <- match(parts[1], P) - 1; eq <- sp$eq[[parts[1]]]
    if (!hh) {
      tm <- .h3_terms(eq); ti <- match(parts[2], tm$name) - 1
      kind <- tm$kind[ti + 1]
      l2sym <- switch(kind, theta = paste0("\u03b8", p), row = paste0(G$g, p, sum(tm$kind[seq_len(ti + 1)] == "row")),
                      col = paste0(G$b, p, sum(tm$kind[seq_len(ti + 1)] == "col")))
      l2lab <- switch(kind, theta = "THETA", row = paste0(parts[2], " (row)"), col = paste0(parts[2], " (column)"))
      e3 <- .h3_l3(eq, parts[2]); s <- if (parts[3] == "INTRCPT") 0 else match(parts[3], toupper(e3$preds))
      label <- paste0(if (parts[3] == "INTRCPT") "INTRCPT3" else parts[3], ", \u03b4", p, ti, s)
      head <- paste0("For ", coefname(parts[1]), " ", G$p, p, ", ", l2lab, " ", l2sym)
    } else {
      q <- match(parts[2], names(eq$rc)) - 1; rc <- eq$rc[[parts[2]]]
      if (parts[3] == "INTERCEPT") label <- paste0("INTERCEPT, \u03b8", p, q)
      else if (parts[3] %in% toupper(rc$row)) label <- paste0(parts[3], " (row), ", G$g, p, q, match(parts[3], toupper(rc$row)))
      else label <- paste0(parts[3], " (column), ", G$b, p, q, match(parts[3], toupper(rc$col)))
      head <- paste0("For ", coefname(parts[1]), " \u03c8", p, ", ", parts[2], " ", G$p, p, q)
    }
    fixed[[i]] <- list(heading = if (head != prev) head, label = label, coef = parts[1], effect = nm,
                       coefficient = unname(fit$gamma[i]), se = unname(se[i]), t = unname(z[i]), df = unname(fit$df[i]),
                       p = unname(p_t(z[i], fit$df[i])))
    prev <- head
  }
  ch <- fit$chisq
  vc <- list()
  add <- function(Tm, chi, dfs, side) if (length(Tm)) for (k in seq_len(nrow(Tm))) {
    nm <- rownames(Tm)[k]; cv <- if (!is.null(chi)) unname(chi[nm]) else NA
    dv <- if (!is.null(dfs)) unname(if (!is.null(names(dfs)) && nm %in% names(dfs)) dfs[nm] else dfs[min(k, length(dfs))]) else NA
    if (isTRUE(is.na(cv))) cv <- NULL
    vc[[length(vc) + 1]] <<- list(effect = nm, side = side, variance = Tm[k, k], sd = sqrt(Tm[k, k]),
                                  df = if (!is.null(cv)) dv, chisq = cv, p = if (!is.null(cv)) unname(p_chisq(cv, dv)))
  }
  mat <- function(m, title) if (length(m)) list(title = title, names = as.list(rownames(m)), values = lapply(seq_len(nrow(m)), function(i) as.list(unname(m[i, ]))))
  if (hh) {
    add(fit$tau, ch$level2, ch$level2_df, "level2"); add(fit$omega, ch$row, ch$row_df, "row"); add(fit$delta, ch$col, ch$col_df, "col")
    mats <- list(mat(fit$tau, "\u03c4 (level 2, e)"), mat(fit$omega, "\u03a9 (rows, b)"), mat(fit$delta, "\u0394 (columns, c)"))
  } else {
    add(fit$tau_row, ch$row, ch$row_df, "row"); add(fit$tau_col, ch$col, ch$col_df, "col"); add(fit$tau_clus, ch$cluster, ch$cluster_df, "cluster")
    mats <- list(mat(fit$tau_row, paste0(G$t, G$p, " (rows, b)")), mat(fit$tau_col, paste0(G$t, G$b, " (columns, c)")),
                 mat(fit$tau_clus, paste0(G$t, G$g, " (clusters, d)")))
  }
  list(model = if (hh) "HLMHCM" else "HCM3", method = fit$method, family = .or(fit$family, "normal"),
       n = fit$n, rows = fit$rows, cols = fit$cols, clusters = fit$clusters, n2 = fit$n2,
       cumulative = if (!hh) isTRUE(fit$cumulative),
       iterations = iteration_info(fit),
       equations = if (hh) .hh_equations(sp) else .h3_equations(sp), fixed = fixed,
       sigma2 = if (isTRUE(is.finite(fit$sigma2))) fit$sigma2, variance = vc, matrices = Filter(Negate(is.null), mats),
       deviance = if (isTRUE(is.finite(fit$deviance))) fit$deviance, npar = fit$npar,
       text = utils::capture.output(print(fit)))
}
