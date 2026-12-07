# JSON support for four-level models (HLM4): structured equations, the model as a
# list, and the extra parts of the results. Used by hlm_equations(),
# hlm_spec_to_list(), hlm_spec_from_list() and hlm_results().

# The level-k equations of a four-level model, structured as hlm_equations() does
# for two and three levels. Notation as in HLM4:
#   Y_ijkl = pi_0jkl + pi_1jkl a_ijkl + ... + e_ijkl
#   pi_pjkl = beta_p0kl + beta_pqkl X_qjkl + ... + r_pjkl
#   beta_pqkl = gamma_pq0l + gamma_pqsl W_skl + ... + u_pqkl
#   gamma_pqsl = delta_pqs0 + delta_pqst V_tl + ... + v_pqsl
.h4_equations_structured <- function(spec, text) {
  G <- list(p = "\u03c0", b = "\u03b2", g = "\u03b3", d = "\u03b4")
  term <- function(sym, sub, var = NULL, vsub = NULL, center = "none", kind = "fixed")
    Filter(Negate(is.null), list(sym = sym, sub = sub, var = var, vsub = vsub, center = center, kind = kind))
  var1 <- function(key) toupper(spec$l1$var[toupper(spec$l1$var) == key][1])
  cen1 <- function(key) spec$l1$center[toupper(spec$l1$var) == key][1]
  x <- function(var, vsub, center) list(var = var, vsub = vsub, center = center)
  nonnormal <- !identical(.or(spec$settings$family, "normal"), "normal")
  lhs1 <- if (nonnormal) list(sym = "\u03b7", sub = "ijkl") else list(sym = toupper(spec$outcome), sub = "ijkl", var = TRUE)
  L1 <- list(); L2 <- list(); L3 <- list(); L4 <- list(); comb <- list(); rand <- list()
  for (key in .P(spec)) {
    p <- .pnum(spec, key); eq2 <- spec$l2[[key]]
    x1 <- if (key == "INTRCPT") NULL else x(var1(key), "ijkl", cen1(key))
    L1[[length(L1) + 1]] <- if (is.null(x1)) term(G$p, paste0(p, "jkl")) else term(G$p, paste0(p, "jkl"), x1$var, "ijkl", x1$center)
    t2 <- .eq_terms(eq2); tt2 <- list()
    for (a in seq_along(t2)) {
      q <- t2[[a]]
      x2 <- if (q == 0) NULL else x(toupper(eq2$preds[q]), "jkl", eq2$center[[q]])
      tt2[[length(tt2) + 1]] <- if (is.null(x2)) term(G$b, paste0(p, q, "kl")) else term(G$b, paste0(p, q, "kl"), x2$var, "jkl", x2$center)
      k3 <- paste(key, names(t2)[a], sep = "/"); eq3 <- spec$l3[[k3]]
      t3 <- .eq_terms(eq3); tt3 <- list()
      for (b in seq_along(t3)) {
        s <- t3[[b]]
        x3 <- if (s == 0) NULL else x(toupper(eq3$preds[s]), "kl", eq3$center[[s]])
        tt3[[length(tt3) + 1]] <- if (is.null(x3)) term(G$g, paste0(p, q, s, "l")) else term(G$g, paste0(p, q, s, "l"), x3$var, "kl", x3$center)
        k4 <- paste(k3, names(t3)[b], sep = "/"); eq4 <- spec$l4[[k4]]
        t4 <- .eq_terms(eq4); tt4 <- list()
        for (cc in seq_along(t4)) {
          tn <- t4[[cc]]
          x4 <- if (tn == 0) NULL else x(toupper(eq4$preds[tn]), "l", eq4$center[[tn]])
          tt4[[length(tt4) + 1]] <- if (is.null(x4)) term(G$d, paste0(p, q, s, tn)) else term(G$d, paste0(p, q, s, tn), x4$var, "l", x4$center)
          comb[[length(comb) + 1]] <- c(tt4[[length(tt4)]], list(times = Filter(Negate(is.null), list(x3, x2, x1))))
        }
        if (isTRUE(eq4$random)) {
          tt4[[length(tt4) + 1]] <- term("v", paste0(p, q, s, "l"), kind = "random")
          rand[[length(rand) + 1]] <- c(term("v", paste0(p, q, s, "l"), kind = "random"), list(times = Filter(Negate(is.null), list(x3, x2, x1))))
        }
        L4[[length(L4) + 1]] <- list(lhs = list(sym = G$g, sub = paste0(p, q, s, "l")), terms = tt4)
      }
      if (isTRUE(eq3$random)) {
        tt3[[length(tt3) + 1]] <- term("u", paste0(p, q, "kl"), kind = "random")
        rand[[length(rand) + 1]] <- c(term("u", paste0(p, q, "kl"), kind = "random"), list(times = Filter(Negate(is.null), list(x2, x1))))
      }
      L3[[length(L3) + 1]] <- list(lhs = list(sym = G$b, sub = paste0(p, q, "kl")), terms = tt3)
    }
    if (isTRUE(eq2$random)) {
      tt2[[length(tt2) + 1]] <- term("r", paste0(p, "jkl"), kind = "random")
      rand[[length(rand) + 1]] <- c(term("r", paste0(p, "jkl"), kind = "random"), list(times = Filter(Negate(is.null), list(x1))))
    }
    L2[[length(L2) + 1]] <- list(lhs = list(sym = G$p, sub = paste0(p, "jkl")), terms = tt2)
  }
  if (!nonnormal) {
    L1[[length(L1) + 1]] <- term("e", "ijkl", kind = "random")
    rand[[length(rand) + 1]] <- term("e", "ijkl", kind = "random")
  }
  lev <- list(list(name = "Level-1 model", equations = list(list(lhs = lhs1, terms = L1))),
              list(name = "Level-2 model", equations = L2), list(name = "Level-3 model", equations = L3),
              list(name = "Level-4 model", equations = L4))
  if (nonnormal) {
    fam <- spec$settings$family
    lev[[1]]$link <- switch(fam, bernoulli = , binomial = "logit", poisson = "log")
    y <- toupper(spec$outcome)
    lev[[1]]$preamble <- switch(fam,
      bernoulli = c(paste0("Prob(", y, "_ijkl = 1 | \u03c0_jkl) = \u03c6_ijkl"), "log[\u03c6_ijkl/(1 - \u03c6_ijkl)] = \u03b7_ijkl"),
      binomial = c(paste0(y, "_ijkl | \u03c0_jkl ~ Binomial(", toupper(.or(spec$settings$trials, "n")), "_ijkl, \u03c6_ijkl)"),
                   "log[\u03c6_ijkl/(1 - \u03c6_ijkl)] = \u03b7_ijkl"),
      poisson = c(paste0("E(", y, "_ijkl | \u03c0_jkl) = \u03bb_ijkl"), "log[\u03bb_ijkl] = \u03b7_ijkl"))
    lev[[1]]$preamble_mathml <- .mml_preamble(fam, toupper(spec$outcome), "ijkl", G$p, "jkl",
                                              if (!is.null(spec$settings$trials)) toupper(spec$settings$trials))
  }
  for (i in seq_along(lev)) {
    lev[[i]]$mathml <- .mml_block(lev[[i]]$equations)
    for (k in seq_along(lev[[i]]$equations)) lev[[i]]$equations[[k]]$mathml <- .mml_block(list(lev[[i]]$equations[[k]]))
  }
  combined <- list(lhs = lhs1, terms = c(comb, rand))
  list(structured = TRUE, levels = lev, combined = c(combined, list(mathml = .mml_wrapped(combined))),
       notes = as.list(text[grepl("has been centered", text)]), text = text)
}

# The level-3 and level-4 equations of a four-level spec, as lists (for hlm_spec_to_list).
.h4_spec_lists <- function(spec, vname) {
  pred <- function(eq, z) if (z == "INTRCPT") "intercept" else unname(eq$preds[toupper(eq$preds) == z][1])
  l3 <- lapply(names(spec$l3), function(nm) {
    z <- strsplit(nm, "/")[[1]]; eq <- spec$l3[[nm]]
    list(coef = vname(z[1]), l2coef = pred(spec$l2[[z[1]]], z[2]), predictors = as.list(eq$preds),
         center = as.list(unname(eq$center)), random = isTRUE(eq$random), intercept = .has_int(eq))
  })
  l4 <- lapply(names(spec$l4), function(nm) {
    z <- strsplit(nm, "/")[[1]]; eq <- spec$l4[[nm]]
    list(coef = vname(z[1]), l2coef = pred(spec$l2[[z[1]]], z[2]), l3coef = pred(spec$l3[[paste(z[1], z[2], sep = "/")]], z[3]),
         predictors = as.list(eq$preds), center = as.list(unname(eq$center)), random = isTRUE(eq$random), intercept = .has_int(eq))
  })
  list(level3 = l3, level4 = l4)
}

# ------------------------------------------------------------------ odds ratios and categorical outcomes

# exp(coefficient) with a 95% interval (t on the effect's d.f.), added to each fixed-effect
# row of a non-normal model: odds ratios (logit link) or event-rate ratios (log link), as HLM prints them.
.with_ratios <- function(rows) {
  lapply(rows, function(r) {
    if (is.null(r$coefficient) || is.null(r$se) || !is.finite(r$se)) return(r)
    q <- stats::qt(0.975, if (is.null(r$df) || !is.finite(r$df)) Inf else r$df)
    c(r, list(ratio = exp(r$coefficient), ratio_lo = exp(r$coefficient - q * r$se), ratio_hi = exp(r$coefficient + q * r$se)))
  })
}

# hlm_results() for ordinal and multinomial fits (class hlm_cat_fit). Each fixed-effect row
# carries its own `heading` and `label` in HLM's layout, and its category (multinomial).
.cat_results <- function(fit) {
  G <- .greek(); P <- c("INTRCPT", toupper(fit$spec$l1$var)); info <- fit$info
  three <- !is.null(info$l3)
  one <- function(robust) {
    fe <- .cat_fixed(fit, robust)
    lapply(seq_len(nrow(fe)), function(i) {
      cg <- if (is.na(info$category[i])) "" else paste0("(", info$category[i], ")")
      if (is.na(info$l1[i])) {
        head <- "Thresholds"; lab <- sub(",.*", "", fe$effect[i])
        lab <- paste0(lab, ", ", G$d, i - sum(!is.na(info$l1)))
      } else {
        head <- sprintf("For %s, %s%d%s", .lvl1name(info$l1[i], FALSE), G$b, match(info$l1[i], P) - 1, cg)
        lab <- if (three && !is.na(info$l3[i]))
          paste0(.lvl2name(info$l2[i]), "/", if (info$l3[i] == "INTRCPT") "INTRCPT3" else info$l3[i], ", ", G$g, info$label[i], cg)
        else paste0(.lvl2name(info$l2[i]), ", ", G$g, info$label[i], cg)
      }
      list(category = if (is.na(info$category[i])) NULL else info$category[i], heading = head, label = lab,
           effect = fe$effect[i], coefficient = fe$coefficient[i], se = fe$se[i], t = fe$t[i], df = fe$df[i], p = fe$p[i])
    }) |> .with_ratios()
  }
  vc <- .cat_varcomp(fit)
  # HLM's names: "INTRCPT1, u0", "SES slope(1), u1(1)"; level 3 as printed
  P3 <- c("INTRCPT", toupper(fit$spec$l1$var))
  vc$effect <- vapply(seq_len(nrow(vc)), function(i) {
    if (vc$level[i] == 3) return(vc$effect[i])
    k <- sub("\\(.*", "", vc$effect[i]); cg <- regmatches(vc$effect[i], regexpr("\\(.*\\)", vc$effect[i]))
    cg <- if (length(cg)) cg else ""
    paste0(.lvl1name(k, FALSE), cg, ", ", if (length(fit$tau3)) "r" else "u", match(k, P3) - 1, cg)
  }, "")
  mat <- function(m) if (is.null(m) || !length(m)) NULL else list(names = as.list(colnames(m)), values = lapply(seq_len(nrow(m)), function(i) as.list(unname(m[i, ]))))
  list(model = hlm_spec_to_list(fit$spec), equations = hlm_equations(fit$spec), method = .or(fit$method, "PQL"), family = fit$family,
       categories = fit$categories, category_values = as.list(fit$levels_y), converged = isTRUE(fit$converged),
       iterations = iteration_info(fit),
       n = fit$n, J = fit$J, K = if (isTRUE(is.na(fit$K))) NULL else fit$K,
       fixed = one(FALSE), fixed_robust = one(TRUE),
       variance = lapply(seq_len(nrow(vc)), function(i) lapply(as.list(vc[i, ]), unname)),
       tau2 = mat(fit$tau2), tau3 = mat(fit$tau3), deviance = fit$deviance, npar = fit$npar,
       boundary = fit$boundary, text = utils::capture.output(print(fit)))
}

# hlm_equations() for ordinal and multinomial outcomes: the Bernoulli form of the
# equations with HLM's sampling model and link, the category index m in the linear
# predictor, and (ordinal) the thresholds.
.cat_equations <- function(spec) {
  fam <- spec$settings$family; M <- spec$settings$categories
  s2 <- spec; s2$settings$family <- "bernoulli"; s2$l2cat <- NULL; s2$l3cat <- NULL
  e <- hlm_equations(s2)
  if (!isTRUE(e$structured)) return(e)
  three <- spec$levels == 3; s1 <- if (three) "ijk" else "ij"; u2 <- if (three) "jk" else "j"
  coefsym <- if (three) "\u03c0" else "\u03b2"
  lhs <- list(sym = "\u03b7", sub = paste0("m", s1))
  e$levels[[1]]$equations[[1]]$lhs <- lhs; e$combined$lhs <- lhs
  if (fam == "ordinal") {
    th <- list(sym = "\u03b4", sub = "m", kind = "fixed", center = "none")
    t1 <- e$levels[[1]]$equations[[1]]$terms; t1[[length(t1) + 1]] <- th
    e$levels[[1]]$equations[[1]]$terms <- t1
    ct <- e$combined$terms; k <- which(vapply(ct, function(z) identical(z$kind, "random"), TRUE))[1]
    e$combined$terms <- if (is.na(k)) c(ct, list(th)) else append(ct, list(th), k - 1)
  }
  mi <- function(x, sub) .mml_sub(paste0("<mi>", x, "</mi>"), sub)
  Y <- .mml_sub(paste0("<mtext>", .mml_esc(toupper(spec$outcome)), "</mtext>"), s1)
  b <- mi(coefsym, u2); eta <- mi("\u03b7", paste0("m", s1))
  row <- function(l, r) paste0("<mtr><mtd columnalign=\"right\">", l, "</mtd><mtd columnalign=\"left\"><mo>=</mo>", r, "</mtd></mtr>")
  rows <- if (fam == "ordinal") {
    phi <- .mml_sub("<msup><mi>\u03c6</mi><mo>\u2032</mo></msup>", paste0("m", s1))
    c(row(paste0("<mi>Prob</mi><mrow><mo>[</mo>", Y, "<mo>\u2264</mo><mi>m</mi><mo>|</mo>", b, "<mo>]</mo></mrow>"), phi),
      row(paste0("<mi>log</mi><mrow><mo>[</mo><mstyle displaystyle=\"true\"><mfrac>", phi, "<mrow><mn>1</mn><mo>\u2212</mo>", phi, "</mrow></mfrac></mstyle><mo>]</mo></mrow>"), eta))
  } else {
    phi <- mi("\u03c6", paste0("m", s1)); phiM <- mi("\u03c6", paste0("M", s1))
    c(row(paste0("<mi>Prob</mi><mrow><mo>[</mo>", Y, "<mo>=</mo><mi>m</mi><mo>|</mo>", b, "<mo>]</mo></mrow>"), phi),
      row(paste0("<mi>log</mi><mrow><mo>[</mo><mstyle displaystyle=\"true\"><mfrac>", phi, phiM, "</mfrac></mstyle><mo>]</mo></mrow>"), eta))
  }
  e$levels[[1]]$preamble_mathml <- paste0("<math display=\"block\"><mtable>", paste(rows, collapse = ""), "</mtable></math>")
  e$levels[[1]]$link <- if (fam == "ordinal") "cumulative logit" else "multinomial logit"
  e$levels[[1]]$preamble <- NULL
  e$levels[[1]]$mathml <- .mml_block(e$levels[[1]]$equations)
  e$levels[[1]]$equations[[1]]$mathml <- e$levels[[1]]$mathml
  e$combined$mathml <- .mml_wrapped(e$combined)
  e$notes <- c(e$notes, list(if (fam == "ordinal")
    sprintf("m = 0, ..., %d; %s's %d values in order are categories 0 to %d. Each threshold \u03b4m (\u03b4 for the first category is 0) shifts the cumulative logit.", M - 2, toupper(spec$outcome), M, M - 1)
  else sprintf("m = 0, ..., %d; category %d (M) is the reference. Each category m has its own coefficients and random effects in these equations.", M - 2, M - 1)))
  e$text <- .equations(spec)
  e
}
