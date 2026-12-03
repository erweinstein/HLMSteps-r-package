# Command files of HLM's cross-classified programs (HCM2, HCM3, HLMHCM), and the
# general linear hypotheses (GAMMA1: ... GAMMA5:) shared by every program.
# Called from read_hlm_command() and write_hlm_command() (R/hlmcmd.R).
#
# Syntax (HLM 8.2; internals doc, section 12):
#   HCM2    level1:Y=INTRCPT1+X,2+RANDOM
#           rowcol:INTRCPT1=THETA+DEPRIVE(FIXED),2+QUALITY(RANDOM)+RANDOMB+RANDOMC
#           rowcol:X=THETA                     one per level-1 coefficient
#   HCM3    each rowcol: line followed by one clus: line per term (theta, then each predictor)
#           clus:theta=ICPTCLUS+SECTOR(random)+randomd
#   HLMHCM  level2:INTRCPT1=INTRCPT2+W,2+random, then one rowcol: line per term of it
#           rowcol:INTRCPT2=theta+DISADV(random)+randomb+randomc
# RANDOMB / RANDOMC: random row / column effects; RANDOMD: random cluster effects.
# "(random)" on a row predictor: its effect varies over columns; on a column
# predictor: over rows; on a cluster predictor: over rows. ",2": grand-mean centered.

.cmd_hypotheses <- function(key, val) {
  # "GAMMA1:1,0,-1" lines: one per contrast row; GAMMA1 ... GAMMA5 are separate hypotheses
  hk <- grep("^gamma[1-5]$", key)
  if (!length(hk)) return(NULL)
  num <- as.integer(sub("gamma", "", key[hk]))
  rows <- lapply(val[hk], function(v) as.numeric(trimws(strsplit(v, ",")[[1]])))
  unname(lapply(split(rows, num), unname))
}

.cmd_hyp_lines <- function(hypotheses) {
  if (!length(hypotheses)) return("hypoth:n")
  if (length(hypotheses) > 5) stop("HLM takes at most 5 hypotheses")
  fmt <- function(r) paste(formatC(as.numeric(unlist(r)), format = "f", digits = 6), collapse = ",")
  c("hypoth:y", unlist(lapply(seq_along(hypotheses), function(k) {
    rows <- hypotheses[[k]]; if (!is.list(rows)) rows <- list(rows)
    if (length(rows) > 5) stop("HLM takes at most 5 contrasts per hypothesis")
    paste0("GAMMA", k, ":", vapply(rows, fmt, ""))
  })))
}

.cmd_tokens <- function(rhs) {
  # "THETA+DEPRIVE(FIXED),2+RANDOMB" -> name, tag ("fixed", "random" or ""), center
  tt <- trimws(strsplit(.or(rhs, ""), "+", fixed = TRUE)[[1]]); tt <- tt[nzchar(tt)]
  lapply(tt, function(t) {
    cen <- if (grepl(",", t)) switch(trimws(sub(".*,", "", t)), "1" = "group", "2" = "grand", "none") else "none"
    base <- trimws(sub(",.*", "", t))
    tag <- if (grepl("\\(", base)) tolower(trimws(sub(".*\\((.*)\\).*", "\\1", base))) else ""
    list(name = toupper(trimws(sub("\\(.*", "", base))), tag = tag, center = cen)
  })
}

.read_cmd_crossed <- function(key, val, data, dist, warn, one, mdm = NULL, hyp = NULL) {
  kind <- .or(data$levels, "crossed")
  sets <- list(l1 = data$l1vars, row = data$rowvars, col = data$colvars, clus = data$clusvars, l2 = data$l2vars)
  what <- c(l1 = "level-1", row = "row", col = "column", clus = "cluster", l2 = "level-2")
  mv <- function(nm, set) {
    v <- sets[[set]]; hit <- v[toupper(v) == toupper(nm)]
    if (!length(hit)) stop("'", nm, "' is not a ", what[[set]], " variable in the data")
    hit[1]
  }
  rc_side <- function(nm) {
    for (s in c("row", "col")) if (any(toupper(sets[[s]]) == toupper(nm))) return(s)
    stop("'", nm, "' is not a row or column variable in the data")
  }
  if (!is.null(dist) && !dist$family %in% c("bernoulli", "binomial", "poisson", "ordinal", "multinomial"))
    stop("cross-classified models take normal, Bernoulli, binomial, Poisson, ordinal or multinomial outcomes")
  cen_note <- character(0); ucen <- character(0)
  # the right side of a rowcol: line -> row/col predictors, their random flags, randomb/randomc
  rc_eq <- function(rhs, where) {
    tk <- .cmd_tokens(rhs)
    nm <- vapply(tk, `[[`, "", "name")
    e <- list(row = list(), col = list(), row_random = "RANDOMB" %in% nm, col_random = "RANDOMC" %in% nm,
              row_random_predictors = list(), col_random_predictors = list(), terms = character(0))
    for (t in tk) {
      if (t$name %in% c("THETA", "RANDOMB", "RANDOMC")) next
      s <- rc_side(t$name); v <- mv(t$name, s)
      e[[s]] <- c(e[[s]], list(v)); e$terms <- c(e$terms, v)
      if (t$tag == "random") e[[paste0(s, "_random_predictors")]] <- c(e[[paste0(s, "_random_predictors")]], list(v))
      # no tag: a fixed effect, as in HCM2 (checked Nov 28)
      if (t$center == "grand") ucen <<- c(ucen, v) else if (t$center != "none") cen_note <<- c(cen_note, t$name)
    }
    e
  }
  # level 1
  i1 <- which(key == "level1")
  if (length(i1) != 1) stop("a command file needs exactly one level1: line (", length(i1), " found)")
  l1 <- strsplit(val[i1], "=", fixed = TRUE)[[1]]
  outcome <- mv(trimws(l1[1]), "l1")
  t1 <- .hlm_terms(l1[2])
  keep <- !grepl("^THOLD[0-9]+$", t1$names) & t1$names != "INTRCPT1"
  if (!"INTRCPT1" %in% t1$names) stop("cross-classified models need the level-1 intercept (INTRCPT1)")
  if (any(t1$center[keep] == "group")) stop("group-mean centering (,1) isn't available in cross-classified models; use ,2 (grand mean) or none")
  level1 <- lapply(which(keep), function(k) list(var = mv(t1$names[k], "l1"), center = t1$center[k]))
  coefs <- c("INTRCPT1", t1$names[keep])
  coef_name <- function(lhs) {
    lhs <- toupper(trimws(lhs))
    if (!lhs %in% coefs) stop(lhs, " is not a level-1 coefficient")
    if (lhs == "INTRCPT1") "intercept" else mv(lhs, "l1")
  }
  idx <- which(key %in% c("rowcol", "clus", "level2"))
  eqs <- list(); cur <- NULL; k3 <- 0
  for (i in idx) {
    lr <- strsplit(val[i], "=", fixed = TRUE)[[1]]; lhs <- toupper(trimws(lr[1])); rhs <- if (length(lr) > 1) lr[2] else ""
    if (grepl("^THOLD[0-9]+$", lhs)) { cur <- NULL; next }
    if (kind == "hlmhcm") {
      if (key[i] == "level2") {
        tt <- .hlm_terms(rhs); pr <- tt$names[tt$names != "INTRCPT2"]
        ce <- unique(tt$center[tt$names != "INTRCPT2"])
        if (length(ce) > 1) warn <- c(warn, sprintf("The level-2 predictors of %s are centered in different ways; HLMSteps centers them all alike (%s).", lhs, ce[1]))
        if ("group" %in% ce) stop("level-2 predictors in HLMHCM models can be grand-mean centered (,2) or not centered")
        cur <- list(coef = coef_name(lhs), l2 = as.list(vapply(pr, mv, "", set = "l2", USE.NAMES = FALSE)),
                    l2_center = if (length(ce)) ce[1] else "none", l2_random = tt$random,
                    row = list(), col = list(), row_random = FALSE, col_random = FALSE, rc = list())
        cur$terms <- c("INTRCPT2", toupper(unlist(cur$l2))); k3 <- 0
        eqs[[length(eqs) + 1]] <- cur
      } else if (key[i] == "rowcol") {
        if (is.null(cur)) stop("in an HLMHCM command file each rowcol: line follows a level2: line")
        k3 <- k3 + 1
        if (k3 > length(cur$terms)) { warn <- c(warn, sprintf("an extra rowcol:%s line was ignored.", lhs)); next }
        if (lhs != cur$terms[k3]) warn <- c(warn, sprintf("rowcol:%s is taken (as HLMHCM does) as the equation for %s in %s's level-2 equation.", lhs, cur$terms[k3], toupper(cur$coef)))
        e <- rc_eq(rhs, paste0("rowcol:", lhs)); e$terms <- NULL
        n <- length(eqs)
        if (k3 == 1) eqs[[n]][names(e)] <- e
        else eqs[[n]]$rc[[length(eqs[[n]]$rc) + 1]] <- c(list(l2coef = unlist(cur$l2)[k3 - 1]), e[c("row", "col", "row_random", "col_random", "row_random_predictors", "col_random_predictors")])
      } else stop("clus: lines belong to HCM3 command files")
    } else {
      if (key[i] == "level2") stop("level2: lines belong to HLMHCM command files (open data with a level-2 file)")
      if (key[i] == "rowcol") {
        e <- rc_eq(rhs, paste0("rowcol:", lhs))
        cur <- c(list(coef = coef_name(lhs)), e)
        cur$terms <- c("THETA", toupper(e$terms)); k3 <- 0
        if (kind == "hcm3") cur$l3 <- list()
        eqs[[length(eqs) + 1]] <- cur
      } else {
        if (kind != "hcm3") stop("clus: lines belong to HCM3 command files (open data with a cluster file)")
        if (is.null(cur)) next
        k3 <- k3 + 1
        if (k3 > length(cur$terms)) { warn <- c(warn, sprintf("an extra clus:%s line was ignored.", lhs)); next }
        if (lhs != cur$terms[k3]) warn <- c(warn, sprintf("clus:%s is taken (as HCM3 does) as the equation for %s in %s's equation.", lhs, cur$terms[k3], toupper(cur$coef)))
        tk <- .cmd_tokens(rhs); nm <- vapply(tk, `[[`, "", "name")
        if (!length(nm) || nm[1] != "ICPTCLUS") stop("the right side of a clus: line starts with ICPTCLUS (", val[i], ")")
        pr <- list(); prr <- list()
        for (t in tk) {
          if (t$name %in% c("ICPTCLUS", "RANDOMD")) next
          v <- mv(t$name, "clus"); pr <- c(pr, list(v)); if (t$tag == "random") prr <- c(prr, list(v))
          if (t$center == "grand") ucen <- c(ucen, v) else if (t$center != "none") cen_note <- c(cen_note, t$name)
        }
        n <- length(eqs)
        eqs[[n]]$l3[[length(eqs[[n]]$l3) + 1]] <- list(l2coef = if (k3 == 1) "intercept" else unlist(c(cur$row, cur$col))[match(cur$terms[k3], toupper(unlist(c(cur$row, cur$col))))],
                                                         predictors = pr, random = "RANDOMD" %in% nm, predictors_random = prr)
      }
    }
  }
  eqs <- lapply(eqs, function(e) { e$terms <- NULL; e })
  if (length(cen_note)) warn <- c(warn, sprintf("HLMSteps centers row, column and cluster predictors around the grand mean only (%s %s centered otherwise in the file), so the intercepts differ from HLM's.",
                                                paste(unique(cen_note), collapse = ", "), if (length(unique(cen_note)) > 1) "are" else "is"))
  for (k in c("rowweight", "colweight", "clusterweight", "level1weight", "level2weight")) {
    v <- one(k); if (!is.null(v) && !tolower(v) %in% c("none", "n")) warn <- c(warn, sprintf("%s:%s was ignored: sampling weights aren't available in cross-classified models.", k, v))
  }
  cum <- identical(tolower(.or(one("deflection"), "independent")), "cumulative")
  if (cum && kind != "hcm3") warn <- c(warn, "deflection:cumulative is for HCM3 models and was ignored.")
  model <- Filter(Negate(is.null), list(outcome = outcome, distribution = dist,
    level1 = level1, equations = eqs, unit_center = if (length(ucen)) as.list(unique(ucen)),
    estimation = c(list(method = "ML"), if (kind == "hcm3") list(cumulative = cum))))
  used <- c("level1", "rowcol", "clus", "level2", "nonlin", "fixsigma2", "title", "deflection", "hypoth", paste0("gamma", 1:5),
            "rowweight", "colweight", "clusterweight", "level1weight", "level2weight")
  harmless <- c("numit", "stopval", "macroit", "microit", "stopmacro", "stopmicro", "fixtau", "fixdelta", "fixdelta1", "fixdelta2", "fixomega",
                "accel", "resfil1", "resfil2", "resrow", "rescol", "resclus", "resfil1name", "resfil2name", "resrowname", "rescolname", "resclusname",
                "resfiltype", "output", "fulloutput", "lev1ols", "mglhtest", "constrain", "varianceknown", "homvar")
  list(model = model, crossed = TRUE, program = switch(kind, crossed = "HCM2", hcm3 = "HCM3", hlmhcm = "HLMHCM"),
       title = one("title"), mdm = mdm, hypotheses = hyp,
       warnings = as.list(warn), ignored = as.list(unique(key[!key %in% c(used, harmless)])))
}

.write_cmd_crossed <- function(spec, mdm = NULL, title = "HLMSteps model", hypotheses = NULL) {
  x <- crossed_spec_to_list(spec); d <- spec$data; kind <- .or(d$levels, "crossed"); up <- toupper
  cen <- function(c) if (identical(c, "grand")) ",2" else ""
  ord <- order(match(vapply(x$level1, `[[`, "", "var"), d$l1vars)); l1 <- x$level1[ord]
  fam <- .or(x$distribution$family, "normal")
  thold <- if (fam == "ordinal") paste0("THOLD", seq_len(spec$settings$categories - 2) + 1) else character(0)
  out <- c(if (!is.null(mdm)) paste0("#WHLM CMD FILE FOR ", mdm),
           paste0("level1:", up(x$outcome), "=", paste(c("INTRCPT1", vapply(l1, function(t) paste0(up(t$var), cen(t$center)), ""), thold), collapse = "+"), "+RANDOM"))
  uc <- unlist(x$unit_center)
  tag <- function(v, rnd) paste0(up(v), if (v %in% unlist(rnd)) "(random)" else "(fixed)", if (v %in% uc) ",2")
  rc_rhs <- function(e) paste(c("theta", vapply(unlist(e$row), tag, "", rnd = e$row_random_predictors),
                                vapply(unlist(e$col), tag, "", rnd = e$col_random_predictors),
                                if (isTRUE(e$row_random)) "randomb", if (isTRUE(e$col_random)) "randomc"), collapse = "+")
  eqs <- x$equations
  key_of <- function(e) if (e$coef == "intercept") "INTRCPT1" else up(e$coef)
  lab <- c("INTRCPT1", up(vapply(l1, `[[`, "", "var")))
  eqs <- eqs[order(match(vapply(eqs, key_of, ""), lab))]
  for (e in eqs) {
    if (kind == "hlmhcm") {
      l2 <- unlist(e$l2)
      out <- c(out, paste0("level2:", key_of(e), "=", paste(c("INTRCPT2", if (length(l2)) paste0(up(l2), cen(e$l2_center)), if (isTRUE(e$l2_random)) "random"), collapse = "+")),
               paste0("rowcol:INTRCPT2=", rc_rhs(e)))
      for (w in l2) {
        r <- Filter(function(z) toupper(z$l2coef) == up(w), e$rc)
        out <- c(out, paste0("rowcol:", up(w), "=", if (length(r)) rc_rhs(r[[1]]) else "theta"))
      }
    } else {
      out <- c(out, paste0("rowcol:", key_of(e), "=", rc_rhs(e)))
      if (kind == "hcm3") for (l2c in c("intercept", unlist(e$row), unlist(e$col))) {
        z <- Filter(function(q) toupper(q$l2coef) == up(l2c), e$l3)
        z <- if (length(z)) z[[1]] else list(predictors = list(), random = FALSE)
        out <- c(out, paste0("clus:", if (l2c == "intercept") "theta" else up(l2c), "=",
                             paste(c("ICPTCLUS", vapply(unlist(z$predictors), tag, "", rnd = z$predictors_random), if (isTRUE(z$random)) "randomd"), collapse = "+")))
      }
    }
  }
  for (t in thold) out <- c(out, if (kind == "hlmhcm") c(paste0("level2:", t, "=INTRCPT2"), "rowcol:INTRCPT2=theta") else paste0("rowcol:", t, "=theta"))
  st <- spec$settings
  out <- c(out, paste0("nonlin:", switch(fam, normal = "n", bernoulli = "bernoulli", binomial = paste0("binomial,", up(st$trials)),
                                         poisson = if (is.null(st$exposure)) "poisson" else paste0("poisson,", up(st$exposure)),
                                         ordinal = paste0("ordinal,", st$categories), multinomial = paste0("multinomial,", st$categories))))
  # (fixsigma2:1: no over-dispersion)
  out <- c(out, if (fam == "normal") c("numit:100", "stopval:0.0000010000") else c("macroit:100", "microit:20", "stopmacro:0.0001000000", "stopmicro:0.0000010000",
                                                                               if (!isTRUE(st$overdispersion)) "fixsigma2:1"),
           "fixtau:3", switch(kind, crossed = "fixdelta:3", hcm3 = c("fixdelta1:3", "fixdelta2:3"), hlmhcm = c("fixdelta:3", "fixomega:3")), "accel:5",
           if (kind != "hlmhcm") paste0("deflection:", if (isTRUE(x$estimation$cumulative)) "cumulative" else "independent"),
           .cmd_hyp_lines(hypotheses), "resfil1:n", if (kind == "hlmhcm") "resfil2:n", "resrow:n", "rescol:n", if (kind == "hcm3") "resclus:n",
           paste0("title:", title), "fulloutput:n", "output:hlmsteps_output.html")
  out
}

# the HLM program a model's command file is for
.cmd_program <- function(spec) {
  if (inherits(spec, "hlm_spec_crossed")) return(switch(.or(spec$data$levels, "crossed"), crossed = "HCM2", hcm3 = "HCM3", hlmhcm = "HLMHCM"))
  if (!is.null(spec$settings$hmlm)) return(if (spec$levels >= 3) "HMLM2" else "HMLM")
  paste0("HLM", spec$levels)
}
