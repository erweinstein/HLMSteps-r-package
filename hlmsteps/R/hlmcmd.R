# HLM command files (.hlm): the text files HLM2, HLM3 and HLM4 read and write
# ("File > Save as" in HLM's window program, or files written by hand for batch
# runs). read_hlm_command() turns one into a model list for hlm_spec_from_list();
# write_hlm_command() writes a model in the layout HLM's dialogs use, so the file
# runs in HLM for Windows on an MDM file made from the same data.
#
# Syntax (HLM 8.2; see the HLM internals doc, section 13):
#   level1:Y=INTRCPT1+X,1+Z+RANDOM          ",1" group-mean, ",2" grand-mean centered
#   level2:INTRCPT1=INTRCPT2+W,2+random/    "random" if the coefficient varies; candidates
#                                          for the exploratory analysis after "/"
#   level3:INTRCPT2=INTRCPT3+V+random/      one per term of the level-2 line just above
#   level4:INTRCPT3=INTRCPT4+U+random       one per term of the level-3 line just above
#   nonlin:n | binomial (Bernoulli, as the dialogs write it) | binomial,TRIALS |
#          bernoulli | poisson[,EXPOSURE] | ordinal,M | multinomial,M
#   fixsigma2:1 (no over-dispersion), mlf:y (full ML), laplace:y,n, agq:y,n,points,
#   constrain:0,1,0,1, heterol1var:V1,V2, level1weight:W, level2weight:W, firc:y,
#   ci_gridsearch:y, taylor:2, title:...
# Two traps (internals doc, section 13): hlm2 attaches level-2 lines to the
# level-1 coefficients by position (in the MDM file's column order), whatever
# their left-hand sides say, and hlm3 attaches each level-3 line to the level-2
# line above it. read_hlm_command() follows the names and the program's rule for
# level-3 lines, and warns wherever the two readings would differ.

.hlm_terms <- function(rhs) {
  # "INTRCPT2+W,2+random/EXPL1,EXPL2" -> terms (name, center), random flag, explore
  parts <- strsplit(rhs, "/", fixed = TRUE)[[1]]
  main <- if (length(parts)) parts[1] else ""
  explore <- if (length(parts) > 1 && nzchar(parts[2])) trimws(strsplit(parts[2], ",")[[1]]) else character(0)
  tt <- trimws(strsplit(main, "+", fixed = TRUE)[[1]]); tt <- tt[nzchar(tt)]
  rnd <- any(toupper(tt) == "RANDOM"); tt <- tt[toupper(tt) != "RANDOM"]
  nm <- toupper(sub(",.*", "", tt))
  cen <- vapply(tt, function(x) if (grepl(",", x)) switch(trimws(sub(".*,", "", x)), "1" = "group", "2" = "grand", "3" = "group", "4" = "group", "none") else "none", "")
  list(names = nm, center = unname(cen), random = rnd, explore = tolower(explore))
}

#' Read an HLM command file (.hlm) as a model
#'
#' Reads the model part of a command file written by HLM's window program or by
#' hand (two, three and four levels; normal, Bernoulli, binomial, Poisson,
#' ordinal and multinomial outcomes), into the list form of
#' [hlm_spec_from_list()]. Variable names are matched to the data without regard
#' to case. Settings that only affect HLM's iterations or output files
#' (numit, stopval, accel, resfil, output, ...) are ignored.
#' @param x the file's path, or its text (a character vector of lines).
#' @param data an object from [hlm_data()] (to match the variable names), or from
#'   [hlm_data_crossed()] for the command files of HCM2, HCM3 and HLMHCM.
#' @param occasion for HMLM and HMLM2 files (with an `R_E_MODEL:` line): the
#'   occasion indicators, which the command file doesn't name (by default those
#'   of the HMLM MDM file the data were read from).
#' @return a list: `model` (for [hlm_spec_from_list()], or for
#'   [crossed_spec_from_list()] when `crossed` is TRUE), `title`, `mdm` (the MDM
#'   file named in the header, if any), `imputation_mdm` (the further MDM files of a
#'   multiply imputed run, from its `#MULTIPLE IMPUTATION MDM:` lines),
#'   `hypotheses` (the file's general linear hypotheses, from its `GAMMA1:` to
#'   `GAMMA5:` lines: for each, its contrast rows), `warnings` and `ignored`
#'   (keywords not used).
#' @details Besides HLM2, HLM3 and HLM4's files, reads those of HMLM and HMLM2
#'   (the same equations, with an `R_E_MODEL:` line: `UNRESTRICTED`,
#'   `HOMOL1VAR`, `HETL1VAR`, `AUTOREG` or `LOGLIN/variables`), and of the
#'   cross-classified programs: HCM2 (a `rowcol:` line per level-1 coefficient),
#'   HCM3 (each `rowcol:` line followed by a `clus:` line per term) and HLMHCM
#'   (a `level2:` line per level-1 coefficient, each followed by a `rowcol:`
#'   line per term).
#' @seealso [write_hlm_command()]
#' @export
read_hlm_command <- function(x, data, occasion = data$mdm_occasion) {
  lines <- if (length(x) == 1 && !grepl("\n", x) && file.exists(x)) readLines(x, warn = FALSE) else unlist(strsplit(x, "\r?\n"))
  lines <- trimws(sub("\r$", "", lines))
  mdm <- NULL
  if (length(lines) && grepl("^#WHLM CMD FILE FOR ", lines[1])) mdm <- sub("^#WHLM CMD FILE FOR ", "", lines[1])
  # HLM's multiply imputed data: one "#MULTIPLE IMPUTATION MDM:" line per further MDM file
  imp <- trimws(sub("^#MULTIPLE IMPUTATION MDM:", "", grep("^#MULTIPLE IMPUTATION MDM:", lines, ignore.case = TRUE, value = TRUE), ignore.case = TRUE))
  lines <- lines[nzchar(lines) & !startsWith(lines, "#")]
  key <- tolower(sub(":.*", "", lines)); val <- sub("^[^:]*:", "", lines)
  warn <- character(0)
  # A multinomial model with M categories: HLM's window program writes one block of model lines
  # (a level1: line and its level2:/level3: lines) for each of categories 0 to M - 2. Each block is
  # read on its own, and where a later category's equation differs from category 0's, it becomes
  # an equation for that category (level2(category = m)).
  i1 <- which(key == "level1")
  # HLM2's multivariate model (mhlm:y): one block (a level1: line and its level2: lines) per
  # outcome. HLM uses the first block's predictors for every outcome ("level-1 and level-2 slopes
  # have been duplicated across all level-2 equations") and each block's random effects.
  if (length(i1) > 1 && !inherits(data, "hlm_data_crossed") && startsWith(tolower(.or(val[key == "mhlm"][1], "n")), "y")) {
    lev <- key %in% c("level1", "level2", "level3", "level4")
    blk <- cumsum(key == "level1"); other <- lines[!lev & key != "mhlm"]
    rs <- lapply(seq_along(i1), function(b) read_hlm_command(c(other, lines[lev & blk == b]), data, occasion = occasion))
    out <- rs[[1]]
    outs <- vapply(rs, function(r) r$model$outcome, "")
    fixed <- function(m) list(m$level1, m$intercept, lapply(m$level2, function(e) e[setdiff(names(e), "random")]))
    if (length(unique(lapply(rs, function(r) fixed(r$model)))) > 1)
      out$warnings <- c(out$warnings, "The outcomes' blocks have different predictors; HLM uses the first block's predictors for every outcome, and so does this model.")
    rnd <- lapply(rs, function(r) as.list(vapply(Filter(function(e) isTRUE(e$random), r$model$level2), function(e) .or(e$coef, "intercept"), "")))
    names(rnd) <- outs
    out$model$multivariate <- list(outcomes = as.list(outs), random = rnd)
    if (any(unlist(lapply(out$model$level2, function(e) unlist(e$center))) %in% c("grand", "group")))
      out$warnings <- c(out$warnings, "HLM2 says it centers level-2 predictors in a multivariate model but doesn't; with HLM's conventions (compat, as for every file read) this model does the same, and estimation(compat = FALSE) centers them.")
    out$warnings <- unique(unlist(out$warnings)); out$mdm <- mdm
    return(out)
  }
  if (length(i1) > 1 && !inherits(data, "hlm_data_crossed") &&
      grepl("^multinomial", tolower(.or(val[key == "nonlin"][1], "")))) {
    lev <- key %in% c("level1", "level2", "level3", "level4")
    blk <- cumsum(key == "level1"); other <- lines[!lev]
    rs <- lapply(seq_along(i1), function(b) read_hlm_command(c(other, lines[lev & blk == b]), data, occasion = occasion))
    if (length(unique(lapply(rs, function(r) r$model$level1))) > 1)
      stop("the categories' level1: lines differ; HLM uses the same level-1 model for every category")
    out <- rs[[1]]
    same <- function(a, b) isTRUE(all.equal(a, b))
    for (b in seq_along(rs)[-1]) {
      m <- rs[[b]]$model
      for (e in m$level2) {
        e0 <- Filter(function(z) identical(z$coef, e$coef), out$model$level2)
        if (!length(e0) || !same(e0[[1]], e)) out$model$level2[[length(out$model$level2) + 1]] <- c(e, list(category = b - 1L))
      }
      for (e in m$level3) {
        e0 <- Filter(function(z) identical(z$coef, e$coef) && identical(z$l2coef, e$l2coef) && is.null(z$category), out$model$level3)
        if (!length(e0) || !same(e0[[1]], e)) out$model$level3[[length(out$model$level3) + 1]] <- c(e, list(category = b - 1L))
      }
    }
    out$warnings <- unique(unlist(lapply(rs, `[[`, "warnings"))); out$mdm <- mdm
    if (length(rs) != .or(out$model$distribution$categories, length(rs) + 1) - 1)
      out$warnings <- c(out$warnings, sprintf("The file has %d category blocks for %d categories; categories without a block use category 0's equations.",
                                              length(rs), out$model$distribution$categories))
    return(out)
  }
  vars <- function(lev) switch(as.character(lev), "1" = data$l1vars, "2" = data$l2vars, "3" = data$l3vars, "4" = data$l4vars)
  match_var <- function(nm, lev) {
    v <- vars(lev); hit <- v[toupper(v) == toupper(nm)]
    if (!length(hit)) stop("'", nm, "' (in a level-", lev, " line) is not a level-", lev, " variable in the data")
    hit[1]
  }
  one <- function(k) { i <- which(key == k); if (length(i)) val[i[length(i)]] else NULL }
  # outcome distribution
  nl <- tolower(.or(one("nonlin"), "n")); nlp <- trimws(strsplit(nl, ",")[[1]])
  fam <- switch(nlp[1], n = "normal", bernoulli = "bernoulli", poisson = "poisson",
                binomial = if (length(nlp) > 1) "binomial" else "bernoulli",
                ordinal = "ordinal", multinomial = "multinomial", stop("unknown nonlin: ", nl))
  fs <- one("fixsigma2")
  dist <- if (fam == "normal") NULL else Filter(Negate(is.null), list(family = fam,
    trials = if (fam == "binomial") match_var(sub(",.*", "", sub("^[^,]*,", "", one("nonlin"))), 1),
    exposure = if (fam == "poisson" && length(nlp) > 1) match_var(trimws(strsplit(one("nonlin"), ",")[[1]][2]), 1),
    categories = if (fam %in% c("ordinal", "multinomial")) as.integer(nlp[2]),
    overdispersion = if (fam %in% c("bernoulli", "binomial", "poisson") && is.null(fs)) TRUE))
  if (!is.null(dist$overdispersion)) warn <- c(warn, "The file has no fixsigma2:1 line, so HLM fits an over-dispersed model; so does this one.")
  hyp <- .cmd_hypotheses(key, val)
  if (inherits(data, "hlm_data_crossed"))
    return(.read_cmd_crossed(key, val, data, dist, warn, one, mdm = mdm, hyp = hyp))
  if (any(key %in% c("rowcol", "clus")))
    stop("this is a command file of a cross-classified program (HCM2, HCM3 or HLMHCM): open cross-classified data first")
  # level 1
  i1 <- which(key == "level1")
  if (length(i1) != 1) stop("a command file needs exactly one level1: line (", length(i1), " found)")
  l1 <- strsplit(val[i1], "=", fixed = TRUE)[[1]]
  outcome <- match_var(trimws(l1[1]), 1)
  t1 <- .hlm_terms(l1[2])
  thold <- grepl("^THOLD[0-9]+$", t1$names)
  keep <- !thold & t1$names != "INTRCPT1"
  level1 <- lapply(which(keep), function(k) list(var = match_var(t1$names[k], 1), center = t1$center[k]))
  coefs <- c(if ("INTRCPT1" %in% t1$names) "INTRCPT1", t1$names[keep])
  # level 2, 3 and 4 lines, in file order
  idx <- which(key %in% c("level2", "level3", "level4"))
  level2 <- list(); level3 <- list(); level4 <- list()
  cur2 <- NULL; cur3 <- NULL; seen2 <- character(0)
  for (i in idx) {
    lr <- strsplit(val[i], "=", fixed = TRUE)[[1]]; lhs <- toupper(trimws(lr[1])); tt <- .hlm_terms(if (length(lr) > 1) lr[2] else "")
    if (key[i] == "level2") {
      if (grepl("^THOLD[0-9]+$", lhs)) { cur2 <- NULL; next }
      if (!lhs %in% coefs) stop("level2:", lhs, " is not a level-1 coefficient")
      seen2 <- c(seen2, lhs)
      pr <- tt$names[tt$names != "INTRCPT2"]
      cur2 <- list(coef = if (lhs == "INTRCPT1") "intercept" else match_var(lhs, 1),
                   terms = c(if ("INTRCPT2" %in% tt$names) "INTRCPT2", pr))
      level2[[length(level2) + 1]] <- Filter(Negate(is.null), list(coef = cur2$coef,
        predictors = as.list(vapply(pr, match_var, "", lev = 2, USE.NAMES = FALSE)), center = as.list(tt$center[tt$names != "INTRCPT2"]),
        random = tt$random, intercept = "INTRCPT2" %in% tt$names,
        explore = if (length(tt$explore)) as.list(vapply(tt$explore, match_var, "", lev = 2, USE.NAMES = FALSE))))
      cur2$k3 <- 0
    } else if (key[i] == "level3") {
      if (is.null(cur2)) next
      cur2$k3 <- cur2$k3 + 1
      if (cur2$k3 > length(cur2$terms)) {
        warn <- c(warn, sprintf("level3:%s follows the level-2 line for %s, which has only %d term(s); HLM would overwrite that equation's last level-3 line, as here.",
                                lhs, toupper(cur2$coef), length(cur2$terms)))
        cur2$k3 <- length(cur2$terms)
        level3[[length(level3)]] <- NULL
      }
      term <- cur2$terms[cur2$k3]
      if (lhs != term) warn <- c(warn, sprintf("level3:%s is taken (as HLM does) as the equation for %s in %s's level-2 equation.", lhs, term, toupper(cur2$coef)))
      pr <- tt$names[tt$names != "INTRCPT3"]
      l2c <- if (term == "INTRCPT2") "intercept" else match_var(term, 2)
      cur3 <- list(coef = cur2$coef, l2coef = l2c, terms = c(if ("INTRCPT3" %in% tt$names) "INTRCPT3", pr), k4 = 0)
      level3[[length(level3) + 1]] <- list(coef = cur2$coef, l2coef = l2c, predictors = as.list(vapply(pr, match_var, "", lev = 3, USE.NAMES = FALSE)),
        center = as.list(tt$center[tt$names != "INTRCPT3"]), random = tt$random, intercept = "INTRCPT3" %in% tt$names)
    } else {
      if (is.null(cur3)) next
      cur3$k4 <- cur3$k4 + 1
      if (cur3$k4 > length(cur3$terms)) { warn <- c(warn, sprintf("an extra level4:%s line was ignored.", lhs)); next }
      term <- cur3$terms[cur3$k4]
      pr <- tt$names[tt$names != "INTRCPT4"]
      level4[[length(level4) + 1]] <- list(coef = cur3$coef, l2coef = cur3$l2coef, l3coef = if (term == "INTRCPT3") "intercept" else match_var(term, 3),
        predictors = as.list(vapply(pr, match_var, "", lev = 4, USE.NAMES = FALSE)), center = as.list(tt$center[tt$names != "INTRCPT4"]),
        random = tt$random, intercept = "INTRCPT4" %in% tt$names)
    }
  }
  if (length(seen2) && !identical(seen2, coefs[coefs %in% seen2]))
    warn <- c(warn, "The level-2 lines aren't in the order of the level-1 coefficients. HLM2 attaches them by position, so in HLM this file may fit a different model; here each line is attached by its name.")
  # estimation and other settings
  mlf <- tolower(.or(one("mlf"), "n"))
  method <- if (fam != "normal") {
    lp <- one("laplace"); ag <- one("agq")
    if (!is.null(ag) && startsWith(tolower(ag), "y")) "AGQ" else if (!is.null(lp) && startsWith(tolower(lp), "y")) "EMLaplace2" else "PQL"
  } else if (!is.null(data$levels) && data$levels >= 3) "ML" else if (startsWith(mlf, "y")) "ML" else "REML"
  est <- Filter(Negate(is.null), list(method = method, compat = TRUE,
    points = if (method == "AGQ") { a <- strsplit(one("agq"), ",")[[1]]; if (length(a) >= 3) as.integer(a[3]) },
    gridsearch = if (startsWith(tolower(.or(one("ci_gridsearch"), "n")), "y")) TRUE,
    taylor = if (!is.null(one("taylor"))) as.integer(one("taylor"))))
  w <- list()
  for (k in 1:3) { v <- one(paste0("level", k, "weight")); if (!is.null(v) && tolower(v) != "none") w[[paste0("level", k)]] <- match_var(v, k) }
  het <- one("heterol1var")
  con <- one("constrain")
  constraints <- NULL
  if (!is.null(con) && grepl("[0-9]", con)) {
    codes <- as.integer(strsplit(con, ",")[[1]])
    constraints <- list(codes = codes)   # resolved against the model's labels below
  }
  model <- Filter(Negate(is.null), list(outcome = outcome, distribution = dist, level1 = level1,
    intercept = if (!"INTRCPT1" %in% t1$names) FALSE, level2 = level2,
    level3 = if (length(level3)) level3, level4 = if (length(level4)) level4,
    weights = if (length(w)) c(w, list(normalize = TRUE)),
    level1_variance = if (!is.null(het) && tolower(het) != "n") as.list(vapply(trimws(strsplit(het, ",")[[1]]), match_var, "", lev = 1, USE.NAMES = FALSE)),
    firc = if (startsWith(tolower(.or(one("firc"), "n")), "y")) list(compat = TRUE),
    known_variance = if (!is.null(vk <- one("varianceknown")) && !tolower(vk) %in% c("none", "n", "")) match_var(vk, 1),
    sigma2_fixed = if (fam == "normal" && !is.null(fs) && length(level4)) as.numeric(fs),
    # HLM2's spatial dependence model (the neighbours are in the MDM file, or a spatial file)
    spatial = if (startsWith(tolower(.or(one("dospatialcorrelation"), "n")), "y")) TRUE,
    # HLM's automatic imputation: autoimpute:M, with augmentation variables (level1-augvars:,
    # level2-augvars:) that enter the imputation model only
    imputation = if (!is.null(ai <- one("autoimpute")) && grepl("^[0-9]+", ai) && as.integer(sub("[^0-9].*", "", ai)) > 0) {
      av <- function(k) { v <- one(k); if (is.null(v) || !nzchar(trimws(v)) || tolower(trimws(v)) %in% c("n", "none")) character(0) else trimws(strsplit(v, ",")[[1]]) }
      sd <- one("autoimputeseed")
      Filter(Negate(is.null), list(m = as.integer(sub("[^0-9].*", "", ai)),
        aux = as.list(c(vapply(av("level1-augvars"), match_var, "", lev = 1, USE.NAMES = FALSE), vapply(av("level2-augvars"), match_var, "", lev = 2, USE.NAMES = FALSE))),
        seed = if (!is.null(sd) && grepl("^-?[0-9]+$", trimws(sd))) as.integer(trimws(sd))))
    },
    estimation = est))
  if (fam == "normal" && !is.null(fs) && !length(level4))
    warn <- c(warn, sprintf("fixsigma2:%s (sigma-squared held fixed in a normal model) is read for four-level models only; here sigma-squared is estimated.", fs))
  re <- one("r_e_model")
  if (!is.null(re)) {
    # HMLM / HMLM2: the level-1 covariance structure (the occasion indicators come from the MDM file)
    rp <- strsplit(re, "/", fixed = TRUE)[[1]]; s0 <- toupper(trimws(rp[1]))
    structure <- switch(s0, UNRESTRICTED = "unrestricted", HOMOL1VAR = "homogeneous", HETL1VAR = "heterogeneous",
                        AUTOREG = "ar1", LOGLIN = "loglinear", stop("unknown R_E_MODEL: ", re))
    vp <- if (structure == "loglinear") vapply(trimws(strsplit(.or(rp[2], ""), ",")[[1]]), match_var, "", lev = 1, USE.NAMES = FALSE) else character(0)
    occ <- unlist(occasion)
    if (!length(occ)) stop("an HMLM command file (R_E_MODEL:) needs the occasion indicators, which the file doesn't name: open the HMLM MDM file (or its template) it was made for, or choose the occasion indicators first (Other settings > Level-1 covariance)")
    occ <- vapply(occ, match_var, "", lev = 1, USE.NAMES = FALSE)
    model$level1_covariance <- list(structure = structure, occasion = as.list(occ), variance_predictors = as.list(vp))
    model$estimation$method <- "ML"
    if (!startsWith(tolower(.or(one("lvr"), "n")), "n")) warn <- c(warn, "The file's latent variable regression (LVR:) isn't read; run it from Other settings.")
  }
  if (!is.null(constraints)) {
    lab <- tryCatch(.build(hlm_spec_from_list(model, data))$st$label, error = function(e) NULL)
    if (is.null(lab) || length(lab) != length(constraints$codes)) warn <- c(warn, "The constrain: line doesn't match the model's fixed effects and was ignored.")
    else {
      sets <- split(lab, constraints$codes); sets <- sets[names(sets) != "0" & lengths(sets) > 1]
      if (length(sets)) model$constraints <- unname(lapply(sets, as.list))
    }
  }
  if (!is.null(model$firc)) warn <- c(warn, "firc:y: HLM's own FIRC iterations are used (their estimates depend on where random slopes' predictors are centered); turn that off in Other settings for the maximum of the FIRC likelihood.")
  used <- c("level1", "level2", "level3", "level4", "nonlin", "fixsigma2", "dospatialcorrelation", "mlf", "mhlm",
            "autoimpute", "autoimputeseed", "level1-augvars", "level2-augvars", "laplace", "agq", "ci_gridsearch", "taylor",
            "level1weight", "level2weight", "level3weight", "level4weight", "heterol1var", "constrain", "firc", "hypoth", "title",
            "varianceknown", "r_e_model", "lvr", paste0("gamma", 1:5))
  harmless <- c("numit", "stopval", "fixtau", "fixtau2", "fixtau3", "fixtaupi", "fixtaubeta", "fixtaugamma", "lev1ols", "accel",
                "resfil1", "resfil2", "resfil3", "resfil4", "resfil1name", "resfil2name", "resfil3name", "resfil4name", "resfiltype", "homvar",
                "graphgammas", "lvr", "lvr-beta", "output", "fulloutput", "macroit", "microit", "stopmacro", "stopmicro", "printvariance-covariance",
                "autoimputeiter", "autoimputekeep")
  ignored <- unique(key[!key %in% c(used, harmless)])
  list(model = model, title = one("title"), mdm = mdm, imputation_mdm = if (length(imp)) as.list(imp),
       hypotheses = hyp, warnings = as.list(warn), ignored = as.list(ignored))
}

#' Write a model as an HLM command file (.hlm)
#'
#' Writes the model in the layout HLM's window program uses, so the file can be
#' opened or run (in batch) by HLM2, HLM3 or HLM4 with an MDM file made from the
#' same data. Level-1 predictors and their level-2 lines are written in the data's
#' column order, which is the order HLM attaches level-2 lines in (see
#' [read_hlm_command()]).
#' @param spec an `hlm_spec`.
#' @param mdm the MDM file name for the header line (optional).
#' @param title the title line.
#' @param imputation_mdm optional further MDM files of a multiply imputed run, one
#'   `#MULTIPLE IMPUTATION MDM:` line each, as HLM's dialogs write them.
#' @param hypotheses optional general linear hypotheses (up to 5), each a list
#'   of contrast rows (one weight per fixed effect, in the printed order), written
#'   as `GAMMA1:` to `GAMMA5:` lines.
#' @details HMLM and HMLM2 models (with [level1_covariance()]) get an
#'   `R_E_MODEL:` line, for HLM's HMLM programs. Cross-classified models (from
#'   [crossed_spec_from_list()] or [hlm_model_crossed()]) get the command files
#'   of HCM2, HCM3 or HLMHCM.
#' @return the file's lines.
#' @export
write_hlm_command <- function(spec, mdm = NULL, title = "HLMSteps model", imputation_mdm = NULL, hypotheses = NULL) {
  if (inherits(spec, "hlm_spec_crossed")) return(.write_cmd_crossed(spec, mdm, title, hypotheses))
  x <- hlm_spec_to_list(spec); st <- spec$settings; d <- spec$data
  hm <- st$hmlm
  four <- identical(spec$levels, 4)
  # HLM4 writes ",4" for a level-3 predictor centered around the level-4 mean (SSI's literacy example);
  # ",3" for a level-2 predictor centered around the level-3 mean follows the same pattern
  cen <- function(c, lev) switch(c, group = if (identical(spec$levels, 4) && lev >= 2) paste0(",", lev + 1) else ",1", grand = ",2", "")
  up <- toupper
  ord1 <- order(match(vapply(x$level1, `[[`, "", "var"), d$l1vars))
  l1 <- x$level1[ord1]
  # the file lists the level-1 coefficients in the data's order, and HLM takes the
  # constrain: line and the GAMMA lines in the file's order of the fixed effects; the
  # constraints' labels and the hypotheses' rows are in the model's order (fixed Dec 2)
  fo <- NULL
  if (length(st$constraints) || length(hypotheses)) {
    st0 <- tryCatch((if (four) .h4_build(spec) else .build(spec))$st, error = function(e) NULL)
    if (!is.null(st0)) fo <- order(match(st0$l1, c("INTRCPT", toupper(vapply(l1, `[[`, "", "var")))), seq_len(nrow(st0)))
  }
  if (length(fo) && length(hypotheses)) {
    hypotheses <- lapply(hypotheses, function(h) {
      perm <- function(r) { r <- unlist(r); if (length(r) == length(fo)) r[fo] else r }
      if (is.list(h)) lapply(h, perm) else perm(h)
    })
  }
  out <- c(if (!is.null(mdm)) paste0("#WHLM CMD FILE FOR ", mdm),
           if (length(imputation_mdm)) paste0("#MULTIPLE IMPUTATION MDM:", unlist(imputation_mdm)))
  model_lines <- function(x) {
  out <- character(0)
  out <- c(out, paste0("level1:", up(x$outcome), "=", paste(c(if (!isFALSE(x$intercept)) "INTRCPT1",
             vapply(l1, function(t) paste0(up(t$var), cen(t$center, 1)), "")), collapse = "+"), "+RANDOM"))
    eq_rhs <- function(e, int, lev, rnd_slash = TRUE) {
      pr <- unlist(e$predictors); ce <- unlist(e$center); if (is.null(ce)) ce <- rep("none", length(pr))
      tt <- c(if (!isFALSE(e$intercept)) int, if (length(pr)) paste0(up(pr), vapply(ce, cen, "", lev = lev)))
      paste0(paste(c(tt, if (isTRUE(e$random)) "random"), collapse = "+"), if (rnd_slash && !four) "/" else "",
             if (length(e$explore)) paste(up(unlist(e$explore)), collapse = ","))
    }
    coefs <- c(if (!isFALSE(x$intercept)) "intercept", vapply(l1, `[[`, "", "var"))
    for (cf in coefs) {
      same <- function(a, b) isTRUE(unname(a) == unname(b))
      e2 <- Filter(function(e) same(e$coef, cf), x$level2)[[1]]
      out <- c(out, paste0("level2:", if (cf == "intercept") "INTRCPT1" else up(cf), "=", eq_rhs(e2, "INTRCPT2", 2)))
      if (spec$levels >= 3) for (l2 in c(if (!isFALSE(e2$intercept)) "intercept", unlist(e2$predictors))) {
        e3 <- Filter(function(e) same(e$coef, cf) && same(e$l2coef, l2), x$level3)[[1]]
        out <- c(out, paste0("level3:", if (l2 == "intercept") "INTRCPT2" else up(l2), "=", eq_rhs(e3, "INTRCPT3", 3)))
        if (four) for (l3 in c(if (!isFALSE(e3$intercept)) "intercept", unlist(e3$predictors))) {
          e4 <- Filter(function(e) same(e$coef, cf) && same(e$l2coef, l2) && same(e$l3coef, l3), x$level4)[[1]]
          out <- c(out, paste0("level4:", if (l3 == "intercept") "INTRCPT3" else up(l3), "=", eq_rhs(e4, "INTRCPT4", 4)))
        }
      }
    }
    out
  }
  # a multinomial model with equations set for one category: one block of model lines per
  # category (0 to M - 2), as HLM's window program writes them
  if (identical(st$family, "multinomial") && (length(spec$l2cat) || length(spec$l3cat))) {
    for (m in 0:(st$categories - 2)) out <- c(out, model_lines(hlm_spec_to_list(.cat_spec(spec, m))))
  } else if (!is.null(mh <- st$mhlm)) {
    # HLM2's multivariate model: mhlm:y, then one block per outcome (the same predictors; each
    # outcome's own random effects)
    out <- c(out, "mhlm:y")
    for (o in mh$outcomes) {
      xo <- x; xo$outcome <- o
      xo$level2 <- lapply(xo$level2, function(e) { cf <- .or(e$coef, "intercept"); e$random <- (if (cf == "intercept") "INTRCPT" else toupper(cf)) %in% mh$random[[o]]; e })
      out <- c(out, model_lines(xo))
    }
  } else out <- c(out, model_lines(x))
  if (!is.null(hm)) {
    # HMLM and HMLM2 (the indicators are in the MDM file; full ML)
    re <- switch(hm$structure, unrestricted = "UNRESTRICTED", homogeneous = "HOMOL1VAR", heterogeneous = "HETL1VAR", ar1 = "AUTOREG",
                 loglinear = paste0("LOGLIN/", paste(up(hm$vpred), collapse = ",")))
    out <- c(out, "numit:100", "stopval:0.0000010000", if (spec$levels >= 3) c("fixtau2:3", "fixtau3:3") else "fixtau:3", "accel:5",
             .cmd_hyp_lines(hypotheses), "lvr:n", paste0("R_E_MODEL:", re),
             if (spec$levels >= 3) "resfil3:n", paste0("title:", title), "output:hlmsteps_output.html", "fulloutput:n")
    return(out)
  }
  fam <- .or(st$family, "normal")
  out <- c(out, paste0("nonlin:", switch(fam, normal = "n", bernoulli = "binomial",
    binomial = paste0("binomial,", up(st$trials)), poisson = if (is.null(st$exposure)) "poisson" else paste0("poisson,", up(st$exposure)),
    ordinal = paste0("ordinal,", st$categories), multinomial = paste0("multinomial,", st$categories))))
  if (fam != "normal") {
    out <- c(out, "macroit:100", "microit:20", "stopmacro:0.0001000000", "stopmicro:0.0000010000")
    if (!isTRUE(st$overdispersion)) out <- c(out, "fixsigma2:1.000000")
    if (identical(st$method, "AGQ")) out <- c(out, paste0("agq:y,100,", .or(st$agq_points, 10)))
    if (identical(st$method, "EMLaplace2")) out <- c(out, "laplace:y,100")
  } else out <- c(out, "numit:100", "stopval:0.0000010000", if (!is.null(st$sigma2_fixed)) paste0("fixsigma2:", formatC(st$sigma2_fixed, format = "f", digits = 6)))
  w <- st$weights
  # each program's own keywords, as HLM's window program writes them: HLM3 and HLM4 don't read
  # fixtau:, and in batch mode they stop to ask about residual files and LVR the file doesn't mention
  fixtau <- switch(as.character(spec$levels), "2" = "fixtau:3", "3" = c("fixtau2:3", "fixtau3:3"),
                   c("fixtaupi:3", "fixtaubeta:3", "fixtaugamma:3"))
  out <- c(out, fixtau, "lev1ols:10", "accel:5",
           paste0("level1weight:", if (!is.null(w$level1)) up(w$level1) else "none"),
           paste0("level2weight:", if (!is.null(w$level2)) up(w$level2) else "none"),
           if (spec$levels >= 3) paste0("level3weight:", if (!is.null(w$level3)) up(w$level3) else "none"),
           if (spec$levels >= 4) paste0("level4weight:", if (!is.null(w$level4)) up(w$level4) else "none"),
           paste0("varianceknown:", if (!is.null(st$vknown)) up(st$vknown) else "none"),
           .cmd_hyp_lines(hypotheses), "resfil1:n", "resfil2:n", if (spec$levels >= 3) "resfil3:n",
           if (spec$levels >= 4) "resfil4:n", "homvar:n")
  if (length(st$constraints)) {
    lab <- if (!is.null(fo)) st0$label else (if (four) .h4_build(spec) else .build(spec))$st$label; codes <- integer(length(lab))
    for (k in seq_along(st$constraints)) codes[lab %in% st$constraints[[k]]] <- k
    if (length(fo) == length(codes)) codes <- codes[fo]
    out <- c(out, paste0("constrain:", paste(codes, collapse = ",")))
  } else out <- c(out, "constrain:N")
  out <- c(out, paste0("heterol1var:", if (length(st$hetero)) paste(up(st$hetero), collapse = ",") else "n"))
  if (isTRUE(st$firc)) out <- c(out, "firc:y")
  if (isTRUE(st$ci_gridsearch)) out <- c(out, "ci_gridsearch:y")
  if (!is.null(st$taylor)) out <- c(out, paste0("taylor:", st$taylor))
  out <- c(out, switch(as.character(spec$levels), "2" = "lvr:n", "3" = "lvr-beta:n"),
           paste0("title:", title), "output:hlmsteps_output.html", "fulloutput:n")
  if (spec$levels == 2 && fam == "normal") out <- c(out, paste0("mlf:", if (identical(st$method, "ML")) "y" else "n"))
  if (!is.null(ai <- st$autoimpute)) {
    a1 <- intersect(ai$aux, d$l1vars); a2 <- intersect(ai$aux, d$l2vars)
    out <- c(out, paste0("autoimpute:", ai$m), "autoimputeiter:100,y", "autoimputekeep:n,n,n",
             if (!is.null(ai$seed)) paste0("autoimputeseed:", ai$seed),
             if (length(a1)) paste0("level1-augvars:", paste(up(a1), collapse = ",")),
             if (length(a2)) paste0("level2-augvars:", paste(up(a2), collapse = ",")))
  }
  out
}
