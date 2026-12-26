# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# What split_run() (R/split.r) does for the differential abundance methods
# only: the features of a count table, which a level may lack; the rows of
# the tables; and the decisions that are more than an adjusted p-value.



#------------------------------------------------------------------------------
# The count table.
#
# A feature with no counts in any of a level's samples is left out of that
# level's analysis, as it wouldn't be in the table of a study of that level
# alone: a method that replaces zeros (by a pseudocount, say) would test it,
# on nothing but the samples' depths, and count it in the adjustment.
#------------------------------------------------------------------------------

# sample_scan()'s `scan` of a count table with its features named, by number
# when they have no names, as every method numbers them: so that a feature
# keeps its number when others are left out.
split_name_features <- function (scan) {
  s  <- scan$xs[[1L]]
  k  <- 3L - s$margin
  x  <- s$x
  dn <- switch(s$kind, base = dimnames(x), slam = x$dimnames, Matrix = x@Dimnames)
  if (is.null(dn)) dn <- list(NULL, NULL)
  if (!length(dn[[k]])) {
    n <- switch(s$kind, base = dim(x)[[k]], slam = if (k == 1L) x$nrow else x$ncol, Matrix = x@Dim[[k]])
    dn[[k]] <- as.character(seq_len(n))
    switch(s$kind, base = dimnames(x) <- dn, slam = x$dimnames <- dn, Matrix = x@Dimnames <- dn)
    scan$xs[[1L]]$x <- x
  }
  scan
}


# Which features have no counts in which levels: a logical matrix, features
# (named) by levels. `code` is each sample's level, of `n`.
split_absent <- function (scan, code, n) {
  s <- scan$xs[[1L]]
  x <- s$x
  if (is.logical(x) && is.matrix(x)) storage.mode(x) <- 'double'
  dn  <- switch(s$kind, base = dimnames(x), slam = x$dimnames, Matrix = x@Dimnames)
  out <- .Call(C_ancombc_nonzero, x, s$margin, code - 1L, n) == 0L
  rownames(out) <- dn[[3L - s$margin]]
  out
}


# Leaves the features `gone` out of the count table in `sub`, the arguments
# of one level's call (and of its `taxonomy`, a row per feature).
split_drop_features <- function (sub, scan, gone) {
  s <- scan$xs[[1L]]
  x <- sub[[scan$input[[1L]]]]
  if (any(gone))
    x <- na_input_subset(list(x = x, kind = s$kind, n = length(gone), margin = 3L - s$margin), !gone)
  # What mieco did to the table (its `.mieco`), which `[` drops.
  info <- mieco_attr(s$x)
  if (!is.null(info) && is.null(mieco_attr(x))) {
    attr(x, '.mieco') <- info
    if (s$kind == 'base' && inherits(s$x, 'mieco')) oldClass(x) <- oldClass(s$x)
  }
  sub[[scan$input[[1L]]]] <- x
  if (any(gone) && !is.null(sub$taxonomy)) sub$taxonomy <- sub$taxonomy[!gone, , drop = FALSE]
  invisible()
}


# lefse()'s `taxonomy`, read before the count table is (a phyloseq object's
# is in it): a function of the features' names that gives a row for each; or
# NULL without one.
split_taxonomy <- function (env) {
  tax <- if (exists('taxonomy', envir = env, inherits = FALSE)) env$taxonomy
  if (is.null(tax)) return (NULL)
  if (isTRUE(tax)) tax <- taxonomy_embedded(env$counts)
  function (features) taxonomy_table(tax, features)
}


# ancombc2()'s `bias_counts`, another table of the same samples: found by
# name in each level, so both tables need the samples' names.
split_bias_counts <- function (env, scan) {
  b <- if (exists('bias_counts', envir = env, inherits = FALSE)) env$bias_counts
  if (is.null(b)) return (invisible())
  if (!is.null(scan$labels) && (length(dim(b)) != 2L || any(scan$labels %in% unlist(dimnames(b))))) return (invisible())
  stop_input('With `split`, `counts` and `bias_counts` must both have sample names.', arg = 'bias_counts')
}



#------------------------------------------------------------------------------
# The table: each level's (`tabs`, by level, from `fits`) with a column
# `reason`, and rows for the features that the level lacks, after its own
# rows. `features` are the count table's; `clades`, that the tables' are
# clades of a taxonomy instead.
#------------------------------------------------------------------------------
split_da_rows <- function (tabs, fits, features, clades = FALSE) {
  own <- lapply(tabs, function (tb) unique(tb$feature))
  all <- if (clades) unique(unlist(own, use.names = FALSE)) else unique(features)
  lapply(stats::setNames(names(tabs), names(tabs)), function (l) {
    tb <- tabs[[l]]
    tb$reason <- split_da_reasons(tb, fits[[l]])
    lost <- setdiff(all, own[[l]])
    if (!length(lost) || !nrow(tb)) return (tb)
    # (lefse()'s clades say what they are: their rank and name.)
    says <- intersect(c('rank', 'clade'), names(tb))
    one <- which(tb$feature == tb$feature[[1L]])
    add <- tb[rep(NA_integer_, length(lost) * length(one)), , drop = FALSE]
    add$feature <- rep(lost, each = length(one))
    for (nm in intersect(c('covariate', 'term'), names(tb))) add[[nm]] <- rep(tb[[nm]][one], length(lost))
    if (length(says)) {
      every <- do.call(rbind, lapply(unname(tabs), function (t) t[c('feature', says)]))
      add[says] <- every[match(add$feature, every$feature), says]
    }
    add$reason <- 'Absent: 0 in every sample of this level.'
    rbind(tb, add)
  })
}


# The reason of a test that the call didn't ask for (rademu()'s
# `score_tests`), which is no shortcoming of the level.
SPLIT_NOT_ASKED <- 'Not among the tests asked for.'

# Why a level's rows have no p-value, or none that was adjusted: what the
# method says, where it does.
split_da_reasons <- function (tb, fit) {
  if (!is.null(tb$reason)) return (split_flag_text(tb$reason))
  out <- rep(NA_character_, nrow(tb))
  if (is.null(tb$p_value)) return (out)
  no    <- is.na(tb$p_value)
  of    <- function (a) { v <- attr(fit, a, exact = TRUE); if (is.null(v)) FALSE else v[tb$feature] %in% TRUE }
  flag  <- tb$flag %||% tb$flag_abundance %||% NA_character_
  flag2 <- tb$flag_prevalence %||% NA_character_
  out[no] <- if (is.null(tb$combination)) 'It could not be tested in this level.'
             else 'Its best combination is every group, which has no test.'
  out <- ifelse(no & !is.na(flag2), split_flag_text(flag2), out)
  out <- ifelse(no & !is.na(flag), split_flag_text(flag), out)
  out[no & of('filtered')]      <- 'Filtered: too few counts in this level.'
  out[no & of('cooks_outlier')] <- "It has an outlier (Cook's distance)."
  if (is_mieco(fit, 'rademu')) {
    out[no & tb$zero_comparison %in% TRUE] <- 'Neither of the groups compared has counts of it in this level.'
    out[no & !rademu_was_tested(tb, attr(fit, 'converged', exact = TRUE))] <- SPLIT_NOT_ASKED
  }
  out[!no & is.na(tb$p_adjusted)] <- 'Left out of the adjustment by independent filtering.'
  out
}


# The groups compared are not the same in every level: the reference of a
# model's variable is its first group with samples in the level, and a test
# of two groups without `contrast` compares the two that the level has.
split_reference_warning <- function (fits, what) {

  n    <- length(fits)
  refs <- lapply(fits, function (f) {
    lv <- attr(attr(f, 'design', exact = TRUE), 'xlevels', exact = TRUE)
    if (length(lv) && !da_ftests(f)) vapply(lv, function (v) as.character(v)[[1L]], '')
  })
  for (v in unique(unlist(lapply(refs, names)))) {
    r   <- vapply(refs, function (x) if (v %in% names(x)) x[[v]] else NA_character_, '')
    top <- names(sort(table(factor(r, unique(r))), decreasing = TRUE))[[1L]]
    odd <- which(!is.na(r) & r != top)
    if (length(odd)) warning(
      split_where(names(fits)[odd], n, what), ", the coefficients of '", v, "' are differences from ", name_list(unique(r[odd])),
      ', as ', name_list(top), ' has no samples there: they are not the comparisons of the other levels.', call. = FALSE )
  }

  pairs <- vapply(fits, function (f) {
    ct <- if (is.null(attr(f, 'design', exact = TRUE))) attr(f, 'contrast', exact = TRUE)
    if (length(ct) == 2L) paste0("'", ct[[1L]], "' with ", if (is.na(ct[[2L]])) 'all others' else paste0("'", ct[[2L]], "'")) else NA_character_
  }, '')
  if (length(unique(pairs)) > 1L)
    warning(
      'The levels of ', what, ' compare different groups: ',
      paste(vapply(unique(pairs), function (p) paste0(p, ' in ', name_list(names(fits)[pairs == p], 3L)), ''), collapse = '; '),
      '. Give `contrast` to compare the same two in each.', call. = FALSE )
  invisible()
}



# The arguments of a volcano or MA plot in panels (plot_split()): fewer names
# than in a plot of its own, and one coefficient of a model, which a level may
# lack (`skip`).
SPLIT_LABELS <- 3L
split_args_mieco_da <- function (x, shown, args) {
  if (length(shown) > 1L && !'labels' %in% names(args)) args$labels <- SPLIT_LABELS
  if (is.null(x[['covariate']])) return (list(args = args))
  cov <- split_covariate(x, args$covariate)
  if ('covariate' %in% names(formals(mieco_method('plot', x)))) args$covariate <- cov$covariate
  list(args = args, skip = cov$skip)
}


# The coefficient that every panel of a split model's figure draws: the
# user's, else the first that a level would draw by itself and that most
# levels have. `skip`, by level, says so in the panel of a level without it (a
# group with no samples there), and is NA for the others.
split_covariate <- function (x, covariate = NULL) {
  info <- split_info(x)
  fits <- attr(x, 'fits', exact = TRUE)
  has  <- lapply(fits, function (f) unique(as.character(f$covariate)))
  if (is.null(covariate)) {
    own <- vapply(fits, da_rank_covariate, '', NULL)
    cnt <- vapply(unique(own), function (v) sum(vapply(has, function (h) v %in% h, NA)), 0L)
    covariate <- names(cnt)[[which.max(cnt)]]
  }
  if (!is.character(covariate) || length(covariate) != 1L || !covariate %in% unlist(has))
    stop_input('`covariate` must be one of ', name_list(unique(unlist(has))), '.', arg = 'covariate')
  skip <- rep(NA_character_, nrow(info$levels))
  skip[match(names(fits), split_names(info))] <- ifelse(
    vapply(has, function (h) covariate %in% h, NA), NA, paste0('No coefficient "', term_label(covariate), '" in this level.'))
  list(covariate = covariate, skip = skip)
}


#------------------------------------------------------------------------------
# Decisions that are more than an adjusted p-value of at most `alpha`: made
# again, from the p-values adjusted over the levels, in the combined table
# `tb` (SPLIT_FNS' `decide`).
#------------------------------------------------------------------------------

# The methods that reject below `alpha`, not at it.
DA_REJECTS_BELOW <- list(corncob = TRUE, deseq2 = TRUE, deseq2_lrt = TRUE)


# dirmult_ttest(): the interval must exclude 0 too.
split_decide_dirmult_ttest <- function (tb, fits, column, method) {
  lo <- tb$ci_lower
  hi <- tb$ci_upper
  ok <- (lo > 0 & hi > 0) | (lo < 0 & hi < 0)
  tb$reject <- split_reject(tb, tb$p_adjusted, attr(fits[[1L]], 'alpha', exact = TRUE))
  tb$reject[!ok %in% TRUE & !is.na(tb$reject)] <- FALSE
  tb
}


# maaslin3(): its abundance and prevalence models' p-values are one family,
# over the levels too; `reject` is TRUE for either, or for the joint test.
split_decide_maaslin3 <- function (tb, fits, column, method) {
  alpha <- attr(fits[[1L]], 'alpha', exact = TRUE)
  # (Those with an error had no part in the adjustment, and have no `q_`.)
  p <- c(ifelse(is.na(tb$q_abundance), NA, tb$p_abundance), ifelse(is.na(tb$q_prevalence), NA, tb$p_prevalence))
  q <- alpha_adjust(p, rep(1L, length(p)), method)
  q[is.na(p)] <- c(tb$q_abundance, tb$q_prevalence)[is.na(p)]
  i <- seq_len(nrow(tb))
  tb$q_abundance  <- q[i]
  tb$q_prevalence <- q[-i]
  ab <- split_reject(tb, tb$q_abundance, alpha)  & is.na(tb$flag_abundance)
  pr <- split_reject(tb, tb$q_prevalence, alpha) & (is.na(tb$flag_prevalence) | tb$flag_prevalence == M3_TEXT[['small_groups']])
  tb$reject <- split_reject(tb, tb$p_adjusted, alpha) | ab | pr
  tb$reject_abundance  <- ab
  tb$reject_prevalence <- pr
  tb
}


# ancombc(), ancombc2(): with the sensitivity analysis, a decision is robust
# when it is the same with each pseudocount, whose p-values are adjusted
# over the levels as the main fit's are.
split_decide_ancombc <- function (tb, fits, column, method) {
  alpha <- attr(fits[[1L]], 'alpha', exact = TRUE)
  tb$reject <- split_reject(tb, tb$p_adjusted, alpha)
  if (is.null(tb$passed_ss)) return (tb)
  fam    <- split_families(tb, 'covariate')
  passed <- rep(TRUE, nrow(tb))
  for (k in seq_along(attr(fits[[1L]], 'sensitivity', exact = TRUE)$fits)) {
    p <- rep(NA_real_, nrow(tb))
    for (l in names(fits)) {
      f <- attr(fits[[l]], 'sensitivity', exact = TRUE)$fits[[k]]
      p[which(as.character(tb[[column]]) == l)[seq_len(nrow(f))]] <- f$p_value
    }
    passed <- passed & split_reject(tb, alpha_adjust(p, fam, method), alpha) == tb$reject
  }
  tb$passed_ss     <- passed
  tb$reject_robust <- tb$reject & passed
  tb
}
