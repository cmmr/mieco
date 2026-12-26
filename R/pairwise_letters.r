# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# Compact letter displays of pairwise tests: Piepho's (2004) insert-absorb
# algorithm with its sweep, written from the paper (clean room: the
# reference implementations, multcompView and multcomp, are GPL-2 and were
# run for fixtures only). See plans/pairwise_letters.md.



#' Compact Letter Display of Pairwise Tests
#'
#' Summarizes all the pairwise comparisons of a test as letters, one string
#' per group ("a", "ab", "b"), such that **two groups share a letter if and
#' only if their comparison is not significant**: the compact letter display
#' (CLD) that papers put above box plots and in tables of group means.
#'
#' @param x  The pairwise comparisons: a mieco result with pairs (one made
#'        with `split` gives letters for each level, see [mieco_split]), a named
#'        list of them, or plain p-values (see "Input").
#'
#' @param alpha  The significance level: a pair differs when its p-value is
#'        at most `alpha`. Ignored for logical input. Default: `0.05`.
#'
#' @param column  Which column of a pairwise table decides: `NULL` takes
#'        `p_adjusted` when the table has it, else `p_value`, so adjusted
#'        p-values decide wherever there are any. A column name picks
#'        another, such as `"p_value"` for raw p-values or `permdisp()`'s
#'        `"p_adjusted_perm"` for its permutation p-values. A logical column
#'        is read as "differs" (`TRUE`). Only for tables: an error for a
#'        matrix or vector.
#'
#' @param order_by  Which group gets "a", then "b", and so on:
#'   * `NULL` (the default): the groups' own order (the levels of the
#'     factor the test compared, as its pairs list them);
#'   * `"mean"` or `"median"`: the groups' means or medians of the tested
#'     values, for the tests of alpha diversity values, which keep them (of
#'     each metric for each metric's letters);
#'   * a character vector of group names: those groups first, in that
#'     order, then the others in their own order;
#'   * a named numeric vector: the groups ranked by their values (such as
#'     `permdisp()`'s `dispersions`), those without one last.
#'
#' @param decreasing  With a numeric ranking (`"mean"`, `"median"`, or
#'        values): `TRUE` gives "a" to the largest, `FALSE` to the smallest.
#'        Default: `TRUE`.
#'
#' @param sweep  Run Piepho's sweep, which removes the letters that no
#'        comparison needs. `FALSE` keeps every maximal set of groups that
#'        don't differ, as `multcompView::multcompLetters()` does. Default:
#'        `TRUE`.
#'
#' @return A data frame (a mieco result of kind `pairwise_letters`) with one
#'   row per group of each test, in the groups' own order:
#'
#'   * the columns that tell the tests apart, if there are several:
#'     `test` (the names of a list), `metric` (for tests of several alpha
#'     diversity metrics), the variables `at` sets ([alpha_lm()],
#'     [da_lm()]), `feature` ([ancombc_pairwise()], [da_lm()]) and the
#'     column that `split` named (`split_group` when it is called `group`);
#'   * `group`: the group;
#'   * `letters`: its letters.
#'
#'   Attributes: `alpha`, `column` (the column that decided; `NA` for
#'   logical input) and `sweep`.
#'
#' @section Input:
#' `x` can be:
#'
#' * **A mieco result with pairwise comparisons:** [alpha_wilcoxon()] or
#'   [alpha_ttest()] of two groups or with `pairwise = TRUE`;
#'   [alpha_kruskal()] and [alpha_lm()] with `pairwise = TRUE` (also with
#'   `at` and `trend`); the same through [alpha_test()];
#'   [permanova()], [anosim()], [mrpp()] and [permdisp()] with
#'   `pairwise = TRUE`; [ancombc_pairwise()]; and [da_lm()] with
#'   `pairwise = TRUE` (its `p_adjusted`, over the features for each pair,
#'   decides by default). Each metric (and each value of `at`, and each
#'   feature) is a test of its own, with letters of its own.
#' * **A named list** of such results, as from running a test in each site
#'   or stratum: letters for each, told apart by a `test` column.
#' * **A data frame** with columns `group1`, `group2` and the p-values (see
#'   `column`), one row per pair, from mieco or elsewhere; with a `metric`
#'   column, one test per metric.
#' * **A matrix** of p-values (or logicals: `TRUE` where groups differ),
#'   with the groups' names on its rows and columns: square, or one
#'   triangle, as the `p.value` of [stats::pairwise.wilcox.test()] and
#'   [stats::pairwise.t.test()] (whose results can be given as they are);
#'   or a `dist` of p-values. Where both triangles have a value they must
#'   agree.
#' * **A named vector** of p-values or logicals whose names are pairs,
#'   `"a-b"`, as `multcompView::multcompLetters()` takes them (and
#'   `TukeyHSD(fit)$group[, "p adj"]` gives them). Each name must have one
#'   "-"; give a data frame for group names that contain one.
#'
#' A pair whose p-value is `NA`, or that is missing, cannot show a
#' difference: it is taken as not significant, so the two groups may share
#' a letter, and a warning names it.
#'
#' @details
#'
#' **The algorithm** (Piepho 2004). Start with one letter that every group
#' has. For each significant pair, split every letter that both groups have
#' into two, one without each of them (*insert*), then drop every letter
#' whose groups all have another letter too (*absorb*). The letters are
#' then exactly the largest sets of groups no two of which differ, whatever
#' the order of the pairs. The *sweep* then visits each letter, and each
#' group that has it, and takes the letter from the group when every other
#' group with that letter shares another letter with it.
#'
#' **What is guaranteed.** Groups share a letter if and only if their
#' comparison is not significant (with non-transitive results, such as a
#' and b alike, b and c alike, but a and c different, a group has several
#' letters). Every group has at least one letter. After the sweep, every
#' letter of every group is needed: taking it away would leave a pair that
#' doesn't differ without a common letter (or the group without any).
#' Neither step promises the fewest letters overall, which is a much
#' harder problem (Gramm et al. 2007); for the results of real tests the
#' two rarely differ.
#'
#' **Which group gets "a".** Letters are named in the order of the groups
#' (`order_by`): the first letter is the one of the first group (with
#' several, the one shared with the next groups in order), and so on, by
#' sorting the letters' groups. Beyond 52 letters (`a`-`z`, `A`-`Z`) they
#' continue as `.a`, `.b`, ..., `..a`, as multcompView's do.
#'
#' **Matching multcompView and multcomp.** With `sweep = FALSE`,
#' `pairwise_letters()` gives `multcompView::multcompLetters()`'s letters,
#' string for string, on the same significance pattern and group order.
#' Without redundant letters (most results of real tests) the sweep changes
#' nothing, and the letters are also those of `multcomp::cld()`, which
#' names its letters the same way.
#'
#' **Differences from multcompView and multcomp.**
#'
#' * A pair differs when its p-value is at most `alpha`, mieco's rule
#'   wherever it rejects (`reject` columns); both references use `<`, so
#'   they differ for a p-value of exactly `alpha`.
#' * multcompView doesn't sweep (its documentation says so), so it can
#'   return letters that no comparison needs.
#' * Missing comparisons and `NA` p-values are taken as not significant,
#'   with a warning; multcompView stops with an error.
#' * `order_by` replaces multcompView's `multcompLetters2()` to
#'   `multcompLetters4()` (ordered by means) and `reversed`, and multcomp's
#'   `decreasing` (which reverses the letters).
#'
#' **Same names in other packages**
#'
#' None. The same displays come from `multcomp::cld()`,
#' `multcompView::multcompLetters()`, `rcompanion::cldList()` and the
#' `groups` of `agricolae`'s tests. `cld()` was not used as the name, to
#' leave `multcomp::cld()` (a generic that `emmeans` users call) unmasked.
#'
#' @references
#' `r mieco_refs('piepho2004', 'gramm2007')`
#'
#' @seealso [alpha_test_plots] (`letters = TRUE` draws them on box plots),
#'   [alpha_test()], [permanova()], [alpha_table()]
#'
#' @export
#' @examples
#'     set.seed(1)
#'     counts <- matrix(rpois(32 * 40, 4), 32, 40)
#'     counts[1:8, 1:10]   <- 0
#'     counts[25:32, 1:20] <- 0
#'     grp  <- rep(c('ctrl', 'low', 'mid', 'high'), each = 8)
#'     adiv <- sapply(c('shannon', 'observed'), alpha_div, counts = counts)
#'
#'     # Letters per metric, from Dunn's tests after Kruskal-Wallis.
#'     res <- alpha_kruskal(adiv, grp, pairwise = TRUE)
#'     pairwise_letters(res)
#'
#'     # "a" for the group with the largest mean; raw p-values.
#'     pairwise_letters(res, order_by = 'mean', column = 'p_value')
#'
#'     # On the box plot.
#'     plot_box(res, letters = TRUE)
#'
#'     # Pairwise PERMANOVA.
#'     pairwise_letters(permanova(bray(counts), grp, pairwise = TRUE))
#'
#'     # p-values from elsewhere.
#'     pw <- pairwise.wilcox.test(adiv[, 'shannon'], grp, exact = FALSE)
#'     pairwise_letters(pw)
#'     pairwise_letters(c('a-b' = 0.01, 'a-c' = 0.2, 'b-c' = 0.03))
#'
pairwise_letters <- function (
    x, alpha = 0.05, column = NULL, order_by = NULL, decreasing = TRUE,
    sweep = TRUE ) {
  mieco_begin('pairwise_letters')

  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) || alpha <= 0 || alpha >= 1)
    stop_input('`alpha` must be a single number between 0 and 1.', arg = 'alpha')
  if (!is.null(column) && (!is.character(column) || length(column) != 1L || is.na(column)))
    stop_input('`column` must be NULL or a single column name.', arg = 'column')
  for (a in c('decreasing', 'sweep'))
    if (!isTRUE(get(a)) && !isFALSE(get(a)))
      stop_input('`', a, '` must be TRUE or FALSE.', arg = a)

  tests <- cld_tests(x, column, alpha)
  if (!length(tests))
    stop_input('`x` has no pairwise comparisons.', arg = 'x')
  rank_by <- cld_order_check(order_by, tests)

  # Missing comparisons: one warning per test.
  for (t in tests)
    if (length(t$missing))
      warning(
        if (!is.null(t$label)) paste0(t$label, ': '),
        'no p-value for ', cld_list(t$missing),
        ', taken as not significant.', call. = FALSE )

  cache <- new.env(parent = emptyenv())
  rows  <- lapply(tests, function (t) {
    ord <- cld_group_order(t, rank_by, decreasing)
    lt  <- cld_letters(t$differs[ord, ord, drop = FALSE], sweep, cache)
    out <- data.frame(group = t$groups, letters = lt[match(t$groups, t$groups[ord])],
                      stringsAsFactors = FALSE)
    if (length(t$keys)) cbind(t$keys[rep(1L, nrow(out)), , drop = FALSE], out) else out
  })

  keys <- unique(unlist(lapply(tests, function (t) names(t$keys))))
  rows <- lapply(rows, function (r) {
    for (k in setdiff(keys, names(r))) r[[k]] <- NA
    r[c(keys, 'group', 'letters')]
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL

  used <- unique(vapply(tests, function (t) t$column, ''))
  attr(out, 'alpha')  <- alpha
  attr(out, 'column') <- if (length(used) == 1L) used else paste(used, collapse = ', ')
  attr(out, 'sweep')  <- sweep

  new_mieco(out, 'pairwise_letters',
            title = title_of('Compact Letter Display', mieco_title(x)))
}



#------------------------------------------------------------------------------
# The tests in `x`, each a list of:
#   groups   the groups, in their own order;
#   differs  a groups x groups logical matrix: TRUE where the pair differs
#            (diagonal FALSE; missing pairs FALSE);
#   missing  the pairs without a value ("a-b");
#   keys     a one-row data frame of what tells this test from the others
#            (NULL for one test);
#   label    the keys as text, for warnings;
#   values   NULL, or list(y, g): the tested values and their groups, for
#            order_by = 'mean' or 'median';
#   column   the column that decided (NA for logical input).
#------------------------------------------------------------------------------
cld_tests <- function (x, column, alpha) {

  # A split result: the letters of each level, from its p-values adjusted
  # over the levels.
  if (is_mieco(x, 'split')) {
    info <- split_info(x)
    by   <- split_column(info$column, c('group', 'letters'))  # The table has columns of its own by these names.
    out  <- lapply(which(info$levels$tested), function (i)
      lapply(cld_tests(split_fit(x, i), column, alpha), function (t) {
        key     <- stats::setNames(data.frame(split_names(info)[[i]], stringsAsFactors = FALSE), by)
        t$keys  <- if (is.null(t$keys)) key else cbind(key, t$keys)
        t$label <- cld_label(t$keys)
        t
      }))
    return (unlist(out, recursive = FALSE))
  }

  if (is_mieco(x, 'alpha_test'))       return (cld_alpha_tests(x, column, alpha))
  if (is_mieco(x, 'ancombc_pairwise')) return (cld_ancombc_tests(x, column, alpha))
  if (is_mieco(x, 'da_lm'))            return (cld_da_lm_tests(x, column, alpha))
  if (is_mieco(x, 'test') && is.list(x) && !is.null(x[['pairwise']]))
    return (cld_beta_tests(x, column, alpha))
  if (is_mieco(x, 'test') || is_mieco(x, 'da'))
    stop_input(
      '`x` has no pairwise comparisons',
      if (is_mieco(x, 'test')) ': run the test with `pairwise = TRUE`', '.', arg = 'x' )

  if (inherits(x, 'pairwise.htest')) x <- x$p.value
  if (inherits(x, 'dist'))           x <- as.matrix(x)

  if (is.data.frame(x)) {
    if (!all(c('group1', 'group2') %in% names(x)))
      stop_input('A data frame `x` needs columns `group1` and `group2`, and the p-values.', arg = 'x')
    keys <- if ('metric' %in% names(x)) 'metric' else character(0)
    return (cld_table_tests(x, keys, column, alpha))
  }

  if (is.list(x) && !is.object(x)) {
    if (!length(x)) return (list())
    nm <- names(x)
    if (is.null(nm)) nm <- as.character(seq_along(x))
    nm[!nzchar(nm)] <- as.character(seq_along(x))[!nzchar(nm)]
    out <- list()
    for (i in seq_along(x)) {
      el <- x[[i]]
      if (is.list(el) && !is.object(el) && !is.data.frame(el))
        stop_input('`x` must be a list of results, not a list of lists.', arg = 'x')
      ts <- cld_tests(el, column, alpha)
      for (t in ts) {
        t$keys  <- if (is.null(t$keys)) data.frame(test = nm[[i]], stringsAsFactors = FALSE)
                   else cbind(data.frame(test = nm[[i]], stringsAsFactors = FALSE), t$keys)
        t$label <- cld_label(t$keys)
        out[[length(out) + 1L]] <- t
      }
    }
    return (out)
  }

  if (!is.null(column))
    stop_input('`column` is for tables of pairs; `x` is a ',
               if (is.matrix(x)) 'matrix' else 'vector', '.', arg = 'column')

  if (is.matrix(x)) return (list(cld_matrix_test(x, alpha)))

  if (is.atomic(x) && (is.numeric(x) || is.logical(x)) && is.null(dim(x)))
    return (list(cld_vector_test(x, alpha)))

  stop_input(
    '`x` must be a mieco result with pairwise comparisons, a list of them, ',
    'a data frame with `group1` and `group2`, a matrix of p-values, or a ',
    'named vector of them.', arg = 'x' )
}


# Tests of alpha diversity values: the pairs of each metric (and of each
# value of alpha_lm()'s `at`).
cld_alpha_tests <- function (x, column, alpha) {

  id <- attr(x, 'method', exact = TRUE)
  if (identical(id, 'alpha_cor'))
    stop_input('`x` is a correlation: it has no groups to compare.', arg = 'x')
  df <- if (id %in% c('alpha_wilcoxon', 'alpha_ttest')) x else attr(x, 'pairwise', exact = TRUE)
  if (!is.data.frame(df) || !nrow(df) || !all(c('group1', 'group2') %in% names(df)))
    stop_input(
      '`x` has no pairwise comparisons: run ', id, '() with `pairwise = TRUE`',
      if (id %in% c('alpha_wilcoxon', 'alpha_ttest')) ' or on two groups', '.', arg = 'x' )
  df <- as.data.frame(mieco_plain(df), stringsAsFactors = FALSE)
  if (anyNA(df$group2))
    stop_input(
      '`x` compares one group with all the others together, not pairs of ',
      'groups: run ', id, '() with `pairwise = TRUE`.', arg = 'x' )

  # alpha_lm()'s and alpha_gam()'s pairs at the values `at` sets: one test
  # per value.
  own <- c('metric', 'group1', 'group2', 'n1', 'n2', 'estimate', 'se', 'dof', 't', 'z',
           'ci_lower', 'ci_upper', 'cohen_d', 'p_value', 'p_adjusted')
  at  <- if (id %in% c('alpha_lm', 'alpha_gam')) setdiff(names(df), own) else character(0)

  tests <- cld_table_tests(df, c('metric', at), column, alpha)
  vals  <- attr(x, 'values', exact = TRUE)
  lapply(tests, function (t) {
    m <- t$keys$metric
    if (!is.null(vals) && !is.null(vals$groups) && m %in% colnames(vals$x))
      t$values <- list(y = vals$x[, m], g = as.character(vals$groups))
    if (length(at) == 0L && length(unique(df$metric)) == 1L) {
      t$keys  <- NULL
      t$label <- NULL
    }
    t
  })
}


# permanova(), anosim(), mrpp(), permdisp(): the `pairwise` table, whose
# rows are named "a-b" in utils::combn() order of the levels.
cld_beta_tests <- function (x, column, alpha) {

  df  <- x$pairwise
  lev <- names(x$dispersions)
  if (is.null(lev)) lev <- names(x$class_n)
  if (is.null(lev)) lev <- cld_combn_levels(rownames(df))
  k   <- length(lev)
  if (nrow(df) != k * (k - 1L) / 2L)
    stop_mieco('The pairwise table has ', nrow(df), ' rows, not one per pair of ', k, ' groups.')  # nocov
  cb  <- utils::combn(k, 2L)
  df  <- data.frame(group1 = lev[cb[1L, ]], group2 = lev[cb[2L, ]], df,
                    stringsAsFactors = FALSE, check.names = FALSE)
  cld_table_tests(df, character(0), column, alpha)
}


# The levels behind pair labels "a-b" in utils::combn() order: the one
# reading of the labels (group names may contain "-") that gives them back.
cld_combn_levels <- function (labs) {

  m <- length(labs)
  k <- (1 + sqrt(1 + 8 * m)) / 2
  if (m < 1L || k != round(k))
    stop_input('The pairwise table\'s rows are not one per pair of groups.', arg = 'x')
  k <- as.integer(k)
  cb <- utils::combn(k, 2L)

  found <- list()
  dash  <- gregexpr('-', labs[[1L]], fixed = TRUE)[[1L]]
  for (s in dash[dash > 0]) {
    lev <- c(substr(labs[[1L]], 1L, s - 1L), substring(labs[[1L]], s + 1L))
    ok  <- TRUE
    if (k > 2L) for (t in 2L:(k - 1L)) {
      pre <- paste0(lev[[1L]], '-')
      if (!startsWith(labs[[t]], pre)) { ok <- FALSE; break }
      lev <- c(lev, substring(labs[[t]], nchar(pre) + 1L))
    }
    if (ok && !anyDuplicated(lev) && identical(paste(lev[cb[1L, ]], lev[cb[2L, ]], sep = '-'), labs))
      found[[length(found) + 1L]] <- lev
  }
  found <- unique(found)
  if (length(found) != 1L)
    stop_input(
      'Can\'t tell the groups apart in the pairwise table\'s row names (',
      cld_list(utils::head(labs, 3L)), '): give it as a data frame with ',
      '`group1` and `group2` columns.', arg = 'x' )
  found[[1L]]
}


# ancombc_pairwise(): letters per feature. Comparisons are "b - a".
cld_ancombc_tests <- function (x, column, alpha) {

  df <- as.data.frame(mieco_plain(x), stringsAsFactors = FALSE)
  sp <- strsplit(as.character(df$comparison), ' - ', fixed = TRUE)
  ok <- lengths(sp) == 2L
  if (!all(ok))
    stop_input(
      '`x` has comparisons that are not pairs of groups (',
      cld_list(utils::head(unique(df$comparison[!ok]), 3L)), ').', arg = 'x' )
  df$group1 <- vapply(sp, `[[`, '', 2L)
  df$group2 <- vapply(sp, `[[`, '', 1L)
  cld_table_tests(df, 'feature', column, alpha)
}


# da_lm() with pairwise = TRUE: letters per feature (and value of `at`).
cld_da_lm_tests <- function (x, column, alpha) {

  df <- attr(x, 'pairwise', exact = TRUE)
  if (!is.data.frame(df) || !nrow(df))
    stop_input('`x` has no pairwise comparisons: run da_lm() with `pairwise = TRUE`.', arg = 'x')
  own <- c('feature', 'group1', 'group2', 'estimate', 'se', 'dof', 't', 'z',
           'ci_lower', 'ci_upper', 'cohen_d', 'p_value', 'p_adjusted', 'reject')
  at  <- setdiff(names(df), own)
  cld_table_tests(as.data.frame(df, stringsAsFactors = FALSE), c('feature', at), column, alpha)
}


# A data frame of pairs (group1, group2, the deciding column), split into
# tests by the `keys` columns.
cld_table_tests <- function (df, keys, column, alpha) {

  if (is.null(column)) {
    column <- if ('p_adjusted' %in% names(df)) 'p_adjusted'
              else if ('p_value' %in% names(df)) 'p_value'
    if (is.null(column))
      stop_input('The pairs have no `p_adjusted` or `p_value` column: name one with `column`.', arg = 'column')
  }
  if (!column %in% names(df))
    stop_input(
      '`column = "', column, '"` is not a column of the pairs: ',
      paste0('"', names(df), '"', collapse = ', '), '.', arg = 'column' )
  v <- df[[column]]
  if (is.logical(v)) {
    differs <- v
    column  <- NA_character_
  }
  else {
    if (!is.numeric(v) || any(v < 0 | v > 1, na.rm = TRUE))
      stop_input('`', column, '` must hold p-values (between 0 and 1) or logicals.', arg = 'column')
    differs <- v <= alpha
  }

  g1 <- as.character(df$group1)
  g2 <- as.character(df$group2)
  if (anyNA(g1) || anyNA(g2))
    stop_input('Every pair needs two groups (`group1` and `group2` without NA).', arg = 'x')

  split_by <- if (length(keys)) interaction(df[keys], drop = TRUE, lex.order = TRUE, sep = '\r')
              else factor(rep(1L, nrow(df)))
  # Tests in the order they first appear.
  split_by <- factor(split_by, levels = unique(as.character(split_by)))
  lapply(split(seq_len(nrow(df)), split_by), function (i) {
    t <- cld_pairs_test(g1[i], g2[i], differs[i])
    if (length(keys)) {
      t$keys  <- df[i[[1L]], keys, drop = FALSE]
      rownames(t$keys) <- NULL
      for (k in keys) if (is.factor(t$keys[[k]])) t$keys[[k]] <- as.character(t$keys[[k]])
      t$label <- cld_label(t$keys)
    }
    t$column <- column
    t
  })
}


# A square or triangular matrix of p-values or logicals.
cld_matrix_test <- function (x, alpha) {

  rn <- rownames(x)
  cn <- colnames(x)
  if (nrow(x) == ncol(x) && is.null(cn)) cn <- rn
  if (nrow(x) == ncol(x) && is.null(rn)) rn <- cn
  if (is.null(rn) || is.null(cn))
    stop_input('A matrix `x` needs the groups\' names on its rows and columns.', arg = 'x')
  if (!is.logical(x) && !is.numeric(x))
    stop_input('A matrix `x` must hold p-values or logicals.', arg = 'x')

  logical_in <- is.logical(x)
  if (!logical_in && any(x < 0 | x > 1, na.rm = TRUE))
    stop_input('A matrix `x` of numbers must hold p-values, between 0 and 1.', arg = 'x')

  ij <- which(outer(rn, cn, '!='), arr.ind = TRUE)
  v  <- x[ij]
  t  <- cld_pairs_test(rn[ij[, 1L]], cn[ij[, 2L]],
                       if (logical_in) v else v <= alpha,
                       groups = unique(c(cn, rn)), skip_na = TRUE)
  t$column <- NA_character_
  t
}


# A named vector of p-values or logicals, names "a-b".
cld_vector_test <- function (x, alpha) {

  nm <- names(x)
  if (is.null(nm) || anyNA(nm))
    stop_input('A vector `x` needs names, the pairs: "a-b".', arg = 'x')
  sp <- strsplit(nm, '-', fixed = TRUE)
  if (!all(lengths(sp) == 2L) || any(!nzchar(unlist(sp))) || any(endsWith(nm, '-')))
    stop_input(
      'The names of a vector `x` must be pairs "a-b" with one "-" each (',
      cld_list(utils::head(nm[lengths(sp) != 2L | endsWith(nm, '-')], 3L)),
      '): give group names with "-" as a data frame with `group1` and `group2`.', arg = 'x' )
  if (is.numeric(x) && any(x < 0 | x > 1, na.rm = TRUE))
    stop_input('A vector `x` of numbers must hold p-values, between 0 and 1.', arg = 'x')
  t <- cld_pairs_test(vapply(sp, `[[`, '', 1L), vapply(sp, `[[`, '', 2L),
                      if (is.logical(x)) unname(x) else unname(x) <= alpha)
  t$column <- NA_character_
  t
}


# One test from its pairs: g1[i] and g2[i] differ if `differs[i]` (NA:
# unknown). `groups` defaults to unique(c(g1, g2)): the levels, for pairs
# in utils::combn() order, and multcompView's order for its input. With
# `skip_na`, NA entries are ignored when another entry gives the pair
# (a triangular matrix).
cld_pairs_test <- function (g1, g2, differs, groups = NULL, skip_na = FALSE) {

  if (any(g1 == g2))
    stop_input('A group is compared with itself (', cld_list(unique(g1[g1 == g2])), ').', arg = 'x')
  if (is.null(groups)) groups <- unique(c(g1, g2))
  k <- length(groups)
  if (k < 2L) stop_input('`x` compares fewer than two groups.', arg = 'x')  # nocov

  a <- match(g1, groups)
  b <- match(g2, groups)
  lo <- pmin(a, b)
  hi <- pmax(a, b)
  if (skip_na) {
    keep <- !is.na(differs)
    lo <- lo[keep]; hi <- hi[keep]; differs <- differs[keep]
  }

  key <- (lo - 1L) * k + hi
  dup <- duplicated(key)
  if (any(dup)) {
    for (d in unique(key[dup])) {
      v <- differs[key == d]
      if (length(unique(v)) > 1L)
        stop_input(
          'The pair ', groups[[(d - 1L) %/% k + 1L]], '-', groups[[(d - 1L) %% k + 1L]],
          ' is given twice, with different results.', arg = 'x' )
    }
  }

  D <- matrix(NA, k, k, dimnames = list(groups, groups))
  D[cbind(lo, hi)] <- differs
  D[cbind(hi, lo)] <- differs
  diag(D) <- FALSE

  miss <- which(is.na(D) & upper.tri(D), arr.ind = TRUE)
  miss <- miss[order(miss[, 1L], miss[, 2L]), , drop = FALSE]
  D[is.na(D)] <- FALSE

  list(groups  = groups, differs = D,
       missing = paste(groups[miss[, 1L]], groups[miss[, 2L]], sep = '-'),
       keys = NULL, label = NULL, values = NULL)
}


cld_label <- function (keys) {
  paste(vapply(names(keys), function (k) paste(k, keys[[k]][[1L]]), ''), collapse = ', ')
}

cld_list <- function (s) {
  s <- as.character(s)
  if (length(s) > 6L) s <- c(s[1:5], paste('and', length(s) - 5L, 'more'))
  paste(s, collapse = ', ')
}



#------------------------------------------------------------------------------
# `order_by`, checked against the tests' groups. Returns NULL (own order),
# 'mean', 'median', list(names = <character>), or list(values = <named
# numeric>).
#------------------------------------------------------------------------------
cld_order_check <- function (order_by, tests) {

  if (is.null(order_by)) return (NULL)
  all_groups <- unique(unlist(lapply(tests, `[[`, 'groups')))

  if (is.character(order_by) && length(order_by) == 1L && order_by %in% c('mean', 'median') &&
      !order_by %in% all_groups) {
    if (any(vapply(tests, function (t) is.null(t$values), NA)))
      stop_input(
        '`order_by = "', order_by, '"` needs the tested values, which only the ',
        'tests of alpha diversity values keep: give the groups\' order, or ',
        'values to rank them by.', arg = 'order_by' )
    return (order_by)
  }

  if (is.character(order_by) || is.factor(order_by)) {
    order_by <- as.character(order_by)
    if (anyNA(order_by) || anyDuplicated(order_by))
      stop_input('`order_by` must name each group at most once.', arg = 'order_by')
    bad <- setdiff(order_by, all_groups)
    if (length(bad))
      stop_input('`order_by` names groups that `x` doesn\'t compare: ', cld_list(bad), '.', arg = 'order_by')
    return (list(names = order_by))
  }

  if (is.numeric(order_by) && !is.null(names(order_by))) {
    bad <- setdiff(names(order_by), all_groups)
    if (length(bad))
      stop_input('`order_by` names groups that `x` doesn\'t compare: ', cld_list(bad), '.', arg = 'order_by')
    return (list(values = order_by))
  }

  stop_input(
    '`order_by` must be NULL, "mean", "median", group names, or a named ',
    'numeric vector.', arg = 'order_by' )
}


# The positions of a test's groups in the order that names the letters.
cld_group_order <- function (t, rank_by, decreasing) {

  k <- length(t$groups)
  if (is.null(rank_by)) return (seq_len(k))

  if (is.list(rank_by) && !is.null(rank_by$names)) {
    first <- match(rank_by$names, t$groups)
    first <- first[!is.na(first)]
    return (c(first, setdiff(seq_len(k), first)))
  }

  v <- if (is.list(rank_by)) {
         unname(rank_by$values[t$groups])
       } else {
         f <- if (rank_by == 'mean') core_mean else core_median
         y <- t$values$y
         g <- t$values$g
         vapply(t$groups, function (grp) {
           yy <- y[!is.na(g) & g == grp & !is.na(y)]
           if (length(yy)) f(yy) else NA_real_
         }, 0)
       }
  key <- if (decreasing) -v else v
  order(is.na(key), key, seq_len(k))
}



#------------------------------------------------------------------------------
# The letters of groups whose pairwise differences are `D` (a k x k logical
# matrix, TRUE where a pair differs), in the order that names the letters.
# Returns a character vector, one string per row of D. `cache` (an
# environment) keeps the letters of patterns already seen.
#------------------------------------------------------------------------------
cld_letters <- function (D, sweep = TRUE, cache = NULL) {

  k   <- nrow(D)
  key <- if (!is.null(cache)) paste(k, sweep, paste(as.integer(D[upper.tri(D)]), collapse = ''))
  if (!is.null(cache) && !is.null(cache[[key]])) return (cache[[key]])

  M   <- cld_matrix(D, sweep)
  sym <- cld_symbols(ncol(M))
  out <- vapply(seq_len(k), function (i) paste(sym[M[i, ]], collapse = ''), '')

  if (!is.null(cache)) assign(key, out, envir = cache)
  out
}


# The letter matrix (groups x letters, TRUE where a group has the letter),
# its columns sorted (see cld_sort()).
cld_matrix <- function (D, sweep = TRUE) {

  k <- nrow(D)
  M <- matrix(TRUE, k, 1L)

  # Insert and absorb, pair by pair.
  for (j in seq_len(k)[-1L]) for (i in seq_len(j - 1L)) {
    if (!D[i, j]) next
    hit <- M[i, ] & M[j, ]   # at least one: only this step parts i and j
    a <- M[, hit, drop = FALSE]
    b <- a
    a[i, ] <- FALSE
    b[j, ] <- FALSE
    M <- cld_absorb(cbind(M[, !hit, drop = FALSE], a, b))
  }
  M <- cld_sort(M)

  if (sweep) {
    for (L in seq_len(ncol(M))) {
      for (g in which(M[, L])) {
        others <- which(M[, L])
        others <- others[others != g]
        rest   <- M[, -L, drop = FALSE]
        if (!length(others)) {
          if (any(rest[g, ])) M[g, L] <- FALSE
          next
        }
        if (all(rest[others, , drop = FALSE] %*% rest[g, ] > 0)) M[g, L] <- FALSE
      }
    }
    M <- cld_sort(M[, colSums(M) > 0, drop = FALSE])
  }
  M
}


# Drops the columns whose groups are all in another column (of two equal
# columns, the later).
cld_absorb <- function (M) {
  n <- ncol(M)
  if (n < 2L) return (M)
  size  <- colSums(M)
  inter <- crossprod(M)          # inter[a, b]: groups in both a and b
  drop  <- vapply(seq_len(n), function (a) {
    sub <- inter[a, ] == size[[a]]
    sub[[a]] <- FALSE
    any(sub & (size > size[[a]] | seq_len(n) < a))
  }, NA)
  M[, !drop, drop = FALSE]
}


# Columns sorted by their groups in order: the column with the first group
# first, ties broken by the next group, and so on.
cld_sort <- function (M) {
  if (ncol(M) < 2L) return (M)
  M[, do.call(order, lapply(seq_len(nrow(M)), function (i) !M[i, ])), drop = FALSE]
}


# The names of n letters: a-z, A-Z, then .a, .b, ..., ..a (multcompView's
# documented scheme).
cld_symbols <- function (n) {
  base <- c(base::letters, base::LETTERS)
  i    <- seq_len(n) - 1L
  paste0(strrep('.', i %/% length(base)), base[i %% length(base) + 1L])
}



#------------------------------------------------------------------------------
# Letters on a box plot of an alpha test (plot_box(letters = TRUE); see
# alpha_plot_box() in R/plot_alpha.r). `pairs` are its compared pairs
# (group1, group2, p), `lev` its boxes. Returns list(letters (one per box),
# caption, cex, gap, height (inches above the data)), or an error when there
# are no pairs among the boxes.
#------------------------------------------------------------------------------
box_letters <- function (pairs, lev, p_max) {

  if (!is.null(pairs))
    pairs <- pairs[pairs$group1 %in% lev & pairs$group2 %in% lev, , drop = FALSE]
  if (is.null(pairs) || !nrow(pairs))
    stop_input(
      '`letters = TRUE` needs pairwise comparisons of the boxes: run the ',
      'test with `pairwise = TRUE`.', arg = 'letters' )

  t <- suppressWarnings(
    cld_pairs_test(pairs$group1, pairs$group2, pairs$p <= p_max, groups = lev) )
  lt <- cld_letters(t$differs, TRUE)
  cex <- 0.85
  list(
    letters = lt,
    caption = paste0('Groups differ (p <= ', format(p_max), ') when they share no letter'),
    cex = cex, gap = 0.08, height = 0.08 + plot_line_h(cex) * 1.2 )
}


# Draws the letters above the boxes, at the plot's data maximum `top`.
box_letters_draw <- function (lt, top) {
  y0 <- graphics::grconvertY(top, 'user', 'nfc') * graphics::par('fin')[[2]]
  graphics::text(seq_along(lt$letters), plot_fy(y0 + lt$gap), lt$letters,
                 adj = c(0.5, 0), cex = lt$cex, xpd = NA)
}
