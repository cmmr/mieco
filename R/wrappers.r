# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#------------------------------------------------------------------------------
# The wrappers: one function per kind of input and result, which runs any
# of its methods by name. This table is what list_wrappers() returns.
#
#   input     The first argument: 'counts', 'dm' (distances) or 'x' (alpha
#             diversity values).
#   selector  The argument that names the method.
#   design    Whether it takes `groups`, `data` and `given`.
#   result    The kind every method's result has.
#   lister    The function that lists its methods.
#   matcher   The function that finds one by name.
#------------------------------------------------------------------------------
WRAPPERS <- utils::read.csv(
  quote            = "",
  strip.white      = TRUE,
  stringsAsFactors = FALSE,
  text             = "
    wrapper,       input,  selector, design, result,      lister,                 matcher
    alpha_div,     counts, metric,   FALSE,  alpha,        list_metrics,           match_metric
    beta_div,      counts, metric,   FALSE,  dist,        list_metrics,           match_metric
    normalize,     counts, norm,     FALSE,  table,        list_norms,             match_norm
    replace_zeros, counts, method,   FALSE,  table,        list_zero_replacements, match_zero_replacement
    batch_correct, counts, method,   FALSE,  batch,       list_batch_corrections, match_batch_correction
    feature_assoc, counts, method,   FALSE,  dist,        list_feature_assocs,    match_feature_assoc
    dist_ord,      dm,     method,   TRUE,   ord,         list_dist_ords,         match_dist_ord
    count_ord,     counts, method,   TRUE,   ord,         list_count_ords,        match_count_ord
    dist_test,     dm,     test,     TRUE,   test,        list_dist_tests,        match_dist_test
    alpha_test,    x,      test,     TRUE,   alpha_test,  list_alpha_tests,       match_alpha_test
    da_test,       counts, test,     TRUE,   da,          list_da_tests,          match_da_test
  " )


# The version each method was added in, by id, for the ones added after
# the first release: c(new_method = '0.2.0'). The rest are '0.1.0'.
METHOD_ADDED <- character(0)

method_added <- function (ids) {
  v <- unname(METHOD_ADDED[ids])
  v[is.na(v)] <- '0.1.0'
  v
}


# A registry as its lister returns it: the standard columns first and
# last, the registry's own in between.
#
#   id, name  As typed in the registry.
#   design    As typed, or `design` for a registry without the column.
#   seed      Whether the method's function takes `seed`.
#   tree      Whether it takes a phylogenetic `tree`.
#   added     The version of mieco it was added in.
#
# `prefix` is what the function's name has before the id.
registry_table <- function (df, prefix = '', design = 'none', wrapper = NULL) {

  params <- lapply(paste0(prefix, df$id), function (f) names(formals(get(f, ENV))))

  if (is.null(df$design)) df$design <- rep(design, nrow(df))
  df$seed    <- vapply(params, function (p) 'seed' %in% p, logical(1))
  df$tree    <- vapply(params, function (p) 'tree' %in% p, logical(1))
  df$added   <- method_added(df$id)
  df$alt_ids <- NULL
  if (!is.null(wrapper)) df <- method_info_cols(df, wrapper)

  first <- c('id', 'name', 'design')
  last  <- c('seed', 'tree', 'added')
  own   <- setdiff(names(df), c(first, METHOD_INFO_COLS, last))
  df    <- df[, c(first, own, intersect(METHOD_INFO_COLS, names(df)), last), drop = FALSE]
  rownames(df) <- NULL
  df
}


# The same for one method's list (from a matcher), which already has
# `func` and `params`.
registry_info <- function (info, design = 'none') {
  if (is.null(info$design)) info$design <- design
  info$seed  <- 'seed' %in% info$params
  info$tree  <- 'tree' %in% info$params
  info$added <- method_added(info$id)
  first <- c('id', 'name', 'design')
  last  <- c('seed', 'tree', 'added')
  info[c(first, setdiff(names(info), c(first, last)), last)]
}



#------------------------------------------------------------------------------
# The wrappers' `groups` and `given` (column names of `data`, so that no
# caller has to build a formula) as the arguments of a method.
#
#   id, design  The method's, from its registry: 'none' (takes neither),
#               'groups' (one variable, no `given`) or 'model'.
#   formula     A formula given in `...`, or NULL: not with `given` or with
#               several `groups`.
#   style       How `given` enters a model. 'condition': Condition(), its
#               effect removed first (the ordinations, permanova()).
#               'additive': further terms, with the first of `groups` the
#               `term` of interest (the differential abundance and alpha
#               diversity models). 'covariates': a formula of `given`
#               alone, with `groups` the outcome (mirkat()).
#
# Returns the method's arguments, a list with some of `groups`, `data`,
# `formula` and `term`. NULLs are left out, so that a method's own check
# for a missing argument still applies.
#------------------------------------------------------------------------------
wrapper_design <- function (id, design, groups, given, data, formula = NULL, style = 'condition') {

  if (inherits(given, 'formula') || is_formula_string(given))
    stop_input(
      '`given` names columns of `data`, such as `given = c("age", "sex")`. ',
      'Give a formula by name: `formula = ~ ...`.', arg = 'given' )

  compact <- function (x) x[!vapply(x, is.null, logical(1))]

  if (design == 'none') {
    if (!is.null(groups) || !is.null(given) || !is.null(formula))
      stop_input(
        '`', id, '` takes no `groups`, `given` or `formula`: it has no model of the ',
        'samples. See the `design` column of the methods\' list.', arg = id )
    return (list())
  }

  if (design == 'groups') {
    if (!is.null(given))
      stop_input(
        '`', id, '` takes one variable, `groups`, and no `given`. The ',
        'methods whose `design` is "model" take both.', arg = id )
    if (!is.null(formula))
      stop_input(
        '`', id, '` takes one variable, as `groups`, not a `formula`.', arg = id )
    return (compact(list(groups = groups, data = data)))
  }

  cn    <- colnames(data)
  multi <- is.character(groups) && length(groups) > 1L && !is.null(cn) && all(groups %in% cn)

  if (is.null(given) && !multi)
    return (compact(list(groups = groups, data = data, formula = formula)))

  if (!is.null(formula))
    stop_input(
      'Give `formula`, or column names as `groups` and `given`, not both.' )

  columns <- function (x, arg) {
    if (!is.character(x) || anyNA(x) || is.null(cn) || !all(x %in% cn))
      stop_input(
        if (arg == 'given') '`given`' else 'With `given` or several `groups`, `groups`',
        ' must name columns of `data`.',
        if (is.character(x) && !is.null(cn) && !anyNA(x))
          paste0(' Not found: ', paste(setdiff(x, cn), collapse = ', '), '.') )
    if (any(grepl('`', x, fixed = TRUE)))
      stop_input('Column names with a backtick can\'t be used in `', arg, '`.')
    unique(x)
  }

  given <- if (is.null(given)) character(0) else columns(given, 'given')

  # mirkat(): `groups` stays the outcome, in any form it takes.
  if (style == 'covariates') {
    rhs <- paste(paste0('`', given, '`'), collapse = ' + ')
    return (compact(list(
      groups = groups, data = data,
      formula = stats::as.formula(paste('~', rhs), env = globalenv()) )))
  }

  groups <- if (is.null(groups)) character(0) else columns(groups, 'groups')

  if (length(both <- intersect(groups, given)))
    stop_input(
      'In both `groups` and `given`: ', paste(both, collapse = ', '), '.' )

  bt <- function (x) paste0('`', x, '`')

  if (style == 'additive') {
    if (length(groups) == 0L)
      stop_input('`', id, '` needs `groups`: `given` alone leaves nothing to test.', arg = id)
    rhs  <- c(bt(groups), if (length(given)) bt(given))
    term <- groups[[1L]]
  }
  else {
    rhs  <- c(if (length(groups)) bt(groups), if (length(given)) paste0('Condition(', paste(bt(given), collapse = ' + '), ')'))
    term <- NULL
  }

  compact(list(
    formula = stats::as.formula(paste('~', paste(rhs, collapse = ' + ')), env = globalenv()),
    data    = data,
    term    = term ))
}



#' Find and Browse the Wrappers and Their Methods
#'
#' Programmatic access to mieco's wrapper functions, each of which runs any
#' of a family of methods by name, and to the methods of each. A package that
#' builds on mieco can ask the installed version what it offers rather than
#' keep its own list, so that a method added to mieco is available to it
#' without a change to its code.
#'
#' @param wrapper  The name of a wrapper function, such as `"dist_ord"`: one
#'        of `list_wrappers()$wrapper`.
#'
#' @return
#'
#' **`list_wrappers()`**
#'
#' A data.frame with a row per wrapper.
#'
#' * `wrapper` : The wrapper function's name, e.g. `"da_test"`
#' * `input` : Its first argument: `"counts"` (a count table), `"dm"`
#'   (distances), or `"x"` (alpha diversity values)
#' * `selector` : The argument that names the method: `"method"`, `"test"`,
#'   `"metric"`, or `"norm"`
#' * `design` : Whether it takes `groups`, `data` and `given`, as described
#'   below
#' * `result` : The kind every method's result has (see [mieco_kinds])
#' * `lister`, `matcher` : The functions that list its methods and find one
#'   by name
#'
#' **`list_methods()`**
#'
#' A data.frame with a row per method of `wrapper`: what its `lister`
#' returns (with the columns below added, for `alpha_div`, `beta_div` and
#' `normalize`). For every wrapper it has these columns, with the
#' wrapper's own columns between `design` and `seed`.
#'
#' * `id` : The value to give the wrapper, e.g. `"pcoa"`
#' * `name` : The method's name, for display
#' * `design` : What the method needs to know about the samples (below)
#' * `seed` : Whether its result depends on `seed`
#' * `tree` : Whether it takes a phylogenetic `tree`
#' * `added` : The version of mieco that added it
#'
#' Before `seed`, every lister (and [list_metrics()] and [list_norms()])
#' also has these columns, for a program that offers the methods:
#'
#' * `input` : What values the method takes: `"counts"` (whole-number
#'   counts only), `"abundances"` (any non-negative values, read as they
#'   are), `"proportions"` (any non-negative values, of which only each
#'   sample's relative abundances matter), `"absolute"` (absolute
#'   abundances, whose totals matter), `"distances"` or `"values"` (alpha
#'   diversity values). It generalises [list_metrics()]'s `int_only` and
#'   [list_da_tests()]'s `zero_free_ok`.
#' * `continuous` : Whether it takes a numeric variable to test or
#'   constrain by, as well as groups
#' * `covariates` : Whether it adjusts for covariates (`given`)
#' * `blocked` : Whether it takes blocks of samples (`strata`, or
#'   `subjects`)
#' * `random` : The random effects its `formula` may have: `"none"`,
#'   `"intercept"` or `"slopes"`
#' * `cost` : How its run time grows with the samples (n) and the
#'   features (p), such as `"n^2 p"`, measured at sizes up to a few
#'   thousand
#' * `draws` : Whether its run time also grows with permutations, draws
#'   or bootstraps
#' * `cpus` : Whether it takes `cpus`
#' * `citation` : Keys of its references in [list_references()], space
#'   separated (empty for textbook statistics)
#' * `tier` : Where to start, for a newcomer: `"recommended"` (a good
#'   first choice, widely used and well understood), `"standard"`
#'   (established, for when its particular property is wanted) or
#'   `"specialist"` (for a particular question, or for comparison with
#'   other software and older studies)
#' * `use_when` : One plain sentence on what the method is for
#'
#' @details
#'
#' **The design: `groups`, `data` and `given`**
#'
#' [dist_ord()], [count_ord()], [dist_test()], [alpha_test()] and
#' [da_test()] share one way to describe the samples, with column names of
#' `data` and no formula:
#'
#' `wrapper(input, method, groups = NULL, data = NULL, given = NULL, ..., formula = NULL)`
#'
#' A method's `design` says which of them it takes.
#'
#' * `"none"` : Neither `groups` nor `given`; e.g. `pcoa`.
#' * `"groups"` : One variable, as `groups`: the name of a column of
#'   `data`, or a vector with one value per sample. No `given`; e.g.
#'   `plsda`, `anosim`, `da_wilcoxon`.
#' * `"model"` : One or more columns as `groups`, and columns to adjust
#'   for as `given`; e.g. `dbrda`, `permanova`, `linda`.
#'   `groups = c('ph', 'site'), given = 'batch'` is the formula
#'   `~ ph + site + Condition(batch)` for an ordination or [permanova()],
#'   and `~ ph + site + batch` with `term = 'ph'` for a model of
#'   differential abundance or alpha diversity. For [mirkat()], `given`
#'   are its covariates, and for [mantel_partial()] the distances (or the
#'   column) to control for, which it requires. Interactions and
#'   transformations need a formula, which the wrappers take by name, as
#'   `formula = ~ ph * site`, instead of `given`.
#' * `"batch"` : [batch_correct()]'s methods: `batch`, and a `formula` of
#'   the covariates to keep.
#'
#' **What stays the same between versions**
#'
#' A method's `id` is not renamed or removed without a deprecation cycle,
#' and neither are the columns above or the wrappers' arguments. Methods
#' and columns may be added, and `name` may change: use `id` in code and
#' `name` for display. Every result of a wrapper is of the kind in
#' `list_wrappers()$result`: `is_mieco(x, "test")`.
#'
#' @seealso [list_dist_ords()], [list_count_ords()], [list_dist_tests()],
#'   [list_alpha_tests()], [list_da_tests()], [list_feature_assocs()],
#'   [list_zero_replacements()], [list_batch_corrections()],
#'   [list_metrics()], [list_norms()]
#'
#' @rdname wrappers
#' @export
#'
#' @examples
#'
#'     list_wrappers()
#'
#'     # The ordinations of a count table, and what each needs.
#'     list_methods('count_ord')[, c('id', 'design', 'tree')]
#'
#'     # Run every distance test that takes a model, the same way.
#'     dm   <- bray(ex_counts)
#'     meta <- data.frame(
#'       row.names = rownames(ex_counts),
#'       depth     = rowSums(ex_counts),
#'       evenness  = simpson(ex_counts) )
#'     tests <- list_methods('dist_test')
#'     ids   <- setdiff(tests$id[tests$design == 'model'], 'mantel_partial')
#'     lapply(ids, function (id) {
#'       dist_test(dm, id, 'depth', meta, given = 'evenness', seed = 1)$p_value })
#'
list_wrappers <- function () {
  WRAPPERS
}


#' @rdname wrappers
#' @export
list_methods <- function (wrapper) {

  if (!is.character(wrapper) || length(wrapper) != 1L || is.na(wrapper) ||
      !wrapper %in% WRAPPERS$wrapper)
    stop_input(
      '`wrapper` must be one of ', paste0('"', WRAPPERS$wrapper, '"', collapse = ', '),
      '.', arg = 'wrapper' )

  if (wrapper %in% c('alpha_div', 'beta_div')) {
    df         <- list_metrics(sub('_div', '', wrapper, fixed = TRUE))
    df$design  <- 'none'
    df$seed    <- FALSE
    df$tree    <- df$phylo
    df$added   <- method_added(df$id)
  }
  else if (wrapper == 'normalize') {
    df         <- list_norms()
    df         <- df[df$id != 'none', , drop = FALSE]
    df$design  <- 'none'
    df$seed    <- FALSE
    df$tree    <- FALSE
    df$added   <- method_added(df$id)
  }
  else {
    return (get(WRAPPERS$lister[WRAPPERS$wrapper == wrapper], ENV)())
  }

  first <- c('id', 'name', 'design')
  last  <- c('seed', 'tree', 'added')
  own   <- setdiff(names(df), c(first, METHOD_INFO_COLS, last))
  df    <- df[, c(first, own, intersect(METHOD_INFO_COLS, names(df)), last), drop = FALSE]
  rownames(df) <- NULL
  df
}
