# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



# Statistical tests of a distance matrix against one variable. `groups` is
# the kinds of variable each method's `groups` takes: "categorical" (factor,
# character, or logical) and/or "numeric".
DIST_TESTS <- local({

  df <- read.table(
    header           = TRUE,
    sep              = ",",
    quote            = "",
    strip.white      = TRUE,
    stringsAsFactors = FALSE,
    na.strings       = "",
    text             = "
      name,                                            id, design,             groups,              alt_ids
      Analysis of Similarities,                        anosim, groups,         categorical,         analysisofsimilarity
      Mantel Test,                                     mantel, groups,         numeric,             manteltest
      Partial Mantel Test,                             mantel_partial, model, numeric,             partialmantel mantelpartial
      Microbiome Regression-based Kernel Association Test, mirkat, model,   categorical numeric, kernelassociation
      Multi-Response Permutation Procedure,            mrpp, groups,           categorical,         multiresponsepermutation
      Permutational Multivariate Analysis of Variance, permanova, model,      categorical numeric, adonis adonis2 npmanova permutationalmanova
      Homogeneity of Multivariate Dispersions,         permdisp, groups,       categorical,         betadisper permdisp2 dispersion multivariatedispersion
  " )

  return (df)
})



#' Distance Test Wrapper Function
#'
#' Runs any of mieco's statistical tests of a distance matrix by name, as
#' [dist_ord()] does for ordination methods: does one variable, such as
#' treatment groups, explain the differences between samples?
#'
#' @param dm  The distances to test: a `dist` object such as from
#'        [beta_div()], or a symmetric matrix of distances.
#'
#' @param test  The name of a test: `"anosim"`, `"mantel"`,
#'        `"mantel_partial"`, `"mirkat"`, `"mrpp"`, `"permanova"`, or
#'        `"permdisp"`.
#'        Flexible matching is supported (see below). Programmatic access via
#'        `list_dist_tests()`.
#'
#' @param groups  The variable to test: a vector with one value per sample,
#'        matched to the samples in `dm` by name when both are named, else in
#'        the same order as `dm`. Or, when `data` is given, the name of one of
#'        its columns (or a vector with one value per row of `data`). Each
#'        method takes categorical groups, numeric values, or both: see
#'        `list_dist_tests()`. For `permanova`, also several column names,
#'        tested together as an additive model.
#'
#' @param data  Optional sample metadata: a data frame with one row per
#'        sample, holding `groups`, `given` (and `strata`) as columns. Rows
#'        are matched to the samples in `dm` by row name. Default: `NULL`.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param given  What to adjust for, for the methods whose design is
#'        `"model"`: column names of `data`. For `permanova`, their effect
#'        is removed before `groups` is tested (in a formula,
#'        `Condition()`); for `mirkat`, they are its covariates; for
#'        `mantel_partial`, which requires it, one column, or the distances
#'        to control for (see [mantel_partial()]). Default: `NULL`.
#'
#' @param formula  Instead of `groups` and `given`, a model for [permanova()] with
#'        interactions or transformed variables, such as `~ treatment * site`;
#'        or instead of `given`, [mirkat()]'s covariates. See [mieco_formula]
#'        for what a formula may hold. Give it by name. Default: `NULL`.
#'
#' @param ...  Further arguments for the method's function, such as
#'        `permutations`, `strata`, `seed`, or `cpus`, which every method
#'        takes, or a method's own, such as `weights` for [mrpp()] or
#'        `method` (the correlation) for [mantel()]. Each method keeps its
#'        own defaults. For `mantel` and `mantel_partial`, `groups` is
#'        passed as the function's `y`.
#'
#' @param split  To run the test separately within each level of a column of
#'        `data` (each body site, say): its name, or one value per sample, as
#'        `groups`; `split_adjust`, in `...`, says how the p-values are
#'        adjusted. See [mieco_split]. Give it by name. `NULL` (the default)
#'        for one analysis of all the samples.
#'
#' @return The method's result: a mieco result (see [mieco]) of kind `test`
#'   after its own kind (such as `c("mrpp", "test")`; see [mieco_kinds]), a
#'   list whose first fields are `statistic`, `p_value`, `z`, and `n_perm`.
#'   `as.data.frame()` turns it into one row with the same columns for every
#'   method, so results can be `rbind()`-ed. `dist_test(dm, 'mrpp',
#'   groups, data, ...)` is the same as `mrpp(dm, groups, data, ...)`: its
#'   history (`attr(x, ".mieco")$history`) records the method's call, not
#'   `dist_test()`'s. Its plots are described on [test_plots].
#'
#' @details
#'
#' **List of Tests**
#'
#' | Option / Function Name | Test Name                                         | Groups                 |
#' | :--------------------- | :------------------------------------------------ | :--------------------- |
#' | `anosim`               | Analysis of Similarities (ANOSIM)                 | categorical            |
#' | `mantel`               | Mantel Test                                       | numeric                |
#' | `mantel_partial`       | Partial Mantel Test                               | numeric                |
#' | `mirkat`               | Microbiome Regression-based Kernel Association Test (MiRKAT) | binary (two categories) or numeric |
#' | `mrpp`                 | Multi-Response Permutation Procedure (MRPP)       | categorical            |
#' | `permanova`            | Permutational Multivariate Analysis of Variance   | categorical or numeric |
#' | `permdisp`             | Homogeneity of Multivariate Dispersions (PERMDISP) | categorical            |
#'
#' Categorical groups are factors, character, or logical vectors; a method
#' that takes only categorical groups gives an error for numbers, and the
#' reverse. `mirkat` takes a continuous outcome (numbers) or a binary one
#' (two categories), and [mirkat()] can also adjust for covariates
#' (`given`) and test several distance matrices at once. `mantel` correlates
#' `dm` with the differences between samples' values, and `mantel_partial`
#' does so after removing the effect of `given` (such as geographic
#' distances); to compare two distance matrices, call [mantel()] or
#' [mantel_partial()] directly.
#'
#'
#' **The design**
#'
#' Each test's `design`, in `list_dist_tests()`, says what it takes, so that
#' code can run any test without knowing it.
#'
#' * `"groups"` : One variable, as `groups` (`anosim`, `mantel`, `mrpp`,
#'   `permdisp`). `given` is an error.
#' * `"model"` : `groups`, and what to adjust for as `given`
#'   (`permanova`, `mirkat`, `mantel_partial`).
#'   `dist_test(dm, 'permanova', c('treatment', 'ph'), meta, given = 'site')`
#'   is the model `~ treatment + ph + Condition(site)`.
#'
#'
#' **Flexible name matching**
#'
#' Case insensitive and partial matching, ignoring anything but letters. E.g.
#' `test = 'PERMANOVA'` or `'perma'` selects `permanova`. Common other names
#' also work: `'adonis'` or `'adonis2'` for `permanova`; `'betadisper'` or
#' `'PERMDISP2'` for `permdisp`; `'Analysis of Similarities'` for
#' `anosim`; and `'mantel.partial'` or `'partial Mantel'` for
#' `mantel_partial`.
#'
#' Finished code should always use the full primary option name to avoid
#' ambiguity with future additions to the list of methods.
#'
#'
#' **Same names in other packages**
#'
#' `vegan::anosim()`, `vegan::mantel()`, and `vegan::mrpp()` share names
#' with mieco's functions, and whichever package was attached last masks
#' the other's.
#' Write `mieco::anosim()` and so on, or use `dist_test()`, which always
#' runs mieco's, to be sure.
#'
#' @seealso [anosim()], [mantel()], [mantel_partial()], [mirkat()],
#'   [mrpp()], [permanova()], [permdisp()], [list_dist_tests()]
#'
#' @export
#' @examples
#'     # 30 samples in three treatment groups. The 'high' group has more
#'     # of the first five genera.
#'     set.seed(1)
#'     counts <- matrix(rpois(30 * 20, 5), 30, 20)
#'     rownames(counts) <- paste0('S', 1:30)
#'     meta <- data.frame(
#'       row.names = rownames(counts),
#'       treatment = rep(c('ctrl', 'low', 'high'), each = 10),
#'       ph        = round(rnorm(30, 7, 0.3), 1) )
#'     high <- meta$treatment == 'high'
#'     counts[high, 1:5] <- counts[high, 1:5] + 5
#'
#'     dm <- bray(counts)
#'
#'     dist_test(dm, 'permanova', 'treatment', meta)
#'
#'     # Every test of treatment, as one table (mirkat tests two groups,
#'     # not three).
#'     tests <- setdiff(list_dist_tests(val = 'id', groups = 'categorical'), 'mirkat')
#'     do.call(rbind, lapply(tests, function (m)
#'       as.data.frame(dist_test(dm, m, 'treatment', meta, cpus = 1)) ))
#'
#'     # A numeric variable.
#'     dist_test(dm, 'adonis2', 'ph', meta)
#'     dist_test(dm, 'mantel', 'ph', meta, method = 'spearman')
#'
#'     # Treatment, after removing the effect of pH.
#'     dist_test(dm, 'permanova', 'treatment', meta, given = 'ph')
#'
dist_test <- function (dm, test, groups = NULL, data = NULL, given = NULL, ..., formula = NULL, split = NULL) {
  mieco_begin('dist_test')

  test <- match_dist_test(test)
  test$split <- !is.null(split)
  args <- list(...)

  # mantel() and mantel_partial() call the variable `y`; the latter's
  # `given` is distances, or a column, in any form it takes.
  if (test$id %in% c('mantel', 'mantel_partial')) {
    if (!is.null(formula))
      stop_input('`', test$id, '` takes one variable, as `groups`, not a `formula`.')
    if (test$id == 'mantel' && !is.null(given))
      stop_input('`mantel` takes no `given`: `mantel_partial` does.', arg = 'mantel')
    if (!is.null(groups)) test_group_type(groups, data, test)
    model <- list(y = groups, given = given, data = data)
    model <- model[!vapply(model, is.null, logical(1))]
  }
  else {
    model <- wrapper_design(
      test$id, test$design, groups, given, data, formula,
      style = if (test$id == 'mirkat') 'covariates' else 'condition' )
    if (!is.null(model$groups)) test_group_type(model$groups, data, test)
  }
  if (!is.null(split)) args <- c(args, list(split = split))

  # quote(dm), so that a large `dm` isn't copied into the call.
  do.call(test$func, c(list(quote(dm)), model, args))
}


# Checks that `groups` (a vector, or a column of `data`) is a kind of
# variable that `test` (from match_dist_test(), or match_alpha_test() with
# `lister = list_alpha_tests`) tests. Anything else is left to the test's
# function to check.
test_group_type <- function (groups, data, test, lister = list_dist_tests) {

  vals <- NULL
  what <- '`groups`'

  if (is.null(data)) {
    if (is.atomic(groups) && !(is.character(groups) && length(groups) == 1))
      vals <- groups
  }
  else if (is.character(groups) && length(groups) == 1 && !is.na(groups) &&
           groups %in% colnames(data)) {
    vals <- if (is.data.frame(data)) data[[groups]] else data[, groups]
    what <- paste0('`data` column ', name_list(groups))
  }
  else if (is.atomic(groups) && length(groups) == NROW(data)) {
    vals <- groups
  }

  if (is.null(vals)) return (invisible())

  type <- if (is.factor(vals) || is.character(vals) || is.logical(vals)) 'categorical'
          else if (is.numeric(vals)) 'numeric'
          else class(vals)[[1]]

  ok <- strsplit(test$groups, ' ', fixed = TRUE)[[1]]

  # mirkat() tests a binary outcome, not more categories (with `split`, of
  # each level).
  if (identical(test$id, 'mirkat') && type == 'categorical' && !isTRUE(test$split)) {
    k <- length(unique(stats::na.omit(if (is.factor(vals)) as.character(droplevels(vals)) else vals)))
    if (k != 2)
      stop_input(
        '`test = "mirkat"` tests numeric values or a binary outcome (two ',
        'categories), but ', what, ' has ', k, ' categories.', arg = 'test' )
  }

  if (type %in% ok) return (invisible())

  kinds <- c(
    categorical = 'categorical groups (a factor, character, or logical vector)',
    numeric     = 'numeric values' )

  others <- lister(val = 'id', groups = intersect(type, names(kinds)))

  # mirkat tests two categories only.
  if (type == 'categorical' && length(unique(stats::na.omit(if (is.factor(vals)) as.character(droplevels(vals)) else vals))) != 2)
    others <- setdiff(others, 'mirkat')

  stop_input(
    '`test = "', test$id, '"` tests ', paste(kinds[ok], collapse = ' or '),
    ', but ', what, ' is ', if (type %in% names(kinds)) type else paste0('of class ', type), '.',
    if (length(others)) paste0(' For ', type, ' values, use: ', paste(others, collapse = ', '), '.'), arg = 'test' )
}



#' Find and Browse Distance Tests
#'
#' Programmatic access to the list of available statistical tests of a
#' distance matrix, and their associated functions.
#'
#' @param test   The name of a test to search for. Supports partial
#'        matching. All non-alpha characters are ignored.
#'
#' @param val   Sets the return value for this function call. See "Value"
#'        section below. Default: `"data.frame"`
#'
#' @param nm   What value to use for the names of the returned object.
#'        Default is `"id"` when `val` is `"list"` or `"func"`, otherwise the
#'        default is `NA` (no name).
#'
#' @param groups   Filter by the kind of variable the test takes:
#'        `"categorical"` or `"numeric"`. Default: `NULL` (no filtering).
#'
#' @return
#'
#' **`match_dist_test()`**
#'
#' A `list` with the following elements.
#'
#' * `name` : Test name, e.g. `"Multi-Response Permutation Procedure"`
#' * `id` : Test ID - also the name of the function, e.g. `"mrpp"`
#' * `design` : `"groups"` (one variable, as `groups`) or `"model"` (also
#'   takes `given`); see [dist_test()]
#' * `groups` : The kinds of variable the test takes, e.g.
#'   `"categorical"`, or `"categorical numeric"`.
#' * `func` : The function for this test, e.g. `mieco::mrpp`
#' * `params` : Formal args for `func`, e.g. `c("dm", "groups", "data", ...)`
#' * `seed`, `tree` : Whether it takes `seed`, and a phylogenetic `tree`
#' * `added` : The version of mieco that added it
#'
#'
#' **`list_dist_tests()`**
#'
#' The returned object's type and values are controlled with the `val` and
#' `nm` arguments.
#'
#' * `val = "data.frame"` : The data.frame from which the below options are sourced.
#' * `val = "list"` : A list of objects as returned by `match_dist_test()` (above).
#' * `val = "func"` : A list of functions.
#' * `val = "id"` : A character vector of test IDs.
#' * `val = "name"` : A character vector of test names.
#' * `val = "groups"` : A character vector of the kinds of variable each test takes.
#'
#' If `nm` is set, then the names of the vector or list will be the test ID
#' (`nm="id"`) or name (`nm="name"`). When `val="data.frame"`, the names will
#' be applied to the `rownames()` property of the `data.frame`.
#'
#'
#' @rdname dist_tests
#' @export
#'
#' @examples
#'
#'     # A data.frame of all available tests.
#'     list_dist_tests()
#'
#'     # The tests of a numeric variable.
#'     list_dist_tests(val = 'id', groups = 'numeric')
#'
#'     # Find the test for 'adonis2'.
#'     m <- match_dist_test('adonis2')
#'     m$id
#'
list_dist_tests <- function (
    val    = c('data.frame', 'list', 'func', 'id', 'name', 'design', 'groups'),
    nm     = c(NA, 'id', 'name'),
    groups = NULL ) {

  val <- match.arg(val)

  if (missing(nm)) { nm <- ifelse(val %in% c('list', 'func'), 'id', NA) }
  else             { nm <- match.arg(nm)                                }


  df <- DIST_TESTS

  if (!is.null(groups)) {

    kinds <- c('categorical', 'numeric')
    if (length(bad <- setdiff(groups, kinds)) > 0)
      stop_input(
        "Invalid value for `groups`: ", paste(collapse = ", ", bad), "\n",
        "Options are: NULL, ", paste(collapse = ", ", kinds), "." )

    has <- vapply(strsplit(df$groups, ' ', fixed = TRUE), function (g) any(groups %in% g), logical(1))
    df  <- df[has,, drop = FALSE]
  }


  if (val == 'data.frame') {
    df <- registry_table(df, wrapper = 'dist_test')
    if (!is.na(nm)) rownames(df) <- df[[nm]]
    return (df)
  }

  if (val == 'list') {
    result <- lapply(df$id, function (id) dist_test_info(df[df$id == id,]))
    if (!is.na(nm)) names(result) <- df[[nm]]
    return (result)
  }

  if (val == 'func') {
    result <- mget(df$id, ENV)
    if (!is.na(nm)) names(result) <- df[[nm]]
    return (result)
  }

  result <- df[[val]]
  if (!is.na(nm)) names(result) <- df[[nm]]
  return (result)
}


#' @rdname dist_tests
#' @export
#'
match_dist_test <- function (test, groups = NULL) {

  if (!is.character(test)) stop_input('`test` must be a character vector', arg = 'test')
  if (length(test) != 1)   stop_input('`test` must be length 1', arg = 'test')
  if (is.na(test))         stop_input('`test` must not be NA', arg = 'test')

  df <- list_dist_tests(groups = groups)
  df <- df[, setdiff(names(df), METHOD_INFO_COLS), drop = FALSE]

  # Exact match
  if (test %in% df$id)
    return (dist_test_info(df[df$id == test,]))

  # Use partial matching
  needle <- gsub('[^a-z]', '', tolower(test))
  if (nchar(needle) == 0) stop_input('`test` must contain alphabetic characters', arg = 'test')

  # Methods of the other wrappers.
  if (!needle %in% names(exact_names('DIST_TESTS'))) {
    da    <- needle %in% names(exact_names('DA_TESTS'))
    alpha <- needle %in% names(exact_names('ALPHA_TESTS'))
    if (da && alpha)
      stop_input(
        '`test = "', test, '"` is a test of a count table (use da_test()) ',
        'or of alpha diversity values (use alpha_test()).', arg = 'test' )
    if (da)
      stop_input(
        '`test = "', test, '"` is a differential abundance test of a count ',
        'table: use da_test().', arg = 'test' )
    if (alpha)
      stop_input(
        '`test = "', test, '"` is a test of alpha diversity values: use ',
        'alpha_test().', arg = 'test' )
  }

  match <- match_name(needle, 'DIST_TESTS', df$id)

  if (length(match) > 1) stop_input(
    '`test = "', test, '"` matches multiple options: ',
    paste(collapse = ', ', sort(match)), arg = 'test' )

  if (length(match) == 0) stop_input(
    '`test = "', test, '"` does not match any option: ',
    paste(collapse = ', ', sort(df$id)), arg = 'test' )

  dist_test_info(df[df$id == match,])
}


# One row of DIST_TESTS as a list, with the method's function and its args.
dist_test_info <- function (row) {
  info         <- as.list(row)
  info$alt_ids <- NULL
  info$func    <- get(info$id, ENV)
  info$params  <- names(formals(info$func))
  registry_info(info)
}
