# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



# Tests of alpha diversity values. Each is a function of `x` (a vector of
# values, or a matrix or data frame with a column per metric) that returns
# a data frame with a row per metric (and pair, term or coefficient) and a
# `method` attribute, its id.
#
#   design   'groups': f(x, groups, data = NULL, ...), one variable;
#            'formula': f(x, formula = NULL, data = NULL, groups = NULL,
#            term = NULL, ...), a model, with `term` its term of interest.
#   groups   The kinds of variable `groups` may be: "categorical" (factor,
#            character, or logical) and/or "numeric".
#
# Names and aliases may also be those of DA_TESTS (the same test, of a
# count table, behind da_test()): each matcher looks in its own registry
# first (the user's decision, 2026-11-28).
ALPHA_TESTS <- local({

  df <- read.table(
    header           = TRUE,
    sep              = ",",
    quote            = "",
    strip.white      = TRUE,
    stringsAsFactors = FALSE,
    na.strings       = "",
    text             = "
      name,                    id,             design,  groups,              alt_ids
      Wilcoxon Rank-Sum Test,  alpha_wilcoxon, groups,  categorical,         wilcoxon wilcox wilcoxontest mannwhitney mannwhitneyu ranksum
      Kruskal-Wallis Test,     alpha_kruskal,  groups,  categorical,         kruskal kruskalwallis kw dunn dunntest
      Welch t-test,            alpha_ttest,    groups,  categorical,         ttest welch studentttest
      Linear Model,            alpha_lm,       model,   categorical numeric, lm anova linearregression ols lmm lmer mixedmodel linearmixedmodel emmeans
      Correlation Test,        alpha_cor,      groups,  numeric,             cor correlation spearman pearson
      Generalized Additive Model, alpha_gam,   model,   categorical numeric, gam mgcv generalizedadditivemodel additivemodel
      Order-Restricted Trend Test (CLME), alpha_clme, model, categorical numeric, clme orderrestricted constrainedlme ordertrend
  " )

  return (df)
})



#' Alpha Diversity Testing
#'
#' Runs any of mieco's tests of alpha diversity values by name, as
#' [dist_test()] does for distance matrices: does a grouping, or a
#' numeric variable, explain differences in alpha diversity?
#'
#' @param x  The alpha diversity values: a numeric vector with one value
#'        per sample, such as from [alpha_div()], or a matrix or data frame
#'        with a row per sample and a column per metric, such as
#'        `sapply(c('shannon', 'observed'), alpha_div, counts = counts)`,
#'        [alpha_div_rarefied()] or [hill_standardize()] build. Each metric
#'        is tested separately. Values that are not finite (`NA`, `NaN`,
#'        `Inf`) are missing, and left out of their metric's test.
#'
#' @param test  The name of a test: `"alpha_clme"`, `"alpha_cor"`, `"alpha_gam"`,
#'        `"alpha_kruskal"`, `"alpha_lm"`, `"alpha_ttest"`, or
#'        `"alpha_wilcoxon"`. Flexible
#'        matching is supported (see below). Programmatic access via
#'        `list_alpha_tests()`.
#'
#' @param groups  The variable to test: the name of a column of `data`, or
#'        a vector with one value per sample, matched to the samples of `x`
#'        by name when both are named, else in the same order. For
#'        [alpha_lm()], with `given` it may name several columns, the first
#'        of them the term of interest; with `formula`, it names the term of
#'        interest; see below. Each test takes categorical groups, numeric
#'        values, or both: see `list_alpha_tests()`.
#'
#' @param data  A data frame of sample metadata, with a row per sample,
#'        matched to the samples of `x` by row name when both have names,
#'        else by position. Default: `NULL`.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param given  For [alpha_lm()], [alpha_gam()] and [alpha_clme()] (`design = "model"` in
#'        `list_alpha_tests()`), the covariates to adjust for: column names
#'        of `data`. `alpha_test(x, 'alpha_lm', 'treatment', meta, given =
#'        'age')` is the model `~ treatment + age`, with `treatment` the
#'        term of interest. Default: `NULL`.
#'
#' @param formula  Instead of `given`, for [alpha_lm()], a model with interactions or
#'        repeated measures: a one-sided formula over the columns of `data`,
#'        such as `~ treatment * age`, with at most one random intercept,
#'        `(1 | subject)`; for [alpha_gam()], with mgcv's smooth terms, such
#'        as `~ treatment + s(day, by = treatment)`; for [alpha_clme()],
#'        covariates and at most one random intercept. See [mieco_formula] for
#'        what a formula may hold.
#'        Give it by name. The other tests take a formula of one variable,
#'        `~ treatment`, as `groups = "treatment"`. Default: `NULL`.
#'
#' @param split  To run the test separately within each level of a column of
#'        `data` (each body site, say): its name, or one value per sample.
#'        The result then has the rows of every level, with p-values adjusted
#'        over all of them (`split_adjust = "level"`, in `...`, for each
#'        level alone), and its plots a panel per level: see "Splitting"
#'        below. Give it by name. Not the same as `strata`. `NULL` (the
#'        default) for one analysis of all the samples.
#'
#' @param ...  Further arguments for the test's function, such as
#'        `pairwise`, `p_adjust`, `conf_level`, `cpus`, `contrast` and
#'        `subjects` ([alpha_wilcoxon()], [alpha_ttest()]), `strata`
#'        ([alpha_wilcoxon()]), `posthoc`
#'        ([alpha_kruskal()]), `by`, `at`, `trend`, `mu`,
#'        `alternative` ([alpha_lm()]), `family`, `method`, `select`,
#'        `gamma`, `at` ([alpha_gam()]), `patterns`, `nodes`, `statistic`,
#'        `var_equal`, `n_bootstraps`, `seed` ([alpha_clme()]), or `method`
#'        ([alpha_cor()]). Each test keeps its own defaults.
#'
#' @inheritSection mieco_split Splitting
#'
#' @return The test's result, unchanged: `alpha_test(x, 'alpha_kruskal',
#'   ...)` is identical to `alpha_kruskal(x, ...)`, attributes included. Every
#'   result is a data frame with a row per metric (and pair, term or
#'   coefficient) and a `method` attribute, the test's id. See
#'   [alpha_wilcoxon()].
#'
#' @details
#'
#' **List of Tests**
#'
#' | Option / Function Name | Test Name                                      | Groups                 |
#' | :--------------------- | :--------------------------------------------- | :--------------------- |
#' | `alpha_clme`           | Order-restricted trend test (CLME): are the levels' means ordered (increasing, decreasing, umbrella, tree)? | categorical or numeric (ordered levels) |
#' | `alpha_cor`            | Spearman's or Pearson's correlation test       | numeric                |
#' | `alpha_gam`            | Generalized additive model (mgcv's smooth curves, random effects, non-Gaussian families) | categorical or numeric |
#' | `alpha_kruskal`        | Kruskal-Wallis test, with Dunn's post-hoc tests | categorical            |
#' | `alpha_lm`             | Linear model (ANOVA, regression, or a mixed model with `(1 \| subject)`) | categorical or numeric |
#' | `alpha_ttest`          | Welch's (or Student's) t-test                  | categorical            |
#' | `alpha_wilcoxon`       | Wilcoxon rank-sum (Mann-Whitney) test          | categorical            |
#'
#' **Which test.** For two groups, [alpha_wilcoxon()] (or [alpha_ttest()]);
#' for more, [alpha_kruskal()], with `pairwise = TRUE` for Dunn's tests of
#' each pair; for a numeric variable, [alpha_cor()]. With covariates, or
#' repeated measures of the same subjects, use [alpha_lm()]: `formula = ~
#' treatment + age`, or `~ treatment + (1 | subject)`. Treating repeated
#' samples of a subject as independent is the most common error in tests
#' of alpha diversity: their values are correlated, so p-values come out
#' too small. For curves over time or a gradient whose smoothness the data
#' should choose, [alpha_gam()] (`test = 'gam'`) fits mgcv's GAMs. Whether
#' the means of ordered groups (doses, stages) rise, fall or peak:
#' [alpha_clme()] (`test = 'clme'`), a one-sided test of the order;
#' slopes along a numeric variable: [alpha_lm()] with `trend`.
#'
#' **Sequencing depth.** Alpha diversity depends on how deeply each sample
#' was sequenced. Test values that are comparable: rarefied
#' ([alpha_div_rarefied()]), standardized to the same coverage or depth
#' ([hill_standardize()]), or add log depth to a model (`~ treatment +
#' log(depth)`).
#'
#' **Groups and models.** The group tests compare the samples by one
#' variable, `groups`: a column name of `data`, or one value per sample.
#' [alpha_lm()] fits a model of any number of variables: `groups` alone
#' is the model `~ groups`, and the covariates to adjust for are named in
#' `given`. With `formula`, `groups` is passed on as [alpha_lm()]'s
#' `term`, the term of interest (the one `pairwise = TRUE` compares and
#' plots show). A
#' one-variable `formula` works for the group tests too. Samples with a
#' missing value (`NA`) in `groups` or a variable of `formula` are left
#' out, with a warning.
#'
#' **Several metrics.** A matrix or data frame `x` gets a test per column,
#' and p-values are adjusted (`p_adjust`, with `pairwise = TRUE`) across the
#' pairs of each metric only, never across metrics or covariates. To adjust
#' a whole table, call [stats::p.adjust()] on its `p_value` column.
#'
#'
#' **Flexible name matching**
#'
#' Case insensitive and partial matching, ignoring anything but letters.
#' E.g. `test = 'Wilcoxon'`, `'Mann-Whitney'` or `'rank sum'` selects
#' `alpha_wilcoxon`; `'Kruskal-Wallis'`, `'KW'` or `'Dunn'` selects
#' `alpha_kruskal`; `'t-test'` or `'Welch'` selects `alpha_ttest`; `'lm'`,
#' `'ANOVA'`, `'lmer'`, `'mixed model'` or `'emmeans'` selects `alpha_lm`;
#' `'gam'`, `'mgcv'` or `'additive model'` selects `alpha_gam`;
#' `'clme'` or `'order restricted'` selects `alpha_clme`;
#' and `'Spearman'`, `'Pearson'` or `'correlation'` selects `alpha_cor`
#' (whose `method` is still `'spearman'` unless given). [da_test()]'s
#' per-feature tests share some of these names; each wrapper finds its own.
#'
#' Finished code should always use the full primary option name to avoid
#' ambiguity with future additions to the list of tests.
#'
#'
#' **Same names in other packages**
#'
#' None known.
#'
#' @seealso [alpha_wilcoxon()], [alpha_kruskal()], [alpha_ttest()],
#'   [alpha_lm()], [alpha_gam()], [alpha_clme()], [alpha_cor()], [list_alpha_tests()]; [alpha_div()] for
#'   the values; [dist_test()] and [da_test()] for tests of distances and
#'   of count tables.
#'
#' @export
#' @examples
#'     # Shannon diversity and richness of 30 samples in three groups.
#'     set.seed(1)
#'     counts <- matrix(rpois(30 * 40, 4), 30, 40)
#'     rownames(counts) <- paste0('S', 1:30)
#'     meta <- data.frame(
#'       row.names = rownames(counts),
#'       treatment = rep(c('ctrl', 'low', 'high'), each = 10),
#'       age       = round(runif(30, 20, 60)) )
#'     counts[meta$treatment == 'high', 1:10] <- 0
#'     adiv <- sapply(c('shannon', 'observed'), alpha_div, counts = counts)
#'
#'     alpha_test(adiv, 'kruskal', 'treatment', meta)
#'
#'     # Dunn's tests of each pair of groups.
#'     res <- alpha_test(adiv, 'kruskal', 'treatment', meta, pairwise = TRUE)
#'     attr(res, 'pairwise')
#'
#'     # With a covariate.
#'     alpha_test(adiv, 'lm', 'treatment', meta, given = 'age')
#'
#'     # A numeric variable.
#'     alpha_test(adiv, 'spearman', 'age', meta)
#'
#'     # Separately in each sex, with p-values adjusted over both.
#'     meta$sex <- rep(c('F', 'M'), 15)
#'     res <- alpha_test(adiv, 'kruskal', 'treatment', meta, split = 'sex')
#'     res
#'     plot(res)
#'
alpha_test <- function (x, test, groups = NULL, data = NULL, given = NULL, ..., formula = NULL, split = NULL) {
  mieco_begin('alpha_test')

  test <- match_alpha_test(test)
  args <- list(...)

  if (test$design == 'groups') {
    if (!is.null(formula)) {
      if (!is.null(groups))
        stop_input(
          '`', test$id, '` tests one variable: give `groups` or a formula ',
          'of one variable, not both.' )
      groups <- da_formula_groups(formula, test$id, models = '`alpha_lm`', cols = data_cols(data))
    }
    wrapper_design(test$id, 'groups', groups, given, data)
    if (!is.null(groups)) test_group_type(groups, data, test, list_alpha_tests)
    args <- c(list(groups = groups, data = data), args)
  }
  else {
    model <- wrapper_design(test$id, 'model', groups, given, data, formula, style = 'additive')

    # Column names became a formula and its term of interest. Otherwise,
    # with a formula, the wrapper's `groups` is that term.
    if (is.null(model$term)) {
      model <- if (is.null(formula) || is.null(groups)) list(groups = groups) else list(term = groups)
      model <- c(list(formula = formula, data = data), model)
    }
    args <- c(model, args)
  }
  if (!is.null(split)) args <- c(args, list(split = split))

  # x's own expression, so that the test labels a vector by its name as a
  # direct call does (and a large `x` isn't copied into the call).
  eval(as.call(c(list(test$func, substitute(x)), args)), parent.frame())
}



#' Find and Browse Alpha Diversity Tests
#'
#' Programmatic access to the list of tests of alpha diversity values that
#' [alpha_test()] runs, and their associated functions.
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
#' **`match_alpha_test()`**
#'
#' A `list` with the following elements.
#'
#' * `name` : Test name, e.g. `"Kruskal-Wallis Test"`
#' * `id` : Test ID - also the name of the function, e.g. `"alpha_kruskal"`
#' * `design` : `"groups"` (one variable, given as `groups`) or `"model"`
#'   (a model: `groups` and `given`, or `formula`)
#' * `groups` : The kinds of variable the test takes, e.g.
#'   `"categorical"`, or `"categorical numeric"`.
#' * `func` : The function for this test, e.g. `mieco::alpha_kruskal`
#' * `params` : Formal args for `func`, e.g. `c("x", "groups", "data", ...)`
#' * `seed`, `tree` : Whether it takes `seed`, and a phylogenetic `tree`
#' * `added` : The version of mieco that added it
#'
#'
#' **`list_alpha_tests()`**
#'
#' The returned object's type and values are controlled with the `val` and
#' `nm` arguments.
#'
#' * `val = "data.frame"` : The data.frame from which the below options are sourced.
#' * `val = "list"` : A list of objects as returned by `match_alpha_test()` (above).
#' * `val = "func"` : A list of functions.
#' * `val = "id"` : A character vector of test IDs.
#' * `val = "name"` : A character vector of test names.
#' * `val = "design"` : A character vector of each test's design.
#' * `val = "groups"` : A character vector of the kinds of variable each test takes.
#'
#' If `nm` is set, then the names of the vector or list will be the test ID
#' (`nm="id"`) or name (`nm="name"`). When `val="data.frame"`, the names will
#' be applied to the `rownames()` property of the `data.frame`.
#'
#'
#' @rdname alpha_tests
#' @export
#'
#' @examples
#'
#'     # A data.frame of all available tests.
#'     list_alpha_tests()
#'
#'     # The tests of a numeric variable.
#'     list_alpha_tests(val = 'id', groups = 'numeric')
#'
#'     # Find the test for 'Mann-Whitney'.
#'     m <- match_alpha_test('Mann-Whitney')
#'     m$id
#'
list_alpha_tests <- function (
    val    = c('data.frame', 'list', 'func', 'id', 'name', 'design', 'groups'),
    nm     = c(NA, 'id', 'name'),
    groups = NULL ) {

  val <- match.arg(val)

  if (missing(nm)) { nm <- ifelse(val %in% c('list', 'func'), 'id', NA) }
  else             { nm <- match.arg(nm)                                }

  df <- ALPHA_TESTS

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
    df <- registry_table(df, wrapper = 'alpha_test')
    if (!is.na(nm)) rownames(df) <- df[[nm]]
    return (df)
  }

  if (val == 'list') {
    result <- lapply(df$id, function (id) alpha_test_info(df[df$id == id,]))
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


#' @rdname alpha_tests
#' @export
#'
match_alpha_test <- function (test) {

  if (!is.character(test)) stop_input('`test` must be a character vector', arg = 'test')
  if (length(test) != 1)   stop_input('`test` must be length 1', arg = 'test')
  if (is.na(test))         stop_input('`test` must not be NA', arg = 'test')

  df <- ALPHA_TESTS

  # Exact match
  if (test %in% df$id)
    return (alpha_test_info(df[df$id == test,]))

  # Use partial matching
  needle <- gsub('[^a-z]', '', tolower(test))
  if (nchar(needle) == 0) stop_input('`test` must contain alphabetic characters', arg = 'test')

  # The other wrappers' methods, unless also a name here.
  if (!needle %in% names(exact_names('ALPHA_TESTS'))) {
    if (needle %in% names(exact_names('DIST_TESTS')))
      stop_input(
        '`test = "', test, '"` is a test of a distance matrix, not of alpha ',
        'diversity values: use dist_test().', arg = 'test' )
    if (needle %in% names(exact_names('DA_TESTS')))
      stop_input(
        '`test = "', test, '"` is a differential abundance test of a count ',
        'table: use da_test().', arg = 'test' )
    for (reg in c('COUNT_ORDS', 'ORDINATIONS'))
      if (needle %in% names(exact_names(reg)))
        stop_input(
          '`test = "', test, '"` is an ordination, not a test: use ',
          if (reg == 'COUNT_ORDS') 'count_ord()' else 'dist_ord()', '.', arg = 'test' )
    if (needle %in% names(exact_names('METRICS')))
      stop_input(
        '`test = "', test, '"` is a diversity metric, not a test: compute ',
        'it with alpha_div(), then test the values with alpha_test().', arg = 'test' )
  }

  match <- match_name(needle, 'ALPHA_TESTS', df$id)

  if (length(match) > 1) stop_input(
    '`test = "', test, '"` matches multiple options: ',
    paste(collapse = ', ', sort(match)), arg = 'test' )

  if (length(match) == 0) stop_input(
    '`test = "', test, '"` does not match any option: ',
    paste(collapse = ', ', sort(df$id)), arg = 'test' )

  alpha_test_info(df[df$id == match,])
}


# One row of ALPHA_TESTS as a list, with the test's function and its args.
alpha_test_info <- function (row) {
  info         <- as.list(row)
  info$alt_ids <- NULL
  info$func    <- get(info$id, ENV)
  info$params  <- names(formals(info$func))
  registry_info(info)
}


# A test's display name, from its id (the result's `method` attribute):
# "Kruskal-Wallis Test". Unknown ids are returned as given.
alpha_method_name <- function (id) {
  id <- paste0('', id)
  i  <- match(id, ALPHA_TESTS$id)
  if (is.na(i)) id else ALPHA_TESTS$name[[i]]
}



#' The Same Table from Any Alpha Diversity Test
#'
#' Returns the columns that every test of alpha diversity values shares,
#' under the same names, so that code can read a result without knowing
#' which test made it, as [da_table()] does for differential abundance.
#'
#' @param x  A result of [alpha_test()] or of any of its tests (a mieco
#'        result of kind `alpha_test`).
#'
#' @return A data frame with a row per row of `x`, in the same order:
#'
#'   * `metric`: the alpha diversity metric.
#'   * `comparison`: what the row tests: the two groups compared
#'     (`"a vs b"`), the model's term, or [alpha_clme()]'s winning
#'     pattern; `NA` for a test of one variable as a whole
#'     ([alpha_kruskal()], [alpha_cor()]).
#'   * `effect`: the test's effect size (`NA` if it has none: the terms of
#'     [alpha_lm()]).
#'   * `statistic`: the test statistic.
#'   * `p_value`, `p_adjusted`: the p-value, and its adjustment over
#'     pairwise comparisons, and over the levels of a `split` (`NA` when the
#'     result has none).
#'
#'   A result made with `split` ([mieco_split]) has the split column first.
#'
#'   Attributes: `method` (the test's id), `effect_name` and
#'   `statistic_name` (the names of those columns in `x`, or `NA`), and
#'   for [alpha_clme()] `p_value_bound`, what a p-value of 0 is below.
#'
#' @seealso [alpha_test()], [list_alpha_tests()], [da_table()]
#'
#' @export
#'
#' @examples
#'     set.seed(1)
#'     x <- matrix(rpois(30 * 40, 4), 30, 40)
#'     g <- rep(c('ctrl', 'low', 'high'), each = 10)
#'     adiv <- sapply(c('shannon', 'observed'), alpha_div, counts = x)
#'
#'     # The same columns from two different tests.
#'     alpha_table(alpha_test(adiv, 'kruskal', g))
#'     alpha_table(alpha_test(adiv, 'wilcoxon', g, pairwise = TRUE))
#'
alpha_table <- function (x) {

  if (!is_mieco(x, 'alpha_test'))
    stop_input('`x` must be a result of alpha_test() or of one of its tests.', arg = 'x')

  n     <- nrow(x)
  first <- function (cols) { hit <- cols[cols %in% names(x)]; if (length(hit)) hit[[1L]] else NA_character_ }
  num   <- function (col) if (is.na(col)) rep(NA_real_, n) else as.double(x[[col]])

  eff  <- first(c('median_diff', 'diff', 'epsilon_squared', 'estimate'))
  stat <- first(c('w', 'v', 't', 'h', 'f', 'statistic', 'chisq', 'z', 'lrt'))

  comparison <- rep(NA_character_, n)
  if (all(c('group1', 'group2') %in% names(x)))
    comparison <- paste(x[['group1']], 'vs', x[['group2']])
  else if (!is.null(x[['term']]))
    comparison <- as.character(x[['term']])
  else if (!is.null(x[['pattern']]))
    comparison <- as.character(x[['pattern']])

  out <- data.frame(
    metric     = as.character(x[['metric']]),
    comparison = comparison,
    effect     = num(eff),
    statistic  = num(stat),
    p_value    = num(first('p_value')),
    p_adjusted = num(first('p_adjusted')),
    stringsAsFactors = FALSE )

  # A split result: which level each row is of.
  if (is_mieco(x, 'split')) out <- cbind(mieco_plain(x)[split_info(x)$column], out)

  attr(out, 'method')         <- attr(x, 'method', exact = TRUE)
  attr(out, 'effect_name')    <- eff
  attr(out, 'statistic_name') <- stat
  attr(out, 'p_value_bound')  <- attr(x, 'p_value_bound', exact = TRUE)
  out
}
