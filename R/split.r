# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Splitting an Analysis by a Column
#'
#' With `split`, a function runs its analysis once within each level of a
#' column of the sample metadata (each body site, each sex, each time
#' point), on that level's samples alone, and returns the results together:
#' one table, with p-values adjusted over all the levels, and plots with a
#' panel per level. `split_level()` takes one level's result back out.
#'
#' The functions that take `split`: [alpha_test()] and each of its tests
#' ([alpha_wilcoxon()], [alpha_ttest()], [alpha_kruskal()], [alpha_lm()],
#' [alpha_cor()], [alpha_gam()] and [alpha_clme()]). [mieco_schema()]'s
#' entries say so for a program (`split`).
#'
#' Of ordinations: [dist_ord()], [count_ord()] and each of their methods
#' (see "Splitting an ordination"). Of plots of a count table:
#' [plot_composition()].
#'
#' @section Splitting:
#'
#' `split = "Body Site"` runs the function within each level of that column,
#' as if it were called on each level's samples alone, and combines what
#' it returns:
#'
#' * **One result, of the same kind.** Every table has the split column
#'   first, a factor in the order of the levels (a factor's own, else
#'   sorted), and a column `reason` last. [split_level()] gives one level's
#'   ordinary result.
#' * **P-values are adjusted over all the levels** (`split_adjust = "all"`,
#'   by `p_adjust`): `p_adjusted` corrects for every level tested, within
#'   each metric (and model term). Where a pairwise test compares several
#'   pairs, over every pair of every level. With `split_adjust = "level"`,
#'   each level is adjusted alone. `p_value` is never adjusted.
#' * **A level that can't be tested** (one group only, too few samples) is a
#'   row of `NA`s, with the `reason`, and doesn't count in the adjustment.
#' * **Plots** draw a panel per level, or one figure with the levels inside
#'   it. A plot that can do neither is an error that names those that can.
#'
#' **`split` is not `strata`.** `strata` belongs to one test of all the
#' samples, which compares only samples of the same block (a subject, a
#' study): one p-value, for "does the effect hold, given that the blocks
#' differ?". `split` makes a separate analysis in each level: a p-value per
#' level, for "what is the effect in each level?". Both can be given, for
#' different columns.
#'
#' **Separate tests don't compare the levels.** An effect that is
#' significant in the gut and not in the mouth is not evidence that the two
#' sites differ: the difference between significant and not significant may
#' itself be far from significant. To ask whether the effect differs
#' between levels, fit one model with the interaction, such as `alpha_lm(x,
#' ~ diet * site, data)`. [print()] ends with that call, in your columns'
#' names. See [mieco_split] for an example.
#'
#' @section Details of the split:
#'
#' **Levels.** `split` takes the name of a column of `data`, or one value
#' per sample, as `groups` does: a factor, text, logicals, or numbers with
#' few different values (time points). Samples with a missing value in it, or in any
#' other variable of the call, are left out with one warning, before the
#' split (see [mieco_missing]). It can't be a column that the call uses
#' otherwise (`groups`, `strata`, `subjects`, a term of the model). To split
#' by two columns, combine them: `split = interaction(meta$site, meta$sex)`.
#'
#' **Each level's numbers** are exactly those of the same call on its samples
#' alone, whatever the other levels are: levels of `groups` that a level of
#' the split doesn't have are dropped there, and every level uses the call's
#' own `seed`. Levels run one after another, each with all the threads of
#' `cpus`; results are the same for any number.
#'
#' **Adjustment.** Which tests are adjusted together: each metric's, over all
#' levels, apart from the other metrics; of a model, each term's; the pairs
#' of groups apart from the overall tests. Adjusting over the levels keeps the
#' chance of any false positive in the figure as low as promised;
#' adjusting within each level suits levels that are separate studies, each
#' read by itself. With `p_adjust = "none"`, nothing is adjusted.
#'
#' **Warnings** that several levels give are given once, naming the levels.
#' When no level can be tested, that is an error, the function's own.
#'
#' **The result's attributes** are those of the unsplit function that hold
#' for every level (its settings and its other tables, such as `pairwise`),
#' and:
#'
#' * `split`: a list of `by` (the column's name, or `NULL` for values),
#'   `column` (its name in the tables: `by`, with `split_` before it when a
#'   table has a column of that name; `"split"` for values), `levels` (a data
#'   frame with a row per level: its number of samples, `n_samples`, whether
#'   it was `tested`, and the `reason` when not), `adjust` (`"all"` or
#'   `"level"`) and `p_adjust` (the method), both `NULL` for an analysis without
#'   p-values, `samples` (each sample's level, in the order of the input, `NA`
#'   for those left out), and `fn` (the function).
#' * `fits`: the levels' own results, named by level.
#'
#' `as.data.frame(x, part = "levels")` gives the levels' table;
#' [result_parts()] lists the others.
#'
#' @section Splitting an ordination:
#'
#' `split = "Body Site"` ordinates each level of that column of `data` on its
#' own: the distances between the level's samples, or its part of the count
#' table, as if there were no others. (A feature that none of its samples has
#' stays in the table, as zeros.)
#'
#' * **The result** is a table of every level's scores, with the split
#'   column first. `as.data.frame(x, part = )` gives the other tables of
#'   every level too: the `axes` and their share of the variance, the
#'   `loadings`, the constraints (`biplot`), and `fit`, which has a row per
#'   level (R-squared, stress, ...). [split_level()] gives one level's
#'   ordination.
#' * **The axes of different levels are not the same axes.** Each ordination
#'   finds the directions in which its own samples differ, and their signs
#'   and (for [nmds()], [tsne()], [umap()] and the like) rotation are
#'   arbitrary. What can be compared is the picture: how well groups separate,
#'   which samples stand apart, how much the first axes explain. To place the
#'   samples of every level on the same axes, ordinate them together, without
#'   `split`, and colour them by it.
#' * **A level with too few samples** for the method, or whose samples don't
#'   differ, has the `reason` in place of scores.
#' * **What is fitted to it follows.** [envfit()], [ord_surface()] and
#'   [ord_biplot()] of a split ordination fit each level's variables or
#'   features to that level's axes, and give a split result, with p-values
#'   adjusted over the levels.
#' * **The plot** ([plot_scatter()]) is a panel per level, with axes of its
#'   own, one colour per group in all, and one legend. `ellipses`, `hulls`,
#'   `spiders` and biplot arrows are each level's, and [plot_envfit()] and
#'   [plot_contour()] with `add = TRUE` draw over the panels.
#'
#' @section Plots:
#'
#' A split result's plots are those of the ordinary result, in one figure
#' with one title, legend and caption:
#'
#' * [plot_box()], [plot_scatter()] and [plot_curve()] draw a panel per
#'   level, titled with it. Panels share their axes, so that they can be
#'   compared: every panel keeps a place for every group. A level that
#'   couldn't be tested has a panel too, with the reason.
#' * [plot_forest()] draws one forest, with the pairs of each level under
#'   its name.
#' * [plot_scatter()] of an ordination, [plot_envfit()] and [plot_contour()]
#'   draw a panel per level, each with axes of its own. The functions' other
#'   plot, [plot_rank()], is for one level: it names features, by loadings on
#'   axes that differ between the levels.
#' * [plot_composition()] with `split` draws its bars in a panel per level.
#'
#' P-values shown are the adjusted ones, over all the levels, as the caption
#' says. A single level is drawn as an ordinary plot.
#'
#' The figure takes the whole page. Beside the plot's own arguments:
#'
#' * `panels`: which levels to draw, by name or by number. `NULL` (the
#'   default) for all.
#' * `max_panels`: the most levels to draw, the first ones; the caption
#'   says how many are left out. Fewer are drawn where the page is too
#'   small for that many. Default: `12`.
#' * `shared_axes`: which axes the panels share: `"both"`, `"x"`, `"y"` or
#'   `"none"`. `NULL` (the default) for the plot's own choice, `"both"` for
#'   those of alpha diversity, `"none"` for those of ordinations.
#'
#' @param x  A result made with `split`.
#'
#' @param level  The level: its name (a value of the split column), or its
#'        number, in the order of `as.data.frame(x, part = "levels")`. A
#'        number that is a level's name (day `7`) is read as the name.
#'
#' @return `split_level()`: the level's own result, as the function returns
#'   it without `split`, for this level's samples: its p-values are
#'   adjusted within the level only, if at all. An error for a level that
#'   couldn't be tested, with the reason.
#'
#' @seealso [alpha_test()], [mieco_plots]
#'
#' @references
#' `r mieco_refs('gelman2006', 'nieuwenhuis2011')`
#'
#' @name mieco_split
#' @export
#' @examples
#'     set.seed(1)
#'     meta <- data.frame(
#'       site = rep(c('gut', 'oral', 'skin'), each = 24),
#'       diet = rep(c('high', 'low'), 36) )
#'     shannon <- rnorm(72, 3, 0.4) + ifelse(meta$site == 'gut' & meta$diet == 'high', 0.6, 0)
#'
#'     # Does diet matter, in each body site?
#'     res <- alpha_wilcoxon(shannon, 'diet', meta, split = 'site')
#'     res
#'     plot_box(res)
#'
#'     # One body site's result.
#'     split_level(res, 'gut')
#'
#'     # Does the effect of diet differ between the sites? One model, with the
#'     # interaction: its row `diet:site`.
#'     alpha_lm(shannon, ~ diet * site, meta)
#'
#'     # Every pair of groups of every site is one family of tests.
#'     meta$dose <- rep(c('none', 'some', 'much'), 24)
#'     res <- alpha_kruskal(shannon, 'dose', meta, pairwise = TRUE, split = 'site')
#'     as.data.frame(res, part = 'pairwise')
#'     plot_forest(res)
#'
#'     # An ordination of each site's samples, in panels.
#'     counts <- matrix(rpois(72 * 10, 20), 72)
#'     counts[meta$diet == 'high', 1:3] <- 2 * counts[meta$diet == 'high', 1:3]
#'     ord <- pcoa(bray(counts), data = meta, split = 'site')
#'     plot_scatter(ord, 'diet', meta, ellipses = 'data')
#'     as.data.frame(ord, part = 'axes')
#'
split_level <- function (x, level) {

  if (!is_mieco(x, 'split'))
    stop_input('`x` was not made with `split`: it has no levels to choose from.', arg = 'x')
  info <- split_info(x)
  i    <- split_pick(level, info, 'level', 1L)
  why  <- info$levels$reason[[i]]
  if (!info$levels$tested[[i]])
    stop_input(
      split_level_name(info, i), ' has no result', if (split_untested(info) == 'Not tested') ': it could not be tested', '. ', why, arg = 'level' )
  attr(x, 'fits', exact = TRUE)[[split_names(info)[[i]]]]
}



#' Splitting an Ordination
#'
#' @name split_ordination
#' @keywords internal
#'
#' @param split  To make a separate ordination of each level of a column of
#'        `data` (each body site, say): its name, or one value per sample. The
#'        result then has the scores of every level, and its plot a panel per
#'        level: see "Splitting an ordination" below. `NULL` (the default) for
#'        one ordination of all the samples.
#'
#' @param data  Only for `split`: a data frame of sample metadata with the
#'        column that it names, whose rows are matched to the samples by row
#'        name (else in their order).
#'
NULL


#------------------------------------------------------------------------------
# The functions that take `split`, and what split_run() needs to know of
# each. To make a function splittable (plans/facets.md, "How to add `split`
# to a family"): the arguments `split` and `split_adjust`, one line after
# mieco_begin(),
#
#   if (split_given(split, split_adjust)) return (split_run(environment()))
#
# and a row here:
#
#   input    The argument that holds the samples, as na_rule()'s `input`.
#   vars     The per-sample arguments, as na_rule()'s `vars`.
#   main     The name of the result's own table among its parts.
#   unit     The column that names the rows of a level: a level that can't be
#            tested gets a row for each of the units of the others (each
#            metric). NULL for one row.
#   tables   The tables with p-values, by part: the columns that tell apart
#            the families of the function's own adjustment, which are pooled
#            over the levels. (The others are only stacked.)
#   p_always Whether the function always takes `p_adjust`; else only with
#            `pairwise = TRUE`.
#   keep     The attributes that hold for every level: settings, which the
#            arguments decide.
#   draws    The argument that counts the draws behind a p-value (a
#            permutation or bootstrap test), and what they are called.
#   model    The function of the family that tests an interaction.
#
# And, for some functions only:
#
#   repeats  For a table in which one test fills several rows (envfit()'s
#            factors, a row per level of the factor): by part, the column
#            whose rows of one level of the split are one test.
#   refuse   The name of a function of a level's result that returns why the
#            level counts as untested after all, or NULL.
#   follows  TRUE for a function that has no `split` of its own: its `input`
#            is a split result, whose levels it goes through (split_follow()).
#   named    An argument by whose expression the function names its result.
#   rows     For a matrix as the result, what its row names are: a column of
#            the main table.
#
# A function without p-values has no `tables`, and takes `split` alone:
#
#   if (!is.null(split)) return (split_run(environment()))
#------------------------------------------------------------------------------
split_fn <- function (vars, tables, input = 'x', main = 'tests', unit = 'metric', p_always = FALSE,  # nocov start: run when the package is built
                      keep = character(0), draws = NULL, model = 'alpha_lm', ...)
  list(input = input, vars = vars, main = main, unit = unit, tables = tables,
       p_always = p_always, keep = keep, draws = draws, model = model, ...)

# An ordination, of distances or of counts.
split_ord <- function (input, vars = character(0), keep = character(0), tables = list(), model = NULL, ...)
  split_fn(vars, tables, input = input, main = 'scores', unit = NULL, keep = keep, model = model, refuse = 'split_no_axes', ...)  # nocov end

SPLIT_FNS <- list(
  alpha_wilcoxon = split_fn(
    c('groups', 'subjects', 'strata'), list(tests = 'metric'),
    keep = c('paired', 'strata_method', 'conf_level') ),
  alpha_ttest    = split_fn(
    c('groups', 'subjects'), list(tests = 'metric'),
    keep = c('var_equal', 'paired', 'conf_level') ),
  alpha_kruskal  = split_fn('groups', list(tests = 'metric', pairwise = 'metric'), keep = 'posthoc'),
  alpha_cor      = split_fn('groups', list(tests = 'metric'), keep = c('correlation', 'conf_level')),
  alpha_lm       = split_fn(
    c('formula', 'groups'),
    list(tests = c('metric', 'term', 'covariate'), pairwise = 'metric', means = 'metric'),
    keep = c('formula', 'term', 'by', 'statistic', 'conf_level', 'mu', 'alternative', 'trend', 'random', 'reml') ),
  alpha_gam      = split_fn(
    c('formula', 'groups'),
    list(tests = c('metric', 'covariate'), smooths = c('metric', 'term'), pairwise = 'metric'),
    keep = c('formula', 'term', 'family', 'link', 'smoothing_method', 'select', 'gamma', 'conf_level') ),
  alpha_clme     = split_fn(
    c('formula', 'groups'), list(tests = 'metric', constraints = 'metric'), p_always = TRUE,
    keep = c('formula', 'term', 'statistic', 'n_bootstraps', 'p_value_bound', 'seed', 'conf_level', 'var_equal', 'random'),
    draws = c('n_bootstraps', 'bootstrap samples') ),

  # Ordinations of distances.
  capda         = split_ord('dm', c('groups', 'strata'), keep = 'n_perm', tables = list(fit = character(0)),
                            draws = c('permutations', 'permutations'), model = 'permanova'),
  capscale      = split_ord('dm', c('groups', 'formula')),
  dbrda         = split_ord('dm', c('groups', 'formula')),
  diffusion_map = split_ord('dm', keep = c('kernel', 'alpha')),
  isomap        = split_ord('dm'),
  largevis      = split_ord('dm', keep = 'init'),
  mds           = split_ord('dm', keep = 'n_starts'),
  nmds          = split_ord('dm', keep = c('n_starts', 'ties')),
  pacmap        = split_ord('dm', keep = c('init', 'mn_ratio', 'fp_ratio')),
  pcoa          = split_ord('dm', keep = 'correction'),
  phate         = split_ord('dm', keep = c('decay', 'gamma')),
  tsne          = split_ord('dm', keep = 'init'),
  umap          = split_ord('dm', keep = c('a', 'b', 'init')),

  # Ordinations of count tables.
  ca            = split_ord('counts'),
  cca           = split_ord('counts', c('groups', 'formula')),
  dca           = split_ord('counts'),
  dpcoa         = split_ord('counts'),
  lda           = split_ord('counts', 'groups'),
  oplsda        = split_ord('counts', 'groups'),
  pca           = split_ord('counts', keep = c('norm', 'scale')),
  plsda         = split_ord('counts', 'groups'),
  rda           = split_ord('counts', c('groups', 'formula')),
  rpca          = split_ord('counts'),
  rpca_phylo    = split_ord('counts'),
  splsda        = split_ord('counts', 'groups', keep = 'norm'),

  # What is fitted to an ordination: each level's, to its own.
  envfit        = split_fn('strata', list(variables = 'variable'), input = 'ord', main = 'variables', unit = NULL,
                           keep = 'n_perm', draws = c('permutations', 'permutations'), model = NULL,
                           repeats = list(variables = 'variable'), follows = TRUE),
  ord_surface   = split_fn(c('y', 'weights'), list(surfaces = 'variable'), input = 'ord', main = 'surfaces', unit = NULL,
                           keep = c('family', 'method', 'n_knots', 'bs', 'isotropic', 'select', 'fx', 'formula', 'n_grid', 'hull'),
                           model = NULL, follows = TRUE, named = 'y'),
  ord_biplot    = split_fn(character(0), list(), input = 'ord', main = 'arrows', unit = NULL, model = NULL, follows = TRUE, rows = 'feature') )


# Whether a function was asked to split: its `split` isn't NULL. An error
# for a `split_adjust` with nothing to split.
split_given <- function (split, split_adjust) {
  if (!is.null(split)) return (TRUE)
  if (!identical(split_adjust, c('all', 'level')) && !identical(split_adjust, 'all'))
    stop_input('`split_adjust` is only used with `split`.', arg = 'split_adjust')
  FALSE
}


# For a function that goes through the levels of its input `ord`: whether it
# is a split result. `p_adjust` and `split_adjust` are only for one.
split_follows <- function (ord, no_method, split_adjust) {
  if (is_mieco(ord, 'split')) return (TRUE)
  what <- if (!no_method) 'p_adjust' else if (!identical(split_adjust, c('all', 'level'))) 'split_adjust'
  if (!is.null(what))
    stop_input('`', what, '` is only used with an `ord` made with `split`.', arg = what)
  FALSE
}


# `split_adjust`: 'all' (the default) or 'level'.
split_scope <- function (v) {
  if (identical(v, c('all', 'level'))) return ('all')
  if (!is.character(v) || length(v) != 1L || is.na(v) || !v %in% c('all', 'level'))
    stop_input("`split_adjust` must be 'all' (over all the levels) or 'level' (within each).", arg = 'split_adjust')
  v
}



#------------------------------------------------------------------------------
# Runs the exported function whose environment is `env` once for each level
# of its argument `split`, on that level's samples, and combines the
# results into one of the same kind (see ?mieco_split).
#------------------------------------------------------------------------------
split_run <- function (env) {

  fn     <- get('.mieco_step', envir = env, inherits = FALSE)$fn
  spec   <- SPLIT_FNS[[fn]]
  split_lhs(env, fn, spec$input)
  rec    <- get('.mieco_step', envir = env, inherits = FALSE)
  args   <- setdiff(names(formals(get(fn, ENV))), c('split', 'split_adjust'))
  # (NULL, both, for a function without p-values.)
  scope  <- if (length(spec$tables)) split_scope(env$split_adjust)
  method <- if (length(spec$tables)) pairwise_method(TRUE, env$p_adjust, TRUE)
  no_tree <- 'tree' %in% args && eval(quote(missing(tree)), env)

  # A vector is labelled by its variable's name, which each level's call
  # must have too (alpha_label()).
  label <- eval(call('substitute', as.name(spec$input)), env)
  named <- if (!is.null(spec$named) && !eval(call('missing', as.name(spec$named)), env))
    stats::setNames(surface_label(eval(call('substitute', as.name(spec$named)), env)), spec$named)


  #--------------------------------------------------------
  # The levels; the samples with a missing value left out.
  #--------------------------------------------------------
  src    <- if (isTRUE(spec$follows)) split_follow(env, spec$input)
  split_check(env, spec)
  vars   <- c(spec$vars, 'split')
  before <- split_values(env, spec)
  kept   <- if (is.null(src)) na_rule(env, spec$input, vars)
  scan   <- sample_scan(env, spec$input, vars)
  sv     <- split_values(env, spec)
  lev    <- if (is.null(src)) levels(before) else split_names(src$info)

  # The arguments to pass on: those given, and what reading `counts` has set
  # (a phyloseq object's margin and tree; a table's own tree, which goes with
  # its attributes).
  embedded <- if ('tree' %in% args && is.null(na_env_value(env, 'tree'))) attr(env$counts, 'tree', exact = TRUE)
  if (!is.null(embedded)) env$tree <- embedded
  given <- args[!vapply(args, function (nm) eval(call('missing', as.name(nm)), env), logical(1))]
  if (!spec$p_always && !isTRUE(env$pairwise)) given <- setdiff(given, 'p_adjust')
  if (no_tree && !is.null(na_env_value(env, 'taxa_dm'))) given <- setdiff(given, 'tree')
  split_check_levels(lev, length(before))


  #--------------------------------------------------------
  # Each level's own run.
  #--------------------------------------------------------
  runs <- lapply(lev, function (l) {
    kept <- sv %in% l
    n    <- sum(kept)
    if (!is.null(src) && is.null(src$fits[[l]]))
      return (split_error(src$info$levels$reason[[match(l, lev)]], src$info$levels$n_samples[[match(l, lev)]]))
    if (!n) return (split_error('None of its samples are left: each has a missing value.', 0L))
    run <- split_one(env, fn, given, scan, kept, spec$input, label, named, split_own(src, l, kept))
    why <- if (!is.null(spec$refuse) && is.null(run$error)) get(spec$refuse, ENV)(run$fit)
    if (is.null(why)) c(run, list(n = n)) else split_error(why, n)
  })
  by   <- if (!is.null(src)) src$info$by
          else if (is.character(env$split) && length(env$split) == 1L && !is.null(scan$df) && env$split %in% names(scan$df)) env$split
  what <- if (is.null(by)) '`split`' else paste0("'", by, "'")
  split_signal(runs, lev, what)

  ok <- vapply(runs, function (r) is.null(r$error), logical(1))
  if (!any(ok)) split_stop(runs, lev, what, if (is.null(method)) 'has a result' else 'could be tested')


  #--------------------------------------------------------
  # The tables, one level under the other.
  #--------------------------------------------------------
  fits   <- stats::setNames(lapply(runs[ok], `[[`, 'fit'), lev[ok])
  why    <- rep(NA_character_, length(lev))
  why[!ok] <- vapply(runs[!ok], function (r) conditionMessage(r$error), '')
  parts  <- unique(c(spec$main, unlist(lapply(fits, result_parts))))
  tables <- lapply(stats::setNames(parts, parts), function (p) lapply(fits, split_table, part = p, main = spec$main, rows = spec$rows))

  column <- split_column(by, unlist(lapply(tables, function (tb) lapply(tb, names))))
  tables <- lapply(names(tables), function (p) {
    tb <- split_stack(tables[[p]], lev, column, why, spec$unit)
    fam <- spec$tables[[p]]
    if (is.null(fam)) tb else split_p_adjust(tb, fam, column, scope, method, spec$repeats[[p]])
  })
  names(tables) <- parts

  info <- list(
    fn       = fn,
    by       = by,
    column   = column,
    levels   = split_levels_table(lev, column, vapply(runs, function (r) as.integer(r$n), 1L), ok, why),
    adjust   = scope,
    p_adjust = method,
    orders   = split_orders(scan),
    samples  = if (is.null(src)) split_samples(before, kept, names(before)) else src$info$samples )
  if (length(spec$tables)) split_floor_warning(env, spec, tables, column, scope, method)


  #--------------------------------------------------------
  # The result: the kind's own table and attributes.
  #--------------------------------------------------------
  first <- fits[[1L]]
  out   <- tables[[spec$main]]
  attr(out, 'method')    <- attr(first, 'method', exact = TRUE)
  attr(out, 'n_samples') <- sum(info$levels$n_samples)
  for (a in spec$keep) attr(out, a) <- attr(first, a, exact = TRUE)
  if (!is.null(method)) attr(out, 'p_adjust') <- method
  for (p in setdiff(parts, spec$main)) attr(out, p) <- tables[[p]]
  attr(out, 'split')     <- info

  # Each level's history says which level it is; the result's, how many
  # there were.
  attr(out, 'fits') <- lapply(stats::setNames(names(fits), names(fits)), function (l) {
    m <- attr(fits[[l]], '.mieco', exact = TRUE)
    m$history[[length(m$history)]]$split <- list(by = by, level = l)
    attr(fits[[l]], '.mieco') <- m
    fits[[l]]
  })
  same <- unique(lapply(fits, function (f) utils::tail(get_mieco(f, 'history'), 1L)[[1L]]$levels))
  if (length(same) == 1L) rec$step$levels <- same[[1L]]  # alpha_clme()'s order
  rec$step$split <- list(
    by = by, n_levels = length(lev), n_tested = sum(ok), adjust = scope, p_adjust = method )
  assign('.mieco_step', rec, envir = env)

  plots <- unique(unlist(lapply(fits, mieco_plots)))
  kind  <- mieco_kind(first)
  plots <- plots[vapply(plots, function (p) split_plot_tier(kind, p) != 'none', logical(1))]
  title <- mieco_info(first)$title
  new_mieco(out, c(kind, 'split'), plots = plots, base = 'data.frame',
            auto_title = if (!is.null(title)) split_title(title, info))
}


# An input error for a `split` that isn't one variable, or that is a
# column the call uses otherwise (the function's per-sample arguments, or
# its model).
split_check <- function (env, spec) {

  if (is.matrix(na_env_value(env, 'permutations')))
    stop_input(
      '`permutations` is a matrix for all the samples, which can\'t follow the split: ',
      'give the number of permutations.', arg = 'permutations' )

  s <- env$split
  if (!is.atomic(s) || !is.null(dim(s)))
    stop_input('`split` must be the name of a column of `data`, or a vector with one value per sample.', arg = 'split')
  cols <- data_cols(env$data)
  if (is.character(s) && length(s) > 1L && !anyNA(s) && !is.null(cols) && all(s %in% cols) && length(s) != NROW(env$data))
    stop_input(
      '`split` takes one column. To split by the combinations of several, give ',
      '`split = interaction(', paste0('data[["', s, '"]]', collapse = ', '), ')`.', arg = 'split' )
  if (!is.character(s) || length(s) != 1L || is.na(s) || !s %in% cols) return (invisible())

  for (v in setdiff(spec$vars, 'term')) {
    a <- na_env_value(env, v)
    if (is_formula_string(a)) a <- tryCatch(eval(str2lang(a)), error = function (e) NULL)
    used <- if (inherits(a, 'formula')) all.vars(a)
            else if (is.character(a) && length(a) == 1L) a
    if (!s %in% used) next
    stop_input(
      '`split` and `', v, '` both use the column ', name_list(s), ', which has one value in ',
      'each level of the split. ',
      if (v == 'strata')
        paste0('`strata` makes one test of all the samples, compared within its blocks; ',
               '`split` makes a separate test in each level (see ?mieco_split). Give one of them.')
      else 'Give another column to one of them.', arg = 'split' )
  }
  invisible()
}


# An error for more levels, `lev`, than half the `n` samples.
split_check_levels <- function (lev, n) {
  if (length(lev) < 2L || length(lev) <= n / 2) return (invisible())
  stop_input(
    '`split` has ', length(lev), ' different values among ', n, ' samples, ',
    'fewer than two samples each. Give a column of categories, such as a body site ',
    '(cut() makes them from numbers).', arg = 'split' )
}


# Each sample's level of `split`, a factor, as the group tests read
# `groups`: a factor's own levels (those with samples), else the sorted
# values.
split_values <- function (env, spec) {
  s <- na_input_samples(env[[spec$input]], spec$input, env, NULL)
  if (is.null(s))
    # Not an input of samples: the function's own error for it.
    stop_input('`', spec$input, '` can\'t be split: it must hold values of the samples.', arg = spec$input)
  v <- sample_values(env$split, 'split', env$data, s$n, s$labels, paste0('`', spec$input, '`'))
  if (all(is.na(v))) stop_input('`split` has no values: all are missing (NA).', arg = 'split')
  stats::setNames(alpha_factor(alpha_na_level(v)), s$labels)
}


# A model given as R's modelling functions take one, `dm ~ terms` (or
# `counts ~ terms`), perhaps with `data` second, where `groups` or `formula`
# is: made the arguments `input`, `formula` and `data`.
split_lhs <- function (env, fn, input) {
  f <- na_env_value(env, input)
  if (!inherits(f, 'formula') || length(f) != 3L) return (invisible())
  g <- na_env_value(env, 'groups')
  if (is.data.frame(g) && is.null(na_env_value(env, 'data'))) {
    env$data <- g
    assign('groups', NULL, envir = env)
    g <- NULL
  }
  ord_formula_check(fn, input, g, env$data)
  fd <- formula_dm(f, na_env_value(env, 'formula'))
  env[[input]] <- fd$dm
  env$formula  <- fd$formula
  invisible()
}


# Each sample's level, in the order of the function's input and named by
# sample: NA for the samples left out (those not `kept`, by na_rule()).
split_samples <- function (v, kept, labels) {
  if (!is.null(kept)) v[!kept] <- NA
  stats::setNames(v, labels)
}


# A level without a result: list(error, n).
split_error <- function (why, n) list(error = mieco_condition(
  why, c('mieco_input_error', 'mieco_error', 'error', 'condition') ), n = n)


# An ordination of one sample, or without axes, shows nothing: why (`refuse`,
# above).
split_no_axes <- function (fit) {
  if (nrow(fit) < 2L) return ('It has one sample, and an ordination needs at least two.')
  if (!ncol(fit)) 'Its samples don\'t differ, so the ordination has no axes.'
}


# For a function whose `input` is a split result (`follows`): the levels'
# own inputs, `fits`, and split_info(). In `env`, `input` becomes a table with
# a row per sample, by which the other arguments are matched, `split` the
# samples' levels, and `data` loses the split column, which has one value in
# each level.
split_follow <- function (env, input) {
  x    <- env[[input]]
  info <- split_info(x)
  s    <- info$samples
  env[[input]] <- matrix(0, length(s), 1L, dimnames = if (!is.null(names(s))) list(names(s), NULL))
  env$split    <- s
  if (!is.null(info$by) && info$by %in% data_cols(env$data) && !info$by %in% env$y)
    env$data <- env$data[, setdiff(colnames(env$data), info$by), drop = FALSE]
  tab <- if (!is.null(na_env_value(env, 'counts'))) na_input_samples(env$counts, 'counts', env, NULL)
  list(fits = attr(x, 'fits', exact = TRUE), info = info, input = input, counts = tab, n = length(s))
}

# Level `l`'s own input, of split_follow()'s `src`, and its samples' part of a
# count table, matched to them by name, else by position. NULL for a
# function that splits its input itself.
split_own <- function (src, l, kept) {
  if (is.null(src)) return (NULL)
  own <- stats::setNames(list(src$fits[[l]]), src$input)
  tab <- src$counts
  if (is.null(tab)) return (own)
  ids <- rownames(own[[1L]])
  if (!is.null(ids) && all(ids %in% tab$labels)) kept <- tab$labels %in% ids
  # (Another number of samples: the function's own error for it.)
  own$counts <- if (length(kept) == tab$n) na_input_subset(tab, kept) else tab$x
  own$margin <- tab$margin
  own
}


# The function `fn` run on the samples `kept`: list(fit) or list(error),
# with the warnings and messages it gave (`said`, conditions). `label` and
# `named`: how the caller wrote `input`, and another argument that the
# function labels its result by (`c(y = "ph")`). `own`: the level's own values
# of some arguments (split_own()), or NULL.
split_one <- function (env, fn, given, scan, kept, input, label, named = NULL, own = NULL) {

  # The samples' arguments, in an environment of their own.
  sub <- new.env(parent = emptyenv())
  for (nm in given) assign(nm, get(nm, envir = env, inherits = FALSE), envir = sub)
  sample_subset(sub, scan, kept)
  split_droplevels(sub, scan)
  for (nm in names(own)) assign(nm, own[[nm]], envir = sub)
  given <- union(given, names(own))

  # The call: fn(x = <x's own name>, groups = .groups, ...).
  ev  <- new.env(parent = ENV)
  xnm <- if (is.name(label)) as.character(label) else '.input'
  var <- stats::setNames(paste0('.arg_', given), given)
  if (length(named) && names(named) %in% given && !named %in% c(xnm, '')) var[[names(named)]] <- named
  for (nm in given) assign(if (nm == input) xnm else var[[nm]], get(nm, envir = sub), envir = ev)
  as  <- lapply(given, function (nm)
    if (nm != input) as.name(var[[nm]]) else if (is.name(label)) label else quote((.input)) )
  cl  <- as.call(c(list(as.name(fn)), stats::setNames(as, given)))

  .mieco_split_level <- TRUE  # for say_auto(): a call of its own
  said <- list()
  hear <- function (restart) function (cnd) {
    said[[length(said) + 1L]] <<- cnd
    invokeRestart(restart)
  }
  res <- withCallingHandlers(
    tryCatch(eval(cl, ev), error = identity),
    warning = hear('muffleWarning'), message = hear('muffleMessage') )
  if (!inherits(res, 'error')) return (list(fit = res, said = said))
  # An error that isn't mieco's (of poly() in a formula, with too few
  # values) is a warning too.
  if (!inherits(res, 'mieco_error')) said <- c(said, list(simpleWarning(conditionMessage(res))))
  list(error = res, said = said)
}


# The factors that the call uses, without the levels that the samples left
# don't have, as droplevels() would leave them.
split_droplevels <- function (sub, scan) {
  drop <- function (v) if (is.factor(v) && any(tabulate(v, nlevels(v)) == 0L)) droplevels(v) else v
  d <- scan$data
  if (is.data.frame(sub[[d]]))
    for (col in scan$datacols) sub[[d]][[col]] <- drop(sub[[d]][[col]])
  for (nm in intersect(names(scan$values), ls(sub, all.names = TRUE))) sub[[nm]] <- drop(sub[[nm]])
  invisible()
}


# The warnings and messages of the levels' runs, each different one given
# once, naming the levels it came from.
split_signal <- function (runs, lev, what) {
  said <- unlist(lapply(runs, `[[`, 'said'), recursive = FALSE)
  if (!length(said) || all(vapply(runs, function (r) !is.null(r$error), logical(1)))) return (invisible())
  from <- rep(lev, lengths(lapply(runs, `[[`, 'said')))
  text <- vapply(said, function (cnd) sub('\n$', '', conditionMessage(cnd)), '')
  key  <- paste(vapply(said, inherits, logical(1), 'message'), text, sep = '\r')
  for (k in unique(key)) {
    i   <- which(key == k)
    cnd <- said[[i[[1L]]]]
    at  <- unique(from[i])
    line <- paste0(split_where(at, length(lev), what), ': ', text[[i[[1L]]]])
    cnd$call <- NULL
    cnd$message <- line
    if (inherits(cnd, 'warning')) warning(cnd)
    else {
      cnd$message <- paste0(line, '\n')
      message(cnd)
    }
  }
  invisible()
}

# "In 2 of the 5 levels of 'Body Site' ('gut', 'skin')", or "In every level
# of ...".
split_where <- function (at, n, what) {
  if (length(at) == n && n > 1L) return (paste('In every level of', what))
  paste0('In ', if (n > 1L) paste0(length(at), ' of the ', n, ' levels') else 'the level', ' of ', what, ' (', name_list(at), ')')
}


# No level could be tested: the error of the first, as the function raises
# it; when they failed for different reasons, saying so.
split_stop <- function (runs, lev, what, could) {
  e   <- runs[[1L]]$error
  msg <- vapply(runs, function (r) conditionMessage(r$error), '')
  if (length(unique(msg)) > 1L)
    e$message <- paste0('None of the ', length(lev), ' levels of ', what, ' ', could, ". In '", lev[[1L]], "': ", msg[[1L]])
  stop(e)
}


# A table of one level's result, as as.data.frame() gives it, without the
# result's attributes; NULL when it has no such part. `main` is the name
# of the result's own table; `rows`, if any, the column that its row names
# become.
split_table <- function (fit, part, main, rows = NULL) {
  own <- result_parts(fit)
  tb  <- if (part %in% own) as.data.frame(fit, part = part)
         else if (part == main && !is.null(rows)) id_frame(unclass(mieco_plain(fit)), rows)
         else if (part == main) as.data.frame(fit)
  if (is.null(tb)) return (NULL)
  attributes(tb) <- attributes(tb)[c('names', 'row.names')]
  class(tb) <- 'data.frame'
  # (What p-values of 0 are below is worked out again, over the levels.)
  tb[!endsWith(names(tb), '_bound')]
}


# The split column's name in the tables: the column's own, or, when a table
# has a column of that name, with "split_" before it.
split_column <- function (by, taken) {
  nm    <- if (is.null(by)) 'split' else by
  taken <- c(taken, 'reason', 'p_adjusted', 'n_samples', 'tested')
  while (nm %in% taken) nm <- paste0('split_', nm)
  nm
}


# The levels' tables `tabs` (named by level; NULL for a level without one)
# as one: the split column first, `reason` last. A level that wasn't tested
# (`why`, by level, isn't NA) has a row of NA for each of the others'
# `unit`s.
split_stack <- function (tabs, lev, column, why, unit) {

  cols  <- unique(unlist(lapply(tabs, names)))
  first <- Filter(Negate(is.null), tabs)[[1L]]
  units <- if (!is.null(unit) && unit %in% cols) unique(unlist(lapply(tabs, function (tb) as.character(tb[[unit]]))))

  rows <- lapply(seq_along(lev), function (i) {
    tb <- tabs[[lev[[i]]]]
    if (!is.na(why[[i]])) {
      tb <- first[rep(NA_integer_, max(1L, length(units))), , drop = FALSE]
      if (length(units)) tb[[unit]] <- units
    }
    if (is.null(tb) || !nrow(tb)) return (NULL)
    for (nm in setdiff(cols, names(tb))) tb[[nm]] <- NA
    id <- data.frame(factor(rep(lev[[i]], nrow(tb)), levels = lev))
    names(id) <- column
    cbind(id, tb[cols], reason = rep(why[[i]], nrow(tb)), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}


# `tb$p_adjusted`: the p-values of each family (the rows that agree in the
# columns `family`) adjusted over all the levels (`scope` 'all'); or, by
# 'level', the function's own, which adjusts within the family of one
# level, and where it has none (one test per level and family), the
# p-values themselves. Missing p-values don't count.
#
# With `repeats`, the rows of one level that agree in this column are one
# test, which counts once.
split_p_adjust <- function (tb, family, column, scope, method, repeats = NULL) {
  own <- 'p_adjusted' %in% names(tb)
  if (scope == 'all') {
    test <- if (is.null(repeats)) seq_len(nrow(tb)) else split_families(tb, c(column, repeats))
    one  <- !duplicated(test)
    adj  <- alpha_adjust(tb$p_value[one], split_families(tb, family)[one], method)[match(test, test[one])]
  }
  else adj <- if (own) tb$p_adjusted else tb$p_value
  if (own) tb$p_adjusted <- adj
  else {
    at <- match('p_value', names(tb))
    tb <- cbind(tb[seq_len(at)], p_adjusted = adj, tb[-seq_len(at)])
  }
  tb
}

# Each row's family, a number: one for all without `family` columns.
split_families <- function (tb, family) {
  family <- intersect(family, names(tb))
  if (!length(family)) return (rep(1L, nrow(tb)))
  key <- do.call(paste, c(lapply(family, function (v) as.character(tb[[v]])), sep = '\r'))
  match(key, unique(key))
}


# The table of the levels: the split column, n_samples, tested, reason.
split_levels_table <- function (lev, column, n, ok, why) {
  out <- data.frame(
    level = factor(lev, levels = lev), n_samples = n, tested = ok, reason = why, stringsAsFactors = FALSE )
  names(out)[[1L]] <- column
  out
}


# The values, in order, of each categorical variable that the call uses:
# in what order the plots put groups that are not in every level.
split_orders <- function (scan) {
  vars <- c(lapply(scan$datacols, function (col) scan$df[[col]][scan$idx]), unname(scan$values))
  # Numbers are no groups: their text would also differ in its last digits
  # between platforms.
  vars <- Filter(function (v) (is.factor(v) || is.character(v) || is.logical(v)) && length(unique(v)) <= 100L, vars)
  unique(lapply(vars, function (v) levels(alpha_factor(v))))
}


# With too few draws behind each p-value, no p-value above 0 that the
# test can give is small enough once adjusted over the levels: a warning
# that names the draws needed. (Holm's and Bonferroni's smallest adjusted
# p-value is the smallest p-value times the number of tests.) A permutation
# test's smallest p-value is 1 / (permutations + 1), as the data are one of
# the permutations; a bootstrap's above 0, 1 / draws.
split_floor_warning <- function (env, spec, tables, column, scope, method) {
  if (is.null(spec$draws) || scope != 'all' || !method %in% c('holm', 'bonferroni')) return (invisible())
  perm <- spec$draws[[1L]] == 'permutations'
  B    <- env[[spec$draws[[1L]]]]
  m <- max(vapply(intersect(names(spec$tables), names(tables)), function (p) {
    tb   <- tables[[p]]
    same <- spec$repeats[[p]]
    once <- if (is.null(same)) TRUE else !duplicated(split_families(tb, c(column, same)))
    max(tabulate(split_families(tb, spec$tables[[p]])[once & !is.na(tb$p_value)]), 0L)
  }, 0L))
  low <- 1 / (B + perm)
  if (m * low <= 0.05 * (1 + 1e-9)) return (invisible())
  need <- ceiling(m / 0.05 - 1e-9) - perm
  warning(
    'With ', B, ' ', spec$draws[[2L]], ', p-values are known to ', format(low, digits = 2),
    ' at best: adjusted over ', m, ' tests, none ', if (!perm) 'above 0 ', 'is below 0.05. Give at least `',
    spec$draws[[1L]], ' = ', format(need, scientific = FALSE), '`, or `split_adjust = "level"`.', call. = FALSE )
}



#------------------------------------------------------------------------------
# Reading a split result.
#------------------------------------------------------------------------------

# The functions that take a split result as an input, and read each of its
# levels. mieco_begin() stops the others with stop_split_input().
SPLIT_READERS <- c('pairwise_letters', names(SPLIT_FNS)[vapply(SPLIT_FNS, function (s) isTRUE(s$follows), logical(1))])

stop_split_input <- function (x, arg) {
  info <- split_info(x)
  stop_input(
    '`', arg, '` is a split result, with ', nrow(info$levels), ' levels of ', name_list(split_label(info)),
    ': give one level\'s, such as split_level(', arg, ', "', split_names(info)[info$levels$tested][[1L]], '").', arg = arg )
}

# Its attribute `split`; an error for a result that lost it (rows taken
# with `[`).
split_info <- function (x) {
  info <- attr(x, 'split', exact = TRUE)
  if (!is.list(info))
    stop_input('`x` has lost its `split` attribute: use the result as returned.', arg = 'x')
  info
}

# What split_run() knows of the function that made it.
split_spec <- function (x) SPLIT_FNS[[split_info(x)$fn]]

# The levels' names.
split_names <- function (info) as.character(info$levels[[1L]])

# "Level 'gut' of 'Body Site'".
split_level_name <- function (info, i) {
  paste0("Level '", split_names(info)[[i]], "' of ", if (is.null(info$by)) '`split`' else paste0("'", info$by, "'"))
}

# How the split is named in a title or caption.
split_label <- function (info) if (is.null(info$by)) 'split' else info$by

split_title <- function (title, info) {
  paste0(title, if (is.null(info$by)) ', Split' else paste(', Split by', info$by))
}


# Levels chosen by name, or by number when no level has that name; at
# most `max_n`. Their positions.
split_pick <- function (v, info, arg, max_n = Inf) {
  nms <- split_names(info)
  bad <- function () stop_input(
    '`', arg, '` must be ', if (max_n == 1L) 'a level' else 'levels', ' of ', name_list(split_label(info)), ' (',
    name_list(nms, 10), '), by name or by number.', arg = arg )
  if (is.factor(v)) v <- as.character(v)
  if (!is.atomic(v) || !length(v) || length(v) > max_n || anyNA(v)) bad()
  i <- match(as.character(v), nms)
  if (anyNA(i) && is.numeric(v) && all(v %in% seq_along(nms))) i <- as.integer(v)
  if (anyNA(i)) bad()
  unique(i)
}


# A level's own result with the p-values that the split result has for it
# (adjusted over the levels), for its plot and its letters.
split_fit <- function (x, i) {
  info <- split_info(x)
  lev  <- split_names(info)[[i]]
  fit  <- attr(x, 'fits', exact = TRUE)[[lev]]
  spec <- split_spec(x)
  for (p in names(spec$tables)) {
    tb <- if (p == spec$main) x else attr(x, p, exact = TRUE)
    if (is.null(tb)) next
    at  <- as.character(tb[[info$column]]) == lev
    own <- if (p == spec$main) fit else attr(fit, p, exact = TRUE)
    if (is.null(own)) next  # a table that as.data.frame() makes (an ordination's `fit`)
    own$p_adjusted <- tb$p_adjusted[at]
    bound <- clme_p_bounds(x, tb)$p_adjusted
    if (!is.null(bound)) own$p_adjusted_bound <- bound[at]
    if (p == spec$main) fit <- own else attr(fit, p) <- own
  }
  fit
}


# What the adjustment spans, for captions and print(): "p-values adjusted
# by Holm's method over the 4 levels tested".
split_adjust_text <- function (info) {
  if (is.null(info$p_adjust)) return (NULL)  # no p-values
  if (info$p_adjust == 'none') return ('p-values not adjusted')
  k <- sum(info$levels$tested)
  if (info$adjust == 'level')
    return (paste('p-values adjusted by', p_adjust_name(info$p_adjust), 'within each level'))
  paste0('p-values adjusted by ', p_adjust_name(info$p_adjust), ' over the ',
         if (k != 1L) paste0(k, ' levels') else 'level', if (k < nrow(info$levels)) ' tested')
}


# What a level without a result is called: "Not tested", or, of a function
# that tests nothing, "No result".
split_untested <- function (info) if (is.null(info$p_adjust)) 'No result' else 'Not tested'


# The header line of a printed split result.
print_split_label <- function (info) {
  if (is.null(info)) return (NULL)
  k <- nrow(info$levels)
  paste0('Split by ', if (is.null(info$by)) '`split`' else info$by, ': ', k, ' level', if (k != 1L) 's')
}


# A split result without the column `reason` of the tables where it says
# nothing, for print().
print_split_tables <- function (x) {
  quiet <- function (tb) is.data.frame(tb) && 'reason' %in% names(tb) && all(is.na(tb$reason))
  for (a in setdiff(names(attributes(x)), c('names', 'row.names', 'class', 'split', 'fits', '.mieco'))) {
    tb <- attr(x, a, exact = TRUE)
    if (quiet(tb)) { tb$reason <- NULL; attr(x, a) <- tb }
  }
  if (quiet(x)) x$reason <- NULL
  x
}


# The lines that end a printed split result: the adjustment, the levels
# left out, and the model that compares the levels.
print_split_notes <- function (x, width = NULL) {
  info  <- split_info(x)
  width <- print_width(width)
  bad   <- !info$levels$tested
  txt   <- split_adjust_text(info)
  lines <- if (!is.null(txt)) paste0(toupper(substr(txt, 1L, 1L)), substring(txt, 2L), '.')
  if (any(bad))
    lines <- c(lines, paste0(split_untested(info), ': ', name_list(split_names(info)[bad]), ' (see `reason`).'))
  lines <- c(lines, split_axes_text(x), split_interaction_text(x))
  if (!length(lines)) return (invisible())
  cat('\n')
  for (l in lines) cat(strwrap(l, width = width - 1L, exdent = 2L, prefix = '# '), sep = '\n')
  invisible()
}


# The axes of separate ordinations are not comparable: for print() and the
# captions of their plots.
split_axes_text <- function (x) {
  if (!any(mieco_kind(x) %in% c(SPLIT_FREE_AXES, 'ord_biplot')) || nrow(split_info(x)$levels) < 2L) return (NULL)
  'Each level has an ordination of its own: axes can\'t be compared between levels, and their direction is arbitrary.'
}


# The model whose interaction tests whether the effect differs between
# the levels, as code with the user's columns where the call named them.
# NULL for a function whose family has none.
split_interaction_text <- function (x) {

  info <- split_info(x)
  if (nrow(info$levels) < 2L || is.null(split_spec(x)$model)) return (NULL)
  what <- if (is.null(info$by)) 'the levels' else paste('the levels of', info$by)
  text <- paste0("These tests don't say whether the effect differs between ", what, '. For that, test the interaction')
  gen  <- paste0(text, ', in one model of all the samples (see ?mieco_split).')
  spec <- split_spec(x)
  h    <- get_mieco(x, 'history')
  a    <- h[[length(h)]]$args
  g    <- if (is.character(a$term)) a$term else if (is.character(a$groups) && length(a$groups) == 1L) a$groups
  if (is.null(info$by) || is.null(g) || !is.null(attr(x, 'smooths', exact = TRUE))) return (gen)

  # The other terms: the model's, or the subjects or strata of a test.
  more <- NULL
  if (is.character(a$formula)) {
    f    <- tryCatch(stats::as.formula(a$formula, env = baseenv()), error = function (e) NULL)
    if (is.null(f) || g != label_name(g)) return (gen)  # nocov: the function has read the formula
    more <- setdiff(split_formula_terms(f[[2L]]), name_code(g))
  }
  else if (is.character(a$subjects) && length(a$subjects) == 1L) more <- paste0('(1 | ', name_code(a$subjects), ')')
  else if (is.character(a$strata) && length(a$strata) == 1L)     more <- name_code(a$strata)
  rhs <- paste(c(paste(name_code(g), '*', name_code(info$by)), more), collapse = ' + ')
  paste0(text, ': ', spec$model, '(', spec$input, ', ~ ', rhs, ', data).')
}

# The terms of a formula's right-hand side that are joined by `+`, as code.
split_formula_terms <- function (e) {
  if (is.call(e) && identical(e[[1L]], as.name('+')) && length(e) == 3L)
    return (c(split_formula_terms(e[[2L]]), split_formula_terms(e[[3L]])))
  paste(deparse(e, width.cutoff = 500L), collapse = ' ')
}


# as.data.frame()'s parts of a split result: its own table, those beside
# it, and the levels.
split_parts <- function (x) {
  spec <- split_spec(x)
  more <- names(attributes(x))
  c(spec$main, intersect(kind_parts(mieco_kind(x)), setdiff(more, spec$main)), 'levels')
}

split_part <- function (x, part, ...) {
  if (part == 'levels') return (split_info(x)$levels)
  spec <- split_spec(x)
  tb   <- x
  if (part != spec$main) tb <- attr(x, part, exact = TRUE)
  else {
    attributes(tb) <- attributes(tb)[c('names', 'row.names')]
    class(tb) <- 'data.frame'
  }
  # alpha_clme()'s p-values of 0: what they are below, as in the parts of
  # the plain result, before `reason`.
  bounds <- if (part %in% names(spec$tables)) clme_p_bounds(x, tb)
  for (nm in names(bounds)) {
    n  <- length(tb)
    tb <- cbind(tb[-n], stats::setNames(data.frame(ifelse(is.na(tb$p_value), NA, bounds[[nm]])), paste0(nm, '_bound')), tb[n])
  }
  tb
}
