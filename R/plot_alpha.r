# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Plots of Alpha Diversity Tests
#'
#' `plot()` of an [alpha_test()] result ([alpha_wilcoxon()], [alpha_ttest()],
#' [alpha_kruskal()], [alpha_lm()], [alpha_cor()]) draws one metric with
#' [plot_box()], [plot_forest()] or [plot_scatter()]: those that apply to
#' the result, as `attr(x, ".mieco")$plots` lists them (for the first
#' metric), the default first. [plot_box()] (boxplots of the metric's values
#' in each group, with brackets between the groups compared, labelled by
#' their p-values) is the default for a categorical variable, and
#' [plot_scatter()] (the values against the variable) for a numeric one;
#' [plot_forest()] (the compared pairs' effects with their confidence
#' intervals) is there when the result has pairs with effects. Nothing is
#' recomputed: the plot is made from the result, which keeps the values it
#' tested (its `values` attribute).
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `metric`: which metric to plot, for a result of several (a test of a
#'   table of alpha diversities, such as `alpha_div()`'s of several
#'   metrics): a column name of the tested `x`, or its number. A result of
#'   one metric has nothing to choose. Default: the first.
#' * `p_max`: [plot_box()] only: the largest p-value (adjusted, when the
#'   result has `p_adjusted`) that a pair's bracket is drawn for; the
#'   caption says when pairs are left out. `1` draws every pair compared.
#'   Default: `0.05`.
#' * `letters`: [plot_box()] only: `TRUE` draws each box's compact letter
#'   display ([pairwise_letters()] at level `p_max`) above it, instead of
#'   the brackets: boxes that share no letter differ. Default: `FALSE`.
#' * `...`: graphical parameters, as of [graphics::plot.default()], such as
#'   `main`, `sub`, `xlab`, `ylab`, `col` or `ylim`, and for [plot_box()]
#'   `border` and `boxwex`; they replace the defaults made from `x`. `sub` is the subtitle, under the title;
#'   `caption` adds a note under the plot.
#'
#' @details
#' The title is the test's name, " of ", and the metric: its display name
#' when it is an id of [alpha_div()] ("Kruskal-Wallis Test of Shannon
#' Diversity Index"), else its label as given. One metric is plotted at a
#' time.
#'
#' * [plot_box()]: a box per group. The brackets join the pairs that were
#'   compared, labelled with their p-values (adjusted, when the result has
#'   `p_adjusted`): the two groups of a two-group test, or every pair of a
#'   pairwise result, those with a p-value of `p_max` (0.05) or less.
#'   Brackets that don't overlap share a level; when the levels need more
#'   than 60% of the plot's height, only the pairs with a p-value of 0.05
#'   or less are drawn, and the caption says so. The groups' names are drawn level, wrapped onto two lines, or
#'   turned 45 or 90 degrees, whichever fits first. [alpha_lm()]'s pairs at
#'   chosen days (`at`) or of slopes (`trend`) aren't differences between
#'   the boxes, and have no brackets: see them with [plot_forest()]. The
#'   subtitle, under the title, gives the overall test, for
#'   [alpha_kruskal()] (\eqn{H} and its p-value) and [alpha_lm()] (the term
#'   of interest's F-test, by `'terms'` or `'margin'`; the joint F-test, by
#'   `'joint'`). For a categorical variable.
#' * [plot_forest()]: a row per pair, `"a - b"`: the Hodges-Lehmann
#'   estimate ([alpha_wilcoxon()]), the difference in means
#'   ([alpha_ttest()]), the difference in model means or slopes
#'   ([alpha_lm()], labelled `"a - b (day 7)"` at the values `at` sets),
#'   each with its interval; or Dunn's \eqn{z} ([alpha_kruskal()]). Pairs
#'   with a p-value (adjusted, when it is) of 0.05 or less are filled. For
#'   two-group tests, and the `pairwise = TRUE` results of
#'   [alpha_kruskal()] and [alpha_lm()].
#' * [plot_scatter()]: each sample's value against the variable, with the
#'   correlation and its p-value in the subtitle ([alpha_cor()]). For
#'   [alpha_cor()], and [alpha_lm()] whose term of interest is numeric.
#'
#' For a result made with `split`, [plot_box()] and [plot_scatter()] draw a
#' panel per level, and [plot_forest()] one forest with the pairs of each
#' level under its name; their further arguments (`panels`, `max_panels`,
#' `shared_axes`) are at [mieco_split].
#'
#' @return `x`, invisibly.
#'
#' @seealso [alpha_test()], [mieco_plots], [mieco_split]
#'
#' @name alpha_test_plots
#' @examples
#'     set.seed(1)
#'     counts <- matrix(rpois(24 * 30, 3), 24, 30)
#'     counts[17:24, 1:8] <- 0
#'     grp  <- rep(c('A', 'B', 'C'), each = 8)
#'     adiv <- sapply(c('shannon', 'observed'), alpha_div, counts = counts)
#'
#'     res <- alpha_kruskal(adiv, grp, pairwise = TRUE)
#'     attr(res, '.mieco')$plots
#'     plot(res)
#'     plot(res, metric = 'observed', type = 'forest')
#'     plot_forest(res, metric = 'observed')
#'
#'     res <- alpha_wilcoxon(adiv, grp, contrast = c('A', 'C'))
#'     plot(res, metric = 2)
#'
#'     plot(alpha_cor(adiv, rep(1:8, 3)))
#'
NULL


# Draws one metric of an alpha test (see ?alpha_test_plots).
plot_mieco_alpha_test <- function (x, metric = NULL, type = c('box', 'forest', 'scatter'), p_max = 0.05, letters = FALSE, ...) drawn_by_core()


# The plots that can draw metric `mname` of alpha test `x` (whose `method`
# is `id`), the default first: 'box' for a categorical variable, 'forest'
# when there are pairs with effects, 'scatter' for a numeric variable.
alpha_plot_choices <- function (x, id, mname) {
  g       <- attr(x, 'values', exact = TRUE)$groups
  numeric <- !is.null(g) && is.numeric(g) && !is.factor(g)
  pairs   <- alpha_plot_pairs(x, id, mname)
  cv      <- if (id == 'alpha_gam') attr(x, 'curves', exact = TRUE)
  c(
    if (is.data.frame(cv) && any(cv$metric == mname)) 'curve',
    if (!is.null(g) && !numeric) 'box',
    if (!is.null(pairs) && any(is.finite(pairs$effect))) 'forest',
    if (numeric) 'scatter' )
}


# The display names of metrics (the `metric` of an alpha test): METRICS'
# name for an alpha_div() id; for the values of another function whose
# results are of kind `alpha` (whose `method` is the function's name, as
# dysbiosis_score()'s and core_abundance()'s), the title of its results
# (RESULT_TITLES: "Dysbiosis Score"); else the label as it is (a vector's or
# a column's name).
alpha_metric_name <- function (label) {
  vapply(as.character(label), function (l) {
    i <- match(l, METRICS$id)
    if (!is.na(i)) return (METRICS$name[[i]])
    if (!is.na(l) && l %in% kind_fns('alpha') && !is.null(RESULT_TITLES[[l]])) return (RESULT_TITLES[[l]])
    l
  }, '', USE.NAMES = FALSE)
}


# The pairs compared for one metric: data.frame(group1, group2, effect,
# lower, upper, p), or NULL.
alpha_plot_pairs <- function (x, id, mname) {

  df <- if (id %in% c('alpha_wilcoxon', 'alpha_ttest')) x
        else attr(x, 'pairwise', exact = TRUE)
  if (!is.data.frame(df) || !nrow(df)) return (NULL)

  df <- df[df$metric == mname, , drop = FALSE]

  eff <- switch(id,
    alpha_wilcoxon = if (!is.null(df$location_shift)) df$location_shift
                     else if (!is.null(df$pseudo_median)) df$pseudo_median else df$median_diff,
    alpha_ttest    = df$diff,
    alpha_kruskal  = if (!is.null(df$z)) df$z else rep(NaN, nrow(df)),
    alpha_lm       = df$estimate,
    alpha_gam      = df$estimate )
  lo <- if (!is.null(df$ci_lower)) df$ci_lower else rep(NaN, nrow(df))
  hi <- if (!is.null(df$ci_upper)) df$ci_upper else rep(NaN, nrow(df))
  p  <- if (!is.null(df$p_adjusted)) df$p_adjusted else df$p_value

  out <- data.frame(
    group1 = as.character(df$group1),
    group2 = as.character(df$group2),
    effect = eff,
    lower  = lo,
    upper  = hi,
    p      = p,
    stringsAsFactors = FALSE )

  # alpha_lm()'s pairs at values that `at` set ("day 7"), and of slopes
  # (`trend`): not differences between the boxes, so the box plot leaves
  # them out.
  if (id %in% c('alpha_lm', 'alpha_gam')) {
    own <- c('metric', 'group1', 'group2', 'estimate', 'se', 'dof', 't', 'z',
             'ci_lower', 'ci_upper', 'cohen_d', 'p_value', 'p_adjusted')
    at  <- setdiff(names(df), own)
    if (length(at))
      out$at <- do.call(paste, c(lapply(at, function (v) paste(v, df[[v]])), sep = ', '))
    attr(out, 'trend') <- attr(x, 'trend', exact = TRUE)
  }
  out
}
