# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Plots of a Permutation Test
#'
#' `plot()` of a permutation test result draws [plot_null()], the
#' permutation distribution of its statistic with the observed value marked:
#' for [permanova()], [anosim()], [mantel()], [mantel_partial()],
#' [moran_i()], [dist_test()] and [nodf_test()]. Some tests have other plots:
#'
#' * [mrpp()] and [permdisp()]: [plot_bar()] by default, a bar for each
#'   group; [plot_null()] is also available.
#' * [procrustes_test()]: [plot_scatter()] by default, the Procrustes fit
#'   drawn as an ordination; [plot_null()] is also available.
#' * [mirkat()]: [plot_bar()], a bar for each distance matrix, and
#'   [plot_null()]. The default is [plot_null()] for one distance matrix
#'   tested by permutation, else [plot_bar()].
#'
#' [plot_null()] needs a test run with `permutations` above 0: a test run
#' without lists only its other plots (in `attr(x, ".mieco")$plots`, see
#' [mieco]). Nothing is recomputed: the plots are made from the stored
#' results.
#'
#' A result made with `split` ([mieco_split]) has [plot_dotchart()] by
#' default: see **Split results**.
#'
#' @section Split results:
#' [plot_dotchart()] of a distance test, [procrustes_test()] or [coinertia()]
#' made with `split` draws a row per level: a dot at its effect size, filled when its p-value (adjusted over the
#' levels, unless `split_adjust = "level"`) is at most 0.05; behind it, in
#' grey, the range of 95% of its permutations, those that a test at 5% doesn't
#' reject; and at the right the level's number of samples and its p-value. A
#' level that couldn't be tested has the reason in place of the dot. The
#' effect size is \eqn{R^2} for [permanova()], ANOSIM's \eqn{R}, MRPP's
#' \eqn{A}, the Mantel correlation, the Procrustes \eqn{r}, the RV coefficient,
#' and PERMDISP's \eqn{F}; [mirkat()], whose
#' statistic has no scale to compare levels by, shows \eqn{-\log_{10}} of the
#' p-value. It takes `panels` (which levels to draw), `max_panels` (at most
#' how many; default 50), and [graphics::plot.default()]'s arguments, `col`,
#' `pch` and `cex` for the dots.
#'
#' [plot_null()] and [plot_bar()] draw a panel per level.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `groups`, `data`, `axes`, `legend`, `col`, `pch`, `ellipses`,
#'   `conf_level`, `hulls`, `spiders`, `fill`: As for an ordination (see
#'   [ord_plots]), for [plot_scatter()] of [procrustes_test()].
#' * `target`: Whether to draw an arrow from each sample to its place in
#'   the target ordination, for [plot_scatter()] of [procrustes_test()].
#'   Default: `TRUE`.
#' * `...`: passed on to the plotting function: [graphics::hist()] for
#'   [plot_null()], [graphics::barplot()] for [plot_bar()], and the
#'   ordination plot (see [ord_plots]) for [plot_scatter()]. Such as
#'   `main`, `sub`, `xlab`, `col` or `breaks`; they replace the defaults
#'   made from `x`.
#'
#' @details
#' The title is the test's title (see [mieco]): its name, and the metric of
#' the distances it tested, as printed. The subtitle is its statistic,
#' p-value and standardized effect size \eqn{z}, as printed; for
#' [plot_null()], the caption gives the number of permutations and how they
#' were made.
#'
#' * [plot_null()]: a histogram of the statistic in each permutation (the
#'   `f_perm`, `r_perm` or `delta_perm` attribute), with a line at the
#'   observed statistic. The p-value is the proportion of permutations, with
#'   the observed one, at least as extreme as the observed statistic. For
#'   [mirkat()], the permuted `Q` (one distance matrix) or the permuted
#'   smallest p-values (the permutation omnibus test, `min_p_perm`).
#' * [plot_bar()] for [mrpp()]: the mean within-group distance of each
#'   group (`class_delta`), with lines at the observed \eqn{\delta} (their
#'   weighted mean) and the \eqn{\delta} expected by chance
#'   (`expected_delta`, the mean of all distances).
#' * [plot_bar()] for [permdisp()]: each group's mean distance to its
#'   centroid or median (`dispersions`).
#' * [plot_scatter()] for [procrustes_test()]: the symmetric Procrustes
#'   rotation it tested (its `procrustes` field), with an arrow from each
#'   sample to the target ordination.
#' * [plot_bar()] for [mirkat()]: \eqn{-\log_{10}} of each distance
#'   matrix's p-value (its `kernels` table), with a dashed line at p = 0.05
#'   and, for several, a line at the omnibus p-value.
#'
#' @return `x`, invisibly.
#'
#' @seealso [mieco_plots], [plot.mieco()]
#'
#' @name test_plots
#' @examples
#'     dm <- bray(iris[, 1:4])
#'
#'     # The pseudo-F of each permutation, and the observed F.
#'     res <- permanova(dm, 'Species', iris, permutations = 199)
#'     plot(res)
#'
#'     # MRPP: each species' mean within-group distance.
#'     res <- mrpp(dm, 'Species', iris, permutations = 199)
#'     plot(res)
#'     plot(res, type = 'null')
#'
#'     # PERMDISP: the dispersion of each species.
#'     plot_bar(permdisp(dm, 'Species', iris, permutations = 199))
#'
#'     # A test in each half of the samples: a row for each.
#'     plot(permanova(dm, 'Species', iris, permutations = 199, split = rep(c('odd', 'even'), 75)))
#'
#'     # PROTEST: the Procrustes fit of two ordinations.
#'     res <- procrustes_test(pcoa(dm, n_axes = 2), pca(iris[, 1:4], n_axes = 2))
#'     plot(res)
NULL


# Draws a test whose only plot is "null" (permanova(), anosim(), mantel(),
# moran_i(), dist_test()).
plot_mieco_test <- function (x, ...) drawn_by_core()


# Draws an mrpp() result: plot_bar() or plot_null().
plot_mieco_mrpp <- function (x, type = c('bar', 'null'), ...) drawn_by_core()


# Draws a permdisp() result: plot_bar() or plot_null().
plot_mieco_permdisp <- function (x, type = c('bar', 'null'), ...) drawn_by_core()


plot_mieco_procrustes_test <- function (
    x, type = c('scatter', 'null'), groups = NULL, data = NULL, axes = c(1, 2),
    target = TRUE, legend = 'right', col = NULL, pch = NULL, ellipses = 'none',
    conf_level = 0.95, hulls = FALSE, spiders = FALSE, fill = 0, ... ) drawn_by_core()


# Checks `type` against `choices`; returns it.
test_plot_type <- function (type, choices) {
  if (identical(type, choices)) return (choices[[1]])
  if (!is.character(type) || length(type) != 1 || !type %in% choices)
    stop_input('`type` must be ', paste0('"', choices, '"', collapse = ' or '), '.', arg = 'type')
  type
}
