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
#'     # PROTEST: the Procrustes fit of two ordinations.
#'     res <- procrustes_test(pcoa(dm, n_axes = 2), pca(iris[, 1:4], n_axes = 2))
#'     plot(res)
NULL


# Draws a test whose only plot is "null" (permanova(), anosim(), mantel(),
# moran_i(), dist_test()).
plot_mieco_test <- function (x, ...) {
  test_plot_null(x, ...)
}


# Draws an mrpp() result: plot_bar() or plot_null().
plot_mieco_mrpp <- function (x, type = c('bar', 'null'), ...) {

  type <- test_plot_type(type, c('bar', 'null'))
  if (type == 'null') return (test_plot_null(x, ...))

  d    <- x$class_delta
  exp_ <- x$expected_delta
  obs  <- x$statistic[[1]]
  top  <- max(d, exp_, obs, na.rm = TRUE)

  plot_do(
    graphics::barplot, c(list(d), list(...)),
    list(
      main = test_title(x), sub = test_subtitle(x),
      ylab = 'Mean within-group distance', col = 'grey85',
      ylim = c(0, 1.5 * top), las = 1 ),
    legend = plot_legend_spec(
      'right', c('Observed delta', 'Expected delta'),
      col = c(PLOT_HIGHLIGHT, 'black'), lty = c(1, 2), lwd = 2 ))

  graphics::abline(h = obs, col = PLOT_HIGHLIGHT, lwd = 2)
  graphics::abline(h = exp_, lty = 2, lwd = 2)

  invisible(x)
}


# Draws a permdisp() result: plot_bar() or plot_null().
plot_mieco_permdisp <- function (x, type = c('bar', 'null'), ...) {

  type <- test_plot_type(type, c('bar', 'null'))
  if (type == 'null') return (test_plot_null(x, ...))

  d <- x$dispersions

  plot_do(
    graphics::barplot, c(list(d), list(...)),
    list(
      main = test_title(x), sub = test_subtitle(x),
      ylab = sprintf('Mean distance to group %s', if (identical(x$type, 'median')) 'median' else 'centroid'),
      col = 'grey85', ylim = c(0, 1.1 * max(d, na.rm = TRUE)), las = 1 ))

  invisible(x)
}


# Draws a procrustes_test() result: plot_scatter() (its rotation, drawn as
# an ordination, with that plot's arguments) or plot_null().
plot_mieco_procrustes_test <- function (
    x, type = c('scatter', 'null'), groups = NULL, data = NULL, axes = c(1, 2),
    target = TRUE, legend = 'right', col = NULL, pch = NULL, ellipses = 'none',
    conf_level = 0.95, hulls = FALSE, spiders = FALSE, fill = 0, ... ) {

  type <- test_plot_type(type, c('scatter', 'null'))
  if (type == 'null') return (do.call(test_plot_null, c(list(x), null_plot_args(col, axes), list(...))))

  # The defaults, which the user's own `main` and `sub` replace. (Given to
  # plot_route() itself, so that the margins are sized for them.)
  args <- utils::modifyList(list(main = test_title(x), sub = test_subtitle(x)), list(...))
  do.call(plot_route, c(
    list(
      'scatter', x$procrustes, groups = groups, data = data, axes = axes, target = target,
      legend = legend, col = col, pch = pch, ellipses = ellipses, conf_level = conf_level,
      hulls = hulls, spiders = spiders, fill = fill ),
    args ))

  invisible(x)
}


# hist()'s own `col` and `axes`, for plot_null() of a result whose drawing
# function has arguments of those names for its other plot.
null_plot_args <- function (col, axes) {
  c(if (!is.null(col)) list(col = col), if (is.logical(axes)) list(axes = axes))
}



# Checks `type` against `choices`; returns it.
test_plot_type <- function (type, choices) {
  if (identical(type, choices)) return (choices[[1]])
  if (!is.character(type) || length(type) != 1 || !type %in% choices)
    stop_input('`type` must be ', paste0('"', choices, '"', collapse = ' or '), '.', arg = 'type')
  type
}


# The test's title (?mieco): "... (PERMANOVA) of Bray-Curtis
# Dissimilarity".
test_title <- function (x) {
  kind <- mieco_kind(x)
  plot_title(x, if (length(kind)) kind[[1]] else 'Permutation test')
}


# "F = 533, p = 0.005, z = 551", as print_mieco_test() gives it.
test_subtitle <- function (x) {
  s <- sprintf('%s = %s', names(x$statistic), plot_num(x$statistic))
  if (isTRUE(x$n_perm > 0) || !is.na(x$p_value)) {
    pv <- plot_p(x$p_value)
    s  <- sprintf('%s, p %s', s, if (startsWith(pv, '<')) pv else paste('=', pv))
  }
  if (isTRUE(x$n_perm > 0))
    s <- sprintf('%s, z = %s', s, plot_num(x$z))
  s
}


# A histogram of the permuted statistics, with a line at the observed one.
test_plot_null <- function (x, ...) {

  stat <- x$statistic
  nm   <- names(stat)
  perm <- attr(x, paste0(tolower(nm), '_perm'), exact = TRUE)
  perm <- perm[is.finite(perm)]

  if (length(perm) == 0)
    stop_input(
      'There are no permutations to plot: run the test with `permutations` ',
      'above 0.' )

  obs  <- stat[[1]]
  args <- list(...)

  # The x axis spans the histogram's breaks, and the observed statistic.
  brk  <- graphics::hist(perm, breaks = plot_arg(args, 'breaks', 'Sturges'), plot = FALSE)$breaks

  plot_do(
    graphics::hist, c(list(perm), args),
    list(
      main = test_title(x), sub = test_subtitle(x),
      xlab = nm,
      caption = sprintf('%d permutations, %s', x$n_perm, x$permutation),
      xlim = range(brk, if (is.finite(obs)) obs),
      col = 'grey85', border = 'grey45', las = 1 ))

  if (is.finite(obs)) {
    graphics::abline(v = obs, col = PLOT_HIGHLIGHT, lwd = 2)
    graphics::mtext('observed', side = 3, at = obs, line = 0.1, col = PLOT_HIGHLIGHT, cex = 0.8)
  }

  invisible(x)
}
