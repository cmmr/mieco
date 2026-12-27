# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Plot of a Variation Partitioning
#'
#' `plot()` of a [varpart()] result draws [plot_venn()]: a Venn diagram
#' with a circle (or, for four sets, an ellipse) for each set of variables,
#' the adjusted \eqn{R^2} of each fraction in its region, and that of the
#' residuals below.
#'
#' @section Arguments:
#' Given to `plot()` or to [plot_venn()], after `x`:
#'
#' * `digits`: The number of decimal places of the fractions. Default `2`.
#' * `col`: The sets' colours, one per set. Defaults to
#'   the Okabe-Ito palette (see [mieco_plots]).
#' * `layout`: `"fixed"` (the default) draws the same diagram whatever
#'   the values, with every region about the same size; `"proportional"`
#'   sizes the regions to their fractions, as nearly as `shape` allows
#'   (an area-proportional Euler diagram: see *Areas in
#'   proportion* in [shared_features_plots]).
#' * `shape`: for `layout = "proportional"`: `"circle"` (the default) or
#'   `"ellipse"`, which fits more closely, and often exactly for three sets,
#'   but whose sizes are harder to judge by eye.
#' * `loss`: for `layout = "proportional"`: what the fit makes as small as
#'   it can, between the regions' areas and their values.
#'   `"sum_squared"` (the default): the sum of the squared differences, which
#'   the largest regions decide. `"sum_absolute"`: of the absolute
#'   differences. `"sum_squared_region_error"` and
#'   `"sum_absolute_region_error"`: the same, of shares of the total.
#'   `"stress"`: the sum of squares left by the best scaling of the values.
#'   `"log_sum_absolute"`: the absolute differences of the logarithms (of 1
#'   more), which counts small regions for more.
#' * `...`: Passed on to [graphics::plot.default()], such as `main`, `sub`
#'   or `cex`; and `caption`, which replaces the caption (what the
#'   fractions are, and the number of samples).
#'
#' @details
#' By default the regions are all the same size, whatever their fractions:
#' their values are written in them, not drawn to scale. Fractions shared by several sets
#' can be negative, when the sets explain more together than the sum of what
#' they explain apart. The fractions are the `adj_r_squared` column of `x`,
#' and its row names (`[a]`, `[b]`, ...) follow the regions as in
#' `vegan::showvarparts()`: `[a]` is the first set's own fraction, `[b]` the
#' second's, and so on.
#'
#' With `layout = "proportional"`, the area of each region is in proportion to
#' its fraction. A negative fraction can't have an area: it is taken as 0,
#' and named in the caption with its value. So is a set that has no fraction
#' above 0, which has no shape. The residuals are not drawn: their
#' value is in the corner, as in the fixed layout.
#'
#' @return `x`, invisibly; or, with `layout = "proportional"`, the data frame of
#'   the regions that [shared_features_plots] describes, whose `size` is the
#'   fraction.
#'
#' @seealso [varpart()], [mieco_plots]
#'
#' @name varpart_plots
#' @examples
#'     vp <- varpart(
#'       iris[, 3:4], species = ~ Species, sepal = ~ Sepal.Length + Sepal.Width,
#'       data = iris, norm = 'hellinger' )
#'     plot(vp)
#'
#'     vp <- varpart(
#'       iris[, 3:4], species = ~ Species, length = ~ Sepal.Length,
#'       width = ~ Sepal.Width, data = iris, norm = 'hellinger' )
#'     plot_venn(vp, digits = 3)
#'
#'     # Areas in proportion to the fractions.
#'     plot_venn(vp, layout = 'proportional')
NULL


# Draws a varpart() result: plot_venn() (?varpart_plots).
plot_mieco_varpart <- function (
    x, digits = 2L, col = NULL, layout = c('fixed', 'proportional'),
    shape = c('circle', 'ellipse'), loss = c(
      'sum_squared', 'sum_absolute', 'sum_squared_region_error',
      'sum_absolute_region_error', 'stress', 'log_sum_absolute' ), ... ) drawn_by_core()
