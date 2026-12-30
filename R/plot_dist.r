# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Plots of a Distance Matrix
#'
#' `plot()` of a distance matrix draws [plot_heatmap()]: one row and one
#' column per sample (or feature), each cell coloured by the distance
#' between its row's and its column's, with the samples ordered as the
#' `clust` it was made with says. That is the plot of every distance matrix
#' from [beta_div()] or any of its metric functions (such as [bray()] or
#' [unweighted_unifrac()]), and of the associations of features from
#' [vlr()], [rho_p()], [phi_s()], [sparcc()], [spiec_easi_mb()] and
#' [spiec_easi_glasso()]. A network from [spiec_easi_mb()] or
#' [spiec_easi_glasso()] that kept its StARS path also has
#' [plot_curve()], the path of its instability.
#'
#' [plot_heatmap()] also draws a `dist` object or a square symmetric matrix
#' from anywhere, such as `stats::dist()`'s.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `groups`: Sorts the samples by group: the name of a column of `data`,
#'   or a vector with one value per sample (matched by name when both are
#'   named, as for [permanova()]). Factor, character or logical groups are
#'   drawn as blocks, in the order of a factor's levels, separated by white
#'   lines and labelled with the group; numeric ones sort the samples from
#'   smallest to largest.
#' * `data`: A data frame of sample metadata, with one row per sample, when
#'   `groups` names one of its columns. Samples with a missing group (`NA`)
#'   are drawn as a group of their own: see [mieco_missing].
#' * `col`: The colour scale, from the smallest value to the largest:
#'   a gradient's name ([list_gradients()], such as `"roma"`; `"-roma"` reverses it) or colours.
#'   Defaults to [grDevices::hcl.colors()]'s `"YlOrRd"` palette, light for
#'   near and dark for far; or, for correlations such as [rho_p()] and
#'   [sparcc()] (at least from -1 to 1, with the diagonal at 1), and when
#'   some values are negative, its `"Blue-Red 3"` palette, symmetric about
#'   0.
#' * `key`: Whether to draw the colour key on the right. Default `TRUE`.
#' * `...`: Passed on to [graphics::image()], such as `main`, `sub`, or
#'   `useRaster`; and `caption`, which replaces the caption (the number of
#'   samples, and how they are sorted).
#'
#' [plot_curve()] draws the StARS path of a network from
#' [spiec_easi_mb()] or [spiec_easi_glasso()]: the instability at each
#' \eqn{\lambda} fitted (from the largest, at the left), with the cap
#' `max_instability` as a dashed line and the selected \eqn{\lambda}
#' marked. It takes only `...`.
#'
#' @details
#' **Order.** The samples are ordered by the `clust` argument of the
#' function that made `x`, kept in its `.mieco` attribute
#' (`attr(x, ".mieco")$clust`; see [mieco]):
#'
#' * Not set (`clust = NULL`, the default): the plot clusters them itself,
#'   by average linkage (UPGMA; see [mieco_clustering]), so that similar samples
#'   sit together. `x` is not changed.
#' * `"none"` (`clust = FALSE`): their order in `x`, which is the input's.
#' * A clustering method: `x` is already in that order, which is kept.
#'
#' To plot a matrix in its own order, make it with `clust = FALSE`.
#'
#' **Title.** The matrix's title (see [mieco]), the metric's display name,
#' such as `"Bray-Curtis Dissimilarity"`; or else the `method` attribute
#' that [stats::dist()] sets; `"Distances"` without either, as after
#' arithmetic on `x`.
#' With `groups`, the samples are sorted by group, keeping that order within
#' each group.
#'
#' The rows run from the first sample at the top to the last at the bottom,
#' and the columns from left to right in the same order, so the matrix is
#' symmetric about the diagonal from the top left; only the rows are
#' labelled. With more rows than the figure's height can name legibly
#' (hundreds of features), they aren't named, as the caption says: plot
#' fewer, or a taller figure. The diagonal, which a `dist` object doesn't store, is left
#' blank.
#'
#' The heatmap has one cell per pair of samples, so it needs memory for an
#' \eqn{n \times n}{n x n} matrix: subset or summarize thousands of samples
#' first. Large heatmaps are drawn as raster images, where the device can.
#'
#' A distance matrix from mieco has the class `c("mieco", "dist")` (see
#' [mieco]): `"dist"` comes after `"mieco"`, so every function for `dist`
#' objects works on it as before.
#'
#' @return `x`, invisibly.
#'
#' @seealso [mieco_plots], [plot.mieco()]
#'
#' @name dist_plots
#' @examples
#'     dm <- bray(iris[, 1:4])
#'     plot(dm)
#'
#'     # Sorted by species: three blocks along the diagonal.
#'     plot(dm, 'Species', iris)
#'
#'     # In the input's order, not clustered.
#'     plot(bray(iris[, 1:4], clust = FALSE))
#'
#'     # Clustered by Ward's method when computed: the result is reordered.
#'     dm <- bray(iris[, 1:4], clust = 'ward.D2')
#'     attr(dm, 'order')[1:6]
#'     plot_heatmap(dm, 'Species', iris)
#'
#'     # Proportionality, with negative values.
#'     plot(rho_p(ex_counts + 1))
#'
#'     # A distance matrix from anywhere.
#'     plot_heatmap(dist(iris[1:20, 1:4]))
NULL


# Draws a distance matrix: plot_heatmap(), or for a spiec_easi_*() network
# that kept its StARS path, plot_curve() (the path).
plot_mieco_dist <- function (
    x, groups = NULL, data = NULL, col = NULL, key = TRUE,
    type = c('heatmap', 'curve'), ... ) drawn_by_core()


# How the samples were ordered, for the caption, from a `clust` value: NULL
# for their own order.
dist_plot_order_name <- function (clust) {
  if (is.null(clust) || identical(clust, 'none')) return (NULL)
  if (identical(clust, 'pcoa')) return ('ordered by PCoA axis 1')
  sprintf('clustered (%s linkage)', clust)
}


# The title, the unit (samples or features) and the colour key's title of a
# distance matrix: its title (the metric's display name), the rest from its
# `method` attribute (the metric's ID, as stats::dist() also sets it).
# Without either, "Distances".
dist_plot_name <- function (x) {
  m     <- dist_metric_of(x)
  title <- plot_title(x, if (nzchar(m)) m else 'Distances')
  features <- !is.null(feature_assoc_info(m))
  list(
    title = title,
    unit  = if (features) 'features' else if (identical(m, 'nmit')) 'subjects' else 'samples',
    key   = if (features) m else if (!is.null(assembly_dist_info(m))) assembly_dist_info(m)$key else 'Distance' )
}
