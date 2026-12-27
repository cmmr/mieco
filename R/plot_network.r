# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Plots of Association Networks
#'
#' `plot()` of an [assoc_network()] result draws [plot_network()], the
#' network on a circular layout. When the network has roles (it was made
#' with `clusters = "greedy"`), [plot_scatter()] is also available: the
#' Zi-Pi plot of the nodes' roles, each feature at its participation
#' coefficient and within-module degree z-score. `plot()` of an
#' [assoc_network_compare()] result draws [plot_network()] of the two
#' networks side by side, and of an [assoc_network_diff()] result
#' [plot_network()] of the significant differential associations.
#'
#' @section Arguments:
#' Given to `plot()` or to [plot_network()] or [plot_scatter()], after `x`:
#'
#' * `layout`: where to put the nodes: `NULL` (the default) for the
#'   circular layout described below, or a matrix with two columns (x and
#'   y) and one row per feature, with the features' names as row names.
#'   Not used by [plot_scatter()].
#' * `isolated`: whether to draw the features that have no edges. Default
#'   `FALSE`: the caption says how many were left out (all are drawn when
#'   there are no edges at all). Not used by [plot_scatter()].
#' * `curved`: whether to draw edges as curves bowed toward the centre,
#'   rather than straight lines. Default `FALSE`. Not used by
#'   [plot_scatter()].
#' * `labels`: whether to label the nodes with the features' names.
#'   Default `TRUE`.
#' * `legend`: where to put the legend, outside the plot: `"right"` (the default) or `"bottom"`, or `NULL` (or `FALSE`) for none.
#' * `...`: passed on to [graphics::plot()], such as `main` or `sub`.
#'
#' @details
#' **Layout.** The nodes go clockwise from 12 o'clock, grouped by cluster
#' (the largest clusters first) and, within a cluster, by decreasing
#' degree; features without edges come last. For [assoc_network_compare()]
#' both networks are drawn on `x`'s layout; for [assoc_network_diff()] the
#' features are in `x`'s input order.
#'
#' **Styling.** Nodes are coloured by cluster (grey for cluster 0) and sized by the first of the centralities that defined the hubs
#' (`hubs` in [assoc_network()]); hubs have a black border and a bold
#' label. Edges are red for positive and blue for negative associations
#' (from near the ends of [grDevices::hcl.colors()]'s "Blue-Red 3"
#' palette), with
#' widths proportional to \eqn{|r|}. For [assoc_network_diff()], an edge is
#' red when the association is larger in `x` and blue when it is larger in
#' `y`, and its width is proportional to \eqn{|z|}.
#'
#' **Roles** ([plot_scatter()]). Each feature with edges is a point at its
#' participation coefficient (Pi, on x) and within-module degree z-score
#' (Zi, on y), coloured by its role, with dashed lines at the network's
#' `role_cutoffs` dividing the four roles (Olesen et al. 2007), as in
#' MENAP's and ggClusterNet's Zi-Pi plots. Every feature that isn't a
#' peripheral is labelled. The title is the network's with " (Zi-Pi
#' roles)" added; the subtitle counts each role. A network made with
#' `clusters = 'none'` has no roles, and doesn't list this plot.
#'
#' The title is the result's (see [mieco]); the subtitle gives the number
#' of edges, and the caption the cutoff. The two panels of a comparison
#' are titled with the `groups` it was given (or "x" and "y"), under the
#' comparison's title.
#'
#' @return `x`, invisibly.
#'
#' @seealso [assoc_network()], [assoc_network_compare()],
#'   [assoc_network_diff()], [mieco_plots]
#'
#' @name network_plots
#' @examples
#'     set.seed(1)
#'     basis <- matrix(rnorm(60 * 20), 60, 20)
#'     basis[, 2:5] <- basis[, 2:5] + basis[, 1]
#'     counts <- matrix(rpois(1200, exp(basis + 4)), 60, 20,
#'                      dimnames = list(NULL, paste0('OTU', 1:20)))
#'     net <- assoc_network(sparcc(counts, n_draws = 10))
#'     plot(net)
#'     plot(net, curved = TRUE, isolated = TRUE)
#'     plot_scatter(net)
#'
NULL


# Draws an assoc_network() result (see ?network_plots): the network, or
# its Zi-Pi roles.
plot_mieco_network <- function (
    x, type = c('network', 'scatter'), layout = NULL, isolated = FALSE,
    curved = FALSE, labels = TRUE, legend = 'right', ... ) drawn_by_core()


# Draws an assoc_network_compare() result: the two networks side by side.
plot_mieco_network_compare <- function (
    x, layout = NULL, isolated = FALSE, curved = FALSE, labels = TRUE,
    legend = 'right', ... ) drawn_by_core()


# Draws an assoc_network_diff() result: its significant pairs as a network.
plot_mieco_network_diff <- function (
    x, layout = NULL, isolated = FALSE, curved = FALSE, labels = TRUE,
    legend = 'right', ... ) drawn_by_core()
