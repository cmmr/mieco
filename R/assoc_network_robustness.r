# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# The robustness and vulnerability of an association network, written from
# the papers cited below. The implementations (Yuan et al.'s scripts and
# ggClusterNet, unlicensed; igraph, GPL) were run for their outputs only;
# none of their source was read. See plans/network_roles.md and
# src/core/network_robustness.c.


#' Network vulnerability
#'
#' How much each feature holds an association network together: the drop
#' in the network's global efficiency when the feature is removed
#' (Gol'dshtein et al. 2004), as Yuan et al. (2021) report it for microbial
#' co-occurrence networks. The network's vulnerability is the largest drop.
#'
#' @param net  An association network from [assoc_network()].
#'
#' @param lengths  The length of a path: `'hops'` (the default), its number
#'        of edges, as Yuan et al. (2021) and ggClusterNet count it; or
#'        `'distance'`, the sum of its edges' lengths \eqn{d} (the
#'        `distance` column of `net$edges`), as [assoc_network()]'s shortest
#'        paths.
#'
#' @param cpus  How many threads to use. Results are the same for any
#'        number.
#'
#' @return A data frame, a mieco result of kind `network_vulnerability`
#'   (see [mieco]), one row per feature of `net` (in its order), with
#'   `feature` and `vulnerability` (`NA` for a feature without edges).
#'   Attributes: `method` (`"assoc_network_vulnerability"`), `efficiency`
#'   (\eqn{E}, the global efficiency of the network), `vulnerability` (the
#'   network's: the largest of the features'), and `lengths`. Its title is
#'   "Vulnerability of" the network's title.
#'
#'   `plot()` draws the most vulnerable features as a dot chart
#'   ([plot_dotchart()]; see [network_robustness_plots]).
#'
#' @details
#' Only the features with at least one edge are taken as the network, as in
#' the networks of Yuan et al. (2021) and MENAP, which hold only linked
#' features. Of those \eqn{N} nodes:
#'
#' * **Global efficiency** (Latora & Marchiori 2001):
#'   \deqn{E = \frac{1}{N(N - 1)} \sum_{i \ne j} \frac{1}{d_{ij}},}
#'   where \eqn{d_{ij}} is the length of the shortest path between \eqn{i}
#'   and \eqn{j}, and pairs with no path add 0 (igraph's
#'   `global_efficiency()` of the network without its isolated features).
#' * **Vulnerability** of node \eqn{i}: \eqn{V_i = (E - E_{-i}) / E}, where
#'   \eqn{E_{-i}} is the efficiency of the network without \eqn{i} and its
#'   edges, over its own \eqn{N - 1} nodes (as ggClusterNet's
#'   `info.centrality.vertex()`). A node whose removal splits the network
#'   has a large \eqn{V_i}; one whose removal shortens no path (by leaving
#'   fewer pairs to average over) can have \eqn{V_i < 0}.
#'
#' With `lengths = 'distance'`, an edge of length \eqn{d = 0} (\eqn{r = 1})
#' isn't used, as by [assoc_network()]'s shortest paths.
#'
#' **Size.** Each of the \eqn{N} removals runs a search from every node in
#' the removed node's component: \eqn{O(N^2 (N + E))} time for \eqn{E}
#' edges in all, split over `cpus` threads. 1,000 nodes with 5,000 edges
#' take about 10 seconds on 4 threads.
#'
#' **Differences from ggClusterNet** (2.00, `Vulnerability.micro()`): it
#' takes a phyloseq object and builds its own network; this function takes
#' any network from [assoc_network()].
#'
#' @references
#' `r mieco_refs('latora2001', 'goldshtein2004', 'yuan2021')`
#'
#' @seealso [assoc_network()], [assoc_network_robustness()].
#'
#' @export
#' @examples
#'     set.seed(1)
#'     basis <- matrix(rnorm(60 * 20), 60, 20)
#'     basis[, 2:6]   <- basis[, 2:6]   + basis[, 1]
#'     basis[, 12:15] <- basis[, 12:15] + basis[, 11]
#'     counts <- matrix(
#'       rpois(1200, exp(basis + 4)), 60, 20,
#'       dimnames = list(NULL, paste0('OTU', 1:20)) )
#'     net <- assoc_network(sparcc(counts, n_draws = 10))
#'
#'     v <- assoc_network_vulnerability(net)
#'     v
#'     plot(v)
#'
assoc_network_vulnerability <- function (net, lengths = 'hops', cpus = n_cpus()) {
  native_fn('assoc_network_vulnerability')
}


#' Network robustness
#'
#' How well an association network withstands the loss of its features:
#' features are removed at random (or the most connected ones first), and
#' after each removal the share of features that survive, the share in the
#' largest connected component, and the natural connectivity are measured,
#' as Yuan et al. (2021) and the MENAP, iNAP and ggClusterNet pipelines do.
#'
#' @param net  An association network from [assoc_network()].
#'
#' @param counts  The count table the network was estimated from, with the
#'        features' names. Each feature's **mean relative abundance** (its
#'        share of each sample's total, averaged over the samples) weights
#'        its associations. Needed when `weighted = TRUE`.
#'
#' @param removal  Which features go first: `'random'` (the default), in
#'        random order; or targeted, in a fixed order: `'degree'` or
#'        `'betweenness'` (the highest centrality in `net$nodes` first, ties
#'        in the network's order), or `'keystone'` (the keystone features,
#'        those whose Zi-Pi `role` in `net$nodes` is not peripheral, by
#'        decreasing within-module degree; then the others by decreasing
#'        degree).
#'
#' @param fractions  The shares of the features removed: numbers from 0 to
#'        1. Default `seq(0.05, 1, by = 0.05)`.
#'
#' @param n_draws  How many random orders. Default `100`, as Yuan et al.
#'        (2021). Ignored for targeted removal, which has one order.
#'
#' @param weighted  If `TRUE` (the default), a feature's associations are
#'        weighted by its partners' mean relative abundances (Yuan et al.'s
#'        `abundance.weighted = TRUE`); if `FALSE`, unweighted, and `counts`
#'        isn't needed.
#'
#' @param margin  If your samples are in the matrix's rows, set to `1L`
#'        (the default). If they are in columns, set to `2L`. Ignored when
#'        `counts` has a non-matrix class (phyloseq, rbiom, ...).
#'
#' @param natural_connectivity  Whether to compute the natural
#'        connectivity, the costly measure (see **Size**). Default `TRUE`;
#'        with `FALSE`, its columns are `NA`.
#'
#' @param seed  An integer seed for the random orders. Default `0L`.
#'
#' @param cpus  How many threads to use. Results are the same for any
#'        number.
#'
#' @return A data frame, a mieco result of kind `network_robustness` (see
#'   [mieco]), one row per value of
#'   `fractions` (in increasing order), with `fraction`, `n_removed`, and
#'   the mean and standard deviation over the draws of each measure:
#'   `surviving`, `surviving_sd`, `lcc_fraction`, `lcc_fraction_sd`,
#'   `natural_connectivity` and `natural_connectivity_sd` (standard
#'   deviations are `NA` for targeted removal).
#'
#'   Attributes: `method` (`"assoc_network_robustness"`), `removal`,
#'   `weighted` and `n_draws` (1 for targeted removal); `robustness` (the
#'   area under the surviving fraction's curve, see **Details**);
#'   `robustness_half` (the surviving fraction with half the features
#'   removed, Yuan et al.'s robustness, when `fractions` has 0.5); `draws`
#'   (a matrix of each draw's surviving fraction: one row per fraction,
#'   one column per draw). Its title is "Robustness of" the network's
#'   title.
#'
#'   `plot()` draws the three curves ([plot_curve()]; see
#'   [network_robustness_plots]).
#'
#' @details
#' Only the features with at least one edge are taken as the network, as in
#' the networks of Yuan et al. (2021) and MENAP, which hold only linked
#' features. Of those \eqn{N} nodes, \eqn{k = } `round(f * N)` (R's
#' rounding, as the references') are removed for each fraction \eqn{f}.
#'
#' * **Surviving fraction** (Montesinos-Navarro et al. 2017; Yuan et al.
#'   2021): after the removal, a remaining node \eqn{i} goes extinct when
#'   \eqn{\sum_j b_j r_{ij} \le 0}, the sum over the remaining nodes \eqn{j}
#'   linked to \eqn{i}, with \eqn{r_{ij}} the edge's association and
#'   \eqn{b_j} the mean relative abundance of \eqn{j} (or 1 when `weighted
#'   = FALSE`). So a node goes extinct when it has lost all its edges, or
#'   when its negative associations outweigh its positive ones. Extinctions
#'   don't cascade. The surviving fraction is the number of remaining nodes
#'   that don't go extinct, over \eqn{N}.
#' * **Largest component fraction**: the size of the largest connected
#'   component of the remaining nodes, over \eqn{N}.
#' * **Natural connectivity** (Wu et al. 2010) of the remaining nodes:
#'   \eqn{\ln(\frac{1}{M} \sum_i e^{\lambda_i})}, where \eqn{\lambda_i} are
#'   the \eqn{M} eigenvalues of their binary adjacency matrix (as
#'   ggClusterNet's attack curves; unlike `natural_connectivity` in
#'   [assoc_network()]'s `global`, it is neither weighted nor normalised).
#'   `NA` when no nodes remain.
#'
#' **Random removal.** Each draw takes one random order of the \eqn{N}
#' nodes, from its own random stream, and each fraction removes the first
#' \eqn{k} nodes of it. So one draw's curves are monotone, and results are
#' the same for any `cpus`.
#'
#' **Robustness index**: the area under the mean surviving fraction against
#' the fraction removed, by the trapezoidal rule over \eqn{[0, 1]}: from no
#' node removed to all removed (both computed, whether or not they are in
#' `fractions`).
#'
#' **Size.** Each draw takes \eqn{O(F (N + E))} time for \eqn{F} fractions
#' and \eqn{E} edges, and draws are split over `cpus` threads. Natural
#' connectivity adds the eigenvalues of each remaining component, dense,
#' \eqn{O(k^3)} for \eqn{k} nodes, for every fraction and draw: with the
#' defaults, a network of 1,000 nodes and 5,000 edges takes about a minute
#' on 4 threads (a second without natural connectivity), and one of 300
#' nodes a few seconds.
#'
#' **Differences from Yuan et al.'s scripts and ggClusterNet**
#' (`rand.remov.once()`, whose outputs were compared on given removals):
#'
#' * They draw each fraction's removals independently, rather than as the
#'   beginnings of one order per draw; each fraction's mean is the same in
#'   expectation.
#' * Given the whole matrix of associations, they count features without
#'   edges among the \eqn{N} nodes, where they are always extinct; here
#'   they are left out.
#' * Targeted removal follows `net$nodes` (degrees and betweenness are not
#'   recomputed as nodes are removed).
#'
#' @references
#' `r mieco_refs('montesinosnavarro2017', 'wu2010', 'yuan2021')`
#'
#' @seealso [assoc_network()], [assoc_network_vulnerability()].
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     set.seed(1)
#'     basis <- matrix(rnorm(60 * 20), 60, 20)
#'     basis[, 2:6]   <- basis[, 2:6]   + basis[, 1]
#'     basis[, 12:15] <- basis[, 12:15] - basis[, 11]
#'     counts <- matrix(
#'       rpois(1200, exp(basis + 4)), 60, 20,
#'       dimnames = list(NULL, paste0('OTU', 1:20)) )
#'     net <- assoc_network(sparcc(counts, n_draws = 10), threshold = 0.2)
#'
#'     rob <- assoc_network_robustness(net, counts, n_draws = 20)
#'     rob
#'     plot(rob)
#'
assoc_network_robustness <- function (
    net, counts = NULL, removal = 'random', fractions = seq(0.05, 1, by = 0.05),
    n_draws = 100L, weighted = TRUE, margin = 1L, natural_connectivity = TRUE,
    seed = 0L, cpus = n_cpus() ) {
  native_fn('assoc_network_robustness')
}


# The header lines of the two results' print().
network_vulnerability_label <- function (x) {
  title <- plot_title(x, 'Vulnerability')
  eff   <- attr(x, 'efficiency', exact = TRUE)
  v     <- attr(x, 'vulnerability', exact = TRUE)
  if (is.null(eff) || is.null(v) || !'vulnerability' %in% names(x)) return (title)
  top <- if (is.na(v)) 'none' else x$feature[which(x$vulnerability == v)[1]]
  c(title, sprintf(
    'Global efficiency %s; vulnerability %s (%s)',
    plot_num(eff), plot_num(v), top ))
}

network_robustness_label <- function (x) {
  title <- plot_title(x, 'Robustness')
  rob   <- attr(x, 'robustness', exact = TRUE)
  if (is.null(rob)) return (title)
  rm  <- attr(x, 'removal', exact = TRUE)
  nd  <- attr(x, 'n_draws', exact = TRUE)
  hf  <- attr(x, 'robustness_half', exact = TRUE)
  c(title, sprintf(
    '%s removal%s; robustness index %s%s',
    plot_cap(rm), if (identical(rm, 'random')) sprintf(' (%d draws)', nd) else '',
    plot_num(rob),
    if (is.null(hf)) '' else sprintf(', surviving at half removed %s', plot_num(hf)) ))
}


#' Plots of Network Robustness and Vulnerability
#'
#' `plot()` of an [assoc_network_robustness()] result draws
#' [plot_curve()]: what survives as features are removed. `plot()` of
#' an [assoc_network_vulnerability()] result draws [plot_dotchart()]:
#' the most vulnerable features, when any feature has a vulnerability (a
#' network without edges has none, and no plot).
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `which`: for robustness, which curves to draw, one or more of
#'   `'surviving'`, `'lcc_fraction'` and `'natural_connectivity'` (default
#'   all three, side by side).
#' * `n_features`: for vulnerability, how many of the most vulnerable
#'   features to draw. Default `30`.
#' * `...`: passed on to [graphics::plot()] or [graphics::dotchart()],
#'   such as `main` or `col`.
#'
#' @details
#' **Robustness**: each measure's mean over the draws against the fraction
#' of features removed, with a band of \eqn{\pm 1} standard deviation (for
#' random removal). The subtitle gives the robustness index.
#'
#' **Vulnerability**: the features' vulnerabilities, largest first, as a
#' dot chart. The subtitle gives the network's global efficiency.
#'
#' Titles are the results' (see [mieco]).
#'
#' @return `x`, invisibly.
#'
#' @seealso [assoc_network_robustness()], [assoc_network_vulnerability()],
#'   [mieco_plots]
#'
#' @name network_robustness_plots
#' @examples
#'     set.seed(1)
#'     basis <- matrix(rnorm(60 * 20), 60, 20)
#'     basis[, 2:6] <- basis[, 2:6] + basis[, 1]
#'     counts <- matrix(rpois(1200, exp(basis + 4)), 60, 20,
#'                      dimnames = list(NULL, paste0('OTU', 1:20)))
#'     net <- assoc_network(sparcc(counts, n_draws = 10), threshold = 0.2)
#'     plot(assoc_network_robustness(net, counts, n_draws = 20))
#'     plot(assoc_network_vulnerability(net))
#'
NULL


# Draws an assoc_network_robustness() result (see ?network_robustness_plots).
plot_mieco_network_robustness <- function (
    x, which = c('surviving', 'lcc_fraction', 'natural_connectivity'), ... ) drawn_by_core()


# Draws an assoc_network_vulnerability() result (see
# ?network_robustness_plots).
plot_mieco_network_vulnerability <- function (x, n_features = 30, ...) {

  args <- list(...)
  if (!is.numeric(n_features) || length(n_features) != 1L || is.na(n_features) || n_features < 1)
    stop_input('`n_features` must be at least 1.', arg = 'n_features')

  df <- as.data.frame(unclass(x))
  df <- df[!is.na(df$vulnerability), , drop = FALSE]
  df <- df[order(-df$vulnerability, seq_len(nrow(df))), , drop = FALSE]
  df <- df[seq_len(min(nrow(df), n_features)), , drop = FALSE]
  if (nrow(df) == 0L) stop_input('No feature has a vulnerability: the network has no edges.')

  v <- rev(df$vulnerability)
  names(v) <- rev(df$feature)
  plot_do(graphics::dotchart, c(plot_dot_args(args), args[intersect('sub', names(args))]), list(
    x = v, pch = 19, color = PLOT_HIGHLIGHT, xlab = 'Vulnerability',
    main = plot_title(x, 'Vulnerability'),
    sub  = sprintf('Global efficiency %s', plot_num(attr(x, 'efficiency', exact = TRUE))) ))
  invisible(x)
}
