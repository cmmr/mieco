# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Comparing two association networks, as NetCoMi's netCompare() does,
# written from the papers cited and NetCoMi's documentation and outputs
# (no NetCoMi or igraph source was read). See plans/assoc_network.md.



#' Compare Two Association Networks
#'
#' Compares two groups' association networks made by [assoc_network()]:
#' the differences in each feature's centralities and in the networks'
#' global properties, how much their most central features and hubs
#' overlap (Jaccard index), and how similar their clusterings are (adjusted
#' Rand index), as NetCoMi's `netCompare()` does. Given the count table
#' and the groups, it also tests the differences by permuting the samples'
#' groups.
#'
#'
#' @param x,y  Two networks from [assoc_network()] over the same features
#'        (matched by name): `x` of the first group, `y` of the second.
#'
#' @param quantile  The "most central" features of a network are those
#'        above this quantile of a centrality (type 7, see
#'        [stats::quantile()]), over all the features. Default `0.75`, as
#'        NetCoMi's `jaccQuant`.
#'
#' @param permutations  How many permutations for the tests: of the
#'        features' cluster labels, for the adjusted Rand index; and, with
#'        `counts` and `groups`, of the samples' groups. Default `999L`.
#'        `0L` for no tests.
#'
#' @param counts  The count table both networks were estimated from (all
#'        samples of both groups), or `NULL` (the default) for no
#'        group-permutation tests. Any of the objects listed under **Input
#'        Types**; with `margin = 2` (features as rows), give `margin` in
#'        `assoc_args`.
#'
#' @param groups  Each sample's group, two different values (or the name of
#'        a column of `data`). `x` was made from the samples of the first
#'        group (the first level of a factor, else the first in sorted
#'        order), `y` from those of the second.
#'
#' @param data  A data frame with the samples' metadata, when `groups` is a
#'        column name.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param assoc_args  A list of the arguments that made the associations of
#'        `x` and `y` (besides `counts`), for [feature_assoc()] with the
#'        networks' method: e.g. `list(n_draws = 20)` for [sparcc()]. The
#'        same arguments must be given again, as results don't record them.
#'
#' @param network_args  A list of the arguments that made `x` and `y` with
#'        [assoc_network()] (besides `x`), e.g. `list(threshold = 0.4)`.
#'
#' @param seed  An integer seed for the random permutations, and for the
#'        seeds of each permutation's association runs. The same `seed`
#'        gives the same results, for any number of `cpus`.
#'
#' @param cpus  How many threads to use, for the association runs and the
#'        networks' shortest paths. Results are the same for any number.
#'
#' @param p_adjust  How to adjust the centralities' permutation p-values
#'        for testing every feature: one of [stats::p.adjust.methods].
#'        Default `'BH'`.
#'
#' @return A list, a mieco result of kind `network_compare` (see [mieco]):
#'
#'   * `nodes`: a data frame, one row per feature and centrality, with
#'     `feature`, `centrality` (`"degree"`, `"betweenness"`, `"closeness"`
#'     or `"eigenvector"`), `x`, `y`, `difference` (`x - y`), and, with the
#'     group-permutation test, `p_value` and `p_adjusted` (over the
#'     features, for each centrality).
#'   * `global`: a data frame, one row per global property of
#'     [assoc_network()], with `property`, `x`, `y`, `difference` and,
#'     with the group-permutation test, `p_value`.
#'   * `jaccard`: a data frame, one row per set (`"degree"`,
#'     `"betweenness"`, `"closeness"`, `"eigenvector"`: the most central
#'     features; `"hubs"`), with `jaccard` (the Jaccard index of the two
#'     networks' sets), and `p_less` and `p_greater`, the probabilities of
#'     a Jaccard index at most and at least as large by chance (see
#'     **Details**).
#'   * `ari`: the adjusted Rand index of the two clusterings, `value`, and
#'     its permutation `p_value`.
#'   * `clusters`: a data frame, one row per feature, with `feature`,
#'     `cluster_x`, `cluster_y`, `hub_x` and `hub_y`: each network's
#'     clusters and hubs.
#'   * `edges_x`, `edges_y`: the two networks' `edges`, which `plot()`
#'     draws with [plot_network()] (see [network_plots]).
#'
#'   Attributes: `method`, `quantile`, `permutations`, and `groups` (the
#'   two group names, when given). Its title is "Comparison of" the title
#'   of `x`. Its history (see [mieco]) continues that of `x`, with that of
#'   `y` under the step's `inputs`.
#'
#' @details
#'
#' **Most central features.** Those above the `quantile` quantile of a
#' centrality over all the features (0 outside the largest connected
#' component), as for hubs in [assoc_network()].
#'
#' **Jaccard index.** For two sets \eqn{A} and \eqn{B} of features, \eqn{J
#' = |A \cap B| / |A \cup B|} (0 when both are empty). `p_less` and
#' `p_greater` are \eqn{P(J \le j)} and \eqn{P(J \ge j)} under Real &
#' Vargas's (1996) model, as NetCoMi computes them: each of the \eqn{n =
#' |A \cup B|} features is in both sets with probability 1/3, so
#' \eqn{|A \cap B|} is Binomial(\eqn{n}, 1/3). (This depends only on the
#' union, not on how many features there are.)
#'
#' **Adjusted Rand index** (Hubert & Arabie 1985) of the two networks'
#' `cluster` columns as they are, so cluster 0 (features alone in their
#' cluster) is one cluster, as in NetCoMi. Its p-value tests the null
#' hypothesis ARI = 0: the cluster labels of `y` are permuted over the
#' features `permutations` times, and \eqn{p = (1 + \#\{|ARI_b| \ge
#' |ARI|\}) / (B + 1)}. This is two-sided, as NetCoMi's p-values are
#' (its documentation describes a one-sided test; its outputs, compared
#' over 20,000 permutations, are two-sided); NetCoMi adds no 1 to the
#' counts.
#'
#' **Group-permutation tests** (with `counts` and `groups`). Each
#' permutation shuffles the samples' groups, keeping the groups' sizes,
#' re-estimates both groups' associations with [feature_assoc()] (with
#' `assoc_args`) and rebuilds both networks with [assoc_network()] (with
#' `network_args`). A difference's p-value is the proportion of the
#' permutations, counting the observed one, with an absolute difference at
#' least as large. This runs the association method \eqn{2B} times: with
#' [sparcc()], lower its `n_draws` in `assoc_args`, or `permutations`.
#' Permutation \eqn{b}'s association runs get their own `seed`, drawn from
#' (`seed`, \eqn{b}), replacing any `seed` in `assoc_args`.
#'
#' **Names in NetCoMi.** `quantile` is `jaccQuant`, `permutations` is
#' `nPermRand` and `nPerm` (with `permTest = TRUE`), and `p_adjust` is
#' `adjust`. NetCoMi's results `jaccDeg`, `jaccBetw`, `jaccClose`,
#' `jaccEigen`, `jaccHub` and `randInd` are `jaccard` and `ari` here.
#'
#' **Differences from NetCoMi:** p-values are adjusted with
#' [stats::p.adjust()] only (NetCoMi's default is "adaptBH"); the ARI test's
#' p-value counts the observed value; the permutations come from mieco's
#' own generator, so they match NetCoMi's in distribution only; no graphlet
#' distance; no comparison of the LCCs alone.
#'
#' @inheritSection documentation Input Types
#'
#' @references
#' `r mieco_refs('peschel2021', 'hubert1985', 'real1996')`
#'
#' @seealso [assoc_network()], [assoc_network_diff()], [feature_assoc()].
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # Two groups of 60 samples of 15 taxa
#'     set.seed(1)
#'     make <- function (linked) {
#'       basis <- matrix(rnorm(60 * 15), 60, 15)
#'       basis[, linked] <- basis[, linked] + basis[, linked[1]]
#'       matrix(rpois(900, exp(basis + 4)), 60, 15)
#'     }
#'     counts <- rbind(make(1:5), make(6:10))
#'     colnames(counts) <- paste0('OTU', 1:15)
#'     groups <- rep(c('a', 'b'), each = 60)
#'
#'     nx <- assoc_network(sparcc(counts[groups == 'a', ], n_draws = 10))
#'     ny <- assoc_network(sparcc(counts[groups == 'b', ], n_draws = 10))
#'     cmp <- assoc_network_compare(nx, ny)
#'     cmp$jaccard
#'     cmp$ari
#'     plot(cmp)
#'
#'     # Group-permutation tests (slow: 2 x 19 SparCC runs)
#'     cmp <- assoc_network_compare(
#'       nx, ny, permutations = 19, counts = counts, groups = groups,
#'       assoc_args = list(n_draws = 10) )
#'     cmp$global
#'
assoc_network_compare <- function (
    x, y, quantile = 0.75, permutations = 999L,
    counts = NULL, groups = NULL, data = NULL,
    assoc_args = list(), network_args = list(),
    p_adjust = 'BH', seed = 0L, cpus = n_cpus() ) {
  native_fn('assoc_network_compare')
}



print_mieco_network_compare <- function (x, ...) {

  cat(plot_title(x, 'Comparison of Association Networks'), '\n', sep = '')
  grp <- attr(x, 'groups', exact = TRUE)
  if (!is.null(grp)) cat('Groups: ', grp[[1]], ' (x) vs ', grp[[2]], ' (y)\n', sep = '')

  cat(sprintf(
    'Adjusted Rand index of the clusterings: %s (p = %s)\n',
    plot_num(x$ari[['value']]), plot_p(x$ari[['p_value']]) ))

  cat('Jaccard index of the most central features (above the ',
      format(attr(x, 'quantile', exact = TRUE)), ' quantile) and of hubs:\n', sep = '')
  j <- x$jaccard
  for (i in seq_len(nrow(j)))
    cat(sprintf(
      '  %-12s %s  (P(J <= j) = %s, P(J >= j) = %s)\n', j$set[[i]],
      plot_num(j$jaccard[[i]]), plot_p(j$p_less[[i]]), plot_p(j$p_greater[[i]]) ))

  cat('Global properties (x, y, difference', if (!is.null(x$global$p_value)) ', p-value', '):\n', sep = '')
  gl <- x$global
  for (i in seq_len(nrow(gl)))
    cat(sprintf(
      '  %-23s %10s %10s %10s%s\n', gl$property[[i]], plot_num(gl$x[[i]]),
      plot_num(gl$y[[i]]), plot_num(gl$difference[[i]]),
      if (is.null(gl$p_value)) '' else paste0('  ', plot_p(gl$p_value[[i]])) ))
  invisible(x)
}
