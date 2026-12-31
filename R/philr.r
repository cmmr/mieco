# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# The phylogenetic isometric log-ratio transform (PhILR), written from
# Silverman et al. (2017, eLife, CC-BY) and checked against the outputs of
# the philr package (GPL-3), whose code was not read. See plans/philr.md.



#' Phylogenetic Isometric Log-Ratio Transform (PhILR)
#'
#' Silverman et al.'s PhILR coordinates: an isometric log-ratio transform
#' whose balances follow a phylogeny. Each internal node of the tree gives
#' one coordinate, the log ratio of its two child clades' (weighted)
#' geometric means, so every coordinate has an evolutionary meaning: "this
#' clade against its sister clade".
#'
#' @inheritParams documentation
#'
#' @param counts  A numeric matrix of counts or proportions (samples
#'        \eqn{\times} features, see `margin`), or an object of one of the
#'        types in **Input Types**. Its features must have names, matched to
#'        the tips of `tree`. Counts, proportions and the output of
#'        [replace_zeros()] are all accepted, with one caveat: the
#'        `'gm.counts'` part weights assume counts.
#'
#' @param tree  A `phylo` object whose tips include every feature of
#'        `counts`, or `NULL` to use the tree inside `counts` (a phyloseq,
#'        rbiom, TreeSummarizedExperiment or moxi object, or `attr(counts,
#'        'tree')`). See **The tree**.
#'
#' @param pseudocount  Added to every value before taking logs.
#'        `"auto"` (the default) adds nothing when `counts` has no zeros, else
#'        half the smallest value above zero, to two significant digits (0.5
#'        for counts), and says so (see [mieco_conditions]); `NULL` is the
#'        same. See **Pseudocount**.
#'
#' @param part_weights  The weights \eqn{p_j} of the features (philr's
#'        `part.weights`), which set the reference measure of the simplex.
#'        One of
#'
#'   * `'uniform'` (the default): all 1, the usual ilr;
#'   * `'gm.counts'`: each feature's geometric mean over the samples (of
#'     `counts + pseudocount`);
#'   * `'enorm'`: the Euclidean norm of each feature's values over the
#'     samples, after closing them to sum to 1 (so that a feature found in
#'     only a few samples gets a weight near 1, and one spread evenly over
#'     \eqn{n} samples gets \eqn{1/\sqrt{n}});
#'   * `'anorm'`: the Aitchison norm of each feature's values over the
#'     samples, \eqn{\sqrt{\sum_k (\log x_{kj} - \overline{\log x_j})^2}};
#'   * `'enorm.x.gm.counts'` and `'anorm.x.gm.counts'`: products of the two;
#'   * a vector of positive numbers, one per feature, named by feature (or
#'     in the order of the features of `counts`).
#'
#'   Names may also be written with underscores (`'gm_counts'`). The weights
#'   computed from `counts` depend on every sample, so one sample's
#'   coordinates depend on the others.
#'
#' @param ilr_weights  The weights \eqn{f_i} of the coordinates (philr's
#'        `ilr.weights`), which scale each balance. One of
#'
#'   * `'uniform'` (the default): all 1;
#'   * `'blw'`: the sum of the node's two child branch lengths;
#'   * `'blw.sqrt'`: its square root;
#'   * `'mean.descendants'`: the sum of the two child branch lengths plus,
#'     for each child, its mean distance to its tips;
#'   * a vector of non-negative numbers, one per coordinate, named by
#'     coordinate (or in the order of the coordinates).
#'
#'   For the branch-length weights, zero-length branches to tips first get
#'   the smallest positive branch length of the tree, as in philr. They need
#'   `tree` to have branch lengths.
#'
#' @return A dense numeric `matrix` of the \eqn{D - 1} coordinates, one per
#'   internal node of the tree, in the orientation of `counts` (an object's: samples in rows): samples
#'   \eqn{\times} coordinates for `margin = 1`, coordinates \eqn{\times}
#'   samples for `margin = 2`. Sample names are kept. Coordinates are named
#'   by the tree's node labels when every node has a distinct one (nodes
#'   added to resolve a polytomy at node `"X"` get `"X.1"`, `"X.2"`, ...),
#'   and otherwise `n1`, `n2`, ..., in column order. Attributes:
#'
#'   * `method`: `'philr'`.
#'   * `part_weights`: the part weights used, named by feature, in the order
#'     of the features of `counts`.
#'   * `ilr_weights`: the ILR weights used, named by coordinate.
#'   * `tree`: the tree used, as a `phylo` object (see **The tree**). Its
#'     internal nodes are numbered and labelled in column order (node
#'     \eqn{D + k} is coordinate \eqn{k}), and for each node, its first
#'     child in `tree$edge` is the numerator ("+") clade.
#'   * `pseudocount`: the pseudocount used (`0` for none).
#'
#'   These are what philr's `return.all = TRUE` gives as `p`, `ilr.weights`
#'   and (through the tree) `sbp`. Its contrast matrix `V` is not kept: it
#'   has \eqn{D (D - 1)} entries.
#'
#'   Its class is `c("mieco", "matrix", "array")` (it prints as a plain
#'   matrix), and `attr(x, ".mieco")$norm` records `"philr"` after what
#'   `counts` recorded: see [mieco_norm].
#'
#' @details
#' For a sample \eqn{x} (with the pseudocount added) and part weights
#' \eqn{p}, write \eqn{y_j = x_j / p_j}. At an internal node with clades
#' \eqn{A} (its first child, the numerator) and \eqn{B} (its second), let
#' \eqn{n_A = \sum_{j \in A} p_j} and \eqn{\log g_A = \sum_{j \in A} p_j
#' \log y_j / n_A} (and likewise for \eqn{B}). The node's coordinate is
#' \deqn{f \sqrt{\frac{n_A n_B}{n_A + n_B}}\,\left(\log g_A - \log g_B\right),}
#' with \eqn{f} its ILR weight (Silverman et al. 2017, Methods). It is
#' computed in \eqn{O(D)} per sample, by summing over each clade from the
#' tips up, without forming the \eqn{D \times (D - 1)} basis.
#'
#' With uniform weights the coordinates are an ordinary ilr: they equal
#' `ilr(counts, basis = sbp)` for the tree's sequential binary partition, and
#' `euclidean(philr(x, tree))` is `aitchison(x)` (with the same
#' pseudocount), as for any orthonormal basis. It is the weights that make
#' distances phylogenetic: [philr_distance()] uses the paper's.
#'
#' The coordinates feed straight into [pca()], [rda()], [lda()], [envfit()]
#' and [euclidean()], which take negative values with `norm = 'none'`.
#'
#' `philr(x, tree, pseudocount = c, part_weights = pw, ilr_weights = iw)`
#' equals philr 1.28.0's `philr(x, tree, part.weights = pw, ilr.weights = iw,
#' pseudocount = c)` to rounding, for every weighting and for a binary tree
#' whose tips are the features of `x`.
#'
#' @section The tree:
#' PhILR needs a rooted binary tree whose tips are the features. `tree` is
#' made one in three steps (the result is the `tree` attribute):
#'
#' 1. **Tips that aren't features of `counts` are dropped**, and so are the
#'    internal nodes left without any. Every feature must be a tip.
#' 2. **Nodes left with one child are removed**, their branch length added
#'    to their child's (a root with one child is dropped), as
#'    `ape::drop.tip()` does.
#' 3. **Polytomies are resolved, with a warning:** a node with children
#'    \eqn{c_1, \dots, c_k}, \eqn{k > 2}, keeps \eqn{c_1} and gets a new
#'    child node, joined by a zero-length branch, that holds \eqn{c_2, \dots,
#'    c_k} (and so on), as `ape::multi2di(random = FALSE)` does. An unrooted
#'    tree (three children at the root) is resolved the same way. Results
#'    then depend on the order of the children: to choose the resolution,
#'    resolve the tree first. Rooting matters most: an unrooted tree (for
#'    example from FastTree) should be rooted first, e.g. with
#'    [root_midpoint()], and gets a second warning when its root isn't at
#'    the midpoint.
#'
#' Coordinates are in the order of the internal nodes' numbers in `tree`
#' (the root first), or, when a step changed the tree, in preorder of the
#' new tree (which is also the order of `ape::multi2di()`'s and
#' `ape::drop.tip()`'s numbering). Branch lengths are needed only for the
#' branch-length ILR weights; they must be non-negative. A root edge is
#' ignored.
#'
#' **Same names in other packages**: `philr::philr()` computes the same
#' transform, with the same orientation and order. Whichever package was
#' attached last masks the other's `philr()`; write `mieco::philr()` to be
#' sure.
#'
#' @inheritSection documentation Input Types
#' @inheritSection log_ratio_pseudocount_section Pseudocount
#' @inheritSection ml_section Machine learning
#'
#' @references
#' `r mieco_refs('silverman2017', 'egozcue2016', 'yerke2024')`
#'
#' @seealso [philr_distance()], [ilr()], [aitchison()], [plot_tree()] (the
#'   balances on the tree)
#'
#' @export
#' @examples
#'     x <- philr(ex_counts, tree = ex_tree, pseudocount = 1)
#'     dim(x)
#'     x[1:3, 1:4]
#'
#'     # With uniform weights, distances are Aitchison distances
#'     all.equal(
#'       as.vector(euclidean(x)),
#'       as.vector(aitchison(ex_counts, pseudocount = 1)) )
#'
#'     # The paper's weights
#'     x <- philr(
#'       ex_counts, tree = ex_tree, pseudocount = 1,
#'       part_weights = 'enorm.x.gm.counts', ilr_weights = 'blw.sqrt' )
#'     head(attr(x, 'ilr_weights'))
#'
philr <- function (
    counts, tree = NULL, margin = 1L, pseudocount = 'auto',
    part_weights = 'uniform', ilr_weights = 'uniform', cpus = n_cpus() ) {
  native_fn('philr')
}



#' PhILR Distance
#'
#' Euclidean distances between samples' PhILR coordinates, with the weights
#' that Silverman et al. (2017) recommend: a compositional, phylogenetic
#' beta diversity.
#'
#' @inheritParams documentation
#'
#' @param counts  A numeric matrix of counts or proportions (samples
#'        \eqn{\times} features, see `margin`), or an object of one of the
#'        types in **Input Types**. Its features must have names, matched to
#'        the tips of `tree`. The part weights assume counts.
#'
#' @param tree  A `phylo` object with branch lengths, whose tips include
#'        every feature of `counts`, or `NULL` to use the tree inside
#'        `counts` (a phyloseq, rbiom, TreeSummarizedExperiment or moxi object, or
#'        `attr(counts, 'tree')`).
#'
#' @param pseudocount  Added to every value before taking logs.
#'        `"auto"` (the default) adds nothing when `counts` has no zeros, else
#'        half the smallest value above zero, to two significant digits (0.5
#'        for counts), and says so (see [mieco_conditions]); `NULL` is the
#'        same. See **Pseudocount**.
#'
#' @return A distance matrix: a mieco result of kind `dist`, of class
#'   `c("mieco", "dist")`, as every metric function returns (see
#'   [beta_div()] and [dist_plots]). Its `attr(d, ".mieco")$norm` records
#'   `"philr"` after what `counts` recorded: see [mieco_norm].
#'
#' @family Phylogenetic metrics
#' @seealso [philr()], `beta_div()`, [aitchison()], [weighted_unifrac()]
#'
#' @details
#' The distance between samples \eqn{x} and \eqn{y} is
#' \deqn{\sqrt{\sum_i \left(x^*_i - y^*_i\right)^2},}
#' where \eqn{x^*} are the [philr()] coordinates of \eqn{x} with part weights
#' `'enorm.x.gm.counts'` and ILR weights `'blw.sqrt'` (Silverman et al.
#' 2017, Methods), so that
#'
#' ```r
#' philr_distance(x, tree) ==
#'   euclidean(philr(x, tree, part_weights = 'enorm.x.gm.counts', ilr_weights = 'blw.sqrt'))
#' ```
#'
#' For other weightings, use `euclidean(philr(x, tree, ...))`. With uniform
#' weights, PhILR distances are Aitchison distances ([aitchison()]): the
#' weights are what make them phylogenetic. The part weights are computed
#' from all the samples, so adding or removing a sample changes the
#' distances between the others. `pairs` limits which distances are
#' computed, not the samples used.
#'
#' The tree is handled as [philr()] handles it: tips that aren't features
#' are dropped, and polytomies are resolved, with a warning (see
#' **The tree** in [philr()]). It needs branch lengths.
#'
#' @inheritSection documentation Input Types
#' @inheritSection log_ratio_pseudocount_section Pseudocount
#'
#' @references
#' `r mieco_refs('silverman2017')`
#'
#' @export
#' @examples
#'     philr_distance(ex_counts, tree = ex_tree, pseudocount = 1)
#'
#'     # The same, from beta_div()
#'     d <- beta_div(ex_counts, 'philr', tree = ex_tree, pseudocount = 1)
philr_distance <- function (
    counts, tree = NULL, margin = 1L, pseudocount = 'auto',
    pairs = NULL, clust = NULL, cpus = n_cpus() ) {
  native_fn('philr_distance')
}
