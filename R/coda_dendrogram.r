# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# The CoDa-dendrogram, written from Egozcue & Pawlowsky-Glahn (2005) and
# Pawlowsky-Glahn & Egozcue (2011, open access), and checked against the
# outputs of compositions::CoDaDendrogram() (GPL >= 2), whose code was not
# read. See plans/coda_dendrogram.md.


#' CoDa-Dendrogram
#'
#' Draws the balances of a sequential binary partition of the features as a
#' dendrogram (Egozcue & Pawlowsky-Glahn 2005; Pawlowsky-Glahn & Egozcue
#' 2011). For each balance it shows where the partition splits the features,
#' the balance's mean, its variance, and optionally box plots of its
#' distribution, for all samples or for several groups at once.
#'
#' The plot is drawn at once, and a table of the balances is returned
#' invisibly.
#'
#' @inheritParams documentation
#'
#' @param counts  A count table (samples \eqn{\times} features, see
#'        `margin`), or proportions, or an object of one of the types in
#'        **Input Types**. Counts, proportions and the output of
#'        [replace_zeros()] are all accepted.
#'
#' @param basis  The partition, as a sequential binary partition: a
#'        \eqn{(D - 1) \times D} matrix of `1`, `-1` and `0`, one row per
#'        balance (`1` for the numerator's features, `-1` for the
#'        denominator's), as [ilr()] takes it. Columns are matched to the
#'        features by name when both have names. The rows may come in any
#'        order, but they must nest: one row splits every feature, and each
#'        group of two or more features is split by exactly one other row.
#'        Row names name the balances. An orthonormal basis that is not an
#'        SBP has no tree, and is an error. Give `basis` or `tree`, not both.
#'
#' @param tree  The partition, as a `phylo` object whose tips include every
#'        feature: each internal node is one balance, its first child (in
#'        `tree$edge`) the numerator, as in [philr()]. The tree is pruned to
#'        the features and resolved as [philr()] does it (see **The tree**
#'        there). `NULL` (the default) uses the tree inside `counts` (a
#'        phyloseq, rbiom, TreeSummarizedExperiment or moxi object, or
#'        `attr(counts, 'tree')`) when it has one; `FALSE`, or `NULL` with no
#'        tree to be found, clusters the features instead (see **The
#'        partition**).
#'
#' @param groups  The samples' groups, overlaid in one colour each: the name
#'        of a column of `data`, or a vector with one value per sample
#'        (matched to the samples by name when both are named). Default
#'        `NULL`: all samples together.
#'
#' @param data  A data frame of sample metadata, with one row per sample
#'        (matched by row name, else in order), when `groups` names one of
#'        its columns.
#'        Samples with a missing group (`NA`) are drawn as a group of their
#'        own: see [mieco_missing].
#'
#' @param pseudocount  Added to every value before taking logs.
#'        `"auto"` (the default) adds nothing when `counts` has no zeros, else
#'        half the smallest value above zero, to two significant digits (0.5
#'        for counts), and says so (see [mieco_conditions]); `NULL` is the
#'        same. See **Pseudocount**.
#'
#' @param limits  The interval \eqn{(-u, u)} that every balance's axis
#'        stands for, as `c(-u, u)`. Default `NULL`: \eqn{u} is the largest
#'        absolute 5% or 95% quantile of any balance (in any group), rounded
#'        up to a round number by [pretty()]. Means and quantiles beyond the
#'        limits are drawn at the axis' end, with an open circle.
#'
#' @param type  `"boxplot"` (the default) draws, on each balance's axis, a
#'        box from the first to the third quartile, whiskers to the 5% and
#'        95% quantiles, and a tick at the median. `"mean"` draws the
#'        partition, means and variances only.
#'
#' @param horiz  `TRUE` (the default) draws the paper's orientation: the
#'        features as rows, labelled on the left, the balances' axes
#'        vertical and their variances horizontal, growing to the right.
#'        `FALSE` draws compositions' orientation: the features along the
#'        bottom (the numerator side on the right), the axes horizontal and
#'        the variances vertical, growing upwards.
#'
#' @param labels  Whether to label the features: `TRUE` (the default),
#'        `FALSE`, or a number, to label only the first that many (from the
#'        numerator end).
#'
#' @param legend  Where to put the legend of the groups, outside the plot: `"right"` (the default) or `"bottom"`, or `NULL` (or `FALSE`) for none.
#'
#' @param col  The colours: one per group, in the order of the groups'
#'        levels (or named by level), else one for everything. Default
#'        `NULL`: the palette of mieco's other plots for groups, and the
#'        foreground colour without.
#'
#' @param ...  Passed to [graphics::plot.default()]: `main`, `sub`, `xlab`,
#'        `ylab`, `cex`, ...
#'
#' @return Invisibly, a `data.frame` with one row per balance (in preorder,
#'   the root first) and group (in level order), with columns
#'   * `balance`: the balance's name (see **The partition**);
#'   * `numerator`, `denominator`: its two groups of features, joined by
#'     `", "`;
#'   * `group`: the group (`NA` without `groups`);
#'   * `n`: the group's number of samples;
#'   * `mean`, `var`: the balance's mean and variance (divisor \eqn{n - 1};
#'     `NA` for a group of one sample);
#'   * `var_prop`: `var` as a share of the group's total variance, the sum
#'     of `var` over the balances;
#'   * `q05`, `q25`, `q50`, `q75`, `q95`: the balance's 5%, 25%, 50%, 75%
#'     and 95% quantiles ([stats::quantile()]'s type 7);
#'   * `x`, `y`: where the group's mean is drawn, in the plot's coordinates.
#'
#'   Attributes: `sbp`, the partition used (one row per balance, in the
#'   table's order, one column per feature); `limits`, the axes' \eqn{(-u,
#'   u)}; `layout_group`, the group that placed the axes (`NA` without
#'   groups); and `pseudocount`, the pseudocount used (`0` for none).
#'
#' @details
#' A sequential binary partition (SBP) splits the \eqn{D} features into two
#' groups, then splits each group in two, until every feature is on its own:
#' \eqn{D - 1} splits. Each split gives one **balance**, an ilr coordinate:
#' for a numerator group \eqn{G_+} of \eqn{r} features and a denominator
#' group \eqn{G_-} of \eqn{s},
#' \deqn{b = \sqrt{\frac{r s}{r + s}} \log \frac{(\prod_{j \in G_+}
#'   x_j)^{1/r}}{(\prod_{k \in G_-} x_k)^{1/s}},}
#' as computed by [ilr()] with `basis = sbp` and by [balance()]. Because the
#' balances are coordinates in an orthonormal basis, **their variances add
#' up to the total variance** of the composition (the sum of the variances
#' of its clr values, or of all its log-ratio variances divided by \eqn{D}).
#'
#' The CoDa-dendrogram (Pawlowsky-Glahn & Egozcue 2011, section 5) shows,
#' with `horiz = TRUE`:
#'
#' 1. **The partition**, as the links of a dendrogram. Each balance has a
#'    vertical **axis**, as long as it takes to join its two groups (its
#'    length means nothing). Every axis stands for the same interval
#'    \eqn{(-u, u)} (`limits`), \eqn{+u} at the numerator's end (the top),
#'    so marks on different axes can be compared by their place along
#'    them.
#' 2. **The mean** of each balance, where the axis meets the thick line
#'    leaving it.
#' 3. **The variance** of each balance, as the length of that thick line,
#'    which runs right to the axis of the balance above it (or, for the
#'    first balance, to the edge of the plot). The thick lines along any
#'    path from a feature to the right edge add up to at most the total
#'    variance, shown on the variance axis; a long line is a balance that
#'    explains much of the variance.
#' 4. Optionally (`type = "boxplot"`), **box plots** of each balance, on its
#'    axis, in the axis' \eqn{(-u, u)} scale.
#'
#' Features join their balance's axis by thin grey lines, which have no
#' meaning. With `horiz = FALSE`, the same plot is turned a quarter turn, as
#' compositions draws it: features along the bottom, the first balance at
#' the top, variances measured upwards.
#'
#' @section Groups:
#' With `groups`, each group's means, variances and box plots are drawn in
#' its colour on the same axes, as Pawlowsky-Glahn & Egozcue (2011, Figure
#' 1) overlay two groups. The axes are placed by **the group with the
#' largest total variance** (the paper plots "the most variable sample
#' first"), so its thick lines join the axes; the other groups' means sit
#' on the same axes, and their thick lines may stop short of the axis above
#' or run past it. Box plots of the groups stand side by side on each axis,
#' in level order. A group of one sample has a mean but no variance or box
#' plot (with a warning).
#'
#' To read it: a balance whose groups' means lie well apart while their
#' variances are similar may discriminate between the groups (check it with
#' a test, e.g. [alpha_ttest()] on the [balance()]); means that coincide
#' carry no information about the groups, even where the variances differ
#' (Pawlowsky-Glahn & Egozcue 2011, section 5).
#'
#' @section The partition:
#' The partition comes from, in order:
#'
#' * `basis`, an SBP given as a matrix. Its balances keep its row names,
#'   else they are named `b1`, `b2`, ... by their row.
#' * `tree`, or the tree inside `counts`: each internal node is a balance,
#'   named by the node labels when every node has a distinct one, as
#'   [philr()] names its coordinates (so the balances are `philr()`'s
#'   coordinates with uniform weights), else `n1`, `n2`, ... in the order of
#'   `philr()`'s columns. [philr()]'s weighted coordinates are not balances
#'   and are not drawn.
#' * Otherwise, **clustering**: Ward's method ([stats::hclust()]'s
#'   `"ward.D2"`; ties as [mieco_clustering] says) on the features' distances \eqn{\sqrt{\tau_{ij}}}, the
#'   square roots of their log-ratio variances ([vlr()], with the same
#'   pseudocount), which are Euclidean distances between the features'
#'   sample-centred log values. Each merge is a balance, its second branch
#'   (`merge[, 2]`) the numerator, as compositions' `CoDaDendrogram(mergetree
#'   =)` reads a merge, named `b1`, `b2`, ... in preorder. This is mieco's
#'   choice: Pawlowsky-Glahn & Egozcue (2011, section 6) suggest choosing a
#'   partition with the help of the variation array ([variation_array()])
#'   and the biplot, and compositions' example clusters the features' clr
#'   values with Ward's method. A partition chosen with knowledge of the
#'   features (e.g. a phylogeny) is usually easier to interpret.
#'
#' The features are drawn in the partition's preorder, numerator first, so
#' that each balance's numerator lies above (with `horiz = FALSE`, to the
#' right of) its denominator.
#'
#' **Other packages**: compositions' `CoDaDendrogram()` draws the same plot
#' in the orientation of `horiz = FALSE`, with axes of \eqn{(-4, 4)} by
#' default (`limits = c(-4, 4)` here); its name is spelled differently, so
#' neither function masks the other.
#'
#' @inheritSection documentation Input Types
#' @inheritSection log_ratio_pseudocount_section Pseudocount
#'
#' @references
#' `r mieco_refs('egozcue2005', 'pawlowskyglahn2011', 'egozcue2003', 'morton2017')`
#'
#' @seealso [ilr()] and [balance()] for the balances; [philr()] for a
#'   tree's; [variation_array()] for choosing a partition; [plot_tree()] to
#'   draw values on a tree.
#'
#' @export
#' @examples
#'     # Six genera, partitioned by Ward clustering
#'     x <- ex_counts[, 1:6]
#'     coda_dendrogram(x, pseudocount = 1)
#'
#'     # A partition of your own, and two groups of samples
#'     sbp <- rbind(
#'       all     = c( 1,  1,  1, -1, -1, -1),
#'       left    = c( 1, -1, -1,  0,  0,  0),
#'       left_2  = c( 0,  1, -1,  0,  0,  0),
#'       right   = c( 0,  0,  0,  1, -1, -1),
#'       right_2 = c( 0,  0,  0,  0,  1, -1) )
#'     grp <- rep(c('A', 'B'), length.out = nrow(x))
#'     coda_dendrogram(x, sbp, groups = grp, pseudocount = 1)
#'
#'     # Turned, as compositions draws it; the table of balances
#'     res <- coda_dendrogram(x, sbp, horiz = FALSE, type = 'mean', pseudocount = 1)
#'     res[, c('balance', 'mean', 'var', 'var_prop')]
#'
coda_dendrogram <- function (
    counts, basis = NULL, tree = NULL, groups = NULL, data = NULL,
    margin = 1L, pseudocount = 'auto', limits = NULL,
    type = c('boxplot', 'mean'), horiz = TRUE, labels = TRUE,
    legend = 'right', col = NULL, cpus = n_cpus(), ... ) {
  native_fn('coda_dendrogram')
}
