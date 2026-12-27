# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# halla() ports HAllA 0.8.40 (Ghazi et al. 2022; MIT, Copyright (c) 2019
# Harvard School of Public Health) and SciPy 1.18.1's hierarchical
# clustering (BSD-3): see src/core/halla.c and inst/COPYRIGHTS. The pairwise
# correlations are cross_assoc()'s (src/core/cross_assoc.c).



#' Hierarchical All-against-All Association Testing (HAllA)
#'
#' Finds **blocks of associated features** between two tables measured on
#' the same samples (taxa and metabolites, taxa and host genes, taxa and
#' clinical variables): groups of correlated features of one table that are
#' associated, as a group, with a group of correlated features of the
#' other. HAllA (Ghazi et al. 2022) tests every pair, as [cross_assoc()]
#' does, then reports blocks instead of a long list of redundant pairs.
#'
#' @inheritParams cross_assoc
#'
#' @param data  A data frame of sample metadata, with one row per sample,
#'        for `y` given as the names of its columns. Rows are matched to
#'        `x`'s samples by name when it has row names, otherwise taken in
#'        the same order. Default: `NULL`.
#'
#' @param method  The correlation: `'spearman'` (the default, as HAllA's)
#'        or `'pearson'`. HAllA's `pdist_metric`.
#'
#' @param alpha  The false discovery rate of a significant pair: a pair is
#'        significant when its adjusted p-value is at most `alpha`. Default:
#'        `0.05`. HAllA's `fdr_alpha`.
#'
#' @param p_adjust  How the p-values of all the pairs are adjusted: any
#'        method of [stats::p.adjust()]. Default: `'BH'`, as HAllA's
#'        `fdr_method = 'fdr_bh'`.
#'
#' @param fnr  The share of a block's pairs that may be non-significant: a
#'        block is reported when at least \eqn{1 - } `fnr` of its pairs are
#'        significant. From 0 (every pair) to below 1. Default: `0.2`.
#'        HAllA's `fnr_thresh`.
#'
#' @param rank_by  How the blocks are ranked: by the smallest adjusted
#'        p-value of their pairs (`'best'`, the default) or by the mean
#'        (`'average'`). HAllA's `rank_cluster`.
#'
#' @param gini_tolerance  When the Gini impurities of splitting either
#'        table's cluster differ by less than this, and the block has more
#'        than 25 pairs, the cluster with more features is split. `0` always
#'        splits the purer way. Default: `0.02`. HAllA's
#'        `gini_uncertainty_level`.
#'
#' @param linkage  How the features of each table are clustered:
#'        `'average'` (the default), `'complete'`, `'single'` or
#'        `'weighted'` (McQuitty's WPGMA), as
#'        `scipy.cluster.hierarchy.linkage()` does them. HAllA's
#'        `linkage_method`.
#'
#' @param max_freq  Features whose most frequent value is in at least this
#'        share of the samples are left out, from either table (a missing
#'        value counts as a value). The default, `1`, leaves out only
#'        constant features; `0.9` also those that are 90% zeros. HAllA's
#'        `max_freq_thresh`.
#'
#' @return A data frame, a mieco result of kind `halla` (see [mieco]), with
#'   one row per block, best first:
#'
#'   * `block`: its rank, 1, 2, ...
#'   * `x_features`, `y_features`: the features of `x` and of `y` in the
#'     block (list columns of names, in the order of their trees);
#'   * `n_x`, `n_y`: how many;
#'   * `best_q` (or `mean_q`, with `rank_by = 'average'`): the smallest (or
#'     mean) adjusted p-value of its pairs, by which the blocks are ranked;
#'   * `fraction_significant`: the share of its pairs that are significant;
#'   * `mean_association`: the mean correlation of its pairs (its sign says
#'     whether the block is a positive or a negative association).
#'
#'   Attributes:
#'
#'   * `associations`: every pair, a [cross_assoc()] result (`x`, `y`,
#'     `association`, `statistic`, `p_value`, `p_adjusted`, `reject`, and
#'     `n` with `NA`s in `y`), so that `as.matrix()` and `plot()` work on it
#'     as on [cross_assoc()]'s;
#'   * `x_tree`, `y_tree`: the clustering of each table's features, as
#'     [stats::hclust()] objects (`plot(attr(res, 'x_tree'))` draws it);
#'     `NULL` for a table of one feature;
#'   * `method`, `alpha`, `p_adjust`, `fnr`, `rank_by`, `linkage`,
#'     `n_samples`; `x_features`, `y_features` (the features used) and
#'     `x_dropped`, `y_dropped` (those `max_freq` left out).
#'
#'   `as.data.frame(res)` gives the blocks with the features as text
#'   (separated by `"; "`), `as.data.frame(res, part = 'members')` one row per
#'   feature of each block (`block`, `table`, `feature`), and
#'   `as.data.frame(res, part = 'associations')` every pair. `plot(res)` draws the
#'   hallagram ([plot_heatmap()]): see [halla_plots].
#'
#' @details
#' **The steps** (HAllA 0.8.40's, `HAllA.run()`):
#'
#' 1. Features with a value in at least `max_freq` of the samples are left
#'    out of each table.
#' 2. Every feature of `x` is correlated with every feature of `y`, as by
#'    [cross_assoc()] (on the samples where `y`'s feature is present), and
#'    the p-values of all the pairs are adjusted together (`p_adjust`).
#'    HAllA calls this AllA (all-against-all).
#' 3. Each table's features are clustered hierarchically (`linkage`), on
#'    \eqn{1 - |r|}, their correlations with each other (the same `method`).
#' 4. The two trees are descended together from their roots. A block, the
#'    features under a node of the `x` tree against those under a node of
#'    the `y` tree, is reported when at least \eqn{1 - } `fnr` of its pairs
#'    are significant. Otherwise one of the two nodes is split, the one
#'    whose split gives purer halves (the smaller weighted Gini impurity of
#'    the significant and non-significant pairs, Breiman et al. 1984; see
#'    `gini_tolerance` for near ties), and each half is checked in turn,
#'    until a block is reported or both nodes are single features.
#' 5. The blocks are ranked by the smallest (`rank_by = 'best'`) or mean
#'    adjusted p-value of their pairs; ties keep the order in which they
#'    were found.
#'
#' **What is controlled.** `alpha` is the false discovery rate of the pairs
#' (AllA). A block may contain up to a share `fnr` of non-significant
#' pairs, which is how HAllA finds blocks that pair-by-pair testing misses
#' (its false negatives); the error rate of the blocks themselves is not
#' formally controlled: Ghazi et al. (2022) measure it by simulation, where
#' it stays near `alpha`.
#'
#' **Taxa with many zeros.** Spearman correlations on taxa that are mostly
#' zeros are dominated by presence and absence (the zeros share one rank),
#' and give many tied distances in the trees. `max_freq` (such as `0.9`)
#' leaves such taxa out; so does [filter_features()] beforehand.
#'
#' **Speed.** The correlations are [cross_assoc()]'s, in C and in parallel
#' over the features of `x`; those within each table likewise (in parallel
#' over pairs of features when the table has `NA`s); the two clusterings
#' run in parallel; and the block search counts the significant pairs of
#' any block in constant time, from cumulative sums of the significant
#' pairs in the trees' order. The results are the same for any `cpus`.
#'
#' @section Missing values:
#'   `x` can't contain `NA`s; `y` can. Each pair uses the samples where both
#'   of its features are present, in the correlations between the tables
#'   and within `y` alike (HAllA's `remove_missing_values()`). A pair whose
#'   feature is constant over its samples, or with fewer than 3 samples,
#'   gets the correlation 0 and the p-value 1, as in HAllA (where
#'   [cross_assoc()] gives `NA`), and counts in the adjustment.
#'
#' @section Differences from HAllA:
#'   * Only Spearman and Pearson correlations. HAllA's other metrics (mutual
#'     information with discretisation, which it switches to when a table
#'     has categorical features; distance correlation with permutations;
#'     XICOR) are not ported.
#'   * The tables are matched by sample name (as [cross_assoc()] does), and
#'     `x` is transformed first (`norm`, by default relative abundances):
#'     HAllA correlates the tables as given. With `norm = 'none'` and
#'     `y_norm = 'none'` the values correlated are those given.
#'   * The adjusted p-values are R's [stats::p.adjust()]; statsmodels'
#'     `multipletests()` gives the same values (within rounding, about
#'     \eqn{10^{-16}}).
#'   * The blocks' mean adjusted p-values (`rank_by = 'average'`) are R's
#'     [mean()]; NumPy sums them in another order, so a tie between two
#'     blocks' means that only rounding breaks may be broken the other way.
#'   * No output files, diagnostic plots or `trim_block()`; the hallagram is
#'     drawn in base graphics ([halla_plots]).
#'   * A table of one feature is allowed (HAllA's clustering stops on it):
#'     its tree is that feature alone.
#'
#' @inheritSection pseudocount_section Pseudocount
#' @inheritSection documentation Input Types
#'
#' @references
#' `r mieco_refs('ghazi2022', 'mullner2011', 'benjamini1995', 'breiman1984')`
#'
#' @seealso [halla_plots]; [cross_assoc()] for every pair alone (AllA);
#'   [filter_features()] to leave out rare taxa first.
#'
#' @export
#' @examples
#'     # Two tables with two blocks of associated features
#'     set.seed(1)
#'     n  <- 40
#'     f1 <- rnorm(n); f2 <- rnorm(n)
#'     taxa <- cbind(
#'       sapply(1:4, function (i) rpois(n, exp(2 + f1))),
#'       sapply(1:4, function (i) rpois(n, exp(2 + f2))),
#'       sapply(1:4, function (i) rpois(n, 7)) )
#'     colnames(taxa) <- paste0('Taxon', 1:12)
#'     mets <- cbind(
#'       sapply(1:3, function (i) f1 + rnorm(n, sd = 0.5)),
#'       sapply(1:3, function (i) -f2 + rnorm(n, sd = 0.5)),
#'       sapply(1:2, function (i) rnorm(n)) )
#'     colnames(mets) <- paste0('Metabolite', 1:8)
#'
#'     res <- halla(taxa, mets)
#'     res
#'
#'     # The features of each block, one per row
#'     head(as.data.frame(res, part = 'members'))
#'
#'     plot(res)
#'
halla <- function (
    x, y, data = NULL, method = 'spearman', margin = 1L,
    norm = 'percent', y_norm = 'none', pseudocount = 'auto',
    alpha = 0.05, p_adjust = 'BH', fnr = 0.2, rank_by = 'best',
    gini_tolerance = 0.02, linkage = 'average', max_freq = 1,
    cpus = n_cpus() ) {
  native_fn('halla')
}



#------------------------------------------------------------------------------
# Methods.
#------------------------------------------------------------------------------

# Header of print(): e.g. "HAllA (Spearman Correlation): 3 blocks of 29 x 14
# features, 40 samples".
halla_label <- function (x) {
  m <- attr(x, 'method', exact = TRUE)
  if (is.null(m)) return (NULL)   # rows subset with `[` drop attributes
  nb <- nrow(x)
  sprintf(
    'HAllA (%s): %d block%s of %d x %d features, %d samples',
    CROSS_ASSOCS[[m]], nb, if (nb == 1) '' else 's',
    length(attr(x, 'x_features', exact = TRUE)), length(attr(x, 'y_features', exact = TRUE)),
    attr(x, 'n_samples', exact = TRUE) )
}


# The other lines of print()'s header.
halla_details <- function (x) {
  a  <- attr(x, 'associations', exact = TRUE)
  if (is.null(a)) return (character(0))
  sig <- sum(a$reject)
  dr  <- c(
    if (length(attr(x, 'x_dropped', exact = TRUE))) sprintf('%d of x', length(attr(x, 'x_dropped', exact = TRUE))),
    if (length(attr(x, 'y_dropped', exact = TRUE))) sprintf('%d of y', length(attr(x, 'y_dropped', exact = TRUE))) )
  c(
    sprintf('%d of %d pairs with %s-adjusted p <= %s; blocks with at least %s%% of their pairs significant (fnr %s), %s linkage',
            sig, nrow(a), attr(x, 'p_adjust', exact = TRUE), format(attr(x, 'alpha', exact = TRUE)),
            format(100 * (1 - attr(x, 'fnr', exact = TRUE))), format(attr(x, 'fnr', exact = TRUE)),
            attr(x, 'linkage', exact = TRUE)),
    if (length(dr)) sprintf('Left out (max_freq): %s features', paste(dr, collapse = ' and ')) )
}


# Feature names for print(): the first `k`, then "+ n more".
halla_names <- function (v, k = 3L) {
  vapply(v, function (f) {
    if (length(f) <= k) paste(f, collapse = ', ')
    else sprintf('%s, + %d more', paste(f[seq_len(k)], collapse = ', '), length(f) - k)
  }, character(1))
}


print_mieco_halla <- function (x, n = NULL, width = NULL, digits = 3L, ...) {
  df <- as_data_frame_mieco_halla(x, 'blocks')
  df$x_features <- halla_names(x$x_features)
  df$y_features <- halla_names(x$y_features)
  sym  <- print_sym()
  head <- c(sprintf('A data.frame: %d %s %d', nrow(df), sym$times, length(df)),
            halla_label(x), halla_details(x))
  if (!nrow(df)) head <- c(head, 'No densely associated blocks.')
  cat(
    print_table_lines(df, head, n = n, width = width, digits = digits, attrs = character(0)),
    sep = '\n' )
  invisible(x)
}


as_data_frame_mieco_halla <- function (x, part = 'blocks', ...) {

  if (part == 'associations') {
    a <- attr(x, 'associations', exact = TRUE)
    attributes(a) <- attributes(a)[c('names', 'row.names')]
    class(a) <- 'data.frame'
    return (a)
  }

  if (part == 'members') {
    nx <- lengths(x$x_features)
    ny <- lengths(x$y_features)
    k  <- rbind(nx, ny)
    return (data.frame(
      block   = rep(rep(x$block, each = 2L), as.vector(k)),
      table   = rep(rep(c('x', 'y'), nrow(x)), as.vector(k)),
      feature = as.character(unlist(Map(c, x$x_features, x$y_features), use.names = FALSE)),
      stringsAsFactors = FALSE ))
  }

  df <- x
  attributes(df) <- attributes(df)[c('names', 'row.names')]
  class(df) <- 'data.frame'
  df$x_features <- vapply(df$x_features, paste, '', collapse = '; ')
  df$y_features <- vapply(df$y_features, paste, '', collapse = '; ')
  df
}



#' Plot of HAllA Blocks (the Hallagram)
#'
#' `plot()` of a [halla()] result draws [plot_heatmap()]: HAllA's
#' hallagram. The rows are the features of `x` in the top blocks and the
#' columns those of `y`, each in the order of their tree; the cells are
#' coloured by the correlation, the significant pairs dotted, and each block
#' outlined and numbered by its rank.
#'
#' @section Arguments:
#' Given to `plot()` or to [plot_heatmap()], after `x`:
#'
#' * `n_blocks`: how many of the top blocks to show (outlined in black and
#'   numbered). Blocks ranked lower whose features are all shown are
#'   outlined in grey (dotted when only some of their features are shown).
#'   Default: `50`, as HAllA's `block_num`.
#' * `mask`: `TRUE` leaves the cells outside the shown blocks blank.
#'   Default: `FALSE`.
#' * `dots`: whether to mark the significant pairs (adjusted p-value at most
#'   `alpha`) with a white dot. Default: `TRUE`.
#' * `col`: the scale from -1 to 1: a gradient's name ([list_gradients()],
#'   such as `"roma"`; `"-roma"` reverses it) or colours. Default: the
#'   diverging `"bluered"`, `hcl.colors(65, "Blue-Red 3")`, as HAllA's
#'   `RdBu_r`.
#' * `key`: whether to draw the colour key. Default: `TRUE`.
#' * `...`: passed on to [graphics::image()], such as `main`, `xlab` and
#'   `ylab`.
#'
#' A result without blocks draws an empty frame that says so.
#'
#' @return `x`, invisibly.
#'
#' @seealso [halla()], [cross_assoc_plots] for the heatmap of every pair
#'   (`plot(attr(res, 'associations'))`), [mieco_plots]
#'
#' @name halla_plots
#' @examples
#'     set.seed(1)
#'     n  <- 40
#'     f  <- rnorm(n)
#'     taxa <- cbind(sapply(1:4, function (i) rpois(n, exp(2 + f))),
#'                   sapply(1:4, function (i) rpois(n, 7)))
#'     colnames(taxa) <- paste0('Taxon', 1:8)
#'     mets <- cbind(sapply(1:3, function (i) f + rnorm(n, sd = 0.5)),
#'                   sapply(1:2, function (i) rnorm(n)))
#'     colnames(mets) <- paste0('Metabolite', 1:5)
#'     plot(halla(taxa, mets))
#'
NULL


# Draws a halla() result (see ?halla_plots).
plot_mieco_halla <- function (x, n_blocks = 50, mask = FALSE, dots = TRUE, col = NULL, key = TRUE, ...) drawn_by_core()
