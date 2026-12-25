# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# halla() ports HAllA 0.8.40 (Ghazi et al. 2022; MIT, Copyright (c) 2019
# Harvard School of Public Health) and SciPy 1.18.1's hierarchical
# clustering (BSD-3): see src/core/halla.c and inst/COPYRIGHTS. The pairwise
# correlations are cross_assoc()'s (src/core/cross_assoc.c).


# SciPy's linkage method codes (_LINKAGE_METHODS).
HALLA_LINKAGES <- c(single = 0L, complete = 1L, average = 2L, weighted = 6L)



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
  mieco_begin('halla')

  if (!is.character(method) || length(method) != 1 || is.na(method) ||
      !tolower(method) %in% c('spearman', 'pearson'))
    stop_input("`method` must be 'spearman' or 'pearson'.", arg = 'method')
  method <- tolower(method)

  alpha          <- check_limits(alpha, 'alpha', 'halla')
  fnr            <- check_limits(fnr, 'fnr', 'halla')
  gini_tolerance <- check_limits(gini_tolerance, 'gini_tolerance', 'halla')
  max_freq       <- check_limits(max_freq, 'max_freq', 'halla')
  validate_cpus()
  p_adjust <- pairwise_method(TRUE, p_adjust, TRUE)

  if (!is.character(rank_by) || length(rank_by) != 1 || is.na(rank_by) ||
      !rank_by %in% c('best', 'average'))
    stop_input("`rank_by` must be 'best' or 'average'.", arg = 'rank_by')
  if (!is.character(linkage) || length(linkage) != 1 || is.na(linkage) ||
      !linkage %in% names(HALLA_LINKAGES))
    stop_input("`linkage` must be 'average', 'complete', 'single', or 'weighted'.", arg = 'linkage')

  if (!is.null(data) && !is.data.frame(data))
    stop_input('`data` must be a data frame.', arg = 'data')


  #--------------------------------------------------
  # The tables, on x's samples.
  #--------------------------------------------------
  xt     <- cross_x(x, margin, norm, pseudocount, cpus)
  n      <- xt$n
  labels <- xt$samples
  if (n < 3L)
    stop_input('`x` must have at least 3 samples.', arg = 'x')

  idx <- if (is.null(data)) NULL else
    match_rows(labels, n, cross_row_names(data), nrow(data), ref = '`x`', what = '`data`')

  ym <- cross_y(y, data, idx, labels, n)
  if (!identical(tolower(y_norm), 'none')) {
    if (anyNA(ym))
      stop_input('`y` must not contain NAs when `y_norm` is not "none".', arg = 'y')
    ym <- normalize(ym, y_norm, margin = 1L, pseudocount = pseudocount, cpus = cpus)
    ym <- unclass(ym)
    attributes(ym) <- list(dim = dim(ym), dimnames = dimnames(ym))
  }

  xm <- assoc_cor_dense(xt)
  colnames(xm) <- xt$features

  # HAllA's keep_feature(): the most frequent value in fewer than max_freq
  # of the samples.
  kx <- halla_keep(xm, max_freq)
  ky <- halla_keep(ym, max_freq)
  for (side in c('x', 'y'))
    if (!any(if (side == 'x') kx else ky))
      stop_input(
        'No feature of `', side, '` is left: ',
        if (max_freq == 1) 'each is constant.'
        else paste0('each has one value in at least ', format(100 * max_freq),
                    '% of the samples (`max_freq`).'), arg = side )
  x_dropped <- colnames(xm)[!kx]
  y_dropped <- colnames(ym)[!ky]
  xm <- xm[, kx, drop = FALSE]
  ym <- ym[, ky, drop = FALSE]
  p  <- ncol(xm)
  q  <- ncol(ym)
  code <- CA_METHOD_CODES[[method]]
  pm0  <- perm_matrix(0L, n)


  #--------------------------------------------------
  # Every pair (AllA): cross_assoc()'s kernel, with
  # HAllA's 0 and p = 1 where there is no correlation.
  #--------------------------------------------------
  pats <- cross_assoc_patterns(ym, seq_len(n), NULL, method, 3L, pm0, NULL, 0L)
  res  <- .Call(C_cross_assoc, list(n, p, xm, NULL, NULL, NULL), pats$c_pats, code, q, 0L, FALSE, cpus)

  r <- res[[1]]
  r[is.nan(r)] <- NA_real_
  col_of <- rep(seq_len(q), times = p)
  r[col_of %in% c(pats$const_y, pats$few)] <- NA_real_
  sp   <- cross_assoc_p(r, res, method, pats$df[col_of], 0L)
  stat <- sp$statistic
  pval <- sp$p_value
  none <- is.na(r)
  r[none] <- 0; stat[none] <- 0; pval[none] <- 1
  padj <- stats::p.adjust(pval, p_adjust)
  rej  <- padj <= alpha

  assoc <- data.frame(
    x           = rep(colnames(xm), each = q),
    y           = rep(colnames(ym), times = p),
    association = r,
    statistic   = stat,
    p_value     = pval,
    p_adjusted  = padj,
    reject      = rej,
    stringsAsFactors = FALSE )
  if (length(unique(pats$n)) > 1) assoc$n <- pats$n[col_of]
  attr(assoc, 'method')     <- method
  attr(assoc, 'alpha')      <- alpha
  attr(assoc, 'p_adjust')   <- p_adjust
  attr(assoc, 'n_samples')  <- n
  attr(assoc, 'x_features') <- colnames(xm)
  attr(assoc, 'y_features') <- colnames(ym)
  assoc <- new_mieco(assoc, 'cross_assoc', base = 'data.frame', norm = norm_arg_id(norm))


  #--------------------------------------------------
  # The trees.
  #--------------------------------------------------
  dx <- halla_dist(xm, method, cpus)
  dy <- halla_dist(ym, method, cpus)
  Z  <- .Call(C_halla_linkage, list(dx, dy), HALLA_LINKAGES[[linkage]], cpus)
  tx <- halla_tree(Z[[1]], colnames(xm), linkage, method)
  ty <- halla_tree(Z[[2]], colnames(ym), linkage, method)


  #--------------------------------------------------
  # The blocks.
  #--------------------------------------------------
  ro <- matrix(as.integer(rej), p, q, byrow = TRUE)[tx$order, ty$order, drop = FALSE]
  bl <- .Call(
    C_halla_blocks, ro,
    tx$left, tx$right, tx$lo, tx$hi, tx$root,
    ty$left, ty$right, ty$lo, ty$hi, ty$root,
    fnr, gini_tolerance )

  rmat <- matrix(r,    p, q, byrow = TRUE)
  qmat <- matrix(padj, p, q, byrow = TRUE)
  nb   <- nrow(bl)
  xi   <- lapply(seq_len(nb), function (k) tx$order[(tx$lo[bl[k, 1] + 1L] + 1L):tx$hi[bl[k, 1] + 1L]])
  yi   <- lapply(seq_len(nb), function (k) ty$order[(ty$lo[bl[k, 2] + 1L] + 1L):ty$hi[bl[k, 2] + 1L]])
  key  <- vapply(seq_len(nb), function (k) {
    v <- qmat[xi[[k]], yi[[k]], drop = FALSE]
    if (rank_by == 'best') min(v) else mean(v) }, numeric(1))
  o  <- order(key, method = 'radix')
  xi <- xi[o]; yi <- yi[o]; key <- key[o]

  blocks <- data.frame(block = seq_len(nb))
  blocks$x_features <- lapply(xi, function (i) colnames(xm)[i])
  blocks$y_features <- lapply(yi, function (i) colnames(ym)[i])
  blocks$n_x <- lengths(xi)
  blocks$n_y <- lengths(yi)
  blocks[[if (rank_by == 'best') 'best_q' else 'mean_q']] <- key
  rjm <- matrix(rej, p, q, byrow = TRUE)
  blocks$fraction_significant <- vapply(seq_len(nb), function (k) mean(rjm[xi[[k]], yi[[k]]]), numeric(1))
  blocks$mean_association     <- vapply(seq_len(nb), function (k) mean(rmat[xi[[k]], yi[[k]]]), numeric(1))

  attr(blocks, 'associations') <- assoc
  attr(blocks, 'x_tree')       <- tx$hclust
  attr(blocks, 'y_tree')       <- ty$hclust
  attr(blocks, 'method')       <- method
  attr(blocks, 'alpha')        <- alpha
  attr(blocks, 'p_adjust')     <- p_adjust
  attr(blocks, 'fnr')          <- fnr
  attr(blocks, 'rank_by')      <- rank_by
  attr(blocks, 'linkage')      <- linkage
  attr(blocks, 'n_samples')    <- n
  attr(blocks, 'x_features')   <- colnames(xm)
  attr(blocks, 'y_features')   <- colnames(ym)
  attr(blocks, 'x_dropped')    <- x_dropped
  attr(blocks, 'y_dropped')    <- y_dropped
  new_mieco(blocks, 'halla', base = 'data.frame', norm = norm_arg_id(norm))
}



#------------------------------------------------------------------------------
# HAllA's keep_feature(): TRUE for each column of `m` whose most frequent
# value (NA counting as one) is in fewer than `max_freq` of the rows.
#------------------------------------------------------------------------------
halla_keep <- function (m, max_freq) {
  n <- nrow(m)
  vapply(seq_len(ncol(m)), function (j) {
    v <- m[, j]
    max(tabulate(match(v, unique(v)))) / n < max_freq
  }, logical(1))
}



#------------------------------------------------------------------------------
# The distances between the columns of `m` (n x k, NAs allowed), 1 - |r|,
# as HAllA's HierarchicalTree: a `dist`-ordered vector. The correlations are
# cross_assoc()'s kernel within one table (as assoc_spearman()'s), or, with
# NAs, each pair on its complete samples (C_halla_pairwise()); a pair
# without one (a constant feature, fewer than 3 samples) gets r = 0, as
# HAllA's spearman() and pearson().
#------------------------------------------------------------------------------
halla_dist <- function (m, method, cpus) {
  k <- ncol(m)
  if (k < 2L) return (numeric(0))
  code <- CA_METHOD_CODES[[method]]
  if (anyNA(m)) {
    r <- .Call(C_halla_pairwise, m, code, 3L, cpus)
  }
  else {
    n    <- nrow(m)
    pats <- cross_assoc_patterns(m, seq_len(n), NULL, method, 3L, perm_matrix(0L, n), NULL, 0L)
    r    <- .Call(C_cross_assoc, list(n, k, m, NULL, NULL, NULL), pats$c_pats, code, k, 0L, TRUE, cpus)[[1]]
  }
  r[is.na(r)] <- 0
  d <- 1 - abs(r)
  d[d < 0] <- 0
  d
}



#------------------------------------------------------------------------------
# A SciPy linkage matrix `Z` (0-based ids) of the features `labels`: the
# nodes for C_halla_blocks() (children by id, -1 for leaves; each node's
# leaves as pre-order positions [lo, hi)), the leaves' pre-order (1-based,
# as scipy's to_tree().pre_order(): left before right), and an hclust
# object (NULL for one feature).
#------------------------------------------------------------------------------
halla_tree <- function (Z, labels, linkage, method) {

  m <- length(labels)
  if (m == 1L)
    return (list(left = -1L, right = -1L, lo = 0L, hi = 1L, root = 0L, order = 1L, hclust = NULL))

  left  <- c(rep(-1L, m), as.integer(Z[, 1]))
  right <- c(rep(-1L, m), as.integer(Z[, 2]))
  root  <- 2L * m - 2L

  # Pre-order, with a stack (right pushed first, so left comes out first).
  ord   <- integer(m)
  stack <- integer(2L * m)
  stack[1] <- root
  top <- 1L
  k   <- 0L
  while (top > 0L) {
    nd  <- stack[top]
    top <- top - 1L
    if (nd < m) { k <- k + 1L; ord[k] <- nd + 1L; next }
    stack[top + 1L] <- right[nd + 1L]
    stack[top + 2L] <- left[nd + 1L]
    top <- top + 2L
  }

  lo <- hi <- integer(2L * m - 1L)
  lo[ord] <- seq_len(m) - 1L
  hi[ord] <- seq_len(m)
  for (i in seq_len(m - 1L)) {
    lo[m + i] <- lo[left[m + i] + 1L]
    hi[m + i] <- hi[right[m + i] + 1L]
  }

  ids   <- function (v) ifelse(v < m, -(v + 1L), v - m + 1L)
  hc <- structure(
    list(
      merge       = cbind(ids(as.integer(Z[, 1])), ids(as.integer(Z[, 2]))),
      height      = Z[, 3],
      order       = ord,
      labels      = labels,
      method      = linkage,
      call        = NULL,
      dist.method = sprintf('1 - |%s|', CROSS_ASSOCS[[method]]) ),
    class = 'hclust' )

  list(left = left, right = right, lo = lo, hi = hi, root = root, order = ord, hclust = hc)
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
plot_mieco_halla <- function (x, n_blocks = 50, mask = FALSE, dots = TRUE, col = NULL, key = TRUE, ...) {

  args <- list(...)
  if (!is.numeric(n_blocks) || length(n_blocks) != 1 || is.na(n_blocks) || n_blocks < 1)
    stop_input('`n_blocks` must be a number of at least 1.', arg = 'n_blocks')
  for (a in c('mask', 'dots', 'key'))
    if (!isTRUE(get(a)) && !isFALSE(get(a)))
      stop_input('`', a, '` must be TRUE or FALSE.', arg = a)

  main <- paste('HAllA:', CROSS_ASSOCS[[ca_or(attr(x, 'method', exact = TRUE), 'spearman')]])
  nb   <- nrow(x)
  if (nb == 0) {
    opar <- graphics::par('mai', 'mar')
    on.exit(graphics::par(opar))
    plot_do(
      graphics::plot, c(list(0.5, 0.5), args),
      list(type = 'n', axes = FALSE, xlab = '', ylab = '', xlim = c(0, 1), ylim = c(0, 1), main = main))
    graphics::box()
    graphics::text(0.5, 0.5, 'No densely associated blocks')
    return (invisible(x))
  }

  assoc <- attr(x, 'associations', exact = TRUE)
  r  <- as.matrix(assoc, 'association')
  rj <- as.matrix(assoc, 'reject')
  xo <- attr(x, 'x_tree', exact = TRUE)
  yo <- attr(x, 'y_tree', exact = TRUE)
  xo <- if (is.null(xo)) rownames(r) else xo$labels[xo$order]
  yo <- if (is.null(yo)) colnames(r) else yo$labels[yo$order]

  top  <- seq_len(min(n_blocks, nb))
  rows <- xo[xo %in% unlist(x$x_features[top])]
  cols <- yo[yo %in% unlist(x$y_features[top])]
  r  <- r[rows, cols, drop = FALSE]
  rj <- rj[rows, cols, drop = FALSE]
  p  <- nrow(r); q <- ncol(r)

  if (mask) {
    inb <- matrix(FALSE, p, q)
    for (k in top) inb[match(x$x_features[[k]], rows), match(x$y_features[[k]], cols)] <- TRUE
    r[!inb] <- NA
  }


  #--------------------------------------------------
  # Colours and margins (as cross_assoc()'s heatmap).
  #--------------------------------------------------
  pal <- scale_colors(col, 65L, 'diverging')
  brk <- seq(-1, 1, length.out = length(pal) + 1L)

  opar <- graphics::par('mai', 'mar')
  on.exit(graphics::par(opar))
  mai <- graphics::par('mai')
  mai[2L] <- max(mai[2L], max(graphics::strwidth(rows, 'inch', cex = 0.7)) + 0.25)
  mai[1L] <- max(mai[1L], max(graphics::strwidth(cols, 'inch', cex = 0.7)) + 0.6)
  # The key sits 4% to 8% of the plot's width right of it, its labels
  # after (as composition_barplot()'s): room for all of that.
  if (key) mai[4L] <- max(mai[4L], (0.1 * (graphics::par('fin')[[1L]] - mai[2L]) + 0.55) / 1.1)

  pa  <- ca_or(attr(x, 'p_adjust', exact = TRUE), 'adjusted')
  cap <- c(
    sprintf('blocks 1 to %d of %d outlined, by rank', length(top), nb),
    if (nb > length(top)) 'lower-ranked blocks in grey',
    sprintf('features in tree order (%s linkage)', ca_or(attr(x, 'linkage', exact = TRUE), 'average')),
    if (dots) sprintf('dots: %s-adjusted p <= %s', pa, format(ca_or(attr(x, 'alpha', exact = TRUE), 0.05))),
    if (mask) 'cells outside the blocks left blank' )
  cap  <- plot_caption_text(
    plot_arg(args, 'caption', plot_capitalise(paste(cap, collapse = '; '))), plot_title_w(mai[2L]), args )
  args <- plot_drop(args, 'caption')
  cap_y <- mai[1L] - 0.25
  mai[1L] <- mai[1L] + cap$height
  graphics::par(mai = plot_squash_mai(mai))

  z <- t(r[rev(seq_len(p)), , drop = FALSE])
  plot_do(
    graphics::image, c(list(seq_len(q), seq_len(p), z), args),
    list(col = pal, breaks = brk, axes = FALSE, xlab = '', ylab = '', main = main))

  plot_axis(2, at = p - seq_len(p) + 1, labels = rows, las = 1, tick = FALSE, cex.axis = 0.7)
  plot_axis(1, at = seq_len(q), labels = cols, las = 2, tick = FALSE, cex.axis = 0.7)
  graphics::box()
  plot_draw_caption(cap$caption, cap$tc, plot_region()[[3L]] - cap_y)


  #--------------------------------------------------
  # Marks: dots, then the blocks, lowest rank first.
  #--------------------------------------------------
  if (dots) {
    on <- !is.na(rj) & rj
    if (any(on)) graphics::points(col(rj)[on], (p - row(rj) + 1)[on], pch = 21, bg = 'white', col = 'black', cex = 0.7)
  }

  # A block's rectangle, where its shown features are contiguous.
  span <- function (f, shown) {
    i <- sort(match(f, shown))
    i <- i[!is.na(i)]
    if (!length(i) || i[length(i)] - i[1] + 1L != length(i)) return (NULL)
    c(i[1], i[length(i)], length(i) == length(f))
  }
  for (k in rev(seq_len(nb))) {
    sr <- span(x$x_features[[k]], rows)
    sc <- span(x$y_features[[k]], cols)
    if (is.null(sr) || is.null(sc)) next
    whole <- sr[3] && sc[3]
    x0 <- sc[1] - 0.5; x1 <- sc[2] + 0.5
    y0 <- p - sr[2] + 0.5; y1 <- p - sr[1] + 1.5
    if (k <= length(top)) {
      graphics::rect(x0, y0, x1, y1, border = 'black', lwd = 2)
      cx <- max(0.8, min(2, 0.55 + 0.3 * min(sr[2] - sr[1] + 1, sc[2] - sc[1] + 1)))
      plot_halo_text((x0 + x1) / 2, (y0 + y1) / 2, k, cex = cx)
    }
    else graphics::rect(x0, y0, x1, y1, border = 'grey50', lwd = 1.5, lty = if (whole) 1 else 3)
  }

  if (key) dist_plot_key(pal, brk, 'r')

  invisible(x)
}


# White text with a dark outline, readable on any colour.
plot_halo_text <- function (x, y, label, cex = 1) {
  w <- graphics::strwidth('M', cex = cex) * 0.06
  h <- graphics::strheight('M', cex = cex) * 0.06
  for (a in seq(0, 2 * pi, length.out = 9)[-9])
    graphics::text(x + w * cos(a), y + h * sin(a), label, col = 'black', cex = cex, font = 2)
  graphics::text(x, y, label, col = 'white', cex = cex, font = 2)
}
