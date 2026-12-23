# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# phylo_signal() is written from Stegen et al. (2012, 2013) and the papers
# that followed them (see plans/phylo_signal.md). iCAMP's dniche() (GPL)
# was run only to check its outputs. The optima and the patristic
# distances are in src/phylo_signal.c; the correlogram is
# mantel_correlogram()'s (correlogram_core()).



#' Phylogenetic Signal in Niche Preferences
#'
#' Do closely related taxa prefer similar environments? The check behind
#' \eqn{\beta}NTI ([beta_nti()], [assembly_processes()]) and iCAMP: a Mantel
#' correlogram of the differences between taxa's environmental optima
#' against their phylogenetic distances (Stegen et al. 2012, 2013;
#' Dini-Andreote et al. 2015). Significant positive correlations in the
#' first classes, at short phylogenetic distances, are the "phylogenetic
#' signal across short phylogenetic distances" that justifies reading
#' phylogenetic turnover (\eqn{\beta}NTI) as niche turnover.
#'
#' @inheritParams mpd
#' @inheritParams mantel_correlogram
#' @inheritParams documentation
#'
#' @param counts   A numeric matrix of non-negative abundances (samples
#'        \eqn{\times} taxa, see `margin`), or any of the other objects
#'        listed in "Input Types". Each sample's values are made relative
#'        (divided by its total) to weight the means, so counts and
#'        proportions give the same optima. The taxa must have names, to
#'        match them to the tips of `tree` or the labels of `taxa_dm`. Use
#'        the same table as for [beta_nti()]; papers often keep only the
#'        taxa found in enough samples (see "Speed and memory").
#'
#' @param data   The environmental variables: a data frame (or numeric
#'        matrix) with one row per sample, matched to the samples of
#'        `counts` by row name, or else in the same order. Rows for other
#'        samples are ignored. Without `formula`, every numeric column that
#'        varies among the samples is used. Can be omitted when `counts` is
#'        an object (phyloseq, rbiom, ...) whose sample metadata holds them.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param formula   Which variables of `data` to use: a one-sided formula
#'        (`~ pH + temperature`), its text, or column names (`c('pH',
#'        'temperature')`). Every term must be numeric;
#'        transformations (`~ log(depth)`) are allowed. Default: `NULL`, every
#'        numeric column of `data`.
#'
#' @param scale   Standardize each variable over the samples (divide it by
#'        its standard deviation) before the niche differences are taken, so
#'        that variables in different units weigh alike, as Stegen et al.
#'        and iCAMP do. With one variable, this changes the niche differences
#'        only by a constant factor, which no correlation sees. Default:
#'        `TRUE`.
#'
#' @param breaks  The boundaries of the classes of phylogenetic distance: an
#'        increasing numeric vector, `n_classes + 1` values from the start of
#'        the first class to the end of the last. Pairs of taxa outside them
#'        are in no class. Default: `NULL`, for `n_classes` classes.
#'
#' @param n_classes  The number of classes of equal width, from the smallest
#'        phylogenetic distance between two taxa to the largest, when
#'        `breaks` isn't given. `"auto"` (or `NULL`) uses Sturges' rule, as
#'        [mantel_correlogram()]. Default: `50`, as papers since Stegen et
#'        al. (2013) use (classes 2% of the range wide), for resolution at
#'        short distances.
#'
#' @param method  The correlation of the Mantel statistics: `'pearson'`,
#'        `'spearman'` or `'kendall'`. Default: `'pearson'`.
#'
#' @param permutations  The number of permutations of the taxa. Default:
#'        `999`. Alternatively, a matrix with one permutation of `1:p` per
#'        row, for the \eqn{p} taxa used (those present in some sample), in
#'        the order of `counts`' taxa. Each permutation shuffles the taxa of
#'        the phylogenetic distances, with the niche differences held fixed.
#'
#' @param split  To test the signal separately within each level of a column of
#'        `data` (each body site, say), on that level's samples alone: its
#'        name, or one value per sample. The niche optima are those of the
#'        level's samples. With `progressive = TRUE`, the p-values of each
#'        level are adjusted alone. The plot has a panel per level. See
#'        "Splitting" below, and [mieco_split]. `NULL` (the default) for one
#'        analysis of all the samples.
#'
#' @param split_adjust  With `split`, and `progressive = FALSE`: `'all'` (the
#'        default) adjusts the p-values by `p_adjust` over the classes of all
#'        the levels together, `'level'` within each level. With `progressive
#'        = TRUE`, it can only be `'level'`, which is then the default.
#'
#' @return A mieco result (see [mieco]) of kind `phylo_signal` (then
#'   `mantel_correlogram`): a data frame with one row per class of
#'   phylogenetic distance, in order of distance, with the columns of
#'   [mantel_correlogram()]'s result:
#'
#'   * `class_from`, `class_to`, `class_mid`: The class's boundaries and
#'     midpoint, in the units of the tree's branch lengths (or `taxa_dm`).
#'   * `n_pairs`: The number of pairs of taxa in the class.
#'   * `r`: The Mantel statistic: positive when taxa this far apart in the
#'     tree have more similar optima than other pairs (phylogenetic
#'     signal), negative when they have less similar ones. `NA` for a class
#'     that isn't tested.
#'   * `p_value`, `p_adjusted`: Its permutation p-value, in the direction of
#'     its sign, and that p-value adjusted for multiple testing (`p_adjust`,
#'     `progressive`).
#'
#'   As in `vegan::mantel.correlog()` (`cutoff = TRUE`), a class after the
#'   first half is tested only when its pairs include every taxon.
#'
#'   Attributes: those of [mantel_correlogram()]'s result (`breaks`,
#'   `method`, `alternative`, `p_adjust`, `progressive`, `n_perm`,
#'   `permutation`, `r_perm`), and:
#'
#'   * `optima`: A matrix of the taxa's optima, taxa \eqn{\times} variables,
#'     in the variables' own units (not standardized), for the taxa used.
#'   * `variables`: The variables' names.
#'   * `scale`: As given.
#'   * `dropped`: The taxa left out because they are absent from every
#'     sample.
#'
#'   `plot()` draws the correlogram with [plot_correlogram()] (see
#'   [phylo_signal_plots]); `as.data.frame(x, part = 'optima')` gives the
#'   optima as a data frame with a column `feature`.
#'
#' @details
#'
#' **Method**
#'
#' 1. Each taxon's **optimum** for each variable is the mean of the
#'    variable over the samples, weighted by the taxon's relative abundance
#'    in each: \eqn{o_{tk} = \sum_i a_{it} v_{ik} / \sum_i a_{it}}, with
#'    \eqn{a_{it} = x_{it} / \sum_u x_{iu}} (Stegen et al. 2012's
#'    "abundance-weighted mean"). Taxa absent from every sample have no
#'    optimum and are left out, with a message.
#' 2. The **niche difference** between two taxa is the Euclidean distance
#'    between their optima, after each variable is divided by its standard
#'    deviation over the samples (`scale = TRUE`). With one variable, it is
#'    the absolute difference of the optima.
#' 3. The **phylogenetic distance** is the patristic distance (the sum of
#'    the branch lengths on the path between two tips, as
#'    `ape::cophenetic.phylo()`), on the tree pruned to the taxa used, or
#'    read from `taxa_dm`.
#' 4. A **Mantel correlogram** ([mantel_correlogram()]) of the niche
#'    differences against classes of phylogenetic distance: each class's
#'    statistic is the correlation of the niche differences with a matrix
#'    that is 0 for the pairs of taxa in the class and 1 for the others, so
#'    it is positive when close relatives in that class have similar
#'    optima. The taxa are permuted, all classes sharing the permutations,
#'    and the p-values adjusted progressively, with Holm's method by
#'    default, as `vegan::mantel.correlog()` does (the "progressive
#'    Bonferroni correction" of the papers).
#'
#' **Reading it.** Signal over short distances only (positive \eqn{r} in
#' the first classes, none or negative beyond) is the usual microbial
#' result, and the condition Stegen et al. (2013) set for
#' \eqn{\beta}NTI, which measures turnover between close relatives. Signal
#' that persists to deep classes also supports \eqn{\beta}NRI. Without any,
#' phylogenetic turnover says little about selection.
#'
#' **Other measures of phylogenetic signal.** Blomberg's K and Pagel's
#' \eqn{\lambda}, which test one trait at a time against a model of
#' evolution on the tree, are not offered: they need the tree's dense
#' covariance matrix (\eqn{O(p^3)} in the number of taxa) and are rare in
#' microbiome studies. `phytools::phylosig()` and `picante::phylosignal()`
#' compute them, for instance on the `optima` attribute.
#'
#'
#' **Speed and memory**
#'
#' The optima take one pass over the table, kept sparse. Both distance
#' matrices are \eqn{p(p-1)/2} numbers for \eqn{p} taxa (the patristic ones
#' from the tree in constant time per pair, in parallel, with no
#' \eqn{p \times p} matrix), and each permutation is one pass over them, in
#' parallel: 50 million pairs, 400 MB per matrix, for 10,000 taxa. So
#' papers keep the taxa found in, say, at least 10% of the samples (with
#' [filter_features()]), or the most abundant (Stegen et al. 2012 kept
#' 1,000). Results are identical for any number of `cpus`.
#'
#'
#' **Differences from Stegen et al.'s workflow and iCAMP**
#'
#' * Stegen et al. and later papers run `vegan::mantel.correlog()` on
#'   `cophenetic()` of the tree and the optima's distances. Given the same
#'   permutations, the classes, statistics and p-values are the same (see
#'   [mantel_correlogram()] for its few differences from vegan).
#' * iCAMP's `dniche(method = 'niche.value')` weights each sample by the
#'   taxon's count, not its relative abundance: the same on a rarefied
#'   table, as Stegen et al. and iCAMP's workflow use. Its overall niche
#'   difference (`overalldist = TRUE`) is the same Euclidean distance on
#'   standardized variables. Its `ps.bin()` runs one Mantel test per
#'   phylogenetic bin and variable, not a correlogram.
#'
#' @inheritSection mieco_split Splitting
#'
#' @references
#' `r mieco_refs('stegen2012', 'stegen2013', 'diniandreote2015', 'ning2020', 'borcard2012', 'legendre2012_s13_1')`
#'
#' @inheritSection documentation Input Types
#'
#' @seealso [mantel_correlogram()], [beta_nti()], [assembly_processes()],
#'   [filter_features()], [phylo_signal_plots]
#'
#' @export
#' @examples
#'     # 32 taxa on a random tree, whose optima along a pH gradient follow
#'     # the tree (closely related taxa prefer similar pH), and 40 samples.
#'     set.seed(1)
#'     newick <- function (tips) {
#'       if (length(tips) == 1) return (tips)
#'       h <- length(tips) %/% 2
#'       sprintf('(%s:%.2f,%s:%.2f)', newick(tips[1:h]), runif(1),
#'               newick(tips[-(1:h)]), runif(1))
#'     }
#'     tree <- read_tree(paste0(newick(paste0('T', 1:32)), ';'))
#'
#'     meta <- data.frame(
#'       row.names = paste0('S', 1:40),
#'       pH   = runif(40, 4, 8),
#'       temp = runif(40, 10, 30) )
#'     opt <- seq(4, 8, length.out = 32) + rnorm(32, sd = 0.3)
#'     counts <- sapply(opt, function (o) rpois(40, 50 * exp(-(meta$pH - o)^2)))
#'     dimnames(counts) <- list(rownames(meta), paste0('T', 1:32))
#'
#'     # Signal in the pH optima, at short phylogenetic distances.
#'     res <- phylo_signal(counts, meta, ~ pH, tree, n_classes = 10)
#'     res
#'     plot(res)
#'
#'     # Both variables, standardized; the optima themselves.
#'     res2 <- phylo_signal(counts, meta, tree = tree, n_classes = 10, permutations = 199)
#'     head(as.data.frame(res2, part = 'optima'))
#'
#'     # The body sites of ex_counts, with a made-up variable.
#'     site <- data.frame(row.names = rownames(ex_counts), oxygen = c(5, 6, 8, 1))
#'     phylo_signal(ex_counts, site, tree = ex_tree, n_classes = 3)
#'
phylo_signal <- function (
    counts, data = NULL, formula = NULL, tree = NULL, taxa_dm = NULL,
    scale = TRUE, margin = 1L, breaks = NULL, n_classes = 50L,
    method = 'pearson', permutations = 999L, p_adjust = 'holm',
    progressive = TRUE, seed = 0L, split = NULL,
    split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  mieco_begin('phylo_signal')
  if (split_given(split, split_adjust)) return (split_run(environment()))

  if (!is.null(tree) && !is.null(taxa_dm))
    stop_input('Give either `tree` or `taxa_dm`, not both.')
  use_dm <- !is.null(taxa_dm)

  # The metadata of an object (phyloseq, rbiom, ...) given as `counts`.
  if (is.null(data) && inherits(counts, c('rbiom', 'phyloseq', 'SummarizedExperiment')))
    data <- tryCatch(sample_data(counts), error = function (e) NULL)

  validate_counts()
  validate_margin()
  validate_seed()
  validate_cpus()
  if (use_dm) tree <- NULL  # An embedded tree isn't used.

  method   <- match.arg(method, c('pearson', 'spearman', 'kendall'))
  p_adjust <- correlogram_p_adjust(p_adjust)
  for (arg in c('scale', 'progressive')) {
    v <- get(arg)
    if (!isTRUE(v) && !isFALSE(v))
      stop_input('`', arg, '` must be TRUE or FALSE.', arg = arg)
  }
  if (!is.null(breaks) && !missing(n_classes))
    stop_input('Give `breaks` or `n_classes`, not both.')

  if (is.null(data))
    stop_input('`data` is required: a data frame of the environmental variables, one row per sample.', arg = 'data')
  if (!is.data.frame(data) && !is.matrix(data))
    stop_input('`data` must be a data frame, with one row per sample.', arg = 'data')

  # Column names as `formula` ("pH", c("pH", "Body Site")): those columns.
  if (is.character(formula) && length(formula) >= 1L && !anyNA(formula) &&
      !any(grepl('~', formula, fixed = TRUE)) && all(formula %in% colnames(data)))
    formula <- stats::reformulate(sprintf('`%s`', formula))

  # Without `formula`, every numeric column that varies among the samples.
  na_vars <- formula
  if (is.null(formula)) {
    data <- as.data.frame(data, stringsAsFactors = FALSE)
    num  <- names(data)[vapply(data, function (v) is.numeric(v) && is.null(dim(v)), logical(1))]
    if (!length(num))
      stop_input('`data` has no numeric column.', arg = 'data')
    na_vars <- default_columns(data, num, counts, 'counts', margin)
    data    <- data[na_vars]
  }
  na_rule(environment(), 'counts', 'na_vars')

  counts <- niche_values(counts, '`counts`', FALSE)


  #--------------------------------------------------------
  # The samples and taxa, and the variables, one row per
  # sample.
  #--------------------------------------------------------
  switch(
    EXPR = get_matrix_package(counts),
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )
  if (is.null(dn)) dn <- list(NULL, NULL)
  if (margin == 2L) { dims <- rev(dims); dn <- rev(dn) }
  n        <- as.integer(dims[[1]])
  D        <- as.integer(dims[[2]])
  samples  <- if (length(dn[[1]])) as.character(dn[[1]])
  features <- if (length(dn[[2]])) as.character(dn[[2]])

  if (is.null(features) && !use_dm)
    stop_input('`counts` must have taxa names, to match them to the tips of `tree`.', arg = 'counts')
  if (!is.null(features) && anyDuplicated(features))
    stop_input('`counts` has duplicated taxa names: ',
      dQuote(features[anyDuplicated(features)], FALSE), '.', arg = 'counts')

  data <- as.data.frame(data, stringsAsFactors = FALSE)
  dn   <- if (.row_names_info(data) > 0) rownames(data) else NULL
  idx  <- match_rows(samples, n, dn, nrow(data), ref = '`counts`')
  vars <- bioenv_vars(
    data[idx, , drop = FALSE], formula, NULL,
    why = 'Niche optima are means of numeric variables; leave factors out of `formula`.' )
  env  <- as.matrix(vars)
  storage.mode(env) <- 'double'
  dimnames(env) <- NULL
  variables <- names(vars)


  #--------------------------------------------------------
  # The optima, and the taxa that have them.
  #--------------------------------------------------------
  opt  <- .Call(C_ps_optima, counts, margin, env)
  keep <- opt$weight > 0
  labels  <- if (is.null(features)) as.character(seq_len(D)) else features
  dropped <- labels[!keep]
  if (length(dropped))
    message(sprintf(
      'Left out %d tax%s absent from every sample: %s.', length(dropped),
      if (length(dropped) == 1L) 'on' else 'a',
      if (length(dropped) > 5L) paste0(paste(dropped[1:5], collapse = ', '), ', and ', length(dropped) - 5L, ' more')
      else paste(dropped, collapse = ', ') ))
  p <- sum(keep)
  if (p < 3L)
    stop_input('`counts` must have at least 3 taxa present in some sample; it has ', p, '.', arg = 'counts')

  optima <- opt$optima[keep, , drop = FALSE]
  dimnames(optima) <- list(labels[keep], variables)

  sds <- if (scale) apply(env, 2L, stats::sd) else rep(1, ncol(env))
  x   <- ps_niche_dist(optima, sds)


  #--------------------------------------------------------
  # The phylogenetic distances among the taxa used.
  #--------------------------------------------------------
  yv <- ps_phylo_dist(tree, taxa_dm, features, D, keep, cpus)


  #--------------------------------------------------------
  # The correlogram.
  #--------------------------------------------------------
  pm <- perm_matrix(permutations, p, unit = 'taxon')
  if (is_auto(n_classes)) n_classes <- 'auto'

  out <- correlogram_core(
    x, yv, p, breaks, n_classes, TRUE, method, 'sign', p_adjust,
    progressive, pm, NULL, seed, cpus, unit = 'taxa' )

  attr(out, 'optima')    <- optima
  attr(out, 'variables') <- variables
  attr(out, 'scale')     <- scale
  attr(out, 'dropped')   <- dropped
  new_mieco(out, c('phylo_signal', 'mantel_correlogram'), base = 'data.frame')
}



#------------------------------------------------------------------------------
# The niche differences: Euclidean distances between the rows of `optima`
# (taxa x variables), each variable divided by `sds`, as a packed lower
# triangle (dist order). Shared with icamp() (item 117), per bin.
#------------------------------------------------------------------------------
ps_niche_dist <- function (optima, sds) {
  m <- sweep(unname(optima), 2L, sds, '/')
  storage.mode(m) <- 'double'
  .Call(C_coord_dist, m)
}


#------------------------------------------------------------------------------
# The phylogenetic distances among the taxa `features[keep]` (D taxa in
# all): patristic distances on `tree` pruned to them, or `taxa_dm`'s, as a
# packed lower triangle in the order of `features[keep]`. Checks `tree` (or
# `taxa_dm`) as mpd() does. Shared with icamp() (item 117).
#------------------------------------------------------------------------------
ps_phylo_dist <- function (tree, taxa_dm, features, D, keep, cpus) {

  if (!is.null(taxa_dm)) {
    # With labels, only the taxa used need be among them; without, its
    # rows are all the taxa, in order.
    lab <- if (inherits(taxa_dm, 'dist')) attr(taxa_dm, 'Labels', exact = TRUE) else rownames(taxa_dm)
    if (!is.null(lab) && !is.null(features))
      return (phylo_taxa_dm(taxa_dm, features[keep], sum(keep), FALSE)$dm)
    dm <- phylo_taxa_dm(taxa_dm, features, D, FALSE)$dm
    if (all(keep)) return (dm)
    return (tri_subset(dm, D, which(keep)))
  }

  if (is.null(tree))
    stop_input(
      '`tree` or `taxa_dm` is required: a phylo object whose tips are the ',
      'taxa of `counts` (or a phyloseq, rbiom or TreeSummarizedExperiment ',
      'object that holds one), or the dissimilarities among the taxa.', arg = 'tree' )
  if (!inherits(tree, 'phylo') || is.null(tree$tip.label))
    stop_input('`tree` is not a valid phylo object.', arg = 'tree')
  if (is.null(tree$edge.length) || anyNA(tree$edge.length))
    stop_input('`tree` must have branch lengths, with none missing.', arg = 'tree')
  if (!is.numeric(tree$edge.length) || any(tree$edge.length < 0))
    stop_input('`tree` must not have negative branch lengths.', arg = 'tree')

  used <- features[keep]
  tr   <- philr_tree(tree, used)
  .Call(C_patristic, tr$edge_par, tr$edge_child, as.double(tr$edge_len), length(used), as.integer(cpus))
}


# The packed lower triangle (dist order) of the objects `keep` (increasing
# indices) of the n in `dm`.
tri_subset <- function (dm, n, keep) {
  K   <- length(keep)
  rc  <- which(lower.tri(matrix(0, K, K)), arr.ind = TRUE)
  a   <- keep[rc[, 1]]
  b   <- keep[rc[, 2]]
  dm[(b - 1) * n - (b - 1) * b / 2 + (a - b)]
}



#------------------------------------------------------------------------------
# Printing, parts, and the plot.
#------------------------------------------------------------------------------

# The classes (part 'classes', the default), or the optima with a column
# `feature` (part 'optima').
as_data_frame_mieco_phylo_signal <- function (x, part = 'classes', ...) {
  if (part == 'optima') {
    m  <- attr(x, 'optima', exact = TRUE)
    df <- data.frame(feature = rownames(m), stringsAsFactors = FALSE)
    for (j in seq_len(ncol(m))) df[[colnames(m)[[j]]]] <- unname(m[, j])
    return (df)
  }
  df <- x
  attributes(df) <- attributes(df)[c('names', 'row.names')]
  class(df) <- 'data.frame'
  df
}


#' Plot of Phylogenetic Signal
#'
#' `plot()` of a [phylo_signal()] result draws [plot_correlogram()]: the
#' Mantel statistic of each tested class of phylogenetic distance against
#' the class's midpoint, filled squares for the classes whose adjusted
#' p-value is at most `alpha`, open squares for the others. Positive values
#' at the left, at short distances, are phylogenetic signal.
#'
#' @section Arguments:
#' Given to `plot()` or to [plot_correlogram()], after `x`:
#'
#' * `alpha`: The significance level of the filled squares, compared with
#'   `p_adjusted`. Default: `0.05`.
#' * `...`: Passed on to [graphics::plot()]: `main`, `xlab`, `ylab`, `col`,
#'   `xlim`, `ylim`, and so on.
#'
#' @return `x`, invisibly.
#'
#' @seealso [phylo_signal()], [mantel_correlogram_plots], [mieco_plots]
#'
#' @name phylo_signal_plots
#' @examples
#'     site <- data.frame(row.names = rownames(ex_counts), oxygen = c(5, 6, 8, 1))
#'     res  <- phylo_signal(ex_counts, site, tree = ex_tree, n_classes = 3)
#'     plot(res)
#'     plot_correlogram(res, alpha = 0.1, main = 'Signal in oxygen optima')
NULL


# Draws a phylo_signal() result: plot_correlogram() (?phylo_signal_plots).
plot_mieco_phylo_signal <- function (x, alpha = 0.05, ...) {
  args <- list(...)
  # The result's own title, not mantel_correlogram()'s "Mantel correlogram".
  if (!'main' %in% names(args)) args$main <- plot_title(x, RESULT_TITLES$phylo_signal)
  if (is.null(args$xlab)) args$xlab <- 'Phylogenetic distance'
  do.call(plot_mieco_mantel_correlogram, c(list(x, alpha = alpha), args))
}
