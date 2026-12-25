# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# icamp() is written from Ning et al. (2020) and iCAMP 1.9.1's documentation
# and outputs (iCAMP is GPL: none of its source was read; see
# plans/icamp.md). The binning is C_icamp_bins() (src/core/icamp.c), the null
# model analysis C_icamp() (src/core/assembly.c, beside the kernels of
# beta_nti() and raup_crick_bray() it shares).


#' iCAMP: Community Assembly by Phylogenetic Bin
#'
#' How much of the turnover between each pair of samples is due to
#' **selection**, **dispersal** and **drift**, as fractions that add up to
#' 1, by Ning et al.'s (2020) iCAMP: Stegen et al.'s framework
#' ([assembly_processes()]) applied within **phylogenetic bins**, groups of
#' closely related taxa, where phylogenetic turnover is a better guide to
#' niche turnover than over the whole community. Each bin's process in
#' each pair is weighted by the bin's abundance in the two samples, so a
#' pair is not given one label, and the bins (lineages) behind each process
#' are known.
#'
#' @inheritParams assembly_processes
#' @inheritParams documentation
#'
#' @param counts   A numeric matrix of counts (samples \eqn{\times} taxa,
#'        see `margin`), or any of the other objects listed in "Input
#'        Types". Whole numbers: individuals are drawn for the null
#'        communities, so rarefy first (see [rarefy()]), as Ning et al.
#'        did. The taxa must have names, to match them to the tips of
#'        `tree` or the labels of `taxa_dm`.
#'
#' @param tree   A phylogenetic tree (a `phylo` object, as [read_tree()]
#'        returns) whose tips are the taxa of `counts`, rooted: the bins
#'        are cut at a depth below the root. Taken from `counts` when it is
#'        a phyloseq, rbiom or TreeSummarizedExperiment object that holds
#'        one. Give `tree` or `taxa_dm`.
#'
#' @param taxa_dm   Instead of `tree`, the dissimilarities among the taxa
#'        (a `dist`, or a square matrix, with the taxa's names). The bins
#'        are then cut from its average-linkage (UPGMA) tree; the
#'        \eqn{\beta}MPD values use `taxa_dm` itself.
#'
#' @param groups   Optional: the samples' groups (one value per sample, or
#'        the name of a column of `data`). Then only the pairs of samples
#'        in the same group are analysed, and the summaries are given for
#'        each group too. Default: `NULL` (all pairs, one group).
#'
#' @param max_distance   The phylogenetic distance within which taxa are
#'        put in one bin before small bins are merged (iCAMP's `ds`): the
#'        tree is cut at depth \eqn{(D - }`max_distance`\eqn{)/2} below its
#'        root, \eqn{D} its largest distance between two tips, so that the
#'        taxa of a clade below the cut are at most `max_distance` apart on
#'        an ultrametric tree. In the units of the tree's branch lengths.
#'        Default: `0.2`, as iCAMP (for trees of nucleotide substitutions
#'        per site).
#'
#' @param min_bin_size   The fewest taxa in a bin (iCAMP's
#'        `bin.size.limit`): smaller bins are merged with their nearest
#'        relatives (see "Details"). Default: `24`, as iCAMP; Ning et al.
#'        chose 12 for their soil data. Try 12 to 48.
#'
#' @param index   How each bin's null values are judged: `'confidence'`
#'        (iCAMP's default `"Confidence"`): the share of null values on
#'        the other side of the observed one, above `conf_threshold`; or
#'        `'ses_rc'` (iCAMP's `"SES.RC"`, Stegen's framework):
#'        \eqn{\beta}NRI against `nti_threshold` and RC\eqn{_{\textrm{bray}}}
#'        against `rc_threshold`. Default: `'confidence'`.
#'
#' @param nti_threshold   With `index = 'ses_rc'`: \eqn{|\beta\textrm{NRI}|}
#'        above this is selection. Default: `1.96`, as iCAMP.
#'
#' @param rc_threshold   With `index = 'ses_rc'`:
#'        \eqn{|\textrm{RC}_{\textrm{bray}}|} above this is dispersal.
#'        Default: `0.95`
#'
#' @param conf_threshold   With `index = 'confidence'`: a share of null
#'        values above this (one-sided) is significant. Default: `0.975`,
#'        as iCAMP: two-sided 5%.
#'
#' @param n_draws   The number of null draws: shuffles of each bin's taxa
#'        across its tips, and null communities. Default: `1000`, as iCAMP.
#'
#' @param split  To find the processes separately within each level of a column of
#'        `data` (each body site, say), on that level's samples alone: its
#'        name, or one value per sample. The bins, and the pool of the null
#'        models, are those of the level's own samples. The bar plot has a
#'        panel per level, or, without `groups`, a bar for each. See
#'        "Splitting other analyses" below, and [mieco_split]. `NULL` (the
#'        default) for one analysis of all the samples.
#'
#' @return A mieco result (see [mieco]) of kind `icamp`: a list of data
#'   frames.
#'
#'   * `pairs`: One row per pair of samples analysed: `sample_1`,
#'     `sample_2`, their `group` (with `groups`), and the relative
#'     importance of the five processes in their turnover,
#'     `homogeneous_selection`, `heterogeneous_selection`,
#'     `homogenizing_dispersal`, `dispersal_limitation` and `drift`, which
#'     add up to 1 (`NA` for a pair with an empty sample).
#'   * `groups`: One row for all the pairs (`group` `"all"`) and, with
#'     `groups`, one per group: `n_pairs` and the mean importance of each
#'     process over the pairs (iCAMP's `Pt`).
#'   * `bins`: One row per bin, for all the pairs and, with `groups`, for
#'     each group: `group`, `bin`, `n_taxa`, `abundance` (the bin's mean
#'     relative abundance in the samples of the pairs), `process` (the
#'     process of most importance in the bin) and the relative importance
#'     of each process in the bin's turnovers (iCAMP's `Ptk`).
#'   * `contributions`: Likewise, the bin's contribution to each process,
#'     `abundance` times its importance in the bin (iCAMP's `BPtk`): over
#'     the bins, they add up to the group's importance of the process.
#'   * `taxa`: Each taxon's `bin` (`NA` for taxa absent from every sample,
#'     which are left out).
#'
#'   Attributes: `index`, `nti_threshold`, `rc_threshold`,
#'   `conf_threshold`, `n_draws`, `max_distance`, `min_bin_size`, and
#'   `cut`, the depth below the root at which the tree was cut.
#'
#'   `as.data.frame(x, part = )` gives each part; `plot()` draws them (see
#'   [icamp_plots]).
#'
#' @details
#'
#' **1. Phylogenetic bins.** The tree, pruned to the taxa present in
#' `counts`, is cut at depth \eqn{d = (D - }`max_distance`\eqn{)/2} below
#' its root, \eqn{D} the largest patristic distance between two of its tips
#' (iCAMP's default `d.cut.method = "maxpd"`). Each clade below the cut (a
#' node at depth \eqn{\ge d} whose parent is above it) is a "strict" bin, as
#' is each tip above the cut. Then, from the tips to the root, at each node
#' above the cut: if its children hold only bins that are still too small
#' (fewer than `min_bin_size` taxa), they are united, and the union is a
#' bin if it is large enough; if a child holds a small bin and another a
#' large one, the small bin joins the large bin whose own node (the node
#' it was formed at) is nearest. A small bin left at the root is a bin.
#' Bins are numbered in the order of their nodes in the tree (as iCAMP
#' numbers them); with `taxa_dm`, in the order of their first taxon.
#'
#' **2. Null model analysis in each bin.** For each pair of samples
#' \eqn{k, l} and each bin \eqn{b} either holds, with \eqn{p_{tk}} the
#' relative abundance of taxon \eqn{t} in sample \eqn{k} (of the sample's
#' whole total):
#'
#' * \eqn{\beta}MPD\eqn{_b = \sum_{s \in b} \sum_{t \in b} p_{sk} p_{tl}
#'   d_{st}}, against null values with the bin's taxa shuffled across the
#'   bin's tips (the "taxa shuffle" within the bin);
#' * Bray-Curtis \eqn{\textrm{BC}_b = \frac{1}{2} \sum_{t \in b} |p_{tk}
#'   - p_{tl}|}, against the same from null communities drawn from the
#'   whole table, as for [raup_crick_bray()].
#'
#' With `index = 'confidence'`, each statistic's index is \eqn{C =
#' n_< / n} when \eqn{n_< \ge n_>}, else \eqn{-n_> / n}, with \eqn{n_<} and
#' \eqn{n_>} the numbers of the \eqn{n} null values below and above the
#' observed one. With `index = 'ses_rc'`, \eqn{\beta}NRI \eqn{=
#' (\beta\textrm{MPD} - \overline{\textrm{null}}) / \textrm{sd}(\textrm{null})}
#' (0 when every null value equals the observed one) and RC \eqn{= 2(n_< +
#' n_=/2)/n - 1}.
#'
#' **3. Classes.** A bin's turnover in a pair is heterogeneous selection when
#' \eqn{\beta}MPD's index is above `conf_threshold` (or `nti_threshold`),
#' homogeneous selection when below minus it; otherwise dispersal
#' limitation when BC's index is above `conf_threshold` (or `rc_threshold`),
#' homogenizing dispersal when below minus it; otherwise drift. Inequalities
#' are strict, as in iCAMP.
#'
#' **4. Weights.** Each bin's class counts for the pair with weight
#' \eqn{w_b = (f_{bk} + f_{bl})/2}, \eqn{f_{bk}} the bin's share of sample
#' \eqn{k}; a process's importance for the pair is the sum of the weights
#' of the bins in its class (Ning et al. 2020, eq. 12). Over a group's
#' \eqn{m} pairs: the process's importance is the mean over the pairs
#' (eq. 13); its importance in bin \eqn{b} is \eqn{\sum w_b W_b / \sum w_b},
#' \eqn{W_b} 1 when bin \eqn{b} is in the process's class (eq. 11); and the
#' bin's contribution to it \eqn{\sum w_b W_b / m} (eq. 14).
#'
#' **Assumptions.** Within each bin, closely related taxa should have
#' similar niches (phylogenetic signal); check it with [phylo_signal()]
#' on a bin's taxa (the `taxa` part). Ning et al. used counts rarefied to
#' one depth.
#'
#' **Speed and memory.** Each draw shuffles each bin's taxa (one shuffle
#' per bin, for every pair) and draws one null community per sample, then
#' computes both statistics for every pair and bin either sample holds. For
#' \eqn{\beta}MPD, two passes over the bin's subtree give, for one sample,
#' every tip's abundance-weighted distance to the sample's taxa in the bin,
#' so each pair costs one lookup per taxon (with `taxa_dm`, every pair of
#' the two samples' taxa in the bin is read instead). A draw costs about
#' as much as one draw of [raup_crick_bray()] and one of [beta_nti()]
#' together, and no taxa \eqn{\times} taxa matrix is formed. Draws are
#' taken one after another, the samples, bins and pairs of each draw in
#' parallel; results are identical for any number of `cpus`, and a pair's
#' values don't depend on which other pairs are analysed. Memory grows
#' with the number of pairs times the bins they hold (about 50 bytes each;
#' pairs are processed in batches of about 512 MB, the draws repeated for
#' each batch); `groups` limits the pairs.
#'
#'
#' **Differences from iCAMP**
#'
#' Given the same bins and null values, the indices, classes, weights and
#' importances are iCAMP 1.9.1's `icamp.big()` and `icamp.bins()`, and
#' the bins are those of its `taxa.binphy.big()` (checked on its outputs);
#' the null draws differ (mieco's random numbers), so results differ by
#' Monte Carlo error. Other differences:
#'
#' * iCAMP's default `correct.special = TRUE` reassigns some bins of pairs
#'   in which one sample lacks the bin's taxa to selection, by a test of
#'   the other sample's MPD; mieco does not (its results are those of
#'   `correct.special = FALSE`). Such a bin's \eqn{\beta}MPD is 0 in every
#'   draw, so it is never selection here.
#' * For a bin of six taxa or fewer, iCAMP takes its shuffles from the
#'   complete set of permutations (as permute's `shuffleSet()` does), which
#'   may leave out the observed arrangement; mieco draws them at random from
#'   all permutations. The null distributions of very small bins differ
#'   slightly.
#' * `groups` restricts the analysis to pairs within groups; iCAMP analyses
#'   every pair and summarizes within groups (`icamp.bins(treat =)`), and
#'   can also summarize between groups. Its bootstrap comparison of groups
#'   (`icamp.boot()`), `phylo.metric = "bMNTD"`, the within-bin taxonomic
#'   null model, other dissimilarities than Bray-Curtis and `omit.option`
#'   are not offered.
#' * iCAMP roots an unrooted tree itself; mieco warns, and
#'   [root_midpoint()] roots it.
#'
#' @inheritSection mieco_split Splitting other analyses
#'
#' @references
#' `r mieco_refs('ning2020', 'stegen2013', 'stegen2015', 'webb2002', 'kembel2009')`
#'
#' @inheritSection documentation Input Types
#'
#' @family Community assembly
#' @seealso [assembly_processes()] for the whole-community framework;
#'   [phylo_signal()]; [icamp_plots].
#'
#' @export
#' @examples
#'     res <- icamp(ex_counts, ex_tree, min_bin_size = 2, n_draws = 99)
#'     res
#'     res$bins
#'     plot(res)
#'
icamp <- function (
    counts, tree = NULL, taxa_dm = NULL, groups = NULL, data = NULL,
    max_distance = 0.2, min_bin_size = 24L, index = 'confidence',
    nti_threshold = 1.96, rc_threshold = 0.95, conf_threshold = 0.975,
    n_draws = 1000L, margin = 1L, seed = 0L, split = NULL,
    cpus = n_cpus() ) {
  mieco_begin('icamp')
  if (!is.null(split)) return (split_run(environment()))
  icamp_core(
    counts, tree, taxa_dm, groups, data, max_distance, min_bin_size,
    index, nti_threshold, rc_threshold, conf_threshold, n_draws, margin,
    seed, cpus )
}



#------------------------------------------------------------------------------
# Internals.
#------------------------------------------------------------------------------

# The five processes, in ASSEMBLY_PROCESSES's order, as columns.
ICAMP_PROCESSES <- c(
  'homogeneous_selection', 'heterogeneous_selection',
  'homogenizing_dispersal', 'dispersal_limitation', 'drift' )


# `detail`, an internal hook for tests: also return every (pair, bin)
# slot's values (attribute `detail`).
icamp_core <- function (
    counts, tree, taxa_dm, groups, data, max_distance, min_bin_size,
    index, nti_threshold, rc_threshold, conf_threshold, n_draws, margin,
    seed, cpus, detail = FALSE ) {

  if (!is.null(tree) && !is.null(taxa_dm))
    stop_input('Give either `tree` or `taxa_dm`, not both.')
  use_dm <- !is.null(taxa_dm)

  index <- niche_match(index, c('confidence', 'ses_rc'), '`index`')
  for (a in c('nti_threshold', 'rc_threshold', 'conf_threshold', 'max_distance')) {
    v <- get(a)
    if (!is.numeric(v) || length(v) != 1 || !is.finite(v) || v < 0)
      stop_input('`', a, '` must be a single non-negative number.', arg = a)
  }
  if (conf_threshold > 1)
    stop_input('`conf_threshold` must be from 0 to 1.', arg = 'conf_threshold')
  if (!is.numeric(min_bin_size) || length(min_bin_size) != 1 || !is.finite(min_bin_size) ||
      min_bin_size < 1 || min_bin_size %% 1 != 0)
    stop_input('`min_bin_size` must be a whole number, 1 or more.', arg = 'min_bin_size')
  min_bin_size <- as.integer(min_bin_size)
  n_draws <- assembly_n_draws(n_draws, min = 2)

  validate_counts()
  validate_margin()
  if (!is.null(groups)) na_rule(environment(), 'counts', 'groups')
  validate_cpus()
  validate_seed()
  if (use_dm) tree <- NULL

  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'
  vals <- switch(get_matrix_package(counts), base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals)) stop_input('`counts` must be numeric.', arg = 'counts')
  if (any(vals %% 1 != 0, na.rm = TRUE))
    stop_input(
      '`counts` must be whole numbers (counts of individuals) for icamp(): ',
      'rarefy them first, with rarefy().', arg = 'counts' )
  remove('vals')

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
  if (n < 2) stop_input('`counts` must have at least two samples.', arg = 'counts')

  totals <- sample_totals(counts, margin)
  if (anyNA(totals) || any(totals > 2^31))
    stop_input('`counts` must have no missing values, and samples of at most 2^31 individuals.', arg = 'counts')
  ftot    <- sample_totals(counts, 3L - margin)
  present <- ftot > 0
  if (sum(present) < 1)
    stop_input('`counts` has no taxon present in any sample.', arg = 'counts')


  #--------------------------------------------------------
  # The distances among the taxa, and the bins.
  #--------------------------------------------------------
  epar <- echd <- elen <- NULL
  dm   <- numeric(0)
  if (use_dm) {
    dm  <- phylo_taxa_dm(taxa_dm, features, D, FALSE)$dm
    bns <- icamp_bins_dm(dm, D, present, max_distance, min_bin_size)
  }
  else {
    if (is.null(tree))
      stop_input(
        '`tree` or `taxa_dm` is required: a phylo object whose tips are the ',
        'taxa of `counts` (or a phyloseq, rbiom or TreeSummarizedExperiment ',
        'object that holds one), or the dissimilarities among the taxa.', arg = 'tree' )
    if (!inherits(tree, 'phylo') || is.null(tree$tip.label))
      stop_input('`tree` is not a valid phylo object.', arg = 'tree')
    if (is.null(features))
      stop_input('`counts` must have taxa names, to match them to the tips of `tree`.', arg = 'counts')
    if (is.null(tree$edge.length) || anyNA(tree$edge.length))
      stop_input('`tree` must have branch lengths, with none missing.', arg = 'tree')
    if (!is.numeric(tree$edge.length) || any(tree$edge.length < 0))
      stop_input('`tree` must not have negative branch lengths.', arg = 'tree')
    if (D >= 2L) {
      tr   <- philr_tree(tree, features)
      epar <- tr$edge_par
      echd <- tr$edge_child
      elen <- tr$edge_len
    }
    else philr_tree(tree, features) # for its error message, if any
    tree <- tree_check(tree)
    warn_unrooted(tree)
    bns  <- icamp_bins_tree(tree, features, present, max_distance, min_bin_size)
  }
  bin <- bns$bin
  K   <- max(bin, 0L)


  #--------------------------------------------------------
  # The pairs: all, or those within groups.
  #--------------------------------------------------------
  g     <- NULL
  pairs <- NULL
  ij    <- which(lower.tri(matrix(0, n, n)), arr.ind = TRUE)  # (row j, col i), i < j
  pgrp  <- NULL
  lev   <- NULL
  if (!is.null(groups)) {
    g     <- test_group_values(groups, data, n, samples, ref = '`counts`')$groups
    gi    <- as.character(g)
    pairs <- which(gi[ij[, 2]] == gi[ij[, 1]])
    if (length(pairs) == 0)
      stop_input('No group has two or more samples.', arg = 'groups')
    lev  <- if (is.factor(g)) levels(droplevels(g[ij[pairs, 2]])) else sort(unique(gi[ij[pairs, 2]]), method = 'radix')
    pgrp <- match(gi[ij[pairs, 2]], lev) - 1L
  }
  keep <- if (is.null(pairs)) seq_len(nrow(ij)) else pairs


  #--------------------------------------------------------
  # The null model analysis.
  #--------------------------------------------------------
  res <- .Call(
    C_icamp, counts, margin, bin - 1L, epar, echd, elen, dm,
    if (is.null(pairs)) NULL else as.double(pairs), pgrp,
    if (index == 'confidence') 0L else 1L,
    c(nti_threshold, rc_threshold, conf_threshold),
    n_draws, as.double(seed), as.integer(cpus), isTRUE(detail) )


  #--------------------------------------------------------
  # The parts.
  #--------------------------------------------------------
  lab <- if (is.null(samples)) as.character(seq_len(n)) else samples
  out_pairs <- data.frame(
    sample_1 = lab[ij[keep, 2]],
    sample_2 = lab[ij[keep, 1]],
    stringsAsFactors = FALSE )
  if (!is.null(g)) out_pairs$group <- g[ij[keep, 2]]
  imp <- res$importance
  for (c in seq_along(ICAMP_PROCESSES)) out_pairs[[ICAMP_PROCESSES[[c]]]] <- imp[, c]
  rownames(out_pairs) <- NULL

  # Groups: "all", then each group; the bins' sums come in that order
  # from C as the last row (all) and the first (groups).
  gnames <- c('all', lev)
  rows   <- if (is.null(g)) 1L else c(length(lev) + 1L, seq_along(lev))
  grp_of <- if (is.null(g)) rep('all', length(keep)) else as.character(g[ij[keep, 2]])

  mean_row <- function (sel, name) {
    m  <- imp[sel, , drop = FALSE]
    m  <- m[stats::complete.cases(m), , drop = FALSE]
    df <- data.frame(group = name, n_pairs = nrow(m), stringsAsFactors = FALSE)
    for (c in seq_along(ICAMP_PROCESSES))
      df[[ICAMP_PROCESSES[[c]]]] <- if (nrow(m)) mean(m[, c]) else NA_real_
    df
  }
  out_groups <- mean_row(rep(TRUE, length(keep)), 'all')
  for (l in lev) out_groups <- rbind(out_groups, mean_row(grp_of == l, l))
  rownames(out_groups) <- NULL

  n_taxa <- tabulate(bin[bin > 0], K)
  bs     <- res$bins
  bins_rows <- contrib_rows <- list()
  for (a in seq_along(rows)) {
    r  <- rows[[a]]
    m  <- bs[r, 1L, 7L]                       # pairs (non-empty)
    sw <- bs[r, seq_len(K), 1L]
    sc <- matrix(bs[r, seq_len(K), 2:6], K, 5L)
    pt <- sc / ifelse(sw > 0, sw, NA_real_)
    dom <- ifelse(sw > 0, max.col(replace(pt, is.na(pt), -1), ties.method = 'first'), NA_integer_)
    b1 <- data.frame(
      group = rep(gnames[[a]], K), bin = seq_len(K), n_taxa = n_taxa,
      abundance = if (m > 0) sw / m else rep(NA_real_, K),
      process = factor(ICAMP_PROCESSES[dom], levels = ICAMP_PROCESSES),
      stringsAsFactors = FALSE )
    b2 <- b1[c('group', 'bin', 'n_taxa', 'abundance')]
    for (c in seq_along(ICAMP_PROCESSES)) {
      b1[[ICAMP_PROCESSES[[c]]]] <- pt[, c]
      b2[[ICAMP_PROCESSES[[c]]]] <- if (m > 0) sc[, c] / m else NA_real_
    }
    bins_rows[[a]] <- b1
    contrib_rows[[a]] <- b2
  }
  out_bins    <- do.call(rbind, bins_rows)
  out_contrib <- do.call(rbind, contrib_rows)
  rownames(out_bins) <- rownames(out_contrib) <- NULL

  out_taxa <- data.frame(
    feature = if (is.null(features)) as.character(seq_len(D)) else features,
    bin     = ifelse(bin > 0L, bin, NA_integer_),
    stringsAsFactors = FALSE )

  out <- list(
    pairs = out_pairs, groups = out_groups, bins = out_bins,
    contributions = out_contrib, taxa = out_taxa )
  attr(out, 'index')          <- index
  attr(out, 'nti_threshold')  <- nti_threshold
  attr(out, 'rc_threshold')   <- rc_threshold
  attr(out, 'conf_threshold') <- conf_threshold
  attr(out, 'n_draws')        <- n_draws
  attr(out, 'max_distance')   <- max_distance
  attr(out, 'min_bin_size')   <- min_bin_size
  attr(out, 'cut')            <- bns$cut
  if (isTRUE(detail)) {
    d <- as.data.frame(res$detail)
    d$pair <- keep[d$pair]
    attr(out, 'detail') <- d
  }
  out <- new_mieco(out, 'icamp')
  set_mieco(out, title = 'Community Assembly by Phylogenetic Bin (iCAMP)')
}


# The bins of the taxa from a tree: list(bin (one per taxon of `features`,
# 1 .. K, 0 for taxa not present), cut).
icamp_bins_tree <- function (tree, features, present, max_distance, min_bin_size) {

  D    <- length(features)
  tips <- as.character(tree$tip.label)
  keep <- tips %in% features[present]
  bin  <- integer(D)

  if (sum(keep) == 1L) {
    bin[present] <- 1L
    return (list(bin = bin, cut = 0))
  }
  pr <- .Call(C_prune_tree, tree$edge, tree$edge.length, length(tips), keep, FALSE)
  nt <- length(pr[[4]])
  bb <- .Call(
    C_icamp_bins, pr[[1]], as.double(pr[[2]]), nt, as.double(max_distance),
    as.integer(min_bin_size) )
  lab <- match(bb$label, sort(unique(bb$label)))
  bin[match(tips[pr[[4]]], features)] <- lab
  list(bin = bin, cut = bb$cut)
}


# The bins from the dissimilarities among the taxa (`dm`, packed, over the
# D taxa): those of the average-linkage (UPGMA) tree of the taxa present,
# whose patristic distances are its merge heights.
icamp_bins_dm <- function (dm, D, present, max_distance, min_bin_size) {

  idx <- which(present)
  m   <- length(idx)
  bin <- integer(D)
  if (m == 1L) {
    bin[idx] <- 1L
    return (list(bin = bin, cut = 0))
  }
  d  <- if (m == D) dm else tri_subset(dm, D, idx)
  attr(d, 'Size')  <- m
  attr(d, 'Diag')  <- FALSE
  attr(d, 'Upper') <- FALSE
  class(d) <- 'dist'
  hc <- stats::hclust(d, method = 'average')

  # The tree: tips 1 .. m, merge k is node m + k (the root, m + m - 1, is
  # found by C_icamp_bins()); a node sits at half its merge height.
  h    <- hc$height / 2
  node <- function (v) ifelse(v < 0, -v, m + v)
  ht   <- function (v) ifelse(v < 0, 0, h[pmax(v, 1L)])
  par  <- rep(m + seq_len(m - 1L), 2L)
  chd  <- c(node(hc$merge[, 1L]), node(hc$merge[, 2L]))
  len  <- rep(h, 2L) - c(ht(hc$merge[, 1L]), ht(hc$merge[, 2L]))
  edge <- cbind(as.integer(par), as.integer(chd))
  bb <- .Call(C_icamp_bins, edge, pmax(as.double(len), 0), m, as.double(max_distance),
              as.integer(min_bin_size))
  bin[idx] <- match(bb$label, unique(bb$label))  # in the order of their first taxon
  list(bin = bin, cut = bb$cut)
}



#------------------------------------------------------------------------------
# Printing, parts, and the plots.
#------------------------------------------------------------------------------

print_mieco_icamp <- function (x, n = NULL, width = NULL, digits = 3L, ...) {
  cat(plot_title(x, 'iCAMP'), '\n', sep = '')
  K     <- max(c(0L, x$taxa$bin), na.rm = TRUE)
  index <- attr(x, 'index', exact = TRUE)
  cat(sprintf(
    '%d bin%s (max_distance %s, at least %d taxa); %s; %d draws\n',
    K, if (K == 1L) '' else 's', format(attr(x, 'max_distance', exact = TRUE)),
    as.integer(attr(x, 'min_bin_size', exact = TRUE)),
    if (identical(index, 'ses_rc'))
      sprintf('betaNRI beyond %s, RC beyond %s',
              format(attr(x, 'nti_threshold', exact = TRUE)), format(attr(x, 'rc_threshold', exact = TRUE)))
    else sprintf('confidence above %s', format(attr(x, 'conf_threshold', exact = TRUE))),
    as.integer(attr(x, 'n_draws', exact = TRUE)) ))
  cat('Relative importance of each process, the mean over pairs:\n')
  gr   <- x$groups
  head <- sprintf('A data.frame: %d %s %d', nrow(gr), print_sym()$times, length(gr))
  cat(print_table_lines(gr, head, n = n, width = width, digits = digits), sep = '\n')
  cat(sprintf('Pairs ($pairs): %d; also $bins, $contributions, $taxa\n', nrow(x$pairs)))
  invisible(x)
}


as_data_frame_mieco_icamp <- function (x, part = 'pairs', ...) list_part(x, part)
has_parts_mieco_icamp     <- has_list_part


#' Plots of iCAMP Results
#'
#' `plot()` of an [icamp()] result draws [plot_bar()] by default: a stacked
#' bar of the five processes' mean relative importance for each group (or
#' for all the pairs), as Ning et al. (2020) show them. [plot_heatmap()]
#' shows the bins (rows, the most abundant at the top) by the processes
#' (columns), each tile shaded by the process's relative importance in the
#' bin's turnovers, with the bin's dominant process outlined.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `group`: For [plot_heatmap()]: whose bins, a value of the `group`
#'   column of the `bins` part. Default: `"all"`, all the pairs.
#' * `n_bins`: For [plot_heatmap()]: how many bins to show, the most
#'   abundant. Default: `30`.
#' * `col`: For [plot_heatmap()]: its scale, a gradient's name
#'   ([list_gradients()], such as `"roma"`; `"-roma"` reverses it) or
#'   colours. Default: `"blues"`.
#' * `...`: Passed on to [graphics::barplot()] or
#'   [graphics::plot.default()], such as `main`, `ylab` or `sub`.
#'
#' @return `x`, invisibly.
#'
#' @seealso [icamp()], [mieco_plots], [plot.mieco()]
#'
#' @name icamp_plots
#' @examples
#'     res <- icamp(ex_counts, ex_tree, min_bin_size = 2, n_draws = 99)
#'     plot(res)
#'     plot_heatmap(res)
NULL


# A split result without `groups`: a bar per level (plot_split_merged()).
split_merge_mieco_icamp <- function (x, type) {
  fits <- attr(x, 'fits', exact = TRUE)
  tabs <- lapply(fits, function (f) f$groups)
  if (any(vapply(tabs, nrow, 0L) > 1L)) return (NULL)
  function (nms) {
    rows <- split_merge_rows(tabs, nms)
    y    <- fits[[1L]]
    y$groups <- rbind(rows[1L, ], rows)  # the first is for all the groups
    y['taxa'] <- list(NULL)
    y
  }
}


# The plots of icamp() results (?icamp_plots).
plot_mieco_icamp <- function (
    x, type = c('bar', 'heatmap'), group = 'all', n_bins = 30, col = NULL, ...) {

  type <- match.arg(type)
  args <- list(...)
  cols <- ASSEMBLY_COLOURS
  labs <- gsub('_', ' ', ICAMP_PROCESSES)
  main <- plot_title(x, 'iCAMP')

  if (type == 'bar') {
    gr <- x$groups
    if (nrow(gr) > 1) gr <- gr[-1, , drop = FALSE]  # the groups
    m <- t(as.matrix(gr[, ICAMP_PROCESSES, drop = FALSE]))
    m[is.na(m)] <- 0
    colnames(m) <- gr$group
    if (nrow(gr) == 1 && identical(as.character(gr$group), 'all')) colnames(m) <- 'All pairs'
    b   <- panel_bars(m)
    nms <- colnames(b$values)
    # (The levels of a split have bins of their own.)
    how <- icamp_index_note(x)
    if (!is.null(x$taxa) && !panel_is_one()) how <- sprintf('%d bins; %s', max(c(0L, x$taxa$bin), na.rm = TRUE), how)
    mp  <- plot_do(
      graphics::barplot, c(list(b$values), args),
      c(list(col = cols, border = NA, ylim = c(0, 1), las = 1,
             ylab = 'Relative importance', main = main,
             names.arg = nms, axisnames = FALSE, caption = how), if (!is.null(b$xlim)) list(xlim = b$xlim)),
      xcat = b$xcat, legend = plot_legend_spec('right', rev(labs), fill = rev(cols)) )
    if (is.null(b$xcat) && plot_x_axis(args)) plot_axis(1, at = mp, labels = nms, tick = FALSE)
    return (invisible(x))
  }

  # Heatmap: the group's bins by the processes.
  if (!is.character(group) || length(group) != 1 || is.na(group) || !group %in% x$bins$group)
    stop_input('`group` must be one of ', paste0('"', unique(x$bins$group), '"', collapse = ', '), '.', arg = 'group')
  nb  <- plot_count(n_bins, 'n_bins')
  if (nb < 1) stop_input('`n_bins` must be at least 1.', arg = 'n_bins')
  b   <- x$bins[x$bins$group == group & !is.na(x$bins$abundance) & x$bins$abundance > 0, , drop = FALSE]
  b   <- b[order(-b$abundance, b$bin), , drop = FALSE]
  n_all <- nrow(b)
  b   <- utils::head(b, nb)
  kk  <- nrow(b)
  pal <- scale_colors(col, 65L, name = 'blues')
  rl  <- sprintf('Bin %d (%d, %s%%)', b$bin, b$n_taxa, format(round(100 * b$abundance, 1), nsmall = 1, trim = TRUE))
  y   <- rev(seq_len(kk))
  cap <- sprintf('%sShade: relative importance in the bin; outline: the dominant process. %s',
                 if (group != 'all') sprintf('Pairs within group %s. ', group) else '',
                 if (kk < n_all) sprintf('The %d most abundant of %d bins (taxa, abundance).', kk, n_all)
                 else '(Taxa, abundance.)')

  opar <- graphics::par('mai')
  on.exit(graphics::par(mai = opar))
  mai <- graphics::par('mai')
  mai[2L] <- max(mai[2L], max(graphics::strwidth(rl, 'inch', cex = 0.8), 0) + 0.3)
  graphics::par(mai = mai)

  plot_do(
    graphics::plot.default, c(list(0, 0), args),
    list(type = 'n', xaxt = 'n', yaxt = 'n', xlim = c(0.5, 5.5),
         ylim = c(0.5, max(kk, 1) + 0.5), main = main, xlab = '', ylab = '',
         caption = cap, bty = 'n') )
  if (kk) {
    m <- as.matrix(b[, ICAMP_PROCESSES, drop = FALSE])
    for (j in seq_len(kk)) {
      v    <- m[j, ]
      fill <- ifelse(is.na(v), 'white', pal[1L + round(pmin(pmax(v, 0), 1) * (length(pal) - 1L))])
      graphics::rect(1:5 - 0.5, y[[j]] - 0.5, 1:5 + 0.5, y[[j]] + 0.5, col = fill, border = 'white')
      d <- match(as.character(b$process[[j]]), ICAMP_PROCESSES)
      if (!is.na(d))
        graphics::rect(d - 0.45, y[[j]] - 0.45, d + 0.45, y[[j]] + 0.45, border = PLOT_HIGHLIGHT, lwd = 2)
    }
    plot_axis(2, at = y, labels = rl, tick = FALSE, las = 1, cex.axis = 0.8)
  }
  plot_axis(1, at = 1:5, labels = labs, tick = FALSE, cex.axis = 0.8)
  invisible(x)
}


# The plots' note on the index.
icamp_index_note <- function (x) {
  if (identical(attr(x, 'index', exact = TRUE), 'ses_rc'))
    sprintf('|betaNRI| > %s, |RC| > %s', format(attr(x, 'nti_threshold', exact = TRUE)),
            format(attr(x, 'rc_threshold', exact = TRUE)))
  else sprintf('confidence > %s', format(attr(x, 'conf_threshold', exact = TRUE)))
}
