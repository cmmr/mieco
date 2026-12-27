# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# icamp() is written from Ning et al. (2020) and iCAMP 1.9.1's documentation
# and outputs (iCAMP is GPL: none of its source was read; see
# plans/icamp.md). The binning is C_icamp_bins() (src/core/icamp.c), the null
# model analysis C_icamp() (src/core/assembly.c, beside the kernels of
# beta_nti() and raup_crick_bray() it shares).
#
# From R/icamp.r, for the tests alone: README.md, here.

# The five processes, as columns.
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
      min_bin_size < 1 || min_bin_size %% 1 != 0 || min_bin_size > .Machine$integer.max)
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
        'taxa of `counts` (or a phyloseq, rbiom, TreeSummarizedExperiment or ',
        'moxi object that holds one), or the dissimilarities among the taxa.', arg = 'tree' )
    tree <- moxi_tree(tree)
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
  attr(d, 'Size') <- m
  hc <- hclust_core(d, 'average')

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
