# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# phylo_signal() is written from Stegen et al. (2012, 2013) and the papers
# that followed them (see plans/phylo_signal.md). iCAMP's dniche() (GPL)
# was run only to check its outputs. The optima and the patristic
# distances are in src/core/phylo_signal.c; the correlogram is
# mantel_correlogram()'s (correlogram_core()).
#
# From R/phylo_signal.r, for the tests alone: README.md, here.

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
      'taxa of `counts` (or a phyloseq, rbiom, TreeSummarizedExperiment or ',
      'moxi object that holds one), or the dissimilarities among the taxa.', arg = 'tree' )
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
