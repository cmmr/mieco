# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/philr.r, for the tests alone: README.md, here.

# The tree as C_philr_tree() makes it (see src/core/philr.c), for the features
# `features` (in the count table's order), plus:
#   col:    each node's 0-based column;
#   names:  the coordinates' names, in column order;
#   phylo:  the tree used, tips in the features' order, internal nodes
#           numbered in column order.
philr_tree <- function (tree, features) {

  if (is.null(tree))
    stop_input(
      '`tree` is required: a phylo object whose tips are the features of ',
      '`counts` (or a phyloseq, rbiom, TreeSummarizedExperiment or moxi ',
      'object that holds one).', arg = 'tree' )

  tree <- moxi_tree(tree)
  if (!inherits(tree, 'phylo') || !is.matrix(tree$edge) || ncol(tree$edge) != 2L ||
      is.null(tree$tip.label) || nrow(tree$edge) < 1L)
    stop_input('`tree` is not a valid phylo object.', arg = 'tree')

  if (is.null(features))
    stop_input(
      '`counts` must have feature names, to match them to the tips of `tree`.', arg = 'counts' )

  tips <- as.character(tree$tip.label)
  if (anyDuplicated(features))
    stop_input('`counts` has duplicated feature names: ',
      dQuote(features[anyDuplicated(features)], FALSE), '.', arg = 'counts')
  if (anyDuplicated(tips))
    stop_input('`tree` has duplicated tip labels: ',
      dQuote(tips[anyDuplicated(tips)], FALSE), '.', arg = 'tree')

  missing <- setdiff(features, tips)
  if (length(missing))
    stop_input(
      length(missing), ' feature', if (length(missing) > 1) 's', ' of `counts` ',
      if (length(missing) > 1) 'are' else 'is', ' not in `tree`: ',
      paste(dQuote(utils::head(missing, 5), FALSE), collapse = ', '),
      if (length(missing) > 5) sprintf(', and %d more', length(missing) - 5), '.' )

  edge <- tree$edge
  if (!is.integer(edge)) {
    if (!is.numeric(edge) || any(edge %% 1 != 0, na.rm = TRUE))
      stop_input('`tree` is not a valid phylo object: malformed edge matrix.', arg = 'tree')
    edge <- matrix(as.integer(edge), ncol = 2L)
  }

  len <- tree$edge.length
  if (!is.null(len)) {
    if (!is.numeric(len))
      stop_input('`tree`\'s branch lengths must be numbers.', arg = 'tree')
    len <- as.double(len)
  }

  ntip <- length(tips)
  feat <- match(tips, features) - 1L
  feat[is.na(feat)] <- -1L

  tr <- .Call(C_philr_tree, edge, len, ntip, feat)

  D  <- length(features)
  ni <- D - 1L

  # Columns: the input's node numbers, unless the tree changed.
  tr$col <- if (tr$modified) seq_len(ni) - 1L else rank(tr$orig, ties.method = 'first') - 1L


  # Names: the node labels when every node has a distinct one.
  nm  <- NULL
  lab <- tree$node.label
  if (!is.null(lab) && length(lab) == as.integer(tree$Nnode)) {
    lab  <- as.character(lab)
    base <- lab[ifelse(tr$orig > 0L, tr$orig, tr$ladder) - ntip]
    nm   <- ifelse(tr$orig > 0L, base, paste0(base, '.', tr$rung))
    if (anyNA(base) || !all(nzchar(base)) || anyDuplicated(nm)) nm <- NULL
  }
  if (is.null(nm)) nm <- paste0('n', tr$col + 1L)

  tr$names <- character(ni)
  tr$names[tr$col + 1L] <- nm


  # The tree used: tip f + 1 is feature f; node D + k is column k.
  ape_id <- function (id) ifelse(id < D, id + 1L, D + 1L + tr$col[pmax(id - D, 0L) + 1L])
  phy <- list(
    edge      = cbind(ape_id(tr$edge_par), ape_id(tr$edge_child)),
    Nnode     = ni,
    tip.label = features )
  if (!is.null(len)) phy$edge.length <- tr$edge_len
  phy$node.label <- tr$names
  tr$phylo <- structure(phy, class = 'phylo', order = 'cladewise')

  tr
}
