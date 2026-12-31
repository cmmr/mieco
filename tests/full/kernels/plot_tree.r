# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/plot_tree.r, for the tests alone: README.md, here.

#------------------------------------------------------------------------------
# The walk of a tree, for coda_dendrogram() (the core's plot_tree() has its own). `tree` has been
# through tree_check(). Returns C_tree_layout()'s list (see src/core/plot_tree.c):
# pre, parent, edge, y, lo, hi, depth, height, x, first, last, each indexed
# by node number.
#------------------------------------------------------------------------------
tree_walk <- function (tree) {
  N    <- length(tree$tip.label) + as.integer(tree$Nnode)
  rlen <- tree$root.edge
  rlen <- if (is.numeric(rlen) && length(rlen) == 1L && is.finite(rlen)) as.double(rlen) else 0
  .Call(C_tree_layout, tree$edge, tree$edge.length, N, rlen)
}
