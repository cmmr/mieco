# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/root_midpoint.r, for the tests alone: README.md, here.

# Warns when the root that mieco's tree walks use (node Ntip + 1) has three
# or more children and isn't at the tree's midpoint: an unrooted tree, whose
# results depend on where its Newick text starts.
warn_unrooted <- function (tree) {

  edge <- tree$edge
  len  <- tree$edge.length
  if (is.null(len) || !is.matrix(edge) || nrow(edge) != length(len)) return (invisible())

  storage.mode(edge) <- 'integer'
  storage.mode(len)  <- 'double'
  b <- .Call(C_root_balance, edge, len, length(tree$tip.label))

  if (length(b) == 3L && b[[1]] >= 3 && b[[2]] - b[[3]] > 1e-8 * abs(b[[2]]))
    warning(
      '`tree` looks unrooted: its root has ', b[[1]], ' children and is not ',
      'at the midpoint, so the result depends on where the tree was rooted. ',
      'Root it first, e.g. with root_midpoint().', call. = FALSE )

  invisible()
}
