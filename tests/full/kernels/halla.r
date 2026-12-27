# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# halla() ports HAllA 0.8.40 (Ghazi et al. 2022; MIT, Copyright (c) 2019
# Harvard School of Public Health) and SciPy 1.18.1's hierarchical
# clustering (BSD-3): see src/core/halla.c and inst/COPYRIGHTS. The pairwise
# correlations are cross_assoc()'s (src/core/cross_assoc.c).
#
# From R/halla.r, for the tests alone: README.md, here.

# SciPy's linkage method codes (_LINKAGE_METHODS).
HALLA_LINKAGES <- c(single = 0L, complete = 1L, average = 2L, weighted = 6L)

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
