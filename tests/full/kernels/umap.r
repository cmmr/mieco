# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/umap.r, for the tests alone: README.md, here.

# The a and b parameters of the curve 1 / (1 + a * d^(2b)): a least-squares
# fit, in C, to 1 below min_dist and exp(-(d - min_dist) / spread) beyond,
# the target defined by McInnes et al. (2018).
umap_ab <- function (spread, min_dist) {
  ab <- .Call(C_umap_ab, as.double(spread), as.double(min_dist))
  c(a = ab[[1]], b = ab[[2]])
}
