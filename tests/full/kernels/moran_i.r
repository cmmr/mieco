# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/moran_i.r, for the tests alone: README.md, here.

# libpysal's sums of the transformed weights, s0, s1 and s2, of the matrix `w`.
moran_sums <- function (w, style) {
  storage.mode(w) <- 'double'
  .Call(C_moran_weights, w, nrow(w), FALSE, match(style, c('row', 'binary', 'variance', 'none')) - 1L)$s
}
