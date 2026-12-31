# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/mantel.r, for the tests alone: README.md, here.

#------------------------------------------------------------------------------
# stats::dist(m) for a finite, numeric matrix `m`: Euclidean distances
# between its rows, in the same order, with the same labels, and the same
# bits on every platform: mieco's C, which rounds each operation, as
# stats::dist()'s C does on x86-64. Elsewhere a compiler may fuse its
# `dist += dev * dev` into one multiply-add (clang does on Apple silicon),
# which moves distances that should tie apart, and so changes ranks
# (method = 'spearman'). Not in R arithmetic either: R's vectorised sqrt()
# is not correctly rounded in some Windows builds (R 4.5.3, R 3.6.3). Nor
# is the C library's sqrt() on Windows (mingw-w64), which a build at -O0
# (devtools::load_all(), covr) calls: hence C_coord_dist()'s sqrt_cr().
#------------------------------------------------------------------------------
coord_dist <- function (m) {
  storage.mode(m) <- 'double'
  structure(
    .Call(C_coord_dist, m), Size = nrow(m), Labels = rownames(m),
    Diag = FALSE, Upper = FALSE, method = 'euclidean', class = 'dist' )
}
