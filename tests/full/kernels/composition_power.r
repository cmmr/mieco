# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/composition_power.r, for the tests alone: README.md, here.

# For the tests: HMP's estimates and Xmcupo of given counts (samples x
# taxa), as Xmcupo.sevsample() (replace = FALSE) or with the zero
# replacement of Xmcupo.statistics.Hnull.Ha() (replace = TRUE).
composition_xmcupo <- function (counts, groups, replace = FALSE) {
  g <- sorted_factor(groups)
  X <- as.matrix(counts)
  storage.mode(X) <- 'double'
  dimnames(X) <- NULL
  .Call(C_xmcupo, X, as.integer(g) - 1L, nlevels(g), replace)
}
