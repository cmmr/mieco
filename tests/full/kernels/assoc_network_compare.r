# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Comparing two association networks, as NetCoMi's netCompare() does,
# written from the papers cited and NetCoMi's documentation and outputs
# (no NetCoMi or igraph source was read). See plans/assoc_network.md.
#
# From R/assoc_network_compare.r, for the tests alone: README.md, here.

# The Jaccard index of two sets (logical vectors over the same features),
# and the probabilities of an index at most and at least as large by
# chance, as Real & Vargas (1996) derive them: each of the n features in
# either set is in both with probability 1/3, so the number shared is
# Binomial(n, 1/3), and J is that number over n. Two empty sets give J = 0
# and probabilities 1 (as NetCoMi).
network_jaccard <- function (a, b) {
  k <- sum(a & b)
  u <- sum(a | b)
  list(
    jaccard   = if (u == 0L) 0 else k / u,
    p_less    = core_pbinom(k, u, 1/3),
    p_greater = core_pbinom(k - 1, u, 1/3, lower.tail = FALSE) )
}
