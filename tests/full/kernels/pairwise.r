# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/pairwise.r, for the tests alone: README.md, here.

#------------------------------------------------------------------------------
# The permutations of the samples `idx` (increasing) induced by a matrix of
# permutations of 1:n (one per row): each sample of `idx` is sent where the
# permutation's cycle through it first meets another sample of `idx`. This is
# a permutation of the pair's samples, uniformly distributed when the full
# one is, and it stays within strata when the full one does. Returns a
# matrix with one permutation of 1:length(idx) per row.
#------------------------------------------------------------------------------
induced_perms <- function (perms, idx) {

  n   <- ncol(perms)
  hit <- logical(n)
  hit[idx] <- TRUE

  if (nrow(perms) == 0) return (matrix(integer(0), 0, length(idx)))

  # All of a pair's samples, in every permutation, step together.
  rows <- rep(seq_len(nrow(perms)), each = length(idx))
  to   <- perms[cbind(rows, rep(idx, nrow(perms)))]
  out  <- !hit[to]
  while (any(out)) {
    to[out]  <- perms[cbind(rows[out], to[out])]
    out[out] <- !hit[to[out]]
  }

  pos <- integer(n)
  pos[idx] <- seq_along(idx)
  matrix(pos[to], nrow = nrow(perms), byrow = TRUE)
}

# The seed for pair k: see C_pair_seed() in src/core/permute.c.
pair_seed <- function (seed, k)
  .Call(C_pair_seed, as.integer(seed), as.integer(k))
