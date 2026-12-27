# Copyright 2020 Yingfan Wang, Haiyang Huang, Cynthia Rudin, Yaron Shaposhnik
# Changes Copyright 2026 mieco authors
#
# pacmap() follows the Python package pacmap 0.9.1 (pacmap/pacmap.py:
# PaCMAP.decide_num_pairs(), generate_pair() and pacmap()), modified for
# mieco as described in src/core/pacmap.c and in "Differences from PaCMAP"
# below. pacmap is covered by this license:
#
#   Licensed under the Apache License, Version 2.0 (the "License");
#   you may not use this file except in compliance with the License.
#   You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
#   Unless required by applicable law or agreed to in writing, software
#   distributed under the License is distributed on an "AS IS" BASIS,
#   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or
#   implied. See the License for the specific language governing
#   permissions and limitations under the License.
#
# From R/pacmap.r, for the tests alone: README.md, here.

# `n_iters` as c(phase 1, phase 2, phase 3, total to run): a total runs
# the schedule (100, 100, rest) for that many iterations.
pacmap_phases <- function (n_iters) {

  msg <- '`n_iters` must be a whole number of at least 0, or three of them.'
  if (!is.numeric(n_iters) || !length(n_iters) %in% c(1L, 3L))
    stop_input(msg, arg = 'n_iters')
  n_iters <- vapply(n_iters, ord_arg, integer(1), msg = msg, whole = TRUE)

  if (length(n_iters) == 3) {
    total <- sum(as.double(n_iters))
    if (total > .Machine$integer.max) stop_input(msg, arg = 'n_iters')
    return (c(n_iters, as.integer(total)))
  }

  c(100L, 100L, max(n_iters - 200L, 0L), n_iters)
}

# PaCMAP.decide_num_pairs(): the numbers of neighbour, mid-near and
# further pairs per sample, for n >= 2 samples. Mid-near pairs are then
# capped at n - 6, so that each can draw 6 new candidates.
pacmap_counts <- function (n, n_neighbors, mn_ratio, fp_ratio) {

  # round() halves to even, as Python's round() does.
  n_mn <- round(n_neighbors * mn_ratio)
  n_fp <- round(n_neighbors * fp_ratio)

  n_nb <- min(n_neighbors, n - 1)
  n_fp <- min(n_fp, n - 1 - n_nb)
  n_mn <- min(n_mn, n - 1)

  if (n_nb + n_mn + n_fp >= n) {
    r    <- n / (1 + mn_ratio + fp_ratio)
    n_nb <- floor(r)
    n_mn <- floor(r * mn_ratio)
    n_fp <- floor(r * fp_ratio)
  }

  # After the rearrangement, n_nb + n_fp < n unless r * mn_ratio, rounded,
  # floors to 0 when it shouldn't: guard against that, where PaCMAP would
  # hang drawing further pairs.
  n_fp <- min(n_fp, n - 1 - n_nb)

  if (n_nb < 1 || n_fp < 1)
    stop_input(
      'Too few samples (', n, ') for PaCMAP: with these `n_neighbors`, ',
      '`mn_ratio` and `fp_ratio`, each sample would get no ',
      if (n_nb < 1) 'neighbour' else 'further', ' pairs.', arg = 'n_neighbors' )

  n_mn <- max(min(n_mn, n - 6), 0)

  as.integer(c(n_nb, n_mn, n_fp))
}

# The pairs: list(nb, mn, fp) of 0-based partners, sample-major. `draws`,
# for the tests, is NULL (PCG draws from `seed`) or list(mn, fp) of n x L
# matrices of 0-based draws, one row per sample.
pacmap_pairs <- function (dm, n, counts, seed, draws, cpus) {

  extra <- as.integer(min(counts[[1]] + 50L, n - 1L))

  if (!is.null(draws))
    draws <- lapply(draws, function (m) as.integer(t(m)))

  .Call(
    C_pacmap_pairs, dm, n, c(counts[[1]], extra, counts[[2]], counts[[3]]),
    seed, draws, cpus )
}
