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



#' Pairwise Controlled Manifold Approximation (PaCMAP)
#'
#' Ordinates samples from their distances, for plotting beta diversity, by
#' placing near neighbours in `dm` near each other on the plot while keeping
#' clusters that are far apart in `dm` apart. A parallel C port of the
#' `PaCMAP` Python package (Wang et al. 2021) that works from `dm` directly.
#'
#' @inheritParams documentation
#' @inheritParams split_ordination
#'
#' @param dm  A `dist` object, such as from [beta_div()] or [bray()], or a
#'        symmetric numeric matrix of distances. Must not contain `NA`s.
#'
#' @param n_axes   The number of dimensions. Default: `2`
#'
#' @param n_neighbors   How many nearest neighbours of each sample (not
#'        counting the sample itself) to pull close. Reduced for small
#'        numbers of samples; see "Pairs" below. Default: `10`
#'
#' @param mn_ratio   How many mid-near pairs to sample per sample, as a
#'        multiple of `n_neighbors`. Mid-near pairs hold together samples
#'        that are moderately close, keeping the global structure.
#'        Default: `0.5`
#'
#' @param fp_ratio   How many further pairs to sample per sample, as a
#'        multiple of `n_neighbors`. Further pairs push apart samples that
#'        are not neighbours. Default: `2`
#'
#' @param n_iters   The number of iterations: a single number, the total, run
#'        as phases of 100, 100, and the rest (so shorter runs stop part way
#'        through the schedule), or three numbers, the lengths of the three
#'        phases, as PaCMAP's `num_iters`. Default: `450` (phases of 100,
#'        100 and 250). `0` returns the starting layout.
#'
#' @param init   The starting coordinates: `"pcoa"` (the default),
#'        `"random"`, or a numeric matrix with one row per sample and
#'        `n_axes` columns. See "Starting coordinates" below.
#'
#' @param learning_rate   The learning rate (step size) of the Adam
#'        optimizer. Default: `1`
#'
#' @param seed   An integer seed for the random parts of the method: the
#'        mid-near and further pairs, and random starting coordinates. The
#'        same seed gives the same result. Default: `0`
#'
#' @return A numeric matrix with one row per sample and one column per
#'   dimension, named `"PaCMAP1"`, `"PaCMAP2"`, etc., as described in
#'   "Ordination result" below. `method` is `"pacmap"`; `eig` and `prop` are
#'   `NA`, as PaCMAP has no eigenvalues. Then come:
#'
#'   * `init`: How the starting coordinates were chosen: `"pcoa"`,
#'     `"random"`, or `"matrix"` (given in `init`); `"none"` for fewer than
#'     2 samples, which are placed at 0.
#'   * `n_iters`: The number of iterations run.
#'   * `n_neighbors`, `n_mid_near`, `n_further`: The numbers of neighbour,
#'     mid-near and further pairs used per sample.
#'   * `mn_ratio`, `fp_ratio`: The ratios given.
#'
#' @details
#'
#' **Method**
#'
#' PaCMAP (Wang et al. 2021) attracts and repels three kinds of pairs of
#' samples, with weights that change over the course of the fit.
#'
#' 1. **Neighbour pairs.** The `n_neighbors + 50` nearest neighbours of each
#'    sample \eqn{i} are found exactly from `dm` (ties go to the sample that
#'    comes first). Each distance \eqn{d_{ij}} is scaled to
#'    \eqn{d_{ij}^2 / (\sigma_i \sigma_j)}, where \eqn{\sigma_i} is the mean
#'    distance from \eqn{i} to its 4th, 5th and 6th neighbours, and the
#'    `n_neighbors` neighbours with the smallest scaled distances are paired
#'    with \eqn{i}.
#' 2. **Mid-near pairs.** For each of sample \eqn{i}'s mid-near pairs, 6
#'    other samples are drawn at random, and the second closest of them to
#'    \eqn{i} is paired with it.
#' 3. **Further pairs.** Samples drawn at random, other than \eqn{i}'s
#'    neighbour pairs, are paired with \eqn{i}.
#' 4. **Layout.** With \eqn{\tilde d_{ij} = 1 + \|y_i - y_j\|^2} on the plot,
#'    the loss is the sum of \eqn{w_{NB} \tilde d_{ij} / (10 + \tilde d_{ij})}
#'    over neighbour pairs, \eqn{w_{MN} \tilde d_{ij} / (10000 + \tilde
#'    d_{ij})} over mid-near pairs, and \eqn{w_{FP} / (1 + \tilde d_{ij})}
#'    over further pairs. In the first phase, \eqn{w_{MN}} falls linearly
#'    from 1000 towards 3, with \eqn{w_{NB} = 2}, \eqn{w_{FP} = 1}; in the
#'    second, \eqn{w_{NB} = w_{MN} = 3}, \eqn{w_{FP} = 1}; in the third,
#'    \eqn{w_{NB} = w_{FP} = 1} and mid-near pairs are dropped. Each
#'    iteration computes every sample's gradient, then moves all of them by
#'    the Adam optimizer (\eqn{\beta_1 = 0.9}, \eqn{\beta_2 = 0.999},
#'    \eqn{\epsilon = 10^{-7}}). Finally, the coordinates are centered, and
#'    each axis is flipped so that its largest absolute coordinate is
#'    positive.
#'
#'
#' **Pairs**
#'
#' As in PaCMAP, `round(n_neighbors * mn_ratio)` mid-near and
#' `round(n_neighbors * fp_ratio)` further pairs are used per sample (rounding
#' halves to even). With \eqn{n} samples, `n_neighbors` is reduced to at most
#' \eqn{n - 1}, the further pairs to at most \eqn{n - 1 -} `n_neighbors`, and
#' the mid-near pairs to at most \eqn{n - 1}; if all three together still
#' come to \eqn{n} or more, they are set to \eqn{\lfloor r \rfloor},
#' \eqn{\lfloor r \cdot} `mn_ratio` \eqn{\rfloor} and \eqn{\lfloor r \cdot}
#' `fp_ratio` \eqn{\rfloor}, with \eqn{r = n / (1 + } `mn_ratio` \eqn{+}
#' `fp_ratio`\eqn{)}. If that leaves no neighbour or no further pairs, it is
#' an error, as in PaCMAP: with the defaults, PaCMAP needs at least 4
#' samples. Then, because each mid-near pair needs 6 new candidates, there
#' are at most \eqn{n - 6} mid-near pairs.
#'
#'
#' **Starting coordinates**
#'
#' * `"pcoa"`: The first `n_axes` axes of [pcoa()], times 0.01. For
#'   Euclidean distances between samples with more than 100 features, this
#'   is PaCMAP's default start (0.01 times the PCA scores). If `dm` has
#'   fewer than `n_axes` axes with positive eigenvalues, the `"random"` start
#'   is used instead.
#' * `"random"`: Normal coordinates with standard deviation 0.0001, as in
#'   PaCMAP.
#' * A matrix: Used as is. (PaCMAP standardizes a given matrix's columns
#'   and multiplies them by 0.0001; do that first to match it.)
#'
#' **A faster start from [pca()].** The PCoA start reads all the distances
#' at every step of its eigensolver, and can take about half of the run time
#' for thousands of samples. When `dm` holds Euclidean distances between the
#' rows of a table you have at hand (such as [euclidean()] of counts, or
#' Hellinger distances, the Euclidean distances after `norm = "hellinger"`),
#' a PCA of that table gives the same start (the same axes, up to their
#' signs, which don't change `pacmap()`'s result), and is far faster when
#' there are fewer features than samples: pass `init = 0.01 * pca(counts,
#' norm = ..., n_axes = 2)`, with the `norm` that gave `dm` (see the
#' examples). For other distances, such as Bray-Curtis, a PCA of suitably
#' transformed counts (e.g. `norm = "hellinger"`) is a different start, but
#' gave layouts of the same quality in our tests.
#'
#'
#' **Differences from PaCMAP**
#'
#' * PaCMAP takes a feature table, and finds approximate neighbours (with
#'   FAISS, Annoy or Voyager) under a Euclidean, Manhattan, angular or
#'   Hamming distance; it does not accept precomputed distances. `pacmap()`
#'   takes any distances, finds the neighbours exactly, and compares
#'   mid-near candidates by `dm`. PaCMAP also replaces a table with more than
#'   100 features by its first 100 principal components before finding
#'   neighbours; with `dm`, nothing is approximated.
#' * PaCMAP computes in single precision; `pacmap()` in double precision.
#' * The random numbers come from `seed` (PCG streams), not from numba's
#'   generator, so `set.seed()` has no effect, and R's random number stream
#'   is left untouched. Each sample's mid-near and further pairs are drawn
#'   from its own two streams, so they don't depend on the number of
#'   threads. PaCMAP with `random_state` reseeds its generator with
#'   `random_state + i * n_MN + j` for sample \eqn{i}'s \eqn{j}th mid-near
#'   pair and `random_state + i` for its further pairs, so its streams
#'   overlap between samples. Given the same random draws, `pacmap()` picks
#'   the same pairs as PaCMAP, and given the same pairs and start, it gives
#'   the same layout as PaCMAP's code run in double precision.
#' * PaCMAP hangs when a sample needs more mid-near pairs than there are
#'   samples to draw 6 candidates from; `pacmap()` uses at most \eqn{n - 6}.
#' * \eqn{\sigma_i} is the mean distance to the 4th to 6th neighbours, or,
#'   with fewer than 4 neighbours, to all of them (PaCMAP's would be `NaN`).
#'   Ties in scaled distance go to the closer neighbour.
#' * `n_iters` counts all iterations: PaCMAP's single-number `num_iters`
#'   counts only the third phase.
#' * A given matrix of starting coordinates is used as is (see above), and
#'   the result is centered and its axes' signs fixed.
#'
#'
#' **Speed and memory**
#'
#' `pacmap()` reads the packed triangle of `dm` directly, keeping only the
#' `n_neighbors + 50` closest of each sample. Beyond `dm` itself, memory use
#' is proportional to \eqn{n} times the number of pairs per sample. `cpus`
#' threads find the neighbours, sample the pairs, and compute each
#' iteration's gradients.
#'
#'
#' **Reproducibility**
#'
#' Results are identical from run to run and for any number of `cpus`.
#'
#' @references
#' `r mieco_refs('wang2021', 'pacmap_software')`
#'
#' @inheritSection ordination_section Ordination result
#'
#' @inheritSection mieco_split Splitting an ordination
#'
#' @seealso [umap()], [tsne()], [pcoa()], [dist_ord()], [beta_div()]
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     dm  <- bray(iris[, 1:4])
#'     ord <- pacmap(dm)
#'     plot(ord, 'Species', iris)
#'     ord
#'
#'     # The same start from a PCA of the table, for Euclidean distances.
#'     x   <- iris[, 1:4]
#'     ord <- pacmap(euclidean(x), init = 0.01 * pca(x, n_axes = 2))
#'
pacmap <- function (
    dm, n_axes = 2L, n_neighbors = 10L, mn_ratio = 0.5, fp_ratio = 2,
    n_iters = 450L, init = 'pcoa', learning_rate = 1, seed = 0L,
    data = NULL, split = NULL, cpus = n_cpus() ) {
  native_fn('pacmap')
}
