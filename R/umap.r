# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Uniform Manifold Approximation and Projection (UMAP)
#'
#' Ordinates samples from their distances, for plotting beta diversity, by
#' placing samples that are near neighbours in `dm` near each other on the
#' plot. Follows the same procedure as `uwot::umap(batch = TRUE)` given a
#' `dist` object, and gives the same layout from the same settings, starting
#' coordinates and random seeds, but runs in parallel C, without ever copying
#' `dm` into an \eqn{n \times n} matrix.
#'
#' @inheritParams documentation
#' @inheritParams split_ordination
#'
#' @param dm  A `dist` object, such as from [beta_div()] or [bray()], or a
#'        symmetric numeric matrix of distances. Must not contain `NA`s.
#'
#' @param n_axes   The number of dimensions. Default: `2`
#'
#' @param n_neighbors   How many nearest neighbours of each sample (counting
#'        the sample itself) to use. Larger values preserve more of the
#'        global structure; smaller ones more of the local detail. Values
#'        larger than the number of samples are reduced to it. `"auto"`
#'        uses 15, or the number of samples when there are fewer, and says
#'        which (see [mieco_conditions]). Default: `"auto"`
#'
#' @param min_dist   How close samples can be packed together on the plot,
#'        relative to `spread`. Default: `0.1`, as in umap-learn (uwot's is
#'        `0.01`).
#'
#' @param spread   The scale of the plot's distances, together with
#'        `min_dist`. Default: `1`
#'
#' @param n_epochs   The number of optimization epochs; `0` returns the
#'        starting layout. `"auto"` uses 500 for up to 10,000 samples and
#'        200 for more, as `uwot::umap()` does, and says which (see
#'        [mieco_conditions]); `NULL` is the same. Default: `"auto"`
#'
#' @param learning_rate   The initial learning rate (step size) of the
#'        optimization. It decreases linearly to 0 over the epochs.
#'        Default: `1`
#'
#' @param negative_sample_rate   How many non-neighbours (negative samples)
#'        to push away for each neighbour pulled closer. Default: `5`
#'
#' @param repulsion_strength   The weight of the repulsion from negative
#'        samples, relative to the attraction of neighbours. Default: `1`
#'
#' @param set_op_mix_ratio   How the neighbour graphs of the samples are
#'        combined, from `0` (fuzzy intersection) to `1` (fuzzy union).
#'        Default: `1`
#'
#' @param local_connectivity   How many nearest neighbours of each sample
#'        are assumed to be fully connected to it. Default: `1`
#'
#' @param bandwidth   Scales the effective number of neighbours, as in
#'        `uwot::umap()`. Default: `1`
#'
#' @param init   The starting coordinates: `"spectral"` (the default),
#'        `"pcoa"`, `"random"`, or a numeric matrix with one row per sample
#'        and `n_axes` columns. See "Starting coordinates" below.
#'
#' @param seed   An integer seed for the random parts of the method: the
#'        negative samples, random starting coordinates, and the small
#'        random jitter added to spectral ones. The same seed gives the same
#'        result. Default: `0`
#'
#' @return A numeric matrix with one row per sample and one column per
#'   dimension, named `"UMAP1"`, `"UMAP2"`, etc., as described in "Ordination
#'   result" below. `method` is `"umap"`; `eig` and `prop` are `NA`, as UMAP
#'   has no eigenvalues. Then come:
#'
#'   * `a`, `b`: The parameters of the curve
#'     \eqn{1 / (1 + a d^{2b})} that turns plot distances \eqn{d} into
#'     similarities, fitted from `min_dist` and `spread`.
#'   * `init`: How the starting coordinates were chosen: `"spectral"`,
#'     `"pcoa"`, `"random"`, or `"matrix"` (given in `init`); `"none"` for
#'     fewer than 2 samples, which are placed at 0.
#'   * `n_epochs`: The number of optimization epochs run.
#'   * `n_neighbors`: The `n_neighbors` given.
#'
#' @details
#'
#' **Method**
#'
#' UMAP (McInnes et al. 2018) builds a weighted graph of each sample's
#' nearest neighbours, then finds plot coordinates whose own neighbour graph
#' is as similar to it as possible.
#'
#' 1. **Neighbours.** Each sample's `n_neighbors` nearest neighbours,
#'    counting itself, are found exactly from `dm`. Ties go to the sample
#'    that comes first.
#' 2. **Graph.** A neighbour \eqn{j} of sample \eqn{i} at distance
#'    \eqn{d_{ij}} gets weight \eqn{\exp(-(d_{ij} - \rho_i) / \sigma_i)},
#'    where \eqn{\rho_i} is the distance to the nearest neighbour (other than
#'    duplicates) and \eqn{\sigma_i} is chosen by binary search so that the
#'    weights sum to \eqn{\log_2(}`n_neighbors`\eqn{)}. The two weights
#'    \eqn{w_{ij}} and \eqn{w_{ji}} of each pair are combined by fuzzy union,
#'    \eqn{w_{ij} + w_{ji} - w_{ij} w_{ji}}.
#' 3. **Curve.** `a` and `b` are fitted by least squares (Levenberg-Marquardt,
#'    as umap-learn fits them) to a curve that is 1 up to `min_dist` and decays
#'    exponentially, with scale `spread`, beyond it.
#' 4. **Layout.** Starting from `init`, stochastic gradient descent pulls
#'    the two samples of each edge together, sampling each edge in proportion
#'    to its weight, and pushes each sample away from `negative_sample_rate`
#'    randomly chosen samples per edge sampled. As in `uwot::umap()`'s batch
#'    mode, each epoch computes every sample's gradient from the coordinates
#'    at the start of the epoch, then moves all samples at once by the Adam
#'    optimizer (\eqn{\beta_1 = 0.5}, \eqn{\beta_2 = 0.9},
#'    \eqn{\epsilon = 10^{-7}}, uwot's settings for batch mode). Finally, the
#'    coordinates are centered.
#'
#'
#' **Why batch mode**
#'
#' `uwot::umap()`'s default optimization moves samples one edge at a time,
#' each move seeing the ones before it. That can only run on one thread if
#' it is to be reproducible, and it takes nearly all of the run time. In
#' batch mode, the samples' gradients within an epoch don't depend on each
#' other, so `umap()` computes them on `cpus` threads, and still gets the
#' same result for any number of threads. The layouts differ from those of
#' uwot's default mode only as different random draws would: neighbour
#' preservation, trustworthiness, and the final cross-entropy are about the
#' same.
#'
#'
#' **Starting coordinates**
#'
#' * `"spectral"`: The eigenvectors of the graph's normalized Laplacian for
#'   its 2nd to \eqn{(k+1)}th smallest eigenvalues, scaled so that the
#'   largest absolute coordinate is 10, plus normal noise with standard
#'   deviation 0.0001. When the graph is not connected, the `"pcoa"` start is
#'   used instead, scaled to standard deviation 1, and with fewer than 3
#'   samples (or \eqn{k > n - 2}), the `"random"` one, as in `uwot::umap()`.
#' * `"pcoa"`: The first `n_axes` axes of [pcoa()], each centered and scaled to
#'   standard deviation 0.0001 (`uwot::umap()`'s `"spca"`).
#' * `"random"`: Coordinates uniform on \[-10, 10).
#' * A matrix: Used as is.
#'
#'
#' **Differences from `uwot::umap()`**
#'
#' * `umap()` always optimizes in batch mode, so its layouts are those of
#'   `uwot::umap(batch = TRUE)`, not of uwot's default.
#' * `min_dist` defaults to `0.1`, the canonical value used by umap-learn and
#'   most other implementations, rather than uwot's `0.01`. Other defaults
#'   are the same.
#' * The random numbers come from `seed`, not from R's random number
#'   generator, so `set.seed()` has no effect, and R's random number stream
#'   is left untouched. In batch mode, `uwot::umap()` draws from R's
#'   generator two 32-bit seeds per sample per epoch, for each sample's
#'   stream of negative samples, and the jitter of spectral starts. `umap()`
#'   makes those from `seed` instead, with the same streams of negative
#'   samples (PCG) from the same seeds; given the same seeds and starting
#'   coordinates, the two give the same coordinates (to the last bit, where
#'   uwot is compiled for x86-64 with the GNU C library, whose `powf()`
#'   `umap()` uses on every platform).
#' * The spectral start's eigenvectors are computed by block Lanczos
#'   iteration, the same solver as [pcoa()]'s, to relative residuals of
#'   \eqn{10^{-14}} (at worst \eqn{10^{-10}}) rather than `RSpectra`'s
#'   tolerance of \eqn{10^{-4}}, and each one's sign is fixed (its largest
#'   absolute coordinate is positive).
#' * The `"pcoa"` start, and the fallback for unconnected graphs, come from
#'   [pcoa()] rather than `cmdscale()`; they differ only by rounding and the
#'   signs of the axes.
#' * Finally, each axis is flipped so that its largest absolute coordinate
#'   is positive.
#'
#'
#' **Speed and memory**
#'
#' `uwot::umap()` given a `dist` object copies it into an \eqn{n \times n}
#' matrix and sorts each of its columns in R. `umap()` reads the packed
#' triangle of `dm` directly, keeping only the `n_neighbors` closest of each
#' sample. Beyond `dm` itself, memory use is proportional to \eqn{n} times
#' `n_neighbors`. `cpus` threads find the neighbours, build the graph,
#' compute the spectral start, and compute each epoch's gradients.
#'
#'
#' **Reproducibility**
#'
#' Results are identical from run to run, for any number of `cpus`, and,
#' from the same `dm`, on any platform (to rounding: the exponentials and
#' powers are mieco's own, not those of the system's math library).
#'
#' The layout is optimized in single precision, and amplifies any difference
#' in the starting coordinates into another (but equally good) layout, and
#' distances computed another way (by another package, or by a metric that
#' takes logarithms, on another platform) differ in their last digits. So the
#' `"spectral"` and `"pcoa"` starts are rounded, to steps of
#' \eqn{2^{-12}} (0.0002, where the largest spectral coordinate is 10, or in
#' standard deviations of a `"pcoa"` start), which leaves none of that but in
#' very rare cases. `uwot::umap()` doesn't round them. A matrix given in
#' `init` is used as it is.
#'
#' @references
#' `r mieco_refs('mcinnes2018', 'melville2020', 'wu2000')`
#'
#' @inheritSection ordination_section Ordination result
#'
#' @inheritSection mieco_split Splitting an ordination
#'
#' @seealso [tsne()], [pcoa()], [nmds()], [dist_ord()], [beta_div()]
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     dm  <- bray(iris[, 1:4])
#'     ord <- umap(dm)
#'     plot(ord, 'Species', iris)
#'     ord
#'     str(ord)
#'
umap <- function (
    dm, n_axes = 2L, n_neighbors = 'auto', min_dist = 0.1, spread = 1,
    n_epochs = 'auto', learning_rate = 1, negative_sample_rate = 5,
    repulsion_strength = 1, set_op_mix_ratio = 1, local_connectivity = 1,
    bandwidth = 1, init = 'spectral', seed = 0L, data = NULL,
    split = NULL, cpus = n_cpus() ) {
  native_fn('umap')
}
