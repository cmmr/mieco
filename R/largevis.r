# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# The layout's gradient and optimizer, in src/core/umap.c, follow uwot's C++
# headers (BSD 2-Clause License, Copyright 2020-2021 James Melville; see
# src/core/umap.c and inst/COPYRIGHTS). None of uwot's GPL-licensed R or src/
# files was read: the settings are from lvish()'s documentation, and how it
# scales its weights and counts its epochs, from its outputs.



#' LargeVis
#'
#' Ordinates samples from their distances, for plotting beta diversity, by
#' placing samples that are near neighbours in `dm` near each other on the
#' plot (Tang et al. 2016). **[umap()] has superseded LargeVis, and is
#' usually preferable**: it grew out of the same ideas, is faster, and is
#' what most readers know. Use `largevis()` to compare with earlier work, or
#' for a layout between t-SNE's and UMAP's. Gives the same layout as
#' `uwot::lvish(batch = TRUE)` from the same settings, starting coordinates
#' and random seeds.
#'
#' @inheritParams documentation
#' @inheritParams split_ordination
#'
#' @param dm  A `dist` object, such as from [beta_div()] or [bray()], or a
#'        symmetric numeric matrix of distances. Must not contain `NA`s or
#'        negative values. Its units don't matter (see "Reproducibility").
#'
#' @param n_axes   The number of dimensions. Default: `2`
#'
#' @param perplexity   Roughly, how many neighbours each sample's
#'        neighbourhood counts, as in [tsne()]: a number of at least 1.
#'        Change this, rather than `n_neighbors`, to show more local detail
#'        (lower) or more of the overall layout (higher). Values above
#'        \eqn{(n - 1) / 3} for \eqn{n} samples are reduced to that, with a
#'        warning. `"auto"` uses 50, or \eqn{(n - 1) / 3} when that is
#'        smaller, and says which (see [mieco_conditions]). Default: `"auto"`
#'
#' @param n_neighbors   How many nearest neighbours of each sample (counting
#'        the sample itself) to use. Must be more than `perplexity`. Values
#'        larger than the number of samples are reduced to it. `"auto"` uses
#'        3 times the perplexity, and says so. When you set it and
#'        `perplexity` is `"auto"`, that is at most a third of it.
#'        Default: `"auto"`
#'
#' @param n_epochs   The number of optimization epochs; `0` returns the
#'        starting layout. `"auto"` uses as many as sample about 10,000
#'        pairs of neighbours for each sample, the paper's recommendation,
#'        and says how many (see "Number of epochs" below).
#'        Default: `"auto"`
#'
#' @param learning_rate   The initial learning rate (step size) of the
#'        optimization. It decreases linearly to 0 over the epochs.
#'        Default: `1`
#'
#' @param negative_sample_rate   How many randomly chosen samples (negative
#'        samples) to push away for each neighbour pulled closer. Default: `5`
#'
#' @param repulsion_strength   The weight of the repulsion from negative
#'        samples, relative to the attraction of neighbours: the paper's
#'        \eqn{\gamma}. Default: `7`
#'
#' @param init   The starting coordinates: `"pcoa"` (the default), `"random"`,
#'        or a numeric matrix with one row per sample and `n_axes` columns,
#'        none of them constant. See "Starting coordinates" below.
#'
#' @param seed   An integer seed for the random parts of the method: the
#'        negative samples, and random starting coordinates. The same seed
#'        gives the same result. Default: `0`
#'
#' @return A numeric matrix with one row per sample and one column per
#'   dimension, named `"LargeVis1"`, `"LargeVis2"`, etc., as described in
#'   "Ordination result" below. `method` is `"largevis"`; `eig` and `prop` are
#'   `NA`, as LargeVis has no eigenvalues. Then come:
#'
#'   * `init`: How the starting coordinates were chosen: `"pcoa"`,
#'     `"random"`, or `"matrix"` (given in `init`); `"none"` for fewer than 2
#'     samples, which are placed at 0.
#'   * `n_epochs`: The number of optimization epochs run.
#'   * `perplexity`, `n_neighbors`: The settings used, after any reduction.
#'
#' @details
#'
#' **Method**
#'
#' 1. **Neighbours.** Each sample's `n_neighbors` - 1 nearest others are
#'    found exactly from `dm`. Ties go to the sample that comes first.
#' 2. **Weights.** As in t-SNE, a neighbour \eqn{j} of sample \eqn{i} gets the
#'    probability \eqn{p_{j|i} \propto \exp(-\beta_i d_{ij}^2)}, with
#'    \eqn{\beta_i} chosen by binary search so that the distribution's
#'    perplexity is `perplexity`. The weight of each pair is
#'    \eqn{w_{ij} = (p_{j|i} + p_{i|j}) / 2n}.
#' 3. **Layout.** On the plot, two samples at distance \eqn{d} are linked
#'    with probability \eqn{1 / (1 + d^2)}. LargeVis looks for the
#'    coordinates that make the neighbour graph likely:
#'    \deqn{\sum_{(i,j)} w_{ij} \left( \log \frac{1}{1 + d_{ij}^2} +
#'      \sum_{k=1}^{M} \gamma \log \left( 1 - \frac{1}{1 + d_{i j_k}^2}
#'      \right) \right),}
#'    where the \eqn{M} (`negative_sample_rate`) samples \eqn{j_k} are drawn
#'    at random for each pair, and \eqn{\gamma} is `repulsion_strength`. From
#'    `init`, stochastic gradient descent samples each pair in proportion to
#'    its weight, pulls its two samples together, and pushes them away from
#'    the negative samples.
#'
#' Unlike t-SNE's, the plot's similarities are not normalized over all pairs,
#' which is what lets it work pair by pair. The coordinates have no units,
#' and distances between clusters mean little.
#'
#'
#' **Optimization, and how it departs from the paper**
#'
#' The paper's scheme is asynchronous: several threads move samples at the
#' same time without waiting for each other, so that each move sees whatever
#' the others have written by then, and no two runs give the same result.
#' `largevis()` doesn't do that. It uses the optimizer of [umap()], uwot's
#' batch mode: each epoch computes every sample's gradient from the
#' coordinates at the start of the epoch, on `cpus` threads, then moves all
#' samples at once by the Adam optimizer (\eqn{\beta_1 = 0.5},
#' \eqn{\beta_2 = 0.9}, \eqn{\epsilon = 10^{-7}}). The result is the same for
#' any number of threads, and keeps neighbours as well as moving the samples
#' pair by pair does.
#'
#' These points follow uwot rather than the paper too:
#'
#' * Negative samples are drawn uniformly, not in proportion to each
#'   sample's degree to the power 0.75.
#' * The gradient of the repulsion,
#'   \eqn{2 \gamma d / (d^2 (1 + d^2))}, has \eqn{0.1 + d^2} in place of
#'   \eqn{d^2}, so that it stays finite; and each gradient is clipped to
#'   \[-5, 5\] on each axis.
#' * Pairs are sampled on a regular schedule, in proportion to their weights
#'   (a pair with half the largest weight in every other epoch), rather than
#'   at random; pairs too weak to come up once in `n_epochs` are left out.
#' * Neighbours are exact; the paper finds them approximately.
#'
#'
#' **Number of epochs**
#'
#' An epoch samples each pair in proportion to its weight, the heaviest once,
#' so how many pairs an epoch covers depends on the data. The paper sets
#' the total instead: in proportion to the number of samples, with 10,000
#' million for 1 million samples. `n_epochs = "auto"` takes the number of
#' epochs that gives those 10,000 pairs per sample:
#' \eqn{10000 \, n \max(w) / \sum w}, usually 500 to 6000. The time this
#' takes grows in proportion to the number of samples.
#'
#'
#' **Starting coordinates**
#'
#' * `"pcoa"`: The first `n_axes` axes of [pcoa()], each centered and scaled to
#'   standard deviation 0.0001 (`lvish()`'s `"spca"`). Without `n_axes` axes
#'   with positive eigenvalues, the random start is used instead.
#' * `"random"`: Normal, with standard deviation 0.0001, from `seed`, as in
#'   the paper (`lvish()`'s `"lvrandom"`).
#' * A matrix: Used as is.
#'
#'
#' **Differences from `uwot::lvish()`**
#'
#' * `largevis()` always optimizes in batch mode, as `lvish(batch = TRUE)`,
#'   which is not uwot's default.
#' * `init` defaults to `"pcoa"`, which keeps more of the overall layout than
#'   uwot's random start, and doesn't depend on a seed.
#' * `lvish()`'s default number of epochs gives 1 billion sampled pairs or
#'   more however few the samples, as the original LargeVis program does:
#'   millions of epochs for a few hundred samples. See "Number of epochs".
#' * With fewer samples than `n_neighbors`, `perplexity` and `n_neighbors` are
#'   reduced instead of being an error.
#' * Samples that are exact duplicates count each other as neighbours, at
#'   distance 0. `lvish()` leaves out one duplicate of each such sample.
#' * A binary search that can't reach the perplexity is redone with no limit
#'   on its range, as in [tsne()].
#' * The random numbers come from `seed`, not from R's random number
#'   generator. Given the same seeds and starting coordinates, the
#'   two give the same coordinates (to the last bit, in mieco's tests on
#'   x86-64 Linux).
#' * Finally, each axis is flipped so that its largest absolute coordinate
#'   is positive.
#'
#'
#' **Speed and memory**
#'
#' Finding the neighbours reads each distance twice, and the layout takes
#' time proportional to \eqn{n}: seconds for 1000 samples. `cpus` threads
#' share the search for neighbours, the weights, the PCoA start, and each
#' epoch's gradients. Beyond `dm` itself, memory use is proportional to
#' \eqn{n} times `n_neighbors`.
#'
#'
#' **Reproducibility**
#'
#' Results are identical from run to run, for any number of `cpus`, and,
#' from the same `dm`, on any platform (to rounding: the exponentials are
#' mieco's own, not those of the system's math library). `set.seed()` has no
#' effect, and R's random number stream is left untouched.
#'
#' `dm` is first multiplied by a power of 2 (which is exact) that brings its
#' largest distance to between 1 and 2, as in [tsne()]. So `dm` times a power
#' of 2 gives exactly the same result. Times another number, the weights are
#' the same to the tolerance of the search for the perplexity (about 1 part
#' in 100,000), and the layout can differ as from another `seed`.
#'
#' @references
#' `r mieco_refs('tang2016', 'melville2020')`
#'
#' @inheritSection ordination_section Ordination result
#'
#' @inheritSection mieco_split Splitting an ordination
#'
#' @seealso [umap()], [tsne()], [pacmap()], [pcoa()], [dist_ord()],
#'   [beta_div()]
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     dm  <- bray(iris[, 1:4])
#'     ord <- largevis(dm)
#'     plot(ord, 'Species', iris)
#'     ord
#'
largevis <- function (
    dm, n_axes = 2L, perplexity = 'auto', n_neighbors = 'auto', n_epochs = 'auto',
    learning_rate = 1, negative_sample_rate = 5, repulsion_strength = 7,
    init = 'pcoa', seed = 0L, data = NULL, split = NULL, cpus = n_cpus() ) {
  mieco_begin('largevis')
  if (!is.null(split)) return (split_run(environment()))

  validate_cpus()
  validate_seed()

  k <- at_most(ord_k(n_axes), 'n_axes')

  perp_auto <- is_auto(perplexity)
  if (!perp_auto)
    perplexity <- ord_arg(perplexity, '`perplexity` must be a number of at least 1, or "auto".', lo = 1)

  nn_auto <- is_auto(n_neighbors)
  if (!nn_auto)
    n_neighbors <- ord_arg(n_neighbors, '`n_neighbors` must be a whole number of at least 2, or "auto".', whole = TRUE, lo = 2)

  if (!perp_auto && !nn_auto && perplexity > n_neighbors - 1)
    stop_input(
      '`n_neighbors` must be more than `perplexity` (it counts the sample itself), ',
      'and is best 3 times it.', arg = 'n_neighbors' )

  epochs_auto <- is_auto(n_epochs)
  if (!epochs_auto)
    n_epochs <- ord_arg(n_epochs, '`n_epochs` must be "auto" or a whole number of at least 0.', whole = TRUE)

  learning_rate        <- ord_arg(learning_rate, '`learning_rate` must be a number greater than 0.', lo = .Machine$double.xmin)
  negative_sample_rate <- ord_arg(negative_sample_rate, '`negative_sample_rate` must be a number greater than 0.', lo = .Machine$double.xmin)
  repulsion_strength   <- ord_arg(repulsion_strength, '`repulsion_strength` must be a number of at least 0.')

  ia       <- ord_init_arg(init, c('pcoa', 'random'))
  init     <- ia$init
  init_mtx <- ia$mtx


  dv     <- dist_vector(dm)
  dm     <- dv$dm
  n      <- dv$n
  labels <- dv$labels

  # Coordinates (n x k) are indexed with ints in C.
  if (as.double(n) * k > .Machine$integer.max)
    stop_input('`n_axes` is too large: ', n, ' samples times `n_axes` dimensions must be ',
         'at most ', .Machine$integer.max, '.', arg = 'n_axes')

  # A constant column would stay constant: its gradients are all zero.
  if (!is.null(init_mtx)) {
    init_mtx <- ord_init_matrix(init_mtx, n, k)
    if (n >= 2 && any(apply(init_mtx, 2L, function (v) all(v == v[[1]]))))
      stop_input('`init` must not have a column whose values are all the same.', arg = 'init')
  }


  #--------------------------------------------------
  # The neighbourhood's size: 3 neighbours per unit of
  # perplexity, as far as the samples allow.
  #--------------------------------------------------
  if (nn_auto) {
    perp_max <- max(1, (n - 1) / 3)
    why      <- sprintf('the most that %d samples allow, (n - 1) / 3', n)
  } else {
    n_neighbors <- max(2L, min(n_neighbors, n))
    perp_max    <- if (perp_auto) max(1, n_neighbors / 3) else n_neighbors - 1
    why         <- sprintf('a third of `n_neighbors` = %d', n_neighbors)
  }

  if (perp_auto) {
    perplexity <- min(LARGEVIS_PERPLEXITY, perp_max)
    if (n >= 2)
      say_auto('perplexity', signif(perplexity, 4), auto_line(
        'perplexity', signif(perplexity, 4), if (perplexity < LARGEVIS_PERPLEXITY) why ),
        record = perplexity )
  }
  else if (perplexity > perp_max) {
    warning(sprintf(
      '`perplexity` reduced from %g to %g, the most that %d samples allow.',
      perplexity, perp_max, n ), call. = FALSE)
    perplexity <- perp_max
  }

  if (nn_auto) {
    n_neighbors <- as.integer(max(2, min(n, floor(3 * perplexity + 1e-9))))
    if (n >= 2)
      say_auto('n_neighbors', n_neighbors, auto_line('n_neighbors', n_neighbors, '3 times the perplexity'))
  }

  if (2 * as.double(n) * (n_neighbors - 1) > .Machine$integer.max)  # nocov start: needs over 32,768 samples
    stop_input('`n_neighbors` is too large for ', n, ' samples.', arg = 'n_neighbors')  # nocov end


  result <- function (x, init, n_epochs) {
    x <- unname(x)
    if (!all(is.finite(x)))
      stop_input(
        'LargeVis diverged: coordinates became infinite or NaN. ',
        'Try a smaller `learning_rate` or `repulsion_strength`.', arg = 'learning_rate' )
    if (n > 0) x <- ord_flip(core_scale(x, scale = FALSE))
    ord_result(
      matrix(x, n, k), 'largevis', labels, prefix = 'LargeVis', from = dv$title,
      init        = init,
      n_epochs    = n_epochs,
      perplexity  = perplexity,
      n_neighbors = n_neighbors )
  }

  if (n < 2) {
    # One sample or none: nothing to arrange.
    x <- if (is.null(init_mtx)) matrix(0, n, k) else init_mtx
    return (result(x, if (init == 'matrix') init else 'none', if (epochs_auto) 0L else n_epochs))
  }


  #--------------------------------------------------
  # Affinities, as tsne()'s, over the neighbours.
  #--------------------------------------------------
  scale <- tsne_scale(dm)
  graph <- .Call(C_tsne_p, dm, n, perplexity, n_neighbors - 1L, NA, scale, cpus)

  # An epoch samples sum(p) / max(p) edges, and sum(p) is 1.
  if (epochs_auto) {
    n_epochs <- as.integer(max(1, round(LARGEVIS_SAMPLES * n * max(graph$val))))
    say_auto('n_epochs', n_epochs, auto_line(
      'n_epochs', n_epochs, 'about 10,000 neighbour pairs sampled per sample' ))
  }


  #--------------------------------------------------
  # Starting coordinates.
  #--------------------------------------------------
  x <- init_mtx
  if (init == 'pcoa') {
    # Far from 1, PCoA's squared distances could underflow, as in tsne().
    x <- umap_pcoa_init(if (scale < 2^-64 || scale > 2^64) dm * scale else dm, n, k, 1e-4, cpus)
    if (is.null(x)) init <- 'random'
  }
  if (init == 'random')
    x <- matrix(1e-4 * .Call(C_umap_rand, n * k, 1L, seed), n, k)


  #--------------------------------------------------
  # Layout, by umap()'s optimizer, with Adam's settings
  # there (beta1 = 0.5, beta2 = 0.9, eps = 1e-7).
  #--------------------------------------------------
  if (n_epochs > 0)
    x <- .Call(
      C_largevis_sgd, graph, x, n_epochs,
      c(repulsion_strength, learning_rate, negative_sample_rate, 0.5, 0.9, 1e-7),
      seed, cpus )

  result(x, init, n_epochs)
}


# The perplexity of n_neighbors = "auto", and the edges sampled per sample
# with n_epochs = "auto": Tang et al. (2016, section 4.3) take 50, and 10,000
# million samples for 1 million nodes, in proportion to the nodes.
LARGEVIS_PERPLEXITY <- 50
LARGEVIS_SAMPLES    <- 10000
