# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# phate() is written from Moon et al. (2019), its Online Methods and
# Supplementary Notes, and from PHATE's public documentation. No code of
# PHATE's, or of the packages it uses, was read. The computations up to the
# potential distances are in src/phate.c; their embedding is mds()'s
# (src/nmds.c).



#' Potential of Heat-diffusion for Affinity-based Trajectory Embedding (PHATE)
#'
#' Ordinates samples from their distances, for plotting beta diversity, by
#' where a random walk among near neighbours takes each of them: samples
#' whose walks spread alike, near and far, are placed close together. Shows
#' trajectories, branches and gradients, such as time series and
#' successions, in two dimensions, with much of the noise around them
#' smoothed away (Moon et al. 2019).
#'
#' **Which ordination?** [diffusion_map()] runs the same kind of walk, but
#' needs an axis or more for each branch; `phate()` fits all of them into the
#' `n_axes` you ask for. [umap()] and [tsne()] show clusters more sharply,
#' but tend to break a gradient into pieces, whose places relative to each
#' other mean little. For distances that mostly follow one or two linear
#' trends, [pcoa()] is simpler and shows the distances themselves.
#'
#' @inheritParams documentation
#'
#' @param dm  A `dist` object, such as from [beta_div()] or [bray()], or a
#'        symmetric numeric matrix of distances. Must not contain `NA`s or
#'        negative values.
#'
#' @param n_axes   The number of dimensions. Default: `2`. Reduced to
#'        \eqn{n - 1} for \eqn{n} samples.
#'
#' @param n_neighbors   Which neighbour's distance sets how far each
#'        sample's kernel reaches: that of its `n_neighbors`-th nearest (not
#'        counting the sample itself). Larger values link more samples and
#'        smooth more. Values larger than \eqn{n - 1} are reduced to
#'        \eqn{n - 1}, with a warning. `"auto"` uses 5, or \eqn{n - 1} when
#'        that is smaller, and says which (see [mieco_conditions]).
#'        Default: `"auto"`
#'
#' @param decay   How sharply the kernel falls off around that distance: the
#'        exponent \eqn{\alpha} below. A number greater than 0; `2` is a
#'        Gaussian kernel, and large values are close to linking each
#'        sample to its `n_neighbors` nearest, equally. Default: `40`
#'
#' @param t   The diffusion time: how many steps the random walk takes. A
#'        whole number of at least 1. More steps smooth away more: first
#'        noise, then real structure. `"auto"` (the default) chooses it from
#'        1 to 100, by the knee of the von Neumann entropy (see "Diffusion
#'        time" below), and says which.
#'
#' @param gamma   Which distance between the walks' probabilities to use,
#'        from `-1` to `1`: `1` (the default) compares their logarithms
#'        (PHATE's potential distance), `0` their square roots (the
#'        Hellinger distance), and `-1` the probabilities themselves. Lower
#'        values give more weight to near neighbours, and less to the
#'        overall shape.
#'
#' @param seed   An integer seed. Only used when the potential distances
#'        have fewer than `n_axes` dimensions, for the starting coordinates
#'        of the axes that are left over; otherwise the result is the same
#'        for any seed. Default: `0`
#'
#' @return A numeric matrix with one row per sample and one column per
#'   dimension, named `"PHATE1"`, `"PHATE2"`, etc., as described in
#'   "Ordination result" below. `method` is `"phate"`; `eig` and `prop` are
#'   `NA`, as metric MDS has no eigenvalues. Then come:
#'
#'   * `t`: The diffusion time used.
#'   * `n_neighbors`, `decay`, `gamma`: The settings used.
#'   * `stress`: How well the coordinates' distances fit the potential
#'     distances, from 0 (a perfect fit) to 1, as [mds()]'s.
#'   * `converged`, `n_iters`: Whether the last step's fit had converged,
#'     and in how many iterations.
#'   * `components`: The number of connected components of the kernel's
#'     graph. `1` if it is connected (see below).
#'   * `membership`: Each sample's component, an integer vector named by
#'     sample. Components are numbered in order of their first sample.
#'   * `entropy`: With `t = "auto"`, the von Neumann entropy at each
#'     diffusion time from 1 to 100. `plot(attr(x, 'entropy'), type = 'l')`
#'     shows the curve whose knee was chosen.
#'
#' @details
#'
#' **Method**
#'
#' 1. **Kernel.** With \eqn{\varepsilon_i} the distance from sample \eqn{i}
#'    to its `n_neighbors`-th nearest neighbour, two samples at distance
#'    \eqn{d_{ij}} are linked with the weight
#'    \deqn{K_{ij} = \frac{1}{2} \exp(-(d_{ij} / \varepsilon_i)^\alpha) +
#'      \frac{1}{2} \exp(-(d_{ij} / \varepsilon_j)^\alpha),}
#'    where \eqn{\alpha} is `decay`. The kernel is wide where samples are
#'    sparse, and narrow where they are dense. An exponential below
#'    \eqn{10^{-4}} counts as 0.
#' 2. **Random walk.** \eqn{P_{ij} = K_{ij} / \sum_l K_{il}} is the
#'    probability of a step from \eqn{i} to \eqn{j}, and row \eqn{i} of
#'    \eqn{P^t} holds the probabilities \eqn{p^t_i} of where a walk from
#'    \eqn{i} is after \eqn{t} steps.
#' 3. **Potential distances.** \eqn{V_{ij} = \| U_i - U_j \|}, the Euclidean
#'    distance between the potentials \eqn{U_i = -\log p^t_i}. The logarithm
#'    makes them as sensitive to the chances of getting to far-away samples
#'    as to near ones, which is what shows the overall shape. For other
#'    values of `gamma`, \eqn{U_i = (p^t_i)^h / h}, where
#'    \eqn{h = (1 - \gamma) / 2}.
#' 4. **Embedding.** Metric MDS of \eqn{V}, by the SMACOF algorithm of
#'    [mds()], from the PCoA solution alone (as `mds(V, n_starts = 0)`), for
#'    at most 1000 iterations. The coordinates are centered and rotated to
#'    their principal axes, and each axis is flipped so that its largest
#'    absolute coordinate is positive.
#'
#' Distances on the plot are in units of the potential, not of `dm`, and
#' `dm` times a constant gives the same result.
#'
#'
#' **Diffusion time**
#'
#' The von Neumann entropy at time \eqn{t} is the Shannon entropy of the
#' eigenvalues of \eqn{P^t}, \eqn{|\lambda_i|^t}, scaled to sum to 1: about
#' the logarithm of how many dimensions the walk still tells apart. It falls
#' fast while noise is smoothed away, then slowly, as structure is. With
#' `t = "auto"`, `phate()` computes it for \eqn{t} from 1 to 100 and takes
#' the knee between the two: the \eqn{t} for which two straight lines, fitted
#' by least squares to the curve up to \eqn{t} and from \eqn{t} on, leave the
#' smallest sum of absolute errors.
#'
#' The plot is usually much the same over a range of times around the knee;
#' try a few. If it looks noisy, raise `t`; if branches have merged, lower
#' it.
#'
#'
#' **Disconnected neighbour graphs**
#'
#' If the kernel links the samples in several separate groups (its graph has
#' more than one connected component), no walk gets from one to another. Then
#' how far apart those groups are placed only reflects the constant that
#' stands in for a probability of 0, not how far apart they are in `dm`,
#' while the structure within each is shown as usual. `phate()` warns about
#' it. Raise `n_neighbors` to connect the graph.
#'
#'
#' **Differences from PHATE**
#'
#' `phate()` is mieco's own implementation, written from the paper; it
#' contains no code of the `phate` Python package or of `phateR`. It is the
#' exact method of the paper's Table S1. In comparison with the Python
#' package:
#'
#' * It takes distances. PHATE takes a feature table, replaces one with many
#'   features by its first 100 principal components, and finds neighbours by
#'   Euclidean distance unless told otherwise (`knn_dist = "precomputed"`
#'   takes distances there).
#' * PHATE's faster approximation for many samples, by landmarks (from 2000
#'   samples, by default), is not offered.
#' * The logarithm of a probability of 0 is infinite, and the paper doesn't
#'   say what to do with it. `phate()` adds \eqn{2^{-26}} (about
#'   \eqn{1.5 \times 10^{-8}}, the square root of the machine precision) to
#'   the probabilities first. The choice changes the largest potential
#'   distances, those between samples that a walk of `t` steps hardly ever
#'   links, and with them the scale of the plot and slightly its shape.
#' * The automatic `t` follows the paper's description, and can come out a
#'   step or two from PHATE's.
#' * PHATE fits the last step by stochastic gradient descent by default,
#'   which is faster for many samples but ends with a somewhat higher stress;
#'   `phate()` uses SMACOF, as the paper did (`mds_solver = "smacof"`).
#'
#'
#' **Speed and memory**
#'
#' The kernel is sparse (except for a small `decay`), so that `t` steps of
#' the walk take time in proportion to \eqn{t n} times the number of links.
#' The potential distances take \eqn{n^3 / 2} operations, choosing `t`
#' another \eqn{4 n^3 / 3}, and each iteration of the embedding
#' \eqn{n^2}; all are divided among `cpus` threads. Memory holds an
#' \eqn{n \times n} matrix while `t` is chosen, then another for the
#' potentials, and their distances: about 24 \eqn{n^2} bytes at most, with
#' `dm` itself (600 MB for 5,000 samples).
#'
#'
#' **Reproducibility**
#'
#' Given the same `dm` and arguments, results, including all attributes, are
#' bit-for-bit identical from run to run, in fresh R sessions, and for any
#' number of `cpus`. No random numbers are drawn from R, so `set.seed()` has
#' no effect and R's random number stream is left untouched.
#'
#'
#' **Same names in other packages**
#'
#' `phateR::phate()` takes a feature table and returns a list. Whichever
#' package was attached last masks the other's function; write
#' `mieco::phate()` to be sure.
#'
#' @references
#' `r mieco_refs('moon2019', 'leeuw1977', 'borg2005')`
#'
#' @inheritSection ordination_section Ordination result
#'
#' @seealso [diffusion_map()], [umap()], [mds()], [pcoa()], [dist_ord()]
#'
#' @export
#' @examples
#'     dm  <- bray(iris[, 1:4])
#'     # Enough neighbours to link setosa to the other two species.
#'     ord <- phate(dm, n_neighbors = 30)
#'     plot(ord, 'Species', iris)
#'     ord
#'
#'     # The entropy curve, and the time chosen at its knee.
#'     plot(attr(ord, 'entropy'), type = 'l', xlab = 't', ylab = 'Entropy')
#'     abline(v = attr(ord, 't'), lty = 2)
#'
phate <- function (
    dm, n_axes = 2L, n_neighbors = 'auto', decay = 40, t = 'auto', gamma = 1,
    seed = 0L, cpus = n_cpus() ) {
  mieco_begin('phate')

  validate_cpus()
  validate_seed()

  k <- ord_k(n_axes)

  nn_auto     <- is_auto(n_neighbors)
  if (nn_auto) n_neighbors <- 5L
  requested   <- n_neighbors
  n_neighbors <- ord_arg(
    n_neighbors, '`n_neighbors` must be a whole number of at least 1, or "auto".',
    whole = TRUE, lo = 1 )

  t_auto <- is_auto(t)
  t      <- if (t_auto) 0L else ord_arg(
    t, '`t` must be a whole number of at least 1, or "auto".', whole = TRUE, lo = 1 )

  decay  <- ord_arg(decay, '`decay` must be a number greater than 0.', lo = .Machine$double.xmin)
  gamma  <- ord_arg(gamma, '`gamma` must be a number from -1 to 1.', lo = -1, hi = 1)


  dv     <- dist_vector(dm)
  dm     <- dv$dm
  n      <- dv$n
  labels <- dv$labels

  k <- min(k, n - 1L)

  if (n_neighbors > n - 1L && n >= 2) {
    if (!nn_auto)
      warning(sprintf(
        '`n_neighbors` = %s is more than the %d other samples; using %d.',
        format(requested), n - 1L, n - 1L ), call. = FALSE)
    n_neighbors <- n - 1L
  }
  if (nn_auto && n >= 2)
    say_auto('n_neighbors', n_neighbors, auto_line(
      'n_neighbors', n_neighbors, if (n_neighbors < 5L)
        sprintf(if (n == 2L) 'there is %d other sample' else 'there are %d other samples', n - 1L) ))


  if (n < 2) {

    # One sample or none: no dimensions, and no walk.
    fit         <- list(points = matrix(0, n, 0), stress = 0, converged = TRUE, iters = 0L)
    pot         <- list(membership = seq_len(n))
    n_neighbors <- 0L
    t           <- NA_integer_

  } else {

    if (max(dm) <= 0)
      stop_input('`dm` must have at least one distance greater than 0.', arg = 'dm')

    pot <- .Call(C_phate, dm, n, n_neighbors, decay, t, 100L, (1 - gamma) / 2, cpus)

    if (!pot$vne_ok) # nocov start
      warning('The eigenvalues of the diffusion operator did not converge; `t` may be off.', call. = FALSE)
    # nocov end

    t <- pot$t
    if (t_auto) say_auto('t', t, auto_line('t', t, 'the knee of the von Neumann entropy'))

    # After enough steps, a walk is as likely to be anywhere wherever it
    # began, and what is left of the potential distances is rounding.
    if (max(pot$potential) <= 1e-8 * pot$top)
      stop_input(
        'After `t` = ', t, ' steps, the random walk no longer depends on where it ',
        'started, so all samples would be in one place. Use a smaller `t`.', arg = 't' )

    if (max(pot$membership) > 1)
      warning(sprintf(paste(
        'The neighbor graph has %d connected components; how far apart they',
        'are placed is arbitrary. Increase `n_neighbors` to avoid this.' ),
        max(pot$membership) ), call. = FALSE)

    fit <- smacof_solve(pot$potential, n, k, 0L, 1000L, 1e-7, seed, cpus, metric = TRUE)
  }

  membership        <- pot$membership
  names(membership) <- labels

  ord_result(
    ord_flip(fit$points), 'phate', labels, prefix = 'PHATE', from = dv$title,
    t           = t,
    n_neighbors = n_neighbors,
    decay       = decay,
    gamma       = gamma,
    stress      = fit$stress,
    converged   = fit$converged,
    n_iters     = fit$iters,
    components  = max(membership, 0L),
    membership  = membership,
    entropy     = pot$entropy )
}
