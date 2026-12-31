# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# phate() is written from Moon et al. (2019), its Online Methods and
# Supplementary Notes, from PHATE's public documentation, and from a
# functional specification of what PHATE computes, written by others who
# read its code (plans/phate.md). Whoever wrote this file has not read code
# of PHATE's, or of the packages it uses. The computations up to the
# potential distances are in src/core/phate.c; their embedding is mds()'s
# (src/core/nmds.c).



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
#' @inheritParams split_ordination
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
#'        smooth more. Values larger than \eqn{n - 2} are reduced to
#'        \eqn{n - 2}, with a warning, as in PHATE. `"auto"` uses 5, or
#'        \eqn{n - 2} when that is smaller, and says which (see [mieco_conditions]).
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
#'        1 to 98, by the knee of the von Neumann entropy (see "Diffusion
#'        time" below), and says which.
#'
#' @param gamma   Which distance between the walks' probabilities to use,
#'        from `-1` to `1`: `1` (the default) compares their logarithms
#'        (PHATE's potential distance), `0` their square roots (the
#'        Hellinger distance), and `-1` the probabilities themselves. Lower
#'        values give more weight to near neighbours, and less to the
#'        overall shape. Values between `0.99` and `1` are taken as `0.99`,
#'        with a warning, as in PHATE.
#'
#' @return A numeric matrix with one row per sample and one column per
#'   dimension, named `"PHATE1"`, `"PHATE2"`, etc., as described in
#'   "Ordination result" below. `method` is `"phate"`; `eig` and `prop` are
#'   `NA`, as metric MDS has no eigenvalues. Then come:
#'
#'   * `t`: The diffusion time used.
#'   * `n_neighbors`, `decay`, `gamma`: The settings used.
#'   * `stress`: How well the plot's distances, before the coordinates were
#'     rescaled, fit the potential distances, from 0 (a perfect fit) to 1,
#'     as [mds()]'s.
#'   * `converged`, `n_iters`: Whether the last step's fit had converged,
#'     and in how many iterations.
#'   * `components`: The number of connected components of the kernel's
#'     graph. `1` if it is connected (see below).
#'   * `membership`: Each sample's component, an integer vector named by
#'     sample. Components are numbered in order of their first sample.
#'   * `entropy`: With `t = "auto"`, the von Neumann entropy after each
#'     number of steps from 1 to 100. `plot(attr(x, 'entropy'), type = 'l')`
#'     shows the curve; its knee is at `t + 1` (see "Diffusion time").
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
#'    \eqn{10^{-4}} counts as 0. A sample with at least `n_neighbors`
#'    exact duplicates (\eqn{\varepsilon_i = 0}) reaches only those.
#' 2. **Random walk.** \eqn{P_{ij} = K_{ij} / \sum_l K_{il}} is the
#'    probability of a step from \eqn{i} to \eqn{j}, and row \eqn{i} of
#'    \eqn{P^t} holds the probabilities \eqn{p^t_i} of where a walk from
#'    \eqn{i} is after \eqn{t} steps.
#' 3. **Potential distances.** \eqn{V_{ij} = \| U_i - U_j \|}, the Euclidean
#'    distance between the potentials
#'    \eqn{U_i = -\log(p^t_i + 10^{-7})}. The logarithm makes them as
#'    sensitive to the chances of getting to far-away samples as to near
#'    ones, which is what shows the overall shape; the constant stands for
#'    samples that a walk of \eqn{t} steps can't reach. For other values of
#'    `gamma`, \eqn{U_i = (p^t_i)^h / h}, where
#'    \eqn{h = (1 - \gamma) / 2}, with no constant.
#' 4. **Embedding.** Metric MDS of \eqn{V}, by the SMACOF algorithm of
#'    [mds()] with plain steps, from one start: the PCoA axes of \eqn{V},
#'    each multiplied by the square root of its eigenvalue. It stops when a
#'    step lowers the raw stress by less than \eqn{10^{-6}} times the sum of
#'    squared distances on the plot, or after 3000 steps.
#' 5. **Orientation and scale.** The coordinates are centered, rotated (and
#'    reflected) to fit that start by the least-squares Procrustes fit, both
#'    scaled to unit sum of squares, and multiplied by that fit's
#'    correlation (at most 1).
#'
#' So the plot has no units: only relative distances mean anything, and `dm`
#' times a constant gives the same result. When \eqn{V} has fewer
#' dimensions than `n_axes`, the axes left over are 0.
#'
#'
#' **Diffusion time**
#'
#' The von Neumann entropy after \eqn{x} steps is the Shannon entropy of
#' \eqn{s_i^x}, scaled to sum to 1, where \eqn{s_i} are the singular values
#' of \eqn{P}: about the logarithm of how many dimensions the walk still
#' tells apart. It falls fast while noise is smoothed away, then slowly, as
#' structure is. With `t = "auto"`, `phate()` computes it for 1 to 100 steps
#' and finds the knee between the two: the point for which two straight
#' lines, fitted by least squares to the curve before and after it, leave the
#' smallest sum of absolute errors. `t` is one less than the number of steps
#' there, since PHATE numbers the curve's points from 0.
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
#' **PHATE and the paper**
#'
#' `phate()` is mieco's own implementation, and contains no code of the
#' `phate` Python package or of `phateR`. It was written from the paper, and
#' from a description of what the Python package (version 2.0.0) computes
#' where that settles what the paper leaves open, or departs from it. Given
#' the same distances and settings, it gives the package's kernel, potential
#' distances and automatic `t`, and its coordinates to about six digits.
#' These points follow the package rather than the paper:
#'
#' * The kernel's threshold of \eqn{10^{-4}}, which the paper only mentions
#'   for its approximation with landmarks.
#' * The constant \eqn{10^{-7}}: the paper takes the logarithm of the
#'   probabilities as they are, and doesn't say what to do with zeros.
#' * The singular values of \eqn{P} in the entropy; the paper uses its
#'   eigenvalues.
#' * `t` one less than the number of steps at the knee; and the line after
#'   the knee is fitted from the point before it (its errors are counted
#'   from the knee). Neither is in the paper, and both may be unintended.
#'   With the singular values, they make the automatic `t` usually one step
#'   smaller than the paper's description gives.
#' * The start of the MDS: the paper's is the PCoA solution, whose axes are
#'   multiplied by the square root of their eigenvalues once, not twice.
#' * Step 5, so that the coordinates have no units.
#'
#' And `phate()` differs from the package in these:
#'
#' * It takes distances. PHATE takes a feature table, replaces one of more
#'   than 100 samples and features by its first 100 principal components, and
#'   measures Euclidean distances. Give it distances with
#'   `knn_dist = "precomputed_distance"` to compare.
#' * It always uses SMACOF, as the paper did. PHATE's default is now
#'   stochastic gradient descent, which is faster for many samples, and
#'   depends on random numbers; `mds_solver = "smacof"` gives SMACOF.
#' * PHATE's approximation by landmarks, its default above 2000 samples, is
#'   not offered (`n_landmark = None` turns it off).
#' * `n_axes` above \eqn{n - 1} is reduced; PHATE allows \eqn{n}.
#' * Missing values are an error, not a full link; and a `t` after which the
#'   walk has forgotten where it started is an error too, rather than a plot
#'   of rounding errors.
#' * PHATE finds the MDS's start by a randomised method; `phate()` finds it
#'   exactly, so there is no `seed`.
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
#' On symmetric data (a grid, a cube, samples all as far from each other),
#' the PCoA that step 4 starts from is symmetric too, and lies between several
#' layouts that are about as good; the last digits of the distances would choose
#' among them. So the potential distances are first rounded to 9 digits or so
#' of the largest (steps of \eqn{2^{-30}} to \eqn{2^{-29}} of it), and the same
#' data give the same layout, also where another platform or package has other
#' last digits in `dm`.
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
#' @inheritSection mieco_split Splitting an ordination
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
#'     # The entropy curve, and its knee, at t + 1.
#'     plot(attr(ord, 'entropy'), type = 'l', xlab = 't', ylab = 'Entropy')
#'     abline(v = attr(ord, 't') + 1, lty = 2)
#'
phate <- function (
    dm, n_axes = 2L, n_neighbors = 'auto', decay = 40, t = 'auto', gamma = 1,
    data = NULL, split = NULL, cpus = n_cpus() ) {
  native_fn('phate')
}
