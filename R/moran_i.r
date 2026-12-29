# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# moran_i() follows esda 2.10.0's Moran (esda/moran.py): its statistic,
# expected value, variances under normality and randomisation, and analytic
# p-values; and libpysal 4.15.1's weight transformations and the sums s0, s1
# and s2 (libpysal/weights/weights.py), which src/core/moran_i.c computes. Those
# sources are under this license:
#
#   esda: Copyright 2018 PySAL Developers.
#   libpysal: Copyright (c) 2007-, PySAL Developers.
#   All rights reserved.
#
#   Redistribution and use in source and binary forms, with or without
#   modification, are permitted provided that the following conditions are
#   met:
#
#   1. Redistributions of source code must retain the above copyright
#      notice, this list of conditions and the following disclaimer.
#
#   2. Redistributions in binary form must reproduce the above copyright
#      notice, this list of conditions and the following disclaimer in the
#      documentation and/or other materials provided with the distribution.
#
#   3. Neither the name of the copyright holder nor the names of its
#      contributors may be used to endorse or promote products derived from
#      this software without specific prior written permission.
#
#   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS
#   IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO,
#   THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR
#   PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR
#   CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
#   EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
#   PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
#   PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
#   LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
#   NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
#   SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.



#' Moran's I Test of Spatial Autocorrelation
#'
#' Tests whether a numeric variable, such as a taxon's abundance or a
#' sample's alpha diversity, is more similar (or less similar) at nearby
#' sites than at distant ones. Gives the same statistic and analytic tests
#' as PySAL's `esda.Moran`, with a permutation test computed in parallel C.
#'
#' @inheritParams documentation
#'
#' @param x  The variable: a numeric vector with one value per sample,
#'        matched to the samples of `space` by name when both have names,
#'        otherwise in the same order. Or, with `data`, the name of one of
#'        its numeric columns, or a vector with one value per row of `data`.
#'
#' @param space  The samples' positions, in one of three forms:
#'   * **Spatial weights:** a square numeric matrix, samples \eqn{\times}
#'     samples, where `space[i, j]` is the weight of sample `j` as a
#'     neighbour of sample `i`: larger for closer samples, and 0 for samples
#'     that aren't neighbours. Weights must be finite and not negative, and
#'     needn't be symmetric. The diagonal is ignored, so that, for instance,
#'     `1 / as.matrix(d)` can be given as is.
#'   * **Geographic distances:** a `dist` object. The weights are the inverse
#'     distances, \eqn{w_{ij} = 1 / d_{ij}}.
#'   * **Coordinates:** a data frame, or a matrix that isn't square, with one
#'     row per sample and one numeric column per coordinate; or, with
#'     `data`, the names of its coordinate columns. The weights are the
#'     inverse Euclidean distances. Project longitudes and latitudes first,
#'     or give great-circle distances as a `dist` from [geo_dist()].
#'
#'   Samples are matched to `x` and `data` by the names in `space` (its row
#'   names, or a `dist`'s labels) when it has them.
#'
#' @param data  Optional sample metadata: a data frame with one row per
#'        sample, whose columns `x` and `space` can name. Rows are matched to
#'        the samples of `space` by row name, and rows for other samples are
#'        ignored; without row names, they must be in the same order.
#'        Default: `NULL`.
#'        A missing value (`NA`) in a variable the call uses is an error, not
#'        left out: see [mieco_missing].
#'
#' @param style  How the weights are transformed before use, as esda's
#'        `transformation` (and spdep's `style`):
#'   * `'row'`: row-standardised, so that each sample's weights sum to 1
#'     (esda's and spdep's default);
#'   * `'binary'`: every non-zero weight becomes 1;
#'   * `'variance'`: variance-stabilising (Tiefelsdorf et al. 1999): each
#'     sample's weights are divided by the square root of their sum of
#'     squares, then all are scaled to sum to the number of samples;
#'   * `'none'`: as given.
#'
#'   Default: `'row'`.
#'
#' @param alternative  Which values of I count as more extreme than the
#'        observed one, for both the permutation and the analytic p-values:
#'        `'greater'` (more positive: neighbours are more alike than by
#'        chance), `'less'` (more negative: neighbours are less alike), or
#'        `'two.sided'`. Default: `'greater'`.
#'
#' @param permutations  The number of permutations. Default: `999`.
#'        Alternatively, a matrix with one permutation of `1:n` per row, as
#'        from `permute::shuffleSet()`, to use instead of random ones: each
#'        permutation `p` gives sample `i` the value of sample `p[i]`.
#'
#' @param seed  An integer seed for the random permutations. The same seed
#'        gives the same p-values. Default: `0`
#'
#' @return A mieco result (see [mieco]) of kind `c("moran_i", "test")`: a
#'   list with:
#'
#'   * `statistic`: Moran's I, `c(I = ...)`.
#'   * `p_value`: The permutation p-value.
#'   * `z`: The standardized effect size, `(I - mean(i_perm)) / sd(i_perm)`.
#'   * `n_perm`: The number of permutations.
#'   * `expected`: The expected value of I under no spatial
#'     autocorrelation, \eqn{-1 / (n - 1)}.
#'   * `sd_norm`, `p_value_norm`: The standard deviation of I, and the
#'     analytic p-value of \eqn{(I - E[I]) / sd}, under the normality
#'     assumption (esda's `seI_norm` and `p_norm`).
#'   * `sd_rand`, `p_value_rand`: The same under the randomisation
#'     assumption (esda's `seI_rand` and `p_rand`; spdep's default; and
#'     `ape::Moran.I()`'s `sd` and `p.value`).
#'   * `style`: How the weights were transformed.
#'   * `alternative`: `'greater'`, `'less'`, or `'two.sided'`.
#'   * `n`: The number of samples.
#'   * `space_type`: What `space` was, which says how the weights were made:
#'     `'weights'`, `'distances'` or `'coordinates'`.
#'   * `permutation`: `'free'` or `'supplied matrix'`.
#'
#'   Attribute `i_perm` is a vector of the statistics of the permutations,
#'   as esda's `sim`. `as.data.frame()` gives the main results as one row,
#'   and `plot()` draws [plot_null()] (see [test_plots]).
#'
#' @details
#'
#' **Method**
#'
#' Moran's I (Moran 1950; Cliff & Ord 1981) of values \eqn{x} with spatial
#' weights \eqn{w_{ij}} is
#' \deqn{I = \frac{n}{S_0} \frac{\sum_i \sum_j w_{ij} z_i z_j}{\sum_i z_i^2}}
#' where \eqn{z_i = x_i - \bar{x}} and \eqn{S_0 = \sum_i \sum_j w_{ij}}.
#' It is near its expected value \eqn{-1 / (n - 1)} when values are
#' arranged at random, positive when neighbours have similar values, and
#' negative when they have dissimilar ones. With row-standardised weights,
#' it is the slope of the regression of each sample's neighbours' mean
#' value (the spatial lag) on its own.
#'
#' The analytic tests compare \eqn{(I - E[I]) / sd} with the standard normal
#' distribution, with the variance of I under one of two assumptions (Cliff
#' & Ord 1981): normality, where the values are a sample from a normal
#' distribution; or randomisation, where they are fixed and arranged at
#' random, and the variance depends on their kurtosis. The variance under
#' randomisation needs at least 4 samples. When the weights make I the same
#' for every arrangement of the values (such as equal weights between every
#' pair of samples), both standard deviations are 0, and their p-values are
#' `NA`.
#'
#' The permutation test shuffles the values among the samples, holding the
#' weights fixed, and recomputes I. The p-value is the proportion of
#' permutations, counting the observed one, with an I at least as extreme:
#' \eqn{(1 + \#\{I_{perm} \ge I\}) / (1 + permutations)} for
#' `alternative = 'greater'`. Permuted statistics within
#' `sqrt(.Machine$double.eps)` of the observed one count as ties.
#'
#' A sample whose weights are all 0 (an "island", with no neighbours) is
#' kept, with a warning: it counts in \eqn{n} and in \eqn{\bar{x}}, but
#' contributes nothing to the sums, as in esda. When `x` is the same for
#' every sample, I is undefined: the statistic and p-values are `NA`, with a
#' warning.
#'
#'
#' **Speed, memory, and reproducibility**
#'
#' Only the packed lower triangle of the weights' symmetric part,
#' \eqn{(W + W^T) / 2}, is kept, which is all that I needs, and each
#' permutation is one pass over it: \eqn{O(n^2)} time per permutation.
#' Permutations run in parallel. They come from `seed`, not from R's random
#' number generator, so `set.seed()` has no effect, and p-values are
#' identical from run to run and for any number of `cpus`. They agree with
#' esda's (or spdep's) exactly when the same permutations are used.
#'
#'
#' **Differences from esda.Moran**
#'
#' * `alternative` sets the tail of both the analytic and the permutation
#'   p-values. esda's analytic p-values are two-sided by default
#'   (`two_tailed`), and its permutation p-value is one-sided in the
#'   direction of the observed I (the smaller tail).
#' * `z` is \eqn{(I - mean) / sd} of the permuted values with the sample
#'   standard deviation, as for mieco's other tests; esda's `z_sim` uses
#'   the population standard deviation.
#' * `space` may also be distances or coordinates, made into inverse-distance
#'   weights.
#' * Weights on the diagonal (self-weights) are ignored.
#'
#' `ape::Moran.I()` gives the same I as `style = 'row'` (it row-standardises
#' the weights), with the standard deviation under randomisation (`sd_rand`)
#' and a two-sided p-value by default. `spdep::moran.test()` gives the same
#' I as `style = 'row'` for `mat2listw()`'s default style `'W'`, with the
#' variance under randomisation by default (`randomisation = TRUE`); its
#' `adjust.n` (the default) leaves islands out of \eqn{n}, which `moran_i()`
#' doesn't.
#'
#' @references
#' `r mieco_refs('cliff1981', 'moran1950', 'tiefelsdorf1999')`
#'
#' @seealso [mantel()], which tests distances against distances.
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # 40 sites, with a taxon more abundant towards the east.
#'     set.seed(1)
#'     sites <- data.frame(
#'       row.names = paste0('S', 1:40),
#'       east  = runif(40, 0, 10),
#'       north = runif(40, 0, 10) )
#'     sites$abund <- rpois(40, 2 + sites$east)
#'
#'     # Inverse-distance weights from the coordinates.
#'     res <- moran_i('abund', c('east', 'north'), sites)
#'     res
#'     plot(res)
#'
#'     # The same from a dist object of the distances.
#'     geo <- dist(sites[, c('east', 'north')])
#'     moran_i(sites$abund, geo)
#'
#'     # Binary weights to each site's 5 nearest neighbours.
#'     d <- as.matrix(geo)
#'     w <- t(apply(d, 1, function (r) rank(r, ties.method = 'first') %in% 2:6))
#'     dimnames(w) <- dimnames(d)
#'     moran_i(sites$abund, w * 1)
#'
moran_i <- function (
    x, space, data = NULL, style = 'row', alternative = 'greater',
    permutations = 999L, seed = 0L, cpus = n_cpus() ) {
  native_fn('moran_i')
}



#------------------------------------------------------------------------------
# Lines added to print_mieco_test()'s printout.
#------------------------------------------------------------------------------
test_details_mieco_moran_i <- function (x, digits) {

  fmt <- function (v) if (is.na(v)) 'NA' else formatC(v, digits = digits, format = 'g')
  pv  <- function (v) if (is.na(v)) 'NA' else format.pval(v, digits = digits)

  c(
    paste0('Expected I: ', fmt(x$expected)),
    paste0('Under normality: sd = ', fmt(x$sd_norm), ', p = ', pv(x$p_value_norm)),
    paste0('Under randomisation: sd = ', fmt(x$sd_rand), ', p = ', pv(x$p_value_rand)),
    paste0('Weights: ', switch(x$style,
      row      = 'row-standardised',
      binary   = 'binary',
      variance = 'variance-stabilising',
      none     = 'as given' ),
      switch(x$space_type,
        weights     = '',
        distances   = ' inverse distances',
        coordinates = ' inverse distances between coordinates' )),
    paste0('Alternative: ', switch(x$alternative,
      greater   = 'greater (neighbours are more alike than by chance)',
      less      = 'less (neighbours are less alike than by chance)',
      two.sided = 'two-sided' )),
    paste0('Samples: ', x$n) )
}


