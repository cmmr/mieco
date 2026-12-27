# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Mantel Test
#'
#' Tests whether two distance matrices are correlated: for instance, whether
#' samples with more different communities are also further apart, or more
#' different in pH. Gives the same statistic as `vegan::mantel()` (Pearson,
#' Spearman, or Kendall correlation), with permutation p-values. Computes
#' them in parallel C, straight from the distances, without the
#' \eqn{n \times n} matrices that `mantel()` builds for every permutation.
#' [mantel_partial()] removes the effect of a third distance matrix.
#'
#' @inheritParams documentation
#'
#' @param dm  A `dist` object, such as from [beta_div()] or [bray()], or a
#'        symmetric numeric matrix of distances. Must not contain `NA`s or
#'        negative values. Its samples are the ones permuted.
#'
#' @param y  The distances to correlate with `dm`: a `dist` object or a
#'        symmetric numeric matrix, like `dm`, matched to `dm`'s samples by
#'        name when both have names, otherwise in the same order. Or numeric
#'        values, such as age or pH, whose absolute differences (as
#'        `stats::dist(y)`) are the distances: with `data`, the name of one
#'        of its numeric columns or a vector with one value per row of
#'        `data`; without `data`, a vector with one value per sample, matched
#'        to the samples by name when it has names, otherwise in the same
#'        order.
#'
#' @param data  Optional sample metadata: a data frame with one row per
#'        sample, whose columns `y` and `strata` can name. Rows are
#'        matched to the samples in `dm` by row name, and rows for other
#'        samples are ignored; without row names, they must be in the same
#'        order as `dm`. Default: `NULL`.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param method  The correlation coefficient: `'pearson'`, `'spearman'`,
#'        or `'kendall'` (tau-b), as in [stats::cor()]. Default:
#'        `'pearson'`.
#'
#' @param permutations  The number of permutations. Default: `999`.
#'        Alternatively, a matrix with one permutation of `1:n` per row, as
#'        from `permute::shuffleSet()`, to use instead of random ones.
#'
#' @param alternative  Which correlations count as more extreme than the
#'        observed one: `'greater'` (more positive, as in `vegan::mantel()`),
#'        `'less'` (more negative), or `'two.sided'` (larger in absolute
#'        value). Default: `'greater'`.
#'
#' @param seed  An integer seed for the random permutations. The same seed
#'        gives the same p-values. Default: `0`
#'
#' @param p_adjust  With `split`, how to adjust the levels' p-values: any
#'        method of [stats::p.adjust()]. Giving it without `split` is an
#'        error. Default: `'holm'`.
#'
#' @param split  To run the test separately within each level of a column of
#'        `data` (each body site, say), on the distances between that level's
#'        samples: its name, or one value per sample, as `y`. The result
#'        then has a row per level, with p-values adjusted over all of them,
#'        and a chart of them: see "Splitting" below, and [mieco_split] (which says how it differs from `strata`).
#'        `NULL` (the default) for one test of all the samples.
#'
#' @param split_adjust  With `split`: `'all'` (the default) adjusts the
#'        p-values by `p_adjust` over all the levels together, `'level'`
#'        within each level alone.
#'
#' @return A mieco result (see [mieco]) of kind `c("mantel", "test")`: a
#'   list with:
#'
#'   * `statistic`: The Mantel statistic, `c(r = ...)`: the correlation of
#'     `dm` and `y`. `vegan::mantel()`'s `statistic`.
#'   * `p_value`: The permutation p-value.
#'   * `z`: The standardized effect size, `(r - mean(r_perm)) / sd(r_perm)`.
#'   * `n_perm`: The number of permutations.
#'   * `method`: The correlation coefficient: `'pearson'`, `'spearman'`, or
#'     `'kendall'`.
#'   * `alternative`: `'greater'`, `'less'`, or `'two.sided'`.
#'   * `partial`: `FALSE` (it is `TRUE` from [mantel_partial()]).
#'   * `n`: The number of samples.
#'   * `permutation`: How samples were permuted: `'free'`, `'within strata'`,
#'     or `'supplied matrix'`.
#'
#'   Attribute `r_perm` is a vector of the statistics of the permutations, as
#'   `vegan::mantel()`'s `perm`. `as.data.frame()` gives the main results as
#'   one row, and `plot()` draws [plot_null()] (see [test_plots]).
#'
#' @details
#'
#' **Method**
#'
#' The Mantel test (Mantel 1967; Legendre & Legendre 2012) correlates the
#' \eqn{n(n-1)/2} distances of `dm` with the matching distances of `y`. The
#' distances aren't independent of one another, so the p-value comes from
#' permutations of the samples: the rows and columns of `dm` are shuffled
#' together, `y` is held fixed, and the correlation is recomputed. The
#' p-value is the proportion of permutations, counting the observed one,
#' with a correlation at least as extreme:
#' \eqn{(1 + \#\{r_{perm} \ge r\}) / (1 + permutations)} for
#' `alternative = 'greater'`. As in `vegan::mantel()`, permuted statistics
#' within `sqrt(.Machine$double.eps)` of the observed one count as ties.
#'
#'
#' **Speed and memory**
#'
#' `dm` and `y` are centred and scaled once (after ranking them, for
#' Spearman), so each permuted correlation is one pass over the distances,
#' reading `dm` through the permutation: \eqn{O(n^2)} per permutation, with
#' no \eqn{n \times n} matrix. Kendall's tau-b is counted with Knight's (1966)
#' merge sort, in \eqn{O(n^2 \log n)} per permutation, where
#' `stats::cor()` takes \eqn{O(n^4)}. Permutations run in parallel.
#'
#'
#' **Reproducibility**
#'
#' The permutations come from `seed`, not from R's random number generator,
#' so `set.seed()` has no effect, and each permutation has a random number
#' stream of its own. P-values are identical from run to run and for any
#' number of `cpus`. The random permutations differ from `vegan::mantel()`'s,
#' so p-values agree with it only up to sampling error, unless the same
#' `permutations` matrix is given to both.
#'
#'
#' **Differences from vegan::mantel()**
#'
#' * `y` may also be a numeric vector, one value per sample, or the name of
#'   a column of `data`.
#' * Samples are matched by name between `dm`, `y`, `data`, and `strata`.
#' * `alternative` adds lower-tail and two-sided tests.
#' * There's no `na.rm`: distances must not be `NA`.
#' * When there are fewer possible permutations than requested,
#'   `vegan::mantel()` (via `permute`) runs each of them once instead.
#'   `mantel()` always draws random permutations.
#'
#' @inheritSection mieco_split Splitting
#'
#' @references
#' `r mieco_refs('knight1966', 'legendre2012_s10_5', 'mantel1967')`
#'
#' @seealso [mantel_partial()], [mantel_correlogram()], [mantel_regression()], [permanova()], [dist_test()],
#'   [beta_div()]
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # 30 samples along a pH gradient, which shifts the first five genera.
#'     set.seed(1)
#'     counts <- matrix(rpois(30 * 20, 5), 30, 20)
#'     rownames(counts) <- paste0('S', 1:30)
#'     ph <- setNames(round(runif(30, 6, 8), 1), rownames(counts))
#'     counts[, 1:5] <- counts[, 1:5] + round(4 * (ph - 6))
#'
#'     dm <- bray(counts)
#'
#'     # Are samples that differ more in pH also more different in
#'     # community composition?
#'     res <- mantel(dm, ph)
#'     res
#'     plot(res)
#'
#'     # With rank correlation.
#'     mantel(dm, ph, method = 'spearman')
#'
#'     # The same as a column of sample metadata.
#'     meta <- data.frame(row.names = rownames(counts), ph = ph)
#'     mantel(dm, 'ph', data = meta, method = 'spearman')
#'
#'     # Two distance matrices.
#'     mantel(dm, dist(counts[, 6:20]))
#'
mantel <- function (
    dm, y, data = NULL, method = 'pearson',
    permutations = 999L, strata = NULL, alternative = 'greater',
    seed = 0L,
    p_adjust = 'holm', split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  native_fn('mantel')
}



#' Partial Mantel Test
#'
#' Tests whether two distance matrices are correlated after removing the
#' effect of a third: for instance, whether samples with more different
#' communities are also more different in pH, beyond what geographic
#' distance between them explains. Gives the same statistic as
#' `vegan::mantel.partial()` (Pearson, Spearman, or Kendall partial
#' correlation), with permutation p-values, computed in parallel C straight
#' from the distances. [mantel()] is the simple Mantel test.
#'
#' @inheritParams mantel
#'
#' @param given  The distances whose effect is removed from the correlation
#'        of `dm` and `y`, as `vegan::mantel.partial()`'s `zdis`: such as
#'        geographic distances between the samples. Given in any of the
#'        forms `y` takes, including as a column name of `data`. Required.
#'
#' @param data  Optional sample metadata: a data frame with one row per
#'        sample, whose columns `y`, `given`, and `strata` can name. Rows are
#'        matched to the samples in `dm` by row name, and rows for other
#'        samples are ignored; without row names, they must be in the same
#'        order as `dm`. Default: `NULL`.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @return A mieco result (see [mieco]) of kind `c("mantel", "test")`, as
#'   from [mantel()]: a list with:
#'
#'   * `statistic`: The partial Mantel statistic, `c(r = ...)`: the partial
#'     correlation of `dm` and `y` given `given`.
#'     `vegan::mantel.partial()`'s `statistic`.
#'   * `p_value`: The permutation p-value.
#'   * `z`: The standardized effect size, `(r - mean(r_perm)) / sd(r_perm)`.
#'   * `n_perm`: The number of permutations.
#'   * `method`: The correlation coefficient: `'pearson'`, `'spearman'`, or
#'     `'kendall'`.
#'   * `alternative`: `'greater'`, `'less'`, or `'two.sided'`.
#'   * `partial`: `TRUE`.
#'   * `n`: The number of samples.
#'   * `permutation`: How samples were permuted: `'free'`, `'within strata'`,
#'     or `'supplied matrix'`.
#'
#'   Attribute `r_perm` is a vector of the statistics of the permutations, as
#'   `vegan::mantel.partial()`'s `perm`. `as.data.frame()` gives the main
#'   results as one row, with `test = 'mantel_partial'`.
#'
#' @details
#'
#' **Method**
#'
#' The partial Mantel test (Smouse et al. 1986; Legendre & Legendre 2012)
#' correlates the \eqn{n(n-1)/2} distances of `dm` (\eqn{x}) and `y` after
#' removing the effect of `given` (\eqn{z}), as the partial correlation
#' \deqn{r_{xy.z} = \frac{r_{xy} - r_{xz} r_{yz}}{\sqrt{1 - r_{xz}^2}
#'   \sqrt{1 - r_{yz}^2}}}
#' where each \eqn{r} is the Pearson, Spearman, or Kendall correlation of
#' two sets of distances. As in `vegan::mantel.partial()`, the p-value comes
#' from permutations of the samples of `dm`, with `y` and `given` held fixed:
#' \eqn{r_{xy}} and \eqn{r_{xz}} are recomputed for each permutation, and
#' \eqn{r_{yz}} is computed once. The p-value is the proportion of
#' permutations, counting the observed one, with a partial correlation at
#' least as extreme, as in [mantel()].
#'
#' Its p-values can be too small when the distances are spatially
#' autocorrelated (Legendre & Fortin 2010; Guillot & Rousset 2013).
#'
#' When `y` and `given`, or `dm` and `given`, are perfectly correlated, there
#' is no partial correlation: the statistic and p-value are `NA`, with a
#' warning.
#'
#'
#' **Speed, memory, and reproducibility**
#'
#' As for [mantel()]: each permutation is one pass over the distances (two
#' correlations, \eqn{r_{xy}} and \eqn{r_{xz}}, in the same pass), with no
#' \eqn{n \times n} matrix, and permutations run in parallel. They come from
#' `seed`, so p-values are identical from run to run and for any number of
#' `cpus`, and agree with `vegan::mantel.partial()`'s exactly when the same
#' `permutations` matrix is given to both.
#'
#'
#' **Differences from vegan::mantel.partial()**
#'
#' * `y` and `given` may also be numeric vectors, one value per sample, or
#'   names of columns of `data`.
#' * Samples are matched by name between `dm`, `y`, `given`, `data`, and
#'   `strata`.
#' * `alternative` adds lower-tail and two-sided tests.
#' * There's no `na.rm`: distances must not be `NA`.
#'
#' @inheritSection mieco_split Splitting
#'
#' @references
#' `r mieco_refs('guillot2013', 'legendre2010', 'legendre2012_s10_5', 'smouse1986')`
#'
#' @seealso [mantel()], [mantel_correlogram()], [mantel_regression()], [dist_test()], [beta_div()]
#'
#' @export
#' @examples
#'     # 30 samples along a pH gradient, which shifts the first five genera,
#'     # at random locations.
#'     set.seed(1)
#'     counts <- matrix(rpois(30 * 20, 5), 30, 20)
#'     rownames(counts) <- paste0('S', 1:30)
#'     meta <- data.frame(
#'       row.names = rownames(counts),
#'       ph  = round(runif(30, 6, 8), 1),
#'       lat = runif(30, 30, 35),
#'       lon = runif(30, -100, -95) )
#'     counts[, 1:5] <- counts[, 1:5] + round(4 * (meta$ph - 6))
#'
#'     dm  <- bray(counts)
#'     geo <- dist(meta[, c('lat', 'lon')])
#'
#'     # Are samples that differ more in pH also more different in
#'     # community composition, beyond the effect of geographic distance?
#'     mantel_partial(dm, 'ph', given = geo, data = meta)
#'
#'     # With rank correlation.
#'     mantel_partial(dm, 'ph', given = geo, data = meta, method = 'spearman')
#'
#'     # The same, through dist_test().
#'     dist_test(dm, 'mantel_partial', 'ph', meta, given = geo, method = 'spearman')
#'
mantel_partial <- function (
    dm, y, given, data = NULL, method = 'pearson',
    permutations = 999L, strata = NULL, alternative = 'greater',
    seed = 0L,
    p_adjust = 'holm', split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  native_fn('mantel_partial')
}


#------------------------------------------------------------------------------
# stats::dist(m) for a finite, numeric matrix `m`: Euclidean distances
# between its rows, in the same order, with the same labels, and the same
# bits on every platform: mieco's C, which rounds each operation, as
# stats::dist()'s C does on x86-64. Elsewhere a compiler may fuse its
# `dist += dev * dev` into one multiply-add (clang does on Apple silicon),
# which moves distances that should tie apart, and so changes ranks
# (method = 'spearman'). Not in R arithmetic either: R's vectorised sqrt()
# is not correctly rounded in some Windows builds (R 4.5.3, R 3.6.3). Nor
# is the C library's sqrt() on Windows (mingw-w64), which a build at -O0
# (devtools::load_all(), covr) calls: hence C_coord_dist()'s sqrt_cr().
#------------------------------------------------------------------------------
coord_dist <- function (m) {
  storage.mode(m) <- 'double'
  structure(
    .Call(C_coord_dist, m), Size = nrow(m), Labels = rownames(m),
    Diag = FALSE, Upper = FALSE, method = 'euclidean', class = 'dist' )
}



#------------------------------------------------------------------------------
# Lines added to print_mieco_test()'s printout.
#------------------------------------------------------------------------------
test_details_mieco_mantel <- function (x, digits) {
  c(
    paste0('Correlation: ', switch(x$method,
      pearson  = "Pearson's product-moment correlation",
      spearman = "Spearman's rank correlation rho",
      kendall  = "Kendall's rank correlation tau-b" )),
    paste0('Alternative: ', switch(x$alternative,
      greater   = 'greater (r is more positive than by chance)',
      less      = 'less (r is more negative than by chance)',
      two.sided = 'two-sided (|r| is larger than by chance)' )),
    paste0('Samples: ', x$n) )
}



#------------------------------------------------------------------------------
# One row, as for every test, named for the function that ran it (and its
# dist_test() id): 'mantel' or 'mantel_partial'.
#------------------------------------------------------------------------------
as_data_frame_mieco_mantel <- function (x, row.names = NULL, optional = FALSE, ...) {
  df <- as_data_frame_mieco_test(x, row.names = row.names, optional = optional, ...)
  if (isTRUE(x$partial)) df$test <- 'mantel_partial'
  df
}



#------------------------------------------------------------------------------
# Distances (or any values) centred and scaled to unit length, after ranking
# for Spearman: their Pearson correlation is then a dot product. Also
# bioenv()'s.
#------------------------------------------------------------------------------
mantel_std <- function (v, method) {
  if (method == 'spearman') v <- rank(v)
  v  <- v - core_mean(v)
  ss <- core_sum(v * v)
  # Very small or large values: scale first, so that the sum of squares
  # neither underflows nor overflows.
  if (!(is.finite(ss) && ss >= 1e-290) && max(abs(v)) > 0) {
    v  <- v / max(abs(v))
    ss <- core_sum(v * v)
  }
  v / sqrt(ss)
}


# Kendall: integer codes 0 .. K - 1 of the distinct values, and the pairs of
# pairs tied in codes. Also bioenv()'s.
mantel_codes <- function (v) match(v, sort.int(unique(v))) - 1L
mantel_tied  <- function (codes) {
  cnt <- as.double(tabulate(codes + 1L))
  sum(cnt * (cnt - 1) / 2)
}
