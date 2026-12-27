# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Mantel Correlogram
#'
#' How does community similarity change with distance? Splits the distances
#' between samples (geographic, or any other) into classes, and for each
#' class runs a Mantel test of `dm` against a matrix marking the pairs of
#' samples in that class. Gives the same classes, statistics, and p-values
#' as `vegan::mantel.correlog()`, computing every class's test in one pass
#' of parallel C per permutation.
#'
#' @inheritParams mantel
#'
#' @param y  The distances to split into classes: a `dist` object or a
#'        symmetric numeric matrix, matched to `dm`'s samples by name when
#'        both have names, otherwise in the same order; or the samples'
#'        coordinates, a numeric matrix or data frame with one row per sample
#'        (matched by row name, else in the same order), whose Euclidean
#'        distances are used, as `vegan::mantel.correlog()`'s `XY` (a square,
#'        symmetric matrix with a zero diagonal is taken as distances); or
#'        numeric values, one per sample, whose absolute differences are
#'        used. With `data`, the name of one of its numeric columns (one value
#'        per sample), or the names of several (coordinates).
#'
#' @param data  Optional sample metadata: a data frame with one row per
#'        sample, whose columns `y` and `strata` can name. Rows are matched to
#'        the samples in `dm` by row name, and rows for other samples are
#'        ignored; without row names, they must be in the same order as `dm`.
#'        Default: `NULL`.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param breaks  The boundaries of the distance classes: an increasing
#'        numeric vector, `n_classes + 1` values from the start of the first
#'        class to the end of the last. Distances outside them are in no
#'        class. Default: `NULL`, for `n_classes` classes of equal width from
#'        the smallest distance in `y` to the largest.
#'
#' @param n_classes  The number of classes of equal width, when `breaks`
#'        isn't given. `"auto"` (the default) uses Sturges' rule,
#'        \eqn{\lceil \log_2 N + 1 \rceil} for \eqn{N} pairs of samples, as
#'        `vegan::mantel.correlog()` does, and says which (see
#'        [mieco_conditions]); `NULL` is the same.
#'
#' @param cutoff  `TRUE` to test, in the second half of the classes, only the
#'        classes whose pairs include every sample, as
#'        `vegan::mantel.correlog()` does; `FALSE` to test every class.
#'        Default: `TRUE`.
#'
#' @param alternative  Which correlations count as more extreme than each
#'        class's observed one: `'sign'`, in the direction of its sign (more
#'        positive when it is positive, more negative otherwise), as in
#'        `vegan::mantel.correlog()`; `'greater'` (more positive); `'less'`
#'        (more negative); or `'two.sided'` (larger in absolute value).
#'        Default: `'sign'`.
#'
#' @param p_adjust  How to adjust the classes' p-values for multiple testing:
#'        any method of [stats::p.adjust()] (`'none'` for no adjustment), or
#'        `'sidak'`. Default: `'holm'`.
#'
#' @param progressive  `TRUE` for a progressive adjustment, as
#'        `vegan::mantel.correlog()` does by default (Legendre & Legendre
#'        2012): the first tested class's p-value is not adjusted, and the
#'        k-th's is adjusted together with those of the k - 1 tested classes
#'        before it, at shorter distances. `FALSE` adjusts all the tested
#'        classes' p-values together. Default: `TRUE`.
#'
#' @param permutations  The number of permutations. Default: `999`.
#'        Alternatively, a matrix with one permutation of `1:n` per row, as
#'        from `permute::shuffleSet()`, to use instead of random ones. Each
#'        permutation shuffles the samples of `y` (the distance classes),
#'        with `dm` held fixed, as in `vegan::mantel.correlog()`.
#'
#' @param split  To draw the correlogram separately within each level of a column of
#'        `data` (each body site, say), on that level's samples alone: its
#'        name, or one value per sample. With `progressive = TRUE`, the
#'        p-values of each level are adjusted alone. The plot has a panel per
#'        level. See "Splitting" below, and [mieco_split]. `NULL` (the
#'        default) for one analysis of all the samples.
#'
#' @param split_adjust  With `split`, and `progressive = FALSE`: `'all'` (the
#'        default) adjusts the p-values by `p_adjust` over the classes of all
#'        the levels together, `'level'` within each level. With `progressive
#'        = TRUE`, each class is adjusted with the nearer classes of its
#'        level, so that it can only be `'level'`, which is then the default.
#'
#' @return A mieco result (see [mieco]) of kind `mantel_correlogram`: a
#'   data frame with one row per distance class, in order of distance:
#'
#'   * `class_from`, `class_to`: The class's boundaries. A class holds the
#'     pairs whose distance in `y` is greater than `class_from` and at most
#'     `class_to`; the first class also holds those equal to its
#'     `class_from`.
#'   * `class_mid`: The class's midpoint, `vegan::mantel.correlog()`'s
#'     `class.index`.
#'   * `n_pairs`: The number of pairs of samples in the class.
#'     `vegan::mantel.correlog()`'s `n.dist` is twice this: it counts each
#'     pair twice, as in a full distance matrix.
#'   * `r`: The Mantel statistic, the correlation of `dm` with a matrix that
#'     is 0 for the pairs in the class and 1 for the others. It is positive
#'     when samples in the class are more similar than other pairs (positive
#'     autocorrelation). `NA` for a class that isn't tested.
#'   * `p_value`: Its permutation p-value.
#'   * `p_adjusted`: `p_value` adjusted for multiple testing, with
#'     `p_adjust` and `progressive`.
#'
#'   A class is tested when it has at least one pair of samples, but not
#'   every pair; with `cutoff = TRUE`, the classes after the first half
#'   (after class \eqn{\lfloor K/2 \rfloor} of \eqn{K}) are tested only when
#'   their pairs include every sample.
#'
#'   Attributes: `breaks` (the classes' boundaries), `method`,
#'   `alternative`, `p_adjust`, `progressive`, `n_perm`, `permutation`
#'   (`'free'`, `'within strata'`, or `'supplied matrix'`), and `r_perm`, a
#'   matrix of the permutations' statistics, one row per class (`NA` for
#'   classes that aren't tested). `plot()` draws the correlogram with
#'   [plot_correlogram()] (see [mantel_correlogram_plots]).
#'
#' @details
#'
#' **Method**
#'
#' A Mantel correlogram (Sokal 1986; Oden & Sokal 1986; Legendre & Legendre
#' 2012) shows how the similarity of samples changes with the distance
#' between them. The pairs of samples are grouped into classes by their
#' distance in `y`, and for each class \eqn{k}, the Mantel statistic is the
#' correlation of the distances `dm` with a model matrix that is 0 for the
#' pairs in class \eqn{k} and 1 for the others. So a positive statistic
#' means that samples in that class are more similar than other pairs, and a
#' negative one that they are less similar. Each statistic is tested by
#' permuting the samples, as in [mantel()]; all classes share the same
#' permutations. Borcard & Legendre (2012) found that the test has correct
#' type I error, unlike simple and partial Mantel tests of spatial
#' structure.
#'
#' By default, the p-values are one-tailed in the direction of each
#' statistic's sign, \eqn{(1 + \#\{r_{perm} \ge r\}) / (1 + permutations)}
#' when \eqn{r > 0}, and \eqn{(1 + \#\{r_{perm} \le r\}) / (1 + permutations)}
#' otherwise (a statistic within `1e-12` of 0 counts as 0), as in
#' `vegan::mantel.correlog()`. As in `vegan::mantel()`,
#' permuted statistics within `sqrt(.Machine$double.eps)` of the observed one
#' count as ties. More permutations are needed than for a single test, for
#' the adjusted p-values of the later classes to reach significance.
#'
#'
#' **Speed and memory**
#'
#' The correlation of `dm` with a class's 0/1 matrix depends on the
#' permutation only through the sum of `dm` over the pairs in the class:
#' Pearson's r on the standardized distances (Spearman's on their ranks),
#' and Kendall's tau-b on their midranks, as a Mann-Whitney statistic. So
#' each permutation is one pass over the \eqn{n(n-1)/2} pairs, which sums
#' every class at once, with no \eqn{n \times n} matrix, where
#' `vegan::mantel.correlog()` runs a separate Mantel test per class (and
#' Kendall's tau in \eqn{O(n^4)} each). Permutations run in parallel.
#'
#'
#' **Reproducibility**
#'
#' The permutations come from `seed`, not from R's random number generator,
#' so `set.seed()` has no effect, and p-values are identical from run to run
#' and for any number of `cpus`. They differ from `vegan::mantel.correlog()`'s
#' random permutations, which differ between classes, so p-values agree with
#' it only up to sampling error.
#'
#'
#' **Differences from vegan::mantel.correlog()**
#'
#' * `y` may also be numeric values per sample, or columns of `data`.
#'   Samples are matched by name between `dm`, `y`, `data`, and `strata`.
#' * `n_pairs` counts each pair of samples once; `n.dist` counts it twice.
#' * `alternative` adds upper-tail, lower-tail, and two-sided tests.
#' * vegan lowers the first boundary by `.Machine$double.eps` to put the
#'   smallest distance in the first class, which fails for distances of
#'   about 2 or more: their closest pairs then fall in no class. Here the
#'   first class includes its lower boundary.
#' * When a class is left untested between tested classes (it has no pairs,
#'   or, with `cutoff`, lacks a sample), vegan adjusts only the p-values
#'   before it, and gives the later classes no adjusted p-value. Here every
#'   tested class's p-value is adjusted, in order of distance.
#' * Permutations can be restricted to `strata`, or given as a matrix,
#'   which every class shares.
#'
#' @inheritSection mieco_split Splitting
#'
#' @references
#' `r mieco_refs('borcard2012', 'legendre2012_s13_1', 'oden1986', 'sokal1986', 'sturges1926')`
#'
#' @seealso [mantel()], [mantel_partial()], [mantel_regression()], [mantel_correlogram_plots]
#'
#' @export
#' @examples
#'     # 40 samples on a 2-D landscape, whose communities change gradually
#'     # across it.
#'     set.seed(1)
#'     meta <- data.frame(
#'       row.names = paste0('S', 1:40),
#'       x = runif(40, 0, 10),
#'       y = runif(40, 0, 10) )
#'     counts <- matrix(rpois(40 * 20, 5), 40, 20)
#'     counts[, 1:5] <- counts[, 1:5] + round(2 * meta$x)
#'     rownames(counts) <- rownames(meta)
#'
#'     dm <- bray(counts)
#'
#'     # Are nearby samples more similar, and distant ones less?
#'     res <- mantel_correlogram(dm, c('x', 'y'), meta)
#'     res
#'     plot(res)
#'
#'     # Five classes, tested with Spearman's rank correlation.
#'     mantel_correlogram(dm, dist(meta), n_classes = 5, method = 'spearman')
#'
mantel_correlogram <- function (
    dm, y, data = NULL, breaks = NULL, n_classes = 'auto', cutoff = TRUE,
    method = 'pearson', permutations = 999L, p_adjust = 'holm',
    progressive = TRUE, strata = NULL, alternative = 'sign', seed = 0L,
    split = NULL, split_adjust = c('all', 'level'),
    cpus = n_cpus() ) {
  native_fn('mantel_correlogram')
}


#------------------------------------------------------------------------------
# `p_adjust`: a method of stats::p.adjust(), or vegan's 'sidak'.
#------------------------------------------------------------------------------
correlogram_p_adjust <- function (p_adjust) {
  opts <- c(stats::p.adjust.methods, 'sidak')
  m    <- if (is.character(p_adjust) && length(p_adjust) == 1 && !is.na(p_adjust))
            pmatch(p_adjust, opts)
          else NA_integer_
  if (is.na(m))
    stop_input(
      '`p_adjust` must be one of ', paste0("'", opts, "'", collapse = ', '),
      ' (see stats::p.adjust()).', arg = 'p_adjust' )
  opts[[m]]
}


#' Plot of a Mantel Correlogram
#'
#' `plot()` of a [mantel_correlogram()] result draws [plot_correlogram()]:
#' the Mantel statistic of each tested distance class against the class's
#' midpoint, as `plot()` of `vegan::mantel.correlog()` does, with filled
#' squares for the classes whose adjusted p-value is at most `alpha`, and
#' open squares for the others.
#'
#' @section Arguments:
#' Given to `plot()` or to [plot_correlogram()], after `x`:
#'
#' * `alpha`: The significance level of the filled squares, compared with
#'   `p_adjusted` (with `p_value` when there are no adjusted p-values).
#'   Default: `0.05`.
#' * `...`: Passed on to [graphics::plot()]: `main`, `xlab`, `ylab`, `col`,
#'   `xlim`, `ylim`, and so on.
#'
#' @return `x`, invisibly.
#'
#' @seealso [mantel_correlogram()], [mieco_plots]
#'
#' @name mantel_correlogram_plots
#' @examples
#'     set.seed(1)
#'     xy <- matrix(runif(60, 0, 10), 30, 2)
#'     counts <- matrix(rpois(30 * 10, 5), 30, 10)
#'     counts[, 1:3] <- counts[, 1:3] + round(2 * xy[, 1])
#'
#'     res <- mantel_correlogram(bray(counts), xy)
#'     plot(res)
#'     plot_correlogram(res, alpha = 0.01, main = 'Distance decay')
NULL


# Draws a mantel_correlogram() result: plot_correlogram()
# (?mantel_correlogram_plots).
plot_mieco_mantel_correlogram <- function (x, alpha = 0.05, ...) drawn_by_core()
