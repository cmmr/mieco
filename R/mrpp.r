# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Multi-Response Permutation Procedure (MRPP)
#'
#' Tests whether samples are more similar to the other samples in their group
#' than to samples in other groups. Gives the same statistics as
#' `vegan::mrpp()`: the observed and expected weighted mean within-group
#' distance (\eqn{\delta}), the chance-corrected within-group agreement
#' \eqn{A}, the mean distance within each group, and a permutation p-value.
#' Also gives the standardized effect size \eqn{z} that
#' `summary(vegan::permustats())` reports. Computes them in parallel C,
#' straight from the distances.
#'
#' @inheritParams documentation
#'
#' @param dm  A `dist` object, such as from [beta_div()] or [bray()], or a
#'        symmetric numeric matrix of distances. Must not contain `NA`s or
#'        negative values.
#'
#' @param groups  Each sample's group: a vector or factor with one value per
#'        sample, matched to the samples in `dm` by name when both are named,
#'        else in the same order as `dm`. Or, when `data` is given, the name of
#'        one of its columns (or a vector with one value per row of `data`).
#'        Values are treated as categories, even if they are numbers.
#'
#' @param data  Optional sample metadata: a data frame with one row per
#'        sample, holding `groups` (and `strata`) as columns. Rows are matched
#'        to the samples in `dm` by row name, and rows for other samples are
#'        ignored; without row names, they must be in the same order as `dm`.
#'        Default: `NULL`.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param weights  How to weight each group's mean within-group distance in
#'        \eqn{\delta}, by its number of samples \eqn{n}:
#'
#'   * `'n'`: \eqn{n}, as recommended by Mielke & Berry (2001). The default,
#'     and `vegan::mrpp()`'s `weight.type = 1`.
#'   * `'n-1'`: \eqn{n - 1}. `weight.type = 2`.
#'   * `'n(n-1)'`: \eqn{n(n - 1)}, the number of pairs of samples, so that
#'     \eqn{\delta} is the mean of all within-group distances.
#'     `weight.type = 3`.
#'
#'   `1`, `2`, or `3` are also accepted, as in `vegan::mrpp()`.
#'
#' @param permutations  The number of permutations. Default: `999`.
#'        Alternatively, a matrix with one permutation of `1:n` per row, as
#'        from `permute::shuffleSet()`, to use instead of random ones.
#'
#' @param seed  An integer seed for the random permutations. The same seed
#'        gives the same p-values. Default: `0`
#'
#' @param split  To run the test separately within each level of a column of
#'        `data` (each body site, say), on the distances between that level's
#'        samples: its name, or one value per sample, as `groups`. The result
#'        then has a row per level, with p-values adjusted over all of them,
#'        and a chart of them: see "Splitting" below, and [mieco_split] (which says how it differs from `strata`).
#'        `NULL` (the default) for one test of all the samples.
#'
#' @param split_adjust  With `split`: `'all'` (the default) adjusts the
#'        p-values by `p_adjust` over all the levels together, `'level'`
#'        within each level alone.
#'
#' @return A mieco result (see [mieco]) of kind `c("mrpp", "test")`: a
#'   list, which prints as a summary. `as.data.frame()` gives its first
#'   four fields as one row, with the same columns as mieco's other
#'   permutation tests. Its fields:
#'
#'   * `statistic`: The observed \eqn{\delta}, named `delta`: the weighted
#'     mean of the groups' mean within-group distances.
#'   * `p_value`: The permutation p-value: the proportion of permutations,
#'     counting the observed one, with a \eqn{\delta} as small as or smaller
#'     than the observed one.
#'   * `z`: The standardized effect size,
#'     `(delta - mean(delta_perm)) / sd(delta_perm)`. Negative when samples
#'     are closer within groups than expected by chance.
#'   * `n_perm`: The number of permutations.
#'   * `expected_delta`: The expected \eqn{\delta} under the null hypothesis:
#'     the mean of all the distances.
#'   * `A`: Chance-corrected within-group agreement,
#'     `1 - delta / expected_delta`.
#'   * `class_delta`: Each group's mean within-group distance (`NA` for a
#'     group of one sample).
#'   * `class_n`: Each group's number of samples.
#'   * `weights`: The `weights` used.
#'   * `pairwise`: With `pairwise = TRUE`, a data frame with one row per pair
#'     of groups, named like `"a-b"`, and columns `delta`, `A`, `z`, `n` (the
#'     pair's samples), `n_perm`, `p_value`, and `p_adjusted`. See
#'     **Pairwise comparisons**. Otherwise `NULL`.
#'   * `p_adjust`: With `pairwise = TRUE`, the `p_adjust` method used.
#'     Otherwise `NULL`.
#'   * `permutation`: How samples were permuted: `'free'`, `'within strata'`,
#'     or `'supplied matrix'`.
#'
#'   Attribute `delta_perm` holds the \eqn{\delta} of each permutation, as
#'   `vegan::mrpp()`'s `boot.deltas`. `plot()` draws [plot_bar()] or
#'   [plot_null()] (see [test_plots]).
#'
#' @inheritSection pairwise_section Pairwise comparisons
#'
#' @details
#'
#' **Method**
#'
#' MRPP (Mielke et al. 1976; Mielke & Berry 2001) asks whether samples in the
#' same group are closer to each other than samples drawn at random. With
#' \eqn{\bar{d}_g} the mean distance between the \eqn{n_g (n_g - 1) / 2}
#' pairs of samples in group \eqn{g}, the test statistic is their weighted
#' mean
#' \deqn{\delta = \sum_g C_g \bar{d}_g, \quad C_g = w_g / \sum_h w_h}
#' with weights \eqn{w_g} from `weights`. Groups of one sample have no pairs,
#' so they are left out, as in `vegan::mrpp()`. The expected value of
#' \eqn{\delta} over all permutations of the samples is the mean of all the
#' distances, and the chance-corrected within-group agreement is
#' \eqn{A = 1 - \delta / E(\delta)} (McCune & Grace 2002): 1 when samples are
#' identical within groups, 0 when groups are no more alike than chance, and
#' negative when they are less alike.
#'
#' For each permutation, the group labels are shuffled among the samples and
#' \eqn{\delta} is recomputed. The p-value is
#' \eqn{(1 + \#\{\delta_{perm} \le \delta\}) / (1 + permutations)}. As in
#' `vegan::mrpp()`, permuted values within `sqrt(.Machine$double.eps)` of the
#' observed one count as ties. The standardized effect size \eqn{z} compares
#' the observed \eqn{\delta} with the permuted ones, using their mean and
#' (sample) standard deviation, as `summary(vegan::permustats())` does. It is
#' `NA` with fewer than two permutations, or when every permutation gives the
#' same \eqn{\delta}.
#'
#'
#' **Speed and memory**
#'
#' With \eqn{S_g} the sum of the distances within group \eqn{g},
#' \eqn{\delta = \sum_g c_g S_g} for constants \eqn{c_g}. So each
#' permutation costs one comparison per pair of samples, read straight from
#' `dm`, with no \eqn{n \times n} matrix. Many permutations share each pass
#' over the distances, and permutations run in parallel.
#'
#'
#' **Reproducibility**
#'
#' The permutations come from `seed`, not from R's random number generator,
#' so `set.seed()` has no effect, and each permutation has a random number
#' stream of its own. Results are identical from run to run and for any
#' number of `cpus`. The random permutations differ from `vegan::mrpp()`'s,
#' so p-values and \eqn{z} agree with it only up to sampling error, unless
#' the same `permutations` matrix is given to both.
#'
#'
#' **Differences from vegan::mrpp()**
#'
#' * `mrpp()` takes distances, not a community table: compute them first
#'   with [beta_div()] or a metric function such as [bray()].
#' * `A` is reported even with `permutations = 0`; `vegan::mrpp()` gives
#'   `NA` then.
#' * A group of one sample has a `class_delta` of `NA`, where
#'   `vegan::mrpp()` has `NaN`.
#' * `mrpp()` does not compute the classification strength (`CS`), which
#'   `vegan::mrpp()` also leaves `NA`.
#' * `strata` permutes freely within strata. For other restricted designs,
#'   pass a `permutations` matrix from `permute::shuffleSet()`.
#'
#' @inheritSection mieco_split Splitting
#'
#' @references
#' `r mieco_refs('mccune2002', 'mielke1976', 'mielke2001')`
#'
#' @seealso [permanova()], [beta_div()]
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # 30 samples in three treatment groups. The 'high' group has more
#'     # of the first five genera.
#'     set.seed(1)
#'     counts <- matrix(rpois(30 * 20, 5), 30, 20)
#'     rownames(counts) <- paste0('S', 1:30)
#'     meta <- data.frame(
#'       row.names = rownames(counts),
#'       treatment = rep(c('ctrl', 'low', 'high'), each = 10),
#'       site      = rep(c('A', 'B'), 15) )
#'     high <- meta$treatment == 'high'
#'     counts[high, 1:5] <- counts[high, 1:5] + 5
#'
#'     dm <- bray(counts)
#'
#'     # Are samples more alike within treatment groups?
#'     res <- mrpp(dm, 'treatment', meta)
#'     res
#'
#'     # Each group's mean within-group distance, and the permutations.
#'     plot(res)
#'     plot(res, type = 'null')
#'
#'     # The same, with the groups as a vector.
#'     res <- mrpp(dm, meta$treatment)
#'     as.data.frame(res)
#'
#'     # Permuting only within sites.
#'     mrpp(dm, 'treatment', meta, strata = 'site')
#'
#'     # Each pair of treatments, with Holm-adjusted p-values.
#'     mrpp(dm, 'treatment', meta, pairwise = TRUE)$pairwise
#'
mrpp <- function (
    dm, groups, data = NULL, weights = 'n', pairwise = FALSE,
    p_adjust = 'holm', permutations = 999L, strata = NULL, seed = 0L,
    split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  native_fn('mrpp')
}



# Printed after the core results: each group's mean distance and size, and
# the expected delta and A.
test_details_mieco_mrpp <- function (x, digits) {

  fmt <- function (v) ifelse(is.na(v), 'NA', formatC(v, digits = digits, format = 'g'))

  tbl <- rbind(delta = fmt(x$class_delta), n = as.character(x$class_n))

  c(
    paste0('Mean within-group distances (weights: ', x$weights, '):'),
    utils::capture.output(print(noquote(tbl), right = TRUE)),
    '',
    paste0('Expected delta: ', fmt(x$expected_delta)),
    paste0('Chance-corrected within-group agreement A: ', fmt(x$A)),
    pairwise_details(x, digits) )
}
