# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# assoc_spearman(), assoc_pearson(): plain correlations between the features
# of one table, with p-values, as Hmisc::rcorr() and psych::corr.test()
# compute them (both GPL: only their outputs are used, for the tests). The
# correlations are cross_assoc()'s kernel with y = x (the packed lower
# triangle: src/core/cross_assoc.c), and the p-values follow
# scipy.stats.spearmanr() and pearsonr() (SciPy 1.18, BSD-3). See
# plans/assoc_correlation.md.



#' Spearman and Pearson Correlation Networks
#'
#' Correlates every pair of features of one table, with a p-value for each:
#' the plain correlation network that most co-occurrence studies build
#' (often with `Hmisc::rcorr()`), ready for [assoc_network()] with both a
#' cutoff on \eqn{|r|} and one on the adjusted p-values.
#'
#' @inheritParams documentation
#'
#' @param counts  A numeric matrix of counts (samples \eqn{\times}
#'        features), or any of the objects listed under **Input Types**, or
#'        any numeric table without `NA`s with `norm = 'none'`.
#'        Correlations are taken between the **features** (the columns when
#'        `margin = 1`), and need at least 2 features and 3 samples.
#'
#' @param norm  How `counts` is transformed first: any of [normalize()]'s
#'        norms (`'percent'`, `'clr'`, `'log'`, `'rclr'`, `'hellinger'`,
#'        ..., `'none'`). Default: `'percent'` (relative abundances) for
#'        `assoc_spearman()`, `'clr'` for `assoc_pearson()`. See **Which
#'        transformation**.
#'
#' @param pseudocount  For `norm = 'clr'` or `'log'`: the value added to
#'        every count first. `"auto"` (the default) adds nothing when `counts` has no zeros, else
#'        half the smallest value above zero, to two significant digits (0.5
#'        for counts), and says so (see [mieco_conditions]); `NULL` is the
#'        same. See **Pseudocount**.
#'
#' @param permutations  `0` (the default) for p-values from Student's
#'        \eqn{t} (see **P-values**); a number of permutations for
#'        permutation p-values; or a matrix with one permutation of `1:n`
#'        per row (`n` the samples), to use instead of random ones.
#'
#' @param seed  An integer seed for the random permutations. The same
#'        `seed` gives the same results, for any number of `cpus`.
#'        Default: `0`.
#'
#' @param clust  Whether and how to cluster the features (rows and columns)
#'        of the result, as for [vlr()] (see [beta_div()]'s `clust`). The
#'        correlations are clustered as the dissimilarities \eqn{1 - r}.
#'        Not with a constant feature, whose correlations are `NA`: leave
#'        it out first.
#'
#' @return A `dist` object **over the features** (the packed lower
#'   triangle, as [sparcc()] returns), labelled with the feature names, a
#'   mieco result of kind `dist` (see [mieco]), so that `plot()` draws it
#'   as a heatmap (see [dist_plots]). Its title is `"Spearman Correlation"`
#'   or `"Pearson Correlation"` (followed by "of" the title of `counts`,
#'   when it has one). Besides `dist`'s `Size`, `Labels`, `Diag` and
#'   `Upper`, its attributes are:
#'
#'   * `method`: `"assoc_spearman"` or `"assoc_pearson"`.
#'   * `n_samples`: the number of samples used.
#'   * `p_value`: one two-sided p-value per pair, **parallel to the
#'     triangle** (same length and order: `p_value[k]` belongs to `x[k]`).
#'     Not adjusted for testing every pair: [assoc_network()] and
#'     [assoc_pairs()] adjust them with their `p_adjust` (Benjamini-Hochberg
#'     by default), or see [stats::p.adjust()].
#'   * `n_perm`: with permutations, how many.
#'   * `order`: with `clust`, each feature's position in the input.
#'
#'   The correlations are a **similarity** in a `dist` container:
#'   `as.matrix()` puts 0 on the diagonal, where they are 1, and they must
#'   not be given as `dm` to an ordination or test. For a dissimilarity,
#'   use `1 - r`.
#'
#' @details
#' Pearson's \eqn{r} correlates the (transformed) values; Spearman's
#' \eqn{\rho} is Pearson's \eqn{r} of their ranks (ties given their average
#' rank). Both are the values of [stats::cor()], and of [cross_assoc()]
#' with `y` the same table: `assoc_spearman(counts)` is the lower triangle
#' of `cross_assoc(counts, counts, y_norm = 'percent')`, exactly, computed
#' once per pair and stored as a `dist`, without forming the \eqn{p \times
#' p} matrices of \eqn{r}, \eqn{n} and \eqn{P} that `Hmisc::rcorr()` does.
#' The pairs are computed in C, in parallel over the features; sparse
#' tables stay sparse.
#'
#' A feature that is constant over the samples (all zeros, say) has no
#' correlation: its pairs are `NA`, with a warning, as [stats::cor()] and
#' `Hmisc::rcorr()` give. `NA`s in `counts` are an error.
#'
#' **The Hmisc recipe.** `assoc_network(assoc_spearman(counts),
#' threshold = 0.6, alpha = 0.01)` keeps the pairs with \eqn{|\rho| \ge
#' 0.6} whose Benjamini-Hochberg adjusted p-value is at most 0.01, the
#' cutoffs most papers use, and analyses the network.
#'
#' **When is a plain correlation enough?** Relative abundances are
#' compositional: when one feature grows, the shares of all the others
#' fall, so features can correlate only because the shares must sum to
#' one, and true correlations between their absolute abundances can be
#' hidden (Pearson 1897; Friedman & Alm 2012). The effect is strongest with
#' few, uneven features, and fades with many even ones. [sparcc()]
#' estimates the correlations of the absolute abundances instead,
#' [spiec_easi_mb()] the direct (conditional) associations, and
#' [secom_spearman()] corrects for each sample's sequencing bias. In
#' benchmarks, though, plain correlations such as Spearman's did about as
#' well as several compositionally aware methods in many settings (Weiss et
#' al. 2016; reviewed by Roettjers & Faust 2018), so with many features a
#' plain Spearman network is a defensible first look. `assoc_pearson()` defaults to
#' `norm = 'clr'` because Pearson's \eqn{r} of proportions is the textbook
#' case of a spurious correlation.
#'
#' **Which transformation.** Spearman's \eqn{\rho} depends only on the order
#' of each feature's values across samples, so transformations of one
#' feature at a time (logs, ranks) don't change it. Transformations of one
#' sample at a time do: relative abundances (`norm = 'percent'`) rank the
#' samples differently from raw counts. With many zeros, Spearman's
#' \eqn{\rho} on relative abundances is dominated by presence and absence:
#' every zero gets the same rank.
#'
#' @section P-values:
#'   With `permutations = 0`, the p-values are two-sided, from Student's
#'   \eqn{t = r \sqrt{(n - 2) / (1 - r^2)}} with \eqn{n - 2} degrees of
#'   freedom, as `scipy.stats.spearmanr()` and `pearsonr()`,
#'   `Hmisc::rcorr()` and `psych::corr.test()` compute them. \eqn{|r| = 1}
#'   gives \eqn{p = 0}. [stats::cor.test()] gives the same with `exact =
#'   FALSE`; by default it gives Spearman's from the exact distribution of
#'   \eqn{\rho} for fewer than 1290 samples without ties.
#'
#'   With `permutations`, the samples of the second feature of each pair
#'   are permuted, with the same permutations for every pair (within
#'   `strata`), and \eqn{p = (1 + \#\{|r_b| \ge |r|\}) / (B + 1)} for
#'   \eqn{B} permutations.
#'
#'   None of these p-values allows for the correlations between features,
#'   which make the pairs' tests far from independent; the adjusted
#'   p-values are a guide to which correlations are strong for their sample
#'   size, not a guarantee of the false discovery rate.
#'
#' @section Fisher's z:
#'   [assoc_network_diff()] compares two groups' correlations with Fisher's
#'   \eqn{z}. For `assoc_pearson()` that is the textbook test; for
#'   `assoc_spearman()` it is an approximation, slightly anticonservative
#'   (the variance of \eqn{\mathrm{atanh}\,\rho} is a little above \eqn{1/(n
#'   - 3)}).
#'
#' @section Differences from Hmisc and psych:
#'   * `Hmisc::rcorr()` gives the same correlations and p-values as `r` and
#'     `P` matrices, computing the p-values as one minus a probability, so
#'     those below about \eqn{10^{-8}} are accurate only to about
#'     \eqn{10^{-16}} absolutely, and those below about \eqn{10^{-16}} are 0.
#'     It doesn't adjust them, and it allows `NA`s (pairwise complete
#'     observations), which these functions do not.
#'   * `psych::corr.test(x, method = 'spearman', adjust = 'BH')` gives the
#'     same values and p-values; its adjusted p-values (above the diagonal)
#'     are adjusted over the \eqn{p(p - 1)/2} pairs, as [assoc_network()]
#'     and [assoc_pairs()] adjust them.
#'   * `WGCNA::corAndPvalue()` gives the same Pearson correlations and
#'     p-values.
#'
#' @inheritSection pseudocount_section Pseudocount
#' @inheritSection documentation Input Types
#'
#' @references
#' `r mieco_refs('friedman2012', 'pearson1896', 'pearson1897', 'roettjers2018', 'spearman1904', 'weiss2016')`
#'
#' @seealso [assoc_network()], [assoc_pairs()]; [sparcc()],
#'   [spiec_easi_mb()] and [secom_spearman()] for compositionally aware
#'   associations; [cross_assoc()] to correlate the features of two
#'   tables; [feature_assoc()].
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # 60 samples of 20 taxa, whose first two, and 3 and 4, are linked
#'     set.seed(1)
#'     basis <- matrix(rnorm(60 * 20), 60, 20)
#'     basis[, 2] <- basis[, 1] + rnorm(60, sd = 0.3)
#'     basis[, 4] <- basis[, 3] + rnorm(60, sd = 0.3)
#'     counts <- matrix(
#'       rpois(1200, exp(basis + 4)), 60, 20,
#'       dimnames = list(NULL, paste0('OTU', 1:20)) )
#'
#'     r <- assoc_spearman(counts)
#'     range(r)
#'
#'     # The Hmisc recipe: |rho| >= 0.6 and BH-adjusted p <= 0.01
#'     net <- assoc_network(r, threshold = 0.6, alpha = 0.01)
#'     net$edges
#'
#'     # The pairs, with their adjusted p-values
#'     assoc_pairs(r, threshold = 0.6, alpha = 0.01)
#'
#'     # Pearson's r of clr-transformed counts
#'     rp <- assoc_pearson(counts, pseudocount = 1)
#'     assoc_pairs(rp, threshold = 0.6, alpha = 0.01)
#'
assoc_spearman <- function (
    counts, margin = 1L, norm = 'percent', pseudocount = 'auto',
    permutations = 0L, strata = NULL, clust = NULL, seed = 0L,
    cpus = n_cpus() ) {
  native_fn('assoc_spearman')
}


#' @rdname assoc_spearman
#' @export
assoc_pearson <- function (
    counts, margin = 1L, norm = 'clr', pseudocount = 'auto',
    permutations = 0L, strata = NULL, clust = NULL, seed = 0L,
    cpus = n_cpus() ) {
  native_fn('assoc_pearson')
}
