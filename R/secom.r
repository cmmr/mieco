# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# SECOM (Lin, Eggesbo & Peddada 2022): an R and C port (src/core/secom.c) of
# .s_diff_est(), .abn_est(), .sparse_linear(), .sparse_dist(),
# secom_linear() and secom_dist() from the R package ANCOMBC 2.4.0. ANCOMBC's
# notice:
#
#   ANCOMBC: Copyright (c) Huang Lin.
#   Licensed under the Artistic License 2.0. The full text of the license
#   is in inst/COPYRIGHTS, and at
#   https://opensource.org/license/artistic-2-0.
#
#   This file is a modified version of that code (Artistic License 2.0,
#   section 4): restructured for mieco (threaded C, PCG splits and
#   permutations, Huo & Szekely's fast distance covariance, clean-room
#   replacements for Hmisc's rcorr(), DescTools's
#   Winsorize() and energy's dcor() and dcor.test()), distributed as part of
#   the package mieco, which is not ANCOMBC and doesn't prevent ANCOMBC
#   from being installed. See plans/secom.md, and the "Differences from
#   ANCOMBC" section below.



#' SECOM: Bias-Corrected Correlations
#'
#' Estimates the correlations between the features of a count table after
#' removing the biases that sequencing puts into their abundances, with
#' SECOM (Lin, Eggesbø & Peddada 2022). `secom_pearson()` and
#' `secom_spearman()` estimate linear and rank correlations, sparsified by a
#' cross-validated threshold; `secom_dcor()` estimates distance
#' correlations, which detect any kind of dependence, with permutation
#' p-values.
#'
#' @inheritParams documentation
#'
#' @param counts  A numeric matrix of counts (samples \eqn{\times}
#'        features), or any of the objects listed under **Input Types**.
#'        Correlations are taken between the **features** (the columns when
#'        `margin = 1`), and need at least 2 features and 3 samples. Filter
#'        rare features and shallow samples first (see **Filtering**).
#'
#' @param pseudocount  Added to every count of `counts` before the logs are
#'        taken. The default, `0`, treats zeros as **missing values**, as
#'        SECOM does: each pair of features is then correlated over the
#'        samples where both are present. A positive value keeps every
#'        sample. The sample biases are always estimated with zeros as
#'        missing values.
#'
#' @param bias_counts  The table to estimate the sample biases from: `NULL`
#'        (the default) for `counts` itself, or a table of the same samples
#'        (matched by name when both have names, else in the same order)
#'        with other features, read with the same `margin`. SECOM's
#'        estimate is consistent only with many features (more than 50;
#'        fewer give a warning), so correlations between, say, genera are
#'        best corrected with biases estimated from the ASVs they were
#'        summed from (ANCOMBC's `data`, versus its `aggregate_data`).
#'
#' @param winsorize  The lower and upper quantiles at which each feature's
#'        bias-corrected values are clamped before the correlations are
#'        taken, to limit the influence of outliers. Default `c(0.05,
#'        0.95)`; `c(0, 1)` clamps nothing.
#'
#' @param max_bias_corr  A pair of features whose values **both** correlate
#'        with the sample biases by more than this gets correlation 0 and
#'        p-value 1: such features have very small variances, and their
#'        correlation would be an artefact of the bias correction. Default
#'        `0.5`; `Inf` turns the filter off.
#'
#' @param n_thresholds  `secom_pearson()` and `secom_spearman()`: how many
#'        thresholds the cross-validation tries, evenly spaced from 0 to the
#'        largest absolute correlation below 1. Default `100L`.
#'
#' @param n_splits  `secom_pearson()` and `secom_spearman()`: how many
#'        random splits of the samples the cross-validation averages over.
#'        Default `10L`.
#'
#' @param permutations  `secom_dcor()`: how many permutations to test
#'        each pair's distance correlation with; `0L` for no p-values.
#'        Default `999L`. See **Cost**.
#'
#' @param seed  An integer seed for the cross-validation splits and the
#'        permutations. The same `seed` gives the same results, for any
#'        number of `cpus`.
#'
#' @param clust  Whether and how to cluster the features (rows and columns)
#'        of the result, as for [vlr()] (see [beta_div()]'s `clust`). The
#'        correlations are clustered as the dissimilarities \eqn{1 - r}.
#'
#' @return A `dist` object **over the features** (the packed lower
#'   triangle, as [sparcc()] returns), labelled with the feature names, a
#'   mieco result of kind `dist` (see [mieco]) that `plot()` draws as a
#'   heatmap (see [dist_plots]). Its title names the method, such as
#'   `"SECOM (Pearson)"`. It holds every pair's correlation
#'   (Pearson's \eqn{r}, Spearman's \eqn{\rho}, or the distance correlation,
#'   from 0 to 1), unthresholded, with the false-positive filter applied:
#'   ANCOMBC's `corr` or `dcorr`. Pairs with fewer than 2 samples in common
#'   are 0 (p-value 1), pairs with exactly 2 are \eqn{\pm 1} (p-value 0, as
#'   ANCOMBC: see the warning about pairs with few samples), and pairs where
#'   a feature is constant on their common samples are `NA` (p-value 1;
#'   distance correlation 0). Besides
#'   `dist`'s `Size`, `Labels`, `Diag` and `Upper`, its attributes are:
#'
#'   * `method`: `"secom_pearson"`, `"secom_spearman"` or
#'     `"secom_dcor"`.
#'   * `n_samples`: the number of samples.
#'   * `bias`: the estimated sample biases \eqn{\hat{s}_i}, named by sample.
#'   * `threshold`: `secom_pearson()` and `secom_spearman()`: the
#'     cross-validated threshold (ANCOMBC's `thresh_opt`). The sparse
#'     estimate keeps the correlations **above** it in absolute value, as
#'     [assoc_network()] and [assoc_pairs()] do by default.
#'   * `thresholds`, `cv_error`: the thresholds tried, and each one's mean
#'     cross-validation error (ANCOMBC's `thresh_grid` and `cv_error`).
#'   * `p_value`: one p-value per pair, **parallel to the triangle** (same
#'     length and order: `p_value[k]` belongs to `x[k]`); Pearson's and
#'     Spearman's from the \eqn{t} distribution with \eqn{n_{ij} - 2}
#'     degrees of freedom, distance correlation's from permutations (absent
#'     with `permutations = 0`). Not adjusted for testing every pair.
#'   * `n_pairs`: each pair's number of samples in common (where neither
#'     is missing), parallel to the triangle (ANCOMBC's `mat_cooccur`).
#'     [assoc_network_diff()] uses it for Fisher's \eqn{z}.
#'   * `order`: with `clust`, each feature's position in the input.
#'
#'   The correlations are a **similarity** in a `dist` container: they must
#'   not be given as `dm` to an ordination or test.
#'
#' @details
#' **Two biases.** The counts of feature \eqn{j} in sample \eqn{i} reflect
#' its absolute abundance \eqn{a_{ij}} times a sampling fraction
#' \eqn{c_i} that differs between samples (the share of the ecosystem
#' that ended up sequenced), and a sequencing efficiency \eqn{e_j} that
#' differs between features. On the log scale, \eqn{\log O_{ij} = \log
#' a_{ij} + \log c_i + \log e_j}: the sample bias \eqn{\log c_i} is common
#' to every feature of a sample, so it makes every pair of features look
#' positively correlated (Lin et al. 2022, Fig. 1), however they are
#' related in the ecosystem. The feature bias is a constant per feature and
#' drops out when each feature is centred. SECOM estimates the sample
#' biases, removes them, and correlates what is left:
#'
#' 1. Each feature's logs (zeros are missing values) are centred over the
#'    samples, and \eqn{\hat{s}_i} is a weighted mean of sample \eqn{i}'s
#'    centred logs, each feature weighted by the inverse of its variance
#'    (features with fewer than 2 values, or none that differ, are left
#'    out). This needs many features, from `bias_counts`.
#' 2. The bias-corrected abundances are \eqn{\hat{y}_{ij} = (o_{ij} -
#'    \bar{o}_{\cdot j}) - \hat{s}_i}, with \eqn{o = \log(}`counts +
#'    pseudocount`\eqn{)}.
#' 3. Each feature's \eqn{\hat{y}} are winsorised at its `winsorize`
#'    quantiles (type 7, over its non-missing values).
#' 4. Each pair is correlated over the samples where both are present, and
#'    the false-positive filter (`max_bias_corr`, computed on the
#'    unwinsorised \eqn{\hat{y}}) is applied.
#'
#' **Three estimators.** The paper names three; each is a result of these
#' functions with [assoc_network()] (or [assoc_pairs()]) applied:
#'
#' * **SECOM (Pearson1)**: `assoc_network(secom_pearson(x))`. Hard
#'   thresholding: the correlations whose absolute value is above the
#'   cross-validated `threshold`. The threshold minimises the Frobenius
#'   distance between the thresholded correlations of a random training
#'   set of \eqn{n - \lfloor n/\log n \rfloor} samples and the correlations
#'   of the other samples, averaged over `n_splits` splits.
#' * **SECOM (Pearson2)**: `assoc_network(secom_pearson(x), threshold = 0,
#'   alpha = 0.005, p_adjust = "none")`. The correlations with p-values of
#'   at most 0.005 (ANCOMBC's `max_p`).
#' * **SECOM (Distance)**: `assoc_network(secom_dcor(x), threshold = 0,
#'   alpha = 0.005, p_adjust = "none")`. Distance correlation detects any
#'   kind of dependence, not only a linear one, and is 0 only for
#'   independent features (in the population). It is never negative.
#'
#' `secom_spearman()` is Pearson1 and Pearson2 on ranks (the paper's
#' Theorem 2): each pair's values are ranked over the samples they share.
#'
#' **Filtering.** SECOM is meant for features that are present in many
#' samples, and samples with enough reads. ANCOMBC first keeps the features
#' present in at least half the samples (`prv_cut = 0.5`), then the samples
#' with at least 1,000 reads over those features (`lib_cut = 1000`); do the
#' same before calling these functions:
#'
#' ```
#' x <- x[, colMeans(x > 0) >= 0.5, drop = FALSE]
#' x <- x[rowSums(x) >= 1000, , drop = FALSE]
#' ```
#'
#' A warning is given when a pair of features has fewer than 10 samples in
#' common, or a feature fewer than 10 non-zero samples: their correlations
#' are unstable.
#'
#' @section Cost:
#'   `secom_pearson()` and `secom_spearman()` correlate every pair once on
#'   all the samples, and twice for each of `n_splits` splits: about
#'   \eqn{(2 \times} `n_splits` \eqn{+ 1) D^2 n / 2} operations for
#'   \eqn{D} features and \eqn{n} samples (Spearman's take about twice
#'   as long: each feature is sorted once per split, and each pair's ranks
#'   are read from those orders). `secom_dcor()` computes each
#'   pair's distance covariance, and again for each permutation, with Huo &
#'   Székely's (2016) \eqn{O(m \log m)} algorithm, for \eqn{m} samples in
#'   common (directly, in \eqn{O(m^2)}, when \eqn{m < 60}, where that is
#'   faster): about \eqn{D^2 / 2 \times} `permutations` \eqn{\times}
#'   \eqn{30 m \log_2 m} operations, half a minute on one thread for 105
#'   features and 188 samples with 1,000 permutations, and \eqn{O(n)} memory
#'   per thread. The pairs are spread over `cpus` threads.
#'
#' @section Differences from ANCOMBC:
#'   These functions are a port of ANCOMBC's `secom_linear()` and
#'   `secom_dist()` (version 2.4.0), and give the same estimates. The
#'   differences:
#'
#'   * **No filtering:** `prv_cut` and `lib_cut` are not offered; filter
#'     first (see **Filtering**). Nor are `tax_level` (aggregate the table
#'     yourself, and give the finer one as `bias_counts`), several
#'     ecosystems in one call, `soft` thresholding, or the hard threshold
#'     and p-value cut-off (`thresh_hard`, `max_p`), which are
#'     [assoc_network()]'s `threshold` and `alpha`.
#'   * **One function per estimator:** `secom_linear(method = "pearson")`
#'     is `secom_pearson()`, `method = "spearman"` is `secom_spearman()`,
#'     and `secom_dist()` is `secom_dcor()`. The thresholded and
#'     filtered matrices (`corr_th`, `corr_fl`, `dcorr_fl`) come from
#'     [assoc_network()] (see **Three estimators**).
#'   * **Random draws:** the cross-validation splits and the permutations
#'     come from mieco's own random number generator, not R's, so the
#'     threshold and the distance correlation p-values differ from
#'     ANCOMBC's by chance (they agree in distribution).
#'   * **Feature order:** ANCOMBC sorts the features by name, and its
#'     false-positive filter then marks the pairs of the sorted table
#'     with the flags of the unsorted one, so it filters the wrong pairs
#'     when the names are not already sorted. mieco keeps the features in
#'     input order and filters the right pairs.
#'   * **Co-occurrence:** `n_pairs` counts the samples where neither value
#'     is missing; ANCOMBC's `mat_cooccur` also leaves out the (very rare)
#'     values that are exactly 0 after the bias correction and
#'     winsorisation.
#'   * **Cross-validation error:** `cv_error` is ANCOMBC 2.4.0's, the
#'     Frobenius norm. Later versions report half of it; the threshold is
#'     the same.
#'   * **Undefined values:** a sample with no counts in the features used
#'     for the biases gets a missing bias (with a warning), and so missing
#'     values for every feature. When no correlation is below 1 in absolute
#'     value, the thresholds are all 0 (ANCOMBC stops with an error).
#'
#' @section Same names in other packages:
#'   None.
#'
#' @references
#' `r mieco_refs('lin2022', 'szekely2007', 'huo2016')`
#'
#' @seealso [feature_assoc()], [assoc_network()], [assoc_pairs()],
#'   [sparcc()], [ancombc()] (the same authors' differential abundance
#'   test, with the same kind of bias correction).
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # 50 samples of 60 taxa, sequenced with different sampling fractions.
#'     # In the ecosystem, OTU1 and OTU2 are positively correlated, OTU3 and
#'     # OTU4 negatively, and the rest independent.
#'     set.seed(1)
#'     abund <- matrix(rnorm(50 * 60), 50, 60)
#'     abund[, 2] <- abund[, 1] + rnorm(50, sd = 0.5)
#'     abund[, 4] <- -abund[, 3] + rnorm(50, sd = 0.5)
#'     frac   <- rnorm(50, sd = 1.5)     # log sampling fractions
#'     counts <- matrix(
#'       rpois(3000, exp(abund + frac + 3)), 50, 60,
#'       dimnames = list(NULL, paste0('OTU', 1:60)) )
#'
#'     # ANCOMBC's filters: taxa present in at least half the samples, then
#'     # samples with at least 1,000 reads.
#'     counts <- counts[, colMeans(counts > 0) >= 0.5]
#'     counts <- counts[rowSums(counts) >= 1000, ]
#'
#'     # The sampling fractions make every pair look correlated ...
#'     raw <- cor(log(counts + 1))
#'     summary(raw[lower.tri(raw)])
#'
#'     # ... until SECOM removes them.
#'     r <- secom_pearson(counts)
#'     r
#'     summary(as.vector(r))
#'
#'     # SECOM (Pearson1): the pairs above the cross-validated threshold.
#'     attr(r, 'threshold')
#'     assoc_pairs(r)
#'
#'     # SECOM (Pearson2): the pairs with p <= 0.005.
#'     assoc_pairs(r, threshold = 0, alpha = 0.005, p_adjust = 'none')
#'
#'     # SECOM (Distance), with fewer permutations than the default.
#'     d <- secom_dcor(counts, permutations = 199)
#'     assoc_pairs(d, threshold = 0, alpha = 0.005, p_adjust = 'none')
#'
secom_pearson <- function (
    counts, margin = 1L, pseudocount = 0, bias_counts = NULL,
    winsorize = c(0.05, 0.95), max_bias_corr = 0.5, n_thresholds = 100L,
    n_splits = 10L, clust = NULL, seed = 0L, cpus = n_cpus() ) {
  native_fn('secom_pearson')
}


#' @rdname secom_pearson
#' @export
secom_spearman <- function (
    counts, margin = 1L, pseudocount = 0, bias_counts = NULL,
    winsorize = c(0.05, 0.95), max_bias_corr = 0.5, n_thresholds = 100L,
    n_splits = 10L, clust = NULL, seed = 0L, cpus = n_cpus() ) {
  native_fn('secom_spearman')
}


#' @rdname secom_pearson
#' @export
secom_dcor <- function (
    counts, margin = 1L, pseudocount = 0, bias_counts = NULL,
    winsorize = c(0.05, 0.95), max_bias_corr = 0.5, permutations = 999L,
    clust = NULL, seed = 0L, cpus = n_cpus() ) {
  native_fn('secom_dcor')
}
