# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# The averaging options (mean, median, medoid) and the medoid's definition
# (the iteration with the smallest sum of Euclidean distances between
# condensed distance matrices) follow q2-boots (Raspet et al. 2025; BSD-3,
# (c) 2024 Caporaso Lab). No code is ported. See plans/rarefied_diversity.md.



#' Diversity Averaged over Repeated Rarefactions
#'
#' Rarefy a count table many times, compute alpha or beta diversity from
#' each rarefied table, and average the results. A single rarefaction throws
#' reads away at random, so its diversity values carry sampling noise;
#' averaging many keeps rarefaction's control for uneven sequencing depth
#' and removes most of that noise. This is mothur's `dist.shared(subsample =
#' T)`, vegan's `avgdist()`, and QIIME 2's q2-boots.
#'
#' * `beta_div_rarefied()`: a distance matrix, as from [beta_div()].
#' * `alpha_div_rarefied()`: one value per sample, as from [alpha_div()].
#'
#' Iteration \eqn{t} (\eqn{t = 1, \ldots,} `times`) rarefies `counts` with
#' [rarefy()], with seed `seed + t - 1`, and computes the metric from it,
#' exactly as `beta_div(rarefy(counts, depth, seed = seed + t - 1), metric)`
#' would. So `times = 1` gives the same result as that call.
#'
#' @inheritParams beta_div
#' @inheritParams alpha_div
#' @inheritParams documentation
#'
#' @param counts  A count table (samples \eqn{\times} features) of whole
#'        numbers; see **Input Types**. A `phyloseq`, `rbiom`,
#'        `TreeSummarizedExperiment` or `moxi` object's tree is used for the
#'        phylogenetic metrics.
#'
#' @param metric  The name of a diversity metric: for `beta_div_rarefied()`,
#'        one of [beta_div()]'s metrics, such as `'bray'`; for
#'        `alpha_div_rarefied()`, one of [alpha_div()]'s, such as
#'        `'shannon'`. Matched as those functions match it (case-insensitive,
#'        with prefixes and aliases). See [list_metrics()].
#'
#' @param depth  The number of observations to rarefy every sample to: a
#'        single whole number of at least 1. Samples with fewer observations
#'        are dropped (with a warning), and are listed in the result's
#'        `dropped` attribute. `"auto"` chooses the depth as [rarefy()]
#'        does: the smallest that keeps 10% of the observations (see
#'        "Choosing the depth"). A message says which (see
#'        [mieco_conditions]); `NULL` is the same. Default: `"auto"`.
#'
#' @param times  The number of rarefactions to average, a whole number of
#'        at least 1. Default: `100`, as `vegan::avgdist()`.
#'
#' @param average  How the rarefactions' values are combined: `"mean"`
#'        (the default), `"median"`, or for `beta_div_rarefied()` only,
#'        `"medoid"`. Case-insensitive, and a prefix is enough. See "Choosing
#'        how to average".
#'
#' @param sd  Also return the standard deviation of each value over the
#'        `times` rarefactions, as attribute `sd`. Default: `FALSE`.
#'
#' @param pairs  Which pairs of samples to compute distances for, as in
#'        [beta_div()]: indexes into the distance matrix of the samples that
#'        are **kept** (not dropped for having fewer than `depth`
#'        observations), as with `beta_div(rarefy(counts, depth), metric,
#'        pairs = pairs)`. Default: `NULL` (all pairs).
#'
#' @param seed  An integer seed for the rarefactions: iteration \eqn{t} uses
#'        `seed + t - 1`, as `rarefy(times = )` does. The same seed gives the
#'        same result, for any `cpus`. Default: `0`.
#'
#' @param margin  The margin containing samples: `1` if samples are rows,
#'        `2` if samples are columns. Ignored for `phyloseq`, `rbiom`,
#'        `SummarizedExperiment` and `moxi` objects. Default: `1`.
#'
#' @return
#' `beta_div_rarefied()`: a distance matrix (a mieco result of kind
#' `dist`, of class `c("mieco", "dist")`) over the kept samples, as
#' [beta_div()] returns, with attribute `method` (the metric's ID). Its
#' title (in its `.mieco` attribute; see [mieco]) names the metric and the
#' rarefactions, such as
#' `"Bray-Curtis Dissimilarity (rarefied 100×)"`, so ordinations and tests
#' of it are titled after it. Further attributes:
#' * `depth`: the depth every sample was rarefied to.
#' * `dropped`: the names (or, without names, the positions) of the samples
#'   dropped for having fewer than `depth` observations; empty if none.
#' * `sd` (with `sd = TRUE`): the standard deviations, a distance matrix
#'   over the same samples, in the same order.
#' * `medoid` (with `average = "medoid"`): the iteration \eqn{t} whose
#'   distance matrix was returned.
#' * `order` (with `clust`): see [beta_div()].
#'
#' `alpha_div_rarefied()`: a named numeric vector over the kept samples, a
#' mieco result of kind `alpha`, as [alpha_div()] returns (see
#' [mieco_alpha]). Its
#' title names the metric and the rarefactions, such as `"Shannon Diversity
#' Index (rarefied 100×)"`, so tests of it are titled after it. Further
#' attributes: `depth`, `dropped`, and with `sd = TRUE`, `sd` (a named
#' numeric vector).
#'
#' @section When to use it:
#' Rarefying controls for uneven sequencing depth: every sample is compared
#' at the same number of reads, so that differences in depth don't pass for
#' differences in diversity. McMurdie & Holmes (2014) called rarefying
#' "inadmissible" because a single rarefaction discards data and adds
#' noise; averaging many rarefactions answers the second objection. Schloss
#' (2024) found rarefaction better than the alternatives at controlling for
#' uneven sequencing effort in amplicon data, and Schloss (2026) found it
#' better than robust Aitchison PCA ([rpca()]) and other compositional
#' methods. To compare both views on your own data, ordinate both and test
#' their agreement (see the examples).
#'
#' @section Choosing the depth:
#' Every sample with fewer than `depth` observations is dropped, the same
#' samples from every iteration. A higher depth keeps more of each sample's
#' information; a lower one keeps more samples. With `depth = "auto"`, the
#' depth is the smallest library size at which the observations kept (that
#' depth times the number of samples with at least that many) make up at
#' least 10% of all the observations in the table, as in [rarefy()]. Check
#' `attr(x, "dropped")`, and choose `depth` yourself when the samples
#' dropped matter.
#'
#' @section Choosing how to average:
#' * `"mean"` (the default, as in `vegan::avgdist()` and mothur): the
#'   average of each value over the rarefactions. It needs one pass over
#'   them, and memory for a few distance matrices.
#' * `"median"`: the median of each value; less affected by an unusual
#'   rarefaction.
#' * `"medoid"` (beta only): the distance matrix of the one rarefaction
#'   closest to all the others (smallest sum of Euclidean distances between
#'   the iterations' distances). Unlike the mean and the median, the result
#'   is the distance matrix of one real rarefied table, so it keeps
#'   whatever properties the metric has (such as being Euclidean), which a
#'   cell-by-cell average can lose.
#'
#' q2-boots' defaults are `average = "medoid"` for beta diversity and
#' `average = "median"` for alpha diversity; set them to get the same.
#'
#' **Memory and time.** The mean rarefies `times` times. The median and the
#' medoid need every rarefaction's value of each pair of samples at once,
#' so for many samples they work through the pairs in blocks that fit in
#' 256 MB (`8 * times` bytes per pair), rarefying the table `times` times for
#' each block, with the same seeds and so the same draws. With
#' `times = 100`, 500 samples (124,750 pairs) fit in one block, 1,000
#' samples need two, and 10,000 samples about 150. The medoid also needs a
#' `times` \eqn{\times} `times` matrix, and rarefies once more at the end,
#' for the medoid's matrix.
#'
#' @section Is an ordination driven by depth?:
#' [envfit()] fits library size onto any ordination, with a permutation
#' p-value: `envfit(ord, data.frame(log_depth = log(rowSums(counts))))`.
#' A large \eqn{r^2} means that the ordination still follows sequencing
#' depth. `cor(ord, log(rowSums(counts)))` gives the correlation with each
#' axis. See the examples.
#'
#' @section Warnings:
#' A warning raised by the metric (such as the Aitchison distance's choice
#' of pseudocount) is given once, after all the rarefactions, however many
#' of them raised it.
#'
#' @section Same names in other packages:
#' None, but `vegan::avgdist()` computes the same as `beta_div_rarefied()`
#' with `average = "mean"` (or `"median"`), from R's random number
#' generator, so their results agree only up to Monte Carlo error.
#'
#' @section Differences from q2-boots:
#' * No bootstrap mode: [rarefy()] draws only without replacement, so there
#'   is no equivalent of q2-boots' `replacement = True`.
#' * The default `average` is the mean, for alpha and beta diversity alike
#'   (q2-boots: the median for alpha, the medoid for beta).
#' * The rarefactions are seeded with mieco's own PCG generator, so the
#'   draws differ from q2-boots' (and from vegan's) for the same seed.
#'
#' @references
#' `r mieco_refs('raspet2025', 'schloss2024', 'schloss2026', 'mcmurdie2014')`
#'
#' @seealso [rarefy()], [beta_div()], [alpha_div()], [rpca()], and
#'   [rarefaction_curve()] to choose a depth.
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @name rarefied_diversity
#' @export
#' @examples
#'     # Bray-Curtis dissimilarity, averaged over 100 rarefactions to the
#'     # automatically chosen depth.
#'     dm <- beta_div_rarefied(ex_counts, 'bray')
#'     dm
#'     attr(dm, 'depth')
#'
#'     # With the spread over the rarefactions.
#'     dm <- beta_div_rarefied(ex_counts, 'bray', depth = 100, sd = TRUE)
#'     attr(dm, 'sd')
#'
#'     # q2-boots' defaults: the medoid for beta, the median for alpha.
#'     beta_div_rarefied(ex_counts, 'bray', depth = 100, average = 'medoid')
#'     alpha_div_rarefied(ex_counts, 'shannon', depth = 100, average = 'median')
#'
#'     # Ordinations and tests are titled after the rarefied matrix.
#'     ord <- pcoa(dm, n_axes = 2)
#'     ord
#'
#'     # Does the ordination still follow sequencing depth?
#'     kept <- attr(dm, 'Labels')
#'     envfit(ord, data.frame(log_depth = log(rowSums(ex_counts)[kept])))
#'
beta_div_rarefied <- function (
    counts,
    metric,
    depth       = 'auto',
    times       = 100L,
    average     = 'mean',
    sd          = FALSE,
    margin      = 1L,
    norm        = 'none',
    pseudocount = 'auto',
    power       = 1.5,
    alpha       = 0.5,
    tree        = NULL,
    pairs       = NULL,
    clust       = NULL,
    seed        = 0L,
    cpus        = n_cpus() ) {
  native_fn('beta_div_rarefied')
}



#' @rdname rarefied_diversity
#' @export
alpha_div_rarefied <- function (
    counts,
    metric,
    depth   = 'auto',
    times   = 100L,
    average = 'mean',
    sd      = FALSE,
    cutoff  = 10L,
    digits  = 3L,
    tree    = NULL,
    margin  = 1L,
    q       = 2,
    bias_corrected = TRUE,
    seed    = 0L,
    cpus    = n_cpus(),
    theta   = 0.5 ) {
  native_fn('alpha_div_rarefied')
}
