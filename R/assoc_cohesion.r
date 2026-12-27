# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Cohesion (Herren & McMahon 2017), written from the paper and the
# documentation of their script (CohesionScript v1.1, GPL-2), whose outputs
# settled its details; none of its code was read. See
# plans/network_roles.md and src/core/assoc_cohesion.c.


#' Cohesion
#'
#' Two numbers per sample that summarise how connected its community is
#' (Herren & McMahon 2017): **positive cohesion** and **negative
#' cohesion**, the sums of each feature's relative abundance times its
#' positive, or negative, **connectedness** (its average null-corrected
#' correlation with the other features). Used as predictors of community
#' turnover and stability.
#'
#' @param counts  A numeric matrix of count data (samples \eqn{\times}
#'        features). Typically contains absolute abundances (integer
#'        counts), although proportions are also accepted. Herren & McMahon
#'        advise against rarefying it first: rarefying weakens
#'        correlations.
#'
#' @param x  Associations to use instead of the null-corrected
#'        correlations: a result of an association method, such as
#'        [sparcc()], [rho_p()] or [spiec_easi_mb()], or a symmetric matrix
#'        with the features' names, over the same features as `counts`
#'        (matched by name; features missing from `x` are dropped with a
#'        warning). Its values are used as they are (the script's "custom
#'        correlation matrix", which bypasses the null model). Default
#'        `NULL`: the null model's corrected correlations.
#'
#' @param null_model  How the null model shuffles the data: `'taxa_shuffle'`
#'        (the default, the paper's) permutes each other feature's values
#'        across the samples; `'row_shuffle'` permutes, in each sample, the
#'        other features' non-zero values among them (zeros stay). Herren & McMahon found the row
#'        shuffle better for even samples, and the taxa shuffle better when
#'        some features make up more than 20% of the community.
#'
#' @param n_draws  How many shuffles per feature. Default `200`, as the
#'        paper's.
#'
#' @param persistence  Keep only the features present in more than
#'        `ceiling(persistence * n)` of the \eqn{n} samples (the script's
#'        `pers.cutoff` and rule). Default `0.05`, the paper's. Its README
#'        suggests features in at least 5 to 10 samples.
#'
#' @param min_abundance  Also keep only the features whose mean relative
#'        abundance is at least this. Default `0`: no abundance filter.
#'
#' @param margin  If your samples are in the matrix's rows, set to `1L`
#'        (the default). If they are in columns, set to `2L`. Ignored when
#'        `counts` has a non-matrix class (phyloseq, rbiom, ...).
#'
#' @param seed  An integer seed for the null model's shuffles. Default `0L`.
#'
#' @param cpus  How many threads to use. Results are the same for any
#'        number.
#'
#' @param data  Only for `split`: a data frame of sample metadata with the column
#'        that it names, whose rows are matched to the samples by row name
#'        (else in their order).
#'
#' @param split  To compute cohesion separately within each level of a column of
#'        `data` (each body site, say), on that level's samples alone: its
#'        name, or one value per sample. The correlations between features are
#'        then those within the level (unless `x` gives them). The plot has a
#'        panel per level. See "Splitting other analyses" below, and
#'        [mieco_split]. `NULL` (the default) for one analysis of all the
#'        samples.
#'
#' @return A data frame, a mieco result of kind `cohesion` (see [mieco]),
#'   one row per sample (in the order of `counts`), with `sample`,
#'   `positive` and `negative` (`NA` for a sample without counts). Its
#'   title is "Cohesion". Attributes:
#'
#'   * `method`: `"assoc_cohesion"`.
#'   * `connectedness`: a data frame of the kept features, with `feature`,
#'     `positive` and `negative`.
#'   * `null_model`: `"taxa_shuffle"`, `"row_shuffle"`, or `"custom"` when
#'     `x` was given; and `n_draws` (with the null model).
#'   * `dropped`: the features left out, by the filters or (with `x`) for
#'     missing from `x`.
#'
#'   `plot()` draws negative against positive cohesion (see
#'   [cohesion_plots]).
#'
#' @details
#' As Herren & McMahon's paper describes it, and their script's outputs
#' show:
#'
#' 1. **Relative abundances** \eqn{a_{ki}}: each sample's counts over its
#'    total, of all features. Samples whose total is 0 are left out (their
#'    cohesion is `NA`).
#' 2. **Filters**: the features present in more than `ceiling(persistence
#'    * n)` samples, with mean relative abundance at least `min_abundance`,
#'    are kept. Their relative abundances stay those of step 1.
#' 3. **Observed correlations** \eqn{r_{ij}}: Pearson's, over the samples,
#'    between the kept features' relative abundances.
#' 4. **Null model**: for each focal feature \eqn{i}, `n_draws` times, the
#'    other features are shuffled (`null_model`) and their correlations
#'    with \eqn{i} computed; \eqn{i}'s own values are kept. The expected
#'    correlation \eqn{e_{ij}} is the median over the draws (as
#'    [stats::median()]: the mean of the two middle values for an even
#'    `n_draws`), and the corrected correlation is \eqn{c_{ij} = r_{ij} -
#'    e_{ij}}. With `x`, \eqn{c_{ij}} are its values instead.
#' 5. **Connectedness** of feature \eqn{i}: the mean of its positive
#'    \eqn{c_{ij}} over \eqn{j \ne i} (positive connectedness), and the mean
#'    of its negative ones (negative connectedness); 0 when there are none.
#'    A feature with the same relative abundance in every sample has no
#'    correlations, and connectedness 0.
#' 6. **Cohesion** of sample \eqn{k}: \eqn{\sum_i a_{ki} \cdot} positive
#'    connectedness, and \eqn{\sum_i a_{ki} \cdot} negative connectedness,
#'    over the kept features.
#'
#' Each draw's random numbers come from its own stream, so results are the
#' same for any `cpus`.
#'
#' **Size.** The null model takes time \eqn{O(p^2 n \cdot} `n_draws`\eqn{)}
#' for \eqn{p} kept features and \eqn{n} samples, split over `cpus` threads:
#' 500 features over 100 samples with 200 draws take about 10 seconds on 4
#' threads (the script's README gives 30 to 60 minutes). Only the kept features' relative
#' abundances are held as a dense matrix.
#'
#' **Caveats** (from the script's README): time series sampled at high
#' frequency (daily, say) may not leave enough time between samples for
#' real changes in abundance, and autocorrelation can inflate correlations;
#' and samples from sites that share few features can give spurious
#' correlations.
#'
#' **Differences from the script** (CohesionScript v1.1):
#'
#' * Medians are of exact draws from seeded streams, so results are
#'   reproducible (the script uses R's random numbers, and its README asks
#'   users to set a seed "before each randomization").
#' * `min_abundance` is an addition, as the README suggests.
#'
#' **Same names in other packages.** igraph's `cohesion()` is a different
#' measure: a graph's vertex connectivity.
#'
#' @inheritSection mieco_split Splitting other analyses
#'
#' @references
#' `r mieco_refs('herren2017')`
#'
#' @seealso [assoc_network()], [sparcc()].
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     set.seed(1)
#'     basis <- matrix(rnorm(40 * 15), 40, 15)
#'     basis[, 2:5] <- basis[, 2:5] + basis[, 1]
#'     counts <- matrix(
#'       rpois(600, exp(basis + 4)), 40, 15,
#'       dimnames = list(paste0('S', 1:40), paste0('OTU', 1:15)) )
#'
#'     coh <- assoc_cohesion(counts, n_draws = 50)
#'     coh
#'     attr(coh, 'connectedness')
#'     plot(coh)
#'
#'     # SparCC correlations instead of the null model
#'     assoc_cohesion(counts, x = sparcc(counts, n_draws = 10))
#'
assoc_cohesion <- function (
    counts, x = NULL, null_model = 'taxa_shuffle', n_draws = 200L,
    persistence = 0.05, min_abundance = 0, margin = 1L, seed = 0L,
    data = NULL, split = NULL, cpus = n_cpus() ) {
  native_fn('assoc_cohesion')
}


# The header lines of print().
cohesion_label <- function (x) {
  title <- plot_title(x, 'Cohesion')
  conn  <- attr(x, 'connectedness', exact = TRUE)
  if (is.null(conn)) return (title)
  nm <- attr(x, 'null_model', exact = TRUE)
  c(title, sprintf(
    '%d features kept, %d dropped; %s',
    nrow(conn), length(attr(x, 'dropped', exact = TRUE)),
    if (identical(nm, 'custom')) 'associations given'
    else sprintf('null model: %s, %d draws', gsub('_', ' ', nm), attr(x, 'n_draws', exact = TRUE)) ))
}


#' Plots of Cohesion
#'
#' `plot()` of an [assoc_cohesion()] result draws [plot_scatter()]: each
#' sample's negative cohesion against its positive cohesion.
#'
#' @section Arguments:
#' Given to `plot()` or to [plot_scatter()], after `x`:
#'
#' * `groups`: optional, a vector with one value per sample (in the order
#'   of `x`), or with `data` the name of a column, that colours the points.
#'   Used only for drawing.
#' * `labels`: whether to label the points with the samples' names.
#'   Default `FALSE`.
#' * `data`: sample metadata, whose rows are matched to the samples by row
#'   name, for `groups` to name a column of. Default `NULL`.
#' * `legend`: where to put the legend of `groups`, outside the plot: `"right"` (the default) or `"bottom"`, or `NULL` (or `FALSE`) for none.
#' * `...`: passed on to [graphics::plot()], such as `main` or `pch`.
#'
#' @details The title is the result's (see [mieco]); the caption gives the
#'   number of features.
#'
#' @return `x`, invisibly.
#'
#' @seealso [assoc_cohesion()], [mieco_plots]
#'
#' @name cohesion_plots
#' @examples
#'     set.seed(1)
#'     counts <- matrix(rpois(600, 20), 40, 15,
#'                      dimnames = list(NULL, paste0('OTU', 1:15)))
#'     coh <- assoc_cohesion(counts, n_draws = 20)
#'     plot(coh, groups = rep(c('a', 'b'), each = 20))
#'
NULL


# Draws an assoc_cohesion() result (see ?cohesion_plots).
plot_mieco_cohesion <- function (x, groups = NULL, labels = FALSE, legend = 'right', data = NULL, ...) drawn_by_core()
