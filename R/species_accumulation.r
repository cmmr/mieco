# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Sample-based species accumulation curves and pooled richness estimators,
# written in a clean room from the papers cited below. vegan (specaccum(),
# specpool(), poolaccum(), estaccumR()), iNEXT and SpadeR are GPL and were
# only run, to make test fixtures. See plans/species_accumulation.md.


#' Species Accumulation Curves
#'
#' How the number of features found grows as **samples** are added: the
#' sample-based counterpart of a rarefaction curve, which adds *reads*
#' within one sample (see [rarefaction_curve()]). It answers "have we
#' sampled enough units (patients, plots, time points) to see most of the
#' features of this habitat?". A curve still rising at its last sample says
#' more samples would find more features; its slope there is how many one
#' more sample would add.
#'
#' Five accumulators, as `vegan::specaccum()`'s:
#'
#' * `"exact"` (the default): the expected number of features in \eqn{m}
#'   of the \eqn{N} samples, over all orders of the samples, in closed form
#'   (Kindt's exact accumulator; the sample-based rarefaction of Ugland et
#'   al. 2003, Colwell et al.'s 2004 "Mao Tau"; Chiarucci et al. 2008):
#'   \deqn{S(m) = S_{obs} - \sum_k Q_k \binom{N - k}{m} \Big/ \binom{N}{m},}
#'   where \eqn{Q_k} is the number of features found in exactly \eqn{k}
#'   samples. Its standard deviation is either conditional on the samples
#'   (`conditioned = TRUE`, vegan's default and Jari Oksanen's unpublished
#'   estimator: \eqn{\sum_{i,j} r_{ij} \sqrt{p_i(1 - p_i)} \sqrt{p_j(1 -
#'   p_j)}}, where \eqn{p_i} is the chance that feature \eqn{i} is in none
#'   of \eqn{m} samples, and \eqn{r_{ij}} the correlation of features
#'   \eqn{i} and \eqn{j}'s presences over the samples; 0 at \eqn{m = N}),
#'   or unconditional (`conditioned = FALSE`; Colwell et al. 2012:
#'   \eqn{\sum_k Q_k (1 - p_k)^2 - S(m)^2 / \hat S}, with \eqn{\hat S} the
#'   estimated total richness named by `gamma`; above 0 at \eqn{m = N}).
#' * `"random"`: the mean and standard deviation over `permutations`
#'   random orders of the samples (Gotelli & Colwell 2001).
#' * `"collector"`: the samples in the order given (`sd` is `NA`).
#' * `"coleman"`: Coleman et al.'s (1982) random-placement curve,
#'   \eqn{\sum_i [1 - (1 - m/N)^{Y_i}]}, with \eqn{Y_i} the number of
#'   samples feature \eqn{i} is in, and sd \eqn{\sqrt{\sum_i p_i (1 -
#'   p_i)}}, \eqn{p_i = (1 - m/N)^{Y_i}}. It treats samples as drawn with
#'   replacement, so it falls below the exact curve, and its sd ignores how
#'   features co-occur (vegan's note).
#' * `"rarefaction"`: individual-based rarefaction of the samples' pooled
#'   reads (Hurlbert 1971, with Heck et al.'s 1975 sd, as
#'   [rarefaction_curve()]), at \eqn{d = m n / N} reads, rounded (R's
#'   [round()]), where \eqn{n} is the number of reads in all \eqn{N}
#'   samples. Needs whole-number counts.
#'
#' Every method except `"rarefaction"` uses only presence (a value above 0).
#'
#' @param counts  A table of non-negative values (samples \eqn{\times}
#'        features by default; see `margin`): a matrix, a `Matrix` or `slam`
#'        sparse matrix, or a `phyloseq`, `rbiom`, `SummarizedExperiment`,
#'        `TreeSummarizedExperiment` or `moxi` object. Sparse tables stay sparse.
#'        Whole numbers are needed only by `method = "rarefaction"` (and by
#'        `species_pool_accumulation(abundance = TRUE)`).
#'
#' @param method  The accumulator: `"exact"` (the default), `"random"`,
#'        `"collector"`, `"coleman"` or `"rarefaction"`. Case-insensitive,
#'        and a prefix is enough.
#'
#' @param groups  Optional: one curve per group of samples, as
#'        BiodiversityR's `accumcomp()`. The name of a column of `data`, or a
#'        vector with one value per sample (matched by name when both are
#'        named). Samples whose group is `NA` are left out. Default: `NULL`,
#'        all samples together.
#'
#' @param data  A data frame of sample metadata (matched to the samples by
#'        row name, else in order), when `groups` names one of its columns.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param permutations  For `method = "random"`: the number of random orders
#'        (default `100`), or a matrix with one order of the samples per row
#'        (whole numbers from 1 to the number of samples), as vegan accepts.
#'        A matrix needs `groups = NULL`. With the same matrix, `"random"`
#'        gives exactly vegan's values.
#'
#' @param conditioned  For `method = "exact"`: `TRUE` (the default) for the
#'        standard deviation conditional on the samples, `FALSE` for the
#'        unconditional one.
#'
#' @param gamma  For `method = "exact"` with `conditioned = FALSE`: the
#'        estimate of total richness the unconditional sd needs, one of
#'        [species_pool()]'s (with its defaults): `"jack1"` (the default,
#'        vegan's), `"jack2"`, `"chao2"` (vegan's `"chao"`; Colwell et al.
#'        2012 and EstimateS use it), `"boot"` or `"ice"`. A prefix is
#'        enough.
#'
#' @param margin  The table's orientation: `1` (the default) if samples are
#'        rows, `2` if they are columns. Ignored for `phyloseq` and similar
#'        objects, whose orientation is known.
#'
#' @param seed  An integer seed for the random orders. Order \eqn{k} is
#'        drawn from its own random stream, `(seed, k)`, so the same seed
#'        gives the same orders for any `cpus`, and
#'        [species_pool_accumulation()] uses the same orders. Default: `0`.
#'
#' @param cpus  The number of CPU threads to use. Default: [n_cpus()].
#'
#' @param split  To accumulate the samples separately within each level of a column
#'        of `data` (each body site, say), on that level's samples alone: its
#'        name, or one value per sample. The plot has a panel per level, with
#'        a curve for each of its `groups`. See "Splitting other analyses"
#'        below, and [mieco_split]. `NULL` (the default) for one analysis of
#'        all the samples.
#'
#' @return A data frame, a mieco result (see [mieco]) of kind
#'   `species_accumulation` (see [species_accumulation_plots] for its
#'   plots), one row per group (if any) and number of samples:
#'   * `group`: the group (a factor; only with `groups`).
#'   * `sites`: the number of samples \eqn{m}, from 1 to the group's.
#'   * `richness`: the expected or mean number of features (for
#'     `"collector"`, the number found).
#'   * `sd`: its standard deviation (`NA` for `"collector"`, and for
#'     `"random"` with one order).
#'   * `individuals`: only for `"rarefaction"`, the reads \eqn{d} that
#'     \eqn{m} samples hold on average.
#'
#'   Attributes: `method` (`"species_accumulation"`), `accumulator` (the
#'   `method` used), `n_sites` (the samples in each group); for `"exact"`,
#'   `conditioned`, and with `conditioned = FALSE`, `gamma`; for
#'   `"random"`, `n_perm` and `richness_perm`, the richness after each
#'   sample of each order (an orders \eqn{\times} samples matrix, or with
#'   `groups`, a list of them by group).
#'
#' @section Samples or reads:
#' A species accumulation curve adds samples; a rarefaction curve
#' ([rarefaction_curve()]) adds reads within each sample, and some papers
#' call that a species accumulation curve too. To extrapolate beyond the
#' samples at hand, or compare groups at equal coverage, see
#' [hill_extrapolation()]. To estimate how many features the samples' habitat
#' holds in all, see [species_pool()].
#'
#' @section Differences from vegan:
#' * The conditional sd is computed as a variance across the samples of
#'   weighted presences, which equals vegan's sum over pairs of features
#'   without forming the pairs (so tens of thousands of features are cheap).
#'   It agrees with vegan's to about 1e-12.
#' * `"random"` orders come from mieco's own random streams, so its values
#'   differ from vegan's within random error, unless both are given the same
#'   `permutations` matrix.
#' * For `"rarefaction"`, `sites` is \eqn{m}, a whole number; vegan's `sites`
#'   is \eqn{d N / n}.
#' * With `groups`, one curve per group (vegan's `specaccum()` has no
#'   groups). Weights (vegan's `w`) and `fitspecaccum()`'s models are not
#'   offered.
#'
#' @section Same names in other packages:
#' None. `vegan::specaccum()` and `BiodiversityR::accumresult()` draw the
#' same curves.
#'
#' @inheritSection mieco_split Splitting other analyses
#'
#' @references
#' `r mieco_refs('chiarucci2008', 'coleman1982', 'colwell2004', 'colwell2012', 'gotelli2001b', 'heck1975', 'hurlbert1971', 'ugland2003')`
#'
#' @seealso [species_accumulation_plots], [species_pool()],
#'   [species_pool_accumulation()], [rarefaction_curve()],
#'   [hill_extrapolation()]
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # A table of 30 samples.
#'     set.seed(1)
#'     x <- matrix(rpois(30 * 40, rep(rexp(40, 1/2), each = 30)), 30, 40)
#'
#'     sac <- species_accumulation(x)
#'     sac
#'     plot(sac)
#'
#'     # Random orders, by group.
#'     grp <- rep(c('A', 'B'), each = 15)
#'     sac <- species_accumulation(x, 'random', groups = grp, permutations = 50)
#'     plot(sac)
#'     plot(sac, type = 'box', group = 'B')
#'
species_accumulation <- function (
    counts, method = 'exact', groups = NULL, data = NULL,
    permutations = 100L, conditioned = TRUE, gamma = 'jack1',
    margin = 1L, seed = 0L, split = NULL, cpus = n_cpus() ) {
  native_fn('species_accumulation')
}


#' Species Pool Estimates
#'
#' How many features the habitat that a set of samples came from holds in
#' all, including those found in none of the samples: nonparametric
#' estimates of total richness from how often features recur across the
#' samples (Colwell & Coddington 1994). `species_pool()` gives each estimate
#' and its standard error for all samples, or per group of samples;
#' `species_pool_accumulation()` gives each estimate as samples are added in
#' random orders, to show whether it has levelled off.
#'
#' With \eqn{N} samples, \eqn{S_{obs}} features found, \eqn{Q_k} of them in
#' exactly \eqn{k} samples (\eqn{Q_1} "uniques", \eqn{Q_2} "duplicates"),
#' and \eqn{A = (N - 1)/N} (or 1 with `small_sample = FALSE`):
#'
#' * **Chao2** (Chao 1987, with the small-sample factor \eqn{A} of Chiu et
#'   al. 2014): \eqn{S_{obs} + A Q_1^2 / (2 Q_2)}; with \eqn{Q_2 = 0} (or
#'   `bias_corrected = TRUE`), \eqn{S_{obs} + A Q_1 (Q_1 - 1) / (2 (Q_2 +
#'   1))}. Its standard error is Chiu et al.'s (2014), by the delta method;
#'   for both of vegan's forms this is vegan's. The interval is Chao's
#'   (1987) log-linear one, which never falls below \eqn{S_{obs}}:
#'   \eqn{S_{obs} + T/K} to \eqn{S_{obs} + T K}, with \eqn{T = \hat S -
#'   S_{obs}} and \eqn{K = \exp(z \sqrt{\log(1 + \mathrm{se}^2/T^2)})}.
#' * **First-order jackknife** (Burnham & Overton 1978):
#'   \eqn{S_{obs} + Q_1 (N - 1)/N}, with Smith & van Belle's (1984)
#'   standard error, \eqn{\sqrt{(N - 1)/N \, (\sum_s r_s^2 - Q_1^2/N)}},
#'   where \eqn{r_s} is the number of uniques in sample \eqn{s}.
#' * **Second-order jackknife**: \eqn{S_{obs} + Q_1 (2N - 3)/N - Q_2 (N -
#'   2)^2 / (N (N - 1))} (no standard error, as in vegan).
#' * **Bootstrap** (Smith & van Belle 1984): \eqn{S_{obs} + \sum_i q_i},
#'   \eqn{q_i = (1 - Y_i/N)^N}, where \eqn{Y_i} is the number of samples
#'   feature \eqn{i} is in, with standard error \eqn{\sqrt{\sum_i q_i (1 -
#'   q_i) + 2 \sum_{i < j} [(Z_{ij}/N)^N - q_i q_j]}}, \eqn{Z_{ij}} being
#'   the number of samples with neither feature.
#' * **ICE**, the incidence-based coverage estimator (Lee & Chao 1994), with
#'   the coverage estimate of Chao & Chiu (2016, Eq. 12b), as SpadeR's
#'   `ChaoSpecies()`: features in at most `cutoff` samples are
#'   "infrequent"; \eqn{S_{freq} + S_{infr}/C + Q_1 \gamma^2 / C}, where
#'   \eqn{C = 1 - (Q_1/U)(N-1)Q_1/((N-1)Q_1 + 2Q_2)} is the infrequent
#'   features' estimated coverage (\eqn{U} their incidences) and
#'   \eqn{\gamma^2} their squared coefficient of variation, \eqn{\max[(S_{infr}/C)
#'   (N/(N-1)) \sum_{k \le cutoff} k(k-1)Q_k / (U(U-1)) - 1, 0]}. Its
#'   standard error is by the delta method, and its interval log-linear, as
#'   Chao2's.
#'
#' `species_pool_accumulation(abundance = TRUE)` instead pools the reads of
#' the samples added so far and gives their Chao1 and ACE estimates, as
#' [chao1()] and [ace()] give them for one sample (vegan's `estaccumR()`).
#'
#' **The estimates are lower bounds** of the true richness (vegan's and
#' EstimateS's caution): features too rare to be seen leave no trace in the
#' frequencies. Chao suggests Chao2 is reliable only while uniques are under
#' half of all incidences, \eqn{Q_1 / U < 0.5} (as EstimateS's guide quotes
#' it). For curves of richness against samples, see [species_accumulation()].
#'
#' @inheritParams species_accumulation
#'
#' @param counts  A table of non-negative values (samples \eqn{\times}
#'        features by default; see `margin`); only presence (a value above 0)
#'        is used, except with `abundance = TRUE`, which needs whole numbers.
#'
#' @param groups  Optional: one pool per group of samples, as vegan's
#'        `specpool(pool = )`. The name of a column of `data`, or a vector
#'        with one value per sample. Samples whose group is `NA` are left
#'        out. Default: `NULL`, all samples together.
#'
#' @param small_sample  `TRUE` (the default) to multiply Chao2's added term
#'        by \eqn{(N - 1)/N} (Chiu et al. 2014; vegan's `smallsample`).
#'
#' @param bias_corrected  For `species_pool()`: `FALSE` (the default) for
#'        Chao2's classic form, \eqn{Q_1^2 / (2 Q_2)}, switching to the
#'        bias-corrected one only when \eqn{Q_2 = 0} (as vegan and iNEXT);
#'        `TRUE` for the bias-corrected form, \eqn{Q_1 (Q_1 - 1) / (2 (Q_2 +
#'        1))}, always. For `species_pool_accumulation()`, the same for
#'        Chao2, or with `abundance = TRUE` for Chao1 (as [chao1()]);
#'        `NULL` (the default) is vegan's choice: `FALSE` for Chao2 and
#'        `TRUE` for Chao1.
#'
#' @param cutoff  The largest number of samples (for ICE) or reads (for
#'        ACE) that counts as rare. Default: `10`.
#'
#' @param conf_level  The confidence level of the intervals (and of the
#'        envelopes of `species_pool_accumulation()`). Default: `0.95`.
#'
#' @return `species_pool()`: a data frame, a mieco result (see [mieco]) of
#'   kind `species_pool`, one row per group (or one
#'   row): `group` (only with `groups`), `n_sites` (\eqn{N}, counting
#'   samples with no features), `observed`, `chao2`, `chao2_se`,
#'   `chao2_lower`, `chao2_upper`, `jack1`, `jack1_se`, `jack2`, `boot`,
#'   `boot_se`, `ice`, `ice_se`, `ice_lower`, `ice_upper`. The estimates are
#'   `NA` for a group of one sample, with a warning. Attributes:
#'   `conf_level`, `small_sample`, `bias_corrected`, `cutoff`.
#'
#' @section Differences from vegan:
#' * vegan's `specpool()` subtracts \eqn{Q_1/N}, not \eqn{Q_1^2/N}, in the
#'   first jackknife's variance (its vignette prints the same formula). The
#'   jackknife variance, \eqn{(N-1)/N \sum_s (r_s - \bar r)^2}, has
#'   \eqn{Q_1^2/N}, as Smith & van Belle (1984) and Heltshe & Forrester
#'   (1983); mieco uses it, so `jack1_se` is smaller than vegan's
#'   `jack1.se` wherever \eqn{Q_1 > 1}: by
#'   \eqn{\mathrm{se}^2_{vegan} - \mathrm{se}^2 = (Q_1^2 - Q_1)(N-1)/N^2}.
#' * `species_pool()` adds intervals, ICE, `bias_corrected` and groups given
#'   as `groups`/`data`. With one sample, vegan returns the observed
#'   richness for each estimate; mieco returns `NA`.
#' * `species_pool_accumulation()` orders come from mieco's own random
#'   streams, so they differ from vegan's within random error unless both are
#'   given the same `permutations` matrix.
#'
#' @section Differences from iNEXT and SpadeR:
#' iNEXT's `ChaoRichness()` and SpadeR's `ChaoSpecies()` give the same Chao2
#' and ICE, standard errors and intervals when \eqn{Q_1 \ge 2}; with
#' \eqn{Q_1 \le 1} they switch to other variances, while mieco keeps the
#' delta method's (vegan's, for Chao2), whose standard error is 0 when
#' \eqn{Q_1 = 0}, so that the interval is the estimate. SpadeR's
#' bias-corrected Chao2 (when \eqn{Q_2 > 0}) uses Chao's approximate
#' variance; mieco uses the delta method's (as vegan with \eqn{Q_2 = 0}),
#' which differs by under a few percent. SpadeR's jackknife standard
#' errors are by the delta method, not the jackknife's.
#'
#' @section Same names in other packages:
#' None. `vegan::specpool()`, `vegan::poolaccum()`, `vegan::estaccumR()`,
#' `fossil::spp.est()` and `SpadeR::ChaoSpecies()` give these estimates.
#'
#' @references
#' `r mieco_refs('burnham1978', 'chao1987', 'chao2016', 'chiu2014', 'colwell1994', 'heltshe1983', 'lee1994', 'smith1984')`
#'
#' @seealso [species_accumulation()], [species_accumulation_plots],
#'   [chao1()], [ace()], [hill_extrapolation()]
#'
#' @export
#' @examples
#'     set.seed(1)
#'     x <- matrix(rpois(30 * 40, rep(rexp(40, 1/2), each = 30)), 30, 40)
#'     grp <- rep(c('A', 'B'), each = 15)
#'
#'     species_pool(x)
#'     species_pool(x, groups = grp)
#'
#'     pa <- species_pool_accumulation(x, permutations = 50)
#'     pa
#'     plot(pa)
#'
#'     # Chao1 and ACE of the pooled reads.
#'     pa <- species_pool_accumulation(x, permutations = 50, abundance = TRUE)
#'     plot(pa)
#'
species_pool <- function (
    counts, groups = NULL, data = NULL, small_sample = TRUE,
    bias_corrected = FALSE, cutoff = 10L, conf_level = 0.95,
    margin = 1L, cpus = n_cpus() ) {
  native_fn('species_pool')
}


#' @rdname species_pool
#'
#' @param abundance  For `species_pool_accumulation()`: `FALSE` (the default)
#'        for the incidence estimators above (vegan's `poolaccum()`), `TRUE`
#'        for Chao1 and ACE of the pooled reads (vegan's `estaccumR()`).
#'
#' @param min_sites  For `species_pool_accumulation()`: the fewest samples
#'        reported. Default: `NULL`, vegan's: 3 (`poolaccum()`'s `minsize`),
#'        or 1 with `abundance = TRUE`. With one sample, the incidence
#'        estimates are `NA`.
#'
#' @param permutations  For `species_pool_accumulation()`: the number of
#'        random orders (default `100`), or a matrix with one order of the
#'        samples per row (only with `groups = NULL`). See
#'        [species_accumulation()] for the streams `seed` sets.
#'
#' @param split  To accumulate the estimates separately within each level of a
#'        column of `data` (each body site, say), on that level's samples
#'        alone: its name, or one value per sample. The plot has a panel per
#'        level. See "Splitting other analyses" below, and [mieco_split].
#'        `NULL` (the default) for one analysis of all the samples.
#'
#' @return `species_pool_accumulation()`: a data frame, a mieco result of
#'   kind `species_pool_accumulation` that [plot_curve()] draws, one row per
#'   group (if any), estimator and number of samples: `group` (only with
#'   `groups`), `estimator` (a factor: `observed`, `chao2`, `jack1`, `jack2`,
#'   `boot`, `ice`; or with `abundance = TRUE`, `observed`, `chao1`, `ace`),
#'   `sites`, and over the random orders, `mean`, `sd`, and `lower` and
#'   `upper`, the quantiles that leave (1 - `conf_level`) / 2 of the orders
#'   outside on each side (R's [stats::quantile()], type 7, as vegan's
#'   `summary.poolaccum()`). These envelopes are of the estimates over
#'   orders, not standard errors of the estimates. Attributes: `n_perm`,
#'   `conf_level`, `n_sites`.
#'
#' @inheritSection mieco_split Splitting other analyses
#'
#' @export
species_pool_accumulation <- function (
    counts, groups = NULL, data = NULL, permutations = 100L,
    abundance = FALSE, min_sites = NULL, small_sample = TRUE,
    bias_corrected = NULL, cutoff = 10L, conf_level = 0.95,
    margin = 1L, seed = 0L, split = NULL, cpus = n_cpus() ) {
  native_fn('species_pool_accumulation')
}


#------------------------------------------------------------------------------
# Helpers.
#------------------------------------------------------------------------------


#------------------------------------------------------------------------------
# Plots.
#------------------------------------------------------------------------------

#' Plots of Species Accumulation Curves and Pool Estimates
#'
#' `plot()` of a [species_accumulation()] result draws [plot_curve()] by
#' default: richness against the number of samples, one line per group,
#' with a band of \eqn{\pm} `ci` standard deviations (as vegan's
#' `plot.specaccum()`). For `method = "random"`, [plot_box()] is also
#' available: boxplots of the orders' richness at each number of samples.
#' `plot()` of a [species_pool_accumulation()] result draws [plot_curve()]:
#' one line per estimator (its mean over the orders) with its envelope.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `ci`: [species_accumulation()]'s [plot_curve()]: the band's
#'   half-width, in standard deviations. Default: `2`; `0` draws no band.
#' * `group`: with groups: which group to draw (by name or position), for
#'   [plot_box()] and for [species_pool_accumulation()]. Default: the
#'   first.
#' * `estimators`: for [species_pool_accumulation()]: which estimators to
#'   draw. Default: all.
#' * `legend`: where to put the legend, outside the plot: `"right"` (the default) or `"bottom"`, or `NULL` (or `FALSE`) for none.
#' * `col`: the lines' colours, one per group (or estimator). Defaults to
#'   the Okabe-Ito palette (see [mieco_plots]).
#' * `...`: graphical parameters, as of [graphics::plot.default()], such as `main`, `sub`, `caption`, `xlab`,
#'   `ylab`, `xlim` or `ylim`. They replace the defaults made from `x`.
#'
#' @details
#' The title is "Species Accumulation Curve" (or "Accumulated Species Pool
#' Estimates"); the caption names the accumulator, such as "Exact (expected
#' over all orders)" or "Random (100 orders)" (or the orders and the
#' envelopes' level). The axes are "Samples" and "Features".
#'
#' @return `x`, invisibly.
#'
#' @seealso [species_accumulation()], [species_pool_accumulation()],
#'   [mieco_plots]
#'
#' @name species_accumulation_plots
#' @examples
#'     set.seed(1)
#'     x   <- matrix(rpois(30 * 40, rep(rexp(40, 1/2), each = 30)), 30, 40)
#'     grp <- rep(c('A', 'B'), each = 15)
#'
#'     plot(species_accumulation(x, groups = grp))
#'     plot(species_accumulation(x, 'random', permutations = 30), type = 'box')
#'     plot_curve(species_pool_accumulation(x, permutations = 30))
NULL


# Draws a species_accumulation() result (see ?species_accumulation_plots).
plot_mieco_species_accumulation <- function (
    x, type = c('curve', 'box'), ci = 2, group = NULL, legend = 'right',
    col = NULL, ... ) drawn_by_core()


# Draws a species_pool_accumulation() result (see ?species_accumulation_plots).
plot_mieco_species_pool_accumulation <- function (
    x, group = NULL, estimators = NULL, legend = 'right',
    col = NULL, ... ) drawn_by_core()
