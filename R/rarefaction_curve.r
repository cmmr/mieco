# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# The depth grid (np.linspace(1, max_depth, num = steps, dtype = int)) and
# the resampling design (each depth and iteration rarefied, then every
# metric computed from that table) follow q2-diversity's alpha-rarefaction
# (BSD-3, (c) 2016-2026 QIIME 2 development team). No code is ported. The
# closed forms (src/core/rarefaction_curve.c) are written from Hurlbert (1971),
# Heck et al. (1975), Chao & Jost (2012) and Chao et al. (2014). See
# plans/rarefaction_curves.md.


#' Rarefaction Curves
#'
#' Alpha diversity against sequencing depth: each sample's diversity when it
#' is subsampled (rarefied) to a range of depths. A curve that levels off
#' says the sample was sequenced deeply enough to see most of its features;
#' one still rising says deeper sequencing would find more. The curves also
#' show which depth to rarefy to, and how many samples that depth keeps.
#'
#' Two ways to compute a curve:
#'
#' * **Exactly, in closed form** (`'observed'`): the expected number of
#'   features in a random subsample of \eqn{d} of a sample's \eqn{N}
#'   observations, drawn without replacement (Hurlbert 1971),
#'   \deqn{E[S_d] = \sum_i \left[1 - \binom{N - x_i}{d} \Big/ \binom{N}{d}\right],}
#'   and its standard deviation (Heck et al. 1975). This is what
#'   `vegan::rarefy()` and `vegan::rarecurve()` give. There is no randomness,
#'   and `times` and `seed` are not used.
#' * **By resampling**, for any alpha metric (QIIME 2's approach): the
#'   table is rarefied `times` times at each depth, and the metric's values
#'   are averaged over the rarefactions.
#'
#' Each row also has the **expected sample coverage** of a depth-\eqn{d}
#' subsample (Chao & Jost 2012), always in closed form,
#' \deqn{C_d = 1 - \sum_i \frac{x_i}{N} \binom{N - x_i}{d} \Big/ \binom{N - 1}{d},}
#' the share of the community's individuals that belong to features seen in
#' such a subsample. At the sample's own total (\eqn{d = N}), it is the
#' estimated coverage of the whole sample, \eqn{1 - \frac{f_1}{N}
#' \frac{(N - 1) f_1}{(N - 1) f_1 + 2 f_2}}, where \eqn{f_1} and \eqn{f_2}
#' are the numbers of features seen once and twice (Chao et al. 2014, Eq. 12;
#' with \eqn{f_2 = 0}, \eqn{f_1 (f_1 - 1)} replaces \eqn{f_1^2}, as in their
#' Appendix G). These are the sample-completeness curves, and the x axis of
#' coverage-based curves; [rarefy()] uses them to rarefy to equal coverage.
#'
#' @inheritParams alpha_div
#' @inheritParams rarefied_diversity
#' @inheritParams documentation
#'
#' @param counts  A count table (samples \eqn{\times} features) of whole
#'        numbers; see **Input Types**. A `phyloseq`, `rbiom`,
#'        `TreeSummarizedExperiment` or `moxi` object's tree is used for the
#'        phylogenetic metrics.
#'
#' @param metric  One or more alpha diversity metrics, such as
#'        `c('observed', 'shannon')`: any of [alpha_div()]'s, matched as it
#'        matches them (case-insensitive, with prefixes and aliases). See
#'        [list_metrics()]. Every rarefied table is used for all of them.
#'        Default: `'observed'`.
#'
#' @param depths  The depths to compute the curves at: whole numbers of at
#'        least 1 (sorted, and duplicates dropped). Default: `NULL`, a grid
#'        of `n_depths` depths from 1 to `max_depth` (see "The depths").
#'
#' @param n_depths  The number of depths in the default grid, a whole number
#'        of at least 2. Default: `20`.
#'
#' @param max_depth  The largest depth computed. Default: `NULL`, the
#'        largest library size (with `depths`, the largest of them).
#'
#' @param times  The number of rarefactions at each depth, for the metrics
#'        that are resampled, a whole number of at least 1. Default: `10`,
#'        as QIIME 2's `iterations`.
#'
#' @param analytic  Which metrics to compute in closed form. `NULL` (the
#'        default): `'observed'` in closed form and every other metric by
#'        resampling. `FALSE`: resample `'observed'` too (to compare with
#'        QIIME 2). `TRUE`: every metric in closed form, which only
#'        `'observed'` has (an error otherwise).
#'
#' @param average  How the rarefactions' values at a depth are combined, for
#'        the resampled metrics: `"mean"` (the default) or `"median"`.
#'        Case-insensitive, and a prefix is enough.
#'
#' @param seed  An integer seed for the rarefactions: rarefaction \eqn{t}
#'        at every depth uses `seed + t - 1`, as `rarefy(times = )` does (see
#'        "Nested rarefactions"). The same seed gives the same result, for
#'        any `cpus`. Default: `0`.
#'
#' @param data  Only for `split`: a data frame of sample metadata with the column
#'        that it names, whose rows are matched to the samples by row name
#'        (else in their order).
#'
#' @param split  To compute the curves separately within each level of a column of
#'        `data` (each body site, say), on that level's samples alone: its
#'        name, or one value per sample. The plot has a panel per level; each
#'        level has the depths of its own samples. See "Splitting other
#'        analyses" below, and [mieco_split]. `NULL` (the default) for one
#'        analysis of all the samples.
#'
#' @return
#' A data frame, a mieco result (see [mieco]) of kind `rarefaction_curve`
#' (see [mieco_kinds]) that [plot_curve()] draws ([rarefaction_curve_plots]),
#' with one row per sample, metric and depth, ordered by sample, then
#' metric (in the order given), then depth. Columns:
#' * `sample`: the sample's name, or its position (as text) in an unnamed
#'   table.
#' * `metric`: the metric's ID, as in [list_metrics()].
#' * `depth`: the depth (an integer).
#' * `value`: the metric's expected value (closed form), or the mean or
#'   median over the `times` rarefactions.
#' * `sd`: the standard deviation of a subsample's value: Heck et al.'s
#'   (closed form; 0 at the sample's total), or over the rarefactions (with
#'   \eqn{n - 1} in the denominator; `NA` with `times = 1`).
#' * `coverage`: the expected sample coverage at that depth. It does not
#'   depend on the metric.
#'
#' Attributes:
#' * `totals`: each sample's library size, named by sample.
#' * `analytic`: the IDs of the metrics computed in closed form (possibly
#'   none).
#' * `times` and `average`: how the resampled metrics' `value` and `sd`
#'   were made.
#'
#' @section The depths:
#' With `depths = NULL`, the depths are `n_depths` points from 1 to
#' `max_depth`, as QIIME 2's `np.linspace(1, max_depth, num = n_depths,
#' dtype = int)`: \eqn{1 + i (M - 1) / (n - 1)}, \eqn{i = 0, \ldots, n - 1},
#' rounded down, with the last exactly \eqn{M}, and duplicates dropped.
#'
#' **Each sample's own library size is added to its depths** (when it is at
#' most `max_depth`), so that each curve ends at the sample's observed
#' value. A sample has no rows at depths above its library size (QIIME 2
#' gives `NaN` there), and an empty sample has none at all.
#'
#' * QIIME 2's `alpha-rarefaction`: `n_depths = 10`, `analytic = FALSE`,
#'   `average = "median"`, with `max_depth` as given to it.
#' * `vegan::rarecurve()` (every depth): `depths = seq_len(max(totals))`,
#'   where `totals` are the library sizes; it computes richness in closed
#'   form, as `rarefaction_curve()` does.
#'
#' @section Nested rarefactions:
#' Rarefaction \eqn{t} at depth \eqn{d} is exactly `rarefy(counts, d, seed
#' = seed + t - 1)`, with the same seed at every depth. [rarefy()] keeps
#' observations by Knuth's selection sampling, one random draw per
#' observation, so with the same seed a smaller depth keeps a subset of
#' what a larger one keeps: each rarefaction is one accumulation of
#' observations, and its richness never decreases with depth. The curves
#' are smooth rather than jagged. QIIME 2 draws each depth independently;
#' the averages agree (up to random error), but single rarefactions differ.
#'
#' @section Choosing a depth:
#' Rarefy to a depth where most curves have levelled off, and that keeps the
#' samples you need: `plot(x, depth = 1000)` draws a line at that depth,
#' labelled with how many samples have at least that many observations
#' (from the `totals` attribute). To compare samples at equal completeness
#' instead, see the `coverage` column (`plot(x, by = "completeness")`) and
#' `rarefy(counts, coverage = )`.
#'
#' @section Same names in other packages:
#' None, but `vegan::rarecurve()` draws the same curves for richness (and
#' `vegan::rarefy()` gives their values), and `iNEXT::iNEXT()`'s
#' interpolated sample coverage (`SC`) is the `coverage` column.
#'
#' @inheritSection mieco_split Splitting other analyses
#'
#' @references
#' `r mieco_refs('hurlbert1971', 'heck1975', 'chao2012', 'chao2014b', 'bolyen2019')`
#'
#' @seealso [rarefaction_curve_plots], [rarefy()],
#'   [alpha_div_rarefied()], [alpha_div()]
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # Expected richness, in closed form.
#'     rc <- rarefaction_curve(ex_counts)
#'     rc
#'     plot(rc, depth = 1000)
#'
#'     # Shannon diversity by resampling, coloured by body area.
#'     area <- c(Saliva = 'Mouth', Gums = 'Mouth', Nose = 'Skin', Stool = 'Gut')
#'     rc <- rarefaction_curve(ex_counts, c('observed', 'shannon'), times = 5)
#'     rc
#'     plot(rc, 'shannon', groups = area)
#'
#'     # Sample completeness: how coverage grows with depth.
#'     plot(rc, by = 'completeness')
#'
rarefaction_curve <- function (
    counts,
    metric    = 'observed',
    depths    = NULL,
    n_depths  = 20L,
    max_depth = NULL,
    times     = 10L,
    analytic  = NULL,
    average   = 'mean',
    cutoff    = 10L,
    digits    = 3L,
    tree      = NULL,
    q         = 2,
    bias_corrected = TRUE,
    margin    = 1L,
    seed      = 0L,
    data      = NULL,
    split     = NULL,
    cpus      = n_cpus(),
    theta     = 0.5 ) {
  native_fn('rarefaction_curve')
}


#' Plots of Rarefaction Curves
#'
#' `plot()` of a [rarefaction_curve()] result draws [plot_curve()]: one
#' line per sample, of a metric against depth (or coverage), or of coverage
#' against depth.
#'
#' @section Arguments:
#' Given to `plot()` or to [plot_curve()], after `x`:
#'
#' * `metric`: which of `x`'s metrics to draw, by ID or name (matched as
#'   [alpha_div()] matches them). Default: the first in `x`.
#' * `groups`: colours the samples by group, with a legend, and draws each
#'   group's median curve as a thicker line: the name of a column of
#'   `data`, or a vector with one value per sample (all the samples in the
#'   `totals` attribute, matched by name when both are named, as for
#'   [permanova()]).
#' * `data`: a data frame of sample metadata, with one row per sample
#'   (matched by row name, else in order), when `groups` names one of its
#'   columns. Samples with a missing group (`NA`) are drawn as a group of
#'   their own: see [mieco_missing].
#' * `by`: what to draw: `"depth"` (the default), the metric against
#'   depth; `"coverage"`, the metric against expected coverage
#'   (coverage-based rarefaction curves); or `"completeness"`, expected
#'   coverage against depth (sample completeness curves, Chao et al. 2014,
#'   Fig. 4). A prefix is enough.
#' * `depth`: a depth to mark with a vertical line (for `by = "depth"` or
#'   `"completeness"`), such as one you plan to rarefy to. It is labelled
#'   with how many of the samples have at least that many observations.
#'   Default: `NULL` (none).
#' * `legend`: where to put the legend of `groups`, outside the plot: `"right"` (the default) or `"bottom"`, or `NULL` (or `FALSE`) for none.
#' * `col`: the lines' colours: one colour for every sample, or with
#'   `groups`, one per group (in order, or named by group). Defaults to
#'   grey without groups, and to the Okabe-Ito palette
#'   (see [mieco_plots]) with them.
#' * `x_max`: the x axis's upper limit, in its own units (depth; coverage
#'   for `by = "coverage"`), so that the shallower samples' curves can be
#'   seen, not only the deepest sample's. Curves that go past it are cut
#'   at the plot's edge, and the y axis fits what is shown. Default:
#'   `NULL`, the largest x.
#' * `x_scale`: the x axis: `"linear"` (the default), `"log"` or `"sqrt"`
#'   (a square-root axis, labelled in x's units). Both spread out the low
#'   depths; on a log axis, x values of 0 are left out.
#' * `...`: passed on to [graphics::plot.default()], such as `main`,
#'   `sub`, `xlab`, `ylab`, `xlim`, `ylim` or `log`. They replace the
#'   defaults made from `x`.
#'
#' @details
#' The title is "Rarefaction Curves of" and the metric's name (see
#' [list_metrics()]), or "Sample Completeness Curves"; the caption says
#' how the values were made: "Expected values" for a closed form, or, for
#' instance, "Mean of 10 rarefactions". A group's median curve is the
#' median of its samples' values at each depth that at least two of them
#' share (or every depth, for a group of one); past a sample's library size,
#' the sample has no value, so the median is over fewer samples (as QIIME
#' 2's group medians).
#'
#' @return `x`, invisibly.
#'
#' @references
#' `r mieco_refs('chao2014b')`
#'
#' @seealso [rarefaction_curve()], [mieco_plots]
#'
#' @name rarefaction_curve_plots
#' @examples
#'     rc <- rarefaction_curve(ex_counts, c('observed', 'shannon'), times = 5)
#'
#'     plot(rc, depth = 1000)
#'     plot(rc, 'shannon', groups = c('A', 'A', 'B', 'C'))
#'     plot_curve(rc, by = 'coverage')
#'     plot(rc, by = 'completeness', main = 'How complete is each sample?')
NULL


# Draws a rarefaction_curve() result (see ?rarefaction_curve_plots).
plot_mieco_rarefaction_curve <- function (
    x, metric = NULL, groups = NULL, data = NULL, by = 'depth',
    depth = NULL, legend = 'right', col = NULL, x_max = NULL, x_scale = 'linear', ... ) drawn_by_core()
