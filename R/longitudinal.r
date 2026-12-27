# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# first_differences(), first_distances(), volatility() and nmit(): ports of
# q2-longitudinal 2026.10.0's first-differences, first-distances,
# volatility and nmit actions (q2_longitudinal/_utilities.py:
# _first_differences(), _get_group_pairs(), _nmit(), _temporal_corr(),
# _temporal_distance(); q2_longitudinal/_vega_specs/volatility/data.py for
# the volatility chart's statistics), restructured for mieco (see
# plans/longitudinal.md). The chart's confidence intervals follow Vega's
# bootstrapCI() (vega-statistics), as src/core/longitudinal.c says, where the
# correlations of nmit() are computed.
#
# q2-longitudinal's notice:
#
#   Copyright (c) 2017-2026, QIIME 2 development team.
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
#   IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
#   TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A
#   PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
#   HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
#   SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED
#   TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
#   PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
#   LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
#   NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
#   SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.


#' First Differences Within Subjects
#'
#' For repeated measures: how much a value changes within each subject from
#' one time point (state) to the next, or from a baseline. These paired
#' changes remove each subject's own level, so they show change over time
#' that pooled comparisons of time points can't (Bokulich et al. 2018).
#' The same as q2-longitudinal's `first-differences` action.
#'
#' @inheritParams documentation
#'
#' @param x  What to difference: a numeric vector with one value per sample
#'        (such as an [alpha_div()] result); the name of a numeric column of
#'        `data` (q2's `metric`); or a count table (any of the types listed
#'        under **Input Types**), whose features are all differenced at
#'        once, after `norm`.
#'
#' @param subjects  The subject (individual) of each sample: one value per
#'        sample, matched to the samples by name when both are named, else
#'        in the samples' order; or, with `data`, the name of one of its
#'        columns (q2's `individual_id_column`). No `NA`s.
#'
#' @param states  The time point of each sample, as a number (days, weeks,
#'        or visit numbers): given as `subjects` is (q2's `state_column`).
#'        At least two distinct values; no `NA`s.
#'
#' @param data  Optional sample metadata: a data frame with one row per
#'        sample, holding the columns named in `x`, `subjects` and
#'        `states`. Rows are matched to the samples by row name (the names
#'        of `x`, or the sample names of a count table or `dm`), and rows
#'        for other samples are ignored; without row names, they must be in
#'        the samples' order. When `x` names one of its columns, its rows
#'        are the samples. Default: `NULL`.
#'        A missing value (`NA`) in a variable the call uses is an error, not
#'        left out: see [mieco_missing].
#'
#' @param baseline  `NULL` (the default) for first differences, between
#'        consecutive states. Or one of the states: then each state is
#'        compared with it instead (static differences, such as changes
#'        from before a treatment).
#'
#' @param replicates  What to do when a subject has more than one sample at
#'        a state (q2's `replicate_handling`): `'error'` (the default),
#'        `'drop'` (that subject is left out of the pairs that involve the
#'        state) or `'random'` (one of them is picked at random, with
#'        `seed`).
#'
#' @param norm  For a count table, how to normalize it first: `'none'` (the
#'        default; the values as given), `'percent'` (relative abundances,
#'        q2's relative frequencies), `'clr'`, or any other `norm` of
#'        [normalize()]. Ignored otherwise.
#'
#' @param seed  An integer seed for `replicates = 'random'`. Default: `0`.
#'
#' @param split  To pair the samples separately within each level of a column of
#'        `data` (each body site, say), on that level's samples alone: its
#'        name, or one value per sample. A subject's samples are then paired
#'        within each level, so that one sampled at several sites at each time
#'        is not an error. The plot has a panel per level. See "Splitting
#'        other analyses" below, and [mieco_split]. `NULL` (the default) for
#'        one analysis of all the samples.
#'
#' @return A data frame, a mieco result of kind `first_differences` (see
#'   [mieco]), one row per pair of samples, ordered by pair of states
#'   and then by subject (in the order of their factor levels, or sorted),
#'   with columns:
#'   \describe{
#'     \item{`sample`}{The later sample of the pair (q2's index): its name,
#'       or its position when the samples have no names.}
#'     \item{`subject`}{The subject.}
#'     \item{`state_from`}{The earlier state (the baseline, with one).}
#'     \item{`state`}{The later state.}
#'     \item{`difference`}{The value at `state` minus the value at
#'       `state_from`. For a count table, one column per feature instead,
#'       named by feature.}
#'   }
#'   Pairs whose difference is `NA` are left out, as q2 does. With
#'   `baseline`, attribute `baseline` holds it. `plot()` draws the
#'   differences against the state ([plot_box()]; see
#'   [longitudinal_plots]).
#'
#' @details
#' **Pairs of samples**: the states are the distinct values of `states`
#' over all the samples, sorted. Without `baseline`, each pair of
#' consecutive states \eqn{(t_k, t_{k+1})} pairs, for every subject with a
#' sample at both, those two samples; with `baseline = b`, each pair is
#' \eqn{(b, t)}. A subject that skipped a state contributes nothing on
#' either side of it: one sampled at \eqn{t_1} and \eqn{t_3} but not
#' \eqn{t_2}, when another subject was sampled at \eqn{t_2}, gives no pair
#' at all. This is q2-longitudinal's rule, kept for parity. To compare each
#' subject's consecutive samples whatever their times, give `states` as
#' each subject's visit number (1, 2, 3, ...) instead.
#'
#' To test the differences, use [stats::wilcox.test()] or
#' [stats::t.test()] on one pair of states (q2's `pairwise-differences`
#' action: `first_differences(x, ..., baseline = s1)` and the rows whose
#' `state` is `s2`), or a linear mixed model with a random intercept per
#' subject, as q2-longitudinal's tutorial does.
#'
#' **Differences from q2-longitudinal**:
#' \itemize{
#'   \item q2 returns the pairs in the arbitrary order of a Python set of
#'     subjects; mieco sorts them, and returns the subjects and states
#'     alongside the differences.
#'   \item q2 takes one feature of a table at a time (its `metric`);
#'     mieco differences them all, after `norm`.
#'   \item With `replicates = 'random'`, q2 draws with Python's unseeded
#'     `random.choice()` for each pair of states, and so does mieco, but
#'     with its own seeded generator (PCG, one stream per pair of states,
#'     subject and side of the pair): the picks differ from q2's, as from
#'     one q2 run to the next.
#'   \item q2 reads the states from every row of the metadata; mieco from
#'     the samples of `x` alone.
#'   \item `NA` in `subjects` or `states` is an error, as `groups` is
#'     elsewhere in mieco; q2 has no rule for it.
#' }
#'
#' @inheritSection mieco_split Splitting other analyses
#'
#' @references
#' `r mieco_refs('bokulich2018a')`
#'
#' @seealso [first_distances()], [volatility()], [nmit()].
#'
#' @family longitudinal
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # Four subjects, each sampled on days 0, 7 and 14.
#'     meta <- data.frame(
#'       subject = rep(c('a', 'b', 'c', 'd'), each = 3),
#'       day     = rep(c(0, 7, 14), 4),
#'       row.names = sprintf('s%02d', 1:12) )
#'     shannon <- c(2.1, 2.4, 2.2, 1.8, 2.0, 2.3, 2.5, 2.2, 2.6, 1.9, 2.1, 2.0)
#'     names(shannon) <- rownames(meta)
#'
#'     first_differences(shannon, 'subject', 'day', meta)
#'
#'     # Changes from day 0.
#'     fd <- first_differences(shannon, 'subject', 'day', meta, baseline = 0)
#'     fd
#'     plot(fd)
#'
#'     # Every feature of a count table, as relative abundances.
#'     counts <- matrix(rpois(12 * 5, 20), 12, dimnames = list(rownames(meta), letters[1:5]))
#'     first_differences(counts, 'subject', 'day', meta, norm = 'percent')
#'
first_differences <- function (
    x, subjects, states, data = NULL, baseline = NULL, replicates = 'error',
    margin = 1L, norm = 'none', pseudocount = 'auto', seed = 0L,
    split = NULL ) {
  native_fn('first_differences')
}


#' First Distances Within Subjects
#'
#' For repeated measures: how far each subject's community moves from one
#' time point (state) to the next, or from a baseline: the distance between
#' the subject's two samples, from a distance matrix. The same as
#' q2-longitudinal's `first-distances` action. Typical uses are the rate of
#' change of each subject's community (consecutive states), and how far it
#' is from its baseline (with `baseline`, such as recovery after
#' antibiotics).
#'
#' @inheritParams first_differences
#'
#' @param dm  A distance matrix over samples: a `dist` object, such as from
#'        [beta_div()] or [bray()], or a symmetric numeric matrix. Its
#'        sample names are matched to `data`'s row names and to the names
#'        of `subjects` and `states`.
#'
#' @param data  Optional sample metadata: a data frame with one row per
#'        sample, holding the columns named in `subjects` and `states`.
#'        Rows are matched to the samples in `dm` by row name, and rows for
#'        other samples are ignored; without row names, they must be in the
#'        same order as `dm`. Default: `NULL`.
#'        A missing value (`NA`) in a variable the call uses is an error, not
#'        left out: see [mieco_missing].
#'
#' @param split  To pair the samples separately within each level of a column of
#'        `data` (each body site, say), on that level's samples alone: its
#'        name, or one value per sample. A subject's samples are then paired
#'        within each level, so that one sampled at several sites at each time
#'        is not an error. The plot has a panel per level. See "Splitting
#'        other analyses" below, and [mieco_split]. `NULL` (the default) for
#'        one analysis of all the samples.
#'
#' @return A data frame, a mieco result of kind `first_distances` (see
#'   [mieco]), one row per pair of samples, ordered by pair of states
#'   and then by subject, with columns `sample` (the later sample), `subject`,
#'   `state_from`, `state` and `distance`. With `baseline`, attribute
#'   `baseline` holds it. Its title (see [mieco]) is "First Distances of"
#'   and the title of `dm`. `plot()` draws the distances against the state
#'   ([plot_box()]; see [longitudinal_plots]).
#'
#' @details
#' The pairs of samples are those of [first_differences()] (see its
#' **Pairs of samples**). Distances are read from the packed triangle of
#' `dm`, without forming the full matrix.
#'
#' **Differences from q2-longitudinal**: those of [first_differences()],
#' and q2 reads the states from every row of its metadata, even samples
#' that are not in the distance matrix (whose pairs it then skips); mieco
#' takes them from the samples of `dm` alone.
#'
#' @inheritSection mieco_split Splitting other analyses
#'
#' @references
#' `r mieco_refs('bokulich2018a')`
#'
#' @family longitudinal
#' @export
#' @examples
#'     meta <- data.frame(
#'       subject = rep(c('a', 'b', 'c', 'd'), each = 3),
#'       day     = rep(c(0, 7, 14), 4),
#'       row.names = sprintf('s%02d', 1:12) )
#'     counts <- matrix(rpois(12 * 5, 20), 12, dimnames = list(rownames(meta), letters[1:5]))
#'
#'     fd <- first_distances(bray(counts), 'subject', 'day', meta)
#'     fd
#'     plot(fd)
#'
#'     # Distance from day 0.
#'     first_distances(bray(counts), 'subject', 'day', meta, baseline = 0)
#'
first_distances <- function (
    dm, subjects, states, data = NULL, baseline = NULL, replicates = 'error',
    seed = 0L, split = NULL ) {
  native_fn('first_distances')
}


#' Volatility of a Variable Over Time
#'
#' The numbers behind q2-longitudinal's volatility chart (a control chart of
#' a variable over time), and the chart itself with `plot()`: each group's
#' mean at each state with a bootstrap confidence interval, global control
#' limits (the mean \eqn{\pm} 2 and 3 standard deviations over all the
#' samples), and each subject's trajectory.
#'
#' @inheritParams first_differences
#'
#' @param x  The variable: a numeric vector with one value per sample (such
#'        as an [alpha_div()] result), or the name of a numeric column of
#'        `data`. `NA`s are left out of the means and limits. For the
#'        features of a count table, call `volatility()` for each.
#'
#' @param subjects  Optional: the subject of each sample, for the
#'        trajectories (q2's `individual_id_column`), given as `x` is.
#'        `NULL` for none.
#'
#' @param states  The time point of each sample, as a number (days, weeks,
#'        or visit numbers): given as `x` is (q2's `state_column`). At
#'        least two distinct values.
#'
#' @param groups  Optional: the group of each sample (q2's
#'        `default_group_column`), given as `x` is: a mean line per group.
#'        Default: `NULL`, one group of every sample.
#'
#' @param data  Optional sample metadata: a data frame with one row per
#'        sample, holding the columns named in `x`, `subjects`, `states`
#'        and `groups`. When `x` names one of its columns, its rows are the
#'        samples; otherwise they are matched to the names of `x` by row
#'        name, or else taken in order. Default: `NULL`.
#'        Samples with a missing value (`NA`) in `subjects`, `states` or
#'        `groups` are left out, with a warning: see [mieco_missing].
#'
#' @param conf_level  The confidence level of the intervals: a number
#'        strictly between 0 and 1. Default: `0.95`, as q2's chart.
#'
#' @param n_bootstraps  The number of bootstrap resamples for each interval.
#'        Default: `1000`, as q2's chart.
#'
#' @param seed  An integer seed for the bootstrap resamples. Default: `0`.
#'
#' @param split  To summarize the values separately within each level of a column of
#'        `data` (each body site, say), on that level's samples alone: its
#'        name, or one value per sample. The control limits are each level's
#'        own. The plot has a panel per level. See "Splitting other analyses"
#'        below, and [mieco_split]. `NULL` (the default) for one analysis of
#'        all the samples.
#'
#' @return A list, a mieco result of kind `volatility` (see [mieco]):
#'   \describe{
#'     \item{`means`}{A data frame, one row per group and state (in the
#'       groups' order, then by state): `group`, `state`, `mean` (of the
#'       values that are not `NA`), `lower` and `upper` (the bootstrap
#'       interval of the mean) and `n` (the number of values).}
#'     \item{`global`}{A named numeric vector over all the samples' values:
#'       `mean`, `sd` (the sample standard deviation, with \eqn{n - 1}; 0
#'       for a single value, as Vega's), `lower_3sd`, `lower_2sd`,
#'       `upper_2sd` and `upper_3sd` (the mean \eqn{\pm} 2 and 3 SDs).}
#'     \item{`trajectories`}{With `subjects`, a data frame of each sample
#'       (`sample`, `subject`, `group`, `state`, `value`), ordered by subject
#'       and state; else `NULL`.}
#'   }
#'   Attributes `conf_level` and `n_bootstraps` describe the intervals.
#'   `plot()` draws the control chart ([plot_volatility()]; see
#'   [longitudinal_plots]).
#'
#' @details
#' **The interval** is Vega's `ci0` and `ci1` aggregates, which q2's chart
#' draws (Vega's `bootstrapCI()`): `n_bootstraps` times, the mean of as many
#' values as the group has, drawn from them with replacement; then the
#' \eqn{\alpha/2} and \eqn{1 - \alpha/2} quantiles of those means (R's
#' default [stats::quantile()] type 7), with \eqn{\alpha = 1 -}
#' `conf_level`. Vega draws with JavaScript's unseeded `Math.random()`, so
#' its intervals change each time the chart is drawn; mieco's come from
#' its own seeded generator (PCG, one stream per group and state), so the
#' same `seed` gives the same intervals, which differ from Vega's as one
#' draw does from another. A group of one value has the interval of width 0.
#'
#' **Differences from q2-longitudinal**: its chart lets the viewer pick the
#' variable and the grouping interactively; here, one of each per call.
#' Its tooltips count every sample of a group at a state (Vega's `count`),
#' those with a missing value too; `n` counts the values used.
#'
#' **Same names in other packages**: `TTR::volatility()` (of financial
#' prices) is unrelated; whichever package was attached last masks the
#' other's, so write `mieco::volatility()` to be sure.
#'
#' @inheritSection mieco_split Splitting other analyses
#'
#' @references
#' `r mieco_refs('bokulich2018a', 'efron1993', 'satyanarayan2016')`
#'
#' @family longitudinal
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     meta <- data.frame(
#'       subject = rep(c('a', 'b', 'c', 'd'), each = 3),
#'       day     = rep(c(0, 7, 14), 4),
#'       diet    = rep(c('x', 'y'), each = 6),
#'       shannon = c(2.1, 2.4, 2.2, 1.8, 2.0, 2.3, 2.5, 2.2, 2.6, 1.9, 2.1, 2.0) )
#'
#'     v <- volatility('shannon', 'subject', 'day', 'diet', data = meta)
#'     v
#'     plot(v)
#'
volatility <- function (
    x, subjects, states, groups = NULL, data = NULL, conf_level = 0.95,
    n_bootstraps = 1000L, seed = 0L, split = NULL ) {
  native_fn('volatility')
}


#' Nonparametric Microbial Interdependence Test (NMIT) Distances
#'
#' Distances between subjects in how their features vary together over
#' time (Zhang et al. 2017), as q2-longitudinal's `nmit` action computes
#' them: for each subject, the correlation of every pair of features over
#' that subject's samples (its time points); then, for each pair of
#' subjects, a matrix norm of the difference of their correlation
#' matrices. NMIT's test is a PERMANOVA of these distances against a
#' grouping of the subjects: run [permanova()] on the result.
#'
#' @inheritParams documentation
#'
#' @param counts  A count table: samples \eqn{\times} features, or any of
#'        the types listed under **Input Types**. Every sample of a subject
#'        enters its correlations, in any order.
#'
#' @param subjects  The subject (individual) of each sample: one value per
#'        sample, matched to the samples by name when both are named, else
#'        in the samples' order; or, with `data`, the name of one of its
#'        columns (q2's `individual_id_column`). No `NA`s.
#'
#' @param data  Optional sample metadata: a data frame with one row per
#'        sample, holding the `subjects` column. Rows are matched to the
#'        samples in `counts` by row name, and rows for other samples are
#'        ignored; without row names, they must be in the samples' order.
#'        Default: `NULL`.
#'        A missing value (`NA`) in a variable the call uses is an error, not
#'        left out: see [mieco_missing].
#'
#' @param method  The correlation over time: `'kendall'` (Kendall's
#'        \eqn{\tau_b}, the default, as q2's), `'pearson'` or `'spearman'`.
#'
#' @param matrix_norm  The norm of the difference of two subjects'
#'        correlation matrices: `'frobenius'` (the default, as q2's) or
#'        `'nuclear'` (the sum of its singular values).
#'
#' @param norm  How to normalize `counts` first: `'percent'` (relative
#'        abundances, the default, as q2 expects), `'none'`, `'clr'`, or any
#'        other `norm` of [normalize()].
#'
#' @param clust  Whether and how to order the subjects by clustering, as
#'        for [beta_div()]: `NULL` (the default) or `FALSE` to keep their
#'        order, or one of `stats::hclust()`'s linkage methods (such as
#'        `"average"`), or `"pcoa"`. The `order` attribute then gives each
#'        subject's position before clustering.
#'
#' @return A `dist` object over the **subjects**, a mieco result of kind
#'   `dist` (see [mieco]), labelled by subject and in their order (a
#'   factor's levels, or sorted), with `method` `"nmit"` and title "NMIT
#'   Distance". It can be given as `dm` to [permanova()], [pcoa()] or
#'   [stats::hclust()], and `plot()` draws it as a heatmap (see
#'   [dist_plots]).
#'
#' @details
#' **Correlations** are computed as pandas' `DataFrame.corr()` (which q2
#' calls) computes them. A pair involving a feature that doesn't vary within
#' the subject has no correlation, and counts as 0 (q2's `fillna(0)`).
#' On the diagonal, pandas puts 1 for Kendall's \eqn{\tau_b} whatever the
#' feature, but for Pearson and Spearman a constant feature's own
#' correlation is also undefined, so 0: subjects differ there too, and that
#' adds to their distance.
#'
#' **Subjects with fewer than 3 samples** have correlations of \eqn{\pm 1}
#' or 0 only (one sample: none at all), which say little about how their
#' features vary together. q2 computes them all the same; so does
#' `nmit()`, with a warning naming those subjects. Leave them out first
#' if you can.
#'
#' **Distances**: the Frobenius norm of the difference \eqn{\Delta} is
#' \eqn{\sqrt{2\sum_{a<b} \Delta_{ab}^2 + \sum_a \Delta_{aa}^2}}, computed
#' from the stored lower triangles. The nuclear norm is the sum of the
#' absolute eigenvalues of \eqn{\Delta} (symmetric, so these are its
#' singular values): an eigendecomposition of a \eqn{D \times D} matrix for
#' each pair of subjects, \eqn{O(S^2 D^3)} in all for \eqn{S} subjects and
#' \eqn{D} features, which for hundreds of features takes minutes.
#'
#' **Memory**: every subject's correlations are kept, \eqn{S D (D + 1) / 2}
#' numbers (50 subjects and 500 features: 50 MB). `nmit()` warns above
#' 500 MB; as q2's documentation advises, filter out rare features first.
#'
#' **The test**: give [permanova()] the distances and one group per
#' subject, matched by subject name, for instance from the sample metadata:
#' \preformatted{
#'   d    <- nmit(counts, 'subject', meta)
#'   subj <- unique(meta[, c('subject', 'group')])
#'   rownames(subj) <- subj$subject
#'   permanova(d, 'group', subj)
#' }
#' Its p-values equal those of other PERMANOVAs of the same distances, such
#' as QIIME 2's `beta-group-significance`, given the same permutations.
#'
#' **Differences from q2-longitudinal**: q2 labels each subject by the ID
#' of its first sample, in the order the subjects first appear; mieco
#' labels them by subject. Distances are the same to rounding (about
#' \eqn{10^{-15}}).
#'
#' @references
#' `r mieco_refs('zhang2017', 'bokulich2018a')`
#'
#' @inheritSection documentation Input Types
#'
#' @family longitudinal
#' @export
#' @examples
#'     # Six subjects, each sampled 5 times; two diets.
#'     meta <- data.frame(
#'       subject = rep(sprintf('m%d', 1:6), each = 5),
#'       diet    = rep(c('x', 'y'), each = 15) )
#'     counts <- matrix(rpois(30 * 6, 30), 30, dimnames = list(NULL, letters[1:6]))
#'
#'     d <- nmit(counts, 'subject', meta)
#'     d
#'
#'     # NMIT's test: a PERMANOVA of the subjects.
#'     subj <- unique(meta)
#'     rownames(subj) <- subj$subject
#'     permanova(d, 'diet', subj, permutations = 99)
#'
nmit <- function (
    counts, subjects, data = NULL, method = 'kendall',
    matrix_norm = 'frobenius', margin = 1L, norm = 'percent',
    pseudocount = 'auto', clust = NULL, cpus = n_cpus() ) {
  native_fn('nmit')
}


#------------------------------------------------------------------------------
# Plots
#------------------------------------------------------------------------------

#' Plots of Longitudinal Results
#'
#' `plot()` of a [first_differences()] or a [first_distances()] result
#' draws [plot_box()], and of a [volatility()] result [plot_volatility()].
#'
#' [plot_box()] draws the differences or distances against the (later)
#' state: a box of them at each state, and each subject's values joined by
#' a faint line; a dashed line at 0 for differences.
#'
#' [plot_volatility()] draws q2-longitudinal's control chart: the state on
#' the x axis; each group's means, joined by a line, with their confidence
#' intervals as error bars, one colour per group; each subject's trajectory
#' as a thin, faint line in its group's colour (the "spaghetti"); the global
#' mean as a dashed line and the \eqn{\pm} 2 and 3 SD control limits as
#' dotted lines.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `feature`: for a [first_differences()] result of a count table, the
#'   feature to draw (a column name). Default: the first.
#' * `spaghetti`: for volatility, draw each subject's trajectory. Default:
#'   `TRUE`.
#' * `limits`: for volatility, draw the global mean and control limits.
#'   Default: `TRUE`.
#' * `legend`: for volatility, where to put the legend of groups,
#'   outside the plot: `"right"` (the default) or `"bottom"`, or `NULL` (or `FALSE`) for none. Only drawn for two or more groups.
#' * `col`: for volatility, the groups' colours. Default:
#'   the Okabe-Ito palette (see [mieco_plots]).
#' * `...`: passed to [graphics::plot.default()], such as `main`, `xlab`,
#'   `ylab` or `ylim`.
#'
#' @return `x`, invisibly.
#'
#' @seealso [first_differences()], [first_distances()], [volatility()],
#'   [feature_volatility_plots], [mieco_plots]
#'
#' @name longitudinal_plots
#' @examples
#'     meta <- data.frame(
#'       subject = rep(c('a', 'b', 'c', 'd'), each = 3),
#'       day     = rep(c(0, 7, 14), 4),
#'       diet    = rep(c('x', 'y'), each = 6),
#'       shannon = c(2.1, 2.4, 2.2, 1.8, 2.0, 2.3, 2.5, 2.2, 2.6, 1.9, 2.1, 2.0) )
#'
#'     plot(volatility('shannon', 'subject', 'day', 'diet', data = meta))
#'     plot_box(first_differences('shannon', 'subject', 'day', meta))
NULL


# Draws a first_differences() result (see ?longitudinal_plots).
plot_mieco_first_differences <- function (x, feature = NULL, ...) drawn_by_core()


# Draws a first_distances() result (see ?longitudinal_plots).
plot_mieco_first_distances <- function (x, ...) drawn_by_core()


# Draws a volatility() result (see ?longitudinal_plots): its control chart.
plot_mieco_volatility <- function (
    x, spaghetti = TRUE, limits = TRUE, legend = 'right', col = NULL, ... ) drawn_by_core()


print_mieco_volatility <- function (x, n = NULL, width = NULL, digits = 3L, ...) {
  gl <- x$global
  cat(plot_title(x, 'Volatility'), '\n', sep = '')
  cat(sprintf(
    'Global mean %s, SD %s; limits %s to %s (2 SD), %s to %s (3 SD)\n',
    plot_num(gl[['mean']], digits), plot_num(gl[['sd']], digits),
    plot_num(gl[['lower_2sd']], digits), plot_num(gl[['upper_2sd']], digits),
    plot_num(gl[['lower_3sd']], digits), plot_num(gl[['upper_3sd']], digits) ))
  cat(sprintf(
    'Means with %s%% bootstrap intervals (%d resamples):\n',
    format(100 * attr(x, 'conf_level', exact = TRUE)),
    as.integer(attr(x, 'n_bootstraps', exact = TRUE)) ))
  head <- sprintf('A data.frame: %d %s %d', nrow(x$means), print_sym()$times, length(x$means))
  cat(print_table_lines(x$means, head, n = n, width = width, digits = digits), sep = '\n')
  tr <- x$trajectories
  if (!is.null(tr))
    cat(sprintf('Trajectories of %d subjects ($trajectories)\n', length(unique(tr$subject))))
  invisible(x)
}


#------------------------------------------------------------------------------
# Helpers
#------------------------------------------------------------------------------

# The normalize() id of a function's `norm` argument, for the `norm` of
# its result (see ?mieco): NULL for 'none'. `norm` is the name given (or a
# prefix of it, any case), or the code validate_norm() makes of it.
norm_arg_id <- function (norm) {
  if (is.numeric(norm) && length(norm) == 1 && !is.na(norm))
    norm <- NORM_NAMES[[norm + 1L]]
  if (!is.character(norm) || length(norm) != 1 || is.na(norm)) return (NULL)
  id <- NORM_NAMES[pmatch(tolower(norm), NORM_NAMES)]
  if (is.na(id)) id <- tolower(norm)
  if (!identical(id, 'none')) id
}


# `v` (a string) matched to `choices`: exactly, or by a unique prefix,
# ignoring case.
long_choice <- function (v, arg, choices) {
  if (is.character(v) && length(v) == 1 && !is.na(v) && nzchar(v)) {
    needle <- tolower(v)
    hit    <- if (needle %in% choices) needle else choices[startsWith(choices, needle)]
    if (length(hit) == 1) return (hit)
  }
  stop_input('`', arg, '` must be one of ', paste0("'", choices, "'", collapse = ', '), '.', arg = arg)
}


# `data` checked and matched to the n samples (named `labels`): list(data,
# idx), or NULLs.
long_data <- function (data, labels, n, ref) {
  if (is.null(data)) return (list(data = NULL, idx = NULL))
  if (!is.data.frame(data) && !is.matrix(data))
    stop_input('`data` must be a data.frame.', arg = 'data')
  data <- as.data.frame(data, stringsAsFactors = FALSE)
  rn   <- if (.row_names_info(data) > 0) rownames(data) else NULL
  list(data = data, idx = match_rows(labels, n, rn, nrow(data), ref = ref))
}


# One per-sample variable (`subjects`, `states`, `groups`) of the samples
# in `inp` (from long_x() or long_data()): list(val, col (its column name
# in `data`, or NULL)). No NAs.
long_var <- function (v, arg, inp) {

  if (is.null(v))
    stop_input('`', arg, '` is required: one value per sample, or a column name of `data`.', arg = arg)

  val <- per_sample(v, arg, inp$data, inp$idx, inp$labels, inp$n, ref = inp$ref)
  col <- if (!is.null(inp$data) && is.character(v) && length(v) == 1 && v %in% names(inp$data)) v

  # An exception to ?mieco_missing: a sample is compared with its subject's
  # other samples, so none is left out.
  if (anyNA(val)) {
    bad <- if (is.null(inp$labels)) which(is.na(val)) else inp$labels[is.na(val)]
    stop_input(
      if (is.null(col)) paste0('Missing values (NA) in `', arg, '`')
      else paste0('Missing values (NA) in `data` column ', name_list(col)),
      ' for ', length(bad), ' sample', if (length(bad) > 1) 's', ': ', name_list(bad),
      '. A longitudinal method pairs each sample with its subject\'s other ',
      'samples, so it doesn\'t leave samples out: remove them from the input ',
      'first, or fill in the values.',
      arg = if (is.null(col)) arg else 'data', samples = bad, columns = if (is.null(col)) arg else col,
      class = 'mieco_na_error' )
  }

  list(val = val, col = col)
}


# `subjects` and `states` of the samples in `inp`: list(subjects, states,
# states_col). With `subjects_ok`, `subjects` may be NULL.
long_meta <- function (inp, subjects, states, no_subjects, no_states, subjects_ok = FALSE) {

  if (no_states) states <- NULL
  if (no_subjects && !subjects_ok) subjects <- NULL

  if (is.character(subjects) && is.character(states) && length(subjects) == 1 &&
      length(states) == 1 && identical(subjects, states))
    stop_input('`subjects` and `states` must be different columns.', arg = 'subjects')

  sv <- if (!is.null(subjects) || !subjects_ok) long_var(subjects, 'subjects', inp)
  tv <- long_var(states, 'states', inp)

  st <- tv$val
  if (!is.numeric(st) || is.factor(st))
    stop_input('`states` must be numeric, such as days or visit numbers.', arg = 'states')
  if (!all(is.finite(st)))
    stop_input('`states` must be finite numbers.', arg = 'states')
  st <- as.double(st)

  if (length(unique(st)) < 2)
    stop_input('`states` must have at least two distinct values (every sample has ',
         format(st[[1]]), ').', arg = 'states')

  list(subjects = sv$val, states = st, states_col = tv$col)
}


# The distinct subjects, in order: a factor's levels (those used), or sorted.
long_levels <- function (v) {
  if (is.factor(v)) return (levels(droplevels(v)))
  as.character(sort(unique(v), method = 'radix'))
}


#------------------------------------------------------------------------------
# volatility()'s numbers for each column of `ys` (samples x variables):
# each group at each state (`grp` a factor, `st` numeric), the mean of the
# non-NA values (in sample order), their number, and Vega's bootstrap
# interval; and over all samples the mean, SD (n - 1; 0 for one value) and
# the limits at 2 and 3 SDs.
#
# Cells are the (group, state) pairs that have samples, in group then state
# order, the same for every variable; cell k (0-based) of variable j draws
# from PCG stream base + (j - 1) * cells + k, base = stream_hi * 2^32
# (volatility(): 0).
#
# Returns list(means: data frame of variable (column index), group, state,
# mean, lower, upper, n; global: a matrix, one row per variable).
#------------------------------------------------------------------------------
long_vol_cells <- function (ys, st, grp, n_bootstraps, seed, alpha, stream_hi = NULL) {

  n     <- nrow(ys)
  st_u  <- sort(unique(st))
  cell  <- (as.integer(grp) - 1L) * length(st_u) + match(st, st_u)
  cells <- sort(unique(cell))
  nc    <- length(cells)
  o     <- order(cell, seq_len(n), method = 'radix')
  co    <- match(cell[o], cells)
  gi    <- (cells - 1L) %/% length(st_u) + 1L
  si    <- (cells - 1L) %%  length(st_u) + 1L

  vals <- vector('list', ncol(ys))
  cnt  <- vector('list', ncol(ys))
  for (j in seq_len(ncol(ys))) {
    y  <- ys[o, j]
    ok <- !is.na(y)
    vals[[j]] <- as.double(y[ok])
    cnt[[j]]  <- tabulate(co[ok], nc)
  }
  cnt  <- unlist(cnt)
  vals <- unlist(vals)
  pos  <- c(0L, cumsum(cnt))

  mean_v <- vapply(seq_along(cnt), function (k) {
    if (cnt[[k]] == 0) NA_real_ else core_sum(vals[seq_len(cnt[[k]]) + pos[[k]]]) / cnt[[k]]
  }, numeric(1))

  args <- c(n_bootstraps, seed, stream_hi)
  ci <- .Call(C_volatility_ci, vals, as.integer(pos), as.integer(args), alpha)

  means <- data.frame(
    variable = rep(seq_len(ncol(ys)), each = nc),
    group    = factor(levels(grp)[gi], levels = levels(grp))[rep(seq_len(nc), ncol(ys))],
    state    = rep(st_u[si], ncol(ys)),
    mean     = mean_v,
    lower    = ci[1, ],
    upper    = ci[2, ],
    n        = cnt )

  global <- t(vapply(seq_len(ncol(ys)), function (j) {
    yy <- ys[, j]
    yy <- as.double(yy[!is.na(yy)])
    gm <- if (length(yy)) core_sum(yy) / length(yy) else NA_real_
    gs <- if (length(yy) > 1) sqrt(core_sum((yy - gm)^2) / (length(yy) - 1)) else if (length(yy)) 0 else NA_real_
    c(mean = gm, sd = gs,
      lower_3sd = gm - 3 * gs, lower_2sd = gm - 2 * gs,
      upper_2sd = gm + 2 * gs, upper_3sd = gm + 3 * gs )
  }, numeric(6)))

  list(means = means, global = global)
}


# `v` as a factor, in long_levels()'s order.
long_factor <- function (v) {
  factor(as.character(v), levels = long_levels(v))
}
