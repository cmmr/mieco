# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Composition Barplot
#'
#' Stacked bars of relative abundance, one per sample, drawn so that they
#' can be read: the samples ordered by their compositions (neighbouring bars
#' are similar), the most abundant features on the common baseline, and,
#' with `feature_groups`, one hue per higher-level group (such as a phylum)
#' with shades for its most abundant members (microshades' idea; Dahl et al.
#' 2022). An optional heatmap of centred log ratios below the bars gives
#' every drawn feature its own aligned row.
#'
#' The bars show **proportions only**: each sample closed to 1. They are not
#' a compositional analysis, and they say nothing about how much of anything
#' a sample held. For absolute loads, scale the counts with [qmp_scale()]
#' and draw them with [graphics::barplot()]; for compositional readings of
#' the same samples, see the heatmap (`heatmap = TRUE`), [aitchison()]
#' distances with [pcoa()], the covariance biplot of [pca()] with `norm =
#' "clr"` (`plot(..., scaling = "covariance")`), [plot_ternary()] for three
#' parts at a time, and [variation_array()].
#'
#' @inheritParams documentation
#'
#' @param counts  A count table (samples \eqn{\times} features), or
#'        proportions; see **Input Types**. Samples whose counts are all
#'        zero are left out, with a warning.
#'
#' @param groups  Draws the samples in panels, one per group, separated by
#'        a gap and labelled beneath: the name of a column of `data`, or a
#'        vector with one value per sample (matched by name when both are
#'        named, as for [permanova()]). Every distinct value is a group, in
#'        the order of a factor's levels or else sorted; `NA` is a group of
#'        its own. Samples are never averaged. Default: `NULL`, no panels.
#'
#' @param data  A data frame of sample metadata, with one row per sample, when
#'        `groups` names one of its columns.
#'        Samples with a missing group (`NA`) are drawn as a group of their
#'        own: see [mieco_missing].
#'
#' @param feature_groups  Each feature's higher-level group, such as its
#'        phylum: a vector with one value per feature, matched to the
#'        features by name when its values are named by every feature of
#'        `counts`, else by position. `NA` is the group `"Unassigned"`. Or, when `counts` is a phyloseq, rbiom,
#'        (Tree)SummarizedExperiment or moxi object with a taxonomy, the name
#'        of one of its ranks, such as `"Phylum"` (ignoring case).
#'        Default: `NULL`, no grouping.
#'
#' @param n_features  How many features to draw: without `feature_groups`,
#'        the `n_features` with the largest mean proportion (default `12`);
#'        with them, the `n_features` most abundant members of each drawn
#'        group (default `4`, microshades' maximum). A whole number of at
#'        least 1, or `Inf` for all.
#'
#' @param n_feature_groups  With `feature_groups`, how many groups to draw
#'        in colour: those with the largest mean proportion. The others are
#'        pooled as `"Other"`. A whole number of at least 1, or `Inf`.
#'        Default: `5`.
#'
#' @param clust  How to order the samples (within each group, with
#'        `groups`), from their [aitchison()] distances: `"pcoa"` (the
#'        default) along the first axis of [pcoa()], which is the first
#'        principal component of their centred log ratios; one of
#'        [stats::hclust()]'s linkage methods (`"average"`, `"complete"`,
#'        `"single"`, `"ward.D"`, `"ward.D2"`, `"mcquitty"`, `"median"` or
#'        `"centroid"`) for its leaf order; or `"none"`, `FALSE` or `NULL`
#'        for their input order. The same values as [beta_div()]'s `clust`.
#'        (Ties: [mieco_clustering].)
#'
#' @param heatmap  Also draw, below the bars, a heatmap of the drawn
#'        features' centred log ratios (see Details). Default: `FALSE`.
#'
#' @param pseudocount  Added to every count before taking logs, for the
#'        ordering and the heatmap only: the bars show the proportions
#'        themselves. `"auto"` (the default) adds nothing when `counts` has no zeros, else
#'        half the smallest value above zero, to two significant digits (0.5
#'        for counts), and says so (see [mieco_conditions]); `NULL` is the
#'        same.
#'
#' @param legend  Where to draw the legend, outside the plot: `"right"` (the
#'        default), `"bottom"`, or `NULL` (or `FALSE`) for none.
#'
#' @param col  Colours to replace the defaults: one per drawn segment, in
#'        stack order (bottom to top), or named by segment (see Value) to
#'        replace only those.
#'
#' @param split  Draws a panel per level of a column of `data` (each body site,
#'        say), with one legend: its name, or one value per sample, as
#'        `groups`, which can then arrange the bars within each panel. The
#'        features, their colours and the order of the samples are chosen
#'        once, from the samples of every level, so that the panels can be
#'        compared. Samples with a missing value (`NA`) in it are left out.
#'        `NULL` (the default) for one plot. See [mieco_split]. Not with
#'        `heatmap = TRUE`, which divides the page itself.
#'
#' @param ...  Passed on to [graphics::barplot()], such as `ylab` or
#'        `cex.names`. `main` replaces the title (by default, such as
#'        "Composition of 49 Samples by site": the number of samples drawn,
#'        and `groups` when it names a column of `data`); `sub` adds a
#'        subtitle under it, and `caption` replaces the caption under the
#'        plot (`caption = ""` drops it). With `split`, also which levels to
#'        draw (`panels`), how many at most (`max_panels`) and which axes they
#'        share (`shared_axes`: `"y"`, the default, or `"both"` for bars of one
#'        width): see "Plots" in [mieco_split].
#'
#' @details
#' **Which features.** Each sample's counts are divided by their sum, and
#' the features are ranked by their mean proportion over the samples (ties
#' in their order in `counts`).
#'
#' * Without `feature_groups`: the `n_features` most abundant features are
#'   drawn, and the rest summed into `"Other"`.
#' * With `feature_groups`: the `n_feature_groups` groups with the largest
#'   mean proportion (the sum of their members') are drawn; within each,
#'   its `n_features` most abundant members, and the rest of the group as
#'   `"Other <group>"`. The remaining groups are pooled as `"Other"`.
#'   microshades ranks by the sum over samples instead, which ranks the
#'   same.
#'
#' Features whose proportion is zero in every sample are never drawn, and
#' segments that would hold nothing are left out.
#'
#' **Stack order**, from the bottom: the drawn groups from most to least
#' abundant, within each its members from most to least abundant and then
#' `"Other <group>"`; `"Other"` on top. Without groups, the features from
#' most to least abundant, then `"Other"`. The legend lists the segments
#' from the top down in this order (the most abundant first), each group's
#' under its name in bold.
#'
#' **Colours.** Group \eqn{g} of the \eqn{G} drawn has hue \eqn{h_g = 15 +
#' 360 (g - 1) / G}; its \eqn{k} drawn members are shaded
#' `hcl(h_g, c = 55, l = seq(35, 80, length.out = k + 1))`, darkest for
#' the most abundant, and its `"Other <group>"` takes the lightest. Without
#' groups, the features take the Okabe-Ito palette
#' (see [mieco_plots]). `"Other"` is `"grey80"`. These follow microshades' scheme (one
#' hue per group, shades from dark to light, the group's "Other" lightest),
#' re-derived in HCL rather than copied. Distinct hues with a luminance ramp
#' are reasonably robust to colour-vision deficiencies; for strict needs,
#' give `col`.
#'
#' **Sample order.** By `clust`, from the samples' [aitchison()] distances
#' (with `pseudocount`), as [beta_div()] orders them (`clust = "pcoa"` is
#' `order(pcoa(aitchison(counts))[, 1])`). With `groups`, the samples are
#' then sorted by group, keeping that order within each group. The
#' caption, under the plot, says how the samples are ordered, and how much
#' of the total `"Other"` holds (its mean proportion over the samples).
#'
#' **Heatmap.** With `heatmap = TRUE`, the drawn features' centred log
#' ratios: each sample's clr (\eqn{\log(x + c)} minus the sample's mean of
#' those logs over **every** feature, with \eqn{c} the pseudocount), minus
#' the feature's mean clr over the drawn samples. Red is above the
#' feature's average, blue below, on a scale symmetric about 0. Rows are in
#' the legend's order and columns line up with the bars. This is the
#' compositional (CoDa-consistent) reading of the same samples: a
#' feature's row compares it with the sample's geometric mean, which does
#' not depend on how the bars close each sample to 1.
#'
#' Up to 60 samples are labelled with their names, as large as the bars'
#' spacing allows; more samples, or bars too narrow for names that can be
#' read, are drawn without names (and above 60, with no space between bars,
#' except between groups). The groups' names are fitted to their groups'
#' widths: level, wrapped onto two lines, or turned 45 or 90 degrees.
#'
#' @section Why stacked bars mislead, and what this one does:
#' No peer-reviewed paper critiques microbiome stacked bars on their own:
#' the critiques below come from the motivations of tool papers, and from
#' tutorials and forum threads.
#'
#' | Critique (source) | How this plot answers it |
#' |:------------------|:-------------------------|
#' | Segments' lengths are hard to compare across bars (Peeters et al. 2024) | Samples are ordered by their compositions, so neighbouring bars are similar and gradients read as gradients; the most abundant feature sits on the common baseline; `heatmap = TRUE` gives every feature its own aligned row |
#' | "Other" hides rare taxa, and many taxa make colour hard (Dahl et al. 2022; Peeters et al. 2024) | Hierarchical shading: one hue per group, shades for its top members, the group's own "Other" lightest; the subtitle says how much "Other" holds |
#' | Averaging samples into one bar per group distorts (tutorials and forum threads, not peer reviewed) | Never averaged: one bar per sample, and groups are panels |
#' | Closure hides absolute load (Gloor et al. 2017) | The bars are proportions only; for loads, use [qmp_scale()] and a plain [graphics::barplot()] |
#' | Stacked bars ignore phylogeny and differential abundance (Cuisiniere & Santos 2024) | Out of scope: see [ord_plots] and the plots of [da_test()]'s results |
#'
#' @return Invisibly, a list of what was drawn:
#'
#' * `proportions`: a matrix of the segments (rows, in stack order from the
#'   bottom, named by feature, `"Other <group>"` or `"Other"`) by the drawn
#'   samples (columns, in their drawn order). Each column sums to 1.
#' * `col`: the segments' colours, named by segment.
#' * `order`: the drawn samples' positions in `counts`, in their drawn
#'   order.
#' * `x`: the bars' positions on the x axis, as [graphics::barplot()]
#'   returns them.
#' * `table`: the same as a data frame, a row per drawn sample and segment:
#'   `sample`, `group` (with `groups`), `feature` (the segment) and
#'   `proportion`; with `split`, after the split column.
#' * `level` and `split` (with `split`): each drawn sample's level, a factor,
#'   and what was split (`by`, `levels` and `samples`, as in [mieco_split]).
#'   The samples are in the order of the levels, and `x` is within each
#'   one's panel (`NA` for a level that wasn't drawn).
#' * `clr`: with `heatmap = TRUE`, the heatmap's values (drawn features by
#'   drawn samples).
#'
#' @references
#' `r mieco_refs('dahl2022', 'peeters2024', 'cuisiniere2024', 'gloor2017')`
#'
#' @seealso [plot_abundance()], [plot_ternary()], [aitchison()], [pcoa()],
#'   [normalize()], [qmp_scale()], [mieco_plots]
#'
#' @export
#' @examples
#'     # Four body sites (ex_counts has samples in rows).
#'     plot_composition(ex_counts)
#'
#'     # A larger table: 30 samples along a gradient, 40 features in 5 phyla.
#'     n <- 30; p <- 40
#'     grad   <- seq(0, 1, length.out = n)
#'     counts <- round(outer(1 - grad, 2^(-(1:p) / 6)) * 400 +
#'                     outer(grad, 2^(-(p:1) / 6)) * 400)
#'     dimnames(counts) <- list(paste0('S', 1:n), paste0('Genus', 1:p))
#'     counts <- counts[order((1:n * 7) %% n), ]   # shuffled
#'     phylum <- rep(c('Firmicutes', 'Bacteroidota', 'Proteobacteria',
#'                     'Actinobacteriota', 'Verrucomicrobiota'), each = 8)
#'
#'     plot_composition(counts, feature_groups = phylum, n_feature_groups = 3)
#'
#'     # With panels by group, and the clr heatmap below.
#'     site <- ifelse(as.integer(sub('S', '', rownames(counts))) <= n / 2, 'A', 'B')
#'     res  <- plot_composition(counts, groups = site, heatmap = TRUE, n_features = 8)
#'     res$proportions[, 1:4]
plot_composition <- function (
    counts, groups = NULL, data = NULL, feature_groups = NULL,
    n_features = NULL, n_feature_groups = 5L, clust = 'pcoa',
    heatmap = FALSE, margin = 1L, pseudocount = 'auto',
    legend = 'right', col = NULL, split = NULL, cpus = n_cpus(), ... ) {
  native_fn('plot_composition')
}
