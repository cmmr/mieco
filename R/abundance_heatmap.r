# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Abundance Heatmap
#'
#' A heatmap of the most abundant features (rows) across samples (columns),
#' coloured by relative abundance on a log scale, with the samples clustered
#' by their community distances (Bray-Curtis by default, or any distance
#' matrix such as UniFrac through `dm`), the features clustered by their
#' drawn values, and colour bars for sample metadata above the columns: the
#' second most common microbiome figure, after stacked bars.
#'
#' [plot_heatmap()] given a table of counts (not a `dist` or a square
#' symmetric matrix, which it draws as distances) calls `plot_abundance()`
#' with it, and the other arguments.
#'
#' @inheritParams documentation
#'
#' @param counts  A count table (samples \eqn{\times} features), or
#'        proportions; see **Input Types**. Samples whose counts are all
#'        zero are left out, with a warning.
#'
#' @param groups  Sorts the samples into panels, one per group, separated by
#'        a gap and labelled beneath, and draws the groups as the top
#'        annotation bar: the name of a column of `data`, or a vector with
#'        one value per sample (matched by name when both are named, as for
#'        [permanova()]). Every distinct value is a group, in the order of a
#'        factor's levels or else sorted; `NA` is a group of its own. With
#'        `group_means = TRUE`, one column per group instead. Default:
#'        `NULL`, no panels.
#'
#' @param data  A data frame of sample metadata, with one row per sample,
#'        when `groups` or `annotations` names its columns.
#'        Samples with a missing group (`NA`) are drawn as a group of their
#'        own: see [mieco_missing].
#'
#' @param annotations  Colour bars above the columns, one per variable: the
#'        names of columns of `data`, or a data frame with one row per
#'        sample (matched by row name when both have names, else in order).
#'        Factor, character and logical columns take one colour per value;
#'        numeric ones a `"Viridis"` gradient. With `group_means = TRUE`,
#'        each must have one value per group. Default: `NULL`.
#'
#' @param feature_groups  Each feature's higher-level group, such as its
#'        phylum, drawn as a colour bar left of the rows: a vector with one
#'        value per feature, matched to the features by name when its values
#'        are named by every feature of `counts`, else by position. `NA` is
#'        the group `"Unassigned"`. Or, when `counts` is a phyloseq, rbiom,
#'        (Tree)SummarizedExperiment or moxi object with a taxonomy, the name
#'        of one of its ranks, such as `"Phylum"` (ignoring case).
#'        Default: `NULL`.
#'
#' @param n_features  How many features to draw: the `n_features` ranked
#'        highest by `rank` (a whole number of at least 1, or `Inf` or
#'        `TRUE` for all), or a character vector of feature names to draw
#'        those. Default: `30`.
#'
#' @param rank  How the features are ranked, on each sample's proportions
#'        over the drawn samples: `"mean"` (the default), `"median"` or
#'        `"max"` relative abundance, or `"prevalence"` (the fraction of
#'        samples where it is present; ties broken by the mean). Ties go to
#'        the feature first in `counts`.
#'
#' @param metric  The [beta_div()] metric whose distances order the samples,
#'        computed over **all** features. Default: `"bray"` (Bray-Curtis).
#'        Ignored when `dm` is given. A metric that needs a `tree` needs
#'        `dm` instead.
#'
#' @param dm  Optional distances between the samples that order them, such
#'        as `unweighted_unifrac(counts, tree)`: any `dist`, matched to the
#'        samples by its labels when both have names, else by position.
#'        Default: `NULL`, from `metric`.
#'
#' @param clust  How to order the samples (within each group, with
#'        `groups`) and the features: one of [stats::hclust()]'s linkage
#'        methods (`"average"`, the default, `"complete"`, `"single"`,
#'        `"ward.D"`, `"ward.D2"`, `"mcquitty"`, `"median"` or
#'        `"centroid"`) for its leaf order; `"pcoa"` along the first axis of
#'        [pcoa()]; or `"none"`, `FALSE` or `NULL` to keep the samples'
#'        input order and the features' rank order. The same values as
#'        [beta_div()]'s `clust`.
#'
#' @param norm  What the colours show: `"percent"` (the default), each
#'        sample's relative abundances in percent; or `"clr"`, the centred
#'        log ratios of [plot_composition()]'s heatmap.
#'
#' @param col_scale  How percentages map to colours: `"log"` (the default,
#'        log10), `"sqrt"` or `"linear"`. Only for `norm = "percent"`.
#'
#' @param dendrogram  Draw the trees of the clustered axes (when `clust` is
#'        a linkage method). The samples' tree is not drawn when `groups`
#'        splits them into panels. Default: `TRUE`.
#'
#' @param group_means  With `groups`, draw one column per group, the mean
#'        of its samples' values (ampvis2's `group_by`), in the groups'
#'        order, instead of one column per sample. Default: `FALSE`.
#'
#' @param cell_values  Print each cell's value in it (ampvis2's
#'        `plot_values`), to 2 significant digits. Default: `FALSE`.
#'
#' @param other  Add a row `"Other"` at the bottom: the total of the
#'        features not drawn (ampvis2's `showRemainingTaxa`). Only for
#'        `norm = "percent"`; left out when the other features are all zero.
#'        Default: `FALSE`.
#'
#' @param pseudocount  Added to every count before taking logs: for
#'        `norm = "clr"`, and for a log-ratio `metric` such as
#'        `"aitchison"`. `"auto"` (the default) adds nothing when `counts` has no zeros, else
#'        half the smallest value above zero, to two significant digits (0.5
#'        for counts), and says so (see [mieco_conditions]); `NULL` is the
#'        same.
#'
#' @param legend  Where to draw the annotation bars' legends: `"right"` (the
#'        default), `"bottom"`, or `NULL` (or `FALSE`) for none. The colour
#'        key is always on the right.
#'
#' @param col  The colour scale, from the smallest value to the largest:
#'        a gradient's name ([list_gradients()], such as `"roma"`; `"-roma"` reverses it) or colours.
#'        Default: [grDevices::hcl.colors()]'s `"YlOrRd"` palette (light for
#'        low, dark for high) for percentages, and its `"Blue-Red 3"`
#'        palette, symmetric about 0, for `norm = "clr"`.
#'
#' @param key  Draw the colour key on the right. Default: `TRUE`.
#'
#' @param split  Draws a block of columns per level of a column of `data`
#'        (each body site, say), named beneath it: its name, or one value per
#'        sample, as `groups`, which then orders and colours the samples
#'        within each block. The features, named once, and the colours are
#'        those of all the levels. Without `groups`, it is the same figure as
#'        `groups = `, without a coloured bar for the blocks, and leaves out
#'        the samples that have no value (`NA`), which `groups` draws in a
#'        block of their own. With `group_means`, the groups' means within
#'        each level, or without `groups`, the levels' means. `NULL` (the
#'        default) for no blocks. See [mieco_split].
#'
#' @param ...  Passed on to [graphics::image()], such as `useRaster`. `main`
#'        replaces the title (by default, such as "Top 20 Features in 49
#'        Samples by site": the features drawn, the samples with counts,
#'        and `groups` when it names a column of `data`); `sub` adds a
#'        subtitle under it, and `caption` replaces the caption under the
#'        plot (`caption = ""` drops it); `zlim`, two values in the
#'        units drawn (percent, or clr), sets the colour scale's range:
#'        values outside it take the end colours (with `col_scale = "log"`,
#'        values below `zlim[1]` take the lowest colour, as ampvis2's
#'        `min_abundance`). With `split`, also which levels to draw (`panels`)
#'        and how many at most (`max_panels`): see "Plots" in [mieco_split].
#'
#' @details
#' **Which features.** Each sample's counts are divided by their sum, and
#' the features are ranked by `rank` over the drawn samples (whatever
#' `norm`). Features whose proportion is zero in every sample are never
#' drawn unless named in `n_features`.
#'
#' **What is drawn.** With `norm = "percent"`, each sample's relative
#' abundance in percent. On the log scale (`col_scale = "log"`), zeros have
#' no colour: they are left blank (white), and the key shows them as a
#' separate `"0"` box under the scale, which runs from the smallest non-zero
#' value drawn, rounded down to a power of 10, to the largest. A log scale
#' spreads out small differences among rare features and shrinks large ones
#' among abundant features; `"sqrt"` and `"linear"` do less of that.
#'
#' With `norm = "clr"`, the drawn features' centred log ratios: each
#' sample's clr (\eqn{\log(x + c)} minus the sample's mean of those logs
#' over **every** feature, with \eqn{c} the pseudocount), minus the
#' feature's mean clr over the drawn samples: exactly
#' [plot_composition()]'s heatmap. Red is above the feature's average,
#' blue below. Relative abundances are compositional (each sample is closed
#' to 100%), so a feature can look more abundant only because others
#' dropped; the clr compares each feature with the sample's geometric mean
#' instead, which closure doesn't change. The covariance biplot of [pca()]
#' with `norm = "clr"` is the other compositional reading of a table.
#'
#' **Order of the samples.** By `clust`, from the distances `dm` or else
#' `beta_div(counts, metric)` over all features (the community distances
#' that [permanova()] tests): the same order as
#' `plot(beta_div(counts, metric, clust = clust))`. With `groups`, the
#' samples are then sorted by group, keeping that order within each group.
#' With `group_means = TRUE`, the columns are the groups, in their order.
#'
#' **Order of the features.** By `clust`, on the Euclidean distances between
#' the features' drawn rows (log10 percentages with zeros at the bottom of
#' the scale, square roots, percentages, or centred log ratios), or with
#' `"pcoa"` along their first principal component. `"none"` keeps the
#' `rank` order, the highest at the top. The `"Other"` row is always last.
#' Neither tree is reordered after clustering, so its leaves are in
#' [stats::hclust()]'s order, but for ties (see [mieco_clustering]). Fewer than 3 samples or features keep their
#' order.
#'
#' Up to 60 sample columns are labelled with their names, as large as the
#' columns' width allows; more samples, or columns too narrow for names
#' that can be read, are drawn without names. The groups' names are fitted
#' to their groups' widths: level, wrapped onto two lines, or turned 45 or
#' 90 degrees. The caption, under the plot, says how the features were
#' chosen and how the samples were ordered.
#'
#' @section Differences from pheatmap, phyloseq, ampvis2 and others:
#' * pheatmap and ComplexHeatmap cluster both axes by complete linkage on
#'   Euclidean distances of the values shown, and ComplexHeatmap then
#'   reorders each tree by the rows' and columns' means; [stats::heatmap()]
#'   also reorders by means, and scales the rows by default. Here the
#'   samples are clustered by average linkage on their community distances
#'   over all features, and the trees are not reordered. Give `dm =
#'   dist(...)` and `clust = "complete"` for pheatmap's sample order.
#' * phyloseq's `plot_heatmap()` orders both axes by an NMDS of Bray-Curtis
#'   distances and colours on a log-4 scale with zeros in black.
#' * ampvis2's `amp_heatmap()` shows the top 10 features by mean, on a log10
#'   scale floored at 0.1% (here `zlim = c(0.1, 100)`), and averages groups
#'   (here `group_means = TRUE`); its values are printed by default (here
#'   `cell_values = TRUE`).
#' * microViz's `comp_heatmap()` orders by optimal leaf ordering of Ward's
#'   clustering.
#' * QIIME 2's `feature-table heatmap` colours \eqn{\log_{10}(count + 1)} of
#'   raw counts, and seaborn (which it uses) and SciPy order the leaves of
#'   tied merges differently from R's [stats::hclust()].
#'
#' @return Invisibly, a list of what was drawn:
#'
#' * `values`: the drawn values, features (and `"Other"`) by sample columns
#'   (or groups, with `group_means = TRUE`), in their drawn order: percent,
#'   or centred clr. Gaps are not included.
#' * `features`: the drawn features' names, from the top.
#' * `samples`: the drawn samples' positions in `counts` (counting those
#'   left out), in their drawn order.
#' * `breaks`: the colour scale's breaks, in the units mapped to colours:
#'   log10 percent for `col_scale = "log"`, the square root of percent for
#'   `"sqrt"`, percent for `"linear"`, or clr.
#' * `col`: the colours between the `breaks`.
#' * `hclust_samples`, `hclust_features`: the [stats::hclust()] trees that
#'   ordered the samples and the features, or `NULL`.
#' * `level` and `split` (with `split`): each drawn sample's level, a factor,
#'   and what was split (`by`, `levels` and `samples`, as in [mieco_split]).
#'
#' @references
#' `r mieco_refs('andersen2018', 'gu2016', 'mcmurdie2013', 'rajaram2010')`
#'
#' @seealso [plot_composition()], [beta_div()], [dist_plots], [mieco_plots]
#'
#' @export
#' @examples
#'     # Four body sites (ex_counts has samples in rows).
#'     plot_abundance(ex_counts)
#'
#'     # A larger table: 30 samples along a gradient, 40 features.
#'     n <- 30; p <- 40
#'     grad   <- seq(0, 1, length.out = n)
#'     counts <- round(outer(1 - grad, 2^(-(1:p) / 6)) * 400 +
#'                     outer(grad, 2^(-(p:1) / 6)) * 400)
#'     dimnames(counts) <- list(paste0('S', 1:n), paste0('Genus', 1:p))
#'     counts <- counts[order((1:n * 7) %% n), ]   # shuffled
#'     meta <- data.frame(
#'       row.names = rownames(counts),
#'       site      = ifelse(as.integer(sub('S', '', rownames(counts))) <= 15, 'A', 'B'),
#'       pH        = round(5 + 3 * grad[as.integer(sub('S', '', rownames(counts)))], 1) )
#'     phylum <- rep(c('Firmicutes', 'Bacteroidota', 'Proteobacteria',
#'                     'Actinobacteriota'), each = 10)
#'
#'     plot_abundance(counts, annotations = 'pH', data = meta,
#'                       feature_groups = phylum, n_features = 20)
#'
#'     # Panels by group, and group means with their values.
#'     plot_abundance(counts, groups = 'site', data = meta, n_features = 15)
#'     plot_abundance(counts, groups = 'site', data = meta, n_features = 15,
#'                       group_means = TRUE, cell_values = TRUE, other = TRUE)
#'
#'     # Samples ordered by UniFrac distances; the compositional reading.
#'     plot_abundance(ex_counts, dm = unweighted_unifrac(ex_counts, ex_tree))
#'     res <- plot_abundance(ex_counts, norm = 'clr')
#'     round(res$values, 2)
plot_abundance <- function (
    counts, groups = NULL, data = NULL, annotations = NULL,
    feature_groups = NULL, n_features = 30, rank = 'mean',
    metric = 'bray', dm = NULL, clust = 'average', norm = 'percent',
    col_scale = 'log', dendrogram = TRUE, group_means = FALSE,
    cell_values = FALSE, other = FALSE, margin = 1L, pseudocount = 'auto',
    legend = 'right', col = NULL, key = TRUE, split = NULL, cpus = n_cpus(), ... ) {
  native_fn('plot_abundance')
}
