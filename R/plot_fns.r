# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# Generated once from the table of plots; edit by hand from here on.


#' mieco's Plots
#'
#' One function per kind of figure. Each draws every mieco result that has
#' such a figure, with that result's own title, labels, legend and
#' overlays: [plot_scatter()] of an ordination is the ordination plot, with
#' its axes' shares of variance, loadings and centroids. A result lists its
#' plots in `attr(x, ".mieco")$plots` (see [mieco]), and `plot(x)` calls
#' the first (see [plot.mieco()]). The functions use only base graphics,
#' and draw only what the result holds.
#'
#' Some also draw plain data of the right shape: [plot_heatmap()] a `dist`,
#' a square symmetric matrix, or a table of counts; [plot_scatter()] a
#' numeric matrix with a row per sample and two or more columns; and
#' [plot_volcano()] and [plot_rank()] a data frame with a row per feature
#' and the columns `feature`, `effect` and `p_value` (see [da_table()]).
#' The other plots need what only a mieco result holds, and say so when
#' given anything else.
#'
#' | Function | Draws | For |
#' | :------- | :---- | :-- |
#' | `plot_scatter()` | Points on two axes: samples, pairs of samples or features | ordinations ([ord_plots]), [diablo()], [procrustes_test()], [coinertia()]; alpha diversity tests against a number ([alpha_test_plots], [alpha_gam_plots]); [assoc_cohesion()], [assembly_processes()], [beta_partition()], [abundance_classes()], [core_features()], [decontam()], network roles ([network_plots]), [random_forest()] predictions, [distance_decay()] (pairs of samples, with the fitted curves) |
#' | `plot_heatmap()` | A grid of coloured cells | distance matrices ([dist_plots]); [cross_assoc()], [halla()] (the hallagram), [variation_array()], [zero_pattern()], [nodf()], [indicator_species()], [ancombc_pairwise()], [ancombc_dunnett()], [da_sensitivity()], a [random_forest()] confusion matrix, [icamp()] bins; a table of counts (as [plot_abundance()]) |
#' | `plot_bar()` | Bars: a value per feature, sample, group or type | [lefse()], [indicator_species()], [sourcetracker()], [feast()], [assembly_processes()], [icamp()], [mrpp()], [permdisp()], [mirkat()], [dbmem()], [random_forest()] importances, [varpart_hierarchical()], [diablo()] weights, community types ([types_plots]), [stochasticity_ratio()] |
#' | `plot_dotchart()` | A dot per feature, sample or term, in order | [ancom()], [fastancom()], [ancombc_global()], [ancombc_trend()], [simper()], [mpd_ses()], [mntd_ses()], [assoc_network_vulnerability()], [assoc_pairs()], [mantel_regression()], and tests of distances made with `split` ([permanova()], ...) |
#' | `plot_box()` | Boxes of the values in each group | alpha diversity tests ([alpha_test_plots], [alpha_gam_plots], [alpha_clme_plots]); [species_accumulation()], [first_differences()], [first_distances()], [dysbiosis_score()], community types ([types_plots]), [stochasticity_ratio()] bootstrap values |
#' | `plot_curve()` | Lines against depth, size, a setting or a step | [alpha_gam()] (fitted curves with bands, [alpha_gam_plots]), [rarefaction_curve()], [hill_extrapolation()], [species_accumulation()], [species_pool_accumulation()], [permanova_power()], [alpha_power()], [composition_power()], [core_features()], [assoc_network_robustness()], [assoc_rmt()] (tests of eigenvalue spacings against the cutoff), [bioenv()], [forward_select()], [da_sensitivity()], [spiec_easi_mb()], [spiec_easi_glasso()], [random_forest()], [splsda_tune()], [diablo_tune()], [rpca_joint()] (cross-validation error by iteration, [ord_plots]), [ctf()] (each subject's trajectory over the states, [ord_plots]), [titan()] (sums of z along the gradient), community types ([types_plots]), [core_occupancy()] (Bray-Curtis explained by the ranked features) |
#' | `plot_histogram()` | The distribution of a score | [decontam()], [decontam_not()], [assoc_rmt()] (eigenvalue spacings) |
#' | `plot_null()` | The permutation distribution of a statistic, with the observed value | permutation tests ([test_plots]); [coinertia()]'s RV test; [assoc_network_random()] (network properties in random networks) |
#' | `plot_volcano()` | Each feature's significance against its effect | differential abundance results ([da_plots]) |
#' | `plot_ma()` | Each feature's effect against its mean abundance | differential abundance results ([da_plots]) |
#' | `plot_effect()` | Each feature's effect against its standard error | differential abundance results ([da_plots]) |
#' | `plot_forest()` | Effects with their confidence intervals | differential abundance results ([da_plots]); alpha diversity tests ([alpha_test_plots], [alpha_gam_plots]); [titan()] change points ([titan_plots]) |
#' | `plot_rank()` | The features ranked by their effect, or by their loading on an axis | differential abundance results ([da_plots]); ordinations with loadings ([ord_plots]) |
#' | `plot_dispersion()` | Each feature's dispersion against its mean | [deseq2()], [edger()], [edger_lrt()], [edger_exact()] |
#' | `plot_voom()` | voom's mean-variance trend | [limma_voom()] |
#' | `plot_log_ratio()` | Log ratios by group, or against a variable | [log_ratio()], [balance()] |
#' | `plot_partition()` | The components of multiple-site beta diversity | [beta_partition_multi()] |
#' | `plot_detection()` | Prevalence at each detection limit | [core_features()] |
#' | `plot_groups()` | The core features' prevalence in each group | [core_features()] |
#' | `plot_venn()` | A Venn diagram, or with `layout = "proportional"` an Euler diagram whose areas are in proportion to the values | [shared_features()], [varpart()], [varpart_hierarchical()] |
#' | `plot_upset()` | An UpSet plot | [shared_features()] |
#' | `plot_neutral()` | Occurrence frequency against abundance, with the neutral fit | [neutral_model()] |
#' | `plot_binomial()` | The same, with the binomial fit | [neutral_model()] |
#' | `plot_breadth()` | Niche breadth against mean abundance | [niche_breadth()], [niche_breadth_test()] |
#' | `plot_occurrence()` | Occurrence against mean abundance, by class | [niche_breadth_test()], [abundance_classes()], [core_occupancy()] (the core, against a neutral model's fit) |
#' | `plot_signature()` | The selected features' coefficients, and the signature score | [coda_lasso()], [coda_lasso_pairwise()], [elastic_net()] |
#' | `plot_path()` | The coefficients along the penalty path | [coda_lasso()], [coda_lasso_pairwise()], [elastic_net()] |
#' | `plot_cv()` | The cross-validated error along the penalty path | [coda_lasso()], [coda_lasso_pairwise()], [elastic_net()] |
#' | `plot_roc()` | ROC curves | [random_forest()] |
#' | `plot_pr()` | Precision-recall curves | [random_forest()], [coda_lasso()], [coda_lasso_pairwise()], [elastic_net()] (binary `y`, cross-validated) |
#' | `plot_network()` | A network on a circular layout | [assoc_network()], [assoc_network_compare()], [assoc_network_diff()] |
#' | `plot_envfit()` | Fitted variables as arrows and centroids, alone or over an ordination | [envfit()] |
#' | `plot_contour()` | Contours of a fitted surface, alone or over an ordination | [ord_surface()] ([ord_surface_plots]) |
#' | `plot_correlogram()` | The Mantel statistic by distance class | [mantel_correlogram()], [phylo_signal()] |
#' | `plot_map()` | Moran's eigenvector maps over the samples' coordinates | [dbmem()] |
#' | `plot_prc()` | Principal response curves | [principal_response_curves()] |
#' | `plot_shrinkage()` | How far each batch effect was shrunk | [batch_correct()] and its methods |
#' | `plot_means()` | Batch means before and after correction | [batch_correct()] and its methods |
#' | `plot_volatility()` | A volatility control chart | [volatility()], [feature_volatility()] |
#' | `plot_diablo()` | The blocks' components against each other | [diablo()] |
#' | `plot_variables()` | The selected features' correlations with the components | [diablo()] |
#' | `plot_circos()` | The links between blocks | [diablo()] |
#'
#' These have pages of their own: [plot_tree()] (a tree, or a [lefse()]
#' result on its taxonomy), and the plots of a table of counts,
#' [plot_abundance()], [plot_composition()], [plot_frequency()] and
#' [plot_ternary()].
#'
#' @section Split results:
#' A result made with `split` (one analysis per level of a column) is drawn
#' with a panel per level, under one title, legend and caption; or, for some
#' plots, such as [plot_forest()] of an alpha diversity test, as one
#' figure with the levels inside it. The arguments `panels` (which levels),
#' `max_panels` (at most 12) and `shared_axes` choose what is drawn. A plot
#' that can't show the levels stops with an error that names those that
#' can; [split_level()] takes one level's result out, for any plot. See
#' [mieco_split].
#'
#' @section Colors:
#' Groups, samples and other categories take, by default, the Okabe-Ito
#' palette, which people with any common color vision deficiency can tell
#' apart: `"#E69F00"` (orange), `"#56B4E9"` (sky blue), `"#009E73"`
#' (bluish green), `"#0072B2"` (blue), `"#D55E00"` (vermilion),
#' `"#CC79A7"` (reddish purple), `"#F0E442"` (yellow) and `"#000000"`
#' (black), in that order (Okabe & Ito 2008). No palette of more colors is
#' distinguishable to everyone: for 9 or more categories, the plots use
#' [grDevices::hcl.colors()]'s `"Dark 3"`, even hues at one lightness. Values
#' take sequential palettes of one hue's lightness (`"YlOrRd"`,
#' `"YlGnBu"`, `"Blues 3"`), and values around 0 the diverging
#' `"Blue-Red 3"`, which are readable without telling red from green. A
#' plot's `col` argument, where it has one, replaces them.
#'
#' @param x  A mieco result that lists the plot in
#'        `attr(x, ".mieco")$plots`; or, for the functions named above,
#'        data of the right shape.
#'
#' @param ...  Arguments for the figure of this kind of result, which the
#'        page linked in the table describes (`col`, for the plots'
#'        colors, among them); and graphical parameters, such as `main`,
#'        `xlab`, `col` and `cex`, which replace mieco's own.
#'
#' @references
#' `r mieco_refs('okabe2008')`
#'
#' @return `x`, or what the page linked in the table says, invisibly.
#'
#' @seealso [plot.mieco()]
#'
#' @name mieco_plots
#' @examples
#'     d <- bray(iris[, 1:4])
#'     plot_heatmap(d)
#'
#'     ord <- pcoa(d)
#'     plot_scatter(ord, 'Species', iris)
#'
#'     # A matrix from anywhere.
#'     plot_scatter(stats::cmdscale(d))
NULL


# Every plot name: the routers below, and plot_tree(), which also draws
# trees that are not results.
PLOT_NAMES <- c(
  'scatter',
  'heatmap',
  'bar',
  'dotchart',
  'box',
  'curve',
  'histogram',
  'null',
  'volcano',
  'ma',
  'effect',
  'forest',
  'rank',
  'dispersion',
  'voom',
  'log_ratio',
  'partition',
  'detection',
  'groups',
  'venn',
  'upset',
  'neutral',
  'binomial',
  'breadth',
  'occurrence',
  'signature',
  'path',
  'cv',
  'roc',
  'pr',
  'network',
  'envfit',
  'contour',
  'correlogram',
  'map',
  'prc',
  'shrinkage',
  'means',
  'volatility',
  'diablo',
  'variables',
  'circos',
  'tree' )


#' @rdname mieco_plots
#' @export
plot_scatter <- function (x, ...) plot_route('scatter', x, ...)

#' @rdname mieco_plots
#' @export
plot_heatmap <- function (x, ...) plot_route('heatmap', x, ...)

#' @rdname mieco_plots
#' @export
plot_bar <- function (x, ...) plot_route('bar', x, ...)

#' @rdname mieco_plots
#' @export
plot_dotchart <- function (x, ...) plot_route('dotchart', x, ...)

#' @rdname mieco_plots
#' @export
plot_box <- function (x, ...) plot_route('box', x, ...)

#' @rdname mieco_plots
#' @export
plot_curve <- function (x, ...) plot_route('curve', x, ...)

#' @rdname mieco_plots
#' @export
plot_histogram <- function (x, ...) plot_route('histogram', x, ...)

#' @rdname mieco_plots
#' @export
plot_null <- function (x, ...) plot_route('null', x, ...)

#' @rdname mieco_plots
#' @export
plot_volcano <- function (x, ...) plot_route('volcano', x, ...)

#' @rdname mieco_plots
#' @export
plot_ma <- function (x, ...) plot_route('ma', x, ...)

#' @rdname mieco_plots
#' @export
plot_effect <- function (x, ...) plot_route('effect', x, ...)

#' @rdname mieco_plots
#' @export
plot_forest <- function (x, ...) plot_route('forest', x, ...)

#' @rdname mieco_plots
#' @export
plot_rank <- function (x, ...) plot_route('rank', x, ...)

#' @rdname mieco_plots
#' @export
plot_dispersion <- function (x, ...) plot_route('dispersion', x, ...)

#' @rdname mieco_plots
#' @export
plot_voom <- function (x, ...) plot_route('voom', x, ...)

#' @rdname mieco_plots
#' @export
plot_log_ratio <- function (x, ...) plot_route('log_ratio', x, ...)

#' @rdname mieco_plots
#' @export
plot_partition <- function (x, ...) plot_route('partition', x, ...)

#' @rdname mieco_plots
#' @export
plot_detection <- function (x, ...) plot_route('detection', x, ...)

#' @rdname mieco_plots
#' @export
plot_groups <- function (x, ...) plot_route('groups', x, ...)

#' @rdname mieco_plots
#' @export
plot_venn <- function (x, ...) plot_route('venn', x, ...)

#' @rdname mieco_plots
#' @export
plot_upset <- function (x, ...) plot_route('upset', x, ...)

#' @rdname mieco_plots
#' @export
plot_neutral <- function (x, ...) plot_route('neutral', x, ...)

#' @rdname mieco_plots
#' @export
plot_binomial <- function (x, ...) plot_route('binomial', x, ...)

#' @rdname mieco_plots
#' @export
plot_breadth <- function (x, ...) plot_route('breadth', x, ...)

#' @rdname mieco_plots
#' @export
plot_occurrence <- function (x, ...) plot_route('occurrence', x, ...)

#' @rdname mieco_plots
#' @export
plot_signature <- function (x, ...) plot_route('signature', x, ...)

#' @rdname mieco_plots
#' @export
plot_path <- function (x, ...) plot_route('path', x, ...)

#' @rdname mieco_plots
#' @export
plot_cv <- function (x, ...) plot_route('cv', x, ...)

#' @rdname mieco_plots
#' @export
plot_roc <- function (x, ...) plot_route('roc', x, ...)

#' @rdname mieco_plots
#' @export
plot_pr <- function (x, ...) plot_route('pr', x, ...)

#' @rdname mieco_plots
#' @export
plot_network <- function (x, ...) plot_route('network', x, ...)

#' @rdname mieco_plots
#' @export
plot_envfit <- function (x, ...) plot_route('envfit', x, ...)

#' @rdname mieco_plots
#' @export
plot_contour <- function (x, ...) plot_route('contour', x, ...)

#' @rdname mieco_plots
#' @export
plot_correlogram <- function (x, ...) plot_route('correlogram', x, ...)

#' @rdname mieco_plots
#' @export
plot_map <- function (x, ...) plot_route('map', x, ...)

#' @rdname mieco_plots
#' @export
plot_prc <- function (x, ...) plot_route('prc', x, ...)

#' @rdname mieco_plots
#' @export
plot_shrinkage <- function (x, ...) plot_route('shrinkage', x, ...)

#' @rdname mieco_plots
#' @export
plot_means <- function (x, ...) plot_route('means', x, ...)

#' @rdname mieco_plots
#' @export
plot_volatility <- function (x, ...) plot_route('volatility', x, ...)

#' @rdname mieco_plots
#' @export
plot_diablo <- function (x, ...) plot_route('diablo', x, ...)

#' @rdname mieco_plots
#' @export
plot_variables <- function (x, ...) plot_route('variables', x, ...)

#' @rdname mieco_plots
#' @export
plot_circos <- function (x, ...) plot_route('circos', x, ...)
