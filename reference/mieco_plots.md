# mieco's Plots

One function per kind of figure. Each draws every mieco result that has
such a figure, with that result's own title, labels, legend and
overlays: `plot_scatter()` of an ordination is the ordination plot, with
its axes' shares of variance, loadings and centroids. A result lists its
plots in `attr(x, ".mieco")$plots` (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)), and `plot(x)`
calls the first (see
[`plot.mieco()`](https://cmmr.github.io/mieco/reference/plot.mieco.md)).
The functions use only base graphics, and draw only what the result
holds.

## Usage

``` r
plot_scatter(x, ...)

plot_heatmap(x, ...)

plot_bar(x, ...)

plot_dotchart(x, ...)

plot_box(x, ...)

plot_curve(x, ...)

plot_histogram(x, ...)

plot_null(x, ...)

plot_volcano(x, ...)

plot_ma(x, ...)

plot_effect(x, ...)

plot_forest(x, ...)

plot_rank(x, ...)

plot_dispersion(x, ...)

plot_voom(x, ...)

plot_log_ratio(x, ...)

plot_partition(x, ...)

plot_detection(x, ...)

plot_groups(x, ...)

plot_venn(x, ...)

plot_upset(x, ...)

plot_neutral(x, ...)

plot_binomial(x, ...)

plot_breadth(x, ...)

plot_occurrence(x, ...)

plot_signature(x, ...)

plot_path(x, ...)

plot_cv(x, ...)

plot_roc(x, ...)

plot_pr(x, ...)

plot_network(x, ...)

plot_envfit(x, ...)

plot_contour(x, ...)

plot_correlogram(x, ...)

plot_map(x, ...)

plot_prc(x, ...)

plot_shrinkage(x, ...)

plot_means(x, ...)

plot_volatility(x, ...)

plot_diablo(x, ...)

plot_variables(x, ...)

plot_circos(x, ...)
```

## Arguments

- x:

  A mieco result that lists the plot in `attr(x, ".mieco")$plots`; or,
  for the functions named above, data of the right shape.

- ...:

  Arguments for the figure of this kind of result, which the page linked
  in the table describes (`col`, for the plots' colors, among them); and
  graphical parameters, such as `main`, `xlab`, `col` and `cex`, which
  replace mieco's own.

## Value

`x`, or what the page linked in the table says, invisibly.

## Details

Some also draw plain data of the right shape: `plot_heatmap()` a `dist`,
a square symmetric matrix, or a table of counts; `plot_scatter()` a
numeric matrix with a row per sample and two or more columns; and
`plot_volcano()` and `plot_rank()` a data frame with a row per feature
and the columns `feature`, `effect` and `p_value` (see
[`da_table()`](https://cmmr.github.io/mieco/reference/da_table.md)). The
other plots need what only a mieco result holds, and say so when given
anything else.

|  |  |  |
|----|----|----|
| Function | Draws | For |
| `plot_scatter()` | Points on two axes: samples, pairs of samples or features | ordinations ([ord_plots](https://cmmr.github.io/mieco/reference/ord_plots.md)), [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md), [`procrustes_test()`](https://cmmr.github.io/mieco/reference/procrustes_test.md), [`coinertia()`](https://cmmr.github.io/mieco/reference/coinertia.md); alpha diversity tests against a number ([alpha_test_plots](https://cmmr.github.io/mieco/reference/alpha_test_plots.md), [alpha_gam_plots](https://cmmr.github.io/mieco/reference/alpha_gam_plots.md)); [`assoc_cohesion()`](https://cmmr.github.io/mieco/reference/assoc_cohesion.md), [`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md), [`beta_partition()`](https://cmmr.github.io/mieco/reference/beta_partition.md), [`abundance_classes()`](https://cmmr.github.io/mieco/reference/abundance_classes.md), [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md), [`decontam()`](https://cmmr.github.io/mieco/reference/decontam.md), network roles ([network_plots](https://cmmr.github.io/mieco/reference/network_plots.md)), [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md) predictions, [`distance_decay()`](https://cmmr.github.io/mieco/reference/distance_decay.md) (pairs of samples, with the fitted curves) |
| `plot_heatmap()` | A grid of coloured cells | distance matrices ([dist_plots](https://cmmr.github.io/mieco/reference/dist_plots.md)); [`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md), [`halla()`](https://cmmr.github.io/mieco/reference/halla.md) (the hallagram), [`variation_array()`](https://cmmr.github.io/mieco/reference/variation_array.md), [`zero_pattern()`](https://cmmr.github.io/mieco/reference/zero_pattern.md), [`nodf()`](https://cmmr.github.io/mieco/reference/nodf.md), [`indicator_species()`](https://cmmr.github.io/mieco/reference/indicator_species.md), [`ancombc_pairwise()`](https://cmmr.github.io/mieco/reference/ancombc_global.md), [`ancombc_dunnett()`](https://cmmr.github.io/mieco/reference/ancombc_global.md), [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md), a [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md) confusion matrix, [`icamp()`](https://cmmr.github.io/mieco/reference/icamp.md) bins; a table of counts (as [`plot_abundance()`](https://cmmr.github.io/mieco/reference/plot_abundance.md)) |
| `plot_bar()` | Bars: a value per feature, sample, group or type | [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md), [`indicator_species()`](https://cmmr.github.io/mieco/reference/indicator_species.md), [`sourcetracker()`](https://cmmr.github.io/mieco/reference/sourcetracker.md), [`feast()`](https://cmmr.github.io/mieco/reference/feast.md), [`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md), [`icamp()`](https://cmmr.github.io/mieco/reference/icamp.md), [`mrpp()`](https://cmmr.github.io/mieco/reference/mrpp.md), [`permdisp()`](https://cmmr.github.io/mieco/reference/permdisp.md), [`mirkat()`](https://cmmr.github.io/mieco/reference/mirkat.md), [`dbmem()`](https://cmmr.github.io/mieco/reference/dbmem.md), [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md) importances, [`varpart_hierarchical()`](https://cmmr.github.io/mieco/reference/varpart_hierarchical.md), [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md) weights, community types ([types_plots](https://cmmr.github.io/mieco/reference/types_plots.md)), [`stochasticity_ratio()`](https://cmmr.github.io/mieco/reference/stochasticity_ratio.md) |
| `plot_dotchart()` | A dot per feature, sample or term, in order | [`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md), [`fastancom()`](https://cmmr.github.io/mieco/reference/fastancom.md), [`ancombc_global()`](https://cmmr.github.io/mieco/reference/ancombc_global.md), [`ancombc_trend()`](https://cmmr.github.io/mieco/reference/ancombc_global.md), [`simper()`](https://cmmr.github.io/mieco/reference/simper.md), [`mpd_ses()`](https://cmmr.github.io/mieco/reference/mpd_ses.md), [`mntd_ses()`](https://cmmr.github.io/mieco/reference/mpd_ses.md), [`assoc_network_vulnerability()`](https://cmmr.github.io/mieco/reference/assoc_network_vulnerability.md), [`assoc_pairs()`](https://cmmr.github.io/mieco/reference/assoc_pairs.md), [`mantel_regression()`](https://cmmr.github.io/mieco/reference/mantel_regression.md), and tests of distances made with `split` ([`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md), ...) |
| `plot_box()` | Boxes of the values in each group | alpha diversity tests ([alpha_test_plots](https://cmmr.github.io/mieco/reference/alpha_test_plots.md), [alpha_gam_plots](https://cmmr.github.io/mieco/reference/alpha_gam_plots.md), [alpha_clme_plots](https://cmmr.github.io/mieco/reference/alpha_clme_plots.md)); [`species_accumulation()`](https://cmmr.github.io/mieco/reference/species_accumulation.md), [`first_differences()`](https://cmmr.github.io/mieco/reference/first_differences.md), [`first_distances()`](https://cmmr.github.io/mieco/reference/first_distances.md), [`dysbiosis_score()`](https://cmmr.github.io/mieco/reference/dysbiosis_score.md), community types ([types_plots](https://cmmr.github.io/mieco/reference/types_plots.md)), [`stochasticity_ratio()`](https://cmmr.github.io/mieco/reference/stochasticity_ratio.md) bootstrap values |
| `plot_curve()` | Lines against depth, size, a setting or a step | [`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md) (fitted curves with bands, [alpha_gam_plots](https://cmmr.github.io/mieco/reference/alpha_gam_plots.md)), [`rarefaction_curve()`](https://cmmr.github.io/mieco/reference/rarefaction_curve.md), [`hill_extrapolation()`](https://cmmr.github.io/mieco/reference/hill_extrapolation.md), [`species_accumulation()`](https://cmmr.github.io/mieco/reference/species_accumulation.md), [`species_pool_accumulation()`](https://cmmr.github.io/mieco/reference/species_pool.md), [`permanova_power()`](https://cmmr.github.io/mieco/reference/permanova_power.md), [`alpha_power()`](https://cmmr.github.io/mieco/reference/alpha_power.md), [`composition_power()`](https://cmmr.github.io/mieco/reference/composition_power.md), [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md), [`assoc_network_robustness()`](https://cmmr.github.io/mieco/reference/assoc_network_robustness.md), [`assoc_rmt()`](https://cmmr.github.io/mieco/reference/assoc_rmt.md) (tests of eigenvalue spacings against the cutoff), [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md), [`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md), [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md), [`spiec_easi_mb()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md), [`spiec_easi_glasso()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md), [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md), [`splsda_tune()`](https://cmmr.github.io/mieco/reference/splsda_tune.md), [`diablo_tune()`](https://cmmr.github.io/mieco/reference/diablo_tune.md), [`rpca_joint()`](https://cmmr.github.io/mieco/reference/rpca_joint.md) (cross-validation error by iteration, [ord_plots](https://cmmr.github.io/mieco/reference/ord_plots.md)), [`ctf()`](https://cmmr.github.io/mieco/reference/ctf.md) (each subject's trajectory over the states, [ord_plots](https://cmmr.github.io/mieco/reference/ord_plots.md)), [`titan()`](https://cmmr.github.io/mieco/reference/titan.md) (sums of z along the gradient), community types ([types_plots](https://cmmr.github.io/mieco/reference/types_plots.md)), [`core_occupancy()`](https://cmmr.github.io/mieco/reference/core_occupancy.md) (Bray-Curtis explained by the ranked features) |
| `plot_histogram()` | The distribution of a score | [`decontam()`](https://cmmr.github.io/mieco/reference/decontam.md), [`decontam_not()`](https://cmmr.github.io/mieco/reference/decontam.md), [`assoc_rmt()`](https://cmmr.github.io/mieco/reference/assoc_rmt.md) (eigenvalue spacings) |
| `plot_null()` | The permutation distribution of a statistic, with the observed value | permutation tests ([test_plots](https://cmmr.github.io/mieco/reference/test_plots.md)); [`coinertia()`](https://cmmr.github.io/mieco/reference/coinertia.md)'s RV test; [`assoc_network_random()`](https://cmmr.github.io/mieco/reference/assoc_network_random.md) (network properties in random networks) |
| `plot_volcano()` | Each feature's significance against its effect | differential abundance results ([da_plots](https://cmmr.github.io/mieco/reference/da_ttest_plots.md)) |
| `plot_ma()` | Each feature's effect against its mean abundance | differential abundance results ([da_plots](https://cmmr.github.io/mieco/reference/da_ttest_plots.md)) |
| `plot_effect()` | Each feature's effect against its standard error | differential abundance results ([da_plots](https://cmmr.github.io/mieco/reference/da_ttest_plots.md)) |
| `plot_forest()` | Effects with their confidence intervals | differential abundance results ([da_plots](https://cmmr.github.io/mieco/reference/da_ttest_plots.md)); alpha diversity tests ([alpha_test_plots](https://cmmr.github.io/mieco/reference/alpha_test_plots.md), [alpha_gam_plots](https://cmmr.github.io/mieco/reference/alpha_gam_plots.md)); [`titan()`](https://cmmr.github.io/mieco/reference/titan.md) change points ([titan_plots](https://cmmr.github.io/mieco/reference/titan_plots.md)) |
| `plot_rank()` | The features ranked by their effect, or by their loading on an axis | differential abundance results ([da_plots](https://cmmr.github.io/mieco/reference/da_ttest_plots.md)); ordinations with loadings ([ord_plots](https://cmmr.github.io/mieco/reference/ord_plots.md)) |
| `plot_dispersion()` | Each feature's dispersion against its mean | [`deseq2()`](https://cmmr.github.io/mieco/reference/deseq2.md), [`edger()`](https://cmmr.github.io/mieco/reference/edger.md), [`edger_lrt()`](https://cmmr.github.io/mieco/reference/edger_lrt.md), [`edger_exact()`](https://cmmr.github.io/mieco/reference/edger_lrt.md) |
| `plot_voom()` | voom's mean-variance trend | [`limma_voom()`](https://cmmr.github.io/mieco/reference/limma_voom.md) |
| `plot_log_ratio()` | Log ratios by group, or against a variable | [`log_ratio()`](https://cmmr.github.io/mieco/reference/log_ratio.md), [`balance()`](https://cmmr.github.io/mieco/reference/balance.md) |
| `plot_partition()` | The components of multiple-site beta diversity | [`beta_partition_multi()`](https://cmmr.github.io/mieco/reference/beta_partition_multi.md) |
| `plot_detection()` | Prevalence at each detection limit | [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md) |
| `plot_groups()` | The core features' prevalence in each group | [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md) |
| `plot_venn()` | A Venn diagram, or with `layout = "proportional"` an Euler diagram whose areas are in proportion to the values | [`shared_features()`](https://cmmr.github.io/mieco/reference/shared_features.md), [`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md), [`varpart_hierarchical()`](https://cmmr.github.io/mieco/reference/varpart_hierarchical.md) |
| `plot_upset()` | An UpSet plot | [`shared_features()`](https://cmmr.github.io/mieco/reference/shared_features.md) |
| `plot_neutral()` | Occurrence frequency against abundance, with the neutral fit | [`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md) |
| `plot_binomial()` | The same, with the binomial fit | [`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md) |
| `plot_breadth()` | Niche breadth against mean abundance | [`niche_breadth()`](https://cmmr.github.io/mieco/reference/niche_breadth.md), [`niche_breadth_test()`](https://cmmr.github.io/mieco/reference/niche_breadth.md) |
| `plot_occurrence()` | Occurrence against mean abundance, by class | [`niche_breadth_test()`](https://cmmr.github.io/mieco/reference/niche_breadth.md), [`abundance_classes()`](https://cmmr.github.io/mieco/reference/abundance_classes.md), [`core_occupancy()`](https://cmmr.github.io/mieco/reference/core_occupancy.md) (the core, against a neutral model's fit) |
| `plot_signature()` | The selected features' coefficients, and the signature score | [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md), [`coda_lasso_pairwise()`](https://cmmr.github.io/mieco/reference/coda_lasso.md), [`elastic_net()`](https://cmmr.github.io/mieco/reference/elastic_net.md) |
| `plot_path()` | The coefficients along the penalty path | [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md), [`coda_lasso_pairwise()`](https://cmmr.github.io/mieco/reference/coda_lasso.md), [`elastic_net()`](https://cmmr.github.io/mieco/reference/elastic_net.md) |
| `plot_cv()` | The cross-validated error along the penalty path | [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md), [`coda_lasso_pairwise()`](https://cmmr.github.io/mieco/reference/coda_lasso.md), [`elastic_net()`](https://cmmr.github.io/mieco/reference/elastic_net.md) |
| `plot_roc()` | ROC curves | [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md) |
| `plot_pr()` | Precision-recall curves | [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md), [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md), [`coda_lasso_pairwise()`](https://cmmr.github.io/mieco/reference/coda_lasso.md), [`elastic_net()`](https://cmmr.github.io/mieco/reference/elastic_net.md) (binary `y`, cross-validated) |
| `plot_network()` | A network on a circular layout | [`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md), [`assoc_network_compare()`](https://cmmr.github.io/mieco/reference/assoc_network_compare.md), [`assoc_network_diff()`](https://cmmr.github.io/mieco/reference/assoc_network_diff.md) |
| `plot_envfit()` | Fitted variables as arrows and centroids, alone or over an ordination | [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md) |
| `plot_contour()` | Contours of a fitted surface, alone or over an ordination | [`ord_surface()`](https://cmmr.github.io/mieco/reference/ord_surface.md) ([ord_surface_plots](https://cmmr.github.io/mieco/reference/ord_surface_plots.md)) |
| `plot_correlogram()` | The Mantel statistic by distance class | [`mantel_correlogram()`](https://cmmr.github.io/mieco/reference/mantel_correlogram.md), [`phylo_signal()`](https://cmmr.github.io/mieco/reference/phylo_signal.md) |
| `plot_map()` | Moran's eigenvector maps over the samples' coordinates | [`dbmem()`](https://cmmr.github.io/mieco/reference/dbmem.md) |
| `plot_prc()` | Principal response curves | [`principal_response_curves()`](https://cmmr.github.io/mieco/reference/principal_response_curves.md) |
| `plot_shrinkage()` | How far each batch effect was shrunk | [`batch_correct()`](https://cmmr.github.io/mieco/reference/batch_correct.md) and its methods |
| `plot_means()` | Batch means before and after correction | [`batch_correct()`](https://cmmr.github.io/mieco/reference/batch_correct.md) and its methods |
| `plot_volatility()` | A volatility control chart | [`volatility()`](https://cmmr.github.io/mieco/reference/volatility.md), [`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md) |
| `plot_diablo()` | The blocks' components against each other | [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md) |
| `plot_variables()` | The selected features' correlations with the components | [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md) |
| `plot_circos()` | The links between blocks | [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md) |

These have pages of their own:
[`plot_tree()`](https://cmmr.github.io/mieco/reference/plot_tree.md) (a
tree, or a [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md)
result on its taxonomy), and the plots of a table of counts,
[`plot_abundance()`](https://cmmr.github.io/mieco/reference/plot_abundance.md),
[`plot_composition()`](https://cmmr.github.io/mieco/reference/plot_composition.md),
[`plot_frequency()`](https://cmmr.github.io/mieco/reference/plot_frequency.md)
and
[`plot_ternary()`](https://cmmr.github.io/mieco/reference/plot_ternary.md).

## Split results

A result made with `split` (one analysis per level of a column) is drawn
with a panel per level, under one title, legend and caption; or, for
some plots, such as `plot_forest()` of an alpha diversity test, as one
figure with the levels inside it. The arguments `panels` (which levels),
`max_panels` (at most 12) and `shared_axes` choose what is drawn. A plot
that can't show the levels stops with an error that names those that
can;
[`split_level()`](https://cmmr.github.io/mieco/reference/mieco_split.md)
takes one level's result out, for any plot. See
[mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md).

## Colors

Groups, samples and other categories take, by default, the Okabe-Ito
palette, which people with any common color vision deficiency can tell
apart: `"#E69F00"` (orange), `"#56B4E9"` (sky blue), `"#009E73"` (bluish
green), `"#0072B2"` (blue), `"#D55E00"` (vermilion), `"#CC79A7"`
(reddish purple), `"#F0E442"` (yellow) and `"#000000"` (black), in that
order (Okabe & Ito 2008). No palette of more colors is distinguishable
to everyone: for 9 or more categories, the plots use
[`grDevices::hcl.colors()`](https://rdrr.io/r/grDevices/palettes.html)'s
`"Dark 3"`, even hues at one lightness. Values take sequential palettes
of one hue's lightness (`"YlOrRd"`, `"YlGnBu"`, `"Blues 3"`), and values
around 0 the diverging `"Blue-Red 3"`, which are readable without
telling red from green. A plot's `col` argument, where it has one,
replaces them.

## References

Okabe, M., & Ito, K. (2008). Color Universal Design (CUD): how to make
figures and presentations that are friendly to colorblind people. Jfly,
University of Tokyo. <https://jfly.uni-koeln.de/color/>

## See also

[`plot.mieco()`](https://cmmr.github.io/mieco/reference/plot.mieco.md)

## Examples

``` r
    d <- bray(iris[, 1:4])
    plot_heatmap(d)


    ord <- pcoa(d)
    plot_scatter(ord, 'Species', iris)


    # A matrix from anywhere.
    plot_scatter(stats::cmdscale(d))
```
