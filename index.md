# mieco

`mieco` (Mi\[crobial\] Eco\[logy\]) is an R package for microbial
ecology, from a count table to figures and p-values: alpha and beta
diversity, ordination, permutation tests, differential abundance,
networks and more, all in parallelized and memory-efficient C. It is
designed to handle large datasets, such as those common in microbiome
research.

`mieco` is the successor to
[`ecodive`](https://github.com/cmmr/ecodive), which keeps its original
scope of alpha and beta diversity metrics. Code written for `ecodive`
runs with [`library(mieco)`](https://cmmr.github.io/mieco/).

## Why mieco?

Analyzing ecological diversity is often a computational bottleneck,
especially with large datasets. `mieco` addresses this by providing:

- **High Performance:** `mieco` is written in C and parallelized using
  pthreads, making it dramatically faster than other R packages.
  [Benchmarks](https://cmmr.github.io/mieco/articles/benchmark.html)
  show it can be up to **14,000x faster** and use up to **200,000x less
  memory**.

- **Zero Dependencies:** The package has no external R dependencies,
  making it lightweight, stable, and easy to install. This also makes it
  an ideal and secure backend for other R packages.

- **Comprehensive Metrics:** It implements 29 alpha and 59 beta
  diversity metrics, including classic and phylogenetic-aware methods
  like **Faith’s PD**, the **complete UniFrac family** and the
  compositional **PhILR distance**.

- **Ordination and Statistics:** Ten ordination methods (PCoA, NMDS,
  UMAP, t-SNE, db-RDA, robust Aitchison PCA, and more), biplots, and
  five permutation tests (PERMANOVA, PERMDISP, ANOSIM, MRPP, and
  Mantel), so a whole analysis needs no other package.

- **Trusted Results:** Every method is tested against the established
  package it replaces, such as `vegan`, `ape`, `scikit-bio`,
  `scikit-learn`, `uwot`, and `gemelli`. Results are identical for any
  number of threads, and random methods take a `seed`.

- **Ease of Use:** The API is simple and integrates seamlessly with
  popular bioinformatics packages like
  [`phyloseq`](http://joey711.github.io/phyloseq/) and
  [`rbiom`](https://cmmr.github.io/rbiom/), and reads multi-omics
  datasets from [`moxi`](https://github.com/cmmr/moxi) files.

## What’s Included

| Task | Wrapper | Functions |
|:---|:---|:---|
| Alpha diversity | [`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md) | [`shannon()`](https://cmmr.github.io/mieco/reference/shannon.md), [`simpson()`](https://cmmr.github.io/mieco/reference/simpson.md), [`chao1()`](https://cmmr.github.io/mieco/reference/chao1.md), [`faith()`](https://cmmr.github.io/mieco/reference/faith.md), [`pielou()`](https://cmmr.github.io/mieco/reference/pielou.md), [`hill()`](https://cmmr.github.io/mieco/reference/hill.md), [`mpd()`](https://cmmr.github.io/mieco/reference/mpd.md), [`mntd()`](https://cmmr.github.io/mieco/reference/mpd.md), [`hill_phylo()`](https://cmmr.github.io/mieco/reference/hill_phylo.md), [`bwpd()`](https://cmmr.github.io/mieco/reference/bwpd.md), [`hill_extrapolation()`](https://cmmr.github.io/mieco/reference/hill_extrapolation.md), [`hill_standardize()`](https://cmmr.github.io/mieco/reference/hill_extrapolation.md), [`species_accumulation()`](https://cmmr.github.io/mieco/reference/species_accumulation.md), [`species_pool()`](https://cmmr.github.io/mieco/reference/species_pool.md), [`species_pool_accumulation()`](https://cmmr.github.io/mieco/reference/species_pool.md), and 21 more |
| Alpha diversity tests | [`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md) | [`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md), [`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md), [`alpha_ttest()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md), [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md), [`alpha_cor()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md), [`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md) (GAMs with mgcv), [`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md) (CLME’s order-restricted trend tests), and 1 more |
| Beta diversity | [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md) | [`bray()`](https://cmmr.github.io/mieco/reference/bray.md), [`jaccard()`](https://cmmr.github.io/mieco/reference/jaccard.md), [`aitchison()`](https://cmmr.github.io/mieco/reference/aitchison.md), [`weighted_unifrac()`](https://cmmr.github.io/mieco/reference/weighted_unifrac.md), [`beta_mntd()`](https://cmmr.github.io/mieco/reference/beta_mpd.md), and 54 more |
| Ordination | [`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md) | [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md), [`mds()`](https://cmmr.github.io/mieco/reference/mds.md), [`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md), [`isomap()`](https://cmmr.github.io/mieco/reference/isomap.md), [`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md), [`umap()`](https://cmmr.github.io/mieco/reference/umap.md), [`pacmap()`](https://cmmr.github.io/mieco/reference/pacmap.md), [`phate()`](https://cmmr.github.io/mieco/reference/phate.md), [`largevis()`](https://cmmr.github.io/mieco/reference/largevis.md), [`diffusion_map()`](https://cmmr.github.io/mieco/reference/diffusion_map.md), [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md), [`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md), [`capda()`](https://cmmr.github.io/mieco/reference/capda.md) |
| Ordination of counts | [`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md) | [`pca()`](https://cmmr.github.io/mieco/reference/pca.md), [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md), [`rpca_phylo()`](https://cmmr.github.io/mieco/reference/rpca_phylo.md), [`dpcoa()`](https://cmmr.github.io/mieco/reference/dpcoa.md), [`rda()`](https://cmmr.github.io/mieco/reference/rda.md), [`cca()`](https://cmmr.github.io/mieco/reference/cca.md), [`ca()`](https://cmmr.github.io/mieco/reference/ca.md), [`dca()`](https://cmmr.github.io/mieco/reference/dca.md), [`lda()`](https://cmmr.github.io/mieco/reference/lda.md), [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md), [`oplsda()`](https://cmmr.github.io/mieco/reference/oplsda.md), [`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md), and 1 more |
| Multi-omics integration |  | [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md) (DIABLO: multi-block sparse PLS-DA), [`diablo_tune()`](https://cmmr.github.io/mieco/reference/diablo_tune.md), [`rpca_joint()`](https://cmmr.github.io/mieco/reference/rpca_joint.md) (Joint-RPCA: joint robust Aitchison PCA) |
| Biplots |  | [`ord_biplot()`](https://cmmr.github.io/mieco/reference/ord_biplot.md), [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md), [`ord_surface()`](https://cmmr.github.io/mieco/reference/ord_surface.md) |
| Comparing ordinations |  | [`procrustes()`](https://cmmr.github.io/mieco/reference/procrustes.md), [`procrustes_test()`](https://cmmr.github.io/mieco/reference/procrustes_test.md), [`coinertia()`](https://cmmr.github.io/mieco/reference/coinertia.md) (CoIA, RV coefficient) |
| Model building |  | [`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md), [`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md), [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md), [`principal_response_curves()`](https://cmmr.github.io/mieco/reference/principal_response_curves.md), [`mantel_regression()`](https://cmmr.github.io/mieco/reference/mantel_regression.md), [`vif()`](https://cmmr.github.io/mieco/reference/vif.md), [`backward_select()`](https://cmmr.github.io/mieco/reference/backward_select.md), [`varpart_hierarchical()`](https://cmmr.github.io/mieco/reference/varpart_hierarchical.md) |
| Statistical tests | [`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md) | [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md), [`permdisp()`](https://cmmr.github.io/mieco/reference/permdisp.md), [`anosim()`](https://cmmr.github.io/mieco/reference/anosim.md), [`mrpp()`](https://cmmr.github.io/mieco/reference/mrpp.md), [`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md), [`mantel_partial()`](https://cmmr.github.io/mieco/reference/mantel_partial.md), [`mirkat()`](https://cmmr.github.io/mieco/reference/mirkat.md), [`pairwise_letters()`](https://cmmr.github.io/mieco/reference/pairwise_letters.md) |
| Power analysis |  | [`permanova_power()`](https://cmmr.github.io/mieco/reference/permanova_power.md), [`alpha_power()`](https://cmmr.github.io/mieco/reference/alpha_power.md), [`composition_power()`](https://cmmr.github.io/mieco/reference/composition_power.md) |
| Interpreting differences |  | [`simper()`](https://cmmr.github.io/mieco/reference/simper.md), [`titan()`](https://cmmr.github.io/mieco/reference/titan.md) (TITAN: change points along a gradient) |
| Spatial |  | [`moran_i()`](https://cmmr.github.io/mieco/reference/moran_i.md), [`dbmem()`](https://cmmr.github.io/mieco/reference/dbmem.md), [`mantel_correlogram()`](https://cmmr.github.io/mieco/reference/mantel_correlogram.md), [`geo_dist()`](https://cmmr.github.io/mieco/reference/geo_dist.md) (great-circle and geodesic distances), [`distance_decay()`](https://cmmr.github.io/mieco/reference/distance_decay.md) (distance-decay slopes, compared between groups) |
| Differential abundance | [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md) | [`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md), [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md), [`fastancom()`](https://cmmr.github.io/mieco/reference/fastancom.md), [`linda()`](https://cmmr.github.io/mieco/reference/linda.md), [`maaslin2()`](https://cmmr.github.io/mieco/reference/maaslin2.md), [`maaslin3()`](https://cmmr.github.io/mieco/reference/maaslin3.md), [`deseq2()`](https://cmmr.github.io/mieco/reference/deseq2.md), [`limma_voom()`](https://cmmr.github.io/mieco/reference/limma_voom.md), [`limma()`](https://cmmr.github.io/mieco/reference/limma_voom.md), [`edger()`](https://cmmr.github.io/mieco/reference/edger.md), [`edger_lrt()`](https://cmmr.github.io/mieco/reference/edger_lrt.md), [`edger_exact()`](https://cmmr.github.io/mieco/reference/edger_lrt.md), [`metagenomeseq()`](https://cmmr.github.io/mieco/reference/metagenomeseq.md), [`metagenomeseq_zig()`](https://cmmr.github.io/mieco/reference/metagenomeseq.md), [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md), [`dirmult_lm()`](https://cmmr.github.io/mieco/reference/dirmult_lm.md), [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md), [`indicator_species()`](https://cmmr.github.io/mieco/reference/indicator_species.md), [`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md), [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md), and 12 more |
| Compositional data | [`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md) | [`replace_zeros_mult()`](https://cmmr.github.io/mieco/reference/replace_zeros_mult.md), [`replace_zeros_gbm()`](https://cmmr.github.io/mieco/reference/replace_zeros_cmult.md), [`replace_zeros_sq()`](https://cmmr.github.io/mieco/reference/replace_zeros_cmult.md), [`replace_zeros_bl()`](https://cmmr.github.io/mieco/reference/replace_zeros_cmult.md), [`replace_zeros_czm()`](https://cmmr.github.io/mieco/reference/replace_zeros_cmult.md), [`alr()`](https://cmmr.github.io/mieco/reference/alr.md), [`ilr()`](https://cmmr.github.io/mieco/reference/ilr.md), [`philr()`](https://cmmr.github.io/mieco/reference/philr.md), [`log_ratio()`](https://cmmr.github.io/mieco/reference/log_ratio.md), [`balance()`](https://cmmr.github.io/mieco/reference/balance.md), [`log_ratio_features()`](https://cmmr.github.io/mieco/reference/log_ratio_features.md), [`variation_array()`](https://cmmr.github.io/mieco/reference/variation_array.md), [`zero_pattern()`](https://cmmr.github.io/mieco/reference/zero_pattern.md), [`coda_dendrogram()`](https://cmmr.github.io/mieco/reference/coda_dendrogram.md) |
| Feature associations | [`feature_assoc()`](https://cmmr.github.io/mieco/reference/feature_assoc.md) | [`vlr()`](https://cmmr.github.io/mieco/reference/vlr.md), [`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md), [`phi_s()`](https://cmmr.github.io/mieco/reference/phi_s.md), [`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md), [`spiec_easi_mb()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md), [`spiec_easi_glasso()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md), [`secom_pearson()`](https://cmmr.github.io/mieco/reference/secom_pearson.md), [`secom_spearman()`](https://cmmr.github.io/mieco/reference/secom_pearson.md), [`secom_dcor()`](https://cmmr.github.io/mieco/reference/secom_pearson.md), [`assoc_pairs()`](https://cmmr.github.io/mieco/reference/assoc_pairs.md), [`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md), [`assoc_network_robustness()`](https://cmmr.github.io/mieco/reference/assoc_network_robustness.md), [`assoc_network_vulnerability()`](https://cmmr.github.io/mieco/reference/assoc_network_vulnerability.md), [`assoc_cohesion()`](https://cmmr.github.io/mieco/reference/assoc_cohesion.md), [`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md), [`halla()`](https://cmmr.github.io/mieco/reference/halla.md) (blocks of associated features, HAllA), and 6 more |
| Absolute abundance |  | [`qmp_scale()`](https://cmmr.github.io/mieco/reference/qmp.md), [`qmp_rarefy()`](https://cmmr.github.io/mieco/reference/qmp.md) |
| Community types |  | [`enterotype()`](https://cmmr.github.io/mieco/reference/enterotype.md), [`valencia()`](https://cmmr.github.io/mieco/reference/valencia.md), [`dmm()`](https://cmmr.github.io/mieco/reference/dmm.md) |
| Source tracking |  | [`sourcetracker()`](https://cmmr.github.io/mieco/reference/sourcetracker.md), [`feast()`](https://cmmr.github.io/mieco/reference/feast.md) |
| Quality control |  | [`decontam()`](https://cmmr.github.io/mieco/reference/decontam.md), and 2 more |
| Core and shared features |  | [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md), [`core_abundance()`](https://cmmr.github.io/mieco/reference/core_features.md), [`shared_features()`](https://cmmr.github.io/mieco/reference/shared_features.md) (Venn and UpSet plots), [`abundance_classes()`](https://cmmr.github.io/mieco/reference/abundance_classes.md) (abundant and rare sub-communities), [`core_occupancy()`](https://cmmr.github.io/mieco/reference/core_occupancy.md) (abundance-occupancy core) |
| Community assembly |  | [`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md), [`mpd_ses()`](https://cmmr.github.io/mieco/reference/mpd_ses.md) (NRI), [`mntd_ses()`](https://cmmr.github.io/mieco/reference/mpd_ses.md) (NTI), [`beta_nti()`](https://cmmr.github.io/mieco/reference/beta_nti.md), [`raup_crick_bray()`](https://cmmr.github.io/mieco/reference/raup_crick_bray.md), [`raup_crick_null()`](https://cmmr.github.io/mieco/reference/raup_crick_bray.md), [`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md) (QPEN), [`icamp()`](https://cmmr.github.io/mieco/reference/icamp.md) (iCAMP), [`phylo_signal()`](https://cmmr.github.io/mieco/reference/phylo_signal.md) (phylogenetic signal in niche preferences), [`niche_breadth()`](https://cmmr.github.io/mieco/reference/niche_breadth.md), [`niche_breadth_test()`](https://cmmr.github.io/mieco/reference/niche_breadth.md), [`niche_breadth_community()`](https://cmmr.github.io/mieco/reference/niche_breadth.md), [`nodf()`](https://cmmr.github.io/mieco/reference/nodf.md), [`weighted_nodf()`](https://cmmr.github.io/mieco/reference/nodf.md), [`nodf_test()`](https://cmmr.github.io/mieco/reference/nodf_test.md) (nestedness), [`stochasticity_ratio()`](https://cmmr.github.io/mieco/reference/stochasticity_ratio.md) (NST, MST), and 5 more |
| Longitudinal |  | [`first_differences()`](https://cmmr.github.io/mieco/reference/first_differences.md), [`first_distances()`](https://cmmr.github.io/mieco/reference/first_distances.md), [`volatility()`](https://cmmr.github.io/mieco/reference/volatility.md), [`nmit()`](https://cmmr.github.io/mieco/reference/nmit.md), [`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md), [`subject_summary()`](https://cmmr.github.io/mieco/reference/subject_summary.md), [`dysbiosis_score()`](https://cmmr.github.io/mieco/reference/dysbiosis_score.md) (distance to the controls), [`ctf()`](https://cmmr.github.io/mieco/reference/ctf.md) (compositional tensor factorization) |
| Batch correction | [`batch_correct()`](https://cmmr.github.io/mieco/reference/batch_correct.md) | [`mmuphin()`](https://cmmr.github.io/mieco/reference/mmuphin.md), [`combat()`](https://cmmr.github.io/mieco/reference/combat.md), [`combat_seq()`](https://cmmr.github.io/mieco/reference/combat_seq.md), [`conqur()`](https://cmmr.github.io/mieco/reference/conqur.md), [`conqur_tune()`](https://cmmr.github.io/mieco/reference/conqur_tune.md), [`percentile_norm()`](https://cmmr.github.io/mieco/reference/percentile_norm.md) (percentiles of the controls) |
| Prediction |  | [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md), [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md), [`coda_lasso_pairwise()`](https://cmmr.github.io/mieco/reference/coda_lasso.md), [`elastic_net()`](https://cmmr.github.io/mieco/reference/elastic_net.md) |
| Plotting |  | [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and the `plot_*()` functions for distance matrices, ordinations (with ellipses, hulls and spiders), tests, and the other results, [`plot_composition()`](https://cmmr.github.io/mieco/reference/plot_composition.md), [`plot_abundance()`](https://cmmr.github.io/mieco/reference/plot_abundance.md), [`plot_ternary()`](https://cmmr.github.io/mieco/reference/plot_ternary.md), [`plot_tree()`](https://cmmr.github.io/mieco/reference/plot_tree.md), and 42 more |
| Programmatic access |  | [`list_wrappers()`](https://cmmr.github.io/mieco/reference/wrappers.md), [`list_methods()`](https://cmmr.github.io/mieco/reference/wrappers.md), [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md), [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md), [`list_references()`](https://cmmr.github.io/mieco/reference/list_references.md), [`methods_text()`](https://cmmr.github.io/mieco/reference/methods_text.md), and 31 more |
| Data preparation |  | [`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md), [`rarefaction_curve()`](https://cmmr.github.io/mieco/reference/rarefaction_curve.md), [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md) (also CSS, TMM, RLE and GMPR), [`size_factors()`](https://cmmr.github.io/mieco/reference/size_factors.md), [`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md), [`read_biom()`](https://cmmr.github.io/mieco/reference/read_biom.md), [`write_biom()`](https://cmmr.github.io/mieco/reference/read_biom.md), [`read_tree()`](https://cmmr.github.io/mieco/reference/read_tree.md), [`root_midpoint()`](https://cmmr.github.io/mieco/reference/root_midpoint.md), [`prune_tree()`](https://cmmr.github.io/mieco/reference/prune_tree.md), [`count_rollup()`](https://cmmr.github.io/mieco/reference/count_rollup.md), [`filter_features()`](https://cmmr.github.io/mieco/reference/filter_features.md) |

Each wrapper runs its functions by name, such as
`beta_div(counts, 'bray')` or `dist_ord(dm, 'nmds')`.

## Installation

The latest stable version can be installed from CRAN.

``` r

install.packages('mieco')
```

The development version is available on GitHub.

``` r

install.packages('pak')
pak::pak('cmmr/mieco')
```

## Usage

`mieco` functions are straightforward to use. Here are a few examples.

### With `phyloseq` or `rbiom` objects

The easiest way to use `mieco` is with a `phyloseq`, `rbiom`, or
`TreeSummarizedExperiment` object, or with a `moxi` file read by
[`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md).
These objects conveniently bundle the count data and phylogenetic tree.

``` r

library(mieco)
data(esophagus, package = 'phyloseq')
hmp50 <- rbiom::hmp50

# Calculate weighted UniFrac distance
w_unifrac <- weighted_unifrac(esophagus)
w_unifrac
#> # A dist: 3 samples (lower triangle)
#> # Weighted UniFrac
#>       B     C
#> C 0.105
#> D 0.14  0.142
#> # Attributes: method

# Calculate Faith's Phylogenetic Diversity
faith_pd <- faith(hmp50)
faith_pd[1:4]
#>   HMP01   HMP02   HMP03   HMP04 
#> 6.22296 8.59432 8.93375 9.86597
```

### With basic R objects

You can also provide the count data and phylogenetic tree as separate
objects.

The `ex_counts` and `ex_tree` objects are included with `mieco`.

``` r

## Example Data ----------------------
counts <- rarefy(ex_counts)
counts[,1:4]
#>        Streptococcus Bacteroides Corynebacterium Haemophilus
#> Saliva           162           2               0         180
#> Gums             309           2               0          34
#> Nose               6           0             171           0
#> Stool              1         341               1           1


## Alpha Diversity -------------------
shannon(counts)
#>     Saliva       Gums       Nose      Stool 
#> 0.74119910 0.35692121 1.10615349 0.07927797

faith(counts, tree = ex_tree)
#> Saliva   Gums   Nose  Stool 
#>    180    155    101    202


## Beta Diversity --------------------
bray(counts)
#> # A dist: 4 samples (lower triangle)
#> # Bray-Curtis Dissimilarity
#>       Saliva  Gums  Nose
#> Gums   0.426
#> Nose   0.98  0.983
#> Stool  0.988 0.988 0.991
#> # Attributes: method

weighted_unifrac(counts, tree = ex_tree)
#> # A dist: 4 samples (lower triangle)
#> # Weighted UniFrac
#>       Saliva Gums Nose
#> Gums    37
#> Nose    67.2   56
#> Stool  110    109  110
#> # Attributes: method
```

### Ordination

Ordinations place samples on a few axes for plotting. Most start from
beta diversity distances;
[`pca()`](https://cmmr.github.io/mieco/reference/pca.md),
[`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md),
[`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
[`cca()`](https://cmmr.github.io/mieco/reference/cca.md),
[`ca()`](https://cmmr.github.io/mieco/reference/ca.md),
[`lda()`](https://cmmr.github.io/mieco/reference/lda.md),
[`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md),
[`oplsda()`](https://cmmr.github.io/mieco/reference/oplsda.md) and
[`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md) start
from the counts. With only four samples, `ex_counts` is too small to
ordinate, so these examples use R’s built-in `iris` data: 150 flowers
from three species.

``` r

dm <- bray(iris[, 1:4])

ord <- pcoa(dm)
ord
#> # A matrix: 150 samples × 3 axes
#> # Principal Coordinates Analysis of Bray-Curtis Dissimilarity
#> # % of variance: 89.0, 9.3, 2.9
#>    PCoA1   PCoA2    PCoA3
#>  1 0.169 -0.0259 -0.00505
#>  2 0.171  0.0235  0.0308
#>  3 0.187 -0.0032  0.0322
#>  4 0.18   0.0113  0.0372
#>  5 0.176 -0.03   -0.00613
#>  6 0.136 -0.0398 -0.0431
#>  7 0.186 -0.0182  0.0156
#>  8 0.167 -0.0165  0.00287
#>  9 0.194  0.0406  0.0413
#> 10 0.171  0.011   0.0286
#> # … 140 more samples
#> # Use print(x, n = ...) to see more samples
#> # Attributes: method, eig, prop, trace, correction, constant

# Any method by name, coloured by a column of metadata.
plot(dist_ord(dm, 'pcoa'), 'Species', iris)
plot(dist_ord(dm, 'nmds'), 'Species', iris)
plot(dist_ord(dm, 'umap'), 'Species', iris)
```

![PCoA, NMDS and UMAP ordinations of the iris data, colored by
species](reference/figures/README-ordination.png)

### Statistical Tests

Permutation tests ask whether a variable, such as species or treatment,
explains the distances between samples.

``` r

permanova(dm, 'Species', iris)
#> Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity
#> 
#> F = 532.7, p = 0.001, z = 577.6
#> Permutations: 999 (free)
#> 
#> Model R2 = 0.8788. Model tested as a whole:
#> 
#>           Df SumOfSqs     R2     F Pr(>F)    
#> Model      2   2.3173 0.8788 532.7  0.001 ***
#> Residual 147   0.3197 0.1212                 
#> Total    149   2.6370 1.0000                 
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# Any test by name.
dist_test(dm, 'anosim', 'Species', iris)
#> Analysis of similarities (ANOSIM) of Bray-Curtis Dissimilarity
#> 
#> R = 0.8576, p = 0.001, z =  79.4
#> Permutations: 999 (free)
#> 
#> Mean rank of the distances, between and within groups:
#>            pairs mean_rank
#> Between     7500   7163.90
#> setosa      1225   2239.66
#> versicolor  1225   2457.85
#> virginica   1225   2418.15
```

## Available Methods

Use
[`list_metrics()`](https://cmmr.github.io/mieco/reference/metrics.md) to
browse the metrics available for calculating diversity,
[`list_dist_ords()`](https://cmmr.github.io/mieco/reference/dist_ords.md)
for ordination methods, and
[`list_dist_tests()`](https://cmmr.github.io/mieco/reference/dist_tests.md)
for statistical tests.

``` r

# Alpha Diversity
list_metrics('alpha', 'id')
#>  [1] "ace"               "berger"            "brillouin"        
#>  [4] "chao1"             "faith"             "fisher"           
#>  [7] "gini"              "simpson"           "goods_coverage"   
#> [10] "heip"              "hill"              "inv_simpson"      
#> [13] "margalef"          "mcintosh"          "mcintosh_evenness"
#> [16] "menhinick"         "observed"          "pielou"           
#> [19] "renyi"             "shannon"           "dominance"        
#> [22] "simpson_evenness"  "squares"           "strong"           
#> [25] "tsallis"          

# Beta Diversity
list_metrics('beta', 'id')
#>  [1] "aitchison"                 "alt_gower"                
#>  [3] "bhattacharyya"             "binomial_deviance"        
#>  [5] "bray_gradient"             "bray_balanced"            
#>  [7] "bray"                      "canberra"                 
#>  [9] "cao"                       "chao_jaccard"             
#> [11] "chebyshev"                 "chisq_distance"           
#> [13] "chord"                     "clark"                    
#> [15] "sorensen"                  "divergence"               
#> [17] "euclidean"                 "generalized_unifrac"      
#> [19] "gower"                     "hamming"                  
#> [21] "hellinger"                 "horn"                     
#> [23] "jaccard"                   "jaccard_nestedness"       
#> [25] "jaccard_turnover"          "jensen"                   
#> [27] "jsd"                       "kulczynski"               
#> [29] "lorentzian"                "mahalanobis_distance"     
#> [31] "manhattan"                 "matusita"                 
#> [33] "minkowski"                 "morisita"                 
#> [35] "motyka"                    "mountford"                
#> [37] "normalized_unifrac"        "ochiai"                   
#> [39] "philr_distance"            "psym_chisq"               
#> [41] "raup_crick"                "robust_aitchison"         
#> [43] "soergel_gradient"          "soergel_balanced"         
#> [45] "sorensen_turnover"         "soergel"                  
#> [47] "sorensen_nestedness"       "squared_chisq"            
#> [49] "squared_chord"             "squared_euclidean"        
#> [51] "topsoe"                    "unweighted_unifrac"       
#> [53] "variance_adjusted_unifrac" "wave_hedges"              
#> [55] "weighted_unifrac"         

# Ordination methods that take distances
list_dist_ords('id')
#>  [1] "capda"         "capscale"      "dbrda"         "diffusion_map"
#>  [5] "isomap"        "largevis"      "mds"           "nmds"         
#>  [9] "pacmap"        "pcoa"          "phate"         "tsne"         
#> [13] "umap"         

# Statistical tests
list_dist_tests('id')
#> [1] "anosim"         "mantel"         "mantel_partial" "mirkat"        
#> [5] "mrpp"           "permanova"      "permdisp"      
```

## Documentation

The online manual for mieco is available at
<https://cmmr.github.io/mieco/>. It includes reference pages for each
function and these guides, which are also available offline with
[`vignette()`](https://rdrr.io/r/utils/vignette.html):

- [Introduction to
  mieco](https://cmmr.github.io/mieco/articles/mieco.html) -
  [`vignette('mieco')`](https://cmmr.github.io/mieco/articles/mieco.md)
- [Alpha Diversity](https://cmmr.github.io/mieco/articles/adiv.html) -
  [`vignette('adiv')`](https://cmmr.github.io/mieco/articles/adiv.md)
- [Beta Diversity](https://cmmr.github.io/mieco/articles/bdiv.html) -
  [`vignette('bdiv')`](https://cmmr.github.io/mieco/articles/bdiv.md)
- [Ordination](https://cmmr.github.io/mieco/articles/ordination.html) -
  [`vignette('ordination')`](https://cmmr.github.io/mieco/articles/ordination.md)
- [Statistical
  Tests](https://cmmr.github.io/mieco/articles/stat_tests.html) -
  [`vignette('stat_tests')`](https://cmmr.github.io/mieco/articles/stat_tests.md)
- [Performance](https://cmmr.github.io/mieco/articles/performance.html) -
  [`vignette('performance')`](https://cmmr.github.io/mieco/articles/performance.md)

## Community guidelines

### Support

Bug reports, feature requests, and general questions can be submitted at
<https://github.com/cmmr/mieco/issues>.

### Contributing

Pull requests are welcome. Please ensure contributed code is covered by
tests and documentation (add additional tests and documentation as
needed) and passes all automated tests.

New functions must leverage C and pthreads to minimize memory and CPU
time.

Please note that the mieco project is released with a [Contributor Code
of Conduct](https://cmmr.github.io/mieco/CODE_OF_CONDUCT.html). By
contributing to this project, you agree to abide by its terms.

## Citation

`mieco` is the successor to `ecodive`. If you use it in your research,
please cite the ecodive paper:

Smith et al., (2026). ecodive: Parallel and Memory-Efficient R Package
for Ecological Diversity Analysis. *Journal of Open Source Software*,
11(121), 9777, <https://doi.org/10.21105/joss.09777>

## License

`mieco` is licensed under the [MIT
License](https://opensource.org/license/mit) © 2026 mieco authors.

This package also contains third-party code:

- [**PCG Random Number Generation for C**](https://www.pcg-random.org):
  Licensed under the [Apache License, Version
  2.0](https://opensource.org/license/apache-2.0).
- [**scikit-learn**](https://scikit-learn.org) (SMACOF for MDS and NMDS,
  t-SNE, and Isomap): Licensed under the [BSD 3-Clause
  License](https://opensource.org/license/bsd-3-clause).
- [**scikit-bio**](https://scikit.bio) (PCoA biplot scores): Licensed
  under the [BSD 3-Clause
  License](https://opensource.org/license/bsd-3-clause).
- [**gemelli**](https://github.com/biocore/gemelli) (robust Aitchison
  PCA): Licensed under the [BSD 3-Clause
  License](https://opensource.org/license/bsd-3-clause).
- [**uwot**](https://github.com/jlmelville/uwot) (UMAP): Licensed under
  the [BSD 2-Clause
  License](https://opensource.org/license/bsd-2-clause).

Detailed copyright and licensing information for all components can be
found in the
[`inst/COPYRIGHTS`](https://github.com/cmmr/mieco/blob/main/inst/COPYRIGHTS)
file.
