# Parameter names: glossary and proposed renames (2026-11-18)

**Status:** all renames in §2 and §3 were approved by the user and applied on 2026-11-18.

I compared every exported signature (dumped from the installed package)
and every signature proposed in the method plans, looking for two things:
the same name meaning different things, and different names meaning the
same thing.

- §1 is the glossary that existing and new functions should follow.
- §2 lists proposed changes to **existing** functions. They need the
  user's OK. All of them are in functions new in the unreleased 2.4.0.
- §3 lists changes to the **planned** signatures.
- §4 lists inconsistencies left as they are on purpose.


## 1. Glossary: one name, one meaning

| Name | Meaning | Used by |
|:-----|:--------|:--------|
| `counts` | a count table (first argument) | metrics, `pca`, `rpca`, `normalize`, `rarefy`, `count_ord`, and all planned count-table methods |
| `dm` | beta diversity distances (first argument) | `pcoa`, ..., all tests, `dist_ord`, `dist_test` |
| `ord` | an ordination result (first argument) | `envfit`, `pcoa_biplot`, `vif`, `ord_surface`; planned `procrustes` |
| `x`, `y` | two inputs of equal standing, or a first argument that can be either `dm` or `counts`; also (2026-11-28, item 48) alpha diversity values: a vector, or a matrix or data frame with a column per metric | planned `coinertia(x, y)`, `varpart(x, ...)`, `forward_select(x, ...)`; `enterotype(x, ...)` (with `counts` as a later, optional argument when `x` is a dist); `mantel(dm, y)`; `alpha_test(x, ...)` and its tests |
| `n_axes` | **the number of axes returned** (proposed rename of `k`; see §2.0) | every ordination |
| `axes` | **which** axes of an input ordination to use (indices) | `envfit`; planned `procrustes`; `log_ratio_features` (one axis, 2026-11-24, item 46) |
| `groups`, `data`, `formula` | the grouping variable or model, and the sample metadata it comes from. DA model methods (2026-11-20, `da_test()`): `formula` is the model and `groups` its term of interest; `groups` alone is `formula = ~ groups`. **Result attribute** (2026-12-16, item 130, the owner's decision): a model-based result's term of interest is the attribute `term` (the `term` argument; with the `groups =` shorthand, that variable's name, `"group"` for values; `NULL` with `formula` and no `term`), never `groups`; an attribute `groups` holds a grouping of the samples or its levels (`ancom`, `lefse`, `indicator_species`, `edger_exact`, the discriminant ordinations) | tests, `dbrda`, `capscale`, DA methods, `neutral_model` (one fit per group, 2026-11-24), `hill_extrapolation` and `hill_standardize` (`groups`, `data`: the assemblages of `incidence = TRUE`, item 89), and planned constrained and discriminant methods |
| `given` | distances (or variables) whose effect is partialled out | `mantel` (moving to `mantel_partial`); planned `bioenv`; `cross_assoc` (covariates: a formula over `data`, column names, or a table) |
| `margin`, `norm`, `pseudocount` | the count table's orientation and transformation (`norm = 'log'`, log-TSS, added 2026-11-20; `norm = 'chisq'`, the chi-square transformation, added 2026-11-27, item 79) | everything that takes `counts` |
| `scale` | standardise features to unit variance | `pca`; planned `rda`, `plsda`, `oplsda`, `splsda`; `phylo_signal` (item 111: the environmental variables, over the samples, before the niche differences) |
| `scaling` | how a biplot scales samples against features: `'form'` (1), `'covariance'` (2), `'contribution'`; vegan's 1, 2, 3 for `rda`, `cca`, `ca` (item 44, 2026-11-24); vegan's 1, 2, 3 (`'sites'`, `'species'`, `'symmetric'`) for the coefficients and weights of `principal_response_curves` (item 57) | `plot.mieco_ord`, `principal_response_curves` |
| `links` | pairs of features joined in a covariance biplot (Aitchison & Greenacre's term) | `plot.mieco_ord` |
| `method` | a correlation coefficient (`'pearson'`, `'spearman'`, `'kendall'`), or the method name in `dist_ord` and `count_ord` | `mantel`; planned `mantel_partial`, `mantel_correlogram`, `bioenv`; `mantel_regression` takes only `'pearson'` (least squares) and `'spearman'` (least squares on ranks: ecodist's `mrank = TRUE`) (2026-11-26, item 69) |
| `metric` | a beta diversity metric name | `beta_div`, `alpha_div`; planned `bioenv` |
| `alternative` | `'greater'`, `'less'` or `'two.sided'`; `mantel_correlogram()` adds `'sign'` (its default, vegan's: each class tested in the direction of its statistic's sign; 2026-11-25, item 58) | `mantel`, `mantel_partial`, `mantel_correlogram`, `moran_i` (for its analytic p-values too), `nodf_test` (item 90; vegan's two-sided p, see its docs), `alpha_lm`, `da_lm` (with `mu`, default `'two.sided'`; D5; `da_lm` item 130) |
| `permutations`, `strata`, `seed` | the permutation test (a count or a matrix), restricted permutations, and the RNG seed | all tests, `envfit` |
| `pairwise`, `p_adjust` | per-pair tests, and their p-value adjustment | planned on all group tests; `p_adjust` also on `mantel_correlogram` and optionally `simper`; `alpha_wilcoxon`, `alpha_ttest`, `alpha_kruskal`, `alpha_lm` (adjusted within each metric) |
| `at`, `mu` | **(new, 2026-12-02, D5)** `at`: where a model's means and pairs are taken, as emmeans' `at`: positions on the x-axis (a numeric vector), or a list naming variables (`list(day = c(7, 28), diet = 'high')`). `mu`: the value t-tests test against (t.test()'s name; emmeans' `null`), with `alternative` | `alpha_lm`, `da_lm` (item 130: the means and pairs per feature, `p_adjusted` over features per pair or mean); `at` also `alpha_gam` (item 134: where the groups' curves are compared, and their values reported) |
| `reml` | **(new, 2026-12-15, item 127)** fit mixed models by restricted maximum likelihood (`TRUE`, the default) or by maximum likelihood (`FALSE`), as `lme4::lmer(REML = )` in snake case; no effect on models without random effects. The likelihood attributes it goes with: `log_lik`, `n_params`, `aic`, `bic` (per metric or feature, as `logLik()`, `attr(logLik(), 'df')`, `AIC()`, `BIC()`) | `alpha_lm`, `da_lm` |
| `by` | **(glossary row added 2026-12-16, item 130)** which hypotheses a model's table holds: `'terms'` (each term after those before it, sequential or type I: `anova()`), `'margin'` (each term that can be dropped, the others kept: `drop1()`; for terms in no interaction, `car::Anova()`'s types II and III), `'joint'` (the term of interest with every term containing it, one test: `anova(m0, m1)`), `'overall'` (the whole model: `summary(lm)`'s F; vegan's `adonis2()` default), `'onedf'` (each design column: `summary()`'s coefficients; vegan's `by = 'onedf'`), `'random'` (likelihood ratios of the random term: lmerTest's `ranova()`). Subsets and defaults: `permanova` takes `'overall'` (default), `'terms'`, `'margin'`, `'onedf'`; `alpha_lm` all six, default `'margin'` for every model (2026-12-16, item 130; was `'terms'` for linear models); `da_lm` all six, default `'onedf'` (a discovery list wants an effect with a direction). `'joint'` and `'random'` are `*_lm()`-only. Another meaning, kept: the x axis of `plot_curve()` for rarefaction and extrapolation curves (`by = 'depth'`, `'coverage'`, ...), a plot argument of another kind of result | `permanova`, `alpha_lm`, `da_lm` |
| `statistic` | **(new, 2026-12-16, item 128; the owner's name)** which statistic a model's tests use: `'f'` (F- and t-tests, the default), `'lrt'` (likelihood-ratio chi-square tests of whole terms, of ML fits: `drop1(test = 'Chisq')`, `anova(m0, m1)`), `'wald'` (Wald chi-square tests of terms, `car::Anova()`, and z-tests of coefficients and contrasts), as car's `test.statistic`. Elsewhere `statistic` names a statistic's *value*: `alpha_cor()`'s and `alpha_table()`'s `statistic` column, `alpha_table()`'s `statistic_name` attribute, the `statistic` field of `test` results; same word, same sense, never both in one object (checked 2026-12-16: no other function has the argument). Results: the chi-square column is `chisq` (Wald) or `lrt` (likelihood ratio, as `by = 'random'`), the normal statistic `z` | `alpha_lm`, `da_lm`, `backward_select` (the tests of the fixed terms; item 129) |
| `alpha_random`, `keep` | **(new, 2026-12-16, item 129)** backward elimination's level for the random term (lmerTest's `alpha.random`, snake case: removed while its likelihood ratio p-value is above it; `NULL` keeps it, lmerTest's `reduce.random = FALSE`), beside `alpha` for the fixed terms (lmerTest's `alpha.fixed`; `forward_select()`'s `alpha`); and the fixed terms never dropped, as term labels (lmerTest's `keep`; splsda's old `keep`, a count, became `n_features` on 2026-11-18, so the name is free) | `backward_select` |
| `random_effects` | **(new, 2026-12-02, D6; an attribute, not an argument)** the random slopes' standard deviations and correlations per metric (or feature), in lme4's long layout (`as.data.frame(VarCorr())`: `var1`, `var2`, `sd_cor`) plus `singular`; replaces `random_sd` for models with random slopes (the user's choice of one data frame) | `alpha_lm`, `da_lm` |
| `breaks`, `n_classes`, `cutoff`, `progressive` | **(new, 2026-11-25, item 58)** distance classes' boundaries, or their number (equal widths; Sturges' rule by default); whether to test only the classes vegan's `cutoff` keeps; and a progressive multiple-testing adjustment (vegan's `progressive`), alongside `p_adjust` (which also takes vegan's `'sidak'` there). In `phylo_signal()` (2026-12-21, item 111) the classes are of phylogenetic distance, `n_classes` defaults to 50 (the papers' choice) and `cutoff` is always vegan's `TRUE` | `mantel_correlogram`, `phylo_signal` |
| `n_<unit>` | **an exact count** | `n_neighbors`, `n_starts`, `n_epochs`, `n_iters` (`pacmap`, item 88: a total, or PaCMAP's three phase lengths); planned `n_segments` (dca), `n_classes`, `n_landmarks`, `n_orthogonal` |
| `max_<unit>` | **a cap** (it may stop earlier) | `max_iters` |
| `tol` | a convergence tolerance | `mds`, `nmds`, `rpca`, `coda_lasso` (zeroSum's `precision`), `coda_lasso_pairwise` (glmnet's `thresh`), `splsda`, `splsda_tune` (mixOmics' `tol`: the squared change in the weights); `diablo`, `diablo_tune` (the largest squared change in any block's weights; item 95) |
| `init`, `learning_rate` | starting layout, step size | `tsne`, `umap`, `pacmap`; planned `largevis` |
| `mn_ratio`, `fp_ratio` | **(new, 2026-11-30, item 88)** PaCMAP's mid-near and further pairs per sample, as multiples of `n_neighbors` (PaCMAP's `MN_ratio`, `FP_ratio` in snake case) | `pacmap` |
| `kernel`, `epsilon`, `t` | **(new, 2026-11-28, item 70)** how a neighbour graph's links are weighted (`'gaussian'`, `'adaptive'`, `'umap'`), a Gaussian kernel's bandwidth in squared distance units (a number, or `'bgh'` to choose it; pydiffmap's name), and the diffusion time (each component scaled by its eigenvalue to the power `t`) | `diffusion_map` |
| `space` | **(new)** sample positions: coordinates, geographic distances, or spatial weights. In `moran_i()` (2026-11-25, item 59): a square matrix is spatial weights, a `dist` is distances and other tables (or column names of `data`) are coordinates; distances and coordinates become inverse-distance weights. In `dbmem()` (2026-11-26, item 78): coordinates or a `dist` only (a square matrix of weights is an error). In `geo_dist()` (2026-12-16, item 131): longitudes and latitudes only, in that order (a table of two columns, or two column names of `data`), whose great-circle or geodesic distances it returns as the `dist` the others take. In `distance_decay()` (2026-12-21, item 105): a `dist` (or square distance matrix), coordinates, or one value per sample (a time, a depth: absolute differences), as `mantel_correlogram()`'s `y` | `moran_i`, `dbmem`, `geo_dist`, `distance_decay` |
| `radius`, `units` | **(new, 2026-12-16, item 131)** the radius of the sphere of a haversine distance, in kilometres whatever `units` is (default 6371.0088, the Earth's mean radius; geosphere's `r`, in metres, defaults to the equatorial 6378137), and the units of geographic distances, `'km'` or `'m'`. `radius` had one earlier meaning, kept: `isomap()`'s neighbourhood radius, in the units of `dm` (the two never meet in one function) | `geo_dist` (both), `isomap` (`radius`) |
| `autocor` | **(new, 2026-11-26, item 78)** which Moran's eigenvector maps to keep, by the sign of their Moran's I: `'positive'`, `'negative'`, `'non-null'`, `'all'` (adespatial's `MEM.autocor`; replaces the plan's `moran_positive`) | `dbmem` |
| `style` | **(new, 2026-11-25, item 59)** how spatial weights are transformed: `'row'` (row-standardised), `'binary'`, `'variance'` (variance-stabilising), `'none'` (spdep's `style`, esda's `transformation`; not `standardize` or `transform`, which mean other things in `linda()` and `maaslin3()`) | `moran_i` |
| `numerator`, `denominator` | **(new, 2026-11-19)** features on the top and bottom of a log ratio (names, indices or a logical vector); `denominator = NULL` means the clr's geometric mean | `alr` (`denominator` only), `log_ratio`, `balance`, `rho_p`, `phi_s` (`denominator` only: one feature for an alr, or a set); the rank plots (`type = 'rank'`, item 46) of the DA plot methods and `plot.mieco_ord()`, the features to highlight; `log_ratio_features()` returns them as a list |
| `basis` | **(new)** an ILR basis or a sequential binary partition | `ilr` |
| `load` | **(new, 2026-11-19)** each sample's measured total microbial load: one finite value > 0 per sample (matched by name, else by position), or a column name of `data`, by the same `per_sample()` rule as `groups` | `qmp_scale`, `qmp_rarefy`, `dirmult_lm` (as its scale model) |
| `contrast` | **(new)** the samples compared, `c(treatment, reference)`; `reference = NA` pools all other samples | `dirmult_ttest`, `da_wilcoxon`, `da_ttest`, `alpha_wilcoxon`, `alpha_ttest` (as `c(group1, group2)`); `deseq2` (two levels of a factor of `formula`, no pooling; item 84); `limma_voom`, `limma` (as `deseq2`, item 87); `edger`, `edger_lrt` (item 93), `edger_exact` (as `metagenomeseq`: two groups, others' samples kept for the dispersions); `metagenomeseq` (two groups, no pooling: the other samples are left out before normalization; item 94) |
| `conf_level` | **(new, 2026-11-19)** the confidence level of an interval, strictly between 0 and 1 (as `t.test(conf.level)`, snake_case) | `dirmult_ttest`, `da_ttest`, `da_lm`; `plot.mieco_ancombc` (its forest plot's Wald intervals); `neutral_model` (the interval for m and the Wilson band); `plot_ternary` (its ellipses, item 54); `plot.mieco_ord` (its ellipses, item 68: a coverage level for the data and sd kinds; `NULL` for one sd or se); the power functions (item 83: Wilson's interval for a simulated power) |
| `zeros` | **(new, 2026-11-20; changed 2026-12-08)** a zero replacement to use instead of a pseudocount: one `replace_zeros()` id (`NULL`: none). Not with `pseudocount`. `da_sensitivity()` varies it, like the other settings in its `...` | `ancom`, `ancombc`, `ancombc2`, `da_wilcoxon`, `da_ttest`, `da_lm`, `fastancom`, `lefse`, `limma`, `linda`, `maaslin2` (the DA methods that take a table without zeros) |
| `crossed` | **(new, 2026-11-20)** a sensitivity analysis's design: `TRUE`, every combination of the settings varied, with pseudocounts and zero replacements as alternatives; `FALSE`, one at a time. After `...`, so it matches only exactly; no DA method may take this name. (Until 2026-12-08 the settings were plural grids here, `pseudocounts`, `zeros`, `scale_sds`; they are now the methods' own arguments, given several values in `...`.) | `da_sensitivity` |
| `zero_handling`, `corr_cut`, `outlier_pct`, `standardize` | **(new, 2026-11-20)** how zeros of counts are replaced before logs (`'adaptive'`, `'pseudocount'`, `'imputation'`; not `zeros`, a `replace_zeros()` method, which linda() also takes), the p-value cutoff of the adaptive choice, the proportion of each feature's high values winsorized, and whether numeric covariates are centred and scaled first (LinDA's `zero.handling`, `corr.cut`, `outlier.pct`, and its scaling of `meta.dat`) | `linda` |
| `detect_rate`, `ref_rate` | **(new, 2026-11-27, item 80)** a W cutoff as a proportion of the number of features (a feature with W at least `detect_rate` times it is declared differentially abundant), and the proportion of features, those with the smallest W, in the reference set that log fold changes are measured against (fastANCOM's `detect.rate`, `ref.rate`) | `fastancom` |
| `frac`, `adjust` | **(new, 2026-11-27, item 55)** zCompositions' names: the fraction of a detection limit that a zero becomes, strictly between 0 and 1 (`czm`'s `threshold / n`, and with `adjust` a feature's smallest observed proportion); and whether imputed values above that smallest proportion are lowered to `frac` of it. `delta` (mult) is the replaced value itself, as a proportion | `replace_zeros_czm`, `replace_zeros_gbm`, `replace_zeros_sq`, `replace_zeros_bl` |
| `var_equal` | **(new, 2026-11-20)** `TRUE` for Student's t-test with a pooled variance, `FALSE` (the default) for Welch's (as `t.test(var.equal)`, snake_case) | `da_ttest`, `alpha_ttest` |
| `fit_type`, `cooks`, `refit_outliers`, `min_replicates`, `independent_filter`, `reduced`, `lfc_threshold`, `shrink` | **(new, 2026-11-30, item 84)** DESeq2's settings: the dispersions' trend (`'parametric'`, `'mean'`; DESeq2's `fitType`); whether Cook's-distance outliers get p-value `NA` (`cooksCutoff` on/off); whether outliers are replaced and refitted, in cells of at least `min_replicates` samples (`minReplicatesForReplace`); independent filtering (`independentFiltering`); the reduced model of a likelihood ratio test (`reduced`); a log2 fold change threshold for the Wald tests (`lfcThreshold`); and log fold change shrinkage (`'none'`, `'apeglm'`; `lfcShrink(type)`). `test` there selects `'wald'` or `'lrt'` (as `ancom(sig_test)` selects its test), and `alternative` adds `'equivalence'` (`lessAbs`) to `'two.sided'`, `'greater'`, `'less'` | `deseq2` |
| `filter`, `span`, `trend` | **(new, 2026-11-30, item 87)** limma's and edgeR's settings: `filter = TRUE` keeps the features edgeR's `filterByExpr()` keeps (the others are reported with `NaN` and flagged; a different thing from `deseq2(independent_filter)`, which filters by p-values); `span` is the span of a lowess curve (voom's mean-variance trend; `NULL`: limma 4's adaptive choice), not a spatial or time span; `trend = TRUE` is limma-trend (a prior variance depending on each feature's mean, `eBayes(trend = TRUE)`). **Second meaning (2026-12-02, D5, the user's choice):** `alpha_lm(trend = 'day')` (and `da_lm()`, item 130), a variable's name, compares slopes along it (emmeans' `emtrends(var = )`); the value's type (a name, not TRUE / FALSE) keeps the two apart | `limma_voom` (`filter`, `span`), `limma` (`trend`), `edger`, `edger_lrt`, `edger_exact` (`filter`, item 93) |
| `abundance_trend` | **(new, 2026-12-01, item 93)** edgeR's `glmQLFit(abundance.trend)`: the prior quasi-dispersion depends on each feature's average log CPM (a weighted lowess, limma's `fitFDistUnequalDF1()`). Named apart from limma's `trend` because edgeR names it so, and so that `trend` keeps one meaning | `edger` |
| `robust` | **(new, 2026-12-01, item 93 follow-up)** edgeR's `glmQLFit(robust)`: estimate the empirical Bayes prior robustly, downweighting features whose quasi-dispersions are outliers (limma's `fitFDistUnequalDF1(robust = TRUE)`), each feature then with its own prior df. limma's own `robust` (`fitFDistRobustly()`) is not offered | `edger` |
| `shrink_positive`, `shrink_zero`, `css_offset`, `df_method` | **(new, 2026-12-01, item 94)** metagenomeSeq's settings: whether `fitFeatureModel()` shrinks the positive part's variances and group effects (`spos`) and the zero part's coefficients (`szero`); whether `fitZig()` adds the CSS scaling log2(s / 1000 + 1) to the count design (`useCSSoffset`); and the residual degrees of freedom given to the empirical Bayes step (`'modified'`: the effective samples minus the design columns; `'default'`: the samples minus the rank; `zigControl(dfMethod)`) | `metagenomeseq` (`shrink_positive`, `shrink_zero`), `metagenomeseq_zig` (`css_offset`, `df_method`) |
| `p_method`, `omnibus` | **(new, 2026-12-01, item 97)** how a test's p-value is computed when there are several ways (`mirkat()`: `'davies'` (exact), `'liu'`, `'moment'`, `'permutation'`; not `method`, which the tests keep for a correlation coefficient), and how the p-values of several distance matrices are combined into one (`'permutation'`: the minimum p-value by permutation; `'cauchy'`: the Cauchy combination test) | `mirkat` |
| `posthoc` | **(new, 2026-11-28, item 48)** which pairwise procedure follows an omnibus test with `pairwise = TRUE`: `'dunn'` (Dunn's z-tests on the overall ranks, the default) or `'kruskal'` (the test rerun on each pair's samples, QIIME 2's) | `alpha_kruskal` |
| `part_weights`, `ilr_weights` | **(new)** PhILR's taxon and balance weights | planned `philr` |
| `subjects`, `states` | **(new)** per-sample subject ids and time points / conditions (numeric time points for the longitudinal functions), by the same `per_sample()` rule as `groups` | `first_differences`, `first_distances`, `volatility`, `nmit` (2026-11-24, item 56), `feature_volatility` (item 63), `subject_summary` (D4, 2026-12-02: `states` only for measures over time; the docs define a subject as whatever was sampled repeatedly, the user's choice over `series`, `units`, `id`); `subjects` also `dysbiosis_score` (item 106: the controls of a sample's own subject are left out of its score; optional); planned `ctf` |
| `treatment`, `time`, `control`, `plots` | **(new, 2026-11-25, item 57)** each sample's treatment and time point, by `per_sample()`'s rule (time points are categories, so not `states`, which the longitudinal functions take as numbers); the control treatment (a level of `treatment`); and the experimental units whose series of samples are permuted whole (permute's `Plots(strata = )`). **`control` with `groups`** (2026-12-21, item 106): the value of `groups` that marks the control samples, one value, required, no default (a logical `groups` takes `control = TRUE`); schema type `levels` of `groups`, `max_n` 1 (`CONTROL_OF_GROUPS` in `R/schema_specs.r`) | `principal_response_curves`; `control` with `groups`: `dysbiosis_score` (item 106), `percentile_norm` (item 114: every other value of `groups` is a case) |
| `baseline`, `replicates` | **(new, 2026-11-24)** the state that every other is compared with (`NULL`: consecutive states), and what to do with a subject's several samples at one state (`'error'`, `'drop'`, `'random'`; q2-longitudinal's `replicate_handling`) | `first_differences`, `first_distances` |
| `matrix_norm` | **(new, 2026-11-24)** the norm of a matrix difference (`'frobenius'`, `'nuclear'`); not `norm`, which normalizes counts | `nmit` |
| `n_bootstraps` | **(new, 2026-11-24)** an exact count of bootstrap resamples (`n_<unit>` rule) | `volatility`, `feature_volatility` |
| `test_permutations` | **(new, 2026-12-21, item 104)** the number of permutations of a test that a function runs beside `permutations` of another kind (`varpart_hierarchical()`: the test of each individual importance, where `permutations` estimates CCA's adjusted R-squared, as in `varpart()`); `0`: no test | `varpart_hierarchical` |
| `adjusted` | **(new, 2026-12-21, item 104)** whether a partition is of the adjusted R-squared (`TRUE`) or of R-squared itself (rdacca.hp's `type = 'adjR2'` / `'R2'`) | `varpart_hierarchical` |
| `test_size` | **(new, 2026-11-26, item 63)** the fraction of samples held out of a model to measure its accuracy on (scikit-learn's and q2's `test_size`; `0`: none) | `feature_volatility` |
| `rfe`, `rfe_step`, `rfe_folds` | **(new, 2026-11-26, item 63)** recursive feature elimination with cross-validation (scikit-learn's RFECV; q2's `optimize_feature_selection`): whether to run it, how many features to drop each round (a fraction below 1 or a count; q2's `step`), and its number of folds (q2's `cv`; not `n_folds`, which is the forest's own cross-validation) | `feature_volatility` |
| `backward` | **(new, 2026-11-26, item 69 follow-up)** whether to simplify a regression model by backward elimination of terms (Lichstein 2007), with `alpha` as the level a term's p-value must reach to stay (as `forward_select()`'s `alpha` for adding one) | `mantel_regression` |
| `fit` | **(new)** a fitted result given to a post-hoc test | planned `ancombc_*` |
| `family`, `l1_ratio`, `lambda`, `n_lambdas`, `lambda_min_ratio` | **(new, 2026-11-19; exist 2026-11-27, item 74)** the outcome distribution (`'gaussian'`, `'binomial'`; `NULL` chooses from `y`), elastic-net mixing (1 = lasso), and the penalty path | `coda_lasso`, `coda_lasso_pairwise`; `family` also `alpha_gam` (item 134: `'gaussian'`, `'gamma'`, `'beta'`, `'poisson'`, `'nb'`, each with its link, mgcv's families) |
| `n_knots`, `isotropic`, `bs`, `fx`, `select` (GAM), `weights` (prior), `n_grid`, `hull`, `keep_gam` | **(new, 2026-12-16, item 133)** a GAM surface over two ordination axes (`ord_surface()`, vegan's `ordisurf()`): the smooth's basis dimension, mgcv's `k` (vegan's `knots`; `n_<unit>` rule; 0 to 2 for trend surfaces); one smooth equally smooth in every direction (`s()`) or a tensor product (`te()`); the basis by mgcv's name (`"tp"`, ...; not `basis`, which is `ilr()`'s); fixed degrees of freedom (mgcv's `fx`); mgcv's double penalty (`select`: a second meaning beside `coda_lasso(select)`'s choice of lambda, kept because mgcv and vegan both call it so; the two never meet in one function); prior weights, one per sample (a column of `data` or values; `NULL` takes a `cca()`'s own sample weights, as vegan; `mrpp(weights)` are group weights, another meaning); grid points along each axis (vegan's `npoints`); whether the grid stops at the samples' hull; and whether to keep the fitted `gam` objects (as `keep_forest`). With `family` (the glossary's) and `method` (mgcv's smoothness criteria, `'REML'`, `'GCV.Cp'`, ...: see `method` (other)). Its plot takes `variable` (which variable's surface), `levels` and `n_levels` (contour's `levels` and vegan's `nlevels`), `labels` (`TRUE` / `FALSE`) and `add` | `ord_surface`, `plot_contour` |
| `method`, `select`, `gamma` (GAMs) | **(new, 2026-12-16, item 134)** mgcv's own names, which GAM users type: how the smoothness is chosen (`'REML'`, `'ML'`, `'GCV.Cp'`; the result attribute is `smoothing_method`, as `method` is every alpha test's id), whether each smooth may be shrunk away (`select = TRUE`, a logical), and the multiplier of the degrees of freedom in the smoothness criterion (`gamma` > 0). Each name means something else elsewhere: `select`, `coda_lasso()`'s choice of lambda (`'min'`, `'1se'`); `gamma`, `species_accumulation()`'s pool estimate; `method`, a correlation or a wrapper's method. They never meet in one function | `alpha_gam` |
| `n_folds`, `folds`, `select` | **(new)** cross-validation: a fold count or a per-sample fold vector (overrides `seed`), and which λ to report (`'min'`, `'1se'`) | `random_forest` (`n_folds`, `folds`; exists, 2026-11-25); `coda_lasso`, `coda_lasso_pairwise` (all three; 2026-11-27); `splsda_tune` (`n_folds`, `folds`; `folds` may also be a matrix, one column per repeat; 2026-11-30, item 85); `diablo_tune` (the same, 2026-12-01, item 95); `conqur`, `conqur_tune` (`n_folds`: the logistic lasso's; 2026-12-01, item 99) |
| `n_features` (sparse models), `n_repeats`, `prediction`, `measure` | **(new, 2026-11-30, item 85)** the number of features each component keeps (mixOmics' `keepX`; one per component, or a grid to tune: a vector for every component or a list of one per component), how many times cross-validation is repeated with new folds (mixOmics' `nrepeat`), how a held-out sample is assigned to a group (`'max'`, `'centroids'`, `'mahalanobis'`: mixOmics' `dist`), and the error to minimize (`'ber'`, `'overall'`: mixOmics' `measure`) | `splsda`, `splsda_tune`, `predict.mieco_splsda`; `diablo`, `diablo_tune`, `predict.mieco_diablo` (item 95: `n_features` is a list with one element per block, each as for `splsda`, `NULL` for every feature; in `diablo_tune()` each block's element may also be a list of per-component grids) |
| `measure` (`subject_summary`) | **(new, 2026-12-02, D4)** the number each subject's samples are reduced to: `'mean'`, `'slope'`, `'auc'` (area under the curve over the follow-up time), `'change'` (from `baseline`). A different meaning from `splsda()`'s `measure` (the error to minimize); each function documents its own | `subject_summary` |
| `design`, `vote` | **(new, 2026-12-01, item 95)** how strongly the blocks of a multi-block model are linked (a number in [0, 1] for every pair, `'full'`, `'null'`, or a symmetric matrix; mixOmics' `design`), and how blocks' predicted groups are combined (`'weighted'`, `'majority'`: mixOmics' `WeightedVote` / `MajorityVote`, `weighted`) | `diablo`, `diablo_tune`, `predict.mieco_diablo` |
| `y` | **(item 62, 2026-11-25)** what a supervised model predicts: one value per sample or a column name of `data` (a factor, character or logical `y` → classification; numeric → regression) | `random_forest`; `coda_lasso`, `coda_lasso_pairwise` (two classes → binomial, numeric → gaussian) |
| `standardize` (penalized fits) | **(item 74, 2026-11-27)** penalize each coefficient in proportion to its column's sd, as if the columns were scaled (glmnet's and zeroSum's `standardize`); coefficients stay on the original scale. (In `linda()`, `standardize` scales the covariates; both are "scale before fitting".) | `coda_lasso`, `coda_lasso_pairwise` |
| `n_trees`, `max_features`, `min_samples_leaf`, `min_samples_split`, `max_depth`, `criterion`, `class_weight`, `max_samples` | **(item 62, 2026-11-25)** a random forest's settings, scikit-learn's names (`n_trees` for its `n_estimators`, by the `n_<unit>` rule): trees per forest; features per split (a count, a fraction below 1, `'sqrt'`, `'log2'`, `'all'`; a vector is a grid); fewest samples per leaf (a vector is a grid) and per split; depth limit; impurity (`'gini'`, `'entropy'`, `'squared_error'`); class weights (`'balanced'`, `'balanced_subsample'`, or named weights); bootstrap size (a count or a fraction below 1) | `random_forest`; `feature_volatility` (`n_trees`, and the others through `...`) |
| `importance`, `keep_forest` | **(item 62, 2026-11-25)** which feature importances to compute (`'impurity'`, `'permutation'`, `'both'`), and whether to keep the fitted model in the result for `predict()` | `random_forest`; `feature_volatility` (`'impurity'` or `'permutation'`: what ranks the features) |
| `sources`, `sink_depth` | **(new)** per-sample source-environment labels (`NA` marks a sink), and the sinks' rarefaction depth (`depth` is the sources', as in `rarefy`) | `sourcetracker` (exists); `sources` also planned `feast` |
| `n_restarts`, `n_burnin`, `thin`, `loo`, `features` | **(new)** the Gibbs schedule (independent chains, passes before the first draw, passes between draws), leave-one-out over environments, and per-feature output. `n_burnin` and `thin` replace SourceTracker's `burnin` and `delay` (the user's choice, 2026-11-20): `n_burnin` is an exact count (`n_<unit>` rule) and `thin` is the usual MCMC term | `sourcetracker` (exists) |
| `n_types` | **(new, 2026-11-20)** the candidate numbers of community types (a single value fixes it) | `enterotype`, `dmm` |
| `ch` | **(new, 2026-11-20)** the form of the Calinski-Harabasz index: `'medoids'` (clusterSim's, as in Arumugam et al.'s script) or `'centroids'` (the distances' pseudo-F) | `enterotype` |
| `centroids` | **(new)** reference type profiles to classify against: a types × features matrix, types named in the row names | `valencia` |
| `pool` | **(new, 2026-11-24, item 51)** a count table defining the source metacommunity (Burns et al.'s `pool`): each feature's mean relative abundance is its share of the pool's counts; matched to `counts`' features by name | `neutral_model` |
| `totals` | **(new, 2026-11-24)** each sample's total read count, by which its counts are divided instead of its sum (VALENCIA's `read_count`); one per sample, by name or position | `valencia` |
| `eta`, `nu` | **(new, 2026-11-27, item 66)** the shape and rate of a Gamma prior on every Dirichlet parameter (DirichletMultinomial's values, 0.1 and 0.1, by default) | `dmm` |
| `criterion` (community types) | **(2026-11-27, item 66)** which model-selection criterion chooses the number of types, the smallest winning: `'laplace'`, `'aic'` or `'bic'` (random_forest's `criterion` is its impurity, above; the meanings never meet in one function) | `dmm` |
| `criterion` (backward elimination) | **(2026-12-16, item 129)** the same sense as `dmm()`'s, a model-selection criterion: `'p_value'` (drop the least significant term while its p-value is above `alpha`), `'aic'` or `'bic'` (drop the term whose removal lowers the criterion most, while it doesn't raise it; `stats::step()`'s `k`) | `backward_select` |
| `q` | **(new, 2026-11-24)** the order of a Hill number or of Rényi's or Tsallis's entropy: a single number ≥ 0, `Inf` allowed; default 2, as scikit-bio's `order` (vegan's `scales`) | `hill`, `renyi`, `tsallis`, `hill_phylo` (item 91), `alpha_div`, `alpha_div_rarefied`, `rarefaction_curve` |
| `theta` (BWPD) | **(new, 2026-11-30, item 91)** the exponent of BWPD's balance weights, a single number in [0, 1] (McCoy & Matsen's θ, guppy's `--theta`; scikit-bio's `weight`); default 0.5. `composition_power()`'s `theta` is the Dirichlet-multinomial overdispersion (below); the meanings never meet in one function | `bwpd`, `alpha_div`, `alpha_div_rarefied`, `rarefaction_curve` |
| `bias_corrected` | **(new, 2026-11-24)** Chao1's bias-corrected form (`TRUE`, the default, as scikit-bio) or the classic one (`FALSE`), as scikit-bio's `bias_corrected`. For Chao2 (item 75, the user's choice) the default is `FALSE`, vegan's and iNEXT's classic form; `species_pool_accumulation()`'s `NULL` is vegan's choice per data type | `chao1`, `alpha_div`, `alpha_div_rarefied`, `species_pool`, `species_pool_accumulation` |
| `conc` | **(new, 2026-11-24)** each sample's DNA concentration before sequencing (any quantity proportional to the input DNA; only its inverse relation with a contaminant's frequency matters): finite and > 0, matched by name, else by position, or a column name of `data` (`per_sample()`'s rule). Kept as decontam's name rather than reusing `load` (a measured total microbial load used as a scale), the user's choice | `decontam`, `plot_frequency` |
| `neg` | **(new, 2026-11-24)** which samples are negative controls: logical, `TRUE` a control, `NA` left out of the tests; by `per_sample()`'s rule | `decontam`, `decontam_not`, `plot_frequency` |
| `batch`, `batch_combine` | **(new, 2026-11-24)** per-sample batches (sequencing run, extraction plate) scored separately, by `per_sample()`'s rule; and how a feature's per-batch scores are combined (`'minimum'`, `'product'`, `'fisher'`: decontam's `batch.combine`, snake case). In batch correction (item 53), the batches whose effects are removed: at least two, a factor's levels in order, else the sorted values | `decontam`, `mmuphin`, `combat`, `combat_seq`, `conqur`, `conqur_tune`, `batch_correct`; `percentile_norm` (item 114) also takes one batch, and `NULL` for all the samples as one |
| `zero_inflation` | **(new, 2026-11-24, item 53)** leave zeros out of every fit, so a feature is adjusted only in the batches it is present in, and zeros stay zero (MMUPHin's `control$zero_inflation`) | `mmuphin` |
| `parametric`, `mean_only`, `ref_batch` | **(new, 2026-11-24, item 53)** ComBat's parametric (`TRUE`) or non-parametric empirical Bayes priors (sva's `par.prior`); adjust only the batches' means (`mean.only`); the batch left unchanged that the others are adjusted to (`ref.batch`; ConQuR's `batch_ref`; `reference` is avoided, §5) | `combat`; `ref_batch` also `conqur` (default `NULL`: the first batch, item 99) and `conqur_tune` (the candidates) |
| `min_prevalence`, `min_controls` | **(new, 2026-12-21, item 114)** percentile normalization's filters (q2-perc-norm's `otu_thresh` and `n_control_thresh`): a feature is normalized in a batch when it is non-zero in at least `min_prevalence` (a share, inclusive) of the batch's controls or of its cases; a batch needs at least `min_controls` controls (fewer is an error). `min_prevalence` also names MaAsLin 2's filter (§6), where it is a share of all samples | `percentile_norm` |
| `shrink`, `shrink_disp`, `n_shrink_features` | **(new, 2026-12-01, item 99)** ComBat-seq's empirical Bayes shrinkage of the batch effects (sva's `shrink`), of the dispersions too (`shrink.disp`), and the number of other features drawn at random for each feature's shrinkage (`gene.subset.n`; `NULL`: all) | `combat_seq` |
| `logistic_lasso`, `quantile_type`, `simple_match`, `lambda_quantile`, `interpolate`, `delta`, `taus`, `libsize` | **(new, 2026-12-01, item 99)** ConQuR's fitting options, under its own names except `interpolate` (its `interplt`) and `libsize` (`ConQuR_libsize()`'s model, as a flag); `taus` the quantile levels; `delta` the interpolation window's exponent. In `conqur_tune()` each takes several candidate values (ConQuR's `*_pool`) | `conqur`, `conqur_tune` |
| `prevalence` | **(new, 2026-12-01, item 99)** increasing band edges in [0, 1] of taxon prevalence, tuned separately (ConQuR's `frequencyL`, `frequencyU`, `cutoff` as one vector) | `conqur_tune` |
| `threshold` | a cutoff. In the networks, an association cutoff; in `decontam()` and `decontam_not()` (2026-11-24), a **score** cutoff with decontam's strict `<` (a feature is called when its score is below it; the frequency score is a heuristic, not a p-value, so not `alpha`), two values for `method = 'either'` / `'both'`; in `dbmem()` (2026-11-26), the truncation **distance** (pairs within it are neighbours; `NULL` for the minimum spanning tree's longest edge); in `replace_zeros_czm()` (2026-11-27, item 55, zCompositions' name), a zero's upper limit **in reads** (above 0, at most 1; the limit is `threshold / n`) | `assoc_network`, `assoc_pairs`, `decontam`, `decontam_not`, `dbmem`, `replace_zeros_czm` |
| `subgroups`, `same_subgroups`, `min_subgroup` | **(new, 2026-11-24)** subclasses within the `groups` classes, by `per_sample()`'s rule (LEfSe's `-s`); whether to compare only same-named subgroups (`-e`); the size under which a subgroup is compared by its median alone (`--min_c`) | `lefse` |
| `total` | **(new, 2026-11-24)** each sample is rescaled to sum to this (`NULL`: as given); `norm` takes names, not a target sum. **Second meaning (2026-12-17, item 136):** in `filter_features()`, the least a feature's total over the samples may be, by the rule of `detection` and `prevalence`: a fraction (above 0, below 1) is a share of the table's total (microViz's `min_total_abundance`, QIIME 1's `min_count_fraction`), 1 or more the feature's sum in the table's units (QIIME 2's `--p-min-frequency`), inclusive; `0` no condition. A sum, where `lefse()`'s is a target; the two never meet in one function | `lefse`; `filter_features` |
| `wilcoxon`, `wilcoxon_alpha` | **(new, 2026-11-24)** whether to run LEfSe's Wilcoxon step, and its level (LEfSe's `--wilc`, `-w`) | `lefse` |
| `lda_threshold`, `n_bootstraps`, `boot_fraction`, `one_against_one` | **(new, 2026-11-24)** LEfSe's LDA-score cutoff (strict `>`, `-l`), bootstrap count and subsample fraction (`-b`, `-f`), and the multi-class rule (`-y`) | `lefse` |
| `features` | in `plot_frequency()` (2026-11-24), **which** features to draw (names, indices or a logical vector, as `numerator`); not `sourcetracker(features = TRUE)`'s per-feature output switch | `plot_frequency` |
| `depths`, `n_depths`, `max_depth` | **(new, 2026-11-24, item 38)** the depths of rarefaction curves (whole numbers ≥ 1; plural, since `depth` is one depth per sample), the number of points in the default grid (`n_<unit>` rule; q2's `steps`), and the largest depth computed (q2's name) | `rarefaction_curve`, `hill_extrapolation` (iNEXT's `size`, `knots`, `endpoint`); `depths` also `composition_power` (item 83: the reads of each simulated sample, HMP's `Nrs`) |
| `analytic` | **(new, item 38)** which metrics to compute in closed form: `NULL` (those that have one), `TRUE` (all, an error if one has none) or `FALSE` (resample all) | `rarefaction_curve`; `alpha_power` (item 83: the power of a test, in closed form or by resampling the pilot) |
| `sizes`, `effect_size`, `power`, `replace`, `df` | **(new, 2026-11-29, item 83)** the study sizes a power analysis evaluates, as the number of samples in **each** group (a vector, or a matrix with one column per group for unequal designs; the user chose `sizes` over scikit-bio's `min_counts` / `max_counts` / `counts_interval`); Cohen's d or f for a closed-form power (Evident's term); a target power to solve the size for; whether subjects are drawn with replacement (micropower's bootstrap; `FALSE`, scikit-bio's, by default); and which degrees of freedom a chi-square critical value takes (`'hmp'`, `'test'`) | `permanova_power`, `alpha_power`, `composition_power` (`df`) |
| `pi`, `theta` | **(new, item 83)** each group's mean proportions (a groups x taxa matrix) and overdispersion, the Dirichlet-multinomial parameters (HMP's `group.pi`, `group.theta`) | `composition_power` |
| `coverage` | **(new, item 38)** a target sample coverage in (0, 1], for coverage-based rarefaction (Chao & Jost 2012); exclusive with `depth`. Also the level of `hill_standardize()` (item 64), with `depth` its alternative | `rarefy`, `hill_standardize` |
| `n_bootstraps` | **(new, 2026-11-27, item 64)** the number of bootstrap replicates of Chao et al.'s (2014) Appendix G (iNEXT's `nboot`; `0`: no intervals). The plan's name; `n_bootstraps` (q2-longitudinal) and `n_bootstraps` (LEfSe's `-b`) count other bootstraps | `hill_extrapolation`, `hill_standardize` |
| `incidence` | **(new, 2026-11-30, item 89)** `TRUE` for incidence data: each group of samples (`groups`) is one assemblage and its samples the sampling units (iNEXT's `datatype = 'incidence_raw'`); `FALSE`, each sample's reads (`'abundance'`). The depth arguments then count samples | `hill_extrapolation`, `hill_standardize` |
| `n` | **(new, 2026-11-24, item 46)** in `log_ratio_features()`, how many features to take from **each** end of a ranking (a whole number ≥ 1; Qurro's autoselection count). Not `n_features`, which the DA plots use for how many to show | `log_ratio_features` |
| `index`, `n_sites` | **(new, 2026-11-24, item 52)** the family of a partition of beta diversity (`'sorensen'`, `'jaccard'`, `'bray'`, `'ruzicka'`: betapart's `index.family`; not `family`, which is an outcome distribution), and how many samples each random draw takes (betapart's `sites`; with `n_draws`, betapart's `samples`) | `beta_partition`, `beta_partition_multi` |
| `index` (association) | **(item 50, 2026-11-24)** the association index of `indicator_species()`: `'indval_g'`, `'indval'`, `'r'`, `'r_g'` (indicspecies' `func` in snake case; not `func`, which the registries use for a function, nor `method`). The same sense as `beta_partition(index)`: which index to compute | `indicator_species` |
| `min_order`, `max_order`, `combinations` | **(new, item 50)** the smallest and largest number of groups in a combination of groups (multipatt's `min.order`, `max.order`; `max_order = 1` is its `duleg = TRUE`), and the combinations considered, by name (`'a+b'`) or id (multipatt's `restcomb`) | `indicator_species` |
| `negative` | **(new, item 50)** whether a negative association can be a feature's best (multipatt's `allow.negative`; correlation indices only) | `indicator_species` |
| `type` | the kind of plot of a `plot()` method; `'rank'` (item 46) on DA results and ordinations. On `plot.mieco_ord()`, any value but `'samples'` and `'rank'` goes on to `plot.default()` (`type = 'n'`) | `plot.*` |
| `feature_groups`, `n_feature_groups` | **(new, 2026-11-24, item 47)** each feature's higher-level group (e.g. its phylum; the feature-side counterpart of `groups`): one value per feature, matched by name when named by every feature, else by position, `NA` = `"Unassigned"`; and how many groups to draw (`n_<unit>` rule) | `plot_composition`; `feature_groups` also `plot_abundance` (item 43), as a colour bar beside the rows |
| `parts` | **(new, 2026-11-26, item 54)** the three parts of a ternary plot (the CoDa term): a selector of exactly 3 features (names, indices or a logical vector, `feature_set()`'s forms), or a list of 3 selectors whose features are summed (amalgamation), one of which may be `NA` for every other feature | `plot_ternary` |
| `center` | **(new, item 54)** centre compositions by perturbation with the inverse of their closed geometric mean (R's spelling, as `scale(center =)`) | `plot_ternary` |
| `n_patterns` | **(new, 2026-11-27, item 60)** how many zero patterns a plot draws, the most frequent first (`n_<unit>` rule; with `n_features`, the features drawn) | `plot.mieco_zero_pattern` |
| `ellipses` | **(new, item 54; widened by item 68)** which ellipse to draw around each group: `'none'`, `'confidence'` (Hotelling's region for the mean), `'prediction'`, `'data'`, `'data_t'` (robust), `'sd'`, `'se'` or `'ehull'` (vegan's kinds), at `conf_level`; unique prefixes accepted. In ilr coordinates for `plot_ternary()`; intervals on a one-axis strip chart | `plot_ternary`, `plot.mieco_ord` |
| `hulls`, `spiders` | **(new, 2026-11-28, item 68)** plural like `ellipses`, vegan's words: draw each group's convex hull (`TRUE`/`FALSE`), and join each sample to its group's centre (`FALSE`, `TRUE` = `'centroid'`, `'median'`) | `plot.mieco_ord`, `plot_ternary` |
| `fill` | **(new, item 68)** fill ellipses and hulls in the group's colour under the points: `FALSE`, `TRUE` (opacity 0.25) or an opacity in [0, 1] (vegan's `draw = "polygon"` with `alpha`) | `plot.mieco_ord`, `plot_ternary` |
| `grid` | **(new, item 54)** whether to draw gridlines (`TRUE`/`FALSE`) | `plot_ternary` |
| `heatmap` | **(new, item 47)** also draw a heatmap (of centred clr values) below a plot | `plot_composition` |
| `clust` | how to order samples from their distances: an `hclust()` linkage, `'pcoa'`, or `'none'`/`FALSE`; `plot_composition()` (item 47) orders by Aitchison distances with it, with the same values; `plot_abundance()` (item 43) orders both its samples (by `metric` or `dm`) and its features (Euclidean distances of the drawn rows) with it | `beta_div` and the metric functions, `vlr`, `rho_p`, `phi_s`, `sparcc`, `plot_composition`, `plot_abundance` |
| `annotations` | **(new, 2026-11-28, item 43)** colour bars of sample metadata above a heatmap's columns (pheatmap's `annotation_col`, seaborn's `col_colors`): names of columns of `data`, or a data frame with one row per sample | `plot_abundance` |
| `rank` | **(new, item 43)** how the top features are chosen (ampvis2's `measure`): `'mean'`, `'median'` or `'max'` relative abundance, or `'prevalence'` | `plot_abundance` |
| `col_scale` | **(new, item 43)** how values map to colours: `'log'` (log10), `'sqrt'`, `'linear'` (not `scale`, which means standardizing features, nor `transform`, which `maaslin3()` uses) | `plot_abundance` |
| `dendrogram` | **(new, item 43)** draw the trees of the clustered axes (`TRUE`/`FALSE`) | `plot_abundance` |
| `group_means`, `cell_values`, `other` | **(new, item 43)** one column per group, the mean of its samples (ampvis2's `group_by`); print each cell's value (ampvis2's `plot_values`); add a row `"Other"` for the features not drawn (ampvis2's `showRemainingTaxa`) | `plot_abundance`; `other` also `filter_features` (item 132: a feature `"Other"`, the sum of the features dropped) |
| `weighted` | **(new, 2026-11-27, item 72)** weight a phylogenetic mean (MPD, MNTD) by the taxa's abundances (picante's `abundance.weighted`, phylocom's `-a`); not UniFrac's weighting. The observed metrics instead have fixed-weighting ids (`weighted_mpd()`, `weighted_mntd()`, as `weighted_unifrac()`), the user's choice | `mpd_ses`, `mntd_ses`, `beta_nti` (item 73; the observed beta metrics have fixed-weighting ids, `weighted_beta_mpd()`, `weighted_beta_mntd()`); `assoc_network_robustness` (item 77: the extinction rule's abundance weights, Yuan et al.'s `abundance.weighted`) |
| `null_model`, `n_swaps` | **(new, item 72)** how a null community is made (picante's `null.model` names in snake case: `'taxa_labels'`, `'richness'`, `'frequency'`, `'sample_pool'`, `'phylogeny_pool'`, `'independent_swap'`, `'trial_swap'`, plus `'exact'`), and the exact number of swaps from the observed table to each null table (picante's `iterations`; `n_<unit>` rule). The number of null communities is `n_draws` | `mpd_ses`, `mntd_ses`; `assoc_cohesion` (item 77: `'taxa_shuffle'`, `'row_shuffle'`) |
| `edge_labels` | **(new, 2026-11-29, item 81)** whether node labels belong to the branch above their node (support values) and move with it when a tree is rerooted (`TRUE`; ape's `edgelabel`, phangorn's `node.labels = "support"`), or stay with their nodes (`FALSE`, the default) | `root_midpoint` |
| `tips`, `root` (trees) | **(new, 2026-12-15)** the tips a tree is pruned to (labels, or a count table whose feature names are used; ape's `keep.tip(tip)`), and where the pruned tree is rooted: `'mrca'` (the default: the kept tips' most recent common ancestor, as ape and phyloseq prune) or `'keep'` (the tree's own root, with the stem down to that ancestor). `root` is a choice, not a logical, so that `'midpoint'` could join it | `prune_tree` |
| `model`, `fit`, `log_space`, `similarity`, `compare` | **(new, 2026-12-21, item 105)** a distance-decay model's shape (`'linear'`, `'exponential'`, `'power'`) and how the curved ones are fitted (`'ols'`: least squares on log similarity; `'glm'`: a Gaussian GLM with a log link, betapart's estimates). `fit` here is a choice, a second meaning beside the glossary's "a fitted result given to a post-hoc test" (the plan's decision, 2026-12-21; the value's type keeps them apart). `log_space`: x is log10 distance; `similarity`: fit 1 - d (`FALSE`: d); `compare`: compare the groups' slopes (Z_dep, with `n_draws` site-block bootstrap draws and `p_adjust`) | `distance_decay` |
| `gradient`, `min_split`, `permute`, `change_point`, `min_purity`, `min_reliability` | **(new, 2026-12-15, item 125)** TITAN's settings: each sample's value of the environmental gradient (a number per sample, or a column of `data`; `tsne()`'s `gradient`, exact or Barnes-Hut, is a different thing, and the two never meet in one function); the fewest samples on either side of a split (TITAN2's `minSplt`); how permutations are drawn (`'split'`: each split apart, TITAN2's; `'gradient'`: one permutation of the samples along the gradient serves every split); whether a feature's change point is its largest z or largest IndVal (`imax`); and the smallest purity and reliability of an indicator (`pur.cut`, `rel.cut`). `index` takes `indicator_species()`'s `'indval_g'` and `'indval'` (TITAN2's `ivTot` FALSE and TRUE) | `titan` |
| `values` | **(new, 2026-11-30, item 92)** values to show on a tree's nodes: numeric (a diverging scale) or categorical (a factor, character or logical vector), named by tip and node labels or one per node in node-number order; or a `lefse()` result, for LEfSe's overlays | `plot_tree` |
| `type` (trees) | **(item 92, 2026-11-30)** the layout of `plot_tree()`: `'phylogram'`, `'cladogram'` (tips aligned), `'slanted'`, `'dendrogram'`, `'circular'`, `'radial'` (circular, tips aligned), `'unrooted'` (equal-angle). The user's choice (2026-11-30, after a first version with `align_tips` and `layout`). `plot.mieco_lefse(type =)` takes `'bar'` or any of these | `plot_tree`, `plot.mieco_lefse` |
| `node_labels`, `clade_labels` | **(new, item 92)** how many internal nodes to name, the largest absolute values first (a count, as `labels`); and the depths (ranks) whose highlighted clades are shaded and named (LEfSe's `labeled_start_lev` to `labeled_stop_lev`) | `plot_tree` |
| `limits` | **(new, 2026-12-01, item 102)** the interval (-u, u) that every balance axis of a CoDa-dendrogram stands for, as `c(-u, u)`; `NULL`: from the data (the largest absolute 5% or 95% quantile, made round by `pretty()`). compositions calls it `range`, which reads as `base::range()` | `coda_dendrogram` |
| `horiz` | **(new, item 102)** draw a CoDa-dendrogram's features as rows (`TRUE`, Pawlowsky-Glahn & Egozcue 2011's orientation) or along the bottom (`FALSE`, compositions'); the sense of base R's `barplot(horiz)` and `plot.dendrogram(horiz)`. The user's choice to offer both (2026-12-01) | `coda_dendrogram` |
| `type` (CoDa-dendrogram) | **(item 102)** what is drawn on each balance's axis: `'boxplot'` (quantile box plots, compositions' default) or `'mean'` (the partition, means and variances only) | `coda_dendrogram` |
| `taxonomy` | **(new, item 92)** a taxonomy table (one column per rank, highest first; rows matched by name, an `.otu` column, or position), `";"`-separated lineage strings, or `TRUE` for the table in a phyloseq, rbiom or (Tree)SummarizedExperiment object; its clades are tested instead of the features | `lefse` |
| `null_model` (count tables) | **(item 82)** how a null count table is made: `'quasiswap_count'` (both margins and the fill; vegan's `commsim` name, also accepted as EcolUtils' `'quasiswap'`) or `'r2dtable'` (both margins). Item 90's binary models (`'curveball'`, `'r0'`, ...) join the same argument of `nodf_test()`. With `n_draws` null tables and `conf_level` for the interval of null values | `niche_breadth_test` |
| `null_model` (presence-absence tables) | **(item 90)** vegan's `commsim` names for binary null tables: `'r00'`, `'r0'`, `'r1'`, `'r2'`, `'c0'`, `'curveball'` (default), `'quasiswap'`, and item 72's `'independent_swap'`, `'trial_swap'` (vegan's `'swap'`, `'tswap'` accepted); vegan's quantitative `'r00_samp'`, `'r0_samp'`, `'c0_samp'`, `'swsh_samp'` are accepted as the binary model whose positions they use (the values are then dealt freely, within rows or within columns by the model). `n_swaps` counts curveball trades too | `nodf_test` |
| `order` (nestedness) | **(new, item 90)** sort samples and features by decreasing fill before scoring (`TRUE`, vegan's `nestednodf(order)`), or use the table's order (`FALSE`); not `ord`, an ordination | `nodf`, `weighted_nodf`, `nodf_test` |
| `wbinary` | **(new, item 90)** WNODF counts ties (x_a >= x_b) as nested, vegan's `nestednodf(wbinary)` | `weighted_nodf`, `nodf_test` |
| `resources` | **(new, item 82)** how much of the resource each state offers, q_j, one positive number per state (rescaled to sum 1), for Hurlbert's B' and Feinsinger's PS (MicroNiche's "proportion of the environmental parameter") | `niche_breadth`, `niche_breadth_test` |
| `index` (niche breadth) | **(item 82)** which niche breadth index: `'levins'`, `'levins_std'`, `'shannon'`, `'hurlbert'`, `'feinsinger'`, `'occurrence'`; the same sense as `beta_partition(index)` (spaa's and EcolUtils' `method`) | `niche_breadth`, `niche_breadth_test`, `niche_breadth_community` |
| `breadth` | **(new, item 82)** each feature's niche breadth, a `niche_breadth()` result or a numeric vector, for the community mean | `niche_breadth_community` |
| `taxa_dm` | a dissimilarity among the taxa, instead of `tree` (exactly one of the two) | `dpcoa`, `mpd`, `mntd`, `weighted_mpd`, `weighted_mntd`, `mpd_ses`, `mntd_ses`, `alpha_div` (item 72), `beta_mpd`, `beta_mntd`, `weighted_beta_mpd`, `weighted_beta_mntd`, `beta_nti`, `assembly_processes`, `beta_div` (item 73), `phylo_signal` (item 111) |
| `nti_threshold`, `rc_threshold` | **(new, item 73)** the \|beta NTI\| above which a pair is put down to selection (default 2, Stegen; iCAMP's `sig.bNTI` is 1.96), and the \|RC bray\| above which to dispersal (0.95; iCAMP's `sig.rc`) | `assembly_processes` |
| `beta_nti`, `rc_bray` | **(new, item 73)** precomputed results of `beta_nti()` / `raup_crick_bray()` to classify instead of computing them (iCAMP's `bNTI`, `RC`) | `assembly_processes` |
| `detection`, `prevalence`, `detections`, `prevalences` | **(new, 2026-11-28, item 61; one rule since 2026-12-16, the owner's decision; `shared_features` too since 2026-12-17, item 136)** microbiome's and mia's names, read the same way by `filter_features`, `core_features`, `core_abundance` and `shared_features` (`R/feature_rule.r`): each is a fraction when above 0 and below 1 (`detection`: a share of the sample's total; `prevalence`: a share of the samples, of each group with `groups`) and a count when 1 or more (`detection`: in the table's units, need not be whole; `prevalence`: a whole number of samples, of each group), both inclusive (`>=`); exactly 1 is a count; `detection = 0` is non-zero (`> 0`) and `prevalence = 0` no condition. `detection` defaults to 0 in all four; `prevalence` to 1 in `filter_features` (a filter keeps anything observed) and `shared_features` (a group has what it was seen in) and 0.5 in `core_features` and `core_abundance` (a core needs a majority): the only difference. None of the four takes `norm` (`core_abundance` lost it 2026-12-17 in item 136; `core_features` and `shared_features` the same day, the owner's decision: their reported abundances are always relative abundances). The plurals are the grids `core_features()`' plots draw (as `depths` beside `depth`): `detections` of one kind, `prevalences` possibly mixed | `filter_features`, `core_features`, `core_abundance`, `shared_features` |
| `value` | **(new, 2026-12-16, item 132)** what a filter returns: `'table'`, `'logical'` (one per feature) or `'names'` (as `grep(value = TRUE)`) | `filter_features` |
| `abundant`, `rare`, `rule` | **(new, 2026-12-08, item 103)** the thresholds of the abundant and rare taxa, as relative abundances (fractions: 0.01 is 1%): abundant at least `abundant`, rare below `rare`; and the rule they apply to, `'all_samples'` (each sample, into the six classes of Dai et al. 2016) or `'mean'` (the mean relative abundance). `spiec_easi_mb()`'s `rule` (`'or'`, `'and'`) is a different one; the two never meet in one function | `abundance_classes` |
| `max_rank`, `rule`, `increase` | **(new, 2026-12-21, item 113)** how many ranked features the abundance-occupancy core's Bray-Curtis curve adds (the script's loop end, 500; `max_` rule: a cap, `Inf` for all), which cut-off sets the core (`'last_increase'` or `'elbow'`; a third meaning of `rule`, as a choice of rule, never meeting the other two in one function), and the ratio of successive mean dissimilarities that counts as an increase (1.02, the script's 2%) | `core_occupancy` |
| `weighted` (plot) | **(new, 2026-11-29, item 67)** in a plot, weight counts by abundance: a Venn region's percentage and an UpSet bar's height become shares of mean relative abundance (MicEco `ps_venn()`'s `weight`). The same sense as item 72's: weight by abundance | `plot.mieco_shared_features` |
| `n_intersections`, `order_by` | **(new, 2026-11-29, item 67)** how many intersections an UpSet plot draws, the largest first (`n_<unit>` rule; UpSetR's `nintersects`), and their order, `'size'` or `'degree'` (UpSetR's `order.by`) | `plot.mieco_shared_features` |
| `column`, `order_by`, `decreasing`, `sweep` (letters) | **(new, 2026-12-15, item 126)** which column of a table of pairs decides (`NULL`: `p_adjusted`, else `p_value`; a logical column is "differs"); which group gets "a" (`order_by`, as the UpSet plot's: `NULL` for the groups' own order, `'mean'`, `'median'`, group names, or values named by group); whether a numeric ranking gives "a" to the largest (`decreasing`, `sort()`'s and `multcomp::cld()`'s name); and whether to run Piepho's sweep (`sweep`). `plot_box(letters = TRUE)` draws them on an alpha test's box plot, at level `p_max` | `pairwise_letters`; `letters`: `plot_mieco_alpha_test` |
| `conditioned`, `gamma` | **(new, 2026-11-29, item 75)** vegan's names: the exact accumulation curve's sd conditional on the samples (`TRUE`, vegan's default) or not; and, for the unconditional sd, which pool estimate of total richness it uses (`'jack1'`, `'jack2'`, `'chao2'`, `'boot'`, `'ice'`; vegan's `'chao'` matches `'chao2'` as a prefix) | `species_accumulation` |
| `small_sample`, `min_sites`, `abundance` | **(new, item 75)** Chiu et al.'s (N − 1)/N factor on Chao2 (vegan's `smallsample`); the fewest samples a pool accumulation reports (vegan's `minsize`, by the `min_<unit>` rule; `NULL` = vegan's 3, or 1 with `abundance`); and accumulating Chao1 and ACE of the pooled reads instead of the incidence estimators (vegan's `estaccumR()` beside `poolaccum()`) | `species_pool`, `species_pool_accumulation` |
| `alpha` | **(recorded 2026-12-03, plans/fn_schema.md)** a significance level, in most functions; also GUniFrac's weight of relative abundances (`beta_div()`, `beta_div_rarefied()`, `generalized_unifrac()`), and Coifman & Lafon's density normalization (`diffusion_map()`), as their references name them | every test; `generalized_unifrac`, `diffusion_map` |
| `cutoff` (ACE) | **(recorded 2026-12-03)** the largest abundance (reads, or samples for ICE) that counts as rare, as vegan's and scikit-bio's ACE call it; a different thing from `mantel_correlogram()`'s `cutoff` (§1 above) | `ace`, `alpha_div`, `alpha_div_rarefied`, `rarefaction_curve`, `species_pool`, `species_pool_accumulation` |
| `power` (Minkowski) | **(recorded 2026-12-03)** the exponent p of the Minkowski distance (scikit-bio's and SciPy's `p`); `alpha_power()`'s `power` is a target power | `minkowski`, `beta_div`, `beta_div_rarefied` |
| `theta` (ANCOM, t-SNE) | **(recorded 2026-12-03)** ANCOM's smallest largest W, as a proportion of the features (scikit-bio's `theta`); and t-SNE's Barnes-Hut accuracy (Rtsne's `theta`, scikit-learn's `angle`) | `ancom`, `tsne` |
| `method` (other) | **(recorded 2026-12-03)** besides a correlation or a wrapper's method: `decontam()`'s scoring rule and `species_accumulation()`'s accumulator, as decontam and vegan name them; `geo_dist()`'s distance on the Earth, `'haversine'` (a sphere) or `'geodesic'` (WGS84), as geodist's `measure` and `stats::dist()`'s `method` (item 131); `ord_surface()`'s smoothness criterion, by mgcv's names (2026-12-16, item 133) | `decontam`, `species_accumulation`, `geo_dist`, `ord_surface` |
| `type` (permdisp) | **(recorded 2026-12-03)** `permdisp()`'s group centre, `'centroid'` or `'median'` (vegan's `betadisper(type)`); elsewhere the kind of plot | `permdisp` |
| `weighted` (filter) | **(recorded 2026-12-03)** in the metric lister and matcher, a filter on the metrics that use abundances | `list_metrics`, `match_metric` |
| `labels`, `legend` | **(recorded 2026-12-03)** in plots: how many things to name (a count, or `TRUE` / `FALSE`), and where the legend goes (a `graphics::legend()` keyword, or `NULL` for none; `tree_plot()`: `TRUE` / `FALSE`) | the plots and `plot()` methods |
| `test` (power) | **(recorded 2026-12-03)** the test a power analysis plans for, an `alpha_test()` id | `alpha_power` |
| `cpus` | threads (always last) | everything threaded |


## 2. Proposed changes to existing functions (need the user's OK)

0. **`k` → `n_axes` in every ordination** (`pcoa`, `mds`, `nmds`,
   `isomap`, `tsne`, `umap`, `dbrda`, `capscale`, `pca`, `rpca`), and in
   every planned one. The user suggested this; recommended.
   - `k` breaks the `n_<unit>` rule.
   - It is overloaded in this domain: `vegan::isomap(k)` is a neighbour
     count, and "k" means k-nearest neighbours in the t-SNE, UMAP,
     Isomap and PHATE literature, beside mieco's own `n_neighbors`.
   - The references don't agree anyway: `cmdscale`/vegan use `k`,
     scikit-learn/uwot `n_components`, Rtsne `dims`, mixOmics `ncomp`,
     ade4 `nf`.
   - `n_axes` (how many) pairs with `envfit()`'s `axes` (which).
   - All the affected functions are unreleased, so a plain rename is
     enough (an old `k =` call gets R's "unused argument" error).
   - Scope: 10 R files, their Rd pages, about 200 `k =` uses in tests
     (some are fixture fields or local variables, so each needs
     checking), `vignettes/ordination.Rmd`, NEWS, the benchmark script,
     and the plans.
1. **`isomap(k = 2L)` → `k = 3L`.** See the `k` default rule in §3.1:
   isomap's axes have eigenvalues, like pcoa's. Its default of 2 comes
   from scikit-learn's `n_components`.
2. **Drop `input` from `list_dist_ords()` and `match_dist_ord()`, and the
   `input` column from `ORDINATIONS`.**
   - It was added before `count_ord()` existed. It's always `"dist"` now
     that count-table methods have their own registry (`COUNT_ORDS`), and
     `list_count_ords()` has no such argument.
   - Removing it makes the two `list_*` / `match_*` pairs identical in
     shape.
   - It touches tests in `test-dist_ord.r` (`input = 'dist'`, and the
     "Options are: NULL, dist" error).
3. **`rarefy(seed = 0)` → `seed = 0L`,** as every other function writes
   it. This is cosmetic; behaviour doesn't change.

Nothing else in the existing signatures conflicts with the glossary.


## 3. Changes to planned signatures

### 3.1 A rule for the default number of axes (`n_axes`, formerly `k`)

Today mieco has `k = 3` for pcoa, pca, rpca, dbrda and capscale, and
`k = 2` for mds, nmds, isomap, tsne and umap. The proposed rule:
**3 when the axes have eigenvalues (`eig` is defined), 2 when they
don't** (layouts optimised in a fixed number of dimensions).

| Method | `n_axes` default |
|:-------|:------------|
| `rda`, `cca`, `ca`, `dpcoa`, `coinertia`, `diffusion_map` | 3 |
| `dca` | **3, not 4** (DCA traditionally reports 4 axes; `n_axes = 4` still works) |
| `lda`, `capda` | `min(3, number of groups − 1)` |
| `plsda`, `oplsda`, `splsda` | 2 (components have no eigenvalues; matches mixOmics' `ncomp = 2`) |
| `phate`, `pacmap`, `largevis` | 2 |
| `principal_response_curves` | 1 (the method's convention; documented as the exception) |
| `isomap` (existing) | 3, if §2.1 is accepted |

### 3.2 Renames in the plans

| Plan | Now | Proposed | Why |
|:-----|:----|:---------|:----|
| [lda_capda.md](lda_capda.md) | `capda(n_axes =)` | `n_pcoa_axes` | `n_axes` is the number of axes *returned*; this is the number of PCoA axes *used*. |
| [procrustes.md](procrustes.md) | `procrustes(x, y, k, ...)` | `procrustes(ord, target, axes = NULL, ...)` | It's asymmetric (`ord` is rotated onto `target`), so `x`/`y` hide which is which. Choosing input axes is `axes` (as in `envfit`), not a count. Same for `procrustes_test()`. |
| [procrustes.md](procrustes.md) | `scale = TRUE` | `dilate = TRUE` | `scale` means "standardise features" everywhere else; here it means allowing a uniform dilation of `ord` (Gower's term). |
| [largevis.md](largevis.md) | `gamma = 7` | `repulsion_strength = 7` | `umap()` already calls this parameter `repulsion_strength`, and so does uwot's `lvish()`. `gamma` also means something else in `phate()`. |
| [moran_i.md](moran_i.md) | `moran_i(x, w, ...)` | `moran_i(x, space, ...)` | `weights` already means group weights in `mrpp()`, and `w` is cryptic. One name for sample positions across the spatial functions. |
| [dbmem.md](dbmem.md) | `dbmem(x, ...)` | `dbmem(space, ...)` | As above. |
| [mantel_regression.md](mantel_regression.md) | `method = 'linear' / 'rank'` | `method = 'pearson' / 'spearman'` | The same vocabulary as the rest of the Mantel family. A rank regression is the Spearman analogue; document the mapping to ecodist's `mrank`. |
| [mantel_correlogram.md](mantel_correlogram.md) | (none) | add `alternative = 'greater'` | Every other Mantel function has it. |
| [bioenv.md](bioenv.md) | `vars = NULL` | `formula = NULL` (one-sided, naming the candidates; default all numeric columns) | Variables come from `data` through `formula` everywhere else. |
| [bioenv.md](bioenv.md) | `upto = NULL` | `max_vars = NULL` | A cap, so `max_*` (vegan's `upto`). |
| [bioenv.md](bioenv.md) | `partial = NULL` | `given = NULL` | The same concept as `mantel_partial()`'s `given`. |
| [varpart_forward_select.md](varpart_forward_select.md) | `forward_select(x, scope, ...)` | `forward_select(x, formula, ...)` | As for bioenv: candidates are named in a formula over `data` (vegan's name for it is `scope`). |
| [splsda.md](splsda.md) | `keep = 10L` | `n_features = 10L` | An exact count per component (mixOmics' `keepX`). |
| [dca.md](dca.md) | `rescale = 4L` | `n_rescales = 4L` | An exact count of rescaling cycles (vegan's `iresc`). |
| [mirkat.md](mirkat.md) | `outcome = 'continuous'` | drop it; infer it from `groups` (numeric → continuous; two categories → binary; more → error) | No other test asks for the variable's type; `dist_test()` already checks it from the values. |


## 4. Inconsistencies kept on purpose

- **The order of `margin` and other arguments in the alpha and beta metric
  functions** varies, e.g. `fisher(counts, digits, margin)` and
  `generalized_unifrac(counts, tree, alpha, margin)`. These functions are
  released on CRAN, and reordering would break positional calls; the
  names are already consistent.
- **`alpha`** means UniFrac's α in `generalized_unifrac()` and
  `beta_div()`, and Coifman–Lafon's density normalisation in
  `diffusion_map()`. Both are the standard names in their literatures, the
  functions are unrelated, and `diffusion_map()` never passes through
  `beta_div()`. The docs say which α is meant. In the differential
  abundance tests (`ancom()`, `dirmult_ttest()`) `alpha` is the
  significance level, as in statistics generally; those functions never
  pass through `beta_div()` either.
- **`sourcetracker(alpha1, alpha2, beta)`** keeps SourceTracker's prior
  names (2026-11-19), which users know from its documentation. None is a
  significance level, and `beta` is not beta diversity; the docs say so.
  The elastic-net mixing in `coda_lasso()` is `l1_ratio`, not glmnet's
  `alpha`, because `alpha` is already a significance level in `ancom()`,
  `forward_select()` and `mantel_regression()` (backward elimination).
- **`envfit(na.rm =)`** keeps the dot, against the snake_case rule,
  because `na.rm` is base R's universal idiom.
- **Wrapper selector names differ by design:** `beta_div(metric)`,
  `dist_ord(method)`, `count_ord(method)`, `dist_test(test)`. `test` keeps
  tests free to take a `method` argument (the correlation), as
  [README.md](README.md) explains.
- **`umap(n_epochs)` against `tsne(max_iters)`:** uwot runs exactly
  `n_epochs` (a count), while t-SNE may stop early (a cap). They follow the
  `n_` / `max_` rule.
- **Method-specific `n_neighbors` defaults** (isomap 5, umap 15, pacmap
  10, phate 5, diffusion_map 15) follow each reference.


## 5. Compositional plans (2026-11-19)

The plans in [compositional.md](compositional.md) follow §1 and add the
rows marked "(new)". Two choices worth recording:

- **`reference` is not used as an argument name.** It would mean a
  feature in `alr()` (scikit-bio's `ref_idx`) and a group in
  `dirmult_ttest()` (scikit-bio's `reference`). They become `denominator`
  and `contrast`.
- **`n_draws`, `max_power_iters`, `n_test_samples`** follow the
  `n_<unit>` / `max_<unit>` rule, renaming scikit-bio's `draws` and
  gemelli's `max_iterations_rptm` / `n_test_samples`. `ctf()` takes
  `n_starts` for gemelli's `n_initializations` (as in `mds()` / `nmds()`).


## 6. Second compositional batch (2026-11-20)

The plans added on 2026-11-20 (listed in [compositional.md](compositional.md))
reuse §1's names and add these:

| Name | Meaning | Used by (planned) |
|:-----|:--------|:------------------|
| `scaling` | the biplot scaling (`'form'`, `'covariance'`, `'contribution'`, and vegan's 1, 2, 3 for `rda`, `cca`, `ca`); used by `plot.mieco_ord()` since item 44 | `plot.mieco_ord` |
| `threshold` | the association cutoff that makes an edge | `assoc_network`, `assoc_pairs` (exist) and the association functions' sparsification |
| `average`, `sd` | how repeated rarefactions are combined (`'mean'`, `'median'`, `'medoid'`), and whether to return their spread; `average` also how a sample's distances to the controls are combined (`'median'`, the default, or `'mean'`; item 106, in place of the plan's `statistic`, which item 128 gave to the models' tests) | `beta_div_rarefied`, `alpha_div_rarefied` (with `rarefy()`'s `times`); `average` also `dysbiosis_score` |
| `load_sd` | the uncertainty of a measured load in a scale model: the standard deviation of each log2 load's error, one value or one per sample (or a column of `data`) | `dirmult_lm` (exists, item 42; with `qmp_scale()`'s `load`) |
| `scale_model`, `se_type` | **(added 2026-11-24, item 42)** the scale model without measured loads (`'clr'`, `'tss'`: ALDEx3's `clr.sm()`, `tss.sm()`; not `scale`, which standardises features), and a regression's standard errors (`'hc3'`, `'hc0'`, `'classical'`: ALDEx3's `test`) | `dirmult_lm` (exists) |
| `n_draws` | also used by `dirmult_lm`, `sparcc`, and (item 77) `assoc_network_robustness` (random removal orders) and `assoc_cohesion` (null-model shuffles per feature); and (item 83) by `permanova_power`, `alpha_power` and `composition_power` for the studies drawn or simulated at each size (scikit-bio's `num_iter`, micropower's `boot_number`, HMP's `numMC`) | |
| `max_exclusions`, `exclusion_threshold` | **(added 2026-11-20, item 32)** SparCC's cap on exclusion iterations (`max_<unit>` rule; `0L` for none) and the \|r\| above which a pair is excluded from the variance estimate. Not `threshold`, which is `assoc_network()`'s edge cutoff | `sparcc` (exists) |
| `sign`, `clusters`, `hubs`, `hub_quantile`, `weighted_degree` | **(added 2026-11-20, item 33)** how an association becomes an edge length and weight (`'signed'`, `'unsigned'`, `'positive'`: NetCoMi's `dissFunc`), the clustering method (`'greedy'`, `'none'`), which centralities define a hub and the quantile it must be above (NetCoMi's `hubPar`, `hubQuant`), and whether degree sums the edge weights (`weightDeg`) | `assoc_network` (exists) |
| `quantile` | **(item 33)** the quantile a "most central" feature is above (NetCoMi's `jaccQuant`); the quantile of the controls' scores a dysbiotic sample is above (item 106, strictly; default 0.9) | `assoc_network_compare` (exists), `dysbiosis_score` |
| `assoc_args`, `network_args` | **(item 33)** lists of the arguments that made two networks' associations and networks, passed again when the group-permutation test re-estimates them (`<step>_args`) | `assoc_network_compare` (exists) |
| `n_samples` | **(item 33)** the numbers of samples behind two correlation matrices, as the `n_samples` attribute of an association result | `assoc_network_diff` (exists) |
| `role_cutoffs` | **(new, 2026-11-29, item 77)** the Zi and Pi cutoffs of the four Zi-Pi roles (Olesen et al.'s `c(2.5, 0.62)`; strict `>`, as MENA) | `assoc_network` |
| `lengths` | **(new, item 77)** a path's length for global efficiency: `'hops'` (its edges, Yuan et al. and ggClusterNet) or `'distance'` (its edges' d) | `assoc_network_vulnerability` |
| `removal`, `fractions`, `natural_connectivity` | **(new, item 77)** which features a robustness analysis removes first (`'random'`, `'degree'`, `'betweenness'`, `'keystone'`), the shares removed, and whether to compute the costly natural connectivity. `weighted` there weights the extinction rule by mean relative abundance (Yuan et al.'s `abundance.weighted`, the same sense as item 72's) | `assoc_network_robustness` |
| `persistence`, `min_abundance` | **(new, item 77)** cohesion's filters: present in more than `ceiling(persistence * n)` samples (the cohesion script's `pers.cutoff` and rule), and mean relative abundance at least `min_abundance`. `null_model` there is `'taxa_shuffle'` or `'row_shuffle'`, with `n_draws` shuffles per feature | `assoc_cohesion` |
| `y_norm` | **(added 2026-11-24, item 39; the user chose it over `norm_y`)** the transformation of the second table `y`, with `norm`'s choices; `norm` stays the first table's | `cross_assoc` (exists); planned `halla` |
| `min_samples` | **(item 39)** the fewest samples (after leaving out `NA`s) a pair needs for a correlation, at least 3 | `cross_assoc` (exists) |
| `transform`, `augment`, `standardize` | **(added 2026-11-24, item 49)** maaslin3's names: the transform after `norm` (`'log'` = log2, `'none'`), the prevalence model's data augmentation, and the scaling of numeric covariates (as `linda()`'s `standardize`) | `maaslin3` (exists) |
| `median_comparison_abundance`, `median_comparison_prevalence`, `median_comparison_abundance_threshold`, `median_comparison_prevalence_threshold`, `subtract_median`, `warn_prevalence`, `small_random_effects` | **(item 49)** maaslin3's own names, kept snake case and all because its users type them: whether each model is tested against the median coefficient, the radius around it given p = 1, whether reported coefficients have it subtracted, the flag for prevalence associations induced by abundance ones, and the grouping as a fixed effect in the prevalence model | `maaslin3` (exists) |
| `n_draws` | **(item 49)** the number of Monte Carlo draws of the median comparison (maaslin3's fixed 10,000). Not `n_draws`, which counts posterior draws that each give a full result | `maaslin3` (exists) |
| `transform` (values widened), `analysis_method`, `min_abundance`, `min_prevalence`, `min_variance` | **(added 2026-11-29, item 71)** MaAsLin 2's names: `transform` adds `'logit'` and `'ast'` to maaslin3's `'log'` and `'none'`; the per-feature model (`'lm'` only); and the filters: a feature is tested when more than `min_prevalence` (a proportion) of the samples have a value above `min_abundance`, and its variance is above `min_variance` | `maaslin2` (exists) |
| `n_subsamples`, `subsample_size`, `max_instability`, `rule` | **(added 2026-11-28, item 65)** StARS: how many subsamples (pulsar's `rep.num`, `n_<unit>` rule), how many samples each (`NULL`: pulsar's rule), and the cap on the instability (pulsar's `thresh`, `max_` rule); and how MB combines two neighbourhoods into an edge (`'or'`, `'and'`: SpiecEasi's `sym`). With `n_lambdas`, `lambda_min_ratio`, `lambda`, `max_iters`, `tol` as in `coda_lasso` | `spiec_easi_mb` (all four), `spiec_easi_glasso` (all but `rule`) (exist) |
| `bias_counts`, `winsorize`, `max_bias_corr`, `n_thresholds`, `n_splits` | **(added 2026-12-01, item 96)** SECOM: the table the sample biases are estimated from (ANCOMBC's `data` versus `aggregate_data`; `NULL`: `counts`; the name confirmed by the user), the lower and upper quantiles each feature is clamped to (`wins_quant`), the cutoff of the false-positive filter on each feature's correlation with the biases (`corr_cut`, `max_` rule), how many thresholds the cross-validation tries (`thresh_len`, `n_<unit>` rule), and how many random splits it averages over (`n_cv`; repeated random splits, not folds, so not `n_folds`) | `secom_pearson`, `secom_spearman` (all five), `secom_dcor` (the first three) (exist); `bias_counts` also `ancombc2` (added 2026-12-15, same meaning: ANCOMBC's `data` beside `aggregate_data` / `tax_level`) |

Open naming questions for the user are flagged "ask" in the plans: the
`da_test()` groups/formula convention ([da_test.md](da_test.md)).
(`bias_counts`, [secom.md](secom.md), was confirmed on 2026-12-01.)


## 7. The mieco audit (2026-12-01)

Set when ecodive became mieco. These override anything above that
disagrees.

- **Metadata arguments have two shapes.**
  - *Grouping-only functions* take `groups, data`: the two-group and
    k-group tests, the discriminant ordinations, the plots.
  - *Model-capable functions* take `formula, data`, in that order, second
    and third: `permanova()`, `dbrda()`, `capscale()`, `rda()`, `cca()`,
    `bioenv()`, and the model methods of `da_test()` and `alpha_test()`.
    `groups` stays as the named shorthand for the one-variable model
    `~ groups`. In `permanova()` and the constrained ordinations the second
    argument also accepts one variable, so `permanova(dm, 'treatment',
    meta)` still works.
  - With `formula`, the term of interest is `term`, never `groups`
    (`da_term()` in `R/da_design.r` enforces it). `groups` has one meaning
    everywhere: the one variable that is the whole model.
  - (2026-12-16, item 130, the owner's decision.) The same holds for
    results: the term of interest is the attribute `term`, in every
    model-based alpha and DA result (`alpha_lm`, `da_lm`, `ancombc*`,
    `linda`, `maaslin2`, `maaslin3`, `fastancom`, `dirmult_lm`, `deseq2`,
    `limma`, `edger`, `edger_lrt`, `metagenomeseq_zig`). One rule for the
    `groups =` shorthand: the model `~ groups` has one term, which is the
    term of interest, so `term` is that variable's name (`"group"` when
    `groups` was given as values). The attribute `groups` was renamed
    without a deprecation; it stays only where it is a grouping of the
    samples or its levels.
  - The wrappers add a third shape, for callers that should not build a
    formula: `groups`, `data`, `given`, all column names (see "One design
    for the wrappers" in [README.md](README.md)). There `groups` may name
    several columns and `given` is what is adjusted for; with a named
    `formula`, the wrapper's `groups` is still passed on as `term`.
  - Outcomes to predict or correlate with are `y, data` (`mantel()`,
    `random_forest()`, `coda_lasso()`). `mirkat()` keeps `groups` for its
    outcome, as a `dist_test()` member, with `formula` for covariates.
- **`p_adjust` defaults by what is adjusted:** `'BH'` across features (a
  discovery list: every DA method, `simper()`, `indicator_species()`,
  `lefse()`, the association functions), `'holm'` across pairwise
  comparisons of groups or a handful of terms (`pairwise = TRUE`,
  `mantel_correlogram()`). A reference's own default doesn't override the
  rule; say so under "Differences from".
- **`permutations` defaults to `999` wherever it gives p-values.** It stays
  `1000` in `cca()` and `varpart()`, where permutations estimate the
  expected R-squared (a mean, as `vegan::RsquareAdj()`), and small
  elsewhere only where a reference's cost demands it.
- **Counts of repetitions:** `permutations` (shuffles for a p-value),
  `n_bootstraps` (resamples with replacement), `n_draws` (random draws from
  a model or null distribution). Kept apart on purpose: `times` (the
  rarefaction repeats of `rarefy()` and the `*_rarefied()` functions, the
  name ecodive released), `n_repeats` (repeats of a cross-validation),
  `n_subsamples` (StARS), `n_splits` and `n_folds`.
- **Kept on purpose, after review:** `theta` (`ancom()`, `tsne()`, `bwpd()`,
  `composition_power()`), `power` (`minkowski()` and `alpha_power()`),
  `cutoff` (`ace()` and `mantel_correlogram()`), `standardize`, `index`,
  `type` and `threshold` each keep their reference's name and default in
  unrelated functions, for the reason `alpha` does in section 4.
  (`da_test()` now selects with `test`: DESeq2's likelihood ratio test
  became `deseq2_lrt()`, so no DA method takes a `test` argument.)
