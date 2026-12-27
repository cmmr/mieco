# Splitting an Analysis by a Column

With `split`, a function runs its analysis once within each level of a
column of the sample metadata (each body site, each sex, each time
point), on that level's samples alone, and returns the results together:
one table, with p-values adjusted over all the levels, and plots with a
panel per level. `split_level()` takes one level's result back out.

## Usage

``` r
split_level(x, level)
```

## Arguments

- x:

  A result made with `split`.

- level:

  The level: its name (a value of the split column), or its number, in
  the order of `as.data.frame(x, part = "levels")`. A number that is a
  level's name (day `7`) is read as the name.

## Value

`split_level()`: the level's own result, as the function returns it
without `split`, for this level's samples: its p-values are adjusted
within the level only, if at all. An error for a level that couldn't be
tested, with the reason.

## Details

What takes `split`, and which plots of its result show the levels, is in
the table under "What can be split": tests of diversity, of distances
and of differential abundance, ordinations, curves, models of the
features and of the samples, source tracking, random forests, and two
plots of a count table.
[`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md)'s
entries say so for a program (`split`).

## What can be split

Every function that takes `split` (or, of
[`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md),
[`ord_surface()`](https://cmmr.github.io/mieco/reference/ord_surface.md)
and
[`ord_biplot()`](https://cmmr.github.io/mieco/reference/ord_biplot.md),
that goes through the levels of a split ordination). A plot in the
column "For one level only" is an error for a split result: take the
level out with `split_level()`.

|  |  |  |  |  |
|----|----|----|----|----|
| Functions | A panel per level | One figure with the levels in it | For one level only | P-values adjusted |
| [`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md), [`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md), [`alpha_ttest()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md), [`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md), [`alpha_cor()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md), [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md) | [`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md), [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) | [`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  | over all levels |
| [`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md), [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md), [`anosim()`](https://cmmr.github.io/mieco/reference/anosim.md), [`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md), [`mantel_partial()`](https://cmmr.github.io/mieco/reference/mantel_partial.md) | [`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) | [`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  | over all levels |
| [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md), [`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md), [`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md), [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md), [`linda()`](https://cmmr.github.io/mieco/reference/linda.md), [`limma()`](https://cmmr.github.io/mieco/reference/limma_voom.md), [`limma_voom()`](https://cmmr.github.io/mieco/reference/limma_voom.md), [`edger()`](https://cmmr.github.io/mieco/reference/edger.md), [`edger_lrt()`](https://cmmr.github.io/mieco/reference/edger_lrt.md), [`edger_exact()`](https://cmmr.github.io/mieco/reference/edger_lrt.md), [`deseq2()`](https://cmmr.github.io/mieco/reference/deseq2.md), [`deseq2_lrt()`](https://cmmr.github.io/mieco/reference/deseq2.md), [`maaslin2()`](https://cmmr.github.io/mieco/reference/maaslin2.md), [`maaslin3()`](https://cmmr.github.io/mieco/reference/maaslin3.md), [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md), [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md), [`corncob()`](https://cmmr.github.io/mieco/reference/corncob.md), [`rademu()`](https://cmmr.github.io/mieco/reference/rademu.md), [`dirmult_lm()`](https://cmmr.github.io/mieco/reference/dirmult_lm.md), [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md), [`metagenomeseq()`](https://cmmr.github.io/mieco/reference/metagenomeseq.md), [`metagenomeseq_zig()`](https://cmmr.github.io/mieco/reference/metagenomeseq.md), [`fastancom()`](https://cmmr.github.io/mieco/reference/fastancom.md) | [`plot_volcano()`](https://cmmr.github.io/mieco/reference/mieco_plots.md), [`plot_ma()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  | [`plot_effect()`](https://cmmr.github.io/mieco/reference/mieco_plots.md), [`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md), [`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md), [`plot_voom()`](https://cmmr.github.io/mieco/reference/mieco_plots.md), [`plot_dispersion()`](https://cmmr.github.io/mieco/reference/mieco_plots.md), [`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) | over all levels |
| [`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md), [`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md), [`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md), [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md), [`diffusion_map()`](https://cmmr.github.io/mieco/reference/diffusion_map.md), [`isomap()`](https://cmmr.github.io/mieco/reference/isomap.md), [`largevis()`](https://cmmr.github.io/mieco/reference/largevis.md), [`mds()`](https://cmmr.github.io/mieco/reference/mds.md), [`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md), [`pacmap()`](https://cmmr.github.io/mieco/reference/pacmap.md), [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md), [`phate()`](https://cmmr.github.io/mieco/reference/phate.md), [`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md), [`umap()`](https://cmmr.github.io/mieco/reference/umap.md), [`ca()`](https://cmmr.github.io/mieco/reference/ca.md), [`cca()`](https://cmmr.github.io/mieco/reference/cca.md), [`dca()`](https://cmmr.github.io/mieco/reference/dca.md), [`dpcoa()`](https://cmmr.github.io/mieco/reference/dpcoa.md), [`lda()`](https://cmmr.github.io/mieco/reference/lda.md), [`oplsda()`](https://cmmr.github.io/mieco/reference/oplsda.md), [`pca()`](https://cmmr.github.io/mieco/reference/pca.md), [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md), [`rda()`](https://cmmr.github.io/mieco/reference/rda.md), [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md), [`rpca_phylo()`](https://cmmr.github.io/mieco/reference/rpca_phylo.md), [`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md), [`procrustes()`](https://cmmr.github.io/mieco/reference/procrustes.md) | [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  | [`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) | none |
| [`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md) | [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md), [`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md), [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) | [`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  | over all levels |
| [`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md) | [`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  |  | over all levels |
| [`capda()`](https://cmmr.github.io/mieco/reference/capda.md) | [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  | [`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) | over all levels |
| [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md) | [`plot_envfit()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  |  | over all levels |
| [`ord_surface()`](https://cmmr.github.io/mieco/reference/ord_surface.md) | [`plot_contour()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  |  | over all levels |
| [`ord_biplot()`](https://cmmr.github.io/mieco/reference/ord_biplot.md) |  |  |  | none |
| [`mrpp()`](https://cmmr.github.io/mieco/reference/mrpp.md), [`permdisp()`](https://cmmr.github.io/mieco/reference/permdisp.md), [`mirkat()`](https://cmmr.github.io/mieco/reference/mirkat.md) | [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md), [`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) | [`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  | over all levels |
| [`procrustes_test()`](https://cmmr.github.io/mieco/reference/procrustes_test.md), [`coinertia()`](https://cmmr.github.io/mieco/reference/coinertia.md) | [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md), [`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) | [`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  | over all levels |
| [`mantel_correlogram()`](https://cmmr.github.io/mieco/reference/mantel_correlogram.md), [`phylo_signal()`](https://cmmr.github.io/mieco/reference/phylo_signal.md) | [`plot_correlogram()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  |  | within each level, unless `progressive = FALSE` |
| [`rarefaction_curve()`](https://cmmr.github.io/mieco/reference/rarefaction_curve.md), [`species_pool_accumulation()`](https://cmmr.github.io/mieco/reference/species_pool.md) | [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  |  | none |
| [`species_accumulation()`](https://cmmr.github.io/mieco/reference/species_accumulation.md) | [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md), [`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  |  | none |
| [`hill_extrapolation()`](https://cmmr.github.io/mieco/reference/hill_extrapolation.md) | [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  |  | none |
| [`permanova_power()`](https://cmmr.github.io/mieco/reference/permanova_power.md), [`alpha_power()`](https://cmmr.github.io/mieco/reference/alpha_power.md) | [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  |  | none |
| [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md) | [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md), [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  | [`plot_detection()`](https://cmmr.github.io/mieco/reference/mieco_plots.md), [`plot_groups()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) | none |
| [`abundance_classes()`](https://cmmr.github.io/mieco/reference/abundance_classes.md) | [`plot_occurrence()`](https://cmmr.github.io/mieco/reference/mieco_plots.md), [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  |  | none |
| [`core_occupancy()`](https://cmmr.github.io/mieco/reference/core_occupancy.md) | [`plot_occurrence()`](https://cmmr.github.io/mieco/reference/mieco_plots.md), [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  |  | none |
| [`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md) | [`plot_neutral()`](https://cmmr.github.io/mieco/reference/mieco_plots.md), [`plot_binomial()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  |  | none |
| [`assoc_cohesion()`](https://cmmr.github.io/mieco/reference/assoc_cohesion.md) | [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  |  | none |
| [`beta_partition()`](https://cmmr.github.io/mieco/reference/beta_partition.md) | [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  |  | none |
| [`beta_partition_multi()`](https://cmmr.github.io/mieco/reference/beta_partition_multi.md) |  | [`plot_partition()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  | none |
| [`distance_decay()`](https://cmmr.github.io/mieco/reference/distance_decay.md) | [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  |  | over all levels |
| [`stochasticity_ratio()`](https://cmmr.github.io/mieco/reference/stochasticity_ratio.md) | [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md), [`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  |  | over all levels |
| [`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md), [`icamp()`](https://cmmr.github.io/mieco/reference/icamp.md) | [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  | [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md), [`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) | none |
| [`sourcetracker()`](https://cmmr.github.io/mieco/reference/sourcetracker.md), [`feast()`](https://cmmr.github.io/mieco/reference/feast.md) | [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  |  | none |
| [`dysbiosis_score()`](https://cmmr.github.io/mieco/reference/dysbiosis_score.md) | [`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  |  | none |
| [`first_differences()`](https://cmmr.github.io/mieco/reference/first_differences.md), [`first_distances()`](https://cmmr.github.io/mieco/reference/first_distances.md) | [`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  |  | none |
| [`volatility()`](https://cmmr.github.io/mieco/reference/volatility.md) | [`plot_volatility()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) |  |  | none |
| [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md) | [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) | [`plot_roc()`](https://cmmr.github.io/mieco/reference/mieco_plots.md), [`plot_pr()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) | [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md), [`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md), [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) | none |
| [`indicator_species()`](https://cmmr.github.io/mieco/reference/indicator_species.md), [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md) |  |  | [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md), [`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md), [`plot_tree()`](https://cmmr.github.io/mieco/reference/plot_tree.md) | over all levels |
| [`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md) |  |  | [`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) | within each level |
| [`plot_composition()`](https://cmmr.github.io/mieco/reference/plot_composition.md) | [`plot_composition()`](https://cmmr.github.io/mieco/reference/plot_composition.md) |  |  | none |
| [`plot_abundance()`](https://cmmr.github.io/mieco/reference/plot_abundance.md) |  | [`plot_abundance()`](https://cmmr.github.io/mieco/reference/plot_abundance.md) |  | none |

[`alpha_table()`](https://cmmr.github.io/mieco/reference/alpha_table.md),
[`da_table()`](https://cmmr.github.io/mieco/reference/da_table.md) and
[`pairwise_letters()`](https://cmmr.github.io/mieco/reference/pairwise_letters.md)
read every level of a split result. Any other function that is given one
stops, and names `split_level()`.

## Splitting

`split = "Body Site"` runs the function within each level of that
column, as if it were called on each level's samples alone, and combines
what it returns:

- **One result, of the same kind.** Every table has the split column
  first, a factor in the order of the levels (a factor's own, else
  sorted), and a column `reason` last. `split_level()` gives one level's
  ordinary result.

- **P-values are adjusted over all the levels** (`split_adjust = "all"`,
  by `p_adjust`): `p_adjusted` corrects for every level tested, within
  each metric (and model term), and for differential abundance for every
  feature of every level. Where a pairwise test compares several pairs,
  over every pair of every level. With `split_adjust = "level"`, each
  level is adjusted alone. `p_value` is never adjusted.

- **A level that can't be tested** (one group only, too few samples) is
  a row of `NA`s, with the `reason`, and doesn't count in the
  adjustment.

- **Plots** draw a panel per level, or one figure with the levels inside
  it. A plot that can do neither is an error that names those that can.

**`split` is not `strata`.** `strata` belongs to one test of all the
samples, which compares only samples of the same block (a subject, a
study): one p-value, for "does the effect hold, given that the blocks
differ?". `split` makes a separate analysis in each level: a p-value per
level, for "what is the effect in each level?". Both can be given, for
different columns.

**Separate tests don't compare the levels.** An effect that is
significant in the gut and not in the mouth is not evidence that the two
sites differ: the difference between significant and not significant may
itself be far from significant. To ask whether the effect differs
between levels, fit one model with the interaction, such as
`alpha_lm(x, ~ diet * site, data)`,
`permanova(dm, ~ diet * site, data, by = "margin")` or
`da_lm(counts, ~ diet * site, data)`.
[`print()`](https://rdrr.io/r/base/print.html) ends with that call, in
your columns' names. See mieco_split for an example.

## Details of the split

**Levels.** `split` takes the name of a column of `data`, or one value
per sample, as `groups` does: a factor, text, logicals, or numbers with
few different values (time points). Samples with a missing value in it,
or in any other variable of the call, are left out with one warning,
before the split (see
[mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md)).
It can't be a column that the call uses otherwise (`groups`, `strata`,
`subjects`, a term of the model). To split by two columns, combine them:
`split = interaction(meta$site, meta$sex)`.

**Each level's numbers** are exactly those of the same call on its
samples alone, whatever the other levels are: levels of `groups` that a
level of the split doesn't have are dropped there, and every level uses
the call's own `seed`. Levels run one after another, each with all the
threads of `cpus`; results are the same for any number.

**Adjustment.** Which tests are adjusted together: each metric's, over
all levels, apart from the other metrics; of a model, each term's; the
pairs of groups apart from the overall tests; for differential
abundance, the features of all levels, for each coefficient (as each
method does within one table:
[`maaslin2()`](https://cmmr.github.io/mieco/reference/maaslin2.md) and
[`maaslin3()`](https://cmmr.github.io/mieco/reference/maaslin3.md) over
the coefficients too). Adjusting over the levels keeps the chance of any
false positive in the figure as low as promised; adjusting within each
level suits levels that are separate studies, each read by itself. With
`p_adjust = "none"`, nothing is adjusted.

**Warnings** that several levels give are given once, naming the levels.
When no level can be tested, that is an error, the function's own.

**The result's attributes** are those of the unsplit function that hold
for every level (its settings and its other tables, such as `pairwise`),
and:

- `split`: a list of `by` (the column's name, or `NULL` for values),
  `column` (its name in the tables: `by`, with `split_` before it when a
  table has a column of that name; `"split"` for values), `levels` (a
  data frame with a row per level: its number of samples, `n_samples`,
  whether it was `tested`, and the `reason` when not), `adjust` (`"all"`
  or `"level"`) and `p_adjust` (the method), both `NULL` for an analysis
  without p-values, `samples` (each sample's level, in the order of the
  input, `NA` for those left out), `fn` (the function), and, for a
  function whose decisions or adjustment stay each level's own, `own`
  (why).

- `fits`: the levels' own results, named by level.

`as.data.frame(x, part = "levels")` gives the levels' table;
[`result_parts()`](https://cmmr.github.io/mieco/reference/as.data.frame.mieco.md)
lists the others.

## Tests of distances

Each level's test is of the distances between its own samples, a part of
`dm`: an ordinary test of that level. `strata` and `plots` keep their
meaning within it:
`permanova(dm, 'treatment', meta, plots = 'subject', split = 'site')`
permutes whole subjects in each site.

The result of a test is a list, but a split result is a data frame, with
a row per level: the columns that
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) gives of
the test, `p_adjusted`, and the effect size where it isn't the statistic
(`r_squared` of
[`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md),
`a` of [`mrpp()`](https://cmmr.github.io/mieco/reference/mrpp.md)).
`as.data.frame(x, part = )` gives the other tables of all levels,
`"table"` (the model's terms, each adjusted over the levels),
`"pairwise"` and
[`mirkat()`](https://cmmr.github.io/mieco/reference/mirkat.md)'s
`"kernels"`; other fields, such as
[`anosim()`](https://cmmr.github.io/mieco/reference/anosim.md)'s
`ranks`, are in each level's own result (`split_level()`).

**Permutations.** The smallest p-value that a permutation test can give
is 1 / (`permutations` + 1), so that adjusted (by Holm's method or
Bonferroni's) over `m` tests, nothing is below `m` / (`permutations` +
1): with the default 999, more than 50 tests can't reach 0.05, and ten
levels of four groups already have 60 pairs. A warning then says how
many permutations are needed. A `permutations` matrix, which is for all
the samples, can't be split.

**Levels of different sizes.** An \\R^2\\ is larger by chance in a level
of few samples. The chart of a split test shows, behind each level's
dot, the range that 95% of its permutations are in: compare the dot with
that before comparing it with another level's.

## Differential abundance

**Over all levels, or within each?** The two answer different questions.
Over all levels (the default), the table is one list of findings, of
which a share of at most `alpha` is expected to be false: "which
features differ somewhere?". One threshold then serves every level, and
one line every volcano plot. But the Benjamini-Hochberg adjustment (the
default `p_adjust`) shares it out: a level full of real differences
lowers the bar for the others, among whose findings more than `alpha`
may be false, and a level without any raises it.
`split_adjust = "level"` keeps the promise within each level, "which
features differ in the gut?", as if it were a study of its own, and says
nothing of the whole: over many levels without any true difference, some
will have findings. Choose before looking at the results. (Holm's and
Bonferroni's methods don't share out: over all levels, they are only
stricter.)

**Features that a level lacks.** A feature with no counts in any of a
level's samples is left out of its analysis, as it is not in the table
of a study of that level alone. (A method that replaces zeros would test
it, on nothing but the samples' depths.) It has a row all the same, last
among the level's, with `NA`s and the `reason`, as have the features
that the method itself couldn't test there, or filtered. A level's
result (`split_level()`) is therefore that of the same call on its
samples and the features they have. A `pseudocount` of `"auto"`, size
factors, dispersions and the like are each level's own.

**What a coefficient compares.** Models take the first group as the
reference; in a level that has no sample of it, that is the next one,
and the coefficients of that level are other comparisons than those of
the rest. A warning says so. Tests of two groups compare the first with
the others, or the two of a level: give `contrast` to compare the same
two everywhere.

**Methods whose decisions are not an adjusted p-value.**
[`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md) counts
rejected log ratios, so it decides within each level, and
`split_adjust = "all"` is an error. The `reject` of
[`fastancom()`](https://cmmr.github.io/mieco/reference/fastancom.md) and
[`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md) is each
level's own too, while `p_adjusted` is adjusted as you ask.
[`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md),
whose interval must also exclude 0,
[`maaslin3()`](https://cmmr.github.io/mieco/reference/maaslin3.md) and
the sensitivity analysis of
[`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md) decide
again from the p-values adjusted over the levels. The features that
[`deseq2()`](https://cmmr.github.io/mieco/reference/deseq2.md)'s
independent filter leaves out, by a cutoff that it chooses in each
level, stay out.
[`ancombc_pairwise()`](https://cmmr.github.io/mieco/reference/ancombc_global.md)
and the other post-hoc tests take one level's result.

**What it takes.** One fit of the method per level, one after another,
each with all the threads of `cpus`. A level has fewer samples than the
whole, so that a split takes less than as many times longer as there are
levels for most methods: with 200 samples of 300 features in 5 levels,
up to about 5 times the unsplit analysis, and still a second or less.
The slow methods are slow here too:
[`dirmult_lm()`](https://cmmr.github.io/mieco/reference/dirmult_lm.md)
(1.5 times), and above all
[`rademu()`](https://cmmr.github.io/mieco/reference/rademu.md), whose
fits are harder with few samples (8 times). Rare features, of which a
level has more, cost time and power: leave them out first
([`filter_features()`](https://cmmr.github.io/mieco/reference/filter_features.md)).
The result keeps every level's own fit.

## Splitting other analyses

`split = "Body Site"` runs the function within each level of that
column, as if it were called on each level's samples alone, and combines
what it returns.

- **The result** is a table of every level's rows, with the split column
  first, a factor in the order of the levels (a factor's own, else
  sorted), and a column `reason` last. `as.data.frame(x, part = )` gives
  its other tables in the same way
  ([`result_parts()`](https://cmmr.github.io/mieco/reference/as.data.frame.mieco.md)
  lists them), and `part = "levels"` the levels with their numbers of
  samples. A result that is a list or a matrix without `split` is a
  table with it.

- **`split_level()`** gives one level's ordinary result: exactly that of
  the same call on its samples. What the function chooses from the data
  (`"auto"`, the depths of a curve, the detection limits) or draws from
  it (a null model's pool) is each level's own.

- **A level that can't be analysed** (too few samples, one group) is a
  row of `NA`s, with the `reason`.

- **Samples with a missing value** in the split column are left out,
  with a warning.

- **Plots** draw a panel per level, on shared axes, or one figure with
  the levels inside it. A plot that can do neither is an error that
  names those that can (see mieco_split).

`split` or `groups`? `groups` are compared within one analysis and one
plot (a curve for each); `split` makes an analysis, and a panel, for
each level. Both can be given, for different columns.

## Splitting an ordination

`split = "Body Site"` ordinates each level of that column of `data` on
its own: the distances between the level's samples, or its part of the
count table, as if there were no others. (A feature that none of its
samples has stays in the table, as zeros.)

- **The result** is a table of every level's scores, with the split
  column first. `as.data.frame(x, part = )` gives the other tables of
  every level too: the `axes` and their share of the variance, the
  `loadings`, the constraints (`biplot`), and `fit`, which has a row per
  level (R-squared, stress, ...). `split_level()` gives one level's
  ordination.

- **The axes of different levels are not the same axes.** Each
  ordination finds the directions in which its own samples differ, and
  their signs and (for
  [`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md),
  [`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md),
  [`umap()`](https://cmmr.github.io/mieco/reference/umap.md) and the
  like) rotation are arbitrary. What can be compared is the picture: how
  well groups separate, which samples stand apart, how much the first
  axes explain. To place the samples of every level on the same axes,
  ordinate them together, without `split`, and colour them by it.

- **A level with too few samples** for the method, or whose samples
  don't differ, has the `reason` in place of scores.

- **What is fitted to it follows.**
  [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md),
  [`ord_surface()`](https://cmmr.github.io/mieco/reference/ord_surface.md)
  and
  [`ord_biplot()`](https://cmmr.github.io/mieco/reference/ord_biplot.md)
  of a split ordination fit each level's variables or features to that
  level's axes, and give a split result, with p-values adjusted over the
  levels.

- **The plot**
  ([`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md))
  is a panel per level, with axes of its own, one colour per group in
  all, and one legend. `ellipses`, `hulls`, `spiders` and biplot arrows
  are each level's, and
  [`plot_envfit()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  and
  [`plot_contour()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  with `add = TRUE` draw over the panels.

## Plots

A split result's plots are those of the ordinary result, in one figure
with one title, legend and caption:

- [`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  and
  [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  draw a panel per level, titled with it. Panels share their axes, so
  that they can be compared: every panel keeps a place for every group.
  A level that couldn't be tested has a panel too, with the reason.

- [`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  draws one forest, with the pairs of each level under its name.

- [`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  the default for tests of distances, draws a row per level, with its
  effect size and adjusted p-value (see
  [test_plots](https://cmmr.github.io/mieco/reference/test_plots.md)).
  [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  and
  [`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  draw a panel per level.

- [`plot_volcano()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  and
  [`plot_ma()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  of differential abundance draw a panel per level, with `alpha`'s line
  in each. They name the 3 most significant features of each panel
  (`labels`), as many as have room. A model's panels show one
  coefficient (`covariate`), by default the first of the term of
  interest. Their other plots, with a row per feature, are for one
  level.

- [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  of an ordination,
  [`plot_envfit()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  and
  [`plot_contour()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  draw a panel per level, each with axes of its own. The functions'
  other plot,
  [`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  is for one level: it names features, by loadings on axes that differ
  between the levels.

- [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  of the accumulation curves and the like,
  [`plot_correlogram()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  and
  [`plot_volatility()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  draw a panel per level, on shared axes, with a colour for each group
  throughout.

- Bars, and strips of points:
  [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  [`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  and
  [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  of
  [`stochasticity_ratio()`](https://cmmr.github.io/mieco/reference/stochasticity_ratio.md),
  [`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md),
  [`icamp()`](https://cmmr.github.io/mieco/reference/icamp.md) and
  [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md)
  draw a panel per level when the result has `groups`; without, one
  figure with a bar (box, strip) per level.
  [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  of
  [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md)
  without `groups` has a curve per level, at `detection`.

- [`plot_roc()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  and
  [`plot_pr()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  of
  [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md)
  draw one curve per level: of two classes, that of the second; of more,
  the macro-average ROC curve and the micro-average precision-recall
  curve.

- [`plot_partition()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  of
  [`beta_partition_multi()`](https://cmmr.github.io/mieco/reference/beta_partition_multi.md)
  draws a bar per level.

- [`plot_composition()`](https://cmmr.github.io/mieco/reference/plot_composition.md)
  with `split` draws its bars in a panel per level;
  [`plot_abundance()`](https://cmmr.github.io/mieco/reference/plot_abundance.md),
  a block of columns per level of one heatmap.

P-values shown are the adjusted ones, over all the levels, as the
caption says. A single level is drawn as an ordinary plot.

The figure takes the whole page. Beside the plot's own arguments:

- `panels`: which levels to draw, by name or by number. `NULL` (the
  default) for all.

- `max_panels`: the most levels to draw, the first ones; the caption
  says how many are left out. Fewer are drawn where the page is too
  small for that many. Default: `12` (`50` for
  [`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  which takes a row per level, and for figures with a bar per level).

- `shared_axes`: which axes the panels share: `"both"`, `"x"`, `"y"` or
  `"none"`. `NULL` (the default) for the plot's own choice: `"both"`,
  but `"none"` for ordinations, and `"y"` for power curves, whose sample
  sizes are chosen from each level's.

## References

Gelman, A., & Stern, H. (2006). The difference between "significant" and
"not significant" is not itself statistically significant. *The American
Statistician*, 60(4), 328-331.
[doi:10.1198/000313006X152649](https://doi.org/10.1198/000313006X152649)

Nieuwenhuis, S., Forstmann, B. U., & Wagenmakers, E.-J. (2011).
Erroneous analyses of interactions in neuroscience: a problem of
significance. *Nature Neuroscience*, 14(9), 1105-1107.
[doi:10.1038/nn.2886](https://doi.org/10.1038/nn.2886)

## See also

[`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md),
[`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md),
[`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    set.seed(1)
    meta <- data.frame(
      site = rep(c('gut', 'oral', 'skin'), each = 24),
      diet = rep(c('high', 'low'), 36) )
    shannon <- rnorm(72, 3, 0.4) + ifelse(meta$site == 'gut' & meta$diet == 'high', 0.6, 0)

    # Does diet matter, in each body site?
    res <- alpha_wilcoxon(shannon, 'diet', meta, split = 'site')
    res
#> # A data.frame: 3 × 14
#> # Wilcoxon Rank-Sum Test
#> # Split by site: 3 levels
#>   site  metric  group1 group2    n1    n2     w   auc median_diff location_shift
#>   <fct> <chr>   <chr>  <chr>  <int> <int> <dbl> <dbl>       <dbl>          <dbl>
#> 1 gut   shannon high   low       12    12   134 0.931      0.649          0.672
#> 2 oral  shannon high   low       12    12    76 0.528      0.0648         0.0365
#> 3 skin  shannon high   low       12    12    79 0.549      0.15           0.106
#> # … 4 more columns: ci_lower <dbl>, ci_upper <dbl>, p_value <dbl>,
#> #   p_adjusted <dbl>
#> # Attributes: method, n_samples, conf_level, p_adjust, split, fits
#> 
#> # P-values adjusted by Holm's method over the 3 levels.
#> # These tests don't say whether the effect differs between the levels of site.
#> #   For that, test the interaction: alpha_lm(x, ~ diet * site, data).
    plot_box(res)


    # One body site's result.
    split_level(res, 'gut')
#> # A data.frame: 1 × 12
#> # Wilcoxon Rank-Sum Test
#>   metric  group1 group2    n1    n2     w   auc median_diff location_shift
#>   <chr>   <chr>  <chr>  <int> <int> <dbl> <dbl>       <dbl>          <dbl>
#> 1 shannon high   low       12    12   134 0.931       0.649          0.672
#> # … 3 more columns: ci_lower <dbl>, ci_upper <dbl>, p_value <dbl>
#> # Attributes: method, n_samples, contrast, conf_level, values

    # Does the effect of diet differ between the sites? One model, with the
    # interaction: its row `diet:site`.
    alpha_lm(shannon, ~ diet * site, meta)
#> # A data.frame: 1 × 8
#> # Linear Model: F-tests of each term (marginal)
#>   metric  term         df sum_sq mean_sq     f den_df p_value
#>   <chr>   <chr>     <int>  <dbl>   <dbl> <dbl>  <dbl>   <dbl>
#> 1 shannon diet:site     2   1.92   0.961  6.78     66 0.00209
#> # Attributes: method, n_samples, formula, by, conf_level, r_squared,
#> #   adj_r_squared, log_lik, n_params, aic, bic, values

    # Every pair of groups of every site is one family of tests.
    meta$dose <- rep(c('none', 'some', 'much'), 24)
    res <- alpha_kruskal(shannon, 'dose', meta, pairwise = TRUE, split = 'site')
    as.data.frame(res, part = 'pairwise')
#>   site  metric group1 group2 n1 n2 mean_rank1 mean_rank2           z   p_value
#> 1  gut shannon   much   none  8  8     12.500     12.750 -0.07071068 0.9436280
#> 2  gut shannon   much   some  8  8     12.500     12.250  0.07071068 0.9436280
#> 3  gut shannon   none   some  8  8     12.750     12.250  0.14142136 0.8875371
#> 4 oral shannon   much   none  8  8     13.250     13.625 -0.10606602 0.9155300
#> 5 oral shannon   much   some  8  8     13.250     10.625  0.74246212 0.4578074
#> 6 oral shannon   none   some  8  8     13.625     10.625  0.84852814 0.3961439
#> 7 skin shannon   much   none  8  8     10.000     12.125 -0.60104076 0.5478128
#> 8 skin shannon   much   some  8  8     10.000     15.375 -1.52027958 0.1284407
#> 9 skin shannon   none   some  8  8     12.125     15.375 -0.91923882 0.3579707
#>   p_adjusted reason
#> 1          1   <NA>
#> 2          1   <NA>
#> 3          1   <NA>
#> 4          1   <NA>
#> 5          1   <NA>
#> 6          1   <NA>
#> 7          1   <NA>
#> 8          1   <NA>
#> 9          1   <NA>
    plot_forest(res)


    # Do the communities differ with diet, in each site? Tests of the
    # distances, a row per site.
    counts <- matrix(rpois(72 * 20, 20), 72, 20, dimnames = list(NULL, paste0('f', 1:20)))
    gut_high <- meta$site == 'gut' & meta$diet == 'high'
    counts[gut_high, 1:4] <- counts[gut_high, 1:4] * 3
    res <- permanova(bray(counts), 'diet', meta, split = 'site')
    res
#> # A data.frame: 3 × 10
#> # Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity, Split by site
#> # Split by site: 3 levels
#> # Permutations: 999 (free)
#>   site  test      stat_name statistic r_squared p_value p_adjusted      z n_perm
#>   <fct> <chr>     <chr>         <dbl>     <dbl>   <dbl>      <dbl>  <dbl>  <int>
#> 1 gut   permanova F            34.1      0.608    0.001      0.003 30.2      999
#> 2 oral  permanova F             1.73     0.0729   0.047      0.094  1.88     999
#> 3 skin  permanova F             0.967    0.0421   0.495      0.495 -0.121    999
#> # … 1 more column: n_samples <int>
#> # Attributes: method, n_samples, permutation, by, p_adjust, table, split, fits
#> 
#> # P-values adjusted by Holm's method over the 3 levels.
#> # These tests don't say whether the effect differs between the levels of site.
#> #   For that, test the interaction: permanova(dm, ~ diet * site, data, by =
#> #   "margin").
    plot(res)
#> Plotting with plot_dotchart(). Also available for this object: plot_null().


    # Which features? A volcano plot per site.
    res <- linda(counts, groups = 'diet', data = meta, split = 'site')
    head(res)
#> # A data.frame: 6 × 10
#> # LinDA
#> # Split by site: 3 levels
#>   site  feature covariate log2_fc    se      t   dof  p_value p_adjusted reject
#>   <fct> <chr>   <chr>       <dbl> <dbl>  <dbl> <dbl>    <dbl>      <dbl>  <lgl>
#> 1 gut   f1      dietlow   -1.7    0.113 -15       22 5.16e-13   1.55e-11   TRUE
#> 2 gut   f2      dietlow   -1.55   0.135 -11.5     22 9.35e-11   1.87e-09   TRUE
#> 3 gut   f3      dietlow   -1.32   0.136  -9.72    22 2.01e-09   3.02e-08   TRUE
#> 4 gut   f4      dietlow   -1.45   0.095 -15.3     22  3.3e-13   1.55e-11   TRUE
#> 5 gut   f5      dietlow    0.0716 0.156   0.46    22     0.65      0.949  FALSE
#> 6 gut   f6      dietlow   -0.202  0.143  -1.41    22    0.173      0.618  FALSE
#> # Attributes: method, n_samples, alpha, log_base, formula, term,
#> #   zero_handling, outlier_pct, p_adjust, split, fits
#> 
#> # P-values adjusted by Benjamini-Hochberg over the 3 levels.
#> # These tests don't say whether the effect differs between the levels of site.
#> #   For that, test the interaction: linda(counts, ~ diet * site, data).
    plot_volcano(res)


    # How many features would more samples of each site find?
    plot_curve(species_accumulation(counts, groups = 'diet', data = meta, split = 'site'))


    # A heatmap with a block of columns per site.
    plot_abundance(counts, 'diet', meta, split = 'site')


    # An ordination of each site's samples, in panels.
    counts <- matrix(rpois(72 * 10, 20), 72)
    counts[meta$diet == 'high', 1:3] <- 2 * counts[meta$diet == 'high', 1:3]
    ord <- pcoa(bray(counts), data = meta, split = 'site')
    plot_scatter(ord, 'diet', meta, ellipses = 'data')

    as.data.frame(ord, part = 'axes')
#>   site  axis eigenvalue proportion reason
#> 1  gut PCoA1 0.16605120 0.49239357   <NA>
#> 2  gut PCoA2 0.04467665 0.13248020   <NA>
#> 3  gut PCoA3 0.04026445 0.11939663   <NA>
#> 4 oral PCoA1 0.17560938 0.52114976   <NA>
#> 5 oral PCoA2 0.04603424 0.13661418   <NA>
#> 6 oral PCoA3 0.03304938 0.09807948   <NA>
#> 7 skin PCoA1 0.16722137 0.53132836   <NA>
#> 8 skin PCoA2 0.04643532 0.14754335   <NA>
#> 9 skin PCoA3 0.03628926 0.11530533   <NA>
```
