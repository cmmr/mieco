# Abundant, Rare and Conditionally Rare or Abundant Taxa

Classes each feature (taxon, OTU, ASV) by its relative abundance in
every sample as **abundant**, **rare**, or **conditionally** rare or
abundant, the six classes that environmental microbiome studies use to
split a community into abundant and rare sub-communities (the "rare
biosphere") and repeat their analyses on each.

## Usage

``` r
abundance_classes(
  counts,
  groups = NULL,
  data = NULL,
  abundant = 0.01,
  rare = 1e-04,
  rule = "all_samples",
  margin = 1L,
  split = NULL,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A table of counts or of relative abundances (samples \\\times\\
  features), or any of the objects listed under **Input Types**, with
  values of at least 0. Each sample is divided by its total. Samples
  whose values are all 0 are left out, with a warning.

- groups:

  Optional: class the features separately within each group of samples
  (a habitat, a season, ...), as studies that compare habitats do. One
  value per sample, matched to the samples by name when both are named,
  else in the samples' order; or, with `data`, the name of one of its
  columns. Samples whose group is `NA` are left out. Default: `NULL`,
  one set of classes over every sample.

- data:

  Optional sample metadata: a data frame with one row per sample,
  holding `groups` as a column. Rows are matched to the samples in
  `counts` by row name; without row names, they must be in the same
  order as the samples. Default: `NULL`. Samples with a missing value
  (`NA`) in a variable the call uses are left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- abundant:

  The threshold of abundance, a relative abundance: a feature is
  abundant in a sample when its relative abundance is **at least**
  `abundant`. A number between `rare` and 1. Default: `0.01` (1%).

- rare:

  The threshold of rarity, a relative abundance: a feature is rare in a
  sample when its relative abundance is **below** `rare`. A number
  between 0 and `abundant`. Default: `1e-4` (0.01%); some studies use
  `0.001` (0.1%).

- rule:

  How features are classed: `"all_samples"` (the default), by their
  relative abundance in each sample, into the six classes below; or
  `"mean"`, by their mean relative abundance over the samples, into
  abundant (at least `abundant`), rare (below `rare`) and moderate (the
  rest) only.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- split:

  To class the features separately within each level of a column of
  `data` (each body site, say), on that level's samples alone: its name,
  or one value per sample. A feature can be abundant in one level and
  rare in another. The plots have a panel per level. See "Splitting
  other analyses" below, and
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md).
  `NULL` (the default) for one analysis of all the samples.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A data frame, a mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)) of kinds
`c("abundance_classes", "features")` (its plots:
[abundance_classes_plots](https://cmmr.github.io/mieco/reference/abundance_classes_plots.md)),
with one row per feature, in the table's order (with `groups`, one per
group and feature, by group). Columns:

- `group`:

  The group (a factor; only with `groups`).

- `feature`:

  The feature's name (its index if it has none).

- `class`:

  Only with `rule = "all_samples"`: a factor with levels `AAT`, `ART`,
  `MT`, `CRT`, `CAT` and `CRAT` (see Details); `NA` for a feature whose
  values are all 0 (in the group).

- `pooled`:

  A factor with levels `abundant`, `moderate` and `rare`: with
  `rule = "all_samples"`, abundant for `AAT`, `CAT` and `CRAT`, moderate
  for `MT`, rare for `CRT` and `ART`; with `rule = "mean"`, the class by
  the mean. `NA` for a feature whose values are all 0.

- `min`, `max`, `mean`:

  The smallest, largest and mean relative abundance of the feature over
  the samples (of the group), zeros included.

- `n_present`:

  The number of samples with the feature (a value above 0).

- `n_abundant`, `n_rare`:

  The number of samples in which the feature is abundant (at least
  `abundant`) and rare (below `rare`, zeros included).

Attributes:

- `method`:

  `"abundance_classes"`.

- `abundant`, `rare`, `rule`:

  As used.

- `n_samples`:

  The samples used (with `groups`, a named integer per group).

- `n_left_out`:

  The samples left out: those whose values are all 0, and with `groups`,
  those whose group is `NA`.

## Details

With \\a\\ = `abundant` and \\r\\ = `rare`, the six classes of Dai et
al. (2016) and Chen et al. (2019), which each feature falls into exactly
one of:

|  |  |  |
|----|----|----|
| Class | Name | Relative abundance |
| `AAT` | always abundant | \\\ge a\\ in every sample |
| `ART` | always rare | \\\< r\\ in every sample |
| `MT` | moderate | \\\ge r\\ and \\\< a\\ in every sample |
| `CRT` | conditionally rare | \\\< a\\ in every sample, and \\\< r\\ in some, not all |
| `CAT` | conditionally abundant | \\\ge r\\ in every sample, and \\\ge a\\ in some, not all |
| `CRAT` | conditionally rare or abundant | \\\< r\\ in some samples and \\\ge a\\ in others |

A zero counts as rare. The class depends only on the feature's smallest
and largest relative abundance (`min` and `max`), which
[`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
draws against each other. Studies then pool the classes into the
abundant sub-community (`AAT`, `CAT` and `CRAT`, Chen et al.'s
"dominant" taxa) and the rare one (`CRT` and `ART`, which Chen et al.
also analyse apart), with `MT` in neither: the `pooled` column. Keep one
sub-community's features with
`counts[, res$feature[res$pooled %in% "rare"]]`, as the examples do.

The **regional** rule (`rule = "mean"`) classes features by their mean
relative abundance over the samples instead, with the same thresholds
and edges.

**Thresholds.** \\a = 1\\\\ and \\r = 0.01\\\\ (Chen et al. 2019; Xue et
al. 2018) are the most common; Dai et al. (2016) used \\r = 0.1\\\\. The
classes depend on how deeply the samples were sequenced: a sample of
\\N\\ reads cannot hold a non-zero relative abundance below \\1 / N\\,
so compare samples of similar depth (or rarefied ones,
[`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md)).

The kernel is
[`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md)'
(one pass over the table, threaded over features, keeping sparse tables
sparse), so results are the same for any `cpus`.

## Differences from the papers

The papers apply the rules with their own scripts, which give no rule
for a feature absent from every sample (it would be `ART` by the
letter); here its class is `NA`, so the rare classes hold only features
that were seen.

## Input Types

The `counts` parameter is designed to accept a simple numeric matrix,
but seamlessly supports objects from the following biological data
packages:

- `phyloseq`

- `rbiom`

- `SummarizedExperiment`

- `TreeSummarizedExperiment`

- `moxi`, as
  [`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md)
  returns

From such an object mieco takes its count table (the samples are its
columns in rbiom and SummarizedExperiment objects; phyloseq's
`taxa_are_rows` and a moxi object's axes say;
[`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md)
tells which matrix of a moxi object it is), its tree where a function
takes `tree` and it is not given, and its taxonomy where a function
reads one (`feature_groups` naming a rank, such as `"Phylum"`;
`taxonomy = TRUE`). Its sample metadata is `data` when `data` is not
given and another argument names a column of it, such as
`random_forest(biom, y = "Body Site")` or a formula's variables; the
call records no `data`, since the object carries it. Not for
[`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md),
[`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md)
and [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md),
whose defaults read "every column of `data`": give `data` to them. A
result made from the object (a distance matrix, an ordination) doesn't
carry the metadata: to plot it by a column, give `data` too, which can
be the object itself (`data = biom`) or rbiom's `biom$metadata`, whose
samples are its column `.sample` rather than row names; either is
matched to the samples by name, so it serves a result of some of the
samples too.

A table that a function returns from such an object
([`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md),
[`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md),
[`count_rollup()`](https://cmmr.github.io/mieco/reference/count_rollup.md),
the log-ratio transforms, zero replacements, QMP and batch corrections)
has the samples in rows, mieco's default orientation, however the object
stores them; a table given as such keeps its orientation (`margin`).

For large datasets, standard matrix operations may be slow. See
[`vignette('performance')`](https://cmmr.github.io/mieco/articles/performance.md)
for details on using optimized formats (e.g. sparse matrices) and
parallel processing.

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

- **[`split_level()`](https://cmmr.github.io/mieco/reference/mieco_split.md)**
  gives one level's ordinary result: exactly that of the same call on
  its samples. What the function chooses from the data (`"auto"`, the
  depths of a curve, the detection limits) or draws from it (a null
  model's pool) is each level's own.

- **A level that can't be analysed** (too few samples, one group) is a
  row of `NA`s, with the `reason`.

- **Samples with a missing value** in the split column are left out,
  with a warning.

- **Plots** draw a panel per level, on shared axes, or one figure with
  the levels inside it. A plot that can do neither is an error that
  names those that can (see
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md)).

`split` or `groups`? `groups` are compared within one analysis and one
plot (a curve for each); `split` makes an analysis, and a panel, for
each level. Both can be given, for different columns.

## References

Lynch, M. D. J., & Neufeld, J. D. (2015). Ecology and exploration of the
rare biosphere. *Nature Reviews Microbiology*, 13, 217-229.
[doi:10.1038/nrmicro3400](https://doi.org/10.1038/nrmicro3400)

Dai, T., Zhang, Y., Tang, Y., Bai, Y., Tao, Y., Huang, B., & Wen, D.
(2016). Identifying the key taxonomic categories that characterize
microbial community diversity using full-scale classification: a case
study of microbial communities in the sediments of Hangzhou Bay. *FEMS
Microbiology Ecology*, 92(10), fiw150.
[doi:10.1093/femsec/fiw150](https://doi.org/10.1093/femsec/fiw150)

Xue, Y., Chen, H., Yang, J. R., Liu, M., Huang, B., & Yang, J. (2018).
Distinct patterns and processes of abundant and rare eukaryotic plankton
communities following a reservoir cyanobacterial bloom. *ISME Journal*,
12, 2263-2277.

Chen, W., Ren, K., Isabwe, A., Chen, H., Liu, M., & Yang, J. (2019).
Stochastic processes shape microeukaryotic community assembly in a
subtropical river across wet and dry seasons. *Microbiome*, 7, 138.
[doi:10.1186/s40168-019-0749-8](https://doi.org/10.1186/s40168-019-0749-8)

## See also

[abundance_classes_plots](https://cmmr.github.io/mieco/reference/abundance_classes_plots.md),
[`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md)

## Examples

``` r
    res <- abundance_classes(ex_counts)
    res
#> # A data.frame: 6 × 9
#> # Abundance Classes: abundant at least 1%, rare below 0.01%, in each sample
#> #   abundant 6 (AAT 0, CAT 3, CRAT 3); moderate 0 (MT 0); rare 0 (CRT 0, ART 0)
#>   feature           class pooled       min   max   mean n_present n_abundant
#>   <chr>             <fct> <fct>      <dbl> <dbl>  <dbl>     <int>      <int>
#> 1 Streptococcus     CAT   abundant 0.00163 0.895 0.347          4          3
#> 2 Bacteroides       CAT   abundant 0.00198 0.993 0.251          4          1
#> 3 Corynebacterium   CRAT  abundant 0       0.493 0.124          2          1
#> 4 Haemophilus       CAT   abundant 0.00163 0.522 0.156          4          2
#> 5 Propionibacterium CRAT  abundant 0       0.248 0.0631         3          1
#> 6 Staphylococcus    CRAT  abundant 0       0.233 0.059          3          1
#> # … 1 more column: n_rare <int>
#> # Attributes: method, abundant, rare, rule, n_samples, n_left_out

    # The rare sub-community, for further analyses.
    rare <- ex_counts[, res$feature[res$pooled %in% 'rare']]

    # By mean relative abundance, with Dai et al.'s rare threshold.
    abundance_classes(ex_counts, rare = 0.001, rule = 'mean')
#> # A data.frame: 6 × 8
#> # Abundance Classes: abundant at least 1%, rare below 0.1%, by mean relative abundance
#> #   abundant 6; moderate 0; rare 0
#>   feature           pooled       min   max   mean n_present n_abundant n_rare
#>   <chr>             <fct>      <dbl> <dbl>  <dbl>     <int>      <int>  <int>
#> 1 Streptococcus     abundant 0.00163 0.895 0.347          4          3      0
#> 2 Bacteroides       abundant 0.00198 0.993 0.251          4          1      0
#> 3 Corynebacterium   abundant 0       0.493 0.124          2          1      2
#> 4 Haemophilus       abundant 0.00163 0.522 0.156          4          2      0
#> 5 Propionibacterium abundant 0       0.248 0.0631         3          1      1
#> 6 Staphylococcus    abundant 0       0.233 0.059          3          1      1
#> # Attributes: method, abundant, rare, rule, n_samples, n_left_out

    # Within each group.
    groups <- rep(c('A', 'B'), length.out = nrow(ex_counts))
    abundance_classes(ex_counts, groups)
#> # A data.frame: 12 × 10
#> # Abundance Classes: abundant at least 1%, rare below 0.01%, in each sample
#> #   A: abundant 5 (AAT 1, CAT 2, CRAT 2); moderate 1 (MT 1); rare 0 (CRT 0, ART 0)
#> #   B: abundant 3 (AAT 0, CAT 3, CRAT 0); moderate 1 (MT 1); rare 2 (CRT 2, ART 0)
#>    group feature           class pooled       min     max     mean n_present
#>    <fct> <chr>             <fct> <fct>      <dbl>   <dbl>    <dbl>     <int>
#>  1 A     Streptococcus     AAT   abundant 0.0218  0.47    0.246            2
#>  2 A     Bacteroides       MT    moderate 0.00198 0.0058  0.00389          2
#>  3 A     Corynebacterium   CRAT  abundant 0       0.493   0.246            1
#>  4 A     Haemophilus       CAT   abundant 0.00198 0.522   0.262            2
#>  5 A     Propionibacterium CAT   abundant 0.0029  0.248   0.126            2
#>  6 A     Staphylococcus    CRAT  abundant 0       0.233   0.117            1
#>  7 B     Streptococcus     CAT   abundant 0.00163 0.895   0.448            2
#>  8 B     Bacteroides       CAT   abundant 0.00451 0.993   0.499            2
#>  9 B     Corynebacterium   CRT   rare     0       0.00163 0.000813         1
#> 10 B     Haemophilus       CAT   abundant 0.00163 0.0982  0.0499           2
#> 11 B     Propionibacterium CRT   rare     0       0.00113 0.000564         1
#> 12 B     Staphylococcus    MT    moderate 0.00113 0.00163 0.00138          2
#> # … 2 more columns: n_abundant <int>, n_rare <int>
#> # Attributes: method, abundant, rare, rule, n_samples, n_left_out
```
