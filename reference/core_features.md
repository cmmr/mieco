# Core Features (the Core Microbiome)

The **core microbiome**: the features (taxa, ASVs, genes) found in most
samples. A sample **has** a feature when the feature reaches `detection`
there, and a feature is **core** when it is in at least `prevalence` of
the samples: by default, non-zero in at least half of them. `detection`
and `prevalence` mean what they mean in
[`filter_features()`](https://cmmr.github.io/mieco/reference/filter_features.md),
fractions or counts (see **The rule**); only `prevalence`'s default
differs. `core_features()` reports every feature's prevalence and
abundance with the core at one (`detection`, `prevalence`) pair, and
keeps how the core changes over a grid of both, which its
[plot()](https://cmmr.github.io/mieco/reference/core_features_plots.md)
draws. `core_abundance()` returns only the core's share of each sample.

## Usage

``` r
core_features(
  counts,
  groups = NULL,
  data = NULL,
  detection = 0,
  prevalence = 0.5,
  detections = NULL,
  prevalences = NULL,
  margin = 1L,
  split = NULL,
  cpus = n_cpus()
)

core_abundance(
  counts,
  groups = NULL,
  data = NULL,
  detection = 0,
  prevalence = 0.5,
  margin = 1L,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A table of counts or of relative abundances (samples \\\times\\
  features), or any of the objects listed under **Input Types**, with
  values of at least 0. Samples whose values are all 0 are left out,
  with a warning.

- groups:

  Optional: find the core separately within each group of samples (a
  habitat, a body site, a host stage, ...). One value per sample,
  matched to the samples by name when both are named, else in the
  samples' order; or, with `data`, the name of one of its columns.
  Samples whose group is `NA` are left out. Default: `NULL`, one core of
  every sample.

- data:

  Optional sample metadata: a data frame with one row per sample,
  holding `groups` as a column. Rows are matched to the samples in
  `counts` by row name; without row names, they must be in the same
  order as the samples. Default: `NULL`. Samples with a missing value
  (`NA`) in a variable the call uses are left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- detection:

  How abundant a feature must be in a sample for the sample to have it,
  **at least** (`>=`): a fraction (above 0 and below 1) is a share of
  the sample's total (`0.001` is 0.1%); 1 or more is in the table's own
  units, such as reads (exactly `1` is one read); `0` is any non-zero
  value (`> 0`). Default: `0`.

- prevalence:

  In how many samples (of its group) a feature must be for it to be
  core, **at least** (`>=`): a fraction (above 0 and below 1) is a share
  of the samples; a whole number of 1 or more is a number of samples
  (exactly `1` is one sample); `Inf` is every sample (of each group);
  `0` makes every feature core. Default: `0.5`, at least half of the
  samples
  ([`filter_features()`](https://cmmr.github.io/mieco/reference/filter_features.md)'s
  default is `1`: a filter keeps anything observed, a core needs a
  majority).

- detections:

  The detection limits of the grid that the plots draw (`n_present_grid`
  and `core_sizes`), each read as `detection` is: all fractions, or all
  1 or more (with 0 in either), and of the kind of `detection`. Default:
  `NULL`, 0 and then 19 values log-spaced from 0.001 to the largest
  relative abundance in the table (below 1), as microbiome's
  `plot_core()` draws them; with a `detection` of 1 or more, from 1 to
  the largest value. `detection` is added if missing.

- prevalences:

  The prevalence thresholds of the grid of core sizes (`core_sizes`),
  each read as `prevalence` is: fractions, numbers of samples, or both.
  Default: `NULL`, q2-feature-table's fractions from 0.5 to 0.95
  (`seq(0.5, 1, length.out = 11)` without 1, which is one sample here;
  add `Inf` for every sample). `prevalence` is added if missing.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- split:

  To find the core separately within each level of a column of `data`
  (each body site, say), on that level's samples alone: its name, or one
  value per sample. The core is each level's own: what is prevalent in
  its samples. The curve and scatter plots show the levels; the heatmap
  of features is for one. See "Splitting other analyses" below, and
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md).
  `NULL` (the default) for one analysis of all the samples.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

`core_features()`: a data frame, a mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)) of kinds
`c("core_features", "features")` (its plots:
[core_features_plots](https://cmmr.github.io/mieco/reference/core_features_plots.md)),
with one row per feature that has a non-zero value in at least one
sample (with `groups`, per group and feature: in one of the group's
samples). Rows are ordered by group, then core features first, then by
prevalence and by mean abundance (both descending), ties in the table's
order. Columns:

- `group`:

  The group (a factor; only with `groups`).

- `feature`:

  The feature's name (its index if it has none).

- `n_present`:

  The number of samples that have the feature (at or above `detection`;
  above 0 for `detection = 0`).

- `prevalence`:

  `n_present` over the number of samples (of the group).

- `mean_abundance`, `median_abundance`:

  The mean and median of the feature's relative abundances (each sample
  divided by its total) over the samples (of the group), zeros included.

- `core`:

  `TRUE` for a core feature.

Attributes (with `groups`, a value per group where it says so):

- `method`:

  `"core_features"`.

- `detection`, `prevalence`:

  As used.

- `n_samples`:

  The samples used (a named integer per group).

- `n_absent`:

  The features with no non-zero value, which have no row (per group).

- `n_left_out`:

  The samples left out: those whose values are all 0, and with `groups`,
  those whose group is `NA`.

- `core_abundance`:

  Each sample's sum of the relative abundances of the core features,
  named by sample (`NA` for a sample whose values are all 0). With
  `groups`, a list by group of its samples' values, each sample's from
  its own group's core.

- `quantiles`:

  q2-feature-table's seven-number summary of each row: a matrix with one
  row per row of the result and columns `"2%"`, `"9%"`, `"25%"`,
  `"50%"`, `"75%"`, `"91%"` and `"98%"`, the quantiles of the feature's
  relative abundances over the samples (of the group), zeros included,
  as [`stats::quantile()`](https://rdrr.io/r/stats/quantile.html)
  computes them (its default, type 7, is also pandas' linear
  interpolation). Like `n_present_grid`, it is not subset with the rows.

- `detections`, `prevalences`:

  The grids, sorted.

- `n_present_grid`:

  An integer matrix: the `n_present` of each row (rows as the result's)
  at each of `detections` (columns).

- `core_sizes`:

  An integer matrix: the number of core features at each detection
  (rows) and prevalence (columns) of the grids; with `groups`, a list of
  such matrices, by group.

`core_abundance()`: the core abundance of each sample, a numeric vector
with one value per sample, in their order (named when they are), `NA`
for samples left out. It is a mieco result of kinds `core_abundance` and
`alpha` (sample values, see
[mieco_alpha](https://cmmr.github.io/mieco/reference/mieco_alpha.md)),
titled "Core Abundance", which
[`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md)
can test. With `groups`, each sample's from its own group's core.

## Details

**The rule** (the owner's decision of 2026-12-16:
[`filter_features()`](https://cmmr.github.io/mieco/reference/filter_features.md)'s,
which
[`shared_features()`](https://cmmr.github.io/mieco/reference/shared_features.md)
reads too). Both thresholds are inclusive, and each is a fraction when
it is above 0 and below 1 and a count when it is 1 or more:

|  |  |
|----|----|
| `detection` | a sample has the feature when |
| `0` (default) | its value is non-zero (`> 0`) |
| above 0, below 1 | its share of the sample's total is at least `detection` |
| 1 or more | its value (reads, or the table's units) is at least `detection` |

|  |  |
|----|----|
| `prevalence` | a feature is core when it is in at least |
| `0` | no sample: every feature is core |
| above 0, below 1 (default `0.5`) | \\\lceil p \\ n \rceil\\ of the \\n\\ samples, and one |
| a whole number, 1 or more | that many samples |

With the defaults, a feature is core when it is non-zero in at least
half of the samples (5 of 10 is enough). \\p \\ n\\ is rounded to remove
floating-point error, so \\p = 0.85\\ of 60 samples needs 51. Exactly
`1` is a count (one read, one sample): the core of every sample is
`prevalence = Inf`. With `groups`, a fraction is a share of each group's
samples and a number is a number of samples in each group: "every sample
of each group", whatever the groups' sizes, is `prevalence = Inf`.
Samples whose values are all 0 are left out, so \\n\\ counts only the
others (unlike
[`filter_features()`](https://cmmr.github.io/mieco/reference/filter_features.md),
which keeps every sample). The abundances reported are always relative
abundances, whatever the kind of `detection`.

**Thresholds.** Studies of the core use detection limits from 0.001% to
4.5% and prevalences from 50% to 100% (100% the most common); Neu et al.
(2021) advise reporting the core at several of them, since a single
cutoff is arbitrary. The result keeps the core over a grid of both,
which the default plot shows.

**Depth.** A feature's prevalence depends on how deeply the samples were
sequenced: rare features are detected more often in deeper samples.
Compare cores of samples rarefied to the same depth
([`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md)), or use
a detection limit above the shallowest samples' \\1 / N\\.

The kernel is threaded over features, keeps sparse tables sparse, and
gives the same results for any `cpus`.

## Differences from microbiome and q2-feature-table

- microbiome's `core_members()` keeps features **above** `detection` in
  **more than** a fraction `prevalence` of the samples (more than 50% by
  default); mieco's are at least `detection` in at least `prevalence`,
  as q2's. microbiome's `include.lowest = TRUE` makes both its tests
  inclusive, as here (but for `detection = 0`, which here means
  present). For counts, microbiome's strict `detection = d` is
  `detection = d + 1` here, and its strict `prevalence = p` of \\n\\
  samples `prevalence = floor(p * n) + 1` (a number of samples); where
  no value equals `d` and \\p \\ n\\ is no whole number, the two rules
  agree. microbiome's `detection` is always a relative abundance; here
  `detection = 1` or more is a count.

- microbiome's defaults are `detection = 1/100` in `core_members()` and
  `0.1/100` in `core_abundance()`; mieco has one default, 0, as q2 and
  mia.

- microbiome's `plot_core()` heatmap orders features with equal sums of
  prevalences by their order in the table; mieco's, by their order in
  the result.

- microbiome's `core_abundance()` returns `NA` when the core is empty;
  mieco's is 0.

- microbiome's `plot_core(plot.type = "lineplot")` multiplies
  `prevalences` by 0.01, so with prevalences from 0 to 1 (as its help
  asks) every line counts the features present in about one sample;
  mieco's `core_sizes` use the fractions as given.

- q2-feature-table counts non-zero values in the table it is given (here
  `detection = 0`), and needs `fraction * n` samples computed in
  floating point, so that at its fraction 0.85 of 60 samples it asks for
  52 (\\0.85 \times 60\\ is a little above 51 in binary); mieco asks
  for 51. The two agree at every other fraction up to 59 samples. Its
  largest fraction, 1 (every sample), is here the number of samples.

- q2's summaries are of the table it is given (counts); mieco's
  `quantiles`, means and medians are of relative abundances, as q2's of
  a table of relative frequencies.

## Same names in other packages

microbiome has `core_members()`, `core_abundance()` (also
`core_abundance()` here: the same idea and arguments, see above) and
`plot_core()`; mia has `getCore()` and `getPrevalence()`; QIIME 2 has
`qiime feature-table core-features`. Attaching microbiome and mieco
together masks one `core_abundance()` with the other.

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

Shade, A., & Handelsman, J. (2012). Beyond the Venn diagram: the hunt
for a core microbiome. *Environmental Microbiology*, 14, 4–12.
[doi:10.1111/j.1462-2920.2011.02585.x](https://doi.org/10.1111/j.1462-2920.2011.02585.x)

Neu, A. T., Allen, E. E., & Roy, K. (2021). Defining and quantifying the
core microbiome: challenges and prospects. *PNAS*, 118, e2104429118.
[doi:10.1073/pnas.2104429118](https://doi.org/10.1073/pnas.2104429118)

Bolyen, E., Rideout, J. R., Dillon, M. R., et al. (2019). Reproducible,
interactive, scalable and extensible microbiome data science using QIIME
2. *Nature Biotechnology*, 37, 852–857.
[doi:10.1038/s41587-019-0209-9](https://doi.org/10.1038/s41587-019-0209-9)

Lahti, L., & Shetty, S. (2017–). *microbiome R package*.
<https://github.com/microbiome/microbiome>

## See also

[core_features_plots](https://cmmr.github.io/mieco/reference/core_features_plots.md),
[`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md)

## Examples

``` r
    # Features with any reads in at least half of the samples.
    res <- core_features(ex_counts)
    res
#> # A data.frame: 6 × 6
#> # Core features: 6 of 6 features, > 0 in >= 50% of samples (2 of 4)
#>   feature           n_present prevalence mean_abundance median_abundance  core
#>   <chr>                 <int>      <dbl>          <dbl>            <dbl> <lgl>
#> 1 Streptococcus             4       1            0.347          0.246     TRUE
#> 2 Bacteroides               4       1            0.251          0.00516   TRUE
#> 3 Haemophilus               4       1            0.156          0.0501    TRUE
#> 4 Propionibacterium         3       0.75         0.0631         0.00201   TRUE
#> 5 Staphylococcus            3       0.75         0.059          0.00138   TRUE
#> 6 Corynebacterium           2       0.5          0.124          0.000813  TRUE
#> # Attributes: method, detection, prevalence, n_samples, n_absent, n_left_out,
#> #   core_abundance, quantiles, detections, prevalences, n_present_grid,
#> #   core_sizes
    attr(res, 'core_abundance')
#> Saliva   Gums   Nose  Stool 
#>      1      1      1      1 

    # At least 0.1% of the community in every sample (all four: a
    # number of samples; prevalence = 1 would be one sample).
    core_features(ex_counts, detection = 0.001, prevalence = 4)
#> # A data.frame: 6 × 6
#> # Core features: 3 of 6 features, >= 0.1% of the sample in >= 4 samples
#>   feature           n_present prevalence mean_abundance median_abundance  core
#>   <chr>                 <int>      <dbl>          <dbl>            <dbl> <lgl>
#> 1 Streptococcus             4       1            0.347          0.246     TRUE
#> 2 Bacteroides               4       1            0.251          0.00516   TRUE
#> 3 Haemophilus               4       1            0.156          0.0501    TRUE
#> 4 Propionibacterium         3       0.75         0.0631         0.00201  FALSE
#> 5 Staphylococcus            3       0.75         0.059          0.00138  FALSE
#> 6 Corynebacterium           2       0.5          0.124          0.000813 FALSE
#> # Attributes: method, detection, prevalence, n_samples, n_absent, n_left_out,
#> #   core_abundance, quantiles, detections, prevalences, n_present_grid,
#> #   core_sizes

    # At least 100 reads in at least 2 samples.
    core_features(ex_counts, detection = 100, prevalence = 2)
#> # A data.frame: 6 × 6
#> # Core features: 1 of 6 features, >= 100 in >= 2 samples
#>   feature           n_present prevalence mean_abundance median_abundance  core
#>   <chr>                 <int>      <dbl>          <dbl>            <dbl> <lgl>
#> 1 Streptococcus             2       0.5          0.347          0.246     TRUE
#> 2 Bacteroides               1       0.25         0.251          0.00516  FALSE
#> 3 Haemophilus               1       0.25         0.156          0.0501   FALSE
#> 4 Corynebacterium           1       0.25         0.124          0.000813 FALSE
#> 5 Propionibacterium         1       0.25         0.0631         0.00201  FALSE
#> 6 Staphylococcus            1       0.25         0.059          0.00138  FALSE
#> # Attributes: method, detection, prevalence, n_samples, n_absent, n_left_out,
#> #   core_abundance, quantiles, detections, prevalences, n_present_grid,
#> #   core_sizes

    # The same features as filter_features() keeps.
    res <- core_features(ex_counts, detection = 0.01, prevalence = 0.75)
    res$feature[res$core]
#> [1] "Streptococcus"
    filter_features(ex_counts, detection = 0.01, prevalence = 0.75, value = 'names')
#> [1] "Streptococcus"

    # One core per group.
    groups <- rep(c('A', 'B'), length.out = nrow(ex_counts))
    res <- core_features(ex_counts, groups)
    res
#> # A data.frame: 12 × 7
#> # Core features, > 0 in >= 50% of samples:
#> #   A: 6 of 6 (2 samples)
#> #   B: 6 of 6 (2 samples)
#>    group feature           n_present prevalence mean_abundance median_abundance
#>    <fct> <chr>                 <int>      <dbl>          <dbl>            <dbl>
#>  1 A     Haemophilus               2        1         0.262            0.262
#>  2 A     Streptococcus             2        1         0.246            0.246
#>  3 A     Propionibacterium         2        1         0.126            0.126
#>  4 A     Bacteroides               2        1         0.00389          0.00389
#>  5 A     Corynebacterium           1        0.5       0.246            0.246
#>  6 A     Staphylococcus            1        0.5       0.117            0.117
#>  7 B     Bacteroides               2        1         0.499            0.499
#>  8 B     Streptococcus             2        1         0.448            0.448
#>  9 B     Haemophilus               2        1         0.0499           0.0499
#> 10 B     Staphylococcus            2        1         0.00138          0.00138
#> 11 B     Corynebacterium           1        0.5       0.000813         0.000813
#> 12 B     Propionibacterium         1        0.5       0.000564         0.000564
#> # … 1 more column: core <lgl>
#> # Attributes: method, detection, prevalence, n_samples, n_absent, n_left_out,
#> #   core_abundance, quantiles, detections, prevalences, n_present_grid,
#> #   core_sizes

    core_abundance(ex_counts, detection = 0.01)
#>      Saliva        Gums        Nose       Stool 
#> 0.991304348 0.993227991 0.023738872 0.003252033 
```
