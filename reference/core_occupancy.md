# Abundance-Occupancy Core (Shade & Stopnisek)

Ranks the features by how consistently they occur, then finds how many
of the top-ranked features it takes to account for the community's
Bray-Curtis dissimilarity (Shade & Stopnisek 2019): the **core** is the
top \\k\\ at the last rank where adding a feature still raises the mean
Bray-Curtis dissimilarity by at least 2%, or at the elbow of that curve.
A port of ShadeLab's script.

## Usage

``` r
core_occupancy(
  counts,
  groups = NULL,
  data = NULL,
  max_rank = 500L,
  rule = "last_increase",
  increase = 1.02,
  margin = 1L,
  split = NULL,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A table of counts, **rarefied to equal depth** (see
  [`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md)),
  samples \\\times\\ features, or any of the objects listed under
  **Input Types**. Other tables are accepted: with unequal depths,
  Bray-Curtis is computed on relative abundances, with a warning (see
  **Depth**). Samples whose values are all 0 are left out, with a
  warning.

- groups:

  Optional: time points, sites, genotypes, or any other grouping of the
  samples, to rank features by their occupancy **within** each group and
  by the number of groups they occupy fully (see **Ranking**). One value
  per sample, matched to the samples by name when both are named, else
  in the samples' order; or, with `data`, the name of one of its
  columns. Samples whose group is `NA` are left out. Default: `NULL`,
  rank by occupancy.

- data:

  Optional sample metadata: a data frame with one row per sample,
  holding `groups` as a column. Rows are matched to the samples in
  `counts` by row name; without row names, they must be in the same
  order as the samples. Default: `NULL`. Samples with a missing value
  (`NA`) in a variable the call uses are left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- max_rank:

  How many of the ranked features the Bray-Curtis curve adds, one at a
  time: the core is chosen among the top `max_rank`. Default: `500`, as
  the script (which says it "can be set to the entire length"); `Inf`,
  or any number above the number of features, adds them all.

- rule:

  Which cut-off makes the core (the `core` column): `"last_increase"`
  (default), the last rank whose feature raises the mean Bray-Curtis
  dissimilarity by at least `increase`; or `"elbow"`, the rank of the
  curve's largest first-order difference. Both are reported either way.

- increase:

  The ratio of the mean Bray-Curtis dissimilarity at rank \\k\\ to that
  at \\k - 1\\ that counts as an increase, at least (`>=`). Default:
  `1.02`, an increase of 2%.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- split:

  To rank the features and find the core separately within each level of
  a column of `data` (each body site, say), on that level's samples
  alone: its name, or one value per sample. The plots have a panel per
  level. See "Splitting other analyses" below, and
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
`c("core_occupancy", "features")` (its plots:
[core_occupancy_plots](https://cmmr.github.io/mieco/reference/core_occupancy_plots.md)),
with one row per feature, in rank order. Columns:

- `feature`:

  The feature's name (its index if it has none).

- `occupancy`:

  The share of the samples it is present (non-zero) in.

- `mean_abundance`:

  The mean over the samples of its relative abundance (each sample
  divided by its total), zeros included.

- `index`:

  With `groups` only: the ranking index, \\(\sum_g F_g + \sum_g \[F_g =
  1\]) / 2G\\, between 0 and 1 (see **Ranking**).

- `rank`:

  Its rank: by `index` with `groups`, else by `occupancy`, highest
  first; ties keep the table's order.

- `core`:

  `TRUE` for the core: rank at most `last_increase` (or `elbow`, by
  `rule`).

Attributes:

- `method`:

  `"core_occupancy"`.

- `curve`:

  A data frame, one row per rank \\k\\ up to `max_rank` (or the number
  of features): `rank`; `mean_bc`, the mean over the pairs of samples of
  their Bray-Curtis dissimilarity on the top \\k\\ features, with the
  samples' totals as denominators; `proportion_bc`, its share of
  `total_bc`; `increase`, `mean_bc` over that at the rank before (`NA`
  at rank 1); `fo_diff`, the first-order difference that finds the elbow
  (`NA` at the last rank). Also `as.data.frame(x, part = "curve")`.

- `last_increase`, `elbow`:

  The two cut-offs, ranks: the last rank whose `increase` is at least
  `increase` (1 if none is), and the rank of the largest `fo_diff`.

- `rule`, `increase`:

  As used.

- `total_bc`:

  The mean Bray-Curtis dissimilarity of the whole table, over the pairs
  of samples.

- `depth`:

  The samples' common total, or `NA` when they differ (and relative
  abundances were used).

- `n_samples`:

  The samples used (with `groups`, a named integer per group).

- `n_left_out`:

  The samples left out: those whose values are all 0, and with `groups`,
  those whose group is `NA`.

## Details

**Ranking.** Without `groups`, features are ranked by occupancy. With
`groups` (\\G\\ of them), by Shade & Stopnisek's index, which rewards
features that occur in every group and in every sample of a group: \$\$I
= \frac{\sum_g F_g + \sum_g \[F_g = 1\]}{2G},\$\$ \\F_g\\ the feature's
occupancy within group \\g\\. \\I = 1\\ for a feature present in every
sample. Ties keep the table's order of the features, as the script's
(stable) sort does, so they decide the order of equally ranked features
(common without `groups`, where occupancy takes only \\n + 1\\ values).

**The curve.** For the top \\k\\ features, each pair of samples \\i, j\\
has the Bray-Curtis dissimilarity of those features with the samples'
totals \\N\\ as denominator, \\\sum\_{f \le k} \|x\_{if} - x\_{jf}\| /
2N\\, which reaches the samples' Bray-Curtis dissimilarity at the last
feature; `mean_bc` is its mean over the pairs. The core is the top
`last_increase` features: past that rank, no feature adds 2% to the mean
dissimilarity. The elbow is the rank \\k\\ that maximizes \\(B_k - B_1)
/ k - (B_K - B_k) / (K - k)\\, \\B\\ the curve and \\K\\ its last rank,
which depends on `max_rank`.

**Depth.** The script divides by its one rarefaction depth. When the
samples' totals differ (beyond rounding), mieco computes each pair's
dissimilarity from relative abundances, \\\sum \|p\_{if} - p\_{jf}\| /
2\\, which equals the script's value at equal depth, and warns, as
[`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md)
does; occupancy still depends on depth, so rarefy first
([`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md)).

**The neutral model.** Shade & Stopnisek then compare the core with
Sloan's neutral model: core features above the model's prediction are
more frequent than dispersal alone explains, and so likely selected by
the host or environment. Fit it with
[`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md)
and give the result to `plot(x, neutral = )` (see
[core_occupancy_plots](https://cmmr.github.io/mieco/reference/core_occupancy_plots.md)),
or match its `partition` column by `feature`.

The curve's sums are threaded over features, keep sparse tables sparse,
and take \\O(\textrm{nnz} \log n)\\ time (the script's loop takes
\\O(n^2 k^2)\\); results are the same for any `cpus`.

## Differences from the script

- The script's index divides by the number of groups in its time example
  and by twice that in its genotype and site examples; mieco's is the
  latter, between 0 and 1. The ranking is the same.

- Without `groups`, the script has no ranking (its examples all have
  one); mieco ranks by occupancy, as the paper describes.

- The script's `IncreaseBC` is 0 at rank 1; mieco's `increase` is `NA`.
  When no rank after the first has an increase of 2%, the script's
  `lastCall` is missing (and its next steps fail); mieco's
  `last_increase` is 1.

- The script assumes equal depths (it is given one, `nReads`); see
  **Depth**. It needs at least 500 features; mieco takes `max_rank` and
  any number of features.

- The script's `fo_diffs` are those of `MeanBC`, as mieco's `fo_diff`;
  its last is `NaN`, here `NA`.

- The script fits the neutral model with Burns et al.'s `sncm.fit()`;
  mieco leaves it to
  [`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md).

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

Shade, A., & Stopnisek, N. (2019). Abundance-occupancy distributions to
prioritize plant core microbiome membership. *Current Opinion in
Microbiology*, 49, 50-58.
[doi:10.1016/j.mib.2019.09.008](https://doi.org/10.1016/j.mib.2019.09.008)

Stopnisek, N., & Shade, A. (2021). Persistent microbiome members in the
common bean rhizosphere: an integrated analysis of space, time, and
plant genotype. *The ISME Journal*, 15, 2708-2722.
[doi:10.1038/s41396-021-00955-5](https://doi.org/10.1038/s41396-021-00955-5)

Burns, A. R., Stephens, W. Z., Stagaman, K., Wong, S., Rawls, J. F.,
Guillemin, K., & Bohannan, B. J. M. (2016). Contribution of neutral
processes to the assembly of gut microbial communities in the zebrafish
over host development. *The ISME Journal*, 10, 655–664.
[doi:10.1038/ismej.2015.142](https://doi.org/10.1038/ismej.2015.142)

## See also

[core_occupancy_plots](https://cmmr.github.io/mieco/reference/core_occupancy_plots.md),
[`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md),
[`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md),
[`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md)

## Examples

``` r
    # Counts rarefied to equal depth, as the method expects.
    set.seed(1)
    p <- rgamma(80, 0.3); p <- p / sum(p)
    counts <- t(replicate(24, as.vector(rmultinom(1, 2000, rgamma(80, 20 * p)))))
    colnames(counts) <- sprintf('ASV%02d', 1:80)
    time <- rep(c('June', 'July', 'August'), each = 8)

    res <- core_occupancy(counts, time)
    res
#> # A data.frame: 80 × 6
#> # Abundance-Occupancy Core: 25 of 80 features (last 2% increase); elbow at 6
#> #   ranked by index over 3 groups of 24 samples
#>    feature occupancy mean_abundance index  rank  core
#>    <chr>       <dbl>          <dbl> <dbl> <int> <lgl>
#>  1 ASV05       1             0.189  1         1  TRUE
#>  2 ASV27       1             0.0769 1         2  TRUE
#>  3 ASV52       1             0.0521 1         3  TRUE
#>  4 ASV58       1             0.0604 1         4  TRUE
#>  5 ASV67       1             0.0734 1         5  TRUE
#>  6 ASV74       1             0.0705 1         6  TRUE
#>  7 ASV14       0.958         0.035  0.812     7  TRUE
#>  8 ASV23       0.958         0.0472 0.812     8  TRUE
#>  9 ASV13       0.917         0.023  0.792     9  TRUE
#> 10 ASV36       0.875         0.0144 0.771    10  TRUE
#> # … 70 more rows
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, curve, last_increase, elbow, rule, increase, total_bc,
#> #   depth, n_samples, n_left_out
    res$feature[res$core]
#>  [1] "ASV05" "ASV27" "ASV52" "ASV58" "ASV67" "ASV74" "ASV14" "ASV23" "ASV13"
#> [10] "ASV36" "ASV24" "ASV54" "ASV59" "ASV16" "ASV56" "ASV31" "ASV02" "ASV33"
#> [19] "ASV46" "ASV55" "ASV10" "ASV32" "ASV43" "ASV77" "ASV41"
    plot(res, 'curve')


    # The core against Sloan's neutral model: core features above its
    # prediction are likely selected by the environment.
    nm <- neutral_model(counts)
    plot(res, neutral = nm)
#> Plotting with plot_occurrence(). Also available for this object: plot_curve().

    merge(res[res$core, c('feature', 'rank')], nm[, c('feature', 'partition')])
#>    feature rank partition
#> 1    ASV02   17     above
#> 2    ASV05    1   neutral
#> 3    ASV10   21   neutral
#> 4    ASV13    9   neutral
#> 5    ASV14    7   neutral
#> 6    ASV16   14   neutral
#> 7    ASV23    8   neutral
#> 8    ASV24   11   neutral
#> 9    ASV27    2     above
#> 10   ASV31   16   neutral
#> 11   ASV32   22   neutral
#> 12   ASV33   18   neutral
#> 13   ASV36   10     above
#> 14   ASV41   25   neutral
#> 15   ASV43   23   neutral
#> 16   ASV46   19   neutral
#> 17   ASV52    3     above
#> 18   ASV54   12   neutral
#> 19   ASV55   20   neutral
#> 20   ASV56   15   neutral
#> 21   ASV58    4     above
#> 22   ASV59   13   neutral
#> 23   ASV67    5     above
#> 24   ASV74    6     above
#> 25   ASV77   24   neutral
```
