# Partition beta diversity into turnover and nestedness

Baselga's partition of the dissimilarity between every pair of samples
into turnover and nestedness (presence/absence), or into balanced
variation and abundance gradients (abundances): all three distance
matrices of one family, computed in one pass, as betapart's
`beta.pair()` and `beta.pair.abund()` return them.

## Usage

``` r
beta_partition(
  counts,
  index = "sorensen",
  margin = 1L,
  norm = "none",
  pairs = NULL,
  clust = NULL,
  data = NULL,
  split = NULL,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of count data (samples \\\times\\ features). Values
  must not be negative.

- index:

  The family of dissimilarities, as betapart's `index.family`:
  `"sorensen"` (the default) or `"jaccard"`, of presence/absence, or
  `"bray"` (Bray-Curtis) or `"ruzicka"` (`"soergel"` is accepted too),
  of abundances.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- norm:

  Only for `index = "bray"` or `"ruzicka"`. Normalize the incoming
  counts first: `'none'` (the default, as betapart), `'percent'`
  (relative abundances), `'chord'`, `'hellinger'`, `'binary'`,
  `'chisq'`, or a library-size normalization (`'css'`, `'tmm'`, `'rle'`,
  `'rle_poscounts'` or `'gmpr'`; see
  [`size_factors()`](https://cmmr.github.io/mieco/reference/size_factors.md)).
  `'clr'`, `'rclr'` and `'log'` give negative values and are refused.

- pairs:

  Which combinations of samples should distances be calculated for? The
  default value (`NULL`) calculates all-vs-all. Provide a numeric or
  logical vector specifying positions in the distance matrix to
  calculate. See examples.

- clust:

  Whether and how to cluster the samples, as for any metric (see
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md)):
  the samples are ordered by the clustering of the **total**
  dissimilarity, and all three matrices are put in that order, so that
  they stay aligned. `NULL` (the default) keeps the input order.

- data:

  Only for `split`: a data frame of sample metadata with the column that
  it names, whose rows are matched to the samples by row name (else in
  their order).

- split:

  To partition the dissimilarities separately within each level of a
  column of `data` (each body site, say), on that level's samples alone:
  its name, or one value per sample. The result is then a table of the
  pairs of samples within levels;
  [`split_level()`](https://cmmr.github.io/mieco/reference/mieco_split.md)
  gives a level's three matrices. The plot has a panel per level. Not
  with `pairs`. See "Splitting other analyses" below, and
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md).
  `NULL` (the default) for one analysis of all the samples.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A list, a mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)) of kind
`beta_partition`, with three distance matrices (mieco results of kind
`dist`): `turnover`, `nestedness` and `total` for the presence/absence
indices, or `balanced`, `gradient` and `total` for the abundance
indices. Attribute `index` is the family.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws each
pair's two components against each other with
[`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(see
[beta_partition_plots](https://cmmr.github.io/mieco/reference/beta_partition_plots.md)).

## Details

The three matrices are those of the family's three metrics:

|  |  |  |  |
|----|----|----|----|
| `index` | `turnover` / `balanced` | `nestedness` / `gradient` | `total` |
| `"sorensen"` | [`sorensen_turnover()`](https://cmmr.github.io/mieco/reference/sorensen_turnover.md) | [`sorensen_nestedness()`](https://cmmr.github.io/mieco/reference/sorensen_turnover.md) | [`sorensen()`](https://cmmr.github.io/mieco/reference/sorensen.md) |
| `"jaccard"` | [`jaccard_turnover()`](https://cmmr.github.io/mieco/reference/sorensen_turnover.md) | [`jaccard_nestedness()`](https://cmmr.github.io/mieco/reference/sorensen_turnover.md) | [`jaccard()`](https://cmmr.github.io/mieco/reference/jaccard.md) |
| `"bray"` | [`bray_balanced()`](https://cmmr.github.io/mieco/reference/bray_balanced.md) | [`bray_gradient()`](https://cmmr.github.io/mieco/reference/bray_balanced.md) | [`bray()`](https://cmmr.github.io/mieco/reference/bray.md) |
| `"ruzicka"` | [`soergel_balanced()`](https://cmmr.github.io/mieco/reference/bray_balanced.md) | [`soergel_gradient()`](https://cmmr.github.io/mieco/reference/bray_balanced.md) | [`soergel()`](https://cmmr.github.io/mieco/reference/soergel.md) |

and are identical to theirs. Their formulas, and the debate about the
partition, are on those functions' pages.

**Differences from betapart:** the abundance indices can use relative
abundances (`norm`); the matrices are named `turnover`, `nestedness` and
`total` (or `balanced`, `gradient` and `total`) rather than `beta.sim`,
`beta.sne`, `beta.sor`, ...; and `pairs` computes only some of the
distances.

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

## References

Baselga, A. (2010). Partitioning the turnover and nestedness components
of beta diversity. *Global Ecology and Biogeography*, 19, 134-143.
[doi:10.1111/j.1466-8238.2009.00490.x](https://doi.org/10.1111/j.1466-8238.2009.00490.x)

Baselga, A. (2013). Separating the two components of abundance-based
dissimilarity: balanced changes in abundance vs. abundance gradients.
*Methods in Ecology and Evolution*, 4, 552-557.
[doi:10.1111/2041-210X.12029](https://doi.org/10.1111/2041-210X.12029)

Baselga, A., & Orme, C. D. L. (2012). betapart: an R package for the
study of beta diversity. *Methods in Ecology and Evolution*, 3, 808-812.
[doi:10.1111/j.2041-210X.2012.00224.x](https://doi.org/10.1111/j.2041-210X.2012.00224.x)

## See also

[`beta_partition_multi()`](https://cmmr.github.io/mieco/reference/beta_partition_multi.md)
for whole sets of samples.

Other Partitioned metrics:
[`beta_partition_multi()`](https://cmmr.github.io/mieco/reference/beta_partition_multi.md),
[`bray_balanced()`](https://cmmr.github.io/mieco/reference/bray_balanced.md),
[`sorensen_turnover()`](https://cmmr.github.io/mieco/reference/sorensen_turnover.md)

## Examples

``` r
    bp <- beta_partition(ex_counts)
    bp
#> Partition of Sorensen Dissimilarity: 4 samples, 6 pairs
#> 
#>   $turnover            Turnover             mean 0.075
#>   $nestedness          Nestedness           mean 0.096
#>   $total               Total                mean 0.171
    bp$turnover
#> # A dist: 4 samples (lower triangle)
#> # Simpson Dissimilarity (Sorensen Turnover)
#>       Saliva Gums Nose
#> Gums    0
#> Nose    0     0
#> Stool   0.25  0.2    0
#> # Attributes: method

    plot(bp)


    beta_partition(ex_counts, 'bray', norm = 'percent')
#> Partition of Bray-Curtis Dissimilarity: 4 samples, 6 pairs
#> 
#>   $balanced            Balanced variation   mean 0.891
#>   $gradient            Abundance gradient   mean    0
#>   $total               Total                mean 0.891
```
