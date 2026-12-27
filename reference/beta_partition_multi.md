# Multiple-site partition of beta diversity

Baselga's multiple-site dissimilarity of a whole set of samples, and its
partition into turnover and nestedness (presence/absence) or balanced
variation and abundance gradients (abundances), as betapart's
`beta.multi()` and `beta.multi.abund()` compute them; and, with
`n_sites`, the same for random subsets of a fixed number of samples, as
`beta.sample()` and `beta.sample.abund()`.

## Usage

``` r
beta_partition_multi(
  counts,
  index = "sorensen",
  margin = 1L,
  norm = "none",
  n_sites = NULL,
  n_draws = 100L,
  seed = 0L,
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

- n_sites:

  `NULL` (the default) for the values of all the samples only; or a
  number of samples (at least 2, at most the number of samples) to draw,
  without replacement, `n_draws` times (betapart's `sites`).

- n_draws:

  How many random subsets of `n_sites` samples to draw (betapart's
  `samples`). Default: `100`.

- seed:

  Random seed for the draws: any integer. Results are the same for a
  given seed, whatever `cpus`.

- data:

  Only for `split`: a data frame of sample metadata with the column that
  it names, whose rows are matched to the samples by row name (else in
  their order).

- split:

  To partition the dissimilarity separately within each level of a
  column of `data` (each body site, say), on that level's samples alone:
  its name, or one value per sample. The plot has a bar per level. The
  dissimilarity of more samples is larger: give `n_sites` to compare
  levels of different sizes. See "Splitting other analyses" below, and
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
`beta_partition_multi` that
[`plot_partition()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
draws (see
[beta_partition_plots](https://cmmr.github.io/mieco/reference/beta_partition_plots.md)):

- `value`: the three values of all the samples, named `turnover`,
  `nestedness` and `total` (or `balanced`, `gradient` and `total` for
  the abundance indices).

- With `n_sites`: `draws`, a matrix of the three values (columns) of
  each draw (rows); and `mean` and `sd`, their means and standard
  deviations.

Attributes: `index`, the family; `n_samples`, the number of samples
behind `value`; and with `n_sites`, `n_sites` and `n_draws`.

## Details

With \\N\\ samples, \\S_i\\ the number of features of sample \\i\\,
\\S_T\\ the number of features of all the samples together, and
\\b\_{ij}\\ the number of features in sample \\i\\ but not in sample
\\j\\, Baselga (2010, 2012) defines, with sums over the pairs \\i \<
j\\:

- \\\beta\_{SOR} = \frac{\sum \min(b\_{ij}, b\_{ji}) + \sum
  \max(b\_{ij}, b\_{ji})}{2(\sum_i S_i - S_T) + \sum \min(b\_{ij},
  b\_{ji}) + \sum \max(b\_{ij}, b\_{ji})}\\

- \\\beta\_{SIM} = \frac{\sum \min(b\_{ij}, b\_{ji})}{\sum_i S_i - S_T +
  \sum \min(b\_{ij}, b\_{ji})}\\, and \\\beta\_{SNE} = \beta\_{SOR} -
  \beta\_{SIM}\\

- \\\beta\_{JAC} = \frac{\sum \min(b\_{ij}, b\_{ji}) + \sum
  \max(b\_{ij}, b\_{ji})}{\sum_i S_i - S_T + \sum \min(b\_{ij},
  b\_{ji}) + \sum \max(b\_{ij}, b\_{ji})}\\

- \\\beta\_{JTU} = \frac{2 \sum \min(b\_{ij}, b\_{ji})}{\sum_i S_i -
  S_T + 2 \sum \min(b\_{ij}, b\_{ji})}\\, and \\\beta\_{JNE} =
  \beta\_{JAC} - \beta\_{JTU}\\

For abundances (Baselga 2017), \\b\_{ij}\\ is \\B\_{ij} = \sum_k
\max(x\_{ik} - x\_{jk}, 0)\\, and \\\sum_i S_i - S_T\\ is \\A = \sum_k
(\sum_i x\_{ik} - \max_i x\_{ik})\\; the Bray-Curtis values then have
the shapes of the Sorensen ones, and the Ruzicka values those of the
Jaccard ones. With two samples, each value is the pairwise one
([`beta_partition()`](https://cmmr.github.io/mieco/reference/beta_partition.md)).

**Multiple-site values depend on the number of samples:** they grow as
samples are added, so sets of different sizes can't be compared
directly. `n_sites` draws subsets of the same size from each set, as
Baselga (2010) recommends, and the means (or the distributions) of the
draws can be compared instead.

**Differences from betapart:** draws use mieco's own random number
generator (PCG; `seed`), not R's, so they differ from `beta.sample()`'s
while having the same distribution; the samples of each draw are taken
in their input order; `sd` is the standard deviation of the draws, as
`sd.values`; and the abundance indices can use relative abundances
(`norm`).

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

Baselga, A. (2010). Partitioning the turnover and nestedness components
of beta diversity. *Global Ecology and Biogeography*, 19, 134-143.
[doi:10.1111/j.1466-8238.2009.00490.x](https://doi.org/10.1111/j.1466-8238.2009.00490.x)

Baselga, A. (2012). The relationship between species replacement,
dissimilarity derived from nestedness, and nestedness. *Global Ecology
and Biogeography*, 21, 1223-1232.
[doi:10.1111/j.1466-8238.2011.00756.x](https://doi.org/10.1111/j.1466-8238.2011.00756.x)

Baselga, A. (2017). Partitioning abundance-based multiple-site
dissimilarity into components: balanced variation in abundance and
abundance gradients. *Methods in Ecology and Evolution*, 8, 799-808.
[doi:10.1111/2041-210X.12693](https://doi.org/10.1111/2041-210X.12693)

## See also

[`beta_partition()`](https://cmmr.github.io/mieco/reference/beta_partition.md)
for every pair of samples.

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers.

Other Partitioned metrics:
[`beta_partition()`](https://cmmr.github.io/mieco/reference/beta_partition.md),
[`bray_balanced()`](https://cmmr.github.io/mieco/reference/bray_balanced.md),
[`sorensen_turnover()`](https://cmmr.github.io/mieco/reference/sorensen_turnover.md)

## Examples

``` r
    beta_partition_multi(ex_counts)
#> Multiple-site partition of Sorensen Dissimilarity: 4 samples
#> 
#>   Turnover             0.125
#>   Nestedness           0.138
#>   Total                0.263

    # 50 draws of 4 samples.
    bm <- beta_partition_multi(ex_counts, 'jaccard', n_sites = 4, n_draws = 50)
    bm
#> Multiple-site partition of Jaccard Dissimilarity: 4 samples
#> 
#>                        All samples  50 draws of 4: mean (sd)
#>   Turnover             0.222        0.222 (   0)
#>   Nestedness           0.194        0.194 (   0)
#>   Total                0.417        0.417 (   0)
    plot(bm)
```
