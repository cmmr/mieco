# Cohesion

Two numbers per sample that summarise how connected its community is
(Herren & McMahon 2017): **positive cohesion** and **negative
cohesion**, the sums of each feature's relative abundance times its
positive, or negative, **connectedness** (its average null-corrected
correlation with the other features). Used as predictors of community
turnover and stability.

## Usage

``` r
assoc_cohesion(
  counts,
  x = NULL,
  null_model = "taxa_shuffle",
  n_draws = 200L,
  persistence = 0.05,
  min_abundance = 0,
  margin = 1L,
  seed = 0L,
  data = NULL,
  split = NULL,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of count data (samples \\\times\\ features).
  Typically contains absolute abundances (integer counts), although
  proportions are also accepted. Herren & McMahon advise against
  rarefying it first: rarefying weakens correlations.

- x:

  Associations to use instead of the null-corrected correlations: a
  result of an association method, such as
  [`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md),
  [`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md) or
  [`spiec_easi_mb()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md),
  or a symmetric matrix with the features' names, over the same features
  as `counts` (matched by name; features missing from `x` are dropped
  with a warning). Its values are used as they are (the script's "custom
  correlation matrix", which bypasses the null model). Default `NULL`:
  the null model's corrected correlations.

- null_model:

  How the null model shuffles the data: `'taxa_shuffle'` (the default,
  the paper's) permutes each other feature's values across the samples;
  `'row_shuffle'` permutes, in each sample, the other features' non-zero
  values among them (zeros stay). Herren & McMahon found the row shuffle
  better for even samples, and the taxa shuffle better when some
  features make up more than 20% of the community.

- n_draws:

  How many shuffles per feature. Default `200`, as the paper's.

- persistence:

  Keep only the features present in more than `ceiling(persistence * n)`
  of the \\n\\ samples (the script's `pers.cutoff` and rule). Default
  `0.05`, the paper's. Its README suggests features in at least 5 to 10
  samples.

- min_abundance:

  Also keep only the features whose mean relative abundance is at least
  this. Default `0`: no abundance filter.

- margin:

  If your samples are in the matrix's rows, set to `1L` (the default).
  If they are in columns, set to `2L`. Ignored when `counts` has a
  non-matrix class (phyloseq, rbiom, ...).

- seed:

  An integer seed for the null model's shuffles. Default `0L`.

- data:

  Only for `split`: a data frame of sample metadata with the column that
  it names, whose rows are matched to the samples by row name (else in
  their order).

- split:

  To compute cohesion separately within each level of a column of `data`
  (each body site, say), on that level's samples alone: its name, or one
  value per sample. The correlations between features are then those
  within the level (unless `x` gives them). The plot has a panel per
  level. See "Splitting other analyses" below, and
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md).
  `NULL` (the default) for one analysis of all the samples.

- cpus:

  How many threads to use. Results are the same for any number.

## Value

A data frame, a mieco result of kind `cohesion` (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)), one row per
sample (in the order of `counts`), with `sample`, `positive` and
`negative` (`NA` for a sample without counts). Its title is "Cohesion".
Attributes:

- `method`: `"assoc_cohesion"`.

- `connectedness`: a data frame of the kept features, with `feature`,
  `positive` and `negative`.

- `null_model`: `"taxa_shuffle"`, `"row_shuffle"`, or `"custom"` when
  `x` was given; and `n_draws` (with the null model).

- `dropped`: the features left out, by the filters or (with `x`) for
  missing from `x`.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws negative
against positive cohesion (see
[cohesion_plots](https://cmmr.github.io/mieco/reference/cohesion_plots.md)).

## Details

As Herren & McMahon's paper describes it, and their script's outputs
show:

1.  **Relative abundances** \\a\_{ki}\\: each sample's counts over its
    total, of all features. Samples whose total is 0 are left out (their
    cohesion is `NA`).

2.  **Filters**: the features present in more than \`ceiling(persistence

    - n)`samples, with mean relative abundance at least`min_abundance\`,
      are kept. Their relative abundances stay those of step 1.

3.  **Observed correlations** \\r\_{ij}\\: Pearson's, over the samples,
    between the kept features' relative abundances.

4.  **Null model**: for each focal feature \\i\\, `n_draws` times, the
    other features are shuffled (`null_model`) and their correlations
    with \\i\\ computed; \\i\\'s own values are kept. The expected
    correlation \\e\_{ij}\\ is the median over the draws (as
    [`stats::median()`](https://rdrr.io/r/stats/median.html): the mean
    of the two middle values for an even `n_draws`), and the corrected
    correlation is \\c\_{ij} = r\_{ij} - e\_{ij}\\. With `x`,
    \\c\_{ij}\\ are its values instead.

5.  **Connectedness** of feature \\i\\: the mean of its positive
    \\c\_{ij}\\ over \\j \ne i\\ (positive connectedness), and the mean
    of its negative ones (negative connectedness); 0 when there are
    none. A feature with the same relative abundance in every sample has
    no correlations, and connectedness 0.

6.  **Cohesion** of sample \\k\\: \\\sum_i a\_{ki} \cdot\\ positive
    connectedness, and \\\sum_i a\_{ki} \cdot\\ negative connectedness,
    over the kept features.

Each draw's random numbers come from its own stream, so results are the
same for any `cpus`.

**Size.** The null model takes time \\O(p^2 n \cdot\\ `n_draws`\\)\\ for
\\p\\ kept features and \\n\\ samples, split over `cpus` threads: 500
features over 100 samples with 200 draws take about 10 seconds on 4
threads (the script's README gives 30 to 60 minutes). Only the kept
features' relative abundances are held as a dense matrix.

**Caveats** (from the script's README): time series sampled at high
frequency (daily, say) may not leave enough time between samples for
real changes in abundance, and autocorrelation can inflate correlations;
and samples from sites that share few features can give spurious
correlations.

**Differences from the script** (CohesionScript v1.1):

- Medians are of exact draws from seeded streams, so results are
  reproducible (the script uses R's random numbers, and its README asks
  users to set a seed "before each randomization").

- `min_abundance` is an addition, as the README suggests.

**Same names in other packages.** igraph's `cohesion()` is a different
measure: a graph's vertex connectivity.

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

Herren, C. M., & McMahon, K. D. (2017). Cohesion: a method for
quantifying the connectivity of microbial communities. *The ISME
Journal*, 11, 2426–2438.

## See also

[`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md),
[`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md).

## Examples

``` r
    set.seed(1)
    basis <- matrix(rnorm(40 * 15), 40, 15)
    basis[, 2:5] <- basis[, 2:5] + basis[, 1]
    counts <- matrix(
      rpois(600, exp(basis + 4)), 40, 15,
      dimnames = list(paste0('S', 1:40), paste0('OTU', 1:15)) )

    coh <- assoc_cohesion(counts, n_draws = 50)
    coh
#> # A data.frame: 40 × 3
#> # Cohesion
#> # 15 features kept, 0 dropped; null model: taxa shuffle, 50 draws
#>    sample positive negative
#>    <chr>     <dbl>    <dbl>
#>  1 S1        0.115   -0.137
#>  2 S2        0.113   -0.125
#>  3 S3        0.133   -0.133
#>  4 S4        0.194   -0.157
#>  5 S5        0.128   -0.142
#>  6 S6        0.126   -0.134
#>  7 S7        0.165   -0.134
#>  8 S8        0.166   -0.142
#>  9 S9        0.145   -0.14
#> 10 S10       0.141   -0.142
#> # … 30 more rows
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, connectedness, null_model, n_draws, dropped
    attr(coh, 'connectedness')
#>    feature   positive    negative
#> 1     OTU1 0.20991885 -0.24935976
#> 2     OTU2 0.30677715 -0.12329088
#> 3     OTU3 0.18208474 -0.11270151
#> 4     OTU4 0.14480429 -0.12932141
#> 5     OTU5 0.19302517 -0.17553030
#> 6     OTU6 0.11095359 -0.11897934
#> 7     OTU7 0.04992459 -0.15572602
#> 8     OTU8 0.15820892 -0.14996614
#> 9     OTU9 0.10176610 -0.12532689
#> 10   OTU10 0.09905050 -0.08418483
#> 11   OTU11 0.08007834 -0.11977696
#> 12   OTU12 0.08190652 -0.09456999
#> 13   OTU13 0.12387283 -0.14250809
#> 14   OTU14 0.13017928 -0.15624773
#> 15   OTU15 0.11282173 -0.13623805
    plot(coh)


    # SparCC correlations instead of the null model
    assoc_cohesion(counts, x = sparcc(counts, n_draws = 10))
#> # A data.frame: 40 × 3
#> # Cohesion
#> # 15 features kept, 0 dropped; associations given
#>    sample positive negative
#>    <chr>     <dbl>    <dbl>
#>  1 S1        0.123  -0.112
#>  2 S2        0.13   -0.125
#>  3 S3        0.136  -0.143
#>  4 S4        0.265  -0.0838
#>  5 S5        0.149  -0.097
#>  6 S6        0.108  -0.146
#>  7 S7        0.219  -0.0975
#>  8 S8        0.194  -0.113
#>  9 S9        0.18   -0.112
#> 10 S10       0.156  -0.117
#> # … 30 more rows
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, connectedness, null_model, dropped
```
