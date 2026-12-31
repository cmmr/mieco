# First Distances Within Subjects

For repeated measures: how far each subject's community moves from one
time point (state) to the next, or from a baseline: the distance between
the subject's two samples, from a distance matrix. The same as
q2-longitudinal's `first-distances` action. Typical uses are the rate of
change of each subject's community (consecutive states), and how far it
is from its baseline (with `baseline`, such as recovery after
antibiotics).

## Usage

``` r
first_distances(
  dm,
  subjects,
  states,
  data = NULL,
  baseline = NULL,
  replicates = "error",
  seed = 0L,
  split = NULL
)
```

## Arguments

- dm:

  A distance matrix over samples: a `dist` object, such as from
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md) or
  [`bray()`](https://cmmr.github.io/mieco/reference/bray.md), or a
  symmetric numeric matrix. Its sample names are matched to `data`'s row
  names and to the names of `subjects` and `states`.

- subjects:

  The subject (individual) of each sample: one value per sample, matched
  to the samples by name when both are named, else in the samples'
  order; or, with `data`, the name of one of its columns (q2's
  `individual_id_column`). No `NA`s. With
  [mieco_key_defaults](https://cmmr.github.io/mieco/reference/mieco_key_defaults.md)
  on, a moxi file's `subject_key` when not given.

- states:

  The time point of each sample, as a number (days, weeks, or visit
  numbers): given as `subjects` is (q2's `state_column`). At least two
  distinct values; no `NA`s. With
  [mieco_key_defaults](https://cmmr.github.io/mieco/reference/mieco_key_defaults.md)
  on, a moxi file's `time_key` when not given.

- data:

  Optional sample metadata: a data frame with one row per sample,
  holding the columns named in `subjects` and `states`. Rows are matched
  to the samples in `dm` by row name, and rows for other samples are
  ignored; without row names, they must be in the same order as `dm`.
  Default: `NULL`. A missing value (`NA`) in a variable the call uses is
  an error, not left out: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- baseline:

  `NULL` (the default) for first differences, between consecutive
  states. Or one of the states: then each state is compared with it
  instead (static differences, such as changes from before a treatment).

- replicates:

  What to do when a subject has more than one sample at a state (q2's
  `replicate_handling`): `'error'` (the default), `'drop'` (that subject
  is left out of the pairs that involve the state) or `'random'` (one of
  them is picked at random, with `seed`).

- seed:

  An integer seed for `replicates = 'random'`. Default: `0`.

- split:

  To pair the samples separately within each level of a column of `data`
  (each body site, say), on that level's samples alone: its name, or one
  value per sample. A subject's samples are then paired within each
  level, so that one sampled at several sites at each time is not an
  error. The plot has a panel per level. See "Splitting other analyses"
  below, and
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md).
  `NULL` (the default) for one analysis of all the samples.

## Value

A data frame, a mieco result of kind `first_distances` (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)), one row per
pair of samples, ordered by pair of states and then by subject, with
columns `sample` (the later sample), `subject`, `state_from`, `state`
and `distance`. With `baseline`, attribute `baseline` holds it. Its
title (see [mieco](https://cmmr.github.io/mieco/reference/mieco.md)) is
"First Distances of" and the title of `dm`.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
distances against the state
([`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md);
see
[longitudinal_plots](https://cmmr.github.io/mieco/reference/longitudinal_plots.md)).

## Details

The pairs of samples are those of
[`first_differences()`](https://cmmr.github.io/mieco/reference/first_differences.md)
(see its **Pairs of samples**). Distances are read from the packed
triangle of `dm`, without forming the full matrix.

**Differences from q2-longitudinal**: those of
[`first_differences()`](https://cmmr.github.io/mieco/reference/first_differences.md),
and q2 reads the states from every row of its metadata, even samples
that are not in the distance matrix (whose pairs it then skips); mieco
takes them from the samples of `dm` alone.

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

Bokulich, N. A., Dillon, M. R., Zhang, Y., Rideout, J. R., Bolyen, E.,
Li, H., Albert, P. S., & Caporaso, J. G. (2018). q2-longitudinal:
longitudinal and paired-sample analyses of microbiome data. *mSystems*,
3, e00219-18.
[doi:10.1128/mSystems.00219-18](https://doi.org/10.1128/mSystems.00219-18)

## See also

Other longitudinal:
[`dysbiosis_score()`](https://cmmr.github.io/mieco/reference/dysbiosis_score.md),
[`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md),
[`first_differences()`](https://cmmr.github.io/mieco/reference/first_differences.md),
[`nmit()`](https://cmmr.github.io/mieco/reference/nmit.md),
[`subject_summary()`](https://cmmr.github.io/mieco/reference/subject_summary.md),
[`volatility()`](https://cmmr.github.io/mieco/reference/volatility.md)

## Examples

``` r
    meta <- data.frame(
      subject = rep(c('a', 'b', 'c', 'd'), each = 3),
      day     = rep(c(0, 7, 14), 4),
      row.names = sprintf('s%02d', 1:12) )
    counts <- matrix(rpois(12 * 5, 20), 12, dimnames = list(rownames(meta), letters[1:5]))

    fd <- first_distances(bray(counts), 'subject', 'day', meta)
    fd
#> # A data.frame: 8 × 5
#> # First Distances of Bray-Curtis Dissimilarity
#>   sample subject state_from state distance
#>   <chr>  <chr>        <dbl> <dbl>    <dbl>
#> 1 s02    a                0     7   0.0515
#> 2 s05    b                0     7   0.154
#> 3 s08    c                0     7   0.126
#> 4 s11    d                0     7   0.145
#> 5 s03    a                7    14   0.0714
#> 6 s06    b                7    14   0.147
#> 7 s09    c                7    14   0.101
#> 8 s12    d                7    14   0.128
    plot(fd)


    # Distance from day 0.
    first_distances(bray(counts), 'subject', 'day', meta, baseline = 0)
#> # A data.frame: 8 × 5
#> # First Distances of Bray-Curtis Dissimilarity
#>   sample subject state_from state distance
#>   <chr>  <chr>        <dbl> <dbl>    <dbl>
#> 1 s02    a                0     7   0.0515
#> 2 s05    b                0     7   0.154
#> 3 s08    c                0     7   0.126
#> 4 s11    d                0     7   0.145
#> 5 s03    a                0    14   0.0784
#> 6 s06    b                0    14   0.0881
#> 7 s09    c                0    14   0.133
#> 8 s12    d                0    14   0.202
#> # Attributes: baseline
```
