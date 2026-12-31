# First Differences Within Subjects

For repeated measures: how much a value changes within each subject from
one time point (state) to the next, or from a baseline. These paired
changes remove each subject's own level, so they show change over time
that pooled comparisons of time points can't (Bokulich et al. 2018). The
same as q2-longitudinal's `first-differences` action.

## Usage

``` r
first_differences(
  x,
  subjects,
  states,
  data = NULL,
  baseline = NULL,
  replicates = "error",
  margin = 1L,
  norm = "none",
  pseudocount = "auto",
  seed = 0L,
  split = NULL
)
```

## Arguments

- x:

  What to difference: a numeric vector with one value per sample (such
  as an
  [`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md)
  result); the name of a numeric column of `data` (q2's `metric`); or a
  count table (any of the types listed under **Input Types**), whose
  features are all differenced at once, after `norm`.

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
  holding the columns named in `x`, `subjects` and `states`. Rows are
  matched to the samples by row name (the names of `x`, or the sample
  names of a count table or `dm`), and rows for other samples are
  ignored; without row names, they must be in the samples' order. When
  `x` names one of its columns, its rows are the samples. Default:
  `NULL`. A missing value (`NA`) in a variable the call uses is an
  error, not left out: see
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

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- norm:

  For a count table, how to normalize it first: `'none'` (the default;
  the values as given), `'percent'` (relative abundances, q2's relative
  frequencies), `'clr'`, or any other `norm` of
  [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md).
  Ignored otherwise.

- pseudocount:

  Value added to counts to handle zeros when `norm = 'clr'` or `'log'`;
  ignored for other normalizations. `"auto"` (the default) adds nothing
  when `counts` has no zeros, else half the smallest value above zero,
  to two significant digits (0.5 for counts), and says so (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md));
  `NULL` is the same. See **Pseudocount** section.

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

A data frame, a mieco result of kind `first_differences` (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)), one row per
pair of samples, ordered by pair of states and then by subject (in the
order of their factor levels, or sorted), with columns:

- `sample`:

  The later sample of the pair (q2's index): its name, or its position
  when the samples have no names.

- `subject`:

  The subject.

- `state_from`:

  The earlier state (the baseline, with one).

- `state`:

  The later state.

- `difference`:

  The value at `state` minus the value at `state_from`. For a count
  table, one column per feature instead, named by feature.

Pairs whose difference is `NA` are left out, as q2 does. With
`baseline`, attribute `baseline` holds it.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
differences against the state
([`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md);
see
[longitudinal_plots](https://cmmr.github.io/mieco/reference/longitudinal_plots.md)).

## Details

**Pairs of samples**: the states are the distinct values of `states`
over all the samples, sorted. Without `baseline`, each pair of
consecutive states \\(t_k, t\_{k+1})\\ pairs, for every subject with a
sample at both, those two samples; with `baseline = b`, each pair is
\\(b, t)\\. A subject that skipped a state contributes nothing on either
side of it: one sampled at \\t_1\\ and \\t_3\\ but not \\t_2\\, when
another subject was sampled at \\t_2\\, gives no pair at all. This is
q2-longitudinal's rule, kept for parity. To compare each subject's
consecutive samples whatever their times, give `states` as each
subject's visit number (1, 2, 3, ...) instead.

To test the differences, use
[`stats::wilcox.test()`](https://rdrr.io/r/stats/wilcox.test.html) or
[`stats::t.test()`](https://rdrr.io/r/stats/t.test.html) on one pair of
states (q2's `pairwise-differences` action:
`first_differences(x, ..., baseline = s1)` and the rows whose `state` is
`s2`), or a linear mixed model with a random intercept per subject, as
q2-longitudinal's tutorial does.

**Differences from q2-longitudinal**:

- q2 returns the pairs in the arbitrary order of a Python set of
  subjects; mieco sorts them, and returns the subjects and states
  alongside the differences.

- q2 takes one feature of a table at a time (its `metric`); mieco
  differences them all, after `norm`.

- With `replicates = 'random'`, q2 draws with Python's unseeded
  `random.choice()` for each pair of states, and so does mieco, but with
  its own seeded generator (PCG, one stream per pair of states, subject
  and side of the pair): the picks differ from q2's, as from one q2 run
  to the next.

- q2 reads the states from every row of the metadata; mieco from the
  samples of `x` alone.

- `NA` in `subjects` or `states` is an error, as `groups` is elsewhere
  in mieco; q2 has no rule for it.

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

[`first_distances()`](https://cmmr.github.io/mieco/reference/first_distances.md),
[`volatility()`](https://cmmr.github.io/mieco/reference/volatility.md),
[`nmit()`](https://cmmr.github.io/mieco/reference/nmit.md).

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers.

Other longitudinal:
[`dysbiosis_score()`](https://cmmr.github.io/mieco/reference/dysbiosis_score.md),
[`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md),
[`first_distances()`](https://cmmr.github.io/mieco/reference/first_distances.md),
[`nmit()`](https://cmmr.github.io/mieco/reference/nmit.md),
[`subject_summary()`](https://cmmr.github.io/mieco/reference/subject_summary.md),
[`volatility()`](https://cmmr.github.io/mieco/reference/volatility.md)

## Examples

``` r
    # Four subjects, each sampled on days 0, 7 and 14.
    meta <- data.frame(
      subject = rep(c('a', 'b', 'c', 'd'), each = 3),
      day     = rep(c(0, 7, 14), 4),
      row.names = sprintf('s%02d', 1:12) )
    shannon <- c(2.1, 2.4, 2.2, 1.8, 2.0, 2.3, 2.5, 2.2, 2.6, 1.9, 2.1, 2.0)
    names(shannon) <- rownames(meta)

    first_differences(shannon, 'subject', 'day', meta)
#> # A data.frame: 8 × 5
#> # First Differences
#>   sample subject state_from state difference
#>   <chr>  <chr>        <dbl> <dbl>      <dbl>
#> 1 s02    a                0     7        0.3
#> 2 s05    b                0     7        0.2
#> 3 s08    c                0     7       -0.3
#> 4 s11    d                0     7        0.2
#> 5 s03    a                7    14       -0.2
#> 6 s06    b                7    14        0.3
#> 7 s09    c                7    14        0.4
#> 8 s12    d                7    14       -0.1

    # Changes from day 0.
    fd <- first_differences(shannon, 'subject', 'day', meta, baseline = 0)
    fd
#> # A data.frame: 8 × 5
#> # First Differences
#>   sample subject state_from state difference
#>   <chr>  <chr>        <dbl> <dbl>      <dbl>
#> 1 s02    a                0     7        0.3
#> 2 s05    b                0     7        0.2
#> 3 s08    c                0     7       -0.3
#> 4 s11    d                0     7        0.2
#> 5 s03    a                0    14        0.1
#> 6 s06    b                0    14        0.5
#> 7 s09    c                0    14        0.1
#> 8 s12    d                0    14        0.1
#> # Attributes: baseline
    plot(fd)


    # Every feature of a count table, as relative abundances.
    counts <- matrix(rpois(12 * 5, 20), 12, dimnames = list(rownames(meta), letters[1:5]))
    first_differences(counts, 'subject', 'day', meta, norm = 'percent')
#> # A data.frame: 8 × 9
#> # First Differences
#>   sample subject state_from state       a       b        c        d        e
#>   <chr>  <chr>        <dbl> <dbl>   <dbl>   <dbl>    <dbl>    <dbl>    <dbl>
#> 1 s02    a                0     7 -0.0254  0.0686 -0.0344   0.0212  -0.0299
#> 2 s05    b                0     7 -0.025   0.066  -0.0813   0.0313   0.00907
#> 3 s08    c                0     7 -0.114   0.0394  0.00635  0.0254   0.0427
#> 4 s11    d                0     7 -0.12    0.0353  0.00436  0.0305   0.0494
#> 5 s03    a                7    14  0.0608 -0.0337 -0.0062   0.0312  -0.0521
#> 6 s06    b                7    14 -0.0204 -0.0887  0.0359  -0.00855  0.0818
#> 7 s09    c                7    14  0.0833 -0.0679  0.00292 -0.00833 -0.01
#> 8 s12    d                7    14  0.0315  0.027  -0.0586   0.00901 -0.00901
```
