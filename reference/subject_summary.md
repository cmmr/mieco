# One Number per Subject

For repeated measures: reduces each subject's samples to one number (the
mean, the slope over time, the area under the curve, or the change from
baseline), so that an ordinary test of one value per subject can follow,
such as
[`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
or
[`alpha_ttest()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md).
This is the "summary measures" analysis of serial measurements (Matthews
et al. 1990), the safest repeated-measures analysis for small studies.

## Usage

``` r
subject_summary(
  x,
  subjects,
  states = NULL,
  data = NULL,
  measure = "mean",
  baseline = NULL
)
```

## Arguments

- x:

  The values: a numeric vector with one value per sample (such as from
  [`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md)),
  or a matrix or data frame with a row per sample and a column per
  metric (such as
  `sapply(c('shannon', 'observed'), alpha_div, counts = counts)`).
  Samples are matched to `data`, `subjects` and `states` by name when
  both have names, else by position. Values that are not finite (`NA`,
  `NaN`, `Inf`) are missing: each subject's summary uses its other
  samples, with a warning.

- subjects:

  The subject of each sample: whatever was sampled repeatedly (a person,
  a mouse, a plot of soil, a bioreactor). One value per sample, or the
  name of a column of `data`. With
  [mieco_key_defaults](https://cmmr.github.io/mieco/reference/mieco_key_defaults.md)
  on, a moxi file's `subject_key` when not given.

- states:

  The time of each sample, as a number (days, weeks, or visit numbers):
  one value per sample, or the name of a column of `data`. Not needed
  for `measure = 'mean'`. With
  [mieco_key_defaults](https://cmmr.github.io/mieco/reference/mieco_key_defaults.md)
  on, a moxi file's `time_key` when not given.

- data:

  A data frame of sample metadata, with a row per sample, holding
  `subjects` and `states` when they are column names. Its rows are
  matched to the samples of `x` by name when both have names, else by
  position. Its columns that have one value for every subject (such as
  each subject's group) are kept in the result. Default: `NULL`. Samples
  with a missing value (`NA`) in `subjects` or `states` are left out,
  with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- measure:

  The number each subject gets, from its own samples:

  - `'mean'` (the default): the average of its values.

  - `'slope'`: how fast its values rise (or fall, if negative) per unit
    of `states`: the slope of the least-squares straight line through
    them.

  - `'auc'`: the area under its curve (the values joined by straight
    lines in time order), divided by the time from its first sample to
    its last: the curve's average height. Dividing makes a subject
    followed for 21 days comparable with one followed for 28; the plain
    area grows with the length of follow-up.

  - `'change'`: its value at its last time point minus its value at
    `baseline`.

- baseline:

  For `measure = 'change'`: the time point to measure change from, one
  of the values of `states`. `NULL` (the default) for each subject's own
  first time point. A subject with no sample at `baseline` gets `NA`.

## Value

A data frame with a row per subject, its row names the subjects (in the
order of their factor levels, or sorted). Its columns:

- The subject: named as the column of `data` that `subjects` names, else
  `subject`.

- Every other column of `data` that has a single value within each
  subject (such as its group, sex or treatment), except `states`'s.

- `n_samples`: the number of the subject's samples.

- One column per metric of `x` (named as `x`'s columns, or for a vector,
  its variable name): the subject's summary.

A subject that has too few values for `measure` gets `NA`, with a
warning: `'slope'` and `'auc'` need two or more time points, and
`'change'` a value at `baseline` and at a later time point. Attributes:
`measure`, and `baseline` when given.

## Details

**Why one number per subject.** Samples from the same subject are alike:
a subject with high diversity on day 0 tends to have high diversity on
day 7 too. Tests that treat each sample as independent then see more
evidence than there is, and give p-values that are too small. Reducing
each subject to one number leaves values that really are independent,
one per subject, so an ordinary test (Wilcoxon's, the t-test) is
correct, whatever the number of samples per subject and however the
samples within a subject are related. A mixed model
([`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
with `(1 | subject)`) uses more of the data, but it relies on
assumptions about how each subject's samples vary, which few subjects
can't check.

**Choosing the measure.** Pick the one that answers the study's
question, before looking at the results: `'mean'` for "is diversity
higher in one group overall?", `'slope'` for "does it rise or fall
faster?", `'auc'` for the overall level when subjects were followed for
different times or sampled at different times, and `'change'` for "how
much did it move from before the treatment?". Trying several and
reporting the smallest p-value gives too many false positives.

**Details of the measures.** Each uses the subject's samples with a
finite value. Several samples of a subject at one time point are
averaged first for `'auc'` and `'change'`; `'mean'` and `'slope'` use
every sample. `'slope'` is `coef(lm(value ~ state))[2]` of the subject's
samples. The area of `'auc'` is the trapezoidal rule over the subject's
time points.

## References

Matthews, J. N. S., Altman, D. G., Campbell, M. J., & Royston, P.
(1990). Analysis of serial measurements in medical research. *BMJ*, 300,
230-235.
[doi:10.1136/bmj.300.6719.230](https://doi.org/10.1136/bmj.300.6719.230)

## See also

[`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
and
[`alpha_ttest()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
to compare the groups' summaries;
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
with `(1 | subject)` for a mixed model of the samples themselves;
[`first_differences()`](https://cmmr.github.io/mieco/reference/first_differences.md)
for each subject's change between consecutive time points.

Other longitudinal:
[`dysbiosis_score()`](https://cmmr.github.io/mieco/reference/dysbiosis_score.md),
[`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md),
[`first_differences()`](https://cmmr.github.io/mieco/reference/first_differences.md),
[`first_distances()`](https://cmmr.github.io/mieco/reference/first_distances.md),
[`nmit()`](https://cmmr.github.io/mieco/reference/nmit.md),
[`volatility()`](https://cmmr.github.io/mieco/reference/volatility.md)

## Examples

``` r
    # Ten subjects in two groups, each sampled on four to six days.
    set.seed(1)
    meta <- data.frame(
      subject = rep(sprintf('P%02d', 1:10), each = 6),
      group   = rep(c('ctrl', 'abx'), each = 30),
      day     = rep(c(0, 3, 7, 14, 21, 28), 10) )
    meta <- meta[-c(6, 17, 18, 40), ]
    rownames(meta) <- paste0('S', seq_len(nrow(meta)))
    dip  <- ifelse(meta$group == 'abx', -sin(pi * pmin(meta$day, 21) / 21), 0)
    adiv <- cbind(
      shannon  = 3 + dip + rnorm(nrow(meta)) / 4,
      observed = round(80 + 25 * dip + rnorm(nrow(meta), 0, 8)) )
    rownames(adiv) <- rownames(meta)

    # Each subject's average diversity over its follow-up.
    s <- subject_summary(adiv, 'subject', 'day', meta, measure = 'auc')
    s
#>     subject group n_samples  shannon observed
#> P01     P01  ctrl         5 3.088421 82.59524
#> P02     P02  ctrl         6 3.104643 78.00000
#> P03     P03  ctrl         4 2.824408 89.21429
#> P04     P04  ctrl         6 3.162405 76.42857
#> P05     P05  ctrl         6 2.945476 78.76786
#> P06     P06   abx         6 2.635638 71.50000
#> P07     P07   abx         5 2.551480 78.50000
#> P08     P08   abx         6 2.634769 64.16071
#> P09     P09   abx         6 2.614262 68.16071
#> P10     P10   abx         6 2.642970 72.33929

    # Then a test with one value per subject.
    alpha_wilcoxon(s[colnames(adiv)], 'group', s)
#> # A data.frame: 2 × 12
#> # Wilcoxon Rank-Sum Test
#>   metric   group1 group2    n1    n2     w   auc median_diff location_shift
#>   <chr>    <chr>  <chr>  <int> <int> <dbl> <dbl>       <dbl>          <dbl>
#> 1 shannon  abx    ctrl       5     5     0  0         -0.454         -0.454
#> 2 observed abx    ctrl       5     5     2  0.08      -7.27         -10.3
#> # … 3 more columns: ci_lower <dbl>, ci_upper <dbl>, p_value <dbl>
#> # Attributes: method, n_samples, contrast, conf_level, values

    # Change from day 0.
    subject_summary(adiv, 'subject', 'day', meta, measure = 'change', baseline = 0)
#>     subject group n_samples      shannon observed
#> P01     P01  ctrl         5  0.238990396       22
#> P02     P02  ctrl         6  0.583062388      -14
#> P03     P03  ctrl         4  0.183771920       -8
#> P04     P04  ctrl         6  0.240977745        2
#> P05     P05  ctrl         6 -0.234482952        9
#> P06     P06   abx         6  0.464605999       15
#> P07     P07   abx         5 -0.001377089        4
#> P08     P08   abx         6 -0.135840543      -17
#> P09     P09   abx         6  0.392465855       19
#> P10     P10   abx         6  0.395573505      -10
```
