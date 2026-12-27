# Power and Sample Size for Tests of Alpha Diversity

How many samples per group does a study need to detect a difference in
alpha diversity? `alpha_power()` answers for the tests of
[`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md):
in closed form for the t-test and one-way ANOVA, from the effect size of
a pilot study (as Evident does) or one you give; and by resampling the
pilot's values for any of the tests, rank tests included (as
scikit-bio's `subsample_power()` does).

## Usage

``` r
alpha_power(
  x = NULL,
  groups = NULL,
  data = NULL,
  test = "auto",
  effect_size = NULL,
  sizes = "auto",
  power = NULL,
  alpha = 0.05,
  analytic = NULL,
  n_draws = 1000L,
  conf_level = 0.95,
  seed = 0L,
  split = NULL,
  cpus = n_cpus()
)
```

## Arguments

- x:

  The pilot study's alpha diversity values: a numeric vector, or a
  matrix or data frame with one column per metric, as
  [`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md)
  takes. Or `NULL` to plan from an `effect_size` alone (the analytic
  route only).

- groups:

  The pilot's groups: a vector with one value per sample, or the name of
  a column of `data`. Without `x`: the number of groups (default 2).

- data:

  Sample metadata, holding the column named in `groups`. Default:
  `NULL`. Samples with a missing value (`NA`) in a variable the call
  uses are left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- test:

  The test to plan for: an id or alias of
  [`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md)'s
  tests (see
  [`list_alpha_tests()`](https://cmmr.github.io/mieco/reference/alpha_tests.md)).
  Supported: `"alpha_ttest"`, `"alpha_wilcoxon"` (two groups),
  `"alpha_kruskal"` and a one-way `"alpha_lm"` (any number of groups).
  `"auto"` chooses as Evident does: the t-test for two groups and the
  one-way ANOVA (`"alpha_lm"`) for more. A message says which (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md));
  `NULL` is the same. Default: `"auto"`.

- effect_size:

  For the analytic route: Cohen's \\d\\ (two groups) or \\f\\ (one-way
  ANOVA). Default: estimated from `x` (see **Effect sizes**).

- sizes:

  The study sizes to evaluate: the number of samples in **each** group.
  A vector gives the same number in every group; a matrix with one
  column per group gives unequal designs, one row per study size.
  `"auto"` (the default) uses 10 evenly spaced whole numbers, from 3
  (or 2) to one less than the smallest group's size when resampling
  (which needs groups of 3 or more), and from 2 to the size that reaches
  a power of 0.95 (or `power`) in closed form, and says which (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md));
  `NULL` is the same.

- power:

  A target power, such as `0.8`: also solve for the smallest number of
  samples per group (equal groups) whose power reaches it. Analytic
  route only. Default: `NULL`.

- alpha:

  The significance level. Default: `0.05`.

- analytic:

  `NULL` (the default): in closed form when the test has one (the t-test
  and one-way ANOVA), else by resampling. `TRUE`: in closed form, or an
  error. `FALSE`: by resampling.

- n_draws:

  When resampling: the number of studies drawn at each size. Default:
  `1000`.

- conf_level:

  The confidence level of the intervals (`ci_lower`, `ci_upper`).
  Strictly between 0 and 1. Default: `0.95`.

- seed:

  When resampling: an integer seed for the draws. Default: `0`.

- split:

  To estimate the power separately within each level of a column of
  `data` (each body site, say), on that level's samples alone: its name,
  or one value per sample. Each level's samples are a pilot of their
  own, with their own effect size; it needs `x`. The plot has a panel
  per level. See "Splitting other analyses" below, and
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md).
  `NULL` (the default) for one analysis of all the samples.

- cpus:

  How many threads to use. Results are identical for any number.
  Default: all available CPU cores
  ([`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md)).

## Value

A data frame, a mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)) of kind
`power` (its plot:
[power_plots](https://cmmr.github.io/mieco/reference/power_plots.md)),
with one row per study size (and metric, when `x` has several: a leading
`metric` column): `size` (or one `n_<group>` column per group, for
unequal sizes), `n_total`, `power`, and Wilson's interval `lower`,
`upper` (`NA` in closed form).

Attributes: `method` (`"alpha_power"`), `test`, `analytic`, `alpha`,
`n_draws` (`NA` in closed form), `conf_level`; the effect size,
`effect_size` (one per metric) and `effect_type` (`"cohen_d"` or
`"cohen_f"`); and with `power`, `power_target` and `size_required` (one
per metric).

## Details

**Effect sizes**

As in Evident, from the pilot's values: for two groups, Cohen's \\d =
\|\bar{x}\_1 - \bar{x}\_2\| / s_p\\; for more, Cohen's \\f =
\sqrt{\sum_g (n_g / N)(\bar{x}\_g - \bar{x})^2} / s_p\\; with the pooled
standard deviation \\s_p^2 = \sum_g (n_g - 1) s_g^2 / (N - k)\\.
Conventionally, \\d\\ = 0.2, 0.5, 0.8 and \\f\\ = 0.1, 0.25, 0.4 are
small, medium and large effects (Cohen 1988).

**Closed form**

- Two groups (`alpha_ttest`): the power of Student's two-sided t-test,
  with both tails, \\df = n_1 + n_2 - 2\\ and noncentrality \\d
  \sqrt{n_1 n_2 / (n_1 + n_2)}\\: `power.t.test(strict = TRUE)` and
  statsmodels' `TTestIndPower`.
  [`alpha_ttest()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  itself defaults to Welch's test, which has no exact power formula;
  with equal group sizes the two hardly differ.

- More groups (`alpha_lm`): the one-way ANOVA's F test, with \\k - 1\\
  and \\N - k\\ degrees of freedom and noncentrality \\f^2 N\\:
  [`power.anova.test()`](https://rdrr.io/r/stats/power.anova.test.html)
  and statsmodels' `FTestAnovaPower`.

- With `power`, the per-group size is solved for (by Brent's method),
  rounded up, and checked: `size_required` is the smallest whole number
  whose power reaches `power`.

**Resampling**

At each size, `n_draws` studies are drawn from the pilot's values,
`sizes` from each group without replacement (scikit-bio's "ind" mode),
and each is tested as
[`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md)
would: Welch's t-test, the Wilcoxon rank-sum test (exact p-values for
small groups), Kruskal-Wallis, or the linear model's F test. Each draw
is tested by the same C code as those functions, all draws of a size at
once. The power is the share of draws with \\p \< \alpha\\, with
Wilson's interval. The draws come from `seed`, one random number stream
per study, so results are identical for any `cpus`.

**Reading the curve**

Power rises with the number of samples. Power from a pilot is
optimistic: the pilot's effect is estimated with error, more so when the
pilot is small. Resampling can't go beyond the pilot's group sizes; the
closed form can, under its assumptions (normal values, equal variances).

**Differences from Evident and scikit-bio**

- Evident solves for the total number of observations; `alpha_power()`
  solves for the number per group (equal groups) and reports both. For
  two groups Evident's total is `2 * ceiling(n)`, as here; for more
  groups it is not rounded.

- Evident tabulates power over `alpha` and the total; `alpha_power()`
  gives a power curve over the sizes, and solves only for the size.

- scikit-bio repeats its draws `num_runs` times; `alpha_power()` makes
  one run of `n_draws` draws, with Wilson's interval. Its grid of sizes
  leaves out its upper end; the default `sizes` includes it.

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

Cohen, J. (1988). *Statistical Power Analysis for the Behavioral
Sciences* (2nd ed.). Lawrence Erlbaum.

Rahman, G., McDonald, D., Gonzalez, A., Vázquez-Baeza, Y., Jiang, L., et
al. (2023). Determination of effect sizes for power analysis for
microbiome studies using large microbiome databases. *Genes*, 14, 1239.
[doi:10.3390/genes14061239](https://doi.org/10.3390/genes14061239)

## See also

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers;
[`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md),
[`permanova_power()`](https://cmmr.github.io/mieco/reference/permanova_power.md),
[power_plots](https://cmmr.github.io/mieco/reference/power_plots.md)

## Examples

``` r
    # A pilot study: Shannon diversity of 20 samples in two diets.
    set.seed(1)
    meta <- data.frame(diet = rep(c('A', 'B'), each = 10))
    shannon <- c(rnorm(10, 3.0, 0.4), rnorm(10, 3.4, 0.4))

    # Power of the t-test from the pilot's effect size, and the samples
    # per group for 80% power.
    pwr <- alpha_power(shannon, 'diet', meta, power = 0.8)
#> test = alpha_ttest: there are 2 groups.
#> sizes = 2, 3, 4, 6, 7, 8, 9, 11, 12, 13: to a power of 0.8.
    pwr
#> # A data.frame: 10 × 5
#> # Power of Student's t-test (alpha = 0.05; d = 1.19)
#>     size n_total power lower upper
#>    <int>   <int> <dbl> <dbl> <dbl>
#>  1     2       4 0.114    NA    NA
#>  2     3       6 0.205    NA    NA
#>  3     4       8 0.296    NA    NA
#>  4     6      12 0.463    NA    NA
#>  5     7      14 0.536    NA    NA
#>  6     8      16 0.603    NA    NA
#>  7     9      18 0.661    NA    NA
#>  8    11      22 0.758    NA    NA
#>  9    12      24 0.797    NA    NA
#> 10    13      26 0.831    NA    NA
#> # Attributes: method, test, analytic, alpha, n_draws, conf_level, effect_size,
#> #   effect_type, power_target, size_required
    attr(pwr, 'size_required')
#> shannon 
#>      13 
    plot(pwr)


    # The Wilcoxon test, by resampling the pilot.
    alpha_power(shannon, 'diet', meta, test = 'wilcoxon', n_draws = 200)
#> sizes = 3, 4, 5, 6, 7, 8, 9: to one less than the smallest group.
#> # A data.frame: 7 × 5
#> # Power of Wilcoxon Rank-Sum Test (alpha = 0.05; d = 1.19)
#>    size n_total power lower  upper
#>   <int>   <int> <dbl> <dbl>  <dbl>
#> 1     3       6 0     0     0.0188
#> 2     4       8 0.27  0.213 0.335
#> 3     5      10 0.25  0.195 0.314
#> 4     6      12 0.315 0.255 0.382
#> 5     7      14 0.405 0.339 0.474
#> 6     8      16 0.58  0.511 0.646
#> 7     9      18 1     0.981 1
#> # Attributes: method, test, analytic, alpha, n_draws, conf_level, effect_size,
#> #   effect_type

    # Planning with no pilot: a medium effect (d = 0.5).
    alpha_power(effect_size = 0.5, power = 0.8)
#> test = alpha_ttest: there are 2 groups.
#> sizes = 2, 9, 16, 23, 30, 36, 43, 50, 57, 64: to a power of 0.8.
#> # A data.frame: 10 × 5
#> # Power of Student's t-test (alpha = 0.05; d = 0.5)
#>     size n_total  power lower upper
#>    <int>   <int>  <dbl> <dbl> <dbl>
#>  1     2       4 0.0615    NA    NA
#>  2     9      18 0.17      NA    NA
#>  3    16      32 0.278     NA    NA
#>  4    23      46 0.382     NA    NA
#>  5    30      60 0.478     NA    NA
#>  6    36      72 0.553     NA    NA
#>  7    43      86 0.63      NA    NA
#>  8    50     100 0.697     NA    NA
#>  9    57     114 0.754     NA    NA
#> 10    64     128 0.801     NA    NA
#> # Attributes: method, test, analytic, alpha, n_draws, conf_level, effect_size,
#> #   effect_type, power_target, size_required

    # Three groups, one-way ANOVA, f = 0.25.
    alpha_power(effect_size = 0.25, groups = 3, sizes = c(10, 20, 40, 60))
#> test = alpha_lm: there are 3 groups.
#> # A data.frame: 4 × 5
#> # Power of One-Way ANOVA (alpha = 0.05; f = 0.25)
#>    size n_total power lower upper
#>   <int>   <int> <dbl> <dbl> <dbl>
#> 1    10      30 0.195    NA    NA
#> 2    20      60 0.374    NA    NA
#> 3    40     120 0.676    NA    NA
#> 4    60     180 0.855    NA    NA
#> # Attributes: method, test, analytic, alpha, n_draws, conf_level, effect_size,
#> #   effect_type
```
