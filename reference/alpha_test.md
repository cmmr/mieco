# Alpha Diversity Testing

Runs any of mieco's tests of alpha diversity values by name, as
[`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md)
does for distance matrices: does a grouping, or a numeric variable,
explain differences in alpha diversity?

## Usage

``` r
alpha_test(
  x,
  test,
  groups = NULL,
  data = NULL,
  given = NULL,
  ...,
  formula = NULL,
  split = NULL
)
```

## Arguments

- x:

  The alpha diversity values: a numeric vector with one value per
  sample, such as from
  [`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md),
  or a matrix or data frame with a row per sample and a column per
  metric, such as
  `sapply(c('shannon', 'observed'), alpha_div, counts = counts)`,
  [`alpha_div_rarefied()`](https://cmmr.github.io/mieco/reference/rarefied_diversity.md)
  or
  [`hill_standardize()`](https://cmmr.github.io/mieco/reference/hill_extrapolation.md)
  build. Each metric is tested separately. Values that are not finite
  (`NA`, `NaN`, `Inf`) are missing, and left out of their metric's test.

- test:

  The name of a test: `"alpha_clme"`, `"alpha_cor"`, `"alpha_gam"`,
  `"alpha_kruskal"`, `"alpha_lm"`, `"alpha_ttest"`, or
  `"alpha_wilcoxon"`. Flexible matching is supported (see below).
  Programmatic access via
  [`list_alpha_tests()`](https://cmmr.github.io/mieco/reference/alpha_tests.md).

- groups:

  The variable to test: the name of a column of `data`, or a vector with
  one value per sample, matched to the samples of `x` by name when both
  are named, else in the same order. For
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  with `given` it may name several columns, the first of them the term
  of interest; with `formula`, it names the term of interest; see below.
  Each test takes categorical groups, numeric values, or both: see
  [`list_alpha_tests()`](https://cmmr.github.io/mieco/reference/alpha_tests.md).

- data:

  A data frame of sample metadata, with a row per sample, matched to the
  samples of `x` by row name when both have names, else by position.
  Default: `NULL`. Samples with a missing value (`NA`) in a variable the
  call uses are left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- given:

  For
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  [`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md)
  and
  [`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md)
  (`design = "model"` in
  [`list_alpha_tests()`](https://cmmr.github.io/mieco/reference/alpha_tests.md)),
  the covariates to adjust for: column names of `data`.
  `alpha_test(x, 'alpha_lm', 'treatment', meta, given = 'age')` is the
  model `~ treatment + age`, with `treatment` the term of interest.
  Default: `NULL`.

- ...:

  Further arguments for the test's function, such as `pairwise`,
  `p_adjust`, `conf_level`, `cpus`, `contrast` and `subjects`
  ([`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  [`alpha_ttest()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)),
  `strata`
  ([`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)),
  `posthoc`
  ([`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)),
  `by`, `at`, `trend`, `mu`, `alternative`
  ([`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)),
  `family`, `method`, `select`, `gamma`, `at`
  ([`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md)),
  `patterns`, `nodes`, `statistic`, `var_equal`, `n_bootstraps`, `seed`
  ([`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md)),
  or `method`
  ([`alpha_cor()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)).
  Each test keeps its own defaults.

- formula:

  Instead of `given`, for
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  a model with interactions or repeated measures: a one-sided formula
  over the columns of `data`, such as `~ treatment * age`, with at most
  one random intercept, `(1 | subject)`; for
  [`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md),
  with mgcv's smooth terms, such as
  `~ treatment + s(day, by = treatment)`; for
  [`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md),
  covariates and at most one random intercept. See
  [mieco_formula](https://cmmr.github.io/mieco/reference/mieco_formula.md)
  for what a formula may hold. Give it by name. The other tests take a
  formula of one variable, `~ treatment`, as `groups = "treatment"`.
  Default: `NULL`.

- split:

  To run the test separately within each level of a column of `data`
  (each body site, say): its name, or one value per sample. The result
  then has the rows of every level, with p-values adjusted over all of
  them (`split_adjust = "level"`, in `...`, for each level alone), and
  its plots a panel per level: see "Splitting" below. Give it by name.
  Not the same as `strata`. `NULL` (the default) for one analysis of all
  the samples.

## Value

The test's result, unchanged: `alpha_test(x, 'alpha_kruskal', ...)` is
identical to `alpha_kruskal(x, ...)`, attributes included. Every result
is a data frame with a row per metric (and pair, term or coefficient)
and a `method` attribute, the test's id. See
[`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md).

## Details

**List of Tests**

|  |  |  |
|----|----|----|
| Option / Function Name | Test Name | Groups |
| `alpha_clme` | Order-restricted trend test (CLME): are the levels' means ordered (increasing, decreasing, umbrella, tree)? | categorical or numeric (ordered levels) |
| `alpha_cor` | Spearman's or Pearson's correlation test | numeric |
| `alpha_gam` | Generalized additive model (mgcv's smooth curves, random effects, non-Gaussian families) | categorical or numeric |
| `alpha_kruskal` | Kruskal-Wallis test, with Dunn's post-hoc tests | categorical |
| `alpha_lm` | Linear model (ANOVA, regression, or a mixed model with `(1 \| subject)`) | categorical or numeric |
| `alpha_ttest` | Welch's (or Student's) t-test | categorical |
| `alpha_wilcoxon` | Wilcoxon rank-sum (Mann-Whitney) test | categorical |

**Which test.** For two groups,
[`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
(or
[`alpha_ttest()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md));
for more,
[`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
with `pairwise = TRUE` for Dunn's tests of each pair; for a numeric
variable,
[`alpha_cor()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md).
With covariates, or repeated measures of the same subjects, use
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md):
`formula = ~ treatment + age`, or `~ treatment + (1 | subject)`.
Treating repeated samples of a subject as independent is the most common
error in tests of alpha diversity: their values are correlated, so
p-values come out too small. For curves over time or a gradient whose
smoothness the data should choose,
[`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md)
(`test = 'gam'`) fits mgcv's GAMs. Whether the means of ordered groups
(doses, stages) rise, fall or peak:
[`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md)
(`test = 'clme'`), a one-sided test of the order; slopes along a numeric
variable:
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
with `trend`.

**Sequencing depth.** Alpha diversity depends on how deeply each sample
was sequenced. Test values that are comparable: rarefied
([`alpha_div_rarefied()`](https://cmmr.github.io/mieco/reference/rarefied_diversity.md)),
standardized to the same coverage or depth
([`hill_standardize()`](https://cmmr.github.io/mieco/reference/hill_extrapolation.md)),
or add log depth to a model (`~ treatment + log(depth)`).

**Groups and models.** The group tests compare the samples by one
variable, `groups`: a column name of `data`, or one value per sample.
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
fits a model of any number of variables: `groups` alone is the model
`~ groups`, and the covariates to adjust for are named in `given`. With
`formula`, `groups` is passed on as
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)'s
`term`, the term of interest (the one `pairwise = TRUE` compares and
plots show). A one-variable `formula` works for the group tests too.
Samples with a missing value (`NA`) in `groups` or a variable of
`formula` are left out, with a warning.

**Several metrics.** A matrix or data frame `x` gets a test per column,
and p-values are adjusted (`p_adjust`, with `pairwise = TRUE`) across
the pairs of each metric only, never across metrics or covariates. To
adjust a whole table, call
[`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) on its
`p_value` column.

**Flexible name matching**

Case insensitive and partial matching, ignoring anything but letters.
E.g. `test = 'Wilcoxon'`, `'Mann-Whitney'` or `'rank sum'` selects
`alpha_wilcoxon`; `'Kruskal-Wallis'`, `'KW'` or `'Dunn'` selects
`alpha_kruskal`; `'t-test'` or `'Welch'` selects `alpha_ttest`; `'lm'`,
`'ANOVA'`, `'lmer'`, `'mixed model'` or `'emmeans'` selects `alpha_lm`;
`'gam'`, `'mgcv'` or `'additive model'` selects `alpha_gam`; `'clme'` or
`'order restricted'` selects `alpha_clme`; and `'Spearman'`, `'Pearson'`
or `'correlation'` selects `alpha_cor` (whose `method` is still
`'spearman'` unless given).
[`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)'s
per-feature tests share some of these names; each wrapper finds its own.

Finished code should always use the full primary option name to avoid
ambiguity with future additions to the list of tests.

**Same names in other packages**

None known.

## Splitting

`split = "Body Site"` runs the function within each level of that
column, as if it were called on each level's samples alone, and combines
what it returns:

- **One result, of the same kind.** Every table has the split column
  first, a factor in the order of the levels (a factor's own, else
  sorted), and a column `reason` last.
  [`split_level()`](https://cmmr.github.io/mieco/reference/mieco_split.md)
  gives one level's ordinary result.

- **P-values are adjusted over all the levels** (`split_adjust = "all"`,
  by `p_adjust`): `p_adjusted` corrects for every level tested, within
  each metric (and model term), and for differential abundance for every
  feature of every level. Where a pairwise test compares several pairs,
  over every pair of every level. With `split_adjust = "level"`, each
  level is adjusted alone. `p_value` is never adjusted.

- **A level that can't be tested** (one group only, too few samples) is
  a row of `NA`s, with the `reason`, and doesn't count in the
  adjustment.

- **Plots** draw a panel per level, or one figure with the levels inside
  it. A plot that can do neither is an error that names those that can.

**`split` is not `strata`.** `strata` belongs to one test of all the
samples, which compares only samples of the same block (a subject, a
study): one p-value, for "does the effect hold, given that the blocks
differ?". `split` makes a separate analysis in each level: a p-value per
level, for "what is the effect in each level?". Both can be given, for
different columns.

**Separate tests don't compare the levels.** An effect that is
significant in the gut and not in the mouth is not evidence that the two
sites differ: the difference between significant and not significant may
itself be far from significant. To ask whether the effect differs
between levels, fit one model with the interaction, such as
`alpha_lm(x, ~ diet * site, data)`,
`permanova(dm, ~ diet * site, data, by = "margin")` or
`da_lm(counts, ~ diet * site, data)`.
[`print()`](https://rdrr.io/r/base/print.html) ends with that call, in
your columns' names. See
[mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md) for
an example.

## See also

[`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
[`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
[`alpha_ttest()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
[`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md),
[`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md),
[`alpha_cor()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
[`list_alpha_tests()`](https://cmmr.github.io/mieco/reference/alpha_tests.md);
[`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md) for
the values;
[`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md) and
[`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md) for
tests of distances and of count tables.

## Examples

``` r
    # Shannon diversity and richness of 30 samples in three groups.
    set.seed(1)
    counts <- matrix(rpois(30 * 40, 4), 30, 40)
    rownames(counts) <- paste0('S', 1:30)
    meta <- data.frame(
      row.names = rownames(counts),
      treatment = rep(c('ctrl', 'low', 'high'), each = 10),
      age       = round(runif(30, 20, 60)) )
    counts[meta$treatment == 'high', 1:10] <- 0
    adiv <- sapply(c('shannon', 'observed'), alpha_div, counts = counts)

    alpha_test(adiv, 'kruskal', 'treatment', meta)
#> # A data.frame: 2 × 7
#> # Kruskal-Wallis Test
#>   metric       n n_groups     h   dof epsilon_squared  p_value
#>   <chr>    <int>    <int> <dbl> <dbl>           <dbl>    <dbl>
#> 1 shannon     30        3  19.4     2           0.67  6.07e-05
#> 2 observed    30        3  20.9     2           0.721 2.87e-05
#> # Attributes: method, n_samples, values

    # Dunn's tests of each pair of groups.
    res <- alpha_test(adiv, 'kruskal', 'treatment', meta, pairwise = TRUE)
    attr(res, 'pairwise')
#>     metric group1 group2 n1 n2 mean_rank1 mean_rank2          z      p_value
#> 1  shannon   ctrl   high 10 10       21.0        5.5  3.9370039 8.250525e-05
#> 2  shannon   ctrl    low 10 10       21.0       20.0  0.2540003 7.994954e-01
#> 3  shannon   high    low 10 10        5.5       20.0 -3.6830037 2.305018e-04
#> 4 observed   ctrl   high 10 10       20.5        5.5  3.9609175 7.466232e-05
#> 5 observed   ctrl    low 10 10       20.5       20.5  0.0000000 1.000000e+00
#> 6 observed   high    low 10 10        5.5       20.5 -3.9609175 7.466232e-05
#>     p_adjusted
#> 1 0.0002475158
#> 2 0.7994953619
#> 3 0.0004610037
#> 4 0.0002239870
#> 5 1.0000000000
#> 6 0.0002239870

    # With a covariate.
    alpha_test(adiv, 'lm', 'treatment', meta, given = 'age')
#> # A data.frame: 4 × 8
#> # Linear Model: F-tests of each term (marginal)
#>   metric   term         df   sum_sq  mean_sq      f den_df  p_value
#>   <chr>    <chr>     <int>    <dbl>    <dbl>  <dbl>  <dbl>    <dbl>
#> 1 shannon  treatment     2   0.633    0.316  319        26 4.99e-19
#> 2 shannon  age           1   0.0031   0.0031   3.13     26   0.0886
#> 3 observed treatment     2 672      336      562        26 4.01e-22
#> 4 observed age           1   1.36     1.36     2.27     26    0.144
#> # Attributes: method, n_samples, formula, term, by, conf_level, r_squared,
#> #   adj_r_squared, log_lik, n_params, aic, bic, values

    # A numeric variable.
    alpha_test(adiv, 'spearman', 'age', meta)
#> # A data.frame: 2 × 8
#> # Spearman's rank correlation
#>   metric       n estimate statistic   dof ci_lower ci_upper p_value
#>   <chr>    <int>    <dbl>     <dbl> <dbl>    <dbl>    <dbl>   <dbl>
#> 1 shannon     30  0.00245      4480    28      NaN      NaN   0.99
#> 2 observed    30  0.0243       4390    28      NaN      NaN   0.899
#> # Attributes: method, n_samples, correlation, conf_level, values

    # Separately in each sex, with p-values adjusted over both.
    meta$sex <- rep(c('F', 'M'), 15)
    res <- alpha_test(adiv, 'kruskal', 'treatment', meta, split = 'sex')
    res
#> # A data.frame: 4 × 9
#> # Kruskal-Wallis Test
#> # Split by sex: 2 levels
#>   sex   metric       n n_groups     h   dof epsilon_squared p_value p_adjusted
#>   <fct> <chr>    <int>    <int> <dbl> <dbl>           <dbl>   <dbl>      <dbl>
#> 1 F     shannon     15        3  9.62     2           0.687 0.00815    0.0163
#> 2 F     observed    15        3  9.96     2           0.712 0.00686    0.00686
#> 3 M     shannon     15        3  9.5      2           0.679 0.00865    0.0163
#> 4 M     observed    15        3 11.8      2           0.84  0.00279    0.00557
#> # Attributes: method, n_samples, p_adjust, split, fits
#> 
#> # P-values adjusted by Holm's method over the 2 levels.
#> # These tests don't say whether the effect differs between the levels of sex.
#> #   For that, test the interaction: alpha_lm(x, ~ treatment * sex, data).
    plot(res)

```
