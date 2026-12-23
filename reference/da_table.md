# One Table from Any Differential Abundance Result

Every differential-abundance method of
[`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md) returns
a data frame of kind `da` (see
[mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md))
with its own columns: the effect is `log2_fc` for one method,
`median_diff` or `lda_score` for another. `da_table()` returns the same
six columns for all of them, so that code written for one method works
for every method, including ones added later.

## Usage

``` r
da_table(x)
```

## Arguments

- x:

  A result of
  [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md) or of
  any of its methods (of kind `da`).

## Value

A data frame with a row per feature (and per covariate, for the model
methods, the intercept left out), in the order of `x`:

- `feature`: the feature's name.

- `covariate`: the design column, for the model methods; else `NA`. For
  the F-tests of
  [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  (`by` other than `"onedf"`), the term tested (`NA` for
  `by = "overall"`).

- `effect`: the method's effect size, the column of `x` that
  [`list_da_tests()`](https://cmmr.github.io/mieco/reference/da_tests.md)
  names in `effect` (`NA` for a method with none,
  [`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md)). For the
  F-tests of
  [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  the F statistic (`f`), which has no direction; for its
  likelihood-ratio tests (`by = "random"`, or `statistic = "lrt"`),
  their statistic (`lrt`); for its Wald tests of terms
  (`statistic = "wald"`), the chi-square (`chisq`).

- `p_value`, `p_adjusted`: the p-value and its adjustment (`NA` for
  [`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md), which
  has neither).

- `reject`: the method's own decision.

Of a result made with `split`
([mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md)),
the rows of every level, with the split column first and `reason` last.
(Such a table has several rows per feature: draw the split result
itself, not its `da_table()`.)

Attributes: `method` (the method's id), `effect_name` (the name of the
effect's column in `x`, or `NA`), `log_base` (the base of the effect's
logs, or `NA`), `alpha` and `p_adjust`.

It is a plain data frame, and
[`plot_volcano()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
and
[`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
draw it (see
[da_plots](https://cmmr.github.io/mieco/reference/da_ttest_plots.md)).
For [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
it is the main table's (by `by`); the model means and pairs
(`pairwise = TRUE`) are attributes of the result, tables of their own,
which `da_table()` does not read.

## See also

[`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md),
[`list_da_tests()`](https://cmmr.github.io/mieco/reference/da_tests.md)

## Examples

``` r
    set.seed(1)
    x <- matrix(rpois(12 * 20, 20), 12, 20, dimnames = list(NULL, paste0('f', 1:20)))
    g <- rep(c('a', 'b'), each = 6)

    # The same columns from two different methods.
    da_table(da_test(x, 'linda', g, pseudocount = 0.5, cpus = 1))
#>    feature covariate       effect    p_value p_adjusted reject
#> 1       f1    groupb  0.048271202 0.79904614  0.9889703  FALSE
#> 2       f2    groupb  0.017161654 0.93051463  0.9889703  FALSE
#> 3       f3    groupb  0.144717524 0.42712383  0.9889703  FALSE
#> 4       f4    groupb  0.100872389 0.57695077  0.9889703  FALSE
#> 5       f5    groupb -0.057547289 0.80567841  0.9889703  FALSE
#> 6       f6    groupb -0.157271391 0.35714852  0.9889703  FALSE
#> 7       f7    groupb  0.153820814 0.33583265  0.9889703  FALSE
#> 8       f8    groupb  0.005291888 0.97922116  0.9889703  FALSE
#> 9       f9    groupb -0.034107919 0.83221920  0.9889703  FALSE
#> 10     f10    groupb -0.110568902 0.47611340  0.9889703  FALSE
#> 11     f11    groupb  0.493333729 0.02419813  0.4839626  FALSE
#> 12     f12    groupb -0.032310094 0.82036945  0.9889703  FALSE
#> 13     f13    groupb  0.013985217 0.94014275  0.9889703  FALSE
#> 14     f14    groupb  0.039115570 0.81753401  0.9889703  FALSE
#> 15     f15    groupb  0.037261602 0.87407848  0.9889703  FALSE
#> 16     f16    groupb  0.178814410 0.45884455  0.9889703  FALSE
#> 17     f17    groupb -0.063405356 0.81743044  0.9889703  FALSE
#> 18     f18    groupb  0.147032362 0.54288960  0.9889703  FALSE
#> 19     f19    groupb -0.017027889 0.91590469  0.9889703  FALSE
#> 20     f20    groupb -0.003839660 0.98897027  0.9889703  FALSE
    da_table(da_test(x, 'wilcoxon', g, pseudocount = 0.5, cpus = 1))
#>    feature covariate       effect    p_value p_adjusted reject
#> 1       f1      <NA>  0.097081319 0.93722944  0.9865573  FALSE
#> 2       f2      <NA> -0.068585223 0.69913420  0.9090909  FALSE
#> 3       f3      <NA> -0.098812612 0.58874459  0.9090909  FALSE
#> 4       f4      <NA>  0.002203464 1.00000000  1.0000000  FALSE
#> 5       f5      <NA>  0.029155366 0.69913420  0.9090909  FALSE
#> 6       f6      <NA>  0.196922773 0.30952381  0.9090909  FALSE
#> 7       f7      <NA> -0.191289409 0.58874459  0.9090909  FALSE
#> 8       f8      <NA> -0.035612327 0.81818182  0.9090909  FALSE
#> 9       f9      <NA>  0.144199231 0.30952381  0.9090909  FALSE
#> 10     f10      <NA>  0.129701513 0.39393939  0.9090909  FALSE
#> 11     f11      <NA> -0.261550984 0.04112554  0.8225108  FALSE
#> 12     f12      <NA>  0.049131622 0.48484848  0.9090909  FALSE
#> 13     f13      <NA> -0.093826995 0.81818182  0.9090909  FALSE
#> 14     f14      <NA>  0.122725469 0.58874459  0.9090909  FALSE
#> 15     f15      <NA>  0.078073463 0.81818182  0.9090909  FALSE
#> 16     f16      <NA> -0.262078141 0.69913420  0.9090909  FALSE
#> 17     f17      <NA>  0.241639133 0.58874459  0.9090909  FALSE
#> 18     f18      <NA> -0.146766097 0.24025974  0.9090909  FALSE
#> 19     f19      <NA>  0.002162394 0.81818182  0.9090909  FALSE
#> 20     f20      <NA>  0.079498519 0.69913420  0.9090909  FALSE
```
