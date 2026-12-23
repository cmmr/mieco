# The Same Table from Any Alpha Diversity Test

Returns the columns that every test of alpha diversity values shares,
under the same names, so that code can read a result without knowing
which test made it, as
[`da_table()`](https://cmmr.github.io/mieco/reference/da_table.md) does
for differential abundance.

## Usage

``` r
alpha_table(x)
```

## Arguments

- x:

  A result of
  [`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md)
  or of any of its tests (a mieco result of kind `alpha_test`).

## Value

A data frame with a row per row of `x`, in the same order:

- `metric`: the alpha diversity metric.

- `comparison`: what the row tests: the two groups compared
  (`"a vs b"`), the model's term, or
  [`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md)'s
  winning pattern; `NA` for a test of one variable as a whole
  ([`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  [`alpha_cor()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)).

- `effect`: the test's effect size (`NA` if it has none: the terms of
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)).

- `statistic`: the test statistic.

- `p_value`, `p_adjusted`: the p-value, and its adjustment over pairwise
  comparisons, and over the levels of a `split` (`NA` when the result
  has none).

A result made with `split`
([mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md))
has the split column first.

Attributes: `method` (the test's id), `effect_name` and `statistic_name`
(the names of those columns in `x`, or `NA`), and for
[`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md)
`p_value_bound`, what a p-value of 0 is below.

## See also

[`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md),
[`list_alpha_tests()`](https://cmmr.github.io/mieco/reference/alpha_tests.md),
[`da_table()`](https://cmmr.github.io/mieco/reference/da_table.md)

## Examples

``` r
    set.seed(1)
    x <- matrix(rpois(30 * 40, 4), 30, 40)
    g <- rep(c('ctrl', 'low', 'high'), each = 10)
    adiv <- sapply(c('shannon', 'observed'), alpha_div, counts = x)

    # The same columns from two different tests.
    alpha_table(alpha_test(adiv, 'kruskal', g))
#>     metric comparison     effect statistic   p_value p_adjusted
#> 1  shannon       <NA> 0.05988877  1.736774 0.4196278         NA
#> 2 observed       <NA> 0.06189474  1.794947 0.4075981         NA
    alpha_table(alpha_test(adiv, 'wilcoxon', g, pairwise = TRUE))
#>     metric   comparison       effect statistic   p_value p_adjusted
#> 1  shannon ctrl vs high  0.015113713        66 0.2474507  0.7423521
#> 2  shannon  ctrl vs low  0.012708842        55 0.7393644  0.7423521
#> 3  shannon  high vs low -0.002404872        37 0.3526814  0.7423521
#> 4 observed ctrl vs high  1.000000000        64 0.2434562  0.7303687
#> 5 observed  ctrl vs low  0.000000000        50 1.0000000  1.0000000
#> 6 observed  high vs low -1.000000000        36 0.2434562  0.7303687
```
