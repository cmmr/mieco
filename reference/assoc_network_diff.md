# Differential Associations

Tests, for every pair of features, whether their correlation differs
between two groups of samples, with Fisher's \\z\\ test, as NetCoMi's
`diffnet(diffMethod = "fisherTest")` does.

## Usage

``` r
assoc_network_diff(x, y, alpha = 0.05, p_adjust = "BH", n_samples = NULL)
```

## Arguments

- x, y:

  The two groups' correlations between the same features: two results of
  the same method, one whose values are Pearson-type correlations
  ([`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md),
  [`secom_pearson()`](https://cmmr.github.io/mieco/reference/secom_pearson.md),
  [`assoc_pearson()`](https://cmmr.github.io/mieco/reference/assoc_spearman.md),
  [`assoc_spearman()`](https://cmmr.github.io/mieco/reference/assoc_spearman.md)),
  or two symmetric matrices of Pearson correlations with 1 on the
  diagonal (with `n_samples`). Features are matched by name.

- alpha:

  The adjusted p-value at most which a difference is called significant
  (the `reject` column). Default `0.05`.

- p_adjust:

  How to adjust the p-values for testing every pair: one of
  [stats::p.adjust.methods](https://rdrr.io/r/stats/p.adjust.html).
  Default `'BH'`.

- n_samples:

  The numbers of samples that `x` and `y` were estimated from: one
  number for both, or two. Needed for matrices; `NULL` (the default)
  takes them from the results' `n_samples` attributes. A result with a
  sample count per pair (an `n_pairs` attribute, as
  [`secom_pearson()`](https://cmmr.github.io/mieco/reference/secom_pearson.md)
  gives) uses those instead, and its pairs with 3 or fewer samples get
  no \\z\\ (`NA`).

## Value

A data frame, a mieco result of kind `network_diff` (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)), one row per
pair of features, with columns:

- `feature1`, `feature2`: the pair, `feature1` first in `x`'s input
  table.

- `association_x`, `association_y`: their correlation in each group.

- `z`: Fisher's \\z\\ statistic.

- `p_value`, `p_adjusted`: its two-sided p-value, and that adjusted by
  `p_adjust` over all pairs.

- `reject`: whether `p_adjusted` is at most `alpha`.

Attributes: `method` (the method that made `x` and `y`, when they are
results), `alpha` and `p_adjust`. Its title is "Differential
Associations of" the title of `x`; its history (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)) continues that
of `x`, with that of `y` under the step's `inputs`.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the pairs
with `reject` as a network
([`plot_network()`](https://cmmr.github.io/mieco/reference/mieco_plots.md);
see
[network_plots](https://cmmr.github.io/mieco/reference/network_plots.md)).

## Details

Each correlation is transformed with Fisher's \\z = \mathrm{atanh}(r)\\,
and the difference is divided by its standard error:

\$\$z = \frac{\mathrm{atanh}\\r_x - \mathrm{atanh}\\r_y}{\sqrt{1/(n_x -
3) + 1/(n_y - 3)}}\$\$

which is standard normal when the two population correlations are equal.
Pairs with \\\|r\| \ge 1\\ in either group, or a missing correlation,
get `NA` (with a warning for \\\|r\| \ge 1\\).

For
[`assoc_spearman()`](https://cmmr.github.io/mieco/reference/assoc_spearman.md)
this is an approximation: the variance of \\\mathrm{atanh}\\\rho\\ is a
little above \\1/(n - 3)\\, so the test is slightly anticonservative.
For [`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md) it is
an approximation too: its correlations are medians over Dirichlet draws
of an estimate, not sample Pearson correlations, so their sampling
variance isn't exactly \\1/(n - 3)\\.
[`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md) isn't
accepted (a concordance, not a correlation); neither are partial
correlations, whose test needs other degrees of freedom.

**Names in NetCoMi.** `p_adjust` is `adjust`; `alpha` is `alpha`.
NetCoMi's default adjustment is the local false discovery rate; here
only [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html)'s
methods are offered. NetCoMi's resampling-based tests (`"permute"`,
`"discordant"`) aren't offered.

## See also

[`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md),
[`assoc_network_compare()`](https://cmmr.github.io/mieco/reference/assoc_network_compare.md),
[`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md).

## Examples

``` r
    # Two groups of 60 samples; taxa 1 and 2 correlated only in the first
    set.seed(1)
    make <- function (linked) {
      basis <- matrix(rnorm(60 * 10), 60, 10)
      if (linked) basis[, 2] <- basis[, 1] + rnorm(60, sd = 0.3)
      matrix(rpois(600, exp(basis + 4)), 60, 10,
             dimnames = list(NULL, paste0('OTU', 1:10)))
    }
    rx <- sparcc(make(TRUE),  n_draws = 20)
    ry <- sparcc(make(FALSE), n_draws = 20)

    d <- assoc_network_diff(rx, ry)
    d
#> # A data.frame: 45 × 8
#> # Differential Associations of SparCC Correlation
#>    feature1 feature2 association_x association_y       z  p_value p_adjusted
#>    <chr>    <chr>            <dbl>         <dbl>   <dbl>    <dbl>      <dbl>
#>  1 OTU1     OTU2          0.861          -0.0308  7.09   1.36e-12   6.14e-11
#>  2 OTU1     OTU3         -0.0475          0.23   -1.5       0.133      0.598
#>  3 OTU1     OTU4          0.00927        -0.0554  0.346      0.73      0.992
#>  4 OTU1     OTU5         -0.000218       -0.0372  0.197     0.844      0.992
#>  5 OTU1     OTU6          0.185           0.192  -0.0381     0.97      0.992
#>  6 OTU1     OTU7          0.0369         -0.273   1.69     0.0904      0.467
#>  7 OTU1     OTU8         -0.0619          0.0497 -0.596     0.551      0.992
#>  8 OTU1     OTU9         -0.0382         -0.0257 -0.0669    0.947      0.992
#>  9 OTU1     OTU10         0.00785         0.032  -0.129     0.897      0.992
#> 10 OTU2     OTU3          0.0232          0.0577 -0.184     0.854      0.992
#> # … 35 more rows
#> # … 1 more column: reject <lgl>
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, alpha, p_adjust
    d[d$reject, ]
#> # A data.frame: 2 × 8
#> # Differential Associations of SparCC Correlation
#>    feature1 feature2 association_x association_y     z  p_value p_adjusted
#>    <chr>    <chr>            <dbl>         <dbl> <dbl>    <dbl>      <dbl>
#> 1  OTU1     OTU2             0.861       -0.0308  7.09 1.36e-12   6.14e-11
#> 43 OTU8     OTU9             0.245       -0.338   3.21  0.00132     0.0297
#> # … 1 more column: reject <lgl>
#> # Attributes: method, alpha, p_adjust
```
