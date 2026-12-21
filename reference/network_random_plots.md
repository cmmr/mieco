# Plots of a Comparison with Random Networks

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of an
[`assoc_network_random()`](https://cmmr.github.io/mieco/reference/assoc_network_random.md)
result draws
[`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
for each property, a histogram of the random networks' values, with a
line at the observed network's.

## Value

`x`, invisibly.

## Details

Each panel's title is the property, with its z-score and p-value; the
plot's title is the result's (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)), its subtitle
the small-world coefficient \\\sigma\\, and its caption how the random
networks were made. The x axis spans the random values and the observed
one.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
[`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
after `x`:

- `which`: which properties to draw, one or more of `'modularity'`,
  `'clustering_coefficient'`, `'transitivity'` and
  `'average_path_length'` (default all four, in a grid).

- `...`: passed on to
  [`graphics::hist()`](https://rdrr.io/r/graphics/hist.html), such as
  `main`, `sub`, `caption`, `col` or `breaks`.

## See also

[`assoc_network_random()`](https://cmmr.github.io/mieco/reference/assoc_network_random.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    set.seed(1)
    basis <- matrix(rnorm(60 * 30), 60, 30)
    for (g in 0:2) basis[, g * 8 + 1:8] <- basis[, g * 8 + 1:8] + rnorm(60)
    counts <- matrix(rpois(1800, exp(basis + 3)), 60, 30,
                     dimnames = list(NULL, paste0('OTU', 1:30)))
    net <- assoc_network(assoc_pearson(counts, norm = 'log'), threshold = 0.4)
#> pseudocount = 0.5: half the smallest value above zero.
    rn  <- assoc_network_random(net, n_random = 50)
    plot(rn)

    plot_null(rn, which = 'modularity')

```
