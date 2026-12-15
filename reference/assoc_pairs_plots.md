# Plots of Associated Pairs

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of an
[`assoc_pairs()`](https://cmmr.github.io/mieco/reference/assoc_pairs.md)
result draws
[`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
the strongest pairs, one row each ("from - to"), at their association,
strongest at the top, coloured by sign as
[`plot_network()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
colours the edges.

## Value

`x`, invisibly.

## Details

A dashed line marks 0. The pairs are those of the result, which are
sorted strongest first: for others, call
[`assoc_pairs()`](https://cmmr.github.io/mieco/reference/assoc_pairs.md)
with another `threshold` or `alpha`.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
[`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
after `x`:

- `n_pairs`: How many pairs to draw, the strongest. Default `30`; `Inf`
  for all.

- `...`: passed on to
  [`graphics::dotchart()`](https://rdrr.io/r/graphics/dotchart.html),
  such as `main`, `xlab` or `cex`; and `sub` or `caption`, which replace
  the subtitle (how many pairs passed) and the caption (the threshold,
  and `alpha`).

## See also

[`assoc_pairs()`](https://cmmr.github.io/mieco/reference/assoc_pairs.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    set.seed(1)
    counts <- matrix(rpois(40 * 12, 20), 40, 12, dimnames = list(NULL, paste0('F', 1:12)))
    counts[, 2] <- counts[, 1] + rpois(40, 3)
    pairs <- assoc_pairs(rho_p(counts), threshold = 0.2)
    plot(pairs)
```
