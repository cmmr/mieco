# Plots of ANCOM Results

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of an
[`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md) result
calls
[`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
a dot chart of the \\W\\ statistic for the features with the largest,
with the features declared differentially abundant (`reject = TRUE`)
highlighted, and a line at the cutoff that separates them.

## Value

`x`, invisibly.

## Details

A feature's \\W\\ is the number of other features whose log ratio with
it differs significantly between the groups, out of \\D - 1\\ for \\D\\
features. ANCOM rejects the features with \\W\\ above `cutoff` \\\times
D\\ (the dashed line). There is no line when the largest \\W\\ was below
`theta`, so that nothing was rejected.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
[`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
after `x`:

- `n_features`: How many features to show, those with the largest \\W\\.
  Default `30`; `Inf` for all.

- `...`: Passed on to
  [`graphics::dotchart()`](https://rdrr.io/r/graphics/dotchart.html),
  such as `main`, `xlab`, `cex` or `col` (its `color`, replacing the
  highlighting); and `sub` or `caption`, which replace the subtitle (the
  count of features rejected) and the caption (how many are shown).

## See also

[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot.mieco()`](https://cmmr.github.io/mieco/reference/plot.mieco.md)

## Examples

``` r
    set.seed(1)
    counts <- matrix(rpois(200, 20), nrow = 10)
    counts[1:5, 1:3] <- counts[1:5, 1:3] * 8
    colnames(counts) <- paste0('F', 1:20)
    res <- ancom(counts, rep(c('a', 'b'), each = 5))
    plot(res)

    plot_dotchart(res, n_features = 10)
```
