# Plot of a Mantel Correlogram

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`mantel_correlogram()`](https://cmmr.github.io/mieco/reference/mantel_correlogram.md)
result draws
[`plot_correlogram()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
the Mantel statistic of each tested distance class against the class's
midpoint, as [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of
`vegan::mantel.correlog()` does, with filled squares for the classes
whose adjusted p-value is at most `alpha`, and open squares for the
others.

## Value

`x`, invisibly.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
[`plot_correlogram()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
after `x`:

- `alpha`: The significance level of the filled squares, compared with
  `p_adjusted` (with `p_value` when there are no adjusted p-values).
  Default: `0.05`.

- `...`: Passed on to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html):
  `main`, `xlab`, `ylab`, `col`, `xlim`, `ylim`, and so on.

## See also

[`mantel_correlogram()`](https://cmmr.github.io/mieco/reference/mantel_correlogram.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    set.seed(1)
    xy <- matrix(runif(60, 0, 10), 30, 2)
    counts <- matrix(rpois(30 * 10, 5), 30, 10)
    counts[, 1:3] <- counts[, 1:3] + round(2 * xy[, 1])

    res <- mantel_correlogram(bray(counts), xy)
#> n_classes = 10: Sturges' rule for 435 pairs of samples.
    plot(res)

    plot_correlogram(res, alpha = 0.01, main = 'Distance decay')
```
