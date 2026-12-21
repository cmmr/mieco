# Plot of Distance Decay

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`distance_decay()`](https://cmmr.github.io/mieco/reference/distance_decay.md)
result draws
[`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
each pair of samples as a point, its similarity against its distance,
with each fit's line or curve over it, one colour per group. The slopes
and their p-values are in the subtitle, and the model and permutations
in the caption. More than 50,000 pairs are drawn as a density of grey
cells instead of points.

## Value

`x`, invisibly.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
[`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
after `x`:

- `col`: The groups' colours (one colour without groups). Default: the
  palette's.

- `points`: `TRUE` to draw the pairs, `FALSE` for the curves alone.
  Default: `TRUE`.

- `legend`: Where the groups' legend goes, `'right'` or `'bottom'`, or
  `FALSE` for none. Default: `'right'`.

- `...`: Passed on to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html):
  `main`, `xlab`, `ylab`, `xlim`, `ylim`, `cex`, `pch`, and so on.

## See also

[`distance_decay()`](https://cmmr.github.io/mieco/reference/distance_decay.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    set.seed(1)
    xy <- matrix(runif(60, 0, 10), 30, 2)
    counts <- matrix(rpois(30 * 10, 5), 30, 10)
    counts[, 1:3] <- counts[, 1:3] + round(2 * xy[, 1])

    res <- distance_decay(bray(counts), xy, model = 'exponential', permutations = 99)
    plot(res)

    plot_scatter(res, points = FALSE, main = 'Distance decay')
```
