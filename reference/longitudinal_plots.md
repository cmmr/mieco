# Plots of Longitudinal Results

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`first_differences()`](https://cmmr.github.io/mieco/reference/first_differences.md)
or a
[`first_distances()`](https://cmmr.github.io/mieco/reference/first_distances.md)
result draws
[`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
and of a
[`volatility()`](https://cmmr.github.io/mieco/reference/volatility.md)
result
[`plot_volatility()`](https://cmmr.github.io/mieco/reference/mieco_plots.md).

## Value

`x`, invisibly.

## Details

[`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
draws the differences or distances against the (later) state: a box of
them at each state, and each subject's values joined by a faint line; a
dashed line at 0 for differences.

[`plot_volatility()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
draws q2-longitudinal's control chart: the state on the x axis; each
group's means, joined by a line, with their confidence intervals as
error bars, one colour per group; each subject's trajectory as a thin,
faint line in its group's colour (the "spaghetti"); the global mean as a
dashed line and the \\\pm\\ 2 and 3 SD control limits as dotted lines.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `feature`: for a
  [`first_differences()`](https://cmmr.github.io/mieco/reference/first_differences.md)
  result of a count table, the feature to draw (a column name). Default:
  the first.

- `spaghetti`: for volatility, draw each subject's trajectory. Default:
  `TRUE`.

- `limits`: for volatility, draw the global mean and control limits.
  Default: `TRUE`.

- `legend`: for volatility, where to put the legend of groups (a keyword
  of [`graphics::legend()`](https://rdrr.io/r/graphics/legend.html),
  such as `"topright"`), or `NULL` for none. Only drawn for two or more
  groups.

- `col`: for volatility, the groups' colours. Default:
  [`grDevices::hcl.colors()`](https://rdrr.io/r/grDevices/palettes.html)'s
  "Dark 3" palette.

- `...`: passed to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `xlab`, `ylab` or `ylim`.

## See also

[`first_differences()`](https://cmmr.github.io/mieco/reference/first_differences.md),
[`first_distances()`](https://cmmr.github.io/mieco/reference/first_distances.md),
[`volatility()`](https://cmmr.github.io/mieco/reference/volatility.md),
[feature_volatility_plots](https://cmmr.github.io/mieco/reference/feature_volatility_plots.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    meta <- data.frame(
      subject = rep(c('a', 'b', 'c', 'd'), each = 3),
      day     = rep(c(0, 7, 14), 4),
      diet    = rep(c('x', 'y'), each = 6),
      shannon = c(2.1, 2.4, 2.2, 1.8, 2.0, 2.3, 2.5, 2.2, 2.6, 1.9, 2.1, 2.0) )

    plot(volatility('shannon', 'subject', 'day', 'diet', data = meta))

    plot_box(first_differences('shannon', 'subject', 'day', meta))
```
