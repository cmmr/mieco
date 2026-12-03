# Plots of a Feature Volatility Result

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md)
result draws
[`plot_volatility()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
the importances of the most important features as bars, beside the
volatility chart of one of them (as for a
[`volatility()`](https://cmmr.github.io/mieco/reference/volatility.md)
result; see
[longitudinal_plots](https://cmmr.github.io/mieco/reference/longitudinal_plots.md)):
its relative abundance over time, each group's mean with a bootstrap
interval, each subject's trajectory, and the global mean and control
limits.

## Value

`x`, invisibly.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
[`plot_volatility()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
after `x`:

- `feature`: the feature to chart: its name, or its rank (`1`, the
  default, is the most important).

- `n_bars`: how many of the most important features to draw as bars.
  Default: `20`.

- `spaghetti`: draw each subject's trajectory. Default: `TRUE`.

- `limits`: draw the global mean and control limits. Default: `TRUE`.

- `legend`: where to put the legend of groups (a keyword of
  [`graphics::legend()`](https://rdrr.io/r/graphics/legend.html), such
  as `"topright"`), or `NULL` for none. Only drawn for two or more
  groups.

- `col`: the groups' colours. Default:
  [`grDevices::hcl.colors()`](https://rdrr.io/r/grDevices/palettes.html)'s
  "Dark 3" palette.

- `...`: passed to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html)
  for the chart, such as `main`, `xlab`, `ylab` or `ylim`.

## See also

[`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    meta <- data.frame(
      subject = rep(sprintf('s%d', 1:8), each = 4),
      day     = rep(c(0, 7, 14, 21), 8) )
    counts <- outer(seq_len(32), 1:6, function (i, j) (i * j) %% 11 + 5)
    counts[, 1] <- counts[, 1] + 3 * meta$day
    colnames(counts) <- sprintf('F%d', 1:6)
    fv <- feature_volatility(counts, 'subject', 'day', data = meta,
                             n_trees = 20, cpus = 1)

    plot(fv)

    plot(fv, feature = fv$features$feature[[1]], spaghetti = FALSE, limits = FALSE)
```
