# Plots of iCAMP Results

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of an
[`icamp()`](https://cmmr.github.io/mieco/reference/icamp.md) result
draws
[`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) by
default: a stacked bar of the five processes' mean relative importance
for each group (or for all the pairs), as Ning et al. (2020) show them.
[`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
shows the bins (rows, the most abundant at the top) by the processes
(columns), each tile shaded by the process's relative importance in the
bin's turnovers, with the bin's dominant process outlined.

## Value

`x`, invisibly.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `group`: For
  [`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  whose bins, a value of the `group` column of the `bins` part. Default:
  `"all"`, all the pairs.

- `n_bins`: For
  [`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  how many bins to show, the most abundant. Default: `30`.

- `col`: For
  [`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  its scale, a gradient's name
  ([`list_gradients()`](https://cmmr.github.io/mieco/reference/list_gradients.md),
  such as `"roma"`; `"-roma"` reverses it) or colours. Default:
  `"blues"`.

- `...`: Passed on to
  [`graphics::barplot()`](https://rdrr.io/r/graphics/barplot.html) or
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `ylab` or `sub`.

## See also

[`icamp()`](https://cmmr.github.io/mieco/reference/icamp.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot.mieco()`](https://cmmr.github.io/mieco/reference/plot.mieco.md)

## Examples

``` r
    res <- icamp(ex_counts, ex_tree, min_bin_size = 2, n_draws = 99)
    plot(res)
#> Plotting with plot_bar(). Also available for this object: plot_heatmap().

    plot_heatmap(res)
```
