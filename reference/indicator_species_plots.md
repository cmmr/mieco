# Plots of Indicator Species Analyses

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of an
[`indicator_species()`](https://cmmr.github.io/mieco/reference/indicator_species.md)
result draws
[`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) by
default;
[`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
is also available.

## Value

`x`, invisibly.

## Details

Both show the features found by
[`indicator_species()`](https://cmmr.github.io/mieco/reference/indicator_species.md)
(`reject`):

- [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  one horizontal bar per feature, its length the index (`stat`), grouped
  and coloured by `combination`, the largest first within each.

- [`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the features (rows) by the groups (columns), each tile shaded by the
  group's mean abundance as a proportion of the feature's largest group
  mean, with the groups of the feature's `combination` outlined.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `n_features`: How many features to show, those with the largest
  (absolute) index. Default: `30`.

- `col`: For
  [`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  its scale, a gradient's name
  ([`list_gradients()`](https://cmmr.github.io/mieco/reference/list_gradients.md),
  such as `"roma"`; `"-roma"` reverses it) or colours. Default:
  `"blues"`.

- `...`: Passed on to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `xlab` or `sub`.

## See also

[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot.mieco()`](https://cmmr.github.io/mieco/reference/plot.mieco.md)

## Examples

``` r
    set.seed(1)
    grp <- rep(c('a', 'b', 'c'), c(6, 8, 10))
    x <- matrix(rpois(24 * 6, 2), 24, 6, dimnames = list(NULL, paste0('f', 1:6)))
    x[grp != 'a', 1:2] <- 0
    x[grp == 'a', 3] <- 0
    res <- indicator_species(x, grp, p_adjust = 'none', cpus = 1)
    plot(res)
#> Plotting with plot_bar(). Also available for this object: plot_heatmap().

    plot(res, 'heatmap')
```
