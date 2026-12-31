# Plots of Associations Between Two Tables

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)
result draws
[`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
one row per feature of `x`, one column per variable of `y`, coloured by
the correlation, with stars on the cells whose adjusted p-values are
small.

## Value

`x`, invisibly.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
[`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
after `x`:

- `n_x`, `n_y`: the most features of `x` (rows) and variables of `y`
  (columns) to show: those with the smallest adjusted p-value (ties
  broken by the largest \\\|r\|\\). Default: `30` each.

- `clust`: `'average'` (the default) orders the rows and the columns by
  average-linkage clustering
  ([`stats::hclust()`](https://rdrr.io/r/stats/hclust.html)) on \\1 -
  r\\ between their profiles of correlations in the shown block. The
  values are those of
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md)'s
  `clust`: another linkage method of
  [`stats::hclust()`](https://rdrr.io/r/stats/hclust.html), by its full
  name; `'pcoa'`, along the first axis of
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md); or
  `'none'`, `FALSE` or `NULL` to keep the input order. (Ties:
  [mieco_clustering](https://cmmr.github.io/mieco/reference/mieco_clustering.md).)

- `stars`: thresholds of the adjusted p-values for `*`, `**`, `***` (any
  number of them, largest first). Default: `c(0.05, 0.01, 0.001)`.
  `NULL` marks the cells with `reject` by a dot instead.

- `col`: the scale from -1 to 1: a gradient's name
  ([`list_gradients()`](https://cmmr.github.io/mieco/reference/list_gradients.md),
  such as `"roma"`; `"-roma"` reverses it) or colours. Default: the
  diverging `"bluered"`, `hcl.colors(65, "Blue-Red 3")`.

- `key`: whether to draw the colour key. Default: `TRUE`.

- `...`: passed on to
  [`graphics::image()`](https://rdrr.io/r/graphics/image.html), such as
  `main`, `xlab` and `ylab`.

## See also

[`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    set.seed(1)
    counts <- matrix(rpois(30 * 8, 20), 30, 8,
      dimnames = list(NULL, paste0('Taxon', 1:8)))
    env <- data.frame(pH = counts[, 1] / 10 + rnorm(30), temp = rnorm(30))
    plot(cross_assoc(counts, env))

```
