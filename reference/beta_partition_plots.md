# Plots of Partitions of Beta Diversity

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`beta_partition()`](https://cmmr.github.io/mieco/reference/beta_partition.md)
result draws
[`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
each pair of samples as a point, its turnover (or balanced variation)
against its nestedness (or abundance gradient), with dashed lines where
the total dissimilarity is 0.25, 0.5, 0.75 and 1.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`beta_partition_multi()`](https://cmmr.github.io/mieco/reference/beta_partition_multi.md)
result draws
[`plot_partition()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
with draws, the density of each component's values over the draws, as
betapart's vignette plots them; without, one stacked bar of the two
components of all the samples.

## Value

`x`, invisibly.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
[`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
or
[`plot_partition()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
after `x`:

- `groups`: optional, for
  [`beta_partition()`](https://cmmr.github.io/mieco/reference/beta_partition.md):
  each sample's group, the name of a column of `data` or a vector with
  one value per sample (in the input order of the samples, or matched to
  them by name). Pairs within a group are coloured by group; pairs
  between groups are grey.

- `data`: for
  [`beta_partition()`](https://cmmr.github.io/mieco/reference/beta_partition.md),
  with `groups` naming one of its columns: a data frame of the samples'
  metadata, one row per sample (matched by row name when it has the
  samples' names).

- `col`: colours: of the groups, or of the three components (for
  [`beta_partition_multi()`](https://cmmr.github.io/mieco/reference/beta_partition_multi.md)).
  Defaults to the Okabe-Ito palette (see
  [mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)).

- `legend`: where to put the legend, outside the plot: `"right"` (the
  default) or `"bottom"`, or `NULL` (or `FALSE`) for none.

- `...`: passed on to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `xlab`, `pch` or `cex`.

## See also

[`beta_partition()`](https://cmmr.github.io/mieco/reference/beta_partition.md),
[`beta_partition_multi()`](https://cmmr.github.io/mieco/reference/beta_partition_multi.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    bp <- beta_partition(ex_counts)
    plot(bp, groups = c('a', 'a', 'b', 'b'))


    plot_partition(beta_partition_multi(ex_counts, n_sites = 3, n_draws = 50))
```
