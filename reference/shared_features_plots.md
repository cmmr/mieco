# Plots of Shared Features

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`shared_features()`](https://cmmr.github.io/mieco/reference/shared_features.md)
result draws, by default, a Venn diagram
([`plot_venn()`](https://cmmr.github.io/mieco/reference/mieco_plots.md))
for 2 or 3 groups, or an UpSet plot
([`plot_upset()`](https://cmmr.github.io/mieco/reference/mieco_plots.md))
for 4 or more: the number of features in each exclusive combination of
groups. Both are available for up to 5 groups, and the UpSet plot alone
for more.

## Value

`x`, invisibly.

## Details

- [`plot_venn()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  a Venn diagram, for 2 to 5 groups: circles for 2 and 3, ellipses for 4
  and 5. Each region shows its number of features, with its share of all
  the features in any group below (for 5 groups, the number only). The
  regions are all drawn about the same size, whatever their counts: the
  diagram is not to scale. The features in no group are counted in the
  corner.

- [`plot_upset()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  an UpSet plot (Lex et al. 2014), for any number of groups. A bar for
  each intersection (its number of features above it), and below it a
  matrix with a row per group, a dark dot where the intersection
  includes the group, joined by a line; to the left, each group's number
  of features. Groups are in their order in `x`.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `weighted`: `TRUE` to weight the intersections by abundance (as
  MicEco's `weight`): a Venn region's percentage, and an UpSet bar's
  height, are then its `share_abundance`, the share of the features'
  mean relative abundance. Default: `FALSE`, shares of the number of
  features.

- `n_intersections`: for
  [`plot_upset()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the most intersections to draw, the largest first. Default: `40`, as
  UpSetR's `nintersects`.

- `order_by`: for
  [`plot_upset()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the order of the bars. `"size"` (the default, as UpSetR's
  `order.by = "freq"` and ComplexUpset's `"cardinality"`): largest
  first, ties by degree; `"degree"` (as UpSetPlot's default):
  intersections of fewer groups first, then the largest. Remaining ties
  go by the groups' order.

- `col`: the groups' colours, one per group: the Venn diagram's shapes,
  or the UpSet plot's set-size bars. Default: `NULL`, the Okabe-Ito
  palette (see
  [mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md))
  for the Venn diagram and dark grey for the UpSet plot.

- `...`: passed on to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `sub` (a subtitle; none by default), `caption`
  (replaces the caption under the plot: the rule for presence, what the
  percentages are of, what was left out) or `cex`.

## References

Lex, A., Gehlenborg, N., Strobelt, H., Vuillemot, R., & Pfister, H.
(2014). UpSet: visualization of intersecting sets. *IEEE Transactions on
Visualization and Computer Graphics*, 20, 1983-1992.
[doi:10.1109/TVCG.2014.2346248](https://doi.org/10.1109/TVCG.2014.2346248)

## See also

[`shared_features()`](https://cmmr.github.io/mieco/reference/shared_features.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    groups <- c('oral', 'oral', 'skin', 'gut')
    res <- shared_features(ex_counts, groups)
    plot(res)
#> Plotting with plot_venn(). Also available for this object: plot_upset().

    plot(res, weighted = TRUE)
#> Plotting with plot_venn(). Also available for this object: plot_upset().

    plot(res, 'upset')

    plot_upset(res, order_by = 'degree')

```
