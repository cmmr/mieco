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

`x`, invisibly. With `layout = "proportional"`, invisibly, a data frame
with a row per region: `region` (the groups it is in), `size` (its
value), `area` (its area in the figure, in the values' units),
`residual` (`size - area`, with 0 for a negative size), `region_error`
(the difference of their shares of the total) and `drawn` (`FALSE` for a
region the figure has no room for); with the attributes `stress`,
`diag_error` (the largest `region_error`), `shape`, `loss` and `shapes`
(each set's centre `x` and `y`, semi-axes `a` and `b`, and `angle` in
degrees).

## Details

- [`plot_venn()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  a Venn diagram, for 2 to 5 groups: circles for 2 and 3, ellipses for 4
  and 5. Each region shows its number of features, with its share of all
  the features in any group below (for 5 groups, the number only). The
  regions are all drawn about the same size, whatever their counts: the
  diagram is not to scale, unless `layout = "proportional"` (below). The
  features in no group are counted in the corner.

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

- `layout`: for
  [`plot_venn()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  `"fixed"` (the default) draws the same diagram whatever the values,
  with every region about the same size; `"proportional"` sizes the
  regions to their numbers of features (with `weighted = TRUE`, to their
  share of the abundance), as nearly as `shape` allows (an
  area-proportional Euler diagram: see below).

- `shape`: for `layout = "proportional"`: `"circle"` (the default) or
  `"ellipse"`, which fits more closely, and often exactly for three
  sets, but whose sizes are harder to judge by eye.

- `loss`: for `layout = "proportional"`: what the fit makes as small as
  it can, between the regions' areas and their values. `"sum_squared"`
  (the default): the sum of the squared differences, which the largest
  regions decide. `"sum_absolute"`: of the absolute differences.
  `"sum_squared_region_error"` and `"sum_absolute_region_error"`: the
  same, of shares of the total. `"stress"`: the sum of squares left by
  the best scaling of the values. `"log_sum_absolute"`: the absolute
  differences of the logarithms (of 1 more), which counts small regions
  for more.

- `...`: passed on to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `sub` (a subtitle; none by default), `caption`
  (replaces the caption under the plot: the rule for presence, what the
  percentages are of, what was left out) or `cex`.

## Areas in proportion

`plot_venn(x, layout = "proportional")` fits circles or ellipses whose
regions have areas in proportion to the values, as eunoia (Larsson & Lee
2026) does: circles of the groups' sizes are placed so that each pair
overlaps as it should, and then every position and size is adjusted to
bring all the regions' areas as near to the values as can be. The fit
starts over from many places, always the same ones, so a figure is the
same every time.

Two groups can always be drawn exactly; three seldom can with circles,
and often can with ellipses; more can't, as a rule. The caption says how
near the figure is, unless it is exact: the largest error, a region's
share of the figure's area less its share of the values (eulerAPE's
`diagError`; Micallef & Rodgers 2014), and `stress` (Wilkinson 2012),
the part of the areas' sum of squares that the values don't explain,
from 0 (exact) to 1. It also names the regions that the fit leaves no
room for, with their values, and the overlaps that are drawn although
nothing is in them, where these are too small to be marked `0`. Read a
figure whose caption reports large errors by its numbers, or draw a
[`plot_upset()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
instead.

Groups that share nothing are drawn apart, and a group whose features
are all in another, inside it. A region too small for its number has it
outside, at the end of a line, and the percentages are left out where
there is no room.

## References

Larsson, J., & Lee, N. M. (2026). Eunoia: area-proportional Euler and
Venn diagrams in Rust, Julia, Python, R, and JavaScript. *arXiv*,
2611.02198.
[doi:10.48550/arXiv.2611.02198](https://doi.org/10.48550/arXiv.2611.02198)

Micallef, L., & Rodgers, P. (2014). eulerAPE: drawing area-proportional
3-Venn diagrams using ellipses. *PLoS ONE*, 9(7), e101717.
[doi:10.1371/journal.pone.0101717](https://doi.org/10.1371/journal.pone.0101717)

Wilkinson, L. (2012). Exact and approximate area-proportional circular
Venn and Euler diagrams. *IEEE Transactions on Visualization and
Computer Graphics*, 18(2), 321-331.
[doi:10.1109/TVCG.2011.56](https://doi.org/10.1109/TVCG.2011.56)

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


    # Areas in proportion to the numbers of features.
    fit <- plot_venn(res, layout = 'proportional')

    fit
#>              region size      area     residual region_error drawn
#> 1               gut    0 0.1414235 -0.141423538   0.02204987  TRUE
#> 2              oral    0 0.1414235 -0.141423538   0.02204987  TRUE
#> 3              skin    0 0.2628965 -0.262896513   0.04098917  TRUE
#> 4        gut & skin    1 0.9317814  0.068218593   0.02138919  TRUE
#> 5       oral & skin    1 0.9317814  0.068218593   0.02138919  TRUE
#> 6 gut & oral & skin    4 4.0044984 -0.004498414   0.04231053  TRUE
    attr(fit, 'stress')
#> [1] 0.0065802
    plot_venn(res, layout = 'proportional', shape = 'ellipse')

```
