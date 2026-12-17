# Plots of Core Features

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md)
result draws, by default,
[`plot_detection()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(without `groups`) or
[`plot_groups()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(with `groups`);
[`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
and
[`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
are also available:

## Value

`x`, invisibly.

## Details

- [`plot_detection()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  a heatmap of the prevalence of the `n_features` features with the
  largest sum of prevalences over `detections` (microbiome's
  `plot_core()` order), most prevalent at the top, at each detection
  limit (columns). The column at `detection` is outlined, and core
  features' names are bold.

- [`plot_groups()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  (only for a result made with `groups`): a heatmap of features
  \\\times\\ groups, coloured by prevalence at `detection`, with a dot
  on each group's core features; rows are the features that are core in
  any group (up to `n_features`, by their largest prevalence).

- [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the number of core features (the core size) against the prevalence
  threshold (`prevalences`, as the share of the samples each asks for),
  one line for each of up to 5 detection limits (always including
  `detection`); with `groups`, one line per group at `detection`
  (q2-feature-table's figure).

- [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  each sample's core abundance, one strip of points per group.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `group`: for
  [`plot_detection()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  with `groups`: which group to draw (a name or position). Default: the
  first.

- `n_features`: the most features to draw in the heatmaps. Default `30`.

- `col`: the heatmaps' scale of prevalence, a gradient's name
  ([`list_gradients()`](https://cmmr.github.io/mieco/reference/list_gradients.md),
  such as `"roma"`; `"-roma"` reverses it) or colours. Default:
  `"ylgnbu"`.

- `...`: passed on to
  [`graphics::image()`](https://rdrr.io/r/graphics/image.html)
  (heatmaps) or
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `sub` or `caption`.

## See also

[`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    res <- core_features(ex_counts)
    plot(res)
#> Plotting with plot_detection(). Also available for this object: plot_curve(), plot_scatter().

    plot_curve(res)


    groups <- rep(c('A', 'B'), length.out = nrow(ex_counts))
    res <- core_features(ex_counts, groups)
    plot(res)
#> Plotting with plot_groups(). Also available for this object: plot_detection(), plot_curve(), plot_scatter().

    plot_detection(res, group = 'B')

    plot(res, 'scatter')

```
