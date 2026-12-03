# Plots of Community Types

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a result of
[`enterotype()`](https://cmmr.github.io/mieco/reference/enterotype.md),
[`valencia()`](https://cmmr.github.io/mieco/reference/valencia.md) or
[`dmm()`](https://cmmr.github.io/mieco/reference/dmm.md) (see
[mieco_types](https://cmmr.github.io/mieco/reference/mieco_types.md))
draws
[`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) of
the types' profiles;
[`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
of the criterion that chose the number of types, and
[`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) of
the samples' scores, are also available where they apply. A result lists
the ones it can draw.

## Value

`x`, invisibly.

## Details

- [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  stacked bars of each type's composition (for
  [`enterotype()`](https://cmmr.github.io/mieco/reference/enterotype.md),
  its samples' mean proportions; for
  [`valencia()`](https://cmmr.github.io/mieco/reference/valencia.md),
  the centroids; for
  [`dmm()`](https://cmmr.github.io/mieco/reference/dmm.md), the
  Dirichlet means), with the `n_features` features that reach the
  largest proportion in any type, and the rest pooled as "Other". The
  bars are labelled with the type and its number of samples.

- [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the criterion that chose the number of types (for
  [`enterotype()`](https://cmmr.github.io/mieco/reference/enterotype.md),
  the Calinski-Harabasz index; for
  [`dmm()`](https://cmmr.github.io/mieco/reference/dmm.md), the Laplace
  approximation, or the AIC or BIC that chose) against the number of
  types, with the one chosen circled. Not for
  [`valencia()`](https://cmmr.github.io/mieco/reference/valencia.md),
  whose centroids fix the types.

- [`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  ([`valencia()`](https://cmmr.github.io/mieco/reference/valencia.md)
  only): boxplots of the samples' scores (their similarity to their
  sub-CST's centroid), one per sub-CST with samples, in VALENCIA's
  colours, each beside a diamond and bar for the mean \\\pm\\ standard
  deviation of VALENCIA's reference samples, as VALENCIA's own plot
  shows them.

The types keep the order of `levels(x$type)` in every plot.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `n_features`: for
  [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  the number of features to show. Default `10`.

- `...`: passed on to
  [`graphics::barplot()`](https://rdrr.io/r/graphics/barplot.html),
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html)
  or [`graphics::boxplot()`](https://rdrr.io/r/graphics/boxplot.html),
  such as `main`, `ylab` or `col`.

## See also

[mieco_types](https://cmmr.github.io/mieco/reference/mieco_types.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    et <- enterotype(iris[, 1:4], n_types = 2:5)
    plot(et)
#> Plotting with plot_bar(). Also available for this object: plot_curve().

    plot(et, 'curve')


    # VALENCIA on thirteen samples made from its centroids.
    counts <- round(valencia_centroids * 10000)
    rownames(counts) <- paste0('S', 1:13)
    vl <- valencia(counts)
    plot(vl)
#> Plotting with plot_bar(). Also available for this object: plot_box().

    plot_box(vl)
```
