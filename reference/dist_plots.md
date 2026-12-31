# Plots of a Distance Matrix

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a distance
matrix draws
[`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
one row and one column per sample (or feature), each cell coloured by
the distance between its row's and its column's, with the samples
ordered as the `clust` it was made with says. That is the plot of every
distance matrix from
[`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md) or
any of its metric functions (such as
[`bray()`](https://cmmr.github.io/mieco/reference/bray.md) or
[`unweighted_unifrac()`](https://cmmr.github.io/mieco/reference/unweighted_unifrac.md)),
and of the associations of features from
[`vlr()`](https://cmmr.github.io/mieco/reference/vlr.md),
[`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md),
[`phi_s()`](https://cmmr.github.io/mieco/reference/phi_s.md),
[`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md),
[`spiec_easi_mb()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md)
and
[`spiec_easi_glasso()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md).
A network from
[`spiec_easi_mb()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md)
or
[`spiec_easi_glasso()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md)
that kept its StARS path also has
[`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
the path of its instability.

## Value

`x`, invisibly.

## Details

[`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
also draws a `dist` object or a square symmetric matrix from anywhere,
such as [`stats::dist()`](https://rdrr.io/r/stats/dist.html)'s.

**Order.** The samples are ordered by the `clust` argument of the
function that made `x`, kept in its `.mieco` attribute
(`attr(x, ".mieco")$clust`; see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)):

- Not set (`clust = NULL`, the default): the plot clusters them itself,
  by average linkage (UPGMA; see
  [mieco_clustering](https://cmmr.github.io/mieco/reference/mieco_clustering.md)),
  so that similar samples sit together. `x` is not changed.

- `"none"` (`clust = FALSE`): their order in `x`, which is the input's.

- A clustering method: `x` is already in that order, which is kept.

To plot a matrix in its own order, make it with `clust = FALSE`.

**Title.** The matrix's title (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)), the metric's
display name, such as `"Bray-Curtis Dissimilarity"`; or else the
`method` attribute that
[`stats::dist()`](https://rdrr.io/r/stats/dist.html) sets; `"Distances"`
without either, as after arithmetic on `x`. With `groups`, the samples
are sorted by group, keeping that order within each group.

The rows run from the first sample at the top to the last at the bottom,
and the columns from left to right in the same order, so the matrix is
symmetric about the diagonal from the top left; only the rows are
labelled. With more rows than the figure's height can name legibly
(hundreds of features), they aren't named, as the caption says: plot
fewer, or a taller figure. The diagonal, which a `dist` object doesn't
store, is left blank.

The heatmap has one cell per pair of samples, so it needs memory for an
\\n \times n\\ matrix: subset or summarize thousands of samples first.
Large heatmaps are drawn as raster images, where the device can.

A distance matrix from mieco has the class `c("mieco", "dist")` (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)): `"dist"`
comes after `"mieco"`, so every function for `dist` objects works on it
as before.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `groups`: Sorts the samples by group: the name of a column of `data`,
  or a vector with one value per sample (matched by name when both are
  named, as for
  [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md)).
  Factor, character or logical groups are drawn as blocks, in the order
  of a factor's levels, separated by white lines and labelled with the
  group; numeric ones sort the samples from smallest to largest.

- `data`: A data frame of sample metadata, with one row per sample, when
  `groups` names one of its columns. Samples with a missing group (`NA`)
  are drawn as a group of their own: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- `col`: The colour scale, from the smallest value to the largest: a
  gradient's name
  ([`list_gradients()`](https://cmmr.github.io/mieco/reference/list_gradients.md),
  such as `"roma"`; `"-roma"` reverses it) or colours. Defaults to
  [`grDevices::hcl.colors()`](https://rdrr.io/r/grDevices/palettes.html)'s
  `"YlOrRd"` palette, light for near and dark for far; or, for
  correlations such as
  [`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md) and
  [`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md) (at
  least from -1 to 1, with the diagonal at 1), and when some values are
  negative, its `"Blue-Red 3"` palette, symmetric about 0.

- `key`: Whether to draw the colour key on the right. Default `TRUE`.

- `...`: Passed on to
  [`graphics::image()`](https://rdrr.io/r/graphics/image.html), such as
  `main`, `sub`, or `useRaster`; and `caption`, which replaces the
  caption (the number of samples, and how they are sorted).

[`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
draws the StARS path of a network from
[`spiec_easi_mb()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md)
or
[`spiec_easi_glasso()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md):
the instability at each \\\lambda\\ fitted (from the largest, at the
left), with the cap `max_instability` as a dashed line and the selected
\\\lambda\\ marked. It takes only `...`.

## See also

[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot.mieco()`](https://cmmr.github.io/mieco/reference/plot.mieco.md)

## Examples

``` r
    dm <- bray(iris[, 1:4])
    plot(dm)


    # Sorted by species: three blocks along the diagonal.
    plot(dm, 'Species', iris)


    # In the input's order, not clustered.
    plot(bray(iris[, 1:4], clust = FALSE))


    # Clustered by Ward's method when computed: the result is reordered.
    dm <- bray(iris[, 1:4], clust = 'ward.D2')
    attr(dm, 'order')[1:6]
#> [1] 42 14  9 39 43 13
    plot_heatmap(dm, 'Species', iris)


    # Proportionality, with negative values.
    plot(rho_p(ex_counts + 1))


    # A distance matrix from anywhere.
    plot_heatmap(dist(iris[1:20, 1:4]))
```
