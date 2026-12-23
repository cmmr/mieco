# Plots of a Co-inertia Analysis

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`coinertia()`](https://cmmr.github.io/mieco/reference/coinertia.md)
result draws
[`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
the samples on two co-inertia axes, each with an arrow from its place in
`x` to its place in `y`, as `ade4`'s plot of
[`coinertia()`](https://cmmr.github.io/mieco/reference/coinertia.md)
matches them. Both tables' scores are scaled to unit variance
(`ade4::coinertia()`'s `mX` and `mY`), so short arrows are samples on
which the two tables agree.
[`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
draws the RV test's permuted values (see
[test_plots](https://cmmr.github.io/mieco/reference/test_plots.md)).

## Value

`x`, invisibly.

## Details

Each table's scores, with its features' loadings, are an ordination of
their own: `plot(res$x_scores)` and `plot(res$y_scores)` draw them as
biplots, and
[`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
their loadings on one axis (see
[ord_plots](https://cmmr.github.io/mieco/reference/ord_plots.md)).

The title names both inputs when both have titles (such as two distance
matrices); the subtitle gives the RV coefficient and, with a test, its
p-value.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `groups`, `data`, `axes`, `legend`, `col`, `pch`, `ellipses`,
  `conf_level`, `hulls`, `spiders`, `fill`: As for an ordination (see
  [ord_plots](https://cmmr.github.io/mieco/reference/ord_plots.md)), for
  the samples' places in `x`.

- `target`: Whether to draw an arrow from each sample's place in `x` to
  its place in `y`. Default: `TRUE`; without them, the samples' places
  in `x` alone are drawn.

- `...`: Passed on to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `sub` or `xlim`; and `caption`, which replaces the
  caption.

## See also

[`coinertia()`](https://cmmr.github.io/mieco/reference/coinertia.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    set.seed(1)
    taxa  <- matrix(rpois(30 * 12, 10), 30, 12,
                    dimnames = list(paste0('S', 1:30), paste0('taxon', 1:12)))
    metab <- matrix(rnorm(30 * 5), 30, 5,
                    dimnames = list(paste0('S', 1:30), paste0('m', 1:5)))
    metab[, 1] <- metab[, 1] + taxa[, 1] / 3

    res <- coinertia(normalize(taxa, 'clr'), metab, y_method = 'pca_scaled')
    plot(res, groups = rep(c('a', 'b'), 15))
#> Plotting with plot_scatter(). Also available for this object: plot_null().

    plot_null(res)
```
