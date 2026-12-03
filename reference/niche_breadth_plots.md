# Plots of Niche Breadth

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`niche_breadth()`](https://cmmr.github.io/mieco/reference/niche_breadth.md)
result draws
[`plot_breadth()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
each feature's breadth against its mean abundance over the states (log
scale). [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`niche_breadth_test()`](https://cmmr.github.io/mieco/reference/niche_breadth.md)
result draws
[`plot_occurrence()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
by default, each feature's occurrence (the share of states it is present
in) against its mean abundance, coloured by class (generalist, neutral,
specialist), as EcolUtils' `spec.gen()` example does;
[`plot_breadth()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
draws its breadth (its `obs`) instead.

## Value

`x`, invisibly.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `index`: for a
  [`niche_breadth()`](https://cmmr.github.io/mieco/reference/niche_breadth.md)
  result with several indices, which one to draw. Default: `NULL`, the
  first.

- `legend`: for a
  [`niche_breadth_test()`](https://cmmr.github.io/mieco/reference/niche_breadth.md)
  result: where the legend goes, as a
  [`graphics::legend()`](https://rdrr.io/r/graphics/legend.html) keyword
  (`"topleft"`, ...), or `NULL` for none. Default: `"bottomright"`.

- `...`: passed on to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `pch`, `cex` or `xlim`.

## See also

[`niche_breadth()`](https://cmmr.github.io/mieco/reference/niche_breadth.md),
[`niche_breadth_test()`](https://cmmr.github.io/mieco/reference/niche_breadth.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    set.seed(1)
    counts <- matrix(rnbinom(30 * 40, mu = 20, size = 0.3), 30, 40)

    plot(niche_breadth(counts))

    res <- niche_breadth_test(counts, n_draws = 99)
    plot(res)
#> Plotting with plot_occurrence(). Also available for this object: plot_breadth().

    plot_breadth(res)

```
