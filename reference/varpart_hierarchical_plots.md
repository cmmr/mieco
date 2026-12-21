# Plots of a Hierarchical Partitioning

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`varpart_hierarchical()`](https://cmmr.github.io/mieco/reference/varpart_hierarchical.md)
result draws
[`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md): a
horizontal bar of each set's individual importance, with its unique
fraction as a narrower, darker bar inside it, largest at the top, as
rdacca.hp's figures show them. For two to four sets,
[`plot_venn()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
draws the commonalities as a Venn diagram, as
[`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md)'s.

## Value

`x`, invisibly.

## Details

The bars' labels give each set's p-value when the result has a test. A
negative average share (sets that explain more together than apart)
makes a set's individual importance smaller than its unique fraction, so
its inner bar is the longer.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `percent`: for
  [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  show the individual importances as percentages of the variation that
  all the sets explain (`individual_percent`), as `rdacca.hp`'s
  `plot.perc = TRUE`. Default: `FALSE`.

- `digits`: for
  [`plot_venn()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  the number of decimal places of the fractions. Default `2`.

- `col`: the colour of the bars, or the sets' colours in the Venn
  diagram (one per set; by default the Okabe-Ito palette, see
  [mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)).

- `...`: Passed on to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `sub` or `cex`; and `caption`, which replaces the
  caption.

## See also

[`varpart_hierarchical()`](https://cmmr.github.io/mieco/reference/varpart_hierarchical.md),
[varpart_plots](https://cmmr.github.io/mieco/reference/varpart_plots.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    hp <- varpart_hierarchical(
      iris[, 1:2], ~ Species + Petal.Length + Petal.Width,
      data = iris, norm = 'hellinger' )
    plot(hp)
#> Plotting with plot_bar(). Also available for this object: plot_venn().

    plot_bar(hp, percent = TRUE)

    plot_venn(hp, digits = 3)
```
