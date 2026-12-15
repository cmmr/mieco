# Plots of SIMPER Results

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`simper()`](https://cmmr.github.io/mieco/reference/simper.md) result
calls
[`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
a dot chart of the taxa that contribute most to the Bray-Curtis
dissimilarity between each pair of groups, each taxon's average
contribution, largest first, in one panel per pair. Filled points mark
the taxa whose adjusted permutation p-value is at most `alpha`.

## Value

`x`, invisibly.

## Details

Each pair's label gives its mean between-group Bray-Curtis dissimilarity
(the `overall` attribute), which the contributions of all its taxa add
up to. Without permutations (`permutations = 0`), all points are open.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
[`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
after `x`:

- `n_taxa`: How many taxa to show for each pair, those with the largest
  average contributions. Default `10`; `Inf` for all.

- `pairs`: Which pairs of groups to show, by name (such as
  `"setosa-virginica"`). Default: all of them.

When neither `n_taxa` nor `pairs` is given, the chart is fitted to the
figure: fewer taxa for each pair (down to 5) when all of them don't fit,
then only the first pairs, as the caption says.

- `alpha`: Taxa with a `p_adjusted` at most `alpha` are drawn with
  filled points. Default `0.05`.

- `...`: Passed on to
  [`graphics::dotchart()`](https://rdrr.io/r/graphics/dotchart.html),
  such as `main`, `xlab`, `cex` or `col` (its `color`); and `sub` or
  `caption`, which replace the subtitle (none) and the caption (what
  filled points mean).

## See also

[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot.mieco()`](https://cmmr.github.io/mieco/reference/plot.mieco.md)

## Examples

``` r
    res <- simper(round(iris[, 1:4] * 10), 'Species', iris, permutations = 99)
    plot(res)

    plot_dotchart(res, pairs = 'setosa-virginica')
```
