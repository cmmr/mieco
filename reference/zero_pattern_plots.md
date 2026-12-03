# Plots of Zero Patterns

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`zero_pattern()`](https://cmmr.github.io/mieco/reference/zero_pattern.md)
result draws
[`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
its only plot: the most frequent patterns as rows, the features that are
sometimes zero as columns, zeros dark; with each feature's percentage of
zeros above, and each pattern's percentage of the samples on the right.

## Value

`x`, invisibly.

## Details

**Features drawn.** Only features that are zero in some samples but not
all: those never zero and those always zero say nothing about patterns,
and are counted in the caption instead. When more than `n_features`
remain, those whose proportion of zeros is closest to one half are
drawn, as the most informative. Columns are sorted by their proportion
of zeros, the fewest on the left.

**Patterns drawn.** The `n_patterns` most frequent, top to bottom.
Patterns are defined on all the features, so two rows can look the same
when they differ only in features that aren't drawn; the caption says
how many are hidden.

When nearly every sample has its own pattern, as in most microbiome
tables, the top bars (each feature's zeros) are the useful part.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
[`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
after `x`:

- `n_patterns`: The number of patterns to draw, the most frequent first.
  Default `30`. `Inf` or `TRUE` for all.

- `n_features`: The largest number of features to draw. Default `50`.
  `Inf` or `TRUE` for all.

- `...`: Passed on to
  [`graphics::image()`](https://rdrr.io/r/graphics/image.html); `main`,
  `sub` and `caption` replace the title, the subtitle (none by default)
  and the caption.

## See also

[`zero_pattern()`](https://cmmr.github.io/mieco/reference/zero_pattern.md),
[`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md),
[`structural_zeros()`](https://cmmr.github.io/mieco/reference/structural_zeros.md);
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md).

## Examples

``` r
    zp <- zero_pattern(ex_counts)
    plot(zp, n_features = 20)

    plot_heatmap(zp, n_patterns = 5)
```
