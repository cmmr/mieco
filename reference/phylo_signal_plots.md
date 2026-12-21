# Plot of Phylogenetic Signal

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`phylo_signal()`](https://cmmr.github.io/mieco/reference/phylo_signal.md)
result draws
[`plot_correlogram()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
the Mantel statistic of each tested class of phylogenetic distance
against the class's midpoint, filled squares for the classes whose
adjusted p-value is at most `alpha`, open squares for the others.
Positive values at the left, at short distances, are phylogenetic
signal.

## Value

`x`, invisibly.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
[`plot_correlogram()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
after `x`:

- `alpha`: The significance level of the filled squares, compared with
  `p_adjusted`. Default: `0.05`.

- `...`: Passed on to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html):
  `main`, `xlab`, `ylab`, `col`, `xlim`, `ylim`, and so on.

## See also

[`phylo_signal()`](https://cmmr.github.io/mieco/reference/phylo_signal.md),
[mantel_correlogram_plots](https://cmmr.github.io/mieco/reference/mantel_correlogram_plots.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    site <- data.frame(row.names = rownames(ex_counts), oxygen = c(5, 6, 8, 1))
    res  <- phylo_signal(ex_counts, site, tree = ex_tree, n_classes = 3)
    plot(res)

    plot_correlogram(res, alpha = 0.1, main = 'Signal in oxygen optima')
```
