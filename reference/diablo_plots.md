# Plots of a DIABLO Model

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md) result
draws
[`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
each block's samples;
[`plot_diablo()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(with two or more blocks),
[`plot_variables()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(with two or more components),
[`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(the weights) and
[`plot_circos()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
are also available:

## Value

`x`, invisibly.

## Details

- [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  each block's samples on two components, coloured by group, one panel
  per block (each block's ordination drawn as in
  [ord_plots](https://cmmr.github.io/mieco/reference/ord_plots.md);
  `mixOmics::plotIndiv()`).

- [`plot_diablo()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the blocks' components on component `axis` against each other,
  coloured by group, with their correlations (`mixOmics::plotDiablo()`).

- [`plot_variables()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the correlation circle of every block's selected features on two
  components, coloured by block (`mixOmics::plotVar()`).

- [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  each block's non-zero weights on component `axis`, coloured by the
  group in which the feature's mean is largest
  (`mixOmics::plotLoadings(contrib = "max")`).

- [`plot_circos()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the blocks as arcs of a circle and their selected features as ticks,
  with a link between features of different blocks whose similarity is
  at least `cutoff` in absolute value, red when positive and blue when
  negative (`mixOmics::circosPlot()`). The similarity of two features is
  \\\sum_h r\_{1h} r\_{2h}\\, where \\r\_{ih}\\ is feature \\i\\'s
  correlation with its own block's component \\h\\ (González et al.
  2012, as generalized by `mixOmics`), over the components `axis`
  (default: all).

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `axes`: for
  [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  and
  [`plot_variables()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  which two components to plot. Default: `c(1, 2)` (or `1` twice with
  one component).

- `axis`: for
  [`plot_diablo()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  and
  [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  the component. For
  [`plot_circos()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  the components, default all.

- `blocks`: which blocks to plot (names or numbers). Default: all.

- `cutoff`: for
  [`plot_circos()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  the smallest absolute similarity to link. Default: `0.7`.

- `legend`: where to put the legend, outside the plot: `"right"` (the
  default) or `"bottom"`, or `NULL` (or `FALSE`) for none. On
  [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  it is on the first block's panel; on
  [`plot_diablo()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  and
  [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  beside all the panels.

- `col`: colours of the groups (or, for
  [`plot_variables()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  and
  [`plot_circos()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  of the blocks).

- `...`: graphical parameters such as `main`.

## References

González, I., Lê Cao, K.-A., Davis, M. J., & Déjean, S. (2012).
Visualising associations between paired 'omics' data sets. *BioData
Mining*, 5, 19.
[doi:10.1186/1756-0381-5-19](https://doi.org/10.1186/1756-0381-5-19)

## See also

[`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    set.seed(1)
    grp   <- rep(c('a', 'b', 'c'), each = 15)
    micro <- matrix(rpois(45 * 30, 5), 45, 30,
                    dimnames = list(paste0('s', 1:45), paste0('taxon', 1:30)))
    micro[grp == 'b', 1:3] <- micro[grp == 'b', 1:3] + 8
    metab <- matrix(rnorm(45 * 20), 45, 20,
                    dimnames = list(paste0('s', 1:45), paste0('m', 1:20)))
    metab[grp == 'c', 1:2] <- metab[grp == 'c', 1:2] + 2
    metab[, 3] <- micro[, 1] / 4 + rnorm(45)

    res <- diablo(list(micro = micro, metab = metab), grp,
                  n_features = list(micro = 6, metab = 4))
    plot(res)
#> Plotting with plot_scatter(). Also available for this object: plot_diablo(), plot_variables(), plot_bar(), plot_circos().

    plot(res, type = 'diablo')

    plot_variables(res)

    plot(res, type = 'bar')

    plot_circos(res, cutoff = 0.5)
```
