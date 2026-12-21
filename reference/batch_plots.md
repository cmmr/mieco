# Plots of a Batch Correction

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`batch_correct()`](https://cmmr.github.io/mieco/reference/batch_correct.md),
[`mmuphin()`](https://cmmr.github.io/mieco/reference/mmuphin.md),
[`combat()`](https://cmmr.github.io/mieco/reference/combat.md) or
[`combat_seq()`](https://cmmr.github.io/mieco/reference/combat_seq.md)
result draws
[`plot_shrinkage()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
by default;
[`plot_means()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
is also available. A
[`conqur()`](https://cmmr.github.io/mieco/reference/conqur.md) or
[`percentile_norm()`](https://cmmr.github.io/mieco/reference/percentile_norm.md)
result has only
[`plot_means()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
neither estimates batch effects. Together they are MMUPHin's diagnostic
figure for a corrected table, in base graphics.

## Value

`x`, invisibly.

## Details

- [`plot_shrinkage()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  each feature's location effect in each batch, \\\hat\gamma\\ (x),
  against its shrunken value \\\gamma^\*\\ (y), coloured by batch, with
  the 1:1 line. Points below the line in the upper right (and above it
  in the lower left) were pulled towards the batch's average effect.
  [`combat_seq()`](https://cmmr.github.io/mieco/reference/combat_seq.md)'s
  effects are on the log scale of the mean counts, and are shrunk only
  with `shrink = TRUE` (the caption says when they are not).

- [`plot_means()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  for each feature (one vertical line of points per feature), its mean
  in each batch (y) against its mean over all samples (x), before the
  correction (black) and after (red, just to the right), with the 1:1
  line. A batch effect spreads a feature's batch means away from the
  line; the correction draws them together.
  [`mmuphin()`](https://cmmr.github.io/mieco/reference/mmuphin.md)'s
  means are of relative abundances;
  [`combat()`](https://cmmr.github.io/mieco/reference/combat.md)'s are
  of the values it corrected;
  [`combat_seq()`](https://cmmr.github.io/mieco/reference/combat_seq.md)'s
  and [`conqur()`](https://cmmr.github.io/mieco/reference/conqur.md)'s
  are of counts;
  [`percentile_norm()`](https://cmmr.github.io/mieco/reference/percentile_norm.md)'s
  are of percentiles, before against the controls of every batch pooled,
  after against the batch's own (so its controls' mean is 50).

The plot reads only the attributes stored with the result, so a table
taken apart with `[` can't be plotted. The real check of a correction is
an ordination coloured by batch, and the PERMANOVA \\R^2\\ of batch,
before and after (see the examples of
[`mmuphin()`](https://cmmr.github.io/mieco/reference/mmuphin.md)).

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `legend`: Where to put the legend, outside the plot: `"right"` (the
  default) or `"bottom"`, or `NULL` (or `FALSE`) for none.

- `...`: Passed on to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `xlab`, `ylab`, `log`, `pch`, `cex`, `col`
  ([`plot_shrinkage()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  one colour per batch;
  [`plot_means()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  before and after).

## See also

[`batch_correct()`](https://cmmr.github.io/mieco/reference/batch_correct.md),
[`mmuphin()`](https://cmmr.github.io/mieco/reference/mmuphin.md),
[`combat()`](https://cmmr.github.io/mieco/reference/combat.md),
[`combat_seq()`](https://cmmr.github.io/mieco/reference/combat_seq.md),
[`conqur()`](https://cmmr.github.io/mieco/reference/conqur.md),
[`percentile_norm()`](https://cmmr.github.io/mieco/reference/percentile_norm.md);
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md).

## Examples

``` r
    set.seed(1)
    counts <- matrix(rpois(20 * 30, 20), 20, 30)
    batch  <- rep(c('run1', 'run2'), each = 10)
    counts[11:20, 1:10] <- counts[11:20, 1:10] * 3

    x <- mmuphin(counts, batch)
#> pseudocount = 4: half the smallest value above zero.
    plot(x)
#> Plotting with plot_shrinkage(). Also available for this object: plot_means().

    plot(x, type = 'means')

    plot_means(x, legend = NULL)
```
