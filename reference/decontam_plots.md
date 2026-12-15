# Plots of decontam() Results

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`decontam()`](https://cmmr.github.io/mieco/reference/decontam.md) or
[`decontam_not()`](https://cmmr.github.io/mieco/reference/decontam.md)
result draws
[`plot_histogram()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
by default;
[`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
is also available when the result was made with negative controls
(`neg`) and has true samples to compare them with.

## Value

`x`, invisibly.

## Details

- [`plot_histogram()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  a histogram of the scores, with the `threshold` as a dashed line.
  Davis et al. (2018) choose the threshold in the trough between the low
  scores of the contaminants and the high scores of the rest. With
  `method = 'either'` or `'both'`, the frequency and prevalence scores
  are drawn over each other, each with its threshold.

- [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  each feature's prevalence in the negative controls against its
  prevalence in the true samples (the share of each it is present in),
  with the features called highlighted. Contaminants sit above the
  diagonal.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `legend`: Where the legend goes, outside the plot: `"right"` (the
  default) or `"bottom"`, or `NULL` (or `FALSE`) for none.

- `...`: Passed on to
  [`graphics::hist()`](https://rdrr.io/r/graphics/hist.html)
  ([`plot_histogram()`](https://cmmr.github.io/mieco/reference/mieco_plots.md);
  such as `breaks`, `main` or `col`) or
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html)
  ([`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md);
  such as `main`, `pch` or `cex`).

## See also

[`decontam()`](https://cmmr.github.io/mieco/reference/decontam.md),
[`plot_frequency()`](https://cmmr.github.io/mieco/reference/plot_frequency.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    set.seed(1)
    conc   <- c(exp(seq(1, 4, length.out = 10)), 0.5, 0.6)
    neg    <- rep(c(FALSE, TRUE), c(10, 2))
    counts <- matrix(rpois(12 * 8, 200), 12, 8)
    counts[, 1:2] <- round(counts[, 1:2] * 5 / conc)
    counts[11:12, 3:8] <- 0

    res <- decontam(counts, conc, neg)
#> method = combined: `conc` and `neg` are given.
    plot(res)
#> Plotting with plot_histogram(). Also available for this object: plot_scatter().

    plot(res, 'scatter')

    plot(decontam(counts, conc, neg, method = 'either'))
#> Plotting with plot_histogram(). Also available for this object: plot_scatter().

    plot_histogram(decontam_not(counts, neg))
```
