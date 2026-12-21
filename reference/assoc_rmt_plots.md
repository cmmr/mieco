# Plots of a Random-Matrix-Theory Threshold

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of an
[`assoc_rmt()`](https://cmmr.github.io/mieco/reference/assoc_rmt.md)
result draws
[`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
by default: the p-values of the two chi-square tests against the cutoff.
[`plot_histogram()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
draws the unfolded eigenvalue spacings at the chosen cutoff, with the
two limits of random matrix theory.

## Value

`x`, invisibly.

## Details

**Curve**: \\-\log\_{10}\\ of the p-values of the spacings' fit to the
Poisson distribution and to the GOE, against the cutoff, with a dashed
line at `alpha` and a vertical line at the cutoff chosen (and a dotted
one where the spacings first depart from the GOE). The p-values are
drawn down to \\10^{-16}\\. The caption gives the features left at the
cutoff chosen.

**Histogram**: the density of the unfolded spacings at the cutoff chosen
(or, when there is none, at the cutoff with the largest Poisson
p-value), in bins of 0.1 (0.2 for fewer than 400 spacings, 0.25 for
fewer than 100), with the Poisson density \\e^{-s}\\ and the Wigner
surmise \\\frac{\pi s}{2} e^{-\pi s^2 / 4}\\.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `...`: passed on to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html) or
  [`graphics::hist()`](https://rdrr.io/r/graphics/hist.html), such as
  `main`, `sub`, `caption` or `col`.

## See also

[`assoc_rmt()`](https://cmmr.github.io/mieco/reference/assoc_rmt.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    set.seed(1)
    basis <- matrix(rnorm(60 * 40), 60, 40)
    for (g in 0:3) basis[, g * 6 + 1:6] <- basis[, g * 6 + 1:6] + 1.5 * rnorm(60)
    counts <- matrix(rpois(2400, exp(basis + 3)), 60, 40,
                     dimnames = list(NULL, paste0('OTU', 1:40)))
    rmt <- assoc_rmt(assoc_pearson(counts, norm = 'log'))
#> pseudocount = 0.5: half the smallest value above zero.
    plot(rmt)
#> Plotting with plot_curve(). Also available for this object: plot_histogram().

    plot_histogram(rmt)

```
