# Plots of Rarefaction Curves

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`rarefaction_curve()`](https://cmmr.github.io/mieco/reference/rarefaction_curve.md)
result draws
[`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
one line per sample, of a metric against depth (or coverage), or of
coverage against depth.

## Value

`x`, invisibly.

## Details

The title is "Rarefaction Curves of" and the metric's name (see
[`list_metrics()`](https://cmmr.github.io/mieco/reference/metrics.md)),
or "Sample Completeness Curves"; the caption says how the values were
made: "Expected values" for a closed form, or, for instance, "Mean of 10
rarefactions". A group's median curve is the median of its samples'
values at each depth that at least two of them share (or every depth,
for a group of one); past a sample's library size, the sample has no
value, so the median is over fewer samples (as QIIME 2's group medians).

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
[`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
after `x`:

- `metric`: which of `x`'s metrics to draw, by ID or name (matched as
  [`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md)
  matches them). Default: the first in `x`.

- `groups`: colours the samples by group, with a legend, and draws each
  group's median curve as a thicker line: the name of a column of
  `data`, or a vector with one value per sample (all the samples in the
  `totals` attribute, matched by name when both are named, as for
  [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md)).

- `data`: a data frame of sample metadata, with one row per sample
  (matched by row name, else in order), when `groups` names one of its
  columns. Samples with a missing group (`NA`) are drawn as a group of
  their own: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- `by`: what to draw: `"depth"` (the default), the metric against depth;
  `"coverage"`, the metric against expected coverage (coverage-based
  rarefaction curves); or `"completeness"`, expected coverage against
  depth (sample completeness curves, Chao et al. 2014, Fig. 4). A prefix
  is enough.

- `depth`: a depth to mark with a vertical line (for `by = "depth"` or
  `"completeness"`), such as one you plan to rarefy to. It is labelled
  with how many of the samples have at least that many observations.
  Default: `NULL` (none).

- `legend`: where to put the legend of `groups`, outside the plot:
  `"right"` (the default) or `"bottom"`, or `NULL` (or `FALSE`) for
  none.

- `col`: the lines' colours: one colour for every sample, or with
  `groups`, one per group (in order, or named by group). Defaults to
  grey without groups, and to the Okabe-Ito palette (see
  [mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md))
  with them.

- `x_max`: the x axis's upper limit, in its own units (depth; coverage
  for `by = "coverage"`), so that the shallower samples' curves can be
  seen, not only the deepest sample's. Curves that go past it are cut at
  the plot's edge, and the y axis fits what is shown. Default: `NULL`,
  the largest x.

- `x_scale`: the x axis: `"linear"` (the default), `"log"` or `"sqrt"`
  (a square-root axis, labelled in x's units). Both spread out the low
  depths; on a log axis, x values of 0 are left out.

- `...`: passed on to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `sub`, `xlab`, `ylab`, `xlim`, `ylim` or `log`. They
  replace the defaults made from `x`.

## References

Chao, A., Gotelli, N. J., Hsieh, T. C., Sander, E. L., Ma, K. H.,
Colwell, R. K., & Ellison, A. M. (2014). Rarefaction and extrapolation
with Hill numbers: a framework for sampling and estimation in species
diversity studies. *Ecological Monographs*, 84, 45–67.
[doi:10.1890/13-0133.1](https://doi.org/10.1890/13-0133.1)

## See also

[`rarefaction_curve()`](https://cmmr.github.io/mieco/reference/rarefaction_curve.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    rc <- rarefaction_curve(ex_counts, c('observed', 'shannon'), times = 5)

    plot(rc, depth = 1000)

    plot(rc, 'shannon', groups = c('A', 'A', 'B', 'C'))

    plot_curve(rc, by = 'coverage')

    plot(rc, by = 'completeness', main = 'How complete is each sample?')
```
