# Plots of Differential Abundance Sensitivity Analyses

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
result calls
[`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
by default;
[`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
is also available.

## Value

`x`, invisibly.

## Details

- [`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  which features each run rejects, a row per feature and a column per
  run (see **Heatmap**).

- [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  how each feature's effect changes with one setting, a line per feature
  (see **Curves**).

**Heatmap.** A row per feature (those rejected in at least one run: the
most often rejected first, then by the size of their effect in the base
run), a column per run (the base run first, then the runs of each
setting, separated by vertical lines, with the setting named above). A
cell is red when the run rejects the feature with a positive effect,
blue with a negative one, dark grey when the method gives no effect
(ANCOM), light grey when the run doesn't reject it, and white when the
run has no result for it. A feature's name is bold when every run makes
the same decision (`summary$passed`).

**Curves.** For one setting, a line per feature (those rejected in the
base run, else in any run, the largest effects first) through its effect
at each of the setting's values, with filled points where the run
rejects it and hollow ones where it doesn't, and a dotted line at 0. The
base run is a point of the curve at its own value of the setting
(`attr(x, "settings")`), when it has one: not for a pseudocount the
method worked out from the data. Names are bold as in the heatmap.
Against `scale_sd`, this is the display of ALDEx2's `plotGamma()`. ANCOM
has no effects to draw.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `covariate`: For the model methods, which covariate to show: one of
  `x$covariate`. Default: the covariate of the term of interest
  (`attr(x, "covariate")`), or when
  [`rademu()`](https://cmmr.github.io/mieco/reference/rademu.md)'s
  `score_tests` left it out, the first that was tested. A covariate that
  no run tested has curves of its estimates, but no heatmap.

- `parameter`: One of the settings varied
  (`names(attr(x, "settings"))`), such as `"pseudocount"`, `"zeros"`,
  `"norm"` or `"scale_sd"`. For
  [`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  the runs to show: the base run and those that set it (with
  `crossed = TRUE`, alone or with other settings); default: every run.
  For
  [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  the setting to draw the effects against; default: the first numeric
  one varied. With `crossed = TRUE`, the curves hold the other settings
  at their values in the first run that sets this one, as the caption
  says.

- `n_features`: The most features to show. Default: `30`.

- `...`: Further graphical parameters for
  [`graphics::image()`](https://rdrr.io/r/graphics/image.html)
  ([`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md))
  or [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html)
  ([`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)),
  such as `main`.

## See also

[`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot.mieco()`](https://cmmr.github.io/mieco/reference/plot.mieco.md)

## Examples

``` r
    x <- rbind(
      c( 20, 110, 100, 101, 100, 103, 104),
      c( 33, 110, 120, 100, 101, 100, 102),
      c( 12, 110, 100, 110, 100,  50,  90),
      c(202, 201,   9,  10,  10,  11,  11),
      c(200, 202,  10,  10,  13,  10,  10),
      c(203, 201,  14,  10,  10,  13,  12) )
    colnames(x) <- paste0('b', 1:7)
    grp <- rep(c('treatment', 'placebo'), each = 3)

    res <- da_sensitivity(
      x, 'da_ttest', grp, pseudocount = c(0.01, 0.1, 0.5, 1, 5),
      zeros = TRUE, cpus = 1 )
    plot(res)
#> Plotting with plot_heatmap(). Also available for this object: plot_curve().

    plot_curve(res)
```
