# Plots of Alpha Diversity Tests

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of an
[`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md)
result
([`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
[`alpha_ttest()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
[`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
[`alpha_cor()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md))
draws one metric with
[`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
or
[`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
those that apply to the result, as `attr(x, ".mieco")$plots` lists them
(for the first metric), the default first.
[`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(boxplots of the metric's values in each group, with brackets between
the groups compared, labelled by their p-values) is the default for a
categorical variable, and
[`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(the values against the variable) for a numeric one;
[`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(the compared pairs' effects with their confidence intervals) is there
when the result has pairs with effects. Nothing is recomputed: the plot
is made from the result, which keeps the values it tested (its `values`
attribute).

## Value

`x`, invisibly.

## Details

The title is the test's name, " of ", and the metric: its display name
when it is an id of
[`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md)
("Kruskal-Wallis Test of Shannon Diversity Index"), else its label as
given. One metric is plotted at a time.

- [`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  a box per group. The brackets join the pairs that were compared,
  labelled with their p-values (adjusted, when the result has
  `p_adjusted`): the two groups of a two-group test, or every pair of a
  pairwise result, those with a p-value of `p_max` (0.05) or less.
  Brackets that don't overlap share a level; when the levels need more
  than 60% of the plot's height, only the pairs with a p-value of 0.05
  or less are drawn, and the caption says so. The groups' names are
  drawn level, wrapped onto two lines, or turned 45 or 90 degrees,
  whichever fits first.
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)'s
  pairs at chosen days (`at`) or of slopes (`trend`) aren't differences
  between the boxes, and have no brackets: see them with
  [`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md).
  The subtitle, under the title, gives the overall test, for
  [`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  (\\H\\ and its p-value) and
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  (the term of interest's F-test, by `'terms'` or `'margin'`; the joint
  F-test, by `'joint'`). For a categorical variable.

- [`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  a row per pair, `"a - b"`: the Hodges-Lehmann estimate
  ([`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)),
  the difference in means
  ([`alpha_ttest()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)),
  the difference in model means or slopes
  ([`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  labelled `"a - b (day 7)"` at the values `at` sets), each with its
  interval; or Dunn's \\z\\
  ([`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)).
  Pairs with a p-value (adjusted, when it is) of 0.05 or less are
  filled. For two-group tests, and the `pairwise = TRUE` results of
  [`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  and
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md).

- [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  each sample's value against the variable, with the correlation and its
  p-value in the subtitle
  ([`alpha_cor()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)).
  For
  [`alpha_cor()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  and
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  whose term of interest is numeric.

For a result made with `split`,
[`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
and
[`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
draw a panel per level, and
[`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
one forest with the pairs of each level under its name; their further
arguments (`panels`, `max_panels`, `shared_axes`) are at
[mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md).

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `metric`: which metric to plot, for a result of several (a test of a
  table of alpha diversities, such as
  [`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md)'s
  of several metrics): a column name of the tested `x`, or its number. A
  result of one metric has nothing to choose. Default: the first.

- `p_max`:
  [`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  only: the largest p-value (adjusted, when the result has `p_adjusted`)
  that a pair's bracket is drawn for; the caption says when pairs are
  left out. `1` draws every pair compared. Default: `0.05`.

- `letters`:
  [`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  only: `TRUE` draws each box's compact letter display
  ([`pairwise_letters()`](https://cmmr.github.io/mieco/reference/pairwise_letters.md)
  at level `p_max`) above it, instead of the brackets: boxes that share
  no letter differ. Default: `FALSE`.

- `...`: passed on to
  [`graphics::boxplot()`](https://rdrr.io/r/graphics/boxplot.html)
  ([`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md))
  or
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html)
  ([`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)),
  such as `main`, `sub`, `xlab`, `ylab`, `col` or `ylim`; they replace
  the defaults made from `x`. `sub` is the subtitle, under the title;
  `caption` adds a note under the plot.

## See also

[`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md)

## Examples

``` r
    set.seed(1)
    counts <- matrix(rpois(24 * 30, 3), 24, 30)
    counts[17:24, 1:8] <- 0
    grp  <- rep(c('A', 'B', 'C'), each = 8)
    adiv <- sapply(c('shannon', 'observed'), alpha_div, counts = counts)

    res <- alpha_kruskal(adiv, grp, pairwise = TRUE)
    attr(res, '.mieco')$plots
#> [1] "box"    "forest"
    plot(res)
#> Plotting with plot_box(). Also available for this object: plot_forest().

    plot(res, metric = 'observed', type = 'forest')

    plot_forest(res, metric = 'observed')

    res <- alpha_wilcoxon(adiv, grp, contrast = c('A', 'C'))
    plot(res, metric = 2)
#> Plotting with plot_box(). Also available for this object: plot_forest().


    plot(alpha_cor(adiv, rep(1:8, 3)))

```
