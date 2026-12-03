# Plot an Alpha Diversity Test

Plots one metric of an
[`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md)
result: by default, boxplots of the metric's values in each group with
brackets between the groups compared, labelled by their p-values; or the
compared pairs' effects with their confidence intervals; or, for a
numeric variable, the values against it. Nothing is recomputed: the plot
is made from the result, which keeps the values it tested (its `values`
attribute).

## Usage

``` r
# S3 method for class 'mieco_alpha_wilcoxon'
plot(x, metric = NULL, type = NULL, ...)

# S3 method for class 'mieco_alpha_ttest'
plot(x, metric = NULL, type = NULL, ...)

# S3 method for class 'mieco_alpha_kruskal'
plot(x, metric = NULL, type = NULL, ...)

# S3 method for class 'mieco_alpha_lm'
plot(x, metric = NULL, type = NULL, ...)

# S3 method for class 'mieco_alpha_cor'
plot(x, metric = NULL, type = NULL, ...)
```

## Arguments

- x:

  A result of
  [`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  [`alpha_ttest()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  [`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  [`alpha_cor()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  or
  [`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md).

- metric:

  Which metric to plot: a column name of the tested `x`, or its number.
  Default: the first.

- type:

  What to draw: `"box"` for boxplots of the values by group, with each
  sample a point and brackets between the pairs compared; `"forest"` for
  each compared pair's effect and interval (two-group tests, and the
  `pairwise = TRUE` results of
  [`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  and
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md));
  or `"scatter"` for the values against a numeric variable
  ([`alpha_cor()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  and
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  whose term of interest is numeric). Default: `"scatter"` for a numeric
  variable, `"box"` otherwise.

- ...:

  Passed on to
  [`graphics::boxplot()`](https://rdrr.io/r/graphics/boxplot.html)
  (`"box"`) or
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html)
  (`"forest"`, `"scatter"`), such as `main`, `sub`, `xlab`, `ylab`,
  `col` or `ylim`; they replace the defaults made from `x`. `sub` is the
  subtitle, under the title; `caption` adds a note under the plot.

## Value

`x`, invisibly.

## Details

The title is the test's name, " of ", and the metric: its display name
when it is an id of
[`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md)
("Kruskal-Wallis Test of Shannon Diversity Index"), else its label as
given. One metric is plotted at a time.

- `"box"`: a box per group. The brackets join the pairs that were
  compared, labelled with their p-values (adjusted, when the result has
  `p_adjusted`): the two groups of a two-group test, or every pair of a
  pairwise result. With more than 10 pairs, only those with a p-value of
  0.05 or less are drawn. Brackets that don't overlap share a level;
  when the levels need more than 60% of the plot's height, only the
  pairs with a p-value of 0.05 or less are drawn, and the caption says
  so. The groups' names are drawn level, wrapped onto two lines, or
  turned 45 or 90 degrees, whichever fits first.
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)'s
  pairs at chosen days (`at`) or of slopes (`trend`) aren't differences
  between the boxes, and have no brackets: see them with `"forest"`. The
  subtitle, under the title, gives the overall test, for
  [`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  (\\H\\ and its p-value) and
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  (the term of interest's F-test, by `'terms'` or `'margin'`; the joint
  F-test, by `'joint'`).

- `"forest"`: a row per pair, `"a - b"`: the Hodges-Lehmann estimate
  ([`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)),
  the difference in means
  ([`alpha_ttest()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)),
  the difference in model means or slopes
  ([`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  labelled `"a - b (day 7)"` at the values `at` sets), each with its
  interval; or Dunn's \\z\\
  ([`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)).
  Pairs with a p-value (adjusted, when it is) of 0.05 or less are
  filled.

- `"scatter"`: each sample's value against the variable, with the
  correlation and its p-value in the subtitle
  ([`alpha_cor()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)).

## Examples

``` r
    set.seed(1)
    counts <- matrix(rpois(24 * 30, 3), 24, 30)
    counts[17:24, 1:8] <- 0
    grp  <- rep(c('A', 'B', 'C'), each = 8)
    adiv <- sapply(c('shannon', 'observed'), alpha_div, counts = counts)

    res <- alpha_kruskal(adiv, grp, pairwise = TRUE)
    plot(res)

    plot(res, metric = 'observed', type = 'forest')


    res <- alpha_wilcoxon(adiv, grp, contrast = c('A', 'C'))
    plot(res, metric = 2)


    plot(alpha_cor(adiv, rep(1:8, 3)))

```
