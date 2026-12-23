# Splitting an Analysis by a Column

With `split`, a function runs its analysis once within each level of a
column of the sample metadata (each body site, each sex, each time
point), on that level's samples alone, and returns the results together:
one table, with p-values adjusted over all the levels, and plots with a
panel per level. `split_level()` takes one level's result back out.

## Usage

``` r
split_level(x, level)
```

## Arguments

- x:

  A result made with `split`.

- level:

  The level: its name (a value of the split column), or its number, in
  the order of `as.data.frame(x, part = "levels")`. A number that is a
  level's name (day `7`) is read as the name.

## Value

`split_level()`: the level's own result, as the function returns it
without `split`, for this level's samples: its p-values are adjusted
within the level only, if at all. An error for a level that couldn't be
tested, with the reason.

## Details

The functions that take `split`:
[`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md)
and each of its tests
([`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
[`alpha_ttest()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
[`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
[`alpha_cor()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
[`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md) and
[`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md)).
[`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md)'s
entries say so for a program (`split`).

Of ordinations:
[`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md),
[`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md) and
each of their methods (see "Splitting an ordination"). Of plots of a
count table:
[`plot_composition()`](https://cmmr.github.io/mieco/reference/plot_composition.md).

## Splitting

`split = "Body Site"` runs the function within each level of that
column, as if it were called on each level's samples alone, and combines
what it returns:

- **One result, of the same kind.** Every table has the split column
  first, a factor in the order of the levels (a factor's own, else
  sorted), and a column `reason` last. `split_level()` gives one level's
  ordinary result.

- **P-values are adjusted over all the levels** (`split_adjust = "all"`,
  by `p_adjust`): `p_adjusted` corrects for every level tested, within
  each metric (and model term). Where a pairwise test compares several
  pairs, over every pair of every level. With `split_adjust = "level"`,
  each level is adjusted alone. `p_value` is never adjusted.

- **A level that can't be tested** (one group only, too few samples) is
  a row of `NA`s, with the `reason`, and doesn't count in the
  adjustment.

- **Plots** draw a panel per level, or one figure with the levels inside
  it. A plot that can do neither is an error that names those that can.

**`split` is not `strata`.** `strata` belongs to one test of all the
samples, which compares only samples of the same block (a subject, a
study): one p-value, for "does the effect hold, given that the blocks
differ?". `split` makes a separate analysis in each level: a p-value per
level, for "what is the effect in each level?". Both can be given, for
different columns.

**Separate tests don't compare the levels.** An effect that is
significant in the gut and not in the mouth is not evidence that the two
sites differ: the difference between significant and not significant may
itself be far from significant. To ask whether the effect differs
between levels, fit one model with the interaction, such as
`alpha_lm(x, ~ diet * site, data)`.
[`print()`](https://rdrr.io/r/base/print.html) ends with that call, in
your columns' names. See mieco_split for an example.

## Details of the split

**Levels.** `split` takes the name of a column of `data`, or one value
per sample, as `groups` does: a factor, text, logicals, or numbers with
few different values (time points). Samples with a missing value in it,
or in any other variable of the call, are left out with one warning,
before the split (see
[mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md)).
It can't be a column that the call uses otherwise (`groups`, `strata`,
`subjects`, a term of the model). To split by two columns, combine them:
`split = interaction(meta$site, meta$sex)`.

**Each level's numbers** are exactly those of the same call on its
samples alone, whatever the other levels are: levels of `groups` that a
level of the split doesn't have are dropped there, and every level uses
the call's own `seed`. Levels run one after another, each with all the
threads of `cpus`; results are the same for any number.

**Adjustment.** Which tests are adjusted together: each metric's, over
all levels, apart from the other metrics; of a model, each term's; the
pairs of groups apart from the overall tests. Adjusting over the levels
keeps the chance of any false positive in the figure as low as promised;
adjusting within each level suits levels that are separate studies, each
read by itself. With `p_adjust = "none"`, nothing is adjusted.

**Warnings** that several levels give are given once, naming the levels.
When no level can be tested, that is an error, the function's own.

**The result's attributes** are those of the unsplit function that hold
for every level (its settings and its other tables, such as `pairwise`),
and:

- `split`: a list of `by` (the column's name, or `NULL` for values),
  `column` (its name in the tables: `by`, with `split_` before it when a
  table has a column of that name; `"split"` for values), `levels` (a
  data frame with a row per level: its number of samples, `n_samples`,
  whether it was `tested`, and the `reason` when not), `adjust` (`"all"`
  or `"level"`) and `p_adjust` (the method), both `NULL` for an analysis
  without p-values, `samples` (each sample's level, in the order of the
  input, `NA` for those left out), and `fn` (the function).

- `fits`: the levels' own results, named by level.

`as.data.frame(x, part = "levels")` gives the levels' table;
[`result_parts()`](https://cmmr.github.io/mieco/reference/as.data.frame.mieco.md)
lists the others.

## Splitting an ordination

`split = "Body Site"` ordinates each level of that column of `data` on
its own: the distances between the level's samples, or its part of the
count table, as if there were no others. (A feature that none of its
samples has stays in the table, as zeros.)

- **The result** is a table of every level's scores, with the split
  column first. `as.data.frame(x, part = )` gives the other tables of
  every level too: the `axes` and their share of the variance, the
  `loadings`, the constraints (`biplot`), and `fit`, which has a row per
  level (R-squared, stress, ...). `split_level()` gives one level's
  ordination.

- **The axes of different levels are not the same axes.** Each
  ordination finds the directions in which its own samples differ, and
  their signs and (for
  [`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md),
  [`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md),
  [`umap()`](https://cmmr.github.io/mieco/reference/umap.md) and the
  like) rotation are arbitrary. What can be compared is the picture: how
  well groups separate, which samples stand apart, how much the first
  axes explain. To place the samples of every level on the same axes,
  ordinate them together, without `split`, and colour them by it.

- **A level with too few samples** for the method, or whose samples
  don't differ, has the `reason` in place of scores.

- **What is fitted to it follows.**
  [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md),
  [`ord_surface()`](https://cmmr.github.io/mieco/reference/ord_surface.md)
  and
  [`ord_biplot()`](https://cmmr.github.io/mieco/reference/ord_biplot.md)
  of a split ordination fit each level's variables or features to that
  level's axes, and give a split result, with p-values adjusted over the
  levels.

- **The plot**
  ([`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md))
  is a panel per level, with axes of its own, one colour per group in
  all, and one legend. `ellipses`, `hulls`, `spiders` and biplot arrows
  are each level's, and
  [`plot_envfit()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  and
  [`plot_contour()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  with `add = TRUE` draw over the panels.

## Plots

A split result's plots are those of the ordinary result, in one figure
with one title, legend and caption:

- [`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  and
  [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  draw a panel per level, titled with it. Panels share their axes, so
  that they can be compared: every panel keeps a place for every group.
  A level that couldn't be tested has a panel too, with the reason.

- [`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  draws one forest, with the pairs of each level under its name.

- [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  of an ordination,
  [`plot_envfit()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  and
  [`plot_contour()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  draw a panel per level, each with axes of its own. The functions'
  other plot,
  [`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  is for one level: it names features, by loadings on axes that differ
  between the levels.

- [`plot_composition()`](https://cmmr.github.io/mieco/reference/plot_composition.md)
  with `split` draws its bars in a panel per level.

P-values shown are the adjusted ones, over all the levels, as the
caption says. A single level is drawn as an ordinary plot.

The figure takes the whole page. Beside the plot's own arguments:

- `panels`: which levels to draw, by name or by number. `NULL` (the
  default) for all.

- `max_panels`: the most levels to draw, the first ones; the caption
  says how many are left out. Fewer are drawn where the page is too
  small for that many. Default: `12`.

- `shared_axes`: which axes the panels share: `"both"`, `"x"`, `"y"` or
  `"none"`. `NULL` (the default) for the plot's own choice, `"both"` for
  those of alpha diversity, `"none"` for those of ordinations.

## References

Gelman, A., & Stern, H. (2006). The difference between "significant" and
"not significant" is not itself statistically significant. *The American
Statistician*, 60(4), 328-331.
[doi:10.1198/000313006X152649](https://doi.org/10.1198/000313006X152649)

Nieuwenhuis, S., Forstmann, B. U., & Wagenmakers, E.-J. (2011).
Erroneous analyses of interactions in neuroscience: a problem of
significance. *Nature Neuroscience*, 14(9), 1105-1107.
[doi:10.1038/nn.2886](https://doi.org/10.1038/nn.2886)

## See also

[`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    set.seed(1)
    meta <- data.frame(
      site = rep(c('gut', 'oral', 'skin'), each = 24),
      diet = rep(c('high', 'low'), 36) )
    shannon <- rnorm(72, 3, 0.4) + ifelse(meta$site == 'gut' & meta$diet == 'high', 0.6, 0)

    # Does diet matter, in each body site?
    res <- alpha_wilcoxon(shannon, 'diet', meta, split = 'site')
    res
#> # A data.frame: 3 × 14
#> # Wilcoxon Rank-Sum Test
#> # Split by site: 3 levels
#>   site  metric  group1 group2    n1    n2     w   auc median_diff location_shift
#>   <fct> <chr>   <chr>  <chr>  <int> <int> <dbl> <dbl>       <dbl>          <dbl>
#> 1 gut   shannon high   low       12    12   134 0.931      0.649          0.672
#> 2 oral  shannon high   low       12    12    76 0.528      0.0648         0.0365
#> 3 skin  shannon high   low       12    12    79 0.549      0.15           0.106
#> # … 4 more columns: ci_lower <dbl>, ci_upper <dbl>, p_value <dbl>,
#> #   p_adjusted <dbl>
#> # Attributes: method, n_samples, conf_level, p_adjust, split, fits
#> 
#> # P-values adjusted by Holm's method over the 3 levels.
#> # These tests don't say whether the effect differs between the levels of site.
#> #   For that, test the interaction: alpha_lm(x, ~ diet * site, data).
    plot_box(res)


    # One body site's result.
    split_level(res, 'gut')
#> # A data.frame: 1 × 12
#> # Wilcoxon Rank-Sum Test
#>   metric  group1 group2    n1    n2     w   auc median_diff location_shift
#>   <chr>   <chr>  <chr>  <int> <int> <dbl> <dbl>       <dbl>          <dbl>
#> 1 shannon high   low       12    12   134 0.931       0.649          0.672
#> # … 3 more columns: ci_lower <dbl>, ci_upper <dbl>, p_value <dbl>
#> # Attributes: method, n_samples, contrast, conf_level, values

    # Does the effect of diet differ between the sites? One model, with the
    # interaction: its row `diet:site`.
    alpha_lm(shannon, ~ diet * site, meta)
#> # A data.frame: 1 × 8
#> # Linear Model: F-tests of each term (marginal)
#>   metric  term         df sum_sq mean_sq     f den_df p_value
#>   <chr>   <chr>     <int>  <dbl>   <dbl> <dbl>  <dbl>   <dbl>
#> 1 shannon diet:site     2   1.92   0.961  6.78     66 0.00209
#> # Attributes: method, n_samples, formula, by, conf_level, r_squared,
#> #   adj_r_squared, log_lik, n_params, aic, bic, values

    # Every pair of groups of every site is one family of tests.
    meta$dose <- rep(c('none', 'some', 'much'), 24)
    res <- alpha_kruskal(shannon, 'dose', meta, pairwise = TRUE, split = 'site')
    as.data.frame(res, part = 'pairwise')
#>   site  metric group1 group2 n1 n2 mean_rank1 mean_rank2           z   p_value
#> 1  gut shannon   much   none  8  8     12.500     12.750 -0.07071068 0.9436280
#> 2  gut shannon   much   some  8  8     12.500     12.250  0.07071068 0.9436280
#> 3  gut shannon   none   some  8  8     12.750     12.250  0.14142136 0.8875371
#> 4 oral shannon   much   none  8  8     13.250     13.625 -0.10606602 0.9155300
#> 5 oral shannon   much   some  8  8     13.250     10.625  0.74246212 0.4578074
#> 6 oral shannon   none   some  8  8     13.625     10.625  0.84852814 0.3961439
#> 7 skin shannon   much   none  8  8     10.000     12.125 -0.60104076 0.5478128
#> 8 skin shannon   much   some  8  8     10.000     15.375 -1.52027958 0.1284407
#> 9 skin shannon   none   some  8  8     12.125     15.375 -0.91923882 0.3579707
#>   p_adjusted reason
#> 1          1   <NA>
#> 2          1   <NA>
#> 3          1   <NA>
#> 4          1   <NA>
#> 5          1   <NA>
#> 6          1   <NA>
#> 7          1   <NA>
#> 8          1   <NA>
#> 9          1   <NA>
    plot_forest(res)


    # An ordination of each site's samples, in panels.
    counts <- matrix(rpois(72 * 10, 20), 72)
    counts[meta$diet == 'high', 1:3] <- 2 * counts[meta$diet == 'high', 1:3]
    ord <- pcoa(bray(counts), data = meta, split = 'site')
    plot_scatter(ord, 'diet', meta, ellipses = 'data')

    as.data.frame(ord, part = 'axes')
#>   site  axis eigenvalue proportion reason
#> 1  gut PCoA1 0.20350920  0.5428213   <NA>
#> 2  gut PCoA2 0.05808141  0.1549209   <NA>
#> 3  gut PCoA3 0.04120182  0.1098979   <NA>
#> 4 oral PCoA1 0.14931667  0.4548649   <NA>
#> 5 oral PCoA2 0.04192761  0.1277245   <NA>
#> 6 oral PCoA3 0.03718001  0.1132618   <NA>
#> 7 skin PCoA1 0.20780124  0.4925651   <NA>
#> 8 skin PCoA2 0.06853562  0.1624545   <NA>
#> 9 skin PCoA3 0.05471513  0.1296949   <NA>
```
