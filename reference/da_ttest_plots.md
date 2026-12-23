# Plots of Per-feature Test Results

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md) or
[`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
result draws
[`plot_volcano()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
by default;
[`plot_effect()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot_ma()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
and
[`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
are also available. A
[`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
result has
[`plot_volcano()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot_ma()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) and
[`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md).
Each feature is a point (or a row), with the features declared
differentially abundant (`reject = TRUE`) highlighted and the most
significant of them named:

## Value

`x`, invisibly.

## Details

- [`plot_volcano()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the effect against the adjusted p-value.

- [`plot_effect()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  ([`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)):
  the effect against the within-group standard deviation (Gloor et al.
  2016; ALDEx2's `"MW"` plot).

- [`plot_ma()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the effect against the mean abundance (ALDEx2's `"MA"` plot).

- [`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  ([`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)):
  the effects and their confidence intervals of the `n_features` most
  significant features, largest at the top.

- [`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  every feature's effect, sorted (see **Rank plots**).

These are the plots of every differential abundance result (see
[`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)); each
method's page (such as
[linda_plots](https://cmmr.github.io/mieco/reference/linda_plots.md) or
[deseq2_plots](https://cmmr.github.io/mieco/reference/deseq2_plots.md))
says which of them it has, and what its effect is. A data frame with a
row per feature and the columns `feature`, `effect` and `p_value`, such
as [`da_table()`](https://cmmr.github.io/mieco/reference/da_table.md)
returns, can be drawn with
[`plot_volcano()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
and
[`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
too (titled "Differential abundance"): `p_adjusted` is then the
Benjamini-Hochberg adjustment of `p_value` and `reject` is
`p_adjusted <= 0.05`, unless the data frame has those columns.

The effect is the difference in medians
([`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)),
in means
([`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)),
or the coefficient
([`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)), in
the units of the result's `norm`: a log fold change for `'clr'`,
`'rclr'` and `'log'` (natural logs, from the `log_base` attribute), a
difference in proportions for `'percent'`.

- **Volcano plot.** The y axis is \\-\log\_{10}\\ of `p_adjusted` (an
  adjusted p-value of 0 is drawn at the smallest positive double), with
  a dashed line at `alpha`.

- **Effect plot.** The x axis is the within-group dispersion:
  [`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)'s
  `pooled_sd`, or
  [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)'s
  `resid_sd` attribute (the residual standard deviation, which for a
  model of one two-level factor is the pooled within-group standard
  deviation). The dashed lines are \\y = \pm x\\: features beyond them
  differ between the groups by more than they vary within them. For
  [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  only a covariate whose design column is 0 or 1 (a factor's level
  against its reference) has one; use
  [`plot_ma()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  or
  [`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  for others.

- **MA plot.** The x axis is the feature's mean transformed abundance:
  the `mean` column
  ([`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  [`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md))
  or attribute
  ([`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)).

- **Forest plot.** Points at the effects, bars over their confidence
  intervals (`ci_lower`, `ci_upper`, at the result's `conf_level`, not
  adjusted for testing many features). An interval more than 20 times as
  wide as the median one shown, from a fit that says next to nothing of
  its feature, would squash the rest: the axis is fitted to the others,
  the interval is cut off at its ends with arrows, and the caption names
  the feature. `xlim` sets the axis by hand.

The F-tests of
[`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md) (`by`
other than `"onedf"`) have no coefficient, direction or interval: they
have the volcano and MA plots only, with the F statistic as the effect
(it is never negative); its likelihood-ratio tests of the random effects
(`by = "random"`), with the likelihood ratio. The plots draw a
[`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
result's main table; its model means and pairs (`pairwise = TRUE`,
attributes `means` and `pairwise`) are not drawn
([`pairwise_letters()`](https://cmmr.github.io/mieco/reference/pairwise_letters.md)
summarizes the pairs per feature).

Features whose values are `NaN` are left out. The subtitle names the
comparison and counts the features rejected; the forest plot's caption
says what its bars are, and how many features it shows.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `covariate`: For
  [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md):
  which covariate's coefficients to plot, as named in the result's
  `covariate` column (such as `"statusmoderate"` or `"age"`). Defaults
  to the first column of the term of interest (the `term` attribute), or
  else to the first covariate that isn't the intercept. For its F-tests
  (`by` other than `"onedf"`), the term, as named in the `term` column;
  defaults to the term of interest, or else to the first term. For a
  data frame from
  [`da_table()`](https://cmmr.github.io/mieco/reference/da_table.md)
  with more than one covariate: one of them (default: the first).

- `labels`: How many of the differentially abundant features to name (in
  the volcano, effect and MA plots), those with the smallest adjusted
  p-values. In the rank plot, the highlighted features with the largest
  effects. Default `10` (`3` in each panel of a result made with
  `split`, see
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md));
  `0` for none.

- `n_features`: For
  [`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  how many features to show, those with the smallest adjusted p-values
  (ties in the table's order). Default `30`; `Inf` for all.

- `numerator`, `denominator`: For
  [`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the features to highlight as the numerator (red) and denominator
  (blue) of a log ratio, such as those that
  [`log_ratio_features()`](https://cmmr.github.io/mieco/reference/log_ratio_features.md)
  picks: their names, their indices among the result's features, or a
  logical vector with one value per feature, as for
  [`log_ratio()`](https://cmmr.github.io/mieco/reference/log_ratio.md).
  They must not overlap.

- `...`: Passed on to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `sub`, `xlab`, `xlim` or `cex`.

## Rank plots

A rank plot
([`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md))
draws every feature as a bar from 0 to its effect, sorted from the
smallest at the left to the largest at the right (ties in the result's
order), as Qurro's rank plot does (Fedarko et al. 2020,
[doi:10.1093/nargab/lqaa023](https://doi.org/10.1093/nargab/lqaa023) ).
With relative abundances, every feature's effect is known only up to a
shift shared by all of them, the unknown change in the total (Morton et
al. 2019,
[doi:10.1038/s41467-019-10656-5](https://doi.org/10.1038/s41467-019-10656-5)
): the ranking is what the data show, and the log ratio of features from
its two ends can be read without knowing the total. Pick them with
[`log_ratio_features()`](https://cmmr.github.io/mieco/reference/log_ratio_features.md),
show where they sit with `numerator` and `denominator`, and plot their
log ratio sample by sample with
[`plot_log_ratio()`](https://cmmr.github.io/mieco/reference/mieco_plots.md).

Without `numerator` or `denominator`, the differentially abundant
features (`reject = TRUE`) are drawn dark and the others light; with
them, the numerator's bars are red and the denominator's blue, with a
legend. The `labels` highlighted features with the largest effects are
named. Features with no estimate (`NaN`) are left out and counted in the
caption; for a model result, the bars are `covariate`'s effects.

## References

Gloor, G. B., Macklaim, J. M., & Fernandes, A. D. (2016). Displaying
variation in large datasets: plotting a visual summary of effect sizes.
*Journal of Computational and Graphical Statistics*, 25, 971-979.
[doi:10.1080/10618600.2015.1131161](https://doi.org/10.1080/10618600.2015.1131161)

## See also

[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot.mieco()`](https://cmmr.github.io/mieco/reference/plot.mieco.md)

## Examples

``` r
    x   <- ex_counts + 1
    grp <- c('oral', 'oral', 'other', 'other')
    res <- da_ttest(x, grp)
    plot(res)
#> Plotting with plot_volcano(). Also available for this object: plot_effect(), plot_ma(), plot_forest(), plot_rank().

    plot(res, 'effect')

    plot_forest(res, n_features = 10)

    plot(da_lm(x, groups = grp), type = 'ma')

    plot_rank(res, numerator = 'Staphylococcus', denominator = 'Bacteroides')


    # Any table with a row per feature.
    plot_volcano(da_table(res))
```
