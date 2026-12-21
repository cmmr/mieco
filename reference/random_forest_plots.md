# Plots of a Random Forest

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md)
result draws
[`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) of
the importances; the result lists the others it can draw:
[`plot_roc()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot_pr()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) and
[`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
of the confusion matrix for classification,
[`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
of the predictions for regression, and
[`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
of the tuning with a grid of settings. All are drawn from the result
alone:

## Value

`x`, invisibly.

## Details

- [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  horizontal bars of the `n_features` most important features, largest
  at the top. With impurity importance, the full-data forest's values,
  with whiskers of the cross-validation folds' standard deviation; with
  permutation importance, the mean over trees, with whiskers of its
  standard error (SD / sqrt(trees)).

- [`plot_roc()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the ROC curve of each class against the rest (one curve for two
  classes), and for more classes the micro and macro averages, with AUCs
  in the legend, as q2-sample-classifier draws them. Cross-validated
  (out of bag without cross-validation).

- [`plot_pr()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the precision-recall curve of each class against the rest (one curve
  for two classes), and for more classes the micro average, as steps
  (the average precision is the area under them), with average
  precisions in the legend and each class's prevalence (a random
  classifier's precision) dashed. From the same predictions as
  [`plot_roc()`](https://cmmr.github.io/mieco/reference/mieco_plots.md).

- [`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  a heatmap of the confusion matrix, each observed class's row as
  proportions (shading) and counts (written).

- [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  cross-validated (or out-of-bag) predictions against the observed
  values, with the 1:1 line.

- [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  each grid point's out-of-bag error, one line per training set.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `n_features`: for
  [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  how many features to show. Default: `20`.

- `importance`: for
  [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  `'impurity'` or `'permutation'`; `NULL` for the one the result was
  sorted by. Default: `NULL`.

- `col`: for
  [`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  the scale of the confusion matrix's shares: a gradient's name
  ([`list_gradients()`](https://cmmr.github.io/mieco/reference/list_gradients.md),
  such as `"roma"`; `"-roma"` reverses it) or colours. Default: white to
  red.

- `...`: passed on to the base plotting function (e.g. `main`, `xlab`,
  `col`).

## See also

[`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    counts <- ex_counts[rep(1:4, each = 5), ] + outer(1:20, 1:6) %% 7
    site   <- rep(rownames(ex_counts), each = 5)
    fit    <- random_forest(counts, site, n_trees = 50, cpus = 1)
#> max_features = sqrt: classification.
#> criterion = gini: classification.
#> n_folds = 5.
    plot(fit)
#> Plotting with plot_bar(). Also available for this object: plot_roc(), plot_pr(), plot_heatmap().

    plot(fit, 'roc')

    plot_pr(fit)

    plot_heatmap(fit)
```
