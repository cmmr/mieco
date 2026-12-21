# Plots of a Compositional Lasso or Elastic Net

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md),
[`coda_lasso_pairwise()`](https://cmmr.github.io/mieco/reference/coda_lasso.md)
or
[`elastic_net()`](https://cmmr.github.io/mieco/reference/elastic_net.md)
result draws
[`plot_signature()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
coda4microbiome's two standard figures side by side, the selected
features' coefficients as bars (positive, the numerator of a log
contrast, in red; negative, its denominator, in blue), and the signature
score (the linear predictor) by outcome: a box per class for binomial
`y`, against the observed value for gaussian `y`.
[`plot_path()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
draws the coefficients along the \\\lambda\\ path (for a fit with more
than one \\\lambda\\), and
[`plot_cv()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) the
cross-validated error with its standard errors (for a cross-validated
fit); both mark the chosen \\\lambda\\.
[`plot_pr()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
draws the precision-recall curve of the cross-validated linear
predictors (binomial, cross-validated), as steps (the average precision
is the area under them), with the prevalence of the second class (a
random classifier's precision) dashed; the subtitle gives the average
precision of the pooled predictions and the folds' mean and standard
error (`cv_auprc`).

## Value

`x`, invisibly.

## Details

coda4microbiome rescales the coefficients to \\\sum\|\beta\| = 2\\
before drawing them; that changes neither their signs nor their order.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `n_features`: the most features to show in the signature's bars (the
  largest \\\|\beta\|\\). Default: `30`.

- `...`: passed to the plotting functions (`main`, `xlab`, `col`, ...).

## See also

[`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md),
[`elastic_net()`](https://cmmr.github.io/mieco/reference/elastic_net.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    set.seed(1)
    counts <- matrix(rpois(240, 50), 30, 8, dimnames = list(NULL, LETTERS[1:8]))
    y      <- log(counts[, 'A'] / counts[, 'B']) + rnorm(30, sd = 0.1)
    fit    <- coda_lasso(counts, y, n_folds = 5, cpus = 1)
#> family = gaussian: `y` is numeric.
#> lambda_min_ratio = 1e-04: 30 samples, at least 8 coefficients.
    plot(fit)
#> Plotting with plot_signature(). Also available for this object: plot_path(), plot_cv().

    plot(fit, type = 'path')

    plot_cv(fit)


    # Two classes: the precision-recall curve.
    group <- ifelse(counts[, 'A'] > counts[, 'B'], 'high', 'low')
    plot_pr(coda_lasso(counts, group, n_folds = 5, cpus = 1))
#> family = binomial: `y` has two classes.
#> lambda_min_ratio = 1e-04: 30 samples, at least 8 coefficients.
```
