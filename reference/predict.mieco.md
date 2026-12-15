# Predict from a mieco Model

Predictions from a model fitted by
[`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md),
[`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md),
[`coda_lasso_pairwise()`](https://cmmr.github.io/mieco/reference/coda_lasso.md),
[`elastic_net()`](https://cmmr.github.io/mieco/reference/elastic_net.md),
[`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md) or
[`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md). Each
model's page describes its arguments and what it returns.

## Usage

``` r
# S3 method for class 'mieco'
predict(object, ...)
```

## Arguments

- object:

  A fitted model (see
  [mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md)).

- ...:

  The model's arguments, such as `newdata`.

## Value

The predictions, as the model's page describes.
