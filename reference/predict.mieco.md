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

  The model's arguments, such as `counts`, the new samples' table.

## Value

The predictions, as the model's page describes.

## On the command line

`mieco predict --model fit.moxi --counts new.tsv` (see
[`mieco_cli()`](https://cmmr.github.io/mieco/reference/mieco_cli.md))
writes a table with a row per new sample: its name, as `sample`, and
what is `predicted`, or a column per class, component or block. For the
`"scores"` and `"dummy"` of
[`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md) it has a
row per block and sample. The other arguments are flags, those of the
model's kind: `mieco predict --help` lists them, and
`mieco_schema("predict")` describes them (`kinds`).

- `model`: The fitted model, the result file that `--result` or
  [`write_result()`](https://cmmr.github.io/mieco/reference/write_result.md)
  wrote.

- `counts`: The new samples' table, with the features that the model was
  fitted to, matched by name; for a model of
  [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md), a
  table for each block, by the block's name, as in
  `taxa=new.tsv genes=genes.tsv`.

Unlike in R, where the new samples' `data` (or `given`) has a row per
sample in the order of `counts`, the command finds each sample's row by
its name. Without `data`, it takes the metadata of the moxi or BIOM file
of `counts`.
