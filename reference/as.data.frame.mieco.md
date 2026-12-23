# A Result as a Data Frame

Every mieco result can be tabled with
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html), in the
same way whatever made it, so that a program can show or save any result
without knowing its shape.

## Usage

``` r
# S3 method for class 'mieco'
as.data.frame(x, row.names = NULL, optional = FALSE, ..., part = NULL)

result_parts(x)
```

## Arguments

- x:

  A mieco result.

- row.names, optional:

  As for [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html);
  `row.names` replaces the row numbers.

- ...:

  Passed on.

- part:

  `NULL` (the default) for the result's first table, or the name of one
  of its parts (see **Parts**).

## Value

A data frame.

`result_parts()`: the names of the parts that `x` has, the default
first; `character(0)` for a result of one table.

## Details

The rules:

- What each row is about is in columns, never only in the row names:
  `sample` for one row per sample (alpha diversity, log ratios, an
  ordination's scores), `feature` for one row per feature, and `item1`
  and `item2` for one row per pair (a distance matrix, or associations
  between features). Row names are plain row numbers.

- A value column is named for what it holds: the metric's ID for alpha
  diversity and distances (`"shannon"`, `"bray"`), `"log_ratio"` or
  `"balance"`, and so on.

- A result made of several tables (a random forest's importances and its
  predictions, say) gives its first table by default, and each other
  with `part`: `as.data.frame(x, part = "predictions")`. The parts a
  function's results can have are in its
  [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md)
  entry's `returns$parts` (see **Parts**), and those a result has in
  `result_parts(x)`. A table of one row holds a result's single values
  (such as a random forest's accuracy).

- Count tables
  ([`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md),
  [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md),
  [`batch_correct()`](https://cmmr.github.io/mieco/reference/batch_correct.md)
  and the like) are the exception: they stay samples by features, with
  the samples as row names, as
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) makes
  any matrix.

- As a column of
  [`data.frame()`](https://rdrr.io/r/base/data.frame.html) or
  [`cbind()`](https://rdrr.io/r/base/cbind.html) (which call
  `as.data.frame(x, optional = TRUE)`), a result of one value per sample
  is one column with the samples as row names, as a named vector would
  be: `data.frame(shannon = shannon(counts))`.

## Parts

|  |  |
|----|----|
| Kind of result | Parts, the default first |
| tests (`test`) | `test`, `table` (with `by`), `pairwise` (with `pairwise = TRUE`), `kernels` ([`mirkat()`](https://cmmr.github.io/mieco/reference/mirkat.md): each distance matrix) |
| ordinations (`ord`) | `scores`, `axes` (eigenvalues; gradient lengths for [`dca()`](https://cmmr.github.io/mieco/reference/dca.md)), `loadings`, `biplot`, `fit` (one row: stress, R-squared, [`capda()`](https://cmmr.github.io/mieco/reference/capda.md)'s test, ..., of the methods that have them), `cv_error` ([`rpca_joint()`](https://cmmr.github.io/mieco/reference/rpca_joint.md)), `state_loadings`, `trajectories`, `feature_trajectories` ([`ctf()`](https://cmmr.github.io/mieco/reference/ctf.md)) |
| [`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md) | `nodes`, `edges`, `global` |
| [`assoc_network_compare()`](https://cmmr.github.io/mieco/reference/assoc_network_compare.md) | `nodes`, `global`, `jaccard`, `clusters`, `edges_x`, `edges_y`, `ari` |
| [`beta_partition_multi()`](https://cmmr.github.io/mieco/reference/beta_partition_multi.md) | `value`, `draws` (with `n_sites`) |
| [`hill_extrapolation()`](https://cmmr.github.io/mieco/reference/hill_extrapolation.md) | `size`, `coverage`, `asymptotic`, `info` |
| [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md) | `importance`, `predictions`, `performance`, `confusion`, `roc`, `pr` |
| [`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md) | `features`, `means`, `samples`, `predictions`, `performance` |
| [`volatility()`](https://cmmr.github.io/mieco/reference/volatility.md) | `means`, `trajectories`, `global` |
| [`principal_response_curves()`](https://cmmr.github.io/mieco/reference/principal_response_curves.md) | `coefficients`, `weights`, `axes`, `test` |
| [`splsda_tune()`](https://cmmr.github.io/mieco/reference/splsda_tune.md) | `error`, `n_features`, `error_class` |
| [`diablo_tune()`](https://cmmr.github.io/mieco/reference/diablo_tune.md) | `error`, `performance`, `n_features`, `error_class` |
| [`sourcetracker()`](https://cmmr.github.io/mieco/reference/sourcetracker.md) | `proportions`, `sd` |
| [`feast()`](https://cmmr.github.io/mieco/reference/feast.md) | `proportions`, `fit` (each sink's `n_iters`, `converged` and `log_lik`) |
| [`variation_array()`](https://cmmr.github.io/mieco/reference/variation_array.md) | `pairs`, `features` |
| [`varpart_hierarchical()`](https://cmmr.github.io/mieco/reference/varpart_hierarchical.md) | `sets`, `commonalities`, `unions` |
| [`zero_pattern()`](https://cmmr.github.io/mieco/reference/zero_pattern.md) | `samples`, `patterns`, `features` |
| [`distance_decay()`](https://cmmr.github.io/mieco/reference/distance_decay.md) | `fits`, `comparisons` (with groups), `pairs` |
| [`core_occupancy()`](https://cmmr.github.io/mieco/reference/core_occupancy.md) | `features`, `curve` |
| [`phylo_signal()`](https://cmmr.github.io/mieco/reference/phylo_signal.md) | `classes`, `optima` |
| [`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md) | `tests`, `pairwise` (with `pairwise = TRUE`) |
| [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md) | `tests`, `pairwise` (with `pairwise = TRUE`), `means` (with `pairwise`, `at` or `trend`), `random_effects` (with random slopes) |
| [`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md) | `tests` (the parametric coefficients), `smooths`, `pairwise` (with `pairwise = TRUE`), `means`, `curves` |
| [`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md) | `tests`, `means`, `constraints`, `coef` (with covariates) |
| [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md) | `tests`, `pairwise` (with `pairwise = TRUE`), `means` (with `pairwise`, `at` or `trend`) |
| [`limma()`](https://cmmr.github.io/mieco/reference/limma_voom.md), [`limma_voom()`](https://cmmr.github.io/mieco/reference/limma_voom.md), [`edger()`](https://cmmr.github.io/mieco/reference/edger.md) | `tests`, `f_test` (of all the contrasts together) |
| [`edger_lrt()`](https://cmmr.github.io/mieco/reference/edger_lrt.md) | `tests`, `lr_test` (of all the contrasts together) |
| a result made with `split` ([mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md)) | those of the same result without it, each with a column for the level (of a result that has one table, it has a name too, such as `tests`, `curves` or `features`), and `levels` |
| [`coinertia()`](https://cmmr.github.io/mieco/reference/coinertia.md) | `axes`, `x_scores`, `y_scores`, `x_loadings`, `y_loadings`, `test` (with permutations) |
| [`stochasticity_ratio()`](https://cmmr.github.io/mieco/reference/stochasticity_ratio.md) | `groups`, `pairs`, `bootstrap` and `comparisons` (with `compare`) |
| [`icamp()`](https://cmmr.github.io/mieco/reference/icamp.md) | `pairs`, `groups`, `bins`, `contributions`, `taxa` |
| [`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md) | `pairs`, `proportions` (of each process, overall and in each group) |
| [`assoc_cohesion()`](https://cmmr.github.io/mieco/reference/assoc_cohesion.md) | `samples`, `connectedness` (of each feature) |
| [`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md) | `features`, `fit` (a row per group: the migration rate, its interval, and the fit of each model) |

A part that a result doesn't have (a random forest fitted without
cross-validation has no `roc`) is an error that names those it has.

## See also

[mieco](https://cmmr.github.io/mieco/reference/mieco.md) for results,
[mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md).

## Examples

``` r
    as.data.frame(shannon(ex_counts))
#>   sample    shannon
#> 1 Saliva 0.74119910
#> 2   Gums 0.36684449
#> 3   Nose 1.14222899
#> 4  Stool 0.04824952
    head(as.data.frame(bray(ex_counts)))
#>    item1 item2      bray
#> 1 Saliva  Gums 0.5905768
#> 2 Saliva  Nose 0.9601770
#> 3 Saliva Stool 0.9916667
#> 4   Gums  Nose 0.9704797
#> 5   Gums Stool 0.9906729
#> 6   Nose Stool 0.9926199

    ord <- pcoa(bray(ex_counts))
    as.data.frame(ord)
#>   sample      PCoA1       PCoA2        PCoA3
#> 1 Saliva -0.3891250 -0.03721713  0.296748867
#> 2   Gums -0.3951099 -0.05550727 -0.293514268
#> 3   Nose  0.3179676  0.53707433 -0.006811864
#> 4  Stool  0.4662673 -0.44434993  0.003577264
    as.data.frame(ord, part = 'axes')
#>    axis eigenvalue proportion
#> 1 PCoA1  0.6260388  0.4850493
#> 2 PCoA2  0.4903619  0.3799280
#> 3 PCoA3  0.1742697  0.1350226
    result_parts(ord)
#> [1] "scores" "axes"  
```
