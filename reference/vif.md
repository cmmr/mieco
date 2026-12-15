# Variance Inflation Factors of a Constrained Ordination

How collinear the explanatory variables of an RDA, CCA or db-RDA are:
one variance inflation factor (VIF) per column of the model, as
`vegan::vif.cca()` gives them. Values above 10 (some authors use 20)
mark variables that are nearly linear combinations of the others, whose
biplot arrows and tests are then unstable; the usual remedy is to drop
the variable with the largest VIF, refit, and repeat.

## Usage

``` r
vif(ord)
```

## Arguments

- ord:

  A result of [`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
  [`cca()`](https://cmmr.github.io/mieco/reference/cca.md),
  [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md) or
  [`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md) (or
  of
  [`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md)
  or [`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md)
  with one of those methods) with at least one constraint.

## Value

A named numeric vector with one value per column of the model matrix,
conditions first, then constraints, named as
[`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)
names them: a factor gets one value per contrast (level), and an
interaction one per product column. Columns that the ordination dropped
because they were linear combinations of the ones before them are `NA`.
A mieco result of kind `vif`, titled after `ord`;
[`print()`](https://rdrr.io/r/base/print.html) names the values above 10
and the `NA`s below the values. Arithmetic gives plain values. The same
numbers are the `vif` attribute of `ord`.

## Details

**Method**

The variance inflation factor of model column \\j\\ is \\1 / (1 -
R_j^2)\\, where \\R_j^2\\ is the \\R^2\\ of the regression of that
column on all the other columns: the factor by which collinearity
inflates the variance of the column's regression coefficient. It is 1
for a column uncorrelated with the others, and it is the \\j\\th
diagonal element of the inverse of the columns' correlation matrix
(Gross 2003). For
[`cca()`](https://cmmr.github.io/mieco/reference/cca.md), the
regressions and correlations are weighted by the samples' weights (their
totals), as CCA's own regressions are; for the others they are
unweighted. The response (the counts or distances) plays no part, so the
same model gives the same VIFs from
[`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
[`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md) and
[`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md).

Conditions (`Condition()` terms) are analysed together with the
constraints, as in `vegan`: each column is regressed on all the other
columns, conditions included, and the conditions get VIFs of their own.

The ordination computes the VIFs when it is fitted, from a QR
decomposition of the weighted, centred model matrix, and keeps them in
its `vif` attribute; `vif()` returns them as a result.

**Screening the constraints**

The usual screening (see Borcard et al. 2018) drops the variable with
the largest VIF above 10, refits, and repeats until none is left above
10. A factor's levels are judged together: drop the factor, not a level.
[`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md)
is the alternative: it adds only the variables that explain variation
not yet explained, so strongly collinear ones rarely enter together.

**Matching vegan**

`vif()` gives the same values as `vegan::vif.cca()` on the same model,
with `NA` for the same aliased columns, and is an error, as there, for
an ordination without constraints.

**Same names in other packages**

`car::vif()` (for [`lm()`](https://rdrr.io/r/stats/lm.html) and other
regression fits; generalized VIFs for factors) and `usdm::vif()` (for a
data frame of predictors) share its name; whichever package was attached
last masks the others. Write `mieco::vif()` to be sure.
`vegan::vif.cca()` computes the same values under another name.

## References

Groß, J. (2003). Variance inflation factors. *R News*, 3(1), 13-15.

Borcard, D., Gillet, F., & Legendre, P. (2018). *Numerical Ecology with
R* (2nd ed.). Springer.
[doi:10.1007/978-3-319-71404-2](https://doi.org/10.1007/978-3-319-71404-2)

## See also

[`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
[`cca()`](https://cmmr.github.io/mieco/reference/cca.md),
[`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md),
[`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md),
[`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md),
[`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md)

## Examples

``` r
    # Petal area is nearly the product of petal length and width.
    counts <- round(iris[, 1:4] * 10)
    meta   <- data.frame(Petal.Area = iris$Petal.Length * iris$Petal.Width, iris)
    ord    <- rda(counts, ~ Petal.Area + Petal.Length + Petal.Width + Sepal.Width,
                  data = meta, norm = 'hellinger')
    vif(ord)
#> Variance Inflation Factors of Redundancy Analysis
#> 
#>   Petal.Area Petal.Length  Petal.Width  Sepal.Width 
#>       37.375       18.738       33.590        1.713 
#> 
#> # Above 10 (collinear): Petal.Area, Petal.Length, Petal.Width. Drop the
#> #   largest and refit.

    # Drop the variable with the largest VIF and refit, until none is
    # above 10.
    ord <- rda(counts, ~ Petal.Length + Petal.Width + Sepal.Width,
               data = meta, norm = 'hellinger')
    vif(ord)
#> Variance Inflation Factors of Redundancy Analysis
#> 
#> Petal.Length  Petal.Width  Sepal.Width 
#>       15.098       14.234        1.271 
#> 
#> # Above 10 (collinear): Petal.Length, Petal.Width. Drop the largest and refit.
    ord <- rda(counts, ~ Petal.Width + Sepal.Width, data = meta, norm = 'hellinger')
    vif(ord)
#> Variance Inflation Factors of Redundancy Analysis
#> 
#> Petal.Width Sepal.Width 
#>       1.155       1.155 
    attr(ord, 'vif')
#> Petal.Width Sepal.Width 
#>    1.154799    1.154799 

    # Conditions get VIFs too; CCA's are weighted by the sample totals.
    vif(cca(counts, ~ Petal.Width + Sepal.Width + Condition(Sepal.Length), data = meta))
#> Variance Inflation Factors of Canonical Correspondence Analysis
#> 
#> Sepal.Length  Petal.Width  Sepal.Width 
#>        2.987        3.257        1.203 
```
