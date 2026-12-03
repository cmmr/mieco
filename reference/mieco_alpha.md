# Alpha Diversity Values

[`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md) and
the metric functions
([`shannon()`](https://cmmr.github.io/mieco/reference/shannon.md),
[`observed()`](https://cmmr.github.io/mieco/reference/observed.md),
[`faith()`](https://cmmr.github.io/mieco/reference/faith.md), ...)
return one value per sample: a numeric vector, named by sample, that is
a mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)) of kind
`alpha` (see
[mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md)).
Being a result only carries the metric's name, so that the tests and
plots made from the values can name it: a test of
`adiv <- shannon(counts)` is titled "Kruskal-Wallis Test of Shannon
Diversity Index", and its `metric` column is `"shannon"`, whatever the
variable holding the values is called.

## Details

The values print as a plain named vector, and work wherever a numeric
vector does. They keep the metric's name only while they are the
metric's values: arithmetic (`adiv * 2`, `log(adiv)`), comparisons
(`adiv > 2`), subsetting (`adiv[1:5]`),
[`c()`](https://rdrr.io/r/base/c.html) and
[`as.numeric()`](https://rdrr.io/r/base/numeric.html) give a plain
vector. To test a subset and keep the name, subset the counts, or the
samples through the test's `data`. A data frame or matrix of values
names its metrics by its column names, as
`sapply(c("shannon", "observed"), alpha_div, counts = counts)` does.

**Attributes:** `method`, the metric's ID (as in
[`list_metrics()`](https://cmmr.github.io/mieco/reference/metrics.md)),
and `.mieco` (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)), whose `title`
is the metric's name (with its order `q` for
[`hill()`](https://cmmr.github.io/mieco/reference/hill.md),
[`renyi()`](https://cmmr.github.io/mieco/reference/renyi.md),
[`tsallis()`](https://cmmr.github.io/mieco/reference/tsallis.md) and
[`hill_phylo()`](https://cmmr.github.io/mieco/reference/hill_phylo.md)).
The values have no plot of their own: test them with
[`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md),
whose results do (see
[alpha_test_plots](https://cmmr.github.io/mieco/reference/alpha_test_plots.md)).

## Examples

``` r
    adiv <- shannon(ex_counts)
    adiv
#>     Saliva       Gums       Nose      Stool 
#> 0.74119910 0.36684449 1.14222899 0.04824952 
    attr(adiv, 'method')
#> [1] "shannon"
    attr(adiv, '.mieco')$title
#> [1] "Shannon Diversity Index"
    is_mieco(adiv, 'alpha')
#> [1] TRUE

    # Arithmetic gives a plain vector.
    exp(adiv)
#>   Saliva     Gums     Nose    Stool 
#> 2.098450 1.443173 3.133746 1.049432 
```
