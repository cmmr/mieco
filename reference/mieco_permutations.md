# How Permutations Are Counted

Every permutation test in mieco counts the observed arrangement of the
samples as one of its `permutations`. The default,
`permutations = 1000`, compares the observed statistic with 999 random
permutations, so a p-value is a whole number of thousandths, from 0.001
to 1.

## Details

**The rule**

- `permutations = N` runs `N - 1` random permutations. The p-value is
  \\(1 + k) / N\\, where \\k\\ is the number of random permutations
  whose statistic is at least as extreme as the observed one. The
  observed arrangement is the 1 in the numerator: it is one of the
  arrangements that could have occurred, which is also why a permutation
  p-value is never 0 (Phipson & Smyth 2010).

- `permutations = 0` runs no test, where a function allows it: p-values
  are `NA`.

- `permutations = 1` is an error: it leaves no random permutations.

- A result's `n_perm` is \\N\\, the number its p-values divide by.

- A `permutations` matrix (one permutation of `1:n` per row, as from
  `permute::shuffleSet()`) lists the random permutations only. The
  observed arrangement is counted on top, so `n_perm` is one more than
  the matrix's rows.

**Other packages count differently.** vegan, scikit-bio and most others
count only the random permutations, so their `permutations = 999` is
mieco's `permutations = 1000`. `ecodist::MRM()`'s `nperm` counts as
mieco does.

**Which functions.**
[`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md),
[`permdisp()`](https://cmmr.github.io/mieco/reference/permdisp.md),
[`anosim()`](https://cmmr.github.io/mieco/reference/anosim.md),
[`mrpp()`](https://cmmr.github.io/mieco/reference/mrpp.md),
[`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md),
[`mantel_partial()`](https://cmmr.github.io/mieco/reference/mantel_partial.md),
[`mantel_correlogram()`](https://cmmr.github.io/mieco/reference/mantel_correlogram.md),
[`mantel_regression()`](https://cmmr.github.io/mieco/reference/mantel_regression.md),
[`mirkat()`](https://cmmr.github.io/mieco/reference/mirkat.md),
[`moran_i()`](https://cmmr.github.io/mieco/reference/moran_i.md),
[`procrustes_test()`](https://cmmr.github.io/mieco/reference/procrustes_test.md),
[`capda()`](https://cmmr.github.io/mieco/reference/capda.md),
[`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md),
[`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md),
[`principal_response_curves()`](https://cmmr.github.io/mieco/reference/principal_response_curves.md),
[`simper()`](https://cmmr.github.io/mieco/reference/simper.md),
[`indicator_species()`](https://cmmr.github.io/mieco/reference/indicator_species.md),
[`permanova_power()`](https://cmmr.github.io/mieco/reference/permanova_power.md),
[`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md),
[`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md),
[`secom_dcor()`](https://cmmr.github.io/mieco/reference/secom_pearson.md)
and
[`assoc_network_compare()`](https://cmmr.github.io/mieco/reference/assoc_network_compare.md),
and so
[`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md) and
the other wrappers that run them.

**Where `permutations` means something else.**
[`cca()`](https://cmmr.github.io/mieco/reference/cca.md) and
[`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md) average
\\R^2\\ over random permutations for the adjusted \\R^2\\, and
[`species_accumulation()`](https://cmmr.github.io/mieco/reference/species_accumulation.md)
and
[`species_pool_accumulation()`](https://cmmr.github.io/mieco/reference/species_pool.md)
average over random orders of the samples. None of these is a test with
an observed arrangement, so their `permutations` is the number of random
ones. Tests against null models
([`nodf_test()`](https://cmmr.github.io/mieco/reference/nodf_test.md),
[`mpd_ses()`](https://cmmr.github.io/mieco/reference/mpd_ses.md),
[`beta_nti()`](https://cmmr.github.io/mieco/reference/beta_nti.md) and
the like) take the number of null tables as `n_draws`.

## References

Phipson, B., & Smyth, G. K. (2010). Permutation p-values should never be
zero: calculating exact p-values when permutations are randomly drawn.
*Statistical Applications in Genetics and Molecular Biology*, 9(1),
Article 39.
[doi:10.2202/1544-6115.1585](https://doi.org/10.2202/1544-6115.1585)

## See also

[`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md),
[mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md)

## Examples

``` r

    dm  <- bray(iris[, 1:4])
    res <- permanova(dm, 'Species', iris)
    res$n_perm            # 1000: the observed arrangement and 999 random
#> [1] 1000
    res$p_value * 1000    # a whole number
#> [1] 1

    # 100 permutations: p-values in hundredths.
    anosim(dm, 'Species', iris, permutations = 100)$p_value
#> [1] 0.01
```
