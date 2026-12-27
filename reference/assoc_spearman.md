# Spearman and Pearson Correlation Networks

Correlates every pair of features of one table, with a p-value for each:
the plain correlation network that most co-occurrence studies build
(often with `Hmisc::rcorr()`), ready for
[`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md)
with both a cutoff on \\\|r\|\\ and one on the adjusted p-values.

## Usage

``` r
assoc_spearman(
  counts,
  margin = 1L,
  norm = "percent",
  pseudocount = "auto",
  permutations = 0L,
  strata = NULL,
  clust = NULL,
  seed = 0L,
  cpus = n_cpus()
)

assoc_pearson(
  counts,
  margin = 1L,
  norm = "clr",
  pseudocount = "auto",
  permutations = 0L,
  strata = NULL,
  clust = NULL,
  seed = 0L,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of counts (samples \\\times\\ features), or any of
  the objects listed under **Input Types**, or any numeric table without
  `NA`s with `norm = 'none'`. Correlations are taken between the
  **features** (the columns when `margin = 1`), and need at least 2
  features and 3 samples.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- norm:

  How `counts` is transformed first: any of
  [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md)'s
  norms (`'percent'`, `'clr'`, `'log'`, `'rclr'`, `'hellinger'`, ...,
  `'none'`). Default: `'percent'` (relative abundances) for
  `assoc_spearman()`, `'clr'` for `assoc_pearson()`. See **Which
  transformation**.

- pseudocount:

  For `norm = 'clr'` or `'log'`: the value added to every count first.
  `"auto"` (the default) adds nothing when `counts` has no zeros, else
  half the smallest value above zero, to two significant digits (0.5 for
  counts), and says so (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md));
  `NULL` is the same. See **Pseudocount**.

- permutations:

  `0` (the default) for p-values from Student's \\t\\ (see
  **P-values**); a number of permutations for permutation p-values; or a
  matrix with one permutation of `1:n` per row (`n` the samples), to use
  instead of random ones.

- strata:

  Permute samples only within these groups (blocks), for designs such as
  repeated measures. With `data`, the name of one of its columns, or a
  vector with one value per row of `data`. Without `data`, a vector with
  one value per sample, matched to the samples by name when it has
  names, otherwise in the same order. Default: `NULL` (free
  permutation).

- clust:

  Whether and how to cluster the features (rows and columns) of the
  result, as for
  [`vlr()`](https://cmmr.github.io/mieco/reference/vlr.md) (see
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md)'s
  `clust`). The correlations are clustered as the dissimilarities \\1 -
  r\\. Not with a constant feature, whose correlations are `NA`: leave
  it out first.

- seed:

  An integer seed for the random permutations. The same `seed` gives the
  same results, for any number of `cpus`. Default: `0`.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A `dist` object **over the features** (the packed lower triangle, as
[`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md) returns),
labelled with the feature names, a mieco result of kind `dist` (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)), so that
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws it as a
heatmap (see
[dist_plots](https://cmmr.github.io/mieco/reference/dist_plots.md)). Its
title is `"Spearman Correlation"` or `"Pearson Correlation"` (followed
by "of" the title of `counts`, when it has one). Besides `dist`'s
`Size`, `Labels`, `Diag` and `Upper`, its attributes are:

- `method`: `"assoc_spearman"` or `"assoc_pearson"`.

- `n_samples`: the number of samples used.

- `p_value`: one two-sided p-value per pair, **parallel to the
  triangle** (same length and order: `p_value[k]` belongs to `x[k]`).
  Not adjusted for testing every pair:
  [`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md)
  and
  [`assoc_pairs()`](https://cmmr.github.io/mieco/reference/assoc_pairs.md)
  adjust them with their `p_adjust` (Benjamini-Hochberg by default), or
  see [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html).

- `n_perm`: with permutations, how many.

- `order`: with `clust`, each feature's position in the input.

The correlations are a **similarity** in a `dist` container:
[`as.matrix()`](https://rdrr.io/r/base/matrix.html) puts 0 on the
diagonal, where they are 1, and they must not be given as `dm` to an
ordination or test. For a dissimilarity, use `1 - r`.

## Details

Pearson's \\r\\ correlates the (transformed) values; Spearman's \\\rho\\
is Pearson's \\r\\ of their ranks (ties given their average rank). Both
are the values of [`stats::cor()`](https://rdrr.io/r/stats/cor.html),
and of
[`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)
with `y` the same table: `assoc_spearman(counts)` is the lower triangle
of `cross_assoc(counts, counts, y_norm = 'percent')`, exactly, computed
once per pair and stored as a `dist`, without forming the \\p \times p\\
matrices of \\r\\, \\n\\ and \\P\\ that `Hmisc::rcorr()` does. The pairs
are computed in C, in parallel over the features; sparse tables stay
sparse.

A feature that is constant over the samples (all zeros, say) has no
correlation: its pairs are `NA`, with a warning, as
[`stats::cor()`](https://rdrr.io/r/stats/cor.html) and `Hmisc::rcorr()`
give. `NA`s in `counts` are an error.

**The Hmisc recipe.**
`assoc_network(assoc_spearman(counts), threshold = 0.6, alpha = 0.01)`
keeps the pairs with \\\|\rho\| \ge 0.6\\ whose Benjamini-Hochberg
adjusted p-value is at most 0.01, the cutoffs most papers use, and
analyses the network.

**When is a plain correlation enough?** Relative abundances are
compositional: when one feature grows, the shares of all the others
fall, so features can correlate only because the shares must sum to one,
and true correlations between their absolute abundances can be hidden
(Pearson 1897; Friedman & Alm 2012). The effect is strongest with few,
uneven features, and fades with many even ones.
[`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md) estimates
the correlations of the absolute abundances instead,
[`spiec_easi_mb()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md)
the direct (conditional) associations, and
[`secom_spearman()`](https://cmmr.github.io/mieco/reference/secom_pearson.md)
corrects for each sample's sequencing bias. In benchmarks, though, plain
correlations such as Spearman's did about as well as several
compositionally aware methods in many settings (Weiss et al. 2016;
reviewed by Roettjers & Faust 2018), so with many features a plain
Spearman network is a defensible first look. `assoc_pearson()` defaults
to `norm = 'clr'` because Pearson's \\r\\ of proportions is the textbook
case of a spurious correlation.

**Which transformation.** Spearman's \\\rho\\ depends only on the order
of each feature's values across samples, so transformations of one
feature at a time (logs, ranks) don't change it. Transformations of one
sample at a time do: relative abundances (`norm = 'percent'`) rank the
samples differently from raw counts. With many zeros, Spearman's
\\\rho\\ on relative abundances is dominated by presence and absence:
every zero gets the same rank.

## P-values

With `permutations = 0`, the p-values are two-sided, from Student's \\t
= r \sqrt{(n - 2) / (1 - r^2)}\\ with \\n - 2\\ degrees of freedom, as
`scipy.stats.spearmanr()` and `pearsonr()`, `Hmisc::rcorr()` and
`psych::corr.test()` compute them. \\\|r\| = 1\\ gives \\p = 0\\.
[`stats::cor.test()`](https://rdrr.io/r/stats/cor.test.html) gives the
same with `exact = FALSE`; by default it gives Spearman's from the exact
distribution of \\\rho\\ for fewer than 1290 samples without ties.

With `permutations`, the samples of the second feature of each pair are
permuted, with the same permutations for every pair (within `strata`),
and \\p = (1 + \\\\\|r_b\| \ge \|r\|\\) / (B + 1)\\ for \\B\\
permutations.

None of these p-values allows for the correlations between features,
which make the pairs' tests far from independent; the adjusted p-values
are a guide to which correlations are strong for their sample size, not
a guarantee of the false discovery rate.

## Fisher's z

[`assoc_network_diff()`](https://cmmr.github.io/mieco/reference/assoc_network_diff.md)
compares two groups' correlations with Fisher's \\z\\. For
`assoc_pearson()` that is the textbook test; for `assoc_spearman()` it
is an approximation, slightly anticonservative (the variance of
\\\mathrm{atanh}\\\rho\\ is a little above \\1/(n - 3)\\).

## Differences from Hmisc and psych

- `Hmisc::rcorr()` gives the same correlations and p-values as `r` and
  `P` matrices, computing the p-values as one minus a probability, so
  those below about \\10^{-8}\\ are accurate only to about \\10^{-16}\\
  absolutely, and those below about \\10^{-16}\\ are 0. It doesn't
  adjust them, and it allows `NA`s (pairwise complete observations),
  which these functions do not.

- `psych::corr.test(x, method = 'spearman', adjust = 'BH')` gives the
  same values and p-values; its adjusted p-values (above the diagonal)
  are adjusted over the \\p(p - 1)/2\\ pairs, as
  [`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md)
  and
  [`assoc_pairs()`](https://cmmr.github.io/mieco/reference/assoc_pairs.md)
  adjust them.

- `WGCNA::corAndPvalue()` gives the same Pearson correlations and
  p-values.

## Pseudocount

The `pseudocount` parameter is only relevant when `norm = 'clr'` or
`norm = 'log'`.

Zeros are undefined in the centered log-ratio (CLR) transformation and
in the log of proportions. If `norm` is `'clr'` or `'log'`,
`pseudocount` is `"auto"` (the default), and zeros are detected, the
function uses half the smallest value above zero, to two significant
digits (`signif(min(x[x > 0]) / 2, 2)`, 0.5 for counts), and says so in
one line, a message of class `mieco_auto` (see
[`mieco_conditions`](https://cmmr.github.io/mieco/reference/mieco_conditions.md)).
Without zeros nothing is added, and nothing is said.

To choose it yourself, give a value (e.g., `1`), or replace the zeros
first with
[`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md),
whose result needs no pseudocount.

**Why this matters:** The choice of pseudocount is not neutral; it acts
as a weighting factor that can significantly distort downstream results,
especially for sparse datasets. See Gloor et al. (2017) and Kaul et al.
(2017) for open-access discussions on the mathematical implications, or
Costea et al. (2014) for the impact on community clustering.

See [`aitchison`](https://cmmr.github.io/mieco/reference/aitchison.md)
for references.

## Input Types

The `counts` parameter is designed to accept a simple numeric matrix,
but seamlessly supports objects from the following biological data
packages:

- `phyloseq`

- `rbiom`

- `SummarizedExperiment`

- `TreeSummarizedExperiment`

- `moxi`, as
  [`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md)
  returns

From such an object mieco takes its count table (the samples are its
columns in rbiom and SummarizedExperiment objects; phyloseq's
`taxa_are_rows` and a moxi object's axes say;
[`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md)
tells which matrix of a moxi object it is), its tree where a function
takes `tree` and it is not given, and its taxonomy where a function
reads one (`feature_groups` naming a rank, such as `"Phylum"`;
`taxonomy = TRUE`). Its sample metadata is `data` when `data` is not
given and another argument names a column of it, such as
`random_forest(biom, y = "Body Site")` or a formula's variables; the
call records no `data`, since the object carries it. Not for
[`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md),
[`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md)
and [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md),
whose defaults read "every column of `data`": give `data` to them. A
result made from the object (a distance matrix, an ordination) doesn't
carry the metadata: to plot it by a column, give `data` too, which can
be the object itself (`data = biom`) or rbiom's `biom$metadata`, whose
samples are its column `.sample` rather than row names; either is
matched to the samples by name, so it serves a result of some of the
samples too.

A table that a function returns from such an object
([`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md),
[`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md),
[`count_rollup()`](https://cmmr.github.io/mieco/reference/count_rollup.md),
the log-ratio transforms, zero replacements, QMP and batch corrections)
has the samples in rows, mieco's default orientation, however the object
stores them; a table given as such keeps its orientation (`margin`).

For large datasets, standard matrix operations may be slow. See
[`vignette('performance')`](https://cmmr.github.io/mieco/articles/performance.md)
for details on using optimized formats (e.g. sparse matrices) and
parallel processing.

## References

Friedman, J., & Alm, E. J. (2012). Inferring correlation networks from
genomic survey data. *PLoS Computational Biology*, 8, e1002687.
[doi:10.1371/journal.pcbi.1002687](https://doi.org/10.1371/journal.pcbi.1002687)

Pearson, K. (1896). Mathematical contributions to the theory of
evolution. III. Regression, heredity, and panmixia. *Philosophical
Transactions of the Royal Society of London, Series A*, 187, 253–318.
[doi:10.1098/rsta.1896.0007](https://doi.org/10.1098/rsta.1896.0007)

Pearson, K. (1897). Mathematical contributions to the theory of
evolution. On a form of spurious correlation which may arise when
indices are used in the measurement of organs. *Proceedings of the Royal
Society of London*, 60, 489–498.

Röttjers, L., & Faust, K. (2018). From hairballs to hypotheses:
biological insights from microbial networks. *FEMS Microbiology
Reviews*, 42(6), 761–780.
[doi:10.1093/femsre/fuy030](https://doi.org/10.1093/femsre/fuy030)

Spearman, C. (1904). The proof and measurement of association between
two things. *American Journal of Psychology*, 15, 72–101.
[doi:10.2307/1412159](https://doi.org/10.2307/1412159)

Weiss, S., Van Treuren, W., Lozupone, C., et al. (2016). Correlation
detection strategies in microbial data sets vary widely in sensitivity
and precision. *The ISME Journal*, 10, 1669–1681.
[doi:10.1038/ismej.2015.235](https://doi.org/10.1038/ismej.2015.235)

## See also

[`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md),
[`assoc_pairs()`](https://cmmr.github.io/mieco/reference/assoc_pairs.md);
[`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md),
[`spiec_easi_mb()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md)
and
[`secom_spearman()`](https://cmmr.github.io/mieco/reference/secom_pearson.md)
for compositionally aware associations;
[`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)
to correlate the features of two tables;
[`feature_assoc()`](https://cmmr.github.io/mieco/reference/feature_assoc.md).

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers.

## Examples

``` r
    # 60 samples of 20 taxa, whose first two, and 3 and 4, are linked
    set.seed(1)
    basis <- matrix(rnorm(60 * 20), 60, 20)
    basis[, 2] <- basis[, 1] + rnorm(60, sd = 0.3)
    basis[, 4] <- basis[, 3] + rnorm(60, sd = 0.3)
    counts <- matrix(
      rpois(1200, exp(basis + 4)), 60, 20,
      dimnames = list(NULL, paste0('OTU', 1:20)) )

    r <- assoc_spearman(counts)
    range(r)
#> [1] -0.3841067  0.8860239

    # The Hmisc recipe: |rho| >= 0.6 and BH-adjusted p <= 0.01
    net <- assoc_network(r, threshold = 0.6, alpha = 0.01)
    net$edges
#>   from   to association similarity  distance sign      p_value   p_adjusted
#> 1 OTU1 OTU2   0.8821339  0.7572387 0.2427613    1 1.276204e-20 1.212394e-18
#> 2 OTU3 OTU4   0.8860239  0.7612783 0.2387217    1 5.098202e-21 9.686584e-19

    # The pairs, with their adjusted p-values
    assoc_pairs(r, threshold = 0.6, alpha = 0.01)
#> # A data.frame: 2 × 5
#> # Spearman Correlation: pairs with |r| >= 0.6 and BH-adjusted p <= 0.01
#>   from  to    association  p_value p_adjusted
#>   <chr> <chr>       <dbl>    <dbl>      <dbl>
#> 1 OTU3  OTU4        0.886  5.1e-21   9.69e-19
#> 2 OTU1  OTU2        0.882 1.28e-20   1.21e-18
#> # Attributes: method, threshold, alpha, p_adjust

    # Pearson's r of clr-transformed counts
    rp <- assoc_pearson(counts, pseudocount = 1)
    assoc_pairs(rp, threshold = 0.6, alpha = 0.01)
#> # A data.frame: 2 × 5
#> # Pearson Correlation: pairs with |r| >= 0.6 and BH-adjusted p <= 0.01
#>   from  to    association  p_value p_adjusted
#>   <chr> <chr>       <dbl>    <dbl>      <dbl>
#> 1 OTU3  OTU4        0.904 4.85e-23   9.22e-21
#> 2 OTU1  OTU2        0.854 4.04e-18   3.84e-16
#> # Attributes: method, threshold, alpha, p_adjust
```
