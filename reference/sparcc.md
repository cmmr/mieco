# SparCC Correlation

Estimates the correlations between the log **absolute** abundances of
features from their relative abundances alone, with SparCC (Friedman &
Alm 2012): the "co-occurrence network" correlations most often reported
for microbiome data. They can be estimated only approximately, by
assuming that most pairs of features are uncorrelated and that there are
many features.

## Usage

``` r
sparcc(
  counts,
  margin = 1L,
  n_draws = 100L,
  max_exclusions = 20L,
  exclusion_threshold = 0.1,
  permutations = 0L,
  clust = NULL,
  seed = 0L,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of raw counts (samples \\\times\\ features), or any
  of the objects listed under **Input Types**. Correlations are taken
  between the **features** (the columns when `margin = 1`), and need at
  least 4 features and 3 samples. Use the counts as sequenced, not
  proportions, rarefied or zero-replaced values: the uncertainty that
  SparCC allows for depends on their size (see **Details**). Values that
  are not whole numbers are used as they are, with a warning.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- n_draws:

  How many draws of the samples' fractions to take from their Dirichlet
  posterior. The result is each pair's median over the draws. Default
  `100L`, as in the paper.

- max_exclusions:

  At most how many strongly correlated pairs to exclude, one at a time,
  when estimating the features' variances. `0L` excludes none (the
  "basic" SparCC). Default `20L`, as in the paper.

- exclusion_threshold:

  A pair is strongly correlated, and may be excluded, when the absolute
  value of its correlation is above this. Default `0.1`, as in the
  paper.

- permutations:

  How many null datasets to make for p-values: `0L` (the default) for
  none. Each null dataset resamples every feature's counts across the
  samples on its own, and is run through all of SparCC with the same
  settings, so this multiplies the run time by `permutations + 1`. See
  **P-values**.

- clust:

  Whether and how to cluster the features (rows and columns) of the
  result, as for
  [`vlr()`](https://cmmr.github.io/mieco/reference/vlr.md) (see
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md)'s
  `clust`). The correlations are clustered as the dissimilarities \\1 -
  r\\.

- seed:

  An integer seed for the random draws and resampling. The same `seed`
  gives the same results, for any number of `cpus`.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A `dist` object **over the features** (the packed lower triangle, as
[`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md) returns),
labelled with the feature names, a mieco result of kind `dist` (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)), so that
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws it as a
heatmap (see
[dist_plots](https://cmmr.github.io/mieco/reference/dist_plots.md)). Its
title is `"SparCC Correlation"`. Besides `dist`'s `Size`, `Labels`,
`Diag` and `Upper`, its attributes are:

- `method`: `"sparcc"`.

- `n_samples`: the number of samples.

- `variances`: the estimated variance of each feature's log basis
  abundance (\\\omega^2\\), its median over the draws, named by feature
  and in the order of the result's labels.

- `p_value`: with `permutations > 0`, one two-sided permutation p-value
  per pair, **parallel to the triangle** (same length and order:
  `p_value[k]` belongs to `x[k]`). Not adjusted for testing every pair:
  see [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html).

- `order`: with `clust`, each feature's position in the input.

The correlations are a **similarity** in a `dist` container:
[`as.matrix()`](https://rdrr.io/r/base/matrix.html) puts 0 on the
diagonal, where they are 1, and they must not be given as `dm` to an
ordination or test.
[`assoc_pairs()`](https://cmmr.github.io/mieco/reference/assoc_pairs.md)
lists the strongly associated pairs, as a data frame, optionally only
the significant ones; `abs(as.matrix(r)) > 0.3` gives an adjacency
matrix. For a dissimilarity, use `1 - r`.

## Details

**What is estimated.** Let \\y_i\\ be the log of feature \\i\\'s
unobserved absolute abundance (the "basis"), with variance
\\\omega_i^2\\. The variance of a log ratio is the same for relative and
absolute abundances: \$\$t\_{ij} =
\mathrm{var}\left(\log\frac{x_i}{x_j}\right) = \omega_i^2 + \omega_j^2 -
2\rho\_{ij}\omega_i\omega_j\$\$ (the variation matrix, as
[`vlr()`](https://cmmr.github.io/mieco/reference/vlr.md)). SparCC solves
this for the correlations \\\rho\_{ij}\\ of the \\y\\. With \\D\\
features there are more unknowns than equations, so it assumes that most
correlations are about 0: then \\t_i = \sum\_{j \ne i} t\_{ij} \approx
(D - 2) \omega_i^2 + \sum_j \omega_j^2\\, which gives the variances, and
\$\$\rho\_{ij} = \frac{\omega_i^2 + \omega_j^2 - t\_{ij}}{2 \omega_i
\omega_j}.\$\$ The pair with the largest \\\|\rho\|\\ above
`exclusion_threshold` is then left out of these sums, the variances are
estimated again, and so on, at most `max_exclusions` times.

The approximation is better with more features, and when most pairs are
truly uncorrelated. As a rule of thumb, Friedman & Alm (2012) ask for an
effective number of features (a measure of how evenly abundant they are)
of at least about 50 before ordinary correlations of relative abundances
can be trusted, and show SparCC to be more robust to fewer. Values
beyond \\\pm 1\\ are possible when too many pairs are excluded for the
variances to be estimated well, and are kept with a warning.

**Zeros and counting noise.** The fractions of each sample are not taken
as observed: they are drawn `n_draws` times from their posterior given
the counts, \\\mathrm{Dirichlet}(N_s + 1)\\ (a uniform prior, so every
count gets 1 added), and SparCC is run on each draw's log fractions. The
result is each pair's median over the draws. This handles zeros without
a pseudocount, and lets rare features, whose fractions are uncertain,
show weaker correlations. It is why raw counts are needed.

**Why not
[`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md)?** Both
start from the variation matrix \\t\_{ij}\\
([`vlr()`](https://cmmr.github.io/mieco/reference/vlr.md)), but they
scale it differently and answer different questions. \\\rho_p = 1 -
t\_{ij} / (v_i + v_j)\\, with \\v_i\\ the variance of the clr
coordinate, needs no assumption, but is 1 only when the two features
keep a constant ratio (proportionality): it asks "do these two keep a
constant ratio?". SparCC replaces \\v_i\\ with the estimated basis
variances, and asks "are their absolute abundances correlated?", which
can be answered only under its sparsity assumption. Pairs related by a
power law with an exponent other than 1, or with unequal variances, have
a high SparCC correlation but a low \\\rho_p\\.

## P-values

With `permutations = B`, each null dataset resamples the counts of every
feature across the samples with replacement, independently of the other
features, as FastSpar's `fastspar_bootstrap` does: all features are then
uncorrelated, and each keeps the distribution of its counts. SparCC is
run on each one with the same settings (and draws of its own), and a
pair's p-value is the fraction of the \\B + 1\\ datasets, the observed
one included, whose correlation is at least as large in absolute value:
\\(1 + k) / (B + 1)\\ when \\k\\ of the null correlations have \\\|r_b\|
\ge \|r\|\\. It is never 0 (Phipson & Smyth 2010), as FastSpar computes
it; the paper used the fraction of the null datasets alone.

This runs SparCC \\B + 1\\ times, each with `n_draws` draws. When that
is too slow, a smaller `n_draws` (such as `20L`) for the whole call is
better than fewer permutations: the null datasets then have the same
Monte Carlo noise as the observed one, so the test stays valid. The
smallest possible p-value is \\1 / (B + 1)\\, so many permutations are
needed to survive an adjustment for testing every pair (for 1,000 pairs
and Bonferroni at 0.05, \\B \ge 20000\\).

## Other implementations

FastSpar's `--iterations`, `--exclude_iterations` and `--threshold`
(Watts et al. 2019; defaults 50, 10 and 0.1), and SpiecEasi's
`sparcc(iter, inner_iter, th)` (defaults 20, 10 and 0.1), are `n_draws`,
`max_exclusions` and `exclusion_threshold`. With the same values,
results agree with both to within the noise of the random draws, which
no two implementations share (about 0.002 for counts in the thousands
and 100 draws), with one exception: FastSpar makes at most \\D - 3\\
exclusions, so with fewer than `max_exclusions + 3` features, give
`max_exclusions = D - 3` to reproduce it. SpiecEasi has no such limit,
like mieco. Otherwise:

- mieco draws with its own generator (PCG), so results are the same on
  every platform and for any number of `cpus`.

- Each pair's result is the median of its values over the draws (the
  mean of the middle two for an even number of draws).

- Within a draw, a feature whose estimated variance is not positive has
  no correlations; they are left out of the medians, with a warning
  giving how often it happened.

- With `exclusion_threshold = 0`, pairs whose correlation is 0 but for
  rounding error can be excluded, until a feature has no pair left (it
  is then left out of that draw) or the pairs still included no longer
  determine the variances. The loop then stops, when fewer than 4
  features are left or before that last exclusion. With any positive
  threshold this can't happen: such pairs' correlations are exactly 0.

- The p-values are FastSpar's: its resampling, and its estimate
  \\(1 + k) / (B + 1)\\. SpiecEasi's `sparccboot()` permutes each
  feature's counts instead.

## Same names in other packages

`SpiecEasi::sparcc()` computes the same estimate, with other defaults
(see **Other implementations**).

## Size

The result has \\D(D - 1)/2\\ values: 2,000 features give 2e6 pairs, 16
MB. Every value of the table is drawn, so each thread works on a dense
copy (\\n \times D\\ values) and the \\D(D - 1)/2\\ log-ratio variances
of one draw at a time. The medians need every draw's value of a pair: up
to 256 MB of them are kept at once, and beyond that the pairs are taken
in blocks, each one drawing again (with the same numbers), which takes
longer. Filter out rare features first for large tables.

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

Phipson, B., & Smyth, G. K. (2010). Permutation p-values should never be
zero: calculating exact p-values when permutations are randomly drawn.
*Statistical Applications in Genetics and Molecular Biology*, 9, 39.
[doi:10.2202/1544-6115.1585](https://doi.org/10.2202/1544-6115.1585)

Watts, S. C., Ritchie, S. C., Inouye, M., & Holt, K. E. (2019).
FastSpar: rapid and scalable correlation estimation for compositional
data. *Bioinformatics*, 35, 1064–1066.
[doi:10.1093/bioinformatics/bty734](https://doi.org/10.1093/bioinformatics/bty734)

## See also

[`assoc_pairs()`](https://cmmr.github.io/mieco/reference/assoc_pairs.md),
the pairs above a cutoff;
[`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md),
proportionality of features;
[`vlr()`](https://cmmr.github.io/mieco/reference/vlr.md), the variation
matrix;
[dist_plots](https://cmmr.github.io/mieco/reference/dist_plots.md);
[`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)
for correlations between the features of two tables.

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers.

## Examples

``` r
    # 60 samples of 20 taxa, whose first two are correlated
    set.seed(1)
    basis <- matrix(rnorm(60 * 20), 60, 20)
    basis[, 2] <- basis[, 1] + rnorm(60, sd = 0.3)
    counts <- matrix(
      rpois(1200, exp(basis + 4)), 60, 20,
      dimnames = list(NULL, paste0('OTU', 1:20)) )

    r <- sparcc(counts, n_draws = 20)
    r
#> # A dist: 20 features (lower triangle)
#> # SparCC Correlation
#>            OTU1    OTU2     OTU3    OTU4      OTU5     OTU6    OTU7    OTU8
#> OTU2   0.87
#> OTU3  -0.039    -0.0987
#> OTU4  -0.0658   -0.0947  0.00576
#> OTU5   0.139     0.105  -0.249   -0.33
#> OTU6   0.139     0.0485 -0.114   -0.0838  0.039
#> OTU7   0.0943    0.145   0.132   -0.0843 -0.117     0.0213
#> OTU8  -0.116    -0.0878  0.106    0.0548 -0.122    -0.0264   0.133
#> OTU9  -0.0325    0.0157 -0.137   -0.0304  0.105     0.0858  -0.0505  0.234
#> OTU10  0.000324 -0.0281  0.0378   0.0558  0.00569  -0.00469 -0.094  -0.119
#> OTU11  0.0554    0.0736  0.0787  -0.109   0.0525   -0.0973  -0.108  -0.0571
#> OTU12 -0.134    -0.0391  0.0105  -0.0694  0.14     -0.0916  -0.074   0.102
#> OTU13 -0.0884   -0.0338  0.072   -0.05   -0.329    -0.109   -0.057   0.157
#> OTU14 -0.0759   -0.0717  0.129    0.0463 -0.117    -0.278    0.13    0.112
#> OTU15  0.0802    0.0267 -0.0214  -0.0673 -0.0371    0.168   -0.0136  0.0264
#> OTU16  0.179     0.256  -0.0144   0.185  -0.11      0.0169   0.0949  0.272
#> OTU17  0.294     0.248  -0.0603   0.0969  0.0552   -0.00508  0.33   -0.117
#> OTU18  0.158     0.106  -0.311   -0.0328  0.0683    0.11    -0.107  -0.168
#> OTU19  0.361     0.272  -0.103    0.147   0.000442  0.0567  -0.0908 -0.136
#> OTU20 -0.129    -0.115   0.243    0.0765 -0.106    -0.0064   0.0542 -0.0171
#> # … 11 more columns: OTU9, OTU10, OTU11, OTU12, OTU13, OTU14, OTU15, OTU16,
#> #   OTU17, OTU18, OTU19
#> # Attributes: method, n_samples, variances

    # Each taxon's estimated log-abundance variance
    attr(r, 'variances')
#>      OTU1      OTU2      OTU3      OTU4      OTU5      OTU6      OTU7      OTU8 
#> 0.8033896 0.8131699 1.0380499 1.2967170 0.8597618 0.9500046 0.9366930 1.2797554 
#>      OTU9     OTU10     OTU11     OTU12     OTU13     OTU14     OTU15     OTU16 
#> 1.5065924 0.9962874 1.1898923 1.1963613 1.4367091 1.4914128 1.0732518 1.0191400 
#>     OTU17     OTU18     OTU19     OTU20 
#> 1.5997491 0.8646011 1.0198630 1.2971403 

    # Pairs above a cutoff
    assoc_pairs(r, threshold = 0.5)
#> # A data.frame: 1 × 3
#> # SparCC Correlation: pairs with |r| >= 0.5
#>   from  to    association
#>   <chr> <chr>       <dbl>
#> 1 OTU1  OTU2         0.87
#> # Attributes: method, threshold

    # With p-values from 99 null datasets (see assoc_pairs() for how
    # many are needed for significance after adjustment)
    r <- sparcc(counts, n_draws = 10, permutations = 99)
    assoc_pairs(r)
#> threshold = 0.3.
#> # A data.frame: 13 × 5
#> # SparCC Correlation: pairs with |r| >= 0.3
#>    from  to    association p_value p_adjusted
#>    <chr> <chr>       <dbl>   <dbl>      <dbl>
#>  1 OTU1  OTU2        0.875    0.01      0.38
#>  2 OTU14 OTU18      -0.506    0.01      0.38
#>  3 OTU17 OTU19       0.427    0.01      0.38
#>  4 OTU14 OTU16       0.383    0.02      0.38
#>  5 OTU11 OTU13       0.36     0.01      0.38
#>  6 OTU18 OTU20      -0.358    0.02      0.38
#>  7 OTU1  OTU19       0.356    0.01      0.38
#>  8 OTU7  OTU17       0.335    0.03      0.438
#>  9 OTU4  OTU5       -0.333    0.02      0.38
#> 10 OTU5  OTU13      -0.327    0.02      0.38
#> 11 OTU3  OTU18      -0.311    0.05      0.559
#> 12 OTU6  OTU14      -0.307    0.03      0.438
#> 13 OTU1  OTU17       0.303    0.06      0.633
#> # Attributes: method, threshold, p_adjust

    plot(r)

```
