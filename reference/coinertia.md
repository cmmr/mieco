# Co-inertia Analysis of Two Tables of the Same Samples

Finds the axes along which two tables of the same samples vary together:
taxa and metabolites, say, or a community and its environment, or the
same samples under two distance metrics. Co-inertia analysis (Dolédec &
Chessel 1994; Dray et al. 2003) analyses each table on its own (a PCA, a
correspondence analysis, or a PCoA of distances), then finds pairs of
axes, one in each table's space, whose sample scores have the largest
covariance. The RV coefficient (Robert & Escoufier 1976) measures how
much structure the two tables share overall, from 0 (none) to 1, and a
permutation test asks whether it is more than chance. Gives the same
eigenvalues, scores, loadings and RV coefficient as `ade4::coinertia()`.

## Usage

``` r
coinertia(
  x,
  y,
  data = NULL,
  x_method = NULL,
  y_method = NULL,
  n_axes = 3L,
  permutations = 999L,
  seed = 0L,
  p_adjust = "holm",
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)
```

## Arguments

- x:

  The first table: a numeric matrix or data frame with one row per
  sample (a count table, or other measurements such as metabolites or
  environmental variables), any table type that
  [`bray()`](https://cmmr.github.io/mieco/reference/bray.md) takes (see
  **Input Types** there), a `dist` object such as from
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md), or
  an ordination such as from
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md) or
  [`umap()`](https://cmmr.github.io/mieco/reference/umap.md), whose
  coordinates are used as a table. A numeric vector, one value per
  sample, is a table of one column.

- y:

  The second table, of the same samples: any of the types `x` may be.
  Or, with `data`, the names of columns of `data` (numeric or logical,
  `TRUE` as 1). When both tables have sample names, `y`'s samples are
  matched to `x`'s by name; otherwise they must be in the same order.

- data:

  A data frame of sample metadata, with one row per sample, for `y`
  given as the names of its columns. Rows are matched to `x`'s samples
  by name when it has row names, otherwise taken in the same order.
  Default: `NULL`.

- x_method, y_method:

  The analysis of each table, which gives it its row and column weights:
  \* `'pca'`: principal component analysis of the centred table. \*
  `'pca_scaled'`: the same, with each column scaled to unit variance
  first, for measurements in different units (such as environmental
  variables). Constant columns are left at zero. \* `'ca'`:
  correspondence analysis, for counts. Its samples' weights (their
  shares of the table's total) are used for both tables, so the other
  table's PCA is weighted by them; only one table can be analysed by CA.
  \* `'pcoa'`: principal coordinates analysis, for a `dist` object.

         Default: `NULL`, `'pcoa'` for a `dist` object and `'pca'`
         otherwise. An ordination takes `'pca'` or `'pca_scaled'`.

- n_axes:

  The number of co-inertia axes to return. Fewer are returned when the
  tables share fewer dimensions. Default: `3`.

- permutations:

  The number of permutations for the RV test, or `0` for no test.
  Default: `999`. Alternatively, a matrix with one permutation of `1:n`
  per row, to use instead of random ones.

- seed:

  An integer seed for the random permutations. The same seed gives the
  same p-value. Default: `0`.

- p_adjust:

  With `split`, how to adjust the levels' p-values: any method of
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). Giving
  it without `split` is an error. Default: `'holm'`.

- split:

  To analyse the two tables separately within each level of a column of
  `data` (each body site, say), on that level's samples alone: its name,
  or one value per sample. The result is then a row per level with its
  RV coefficient and p-value, and a chart of them. See "Splitting"
  below, and
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md).
  `NULL` (the default) for one analysis of all the samples.

- split_adjust:

  With `split`: `'all'` (the default) adjusts the p-values by `p_adjust`
  over all the levels together, `'level'` within each level alone.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A list, a mieco result of kind `"coinertia"` (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)), with:

- `x_scores`, `y_scores`: The samples' scores on the co-inertia axes
  (`CoIA1`, `CoIA2`, ...) from each table: ordinations (kind `ord`),
  `ade4::coinertia()`'s `lX` and `lY`. Each has attributes `eig` and
  `prop` (as the whole result's, for its axes), `loadings` (the table's
  loadings below), `rv` and `analysis` (`x_method` or `y_method`), so
  that `plot(res$x_scores)` draws a biplot of the samples and the
  table's features.

- `x_loadings`, `y_loadings`: The co-inertia axes in each table's space,
  one row per column of the table (or PCoA axis, for distances), each of
  unit length in the table's column weights: `ade4::coinertia()`'s `c1`
  and `l1`. A table's scores are its centred (and weighted) table times
  these.

- `axes`: A data frame, one row per returned axis: `axis`, `eigenvalue`
  (the squared covariance of the two scores), `proportion` (of the total
  co-inertia), `covariance`, `sd_x` and `sd_y` (the scores' standard
  deviations, weighted), `correlation` (between the two scores), and
  `x_inertia_ratio` and `y_inertia_ratio`: the variance of each table's
  scores on axes 1 to this one, as a share of the most its own analysis
  gives on as many axes. As `summary(ade4::coinertia())`.

- `eig`, `prop`: Every non-zero eigenvalue of the co-inertia, and its
  share of their sum (the total co-inertia).

- `rv`: The RV coefficient.

- `test`: The RV test, a mieco result of kind `c("rv_test", "test")`
  (see
  [mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md)):
  `statistic` (`c(RV = ...)`), `p_value`, `z`, `n_perm`, `n_samples`,
  `permutation`, and attribute `rv_perm`, the permuted values. `NULL`
  with `permutations = 0`.

- `x_method`, `y_method`: The analyses used.

- `n`: The number of samples.

[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) gives the
`axes`, and with `part`, `"x_scores"`, `"y_scores"`, `"x_loadings"`,
`"y_loadings"` or `"test"`.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws
[`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(see
[coinertia_plots](https://cmmr.github.io/mieco/reference/coinertia_plots.md)).

## Details

**Method**

Each table is analysed as a triplet: the table \\X\\ (centred, and
scaled or transformed by its analysis), its column weights \\Q\\ and the
samples' weights \\D\\, which the two tables share (Dray et al. 2003). A
PCA has \\Q = I\\ and \\D = I/n\\; a CA of counts \\P = N / N\_{++}\\
has the table \\p\_{ij} / (p\_{i+} p\_{+j}) - 1\\, \\Q\\ the columns'
shares \\p\_{+j}\\ and \\D\\ the samples' shares \\p\_{i+}\\; a PCoA has
the principal coordinates of all the positive eigenvalues of the doubly
centred matrix \\-\frac12 \Delta^2\\, centred with weights \\D\\.

The co-inertia axes come from the singular value decomposition
\$\$Q_y^{1/2} Y^\top D X Q_x^{1/2} = U \Sigma V^\top.\$\$ The loadings
are \\Q_x^{-1/2} V\\ and \\Q_y^{-1/2} U\\, the scores \\X Q_x\\ and \\Y
Q_y\\ times them, and the eigenvalues the squared singular values: each
is the squared covariance (weighted by \\D\\) of the two tables' scores
on its axis, the largest possible for axes orthogonal to those before.
With two centred PCAs this is Tucker's inter-battery analysis,
scikit-learn's `PLSSVD`.

The RV coefficient is \$\$RV = \frac{\mathrm{tr}(W_x D W_y
D)}{\sqrt{\mathrm{tr}((W_x D)^2)\\ \mathrm{tr}((W_y D)^2)}}, \qquad W =
X Q X^\top,\$\$ the sum of the eigenvalues over the geometric mean of
the tables' own total squared inertias. With uniform weights it is
hoggorm's `RVcoeff()` and FactoMineR's `coeffRV()`.

The test permutes the samples of `y`'s weighted table (its rows of
\\D^{1/2} Y Q_y^{1/2}\\) and recomputes the RV coefficient, as
`ade4::RV.rtest()` does for two PCAs. The p-value is \\(1 +
\\\\RV\_{perm} \ge RV\\) / (1 + permutations)\\. With a CA's weights
this is a test of the two weighted cross-product matrices, as a Mantel
test is of two distance matrices.

**Speed and reproducibility**

Each table is reduced to at most \\n\\ dimensions first, by a singular
value decomposition (or, for distances, an eigendecomposition of the \\n
\times n\\ matrix), so large tables of thousands of features cost
\\O(n^2 p)\\. Each permutation then costs \\O(n\\ r_x r_y)\\ for tables
of ranks \\r_x\\ and \\r_y\\, or \\O(n^2)\\ when that is less;
permutations run in parallel. They come from `seed`, not from R's random
number generator, so p-values are identical from run to run and for any
number of `cpus`.

**Differences from ade4::coinertia()**

- One call takes the two tables and their analyses: ade4 takes two
  `dudi` objects made beforehand, with the same row weights.

- The default analysis of a table is an unscaled PCA, as
  `dudi.pca(scale = FALSE)`; ade4's `dudi.pca()` scales by default
  (`'pca_scaled'` here).

- With a CA, the other table's analysis takes its samples' weights (in
  ade4, `dudi.pca(row.w = coa$lw)`).

- Each axis's signs are chosen so that the sample with the largest score
  from `x` on it has a positive score (ade4's are arbitrary).

- The RV test is part of the result, with its permutations from `seed`.

**Same names in other packages**

`ade4::coinertia()` takes two `dudi` objects (see above). When both
packages are attached, the one attached last masks the other: call
`mieco::coinertia()` to be sure.

## Splitting

`split = "Body Site"` runs the function within each level of that
column, as if it were called on each level's samples alone, and combines
what it returns:

- **One result, of the same kind.** Every table has the split column
  first, a factor in the order of the levels (a factor's own, else
  sorted), and a column `reason` last.
  [`split_level()`](https://cmmr.github.io/mieco/reference/mieco_split.md)
  gives one level's ordinary result.

- **P-values are adjusted over all the levels** (`split_adjust = "all"`,
  by `p_adjust`): `p_adjusted` corrects for every level tested, within
  each metric (and model term), and for differential abundance for every
  feature of every level. Where a pairwise test compares several pairs,
  over every pair of every level. With `split_adjust = "level"`, each
  level is adjusted alone. `p_value` is never adjusted.

- **A level that can't be tested** (one group only, too few samples) is
  a row of `NA`s, with the `reason`, and doesn't count in the
  adjustment.

- **Plots** draw a panel per level, or one figure with the levels inside
  it. A plot that can do neither is an error that names those that can.

**`split` is not `strata`.** `strata` belongs to one test of all the
samples, which compares only samples of the same block (a subject, a
study): one p-value, for "does the effect hold, given that the blocks
differ?". `split` makes a separate analysis in each level: a p-value per
level, for "what is the effect in each level?". Both can be given, for
different columns.

**Separate tests don't compare the levels.** An effect that is
significant in the gut and not in the mouth is not evidence that the two
sites differ: the difference between significant and not significant may
itself be far from significant. To ask whether the effect differs
between levels, fit one model with the interaction, such as
`alpha_lm(x, ~ diet * site, data)`,
`permanova(dm, ~ diet * site, data, by = "margin")` or
`da_lm(counts, ~ diet * site, data)`.
[`print()`](https://rdrr.io/r/base/print.html) ends with that call, in
your columns' names. See
[mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md) for
an example.

## References

Dolédec, S., & Chessel, D. (1994). Co-inertia analysis: an alternative
method for studying species-environment relationships. *Freshwater
Biology*, 31, 277-294.
[doi:10.1111/j.1365-2427.1994.tb01741.x](https://doi.org/10.1111/j.1365-2427.1994.tb01741.x)

Dray, S., Chessel, D., & Thioulouse, J. (2003). Co-inertia analysis and
the linking of ecological data tables. *Ecology*, 84, 3078-3089.
[doi:10.1890/03-0178](https://doi.org/10.1890/03-0178)

Robert, P., & Escoufier, Y. (1976). A unifying tool for linear
multivariate statistical methods: the RV-coefficient. *Journal of the
Royal Statistical Society, Series C (Applied Statistics)*, 25, 257-265.
[doi:10.2307/2347233](https://doi.org/10.2307/2347233)

## See also

[coinertia_plots](https://cmmr.github.io/mieco/reference/coinertia_plots.md),
[`procrustes()`](https://cmmr.github.io/mieco/reference/procrustes.md),
[`procrustes_test()`](https://cmmr.github.io/mieco/reference/procrustes_test.md),
[`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md),
[`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md)

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers.

## Examples

``` r
    # 30 samples: 12 taxa and 5 metabolites, two of which follow the
    # first taxa.
    set.seed(1)
    taxa  <- matrix(rpois(30 * 12, 10), 30, 12,
                    dimnames = list(paste0('S', 1:30), paste0('taxon', 1:12)))
    metab <- matrix(rnorm(30 * 5), 30, 5,
                    dimnames = list(paste0('S', 1:30), paste0('m', 1:5)))
    metab[, 1] <- metab[, 1] + taxa[, 1] / 3
    metab[, 2] <- metab[, 2] - taxa[, 2] / 3

    res <- coinertia(normalize(taxa, 'clr'), metab, y_method = 'pca_scaled')
    res
#> Co-inertia Analysis: 30 samples
#> x: 12 columns (PCA); y: 5 columns (scaled PCA)
#> RV coefficient: 0.2329, p = 0.124 (999 permutations), z = 1.177
#> Total co-inertia: 0.3409, over 5 axes
#> 
#>   axis eigenvalue proportion covariance   sd_x   sd_y correlation
#>  CoIA1    0.14180     0.4159     0.3766 0.5011 1.0880      0.6908
#>  CoIA2    0.11260     0.3301     0.3355 0.4863 1.2340      0.5589
#>  CoIA3    0.06069     0.1780     0.2464 0.4469 0.9289      0.5934
#>  x_inertia_ratio y_inertia_ratio
#>           0.6827          0.6297
#>           0.7656          0.8900
#>           0.7760          0.9117
    res$rv
#> [1] 0.232926
    as.data.frame(res, part = 'x_loadings')
#>    feature        CoIA1       CoIA2        CoIA3
#> 1   taxon1 -0.453821677 -0.42854688 -0.162866680
#> 2   taxon2  0.302407396 -0.32641267  0.536436443
#> 3   taxon3 -0.165720567  0.15852584 -0.053857450
#> 4   taxon4  0.003884496 -0.04757604 -0.374346643
#> 5   taxon5  0.280005308  0.34108501 -0.049037464
#> 6   taxon6  0.323564094  0.03419553 -0.524619989
#> 7   taxon7 -0.136331057  0.66481899  0.216525653
#> 8   taxon8 -0.098396467 -0.05643470  0.461161903
#> 9   taxon9  0.497817406 -0.29727860 -0.006076965
#> 10 taxon10  0.047403890  0.12905764  0.033353770
#> 11 taxon11 -0.429238119 -0.08403543 -0.011867976
#> 12 taxon12 -0.171574703 -0.08739868 -0.064804603

    # Each sample's arrow joins its places in the two tables.
    plot(res)
#> Plotting with plot_scatter(). Also available for this object: plot_null().

    plot(res$y_scores)
#> Plotting with plot_scatter(). Also available for this object: plot_rank().


    # The second table as columns of the sample metadata.
    coinertia(taxa, c('m1', 'm2'), data = as.data.frame(metab), permutations = 0)
#> Co-inertia Analysis: 30 samples
#> x: 12 columns (PCA); y: 2 columns (PCA)
#> RV coefficient: 0.2395
#> Total co-inertia: 31.59, over 2 axes
#> 
#>   axis eigenvalue proportion covariance  sd_x  sd_y correlation x_inertia_ratio
#>  CoIA1      18.51      0.586      4.302 3.522 1.685       0.725          0.4657
#>  CoIA2      13.08      0.414      3.616 4.603 1.198       0.656          0.7920
#>  y_inertia_ratio
#>           0.9963
#>           1.0000

    # A CA of the counts, or a PCoA of their distances.
    coinertia(taxa, metab, x_method = 'ca', y_method = 'pca_scaled')
#> Co-inertia Analysis: 30 samples
#> x: 12 columns (CA); y: 5 columns (scaled PCA)
#> RV coefficient: 0.2312, p = 0.152 (999 permutations), z = 1.065
#> Total co-inertia: 0.02024, over 5 axes
#> 
#>   axis eigenvalue proportion covariance    sd_x   sd_y correlation
#>  CoIA1   0.007806     0.3858    0.08835 0.10970 1.3040      0.6175
#>  CoIA2   0.007003     0.3461    0.08368 0.13710 0.9764      0.6251
#>  CoIA3   0.003242     0.1602    0.05693 0.09778 0.9002      0.6469
#>  x_inertia_ratio y_inertia_ratio
#>            0.523          0.9164
#>            0.823          0.8710
#>            0.806          0.8857
    coinertia(bray(taxa), metab, y_method = 'pca_scaled', permutations = 0)
#> Co-inertia Analysis: 30 samples
#> x: 17 PCoA axes; y: 5 columns (scaled PCA)
#> RV coefficient: 0.2719
#> Total co-inertia: 0.004633, over 5 axes
#> 
#>   axis eigenvalue proportion covariance    sd_x  sd_y correlation
#>  CoIA1  0.0020550     0.4436    0.04534 0.04780 1.358      0.6983
#>  CoIA2  0.0013340     0.2880    0.03653 0.05744 0.931      0.6832
#>  CoIA3  0.0007797     0.1683    0.02792 0.04395 0.909      0.6989
#>  x_inertia_ratio y_inertia_ratio
#>           0.5212          0.9815
#>           0.7700          0.8915
#>           0.7659          0.9035
```
