# Discriminant Canonical Analysis of Principal Coordinates (CAP)

Supervised ordination of samples from any distances: linear discriminant
analysis ([`lda()`](https://cmmr.github.io/mieco/reference/lda.md)) of
their first \\m\\ principal coordinates
([`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md)), with \\m\\
chosen by leave-one-out classification success, and a permutation test
of the separation of the groups (Anderson & Willis 2003; "CAP" in
PRIMER-PERMANOVA+). Gives the same number of axes, squared canonical
correlations and classification success as
`BiodiversityR::CAPdiscrim()`. It is not `vegan::capscale()`, which is
distance-based redundancy analysis.

## Usage

``` r
capda(
  dm,
  groups,
  data = NULL,
  n_pcoa_axes = NULL,
  max_pcoa_axes = NULL,
  n_axes = NULL,
  permutations = 999L,
  strata = NULL,
  seed = 0L,
  p_adjust = "holm",
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)
```

## Arguments

- dm:

  A `dist` object, such as from
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md) or
  [`bray()`](https://cmmr.github.io/mieco/reference/bray.md), or a
  symmetric numeric matrix of distances. Must not contain `NA`s or
  negative values.

- groups:

  Each sample's group, which the axes separate: a vector or factor with
  one value per sample, matched to the samples in `dm` by name when both
  are named, else in the same order as `dm`. Or, when `data` is given,
  the name of one of its columns (or a vector with one value per row of
  `data`). Values are treated as categories, even if they are numbers.

- data:

  Optional sample metadata: a data frame with one row per sample,
  holding `groups` (and `strata`) as columns. Rows are matched to the
  samples in `dm` by row name, and rows for other samples are ignored;
  without row names, they must be in the same order as `dm`. Default:
  `NULL`. Samples with a missing value (`NA`) in a variable the call
  uses are left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- n_pcoa_axes:

  The number of principal coordinates (PCoA axes), \\m\\, to run the
  discriminant analysis on. Default: `NULL`, which chooses the \\m\\
  with the highest leave-one-out classification success, as Anderson &
  Willis (2003) do (see "Choosing m"). At most \\n - g\\ for \\n\\
  samples in \\g\\ groups, and the number of PCoA axes with positive
  eigenvalues.

- max_pcoa_axes:

  With `n_pcoa_axes = NULL`, the largest \\m\\ to consider. Default:
  `NULL`, which means 50. Reduced, silently, to \\n - g - 1\\ (the most
  that leave-one-out classification can use) and to the number of PCoA
  axes with positive eigenvalues. `BiodiversityR::CAPdiscrim()`'s `mmax`
  (whose default is 10). Ignored when `n_pcoa_axes` is given.

- n_axes:

  The number of discriminant (canonical) axes to return. Default:
  `NULL`, which means as many as there are, up to 3. There are at most
  \\g - 1\\, and no more than \\m\\; a larger `n_axes` is reduced to
  that.

- permutations:

  The number of permutations for the test of the trace statistic.
  Default: `999`. Alternatively, a matrix with one permutation of `1:n`
  per row, as from `permute::shuffleSet()`, to use instead of random
  ones. `0` skips the test.

- strata:

  Permute samples only within these groups (blocks), for designs such as
  repeated measures. With `data`, the name of one of its columns, or a
  vector with one value per row of `data`. Without `data`, a vector with
  one value per sample, matched to the samples by name when it has
  names, otherwise in the same order. Default: `NULL` (free
  permutation).

- seed:

  An integer seed for the random permutations. The same seed gives the
  same p-value. Default: `0`

- p_adjust:

  With `split`: how to adjust the p-values over the levels: any method
  of [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html)
  (`'holm'`, the default; `'BH'`; `'none'`; ...).

- split:

  To make a separate ordination of each level of a column of `data`
  (each body site, say): its name, or one value per sample. The result
  then has the scores of every level, and its plot a panel per level:
  see "Splitting an ordination" below. `NULL` (the default) for one
  ordination of all the samples.

- split_adjust:

  With `split`: `'all'` (the default) adjusts the p-values by `p_adjust`
  over all the levels, `'level'` leaves each level's own p-value as it
  is.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A numeric matrix with one row per sample and one column per canonical
axis, named `"CAP1"`, `"CAP2"`, etc., as described in "Ordination
result" below. The values are the discriminant scores of
[`lda()`](https://cmmr.github.io/mieco/reference/lda.md) run on the
first \\m\\ PCoA axes. Attributes:

- `method`: `"capda"`.

- `eig`: Each axis's squared canonical correlation \\\delta^2\\ between
  the \\m\\ PCoA axes and the groups: the proportion of the variance of
  the axis's scores that lies between the groups (between 0 and 1).

- `prop`: Each axis's proportion of `trace_stat`, the sum of
  \\\delta^2\\ over all the canonical axes.

- `n_pcoa_axes`: \\m\\, the number of PCoA axes used.

- `success`: Leave-one-out classification success: a data frame with one
  row per \\m\\ considered (every \\m\\ from 1 to the maximum when it
  was chosen, else just the given one), and columns `n_pcoa_axes`
  (\\m\\), `overall` (the proportion of all samples classified
  correctly) and one per group (the proportion of that group's samples
  classified correctly), named by group.

- `loo_table`: The leave-one-out classification table at the chosen
  \\m\\: the number of samples of each group (rows) given to each group
  (columns), with a column `NA` for samples that couldn't be classified,
  if any.

- `loo_class`: Each sample's leave-one-out class at the chosen \\m\\: a
  factor with the levels of `groups`, `NA` where it couldn't be
  classified.

- `trace_stat`: The trace statistic: the sum of \\\delta^2\\ over all
  the canonical axes (Pillai's trace, for a MANOVA of the \\m\\ PCoA
  axes).

- `p_value`: The permutation p-value of `trace_stat`: the proportion of
  permutations, counting the observed one, with a trace at least as
  large. `NA` without permutations.

- `n_perm`: The number of permutations.

- `trace_perm`: The trace of each permutation.

- `scaling`: The coefficients of the canonical axes on the PCoA axes:
  one row per PCoA axis and one column per canonical axis, as
  [`lda()`](https://cmmr.github.io/mieco/reference/lda.md)'s `scaling`.

- `groups`: Each sample's group, as a factor.

## Details

**Method**

Canonical analysis of principal coordinates (Anderson & Willis 2003)
finds the axes that best separate known groups of samples in the space
of any distance measure. It computes the principal coordinates of the
distances ([`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md)),
and runs linear discriminant analysis
([`lda()`](https://cmmr.github.io/mieco/reference/lda.md)) on the first
\\m\\ of them. `capda(dm, groups, n_pcoa_axes = m)` gives the same
scores as `lda(pcoa(dm, n_axes = m), groups)`.

The canonical correlations \\\delta\\ are the correlations between each
axis's scores and the groups; \\\delta^2\\ is the proportion of the
variance of the scores that lies between the groups. They relate to
[`lda()`](https://cmmr.github.io/mieco/reference/lda.md)'s `eig` (\\F\\,
the ratio of the between- to the within-group mean squares) by
\\\delta^2 = F (g - 1) / (F (g - 1) + n - g)\\.

**Choosing m**

Few PCoA axes may miss the differences between the groups; too many fit
noise, and the discriminant analysis needs fewer axes than samples. With
`n_pcoa_axes = NULL`, `capda()` classifies each sample by the
discriminant analysis of all the other samples (leave-one-out), for each
\\m\\ from 1 to `max_pcoa_axes`, and uses the \\m\\ that classifies the
most samples correctly; on ties, the smallest. A sample that can't be
classified counts as misclassified: one alone in its group (which, left
out, leaves its group without a mean), and every sample once the
within-group covariance of the other samples is singular. The success
for every \\m\\ is in the `success` attribute, so you can check that the
chosen \\m\\ is not an isolated peak. The classification uses each
group's proportion of the samples as its prior probability, as
`MASS::lda(CV = TRUE)` does by default.

**Permutation test**

The trace statistic, \\\sum \delta^2\\, measures how well the \\m\\ PCoA
axes separate the groups. The test permutes the samples' groups (freely,
or within `strata`) and recomputes the trace on the same \\m\\ axes, as
Anderson & Willis (2003) do. The choice of \\m\\ is not repeated for
each permutation. `BiodiversityR::CAPdiscrim()` tests the classification
success instead.

**Validate the separation**

Like [`lda()`](https://cmmr.github.io/mieco/reference/lda.md) and
[`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md), `capda()`
is supervised: its plots separate the groups, if not as well, even when
the groups don't differ. The leave-one-out success and the permutation
test are the evidence; the plot is not.

**Matching BiodiversityR**

`BiodiversityR::CAPdiscrim(dm ~ groups, data, m = 0, mmax = 10)` gives
the same \\m\\, classification success (its `percent` and
`percent.level`, as percentages), leave-one-out classes (`CV`) and
discriminant scores (`x`, up to each axis's sign) as
`capda(dm, groups, data, max_pcoa_axes = 10)`, and its `F` is
[`lda()`](https://cmmr.github.io/mieco/reference/lda.md)'s `eig`. Its
`manova` holds `trace_stat`, as Pillai's trace. It stops with an error
when a group has a single sample; `capda()` counts that sample as
misclassified. PRIMER-PERMANOVA+'s CAP scales the axes differently, and
does not use prior probabilities.

**Same names in other packages**

`vegan::capscale()` ("constrained analysis of principal coordinates") is
distance-based redundancy analysis, mieco's
[`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md) and
[`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md), not this
method. In
[`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md),
`'CAP'` selects `capscale`; use `'capda'` for this one. BiodiversityR's
version is `CAPdiscrim()`.

**Axis signs and reproducibility**

An axis's sign is arbitrary, so different software can return mirror
images of the same axis. `capda()` flips each axis so that its largest
score in absolute value is positive, and flips its column of `scaling`
with it. Results are identical from run to run and for any number of
`cpus`; random permutations depend only on `seed`.

## Ordination result

Every ordination function
([`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md),
[`pca()`](https://cmmr.github.io/mieco/reference/pca.md),
[`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md),
[`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md), `capda()`,
[`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md),
[`mds()`](https://cmmr.github.io/mieco/reference/mds.md),
[`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md),
[`isomap()`](https://cmmr.github.io/mieco/reference/isomap.md),
[`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md),
[`umap()`](https://cmmr.github.io/mieco/reference/umap.md),
[`phate()`](https://cmmr.github.io/mieco/reference/phate.md),
[`largevis()`](https://cmmr.github.io/mieco/reference/largevis.md),
[`diffusion_map()`](https://cmmr.github.io/mieco/reference/diffusion_map.md),
and so
[`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md))
returns the same kind of object: a numeric matrix with one row per
sample and one column per axis, so that it can go straight into a data
frame. Rows are named after the samples, when the input has names.
Columns are named after the method: `"PCoA1"`, `"PC1"`, `"RPCA1"`,
`"dbRDA1"` or `"CAP1"` (then `"MDS1"` for unconstrained axes), `"MDS1"`,
`"NMDS1"`, `"Isomap1"`, `"DCA1"`, `"TSNE1"`, `"UMAP1"`, `"DC1"`, and so
on.

Its attributes always begin with these three, in this order, each with
one value per column:

- `method`: The method's ID, e.g. `"pcoa"` or `"nmds"`.

- `eig`: Each axis's eigenvalue, on the method's own scale:
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md) and
  [`isomap()`](https://cmmr.github.io/mieco/reference/isomap.md) give
  the eigenvalues of Gower's centered matrix (sums of squares);
  [`pca()`](https://cmmr.github.io/mieco/reference/pca.md) and
  [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md) give
  variances, which are
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md)'s divided
  by \\n - 1\\ for \\n\\ samples; and
  [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md) and
  [`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md)
  follow `vegan`, which also divides by \\n - 1\\ when any distance is 4
  or more.
  [`diffusion_map()`](https://cmmr.github.io/mieco/reference/diffusion_map.md)
  gives the eigenvalues of its transition matrix. `NA` for
  [`mds()`](https://cmmr.github.io/mieco/reference/mds.md),
  [`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md),
  [`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md), and
  [`umap()`](https://cmmr.github.io/mieco/reference/umap.md), which have
  no eigenvalues.

- `prop`: The proportion of the total variance (or inertia) that each
  axis explains. Unlike `eig`, it is comparable between methods, so use
  it to label axes. `NA` where it isn't defined.

Attributes particular to the method follow them, and last `.mieco`, with
the ordination's title for
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
[`print()`](https://rdrr.io/r/base/print.html): the method's name, and
for the methods that take distances, the distance matrix's title, such
as "Principal Coordinates Analysis of Bray-Curtis Dissimilarity" (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)). The matrix
has class `"mieco"` (as well as `"matrix"`), so that
[`print()`](https://rdrr.io/r/base/print.html) lists the other
attributes by name rather than in full, and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
samples on the first two axes, labelled from the attributes, with any
loadings, constraints and centroids on top (see
[ord_plots](https://cmmr.github.io/mieco/reference/ord_plots.md)).
`plot(ord, "Species", iris)` colours the samples by a column of
metadata. Subsetting with `[`, or
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html), gives a
plain matrix or data frame without the attributes.

## Splitting an ordination

`split = "Body Site"` ordinates each level of that column of `data` on
its own: the distances between the level's samples, or its part of the
count table, as if there were no others. (A feature that none of its
samples has stays in the table, as zeros.)

- **The result** is a table of every level's scores, with the split
  column first. `as.data.frame(x, part = )` gives the other tables of
  every level too: the `axes` and their share of the variance, the
  `loadings`, the constraints (`biplot`), and `fit`, which has a row per
  level (R-squared, stress, ...).
  [`split_level()`](https://cmmr.github.io/mieco/reference/mieco_split.md)
  gives one level's ordination.

- **The axes of different levels are not the same axes.** Each
  ordination finds the directions in which its own samples differ, and
  their signs and (for
  [`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md),
  [`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md),
  [`umap()`](https://cmmr.github.io/mieco/reference/umap.md) and the
  like) rotation are arbitrary. What can be compared is the picture: how
  well groups separate, which samples stand apart, how much the first
  axes explain. To place the samples of every level on the same axes,
  ordinate them together, without `split`, and colour them by it.

- **A level with too few samples** for the method, or whose samples
  don't differ, has the `reason` in place of scores.

- **What is fitted to it follows.**
  [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md),
  [`ord_surface()`](https://cmmr.github.io/mieco/reference/ord_surface.md)
  and
  [`ord_biplot()`](https://cmmr.github.io/mieco/reference/ord_biplot.md)
  of a split ordination fit each level's variables or features to that
  level's axes, and give a split result, with p-values adjusted over the
  levels.

- **The plot**
  ([`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md))
  is a panel per level, with axes of its own, one colour per group in
  all, and one legend. `ellipses`, `hulls`, `spiders` and biplot arrows
  are each level's, and
  [`plot_envfit()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  and
  [`plot_contour()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  with `add = TRUE` draw over the panels.

## References

Anderson, M. J., & Willis, T. J. (2003). Canonical analysis of principal
coordinates: a useful method of constrained ordination for ecology.
*Ecology*, 84(2), 511-525.
[doi:10.1890/0012-9658(2003)084\[0511:CAOPCA\]2.0.CO;2](https://doi.org/10.1890/0012-9658%282003%29084%5B0511%3ACAOPCA%5D2.0.CO%3B2)

Anderson, M. J., Gorley, R. N., & Clarke, K. R. (2008). *PERMANOVA+ for
PRIMER: Guide to Software and Statistical Methods*. PRIMER-E, Plymouth.

## See also

[`lda()`](https://cmmr.github.io/mieco/reference/lda.md),
[`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md),
[`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md),
[`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md),
[`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md)

## Examples

``` r
    # CAP of iris, from Bray-Curtis distances.
    dm  <- bray(iris[, 1:4])
    ord <- capda(dm, 'Species', iris, permutations = 99)
    ord
#> # A matrix: 150 samples × 2 axes
#> # Discriminant Canonical Analysis of Principal Coordinates of Bray-Curtis Dissimilarity
#> # % of variance: 56.8, 43.2
#>    CAP1   CAP2
#>  1 9.18 -0.559
#>  2 8.34 -0.369
#>  3 9.77 -0.927
#>  4 9.23 -0.406
#>  5 9.48 -0.905
#>  6 8.06  0.705
#>  7 9.54 -1.15
#>  8 8.59 -0.53
#>  9 9.05  0.704
#> 10 8.66 -0.164
#> # … 140 more samples
#> # Use print(x, n = ...) to see more samples
#> # Attributes: method, eig, prop, n_pcoa_axes, success, loo_table, loo_class,
#> #   trace_stat, p_value, n_perm, trace_perm, scaling, groups
    plot(ord, 'Species', iris)


    # The number of PCoA axes chosen, and the classification success.
    attr(ord, 'n_pcoa_axes')
#> [1] 12
    attr(ord, 'success')
#>    n_pcoa_axes   overall setosa versicolor virginica
#> 1            1 0.9200000      1       0.86      0.90
#> 2            2 0.9133333      1       0.84      0.90
#> 3            3 0.9333333      1       0.84      0.96
#> 4            4 0.9533333      1       0.90      0.96
#> 5            5 0.9533333      1       0.92      0.94
#> 6            6 0.9733333      1       0.94      0.98
#> 7            7 0.9733333      1       0.94      0.98
#> 8            8 0.9733333      1       0.92      1.00
#> 9            9 0.9666667      1       0.92      0.98
#> 10          10 0.9666667      1       0.92      0.98
#> 11          11 0.9600000      1       0.92      0.96
#> 12          12 0.9800000      1       0.94      1.00
#> 13          13 0.9733333      1       0.92      1.00
#> 14          14 0.9733333      1       0.92      1.00
#> 15          15 0.9733333      1       0.92      1.00
#> 16          16 0.9733333      1       0.92      1.00
#> 17          17 0.9800000      1       0.94      1.00
#> 18          18 0.9600000      1       0.92      0.96
#> 19          19 0.9733333      1       0.94      0.98
#> 20          20 0.9666667      1       0.92      0.98
#> 21          21 0.9600000      1       0.94      0.94
#> 22          22 0.9600000      1       0.94      0.94
#> 23          23 0.9600000      1       0.94      0.94
#> 24          24 0.9600000      1       0.94      0.94
#> 25          25 0.9600000      1       0.94      0.94
#> 26          26 0.9600000      1       0.94      0.94
#> 27          27 0.9600000      1       0.94      0.94
#> 28          28 0.9533333      1       0.92      0.94
#> 29          29 0.9533333      1       0.92      0.94
#> 30          30 0.9533333      1       0.94      0.92
#> 31          31 0.9533333      1       0.94      0.92
#> 32          32 0.9533333      1       0.94      0.92
#> 33          33 0.9533333      1       0.94      0.92
#> 34          34 0.9533333      1       0.94      0.92
#> 35          35 0.9533333      1       0.94      0.92
#> 36          36 0.9533333      1       0.94      0.92
#> 37          37 0.9533333      1       0.94      0.92
#> 38          38 0.9600000      1       0.94      0.94
#> 39          39 0.9533333      1       0.94      0.92
#> 40          40 0.9533333      1       0.94      0.92
#> 41          41 0.9533333      1       0.94      0.92
#> 42          42 0.9533333      1       0.94      0.92
#> 43          43 0.9533333      1       0.94      0.92
#> 44          44 0.9533333      1       0.94      0.92
#> 45          45 0.9533333      1       0.94      0.92
#> 46          46 0.9533333      1       0.94      0.92
#> 47          47 0.9400000      1       0.94      0.88
#> 48          48 0.9400000      1       0.94      0.88
#> 49          49 0.9400000      1       0.94      0.88
#> 50          50 0.9400000      1       0.94      0.88
    attr(ord, 'loo_table')
#>             loo_class
#> group        setosa versicolor virginica
#>   setosa         50          0         0
#>   versicolor      0         47         3
#>   virginica       0          0        50

    # The squared canonical correlations, and the permutation test.
    attr(ord, 'eig')
#> [1] 0.9770187 0.7435562
    attr(ord, 'p_value')
#> [1] 0.01
```
