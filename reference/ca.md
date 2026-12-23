# Correspondence Analysis (CA)

Unconstrained ordination of samples from their feature abundances in the
chi-square metric. Gives the same results as `vegan::ca()`, computed
straight from sparse input without forming any \\n \times n\\ or dense
table, so it takes far less time and memory for large datasets.
[`cca()`](https://cmmr.github.io/mieco/reference/cca.md) is its
constrained form, canonical correspondence analysis.

## Usage

``` r
ca(
  counts,
  margin = 1L,
  n_axes = 3L,
  data = NULL,
  split = NULL,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of non-negative feature abundances (samples
  \\\times\\ features), or any of the table types listed under "Input
  Types". Every sample must have at least one non-zero abundance.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- n_axes:

  The number of axes to return. Default: `3`. Reduced, with a warning,
  to the number of axes with positive eigenvalues, which is at most
  \\n - 1\\ for \\n\\ samples.

- data:

  Sample metadata: a data frame with one row per sample, holding the
  columns named in `groups` or `formula`. Rows are matched to the
  samples in `counts` by row name, and rows for other samples are
  ignored; without row names, they must be in the same order as the
  samples. Default: `NULL`. Samples with a missing value (`NA`) in a
  variable the call uses are left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- split:

  To make a separate ordination of each level of a column of `data`
  (each body site, say): its name, or one value per sample. The result
  then has the scores of every level, and its plot a panel per level:
  see "Splitting an ordination" below. `NULL` (the default) for one
  ordination of all the samples.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A numeric matrix with one row per sample and one column per axis, named
`"CA1"`, `"CA2"`, etc., as described in "Ordination result" below. The
values are `vegan`'s site scores in scaling 2: what
`vegan::scores(vegan::ca(counts), display = "sites")` returns and what
`phyloseq::plot_ordination()` plots. Its attributes are:

- `method`: `"ca"`.

- `eig`: The eigenvalue (inertia) of each axis.

- `prop`: The proportion of the total inertia that each axis explains,
  `eig / trace`. `vegan`'s "Proportion Explained".

- `trace`: The total inertia: Pearson's chi-square statistic of the
  table divided by its grand total (`vegan`'s `tot.chi`), which is also
  the sum of all the eigenvalues.

- `loadings`: The species scores: one row per feature and one column per
  axis, `vegan::scores(x, display = "species")` (scaling 2). Features
  with no observations get `0`. `plot(x, scaling = 1)` (or `3`) draws
  `vegan`'s other scalings.

- `weights`: Each sample's weight, its share of the table's grand total
  (summing to 1), named by sample:
  `vegan::weights(x, display = "sites")`.
  [plot()](https://cmmr.github.io/mieco/reference/ord_plots.md) uses
  them for the centres and covariances of its group `ellipses` and
  `spiders`, as `vegan`'s `ordiellipse()` and `ordispider()` do.

## Details

**Method**

With \\P\\ the table divided by its grand total, and \\r\\ and \\c\\ its
row and column sums (the sample and feature weights), correspondence
analysis (Legendre & Legendre 2012, §9.2; Greenacre 2007) finds the
principal components of the matrix of chi-square residuals \\\bar{Q} =
D_r^{-1/2} (P - rc^T) D_c^{-1/2}\\. With \\\bar{Q} = U \Sigma V^T\\, the
eigenvalues are the squared singular values, the site scores (scaling 2)
are \\D_r^{-1/2} U\\, and the species scores are \\D_c^{-1/2} V
\Sigma\\.

The axes come from block Lanczos iteration, which needs only products of
\\\bar{Q}\\ with a few vectors at a time. \\\bar{Q}\\ is a sparse matrix
less a rank-one term, so these are computed in parallel from the table's
non-zero values alone, and a sparse table is never made dense. `ca()`
shares this solver with
[`cca()`](https://cmmr.github.io/mieco/reference/cca.md): `ca(counts)`
gives the same scores, eigenvalues and loadings as `cca(counts)` with no
constraints.

**CA or PCA?**

Correspondence analysis assumes that each species responds unimodally to
the underlying gradients, peaking at some optimum; PCA assumes linear
responses. Over long gradients, where many species are absent from much
of the range, CA suits better; over short ones, PCA of transformed
abundances (`pca(counts, norm = 'hellinger')`) is often preferred
(Legendre & Gallagher 2001). The chi-square metric gives rare species a
large weight, so CA can be sensitive to them. CA axes of long gradients
can also show an "arch" (the second axis a curved function of the
first), which [`dca()`](https://cmmr.github.io/mieco/reference/dca.md)
flattens out.

**Matching other software**

`ca()` gives the same site scores, eigenvalues, inertia and species
scores as `vegan::ca(counts)` and `vegan::cca(counts)` (scaling 2), and
as `skbio.stats.ordination.ca()` in scaling 2, up to the signs of the
axes. `ade4::dudi.coa()` gives the same eigenvalues; its `$l1` (row
scores of unit weighted variance) are `ca()`'s scores, and its `$co`
(column principal coordinates) are `ca()`'s loadings. Samples with no
observations are an error, as in `vegan` and `ade4`; features with no
observations have no weight, and get loadings of 0.

**Same names in other packages**

`vegan::ca()` and `ca::ca()` share their name with mieco's `ca()`, and
whichever package was attached last masks the other's. Write
`mieco::ca()`, or use
[`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md),
which always runs mieco's, to be sure. `ade4::dudi.coa()` computes the
same analysis under another name.

**Axis signs and reproducibility**

An eigenvector's sign is arbitrary, so different software can return
mirror images of the same axis. `ca()` flips each axis so that its
largest score in absolute value is positive, and flips the loadings with
it. Results are identical from run to run and for any number of `cpus`.

## Ordination result

Every ordination function
([`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md),
[`pca()`](https://cmmr.github.io/mieco/reference/pca.md),
[`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md),
[`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md),
[`capda()`](https://cmmr.github.io/mieco/reference/capda.md),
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

Legendre, P., & Gallagher, E. D. (2001). Ecologically meaningful
transformations for ordination of species data. *Oecologia*, 129(2),
271-280.
[doi:10.1007/s004420100716](https://doi.org/10.1007/s004420100716)

Legendre, P., & Legendre, L. (2012). *Numerical Ecology* (3rd ed.).
Elsevier.

Greenacre, M. (2007). *Correspondence Analysis in Practice* (2nd ed.).
Chapman & Hall/CRC.

## See also

[`cca()`](https://cmmr.github.io/mieco/reference/cca.md),
[`dca()`](https://cmmr.github.io/mieco/reference/dca.md),
[`pca()`](https://cmmr.github.io/mieco/reference/pca.md),
[`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md)

## Examples

``` r
    ord <- ca(ex_counts)
    ord
#> # A matrix: 4 samples × 3 axes
#> # Correspondence Analysis
#> # % of variance: 45.7, 44.4, 9.9
#>           CA1    CA2      CA3
#> Saliva -0.42  -1.08   2.44
#> Gums   -0.429 -1.06  -0.954
#> Nose   -0.637  1.19   0.00649
#> Stool   1.9    0.178 -0.00426
#> # Attributes: method, eig, prop, trace, loadings, weights
    plot(ord)
#> Plotting with plot_scatter(). Also available for this object: plot_rank().

    attr(ord, 'prop')
#> [1] 0.4572664 0.4438732 0.0988604
    attr(ord, 'loadings')
#>                          CA1        CA2          CA3
#> Streptococcus     -0.4296509 -1.0137262 -0.369402219
#> Bacteroides        1.8702877  0.1688034 -0.002472142
#> Corynebacterium   -0.6322395  1.1894747  0.006469576
#> Haemophilus       -0.4158056 -1.0512969  1.318110835
#> Propionibacterium -0.6356429  1.1736266  0.012306620
#> Staphylococcus    -0.6257849  1.1777719  0.002410954

    # The same as cca() without constraints.
    all.equal(unclass(ord), unclass(cca(ex_counts)), check.attributes = FALSE)
#> [1] TRUE
```
