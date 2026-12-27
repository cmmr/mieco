# Distance-based Ordination

Runs any of mieco's distance-based ordination methods by name, as
[`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md) does
for beta diversity metrics and
[`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md)
does for statistical tests. Compute the distances once with
[`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md) (or a
metric's own function, such as
[`bray()`](https://cmmr.github.io/mieco/reference/bray.md)), then pass
them to `dist_ord()` and
[`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md).

## Usage

``` r
dist_ord(
  dm,
  method,
  groups = NULL,
  data = NULL,
  given = NULL,
  ...,
  formula = NULL,
  split = NULL
)
```

## Arguments

- dm:

  The distances to ordinate: a `dist` object such as from
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md), or
  a symmetric matrix of distances. Every method listed by
  [`list_dist_ords()`](https://cmmr.github.io/mieco/reference/dist_ords.md)
  takes distances.

- method:

  The name of an ordination method: `"capda"`, `"capscale"`, `"dbrda"`,
  `"diffusion_map"`, `"isomap"`, `"largevis"`, `"mds"`, `"nmds"`,
  `"pacmap"`, `"pcoa"`, `"phate"`, `"tsne"`, or `"umap"`. Flexible
  matching is supported (see below). Programmatic access via
  [`list_dist_ords()`](https://cmmr.github.io/mieco/reference/dist_ords.md).

- groups:

  For a method with a model of the samples, the variables that constrain
  the ordination: one or more column names of `data`, as in
  `dist_ord(dm, 'dbrda', c('ph', 'site'), meta)`, or one vector with a
  value per sample. Several names are an additive model. A supervised
  method takes one grouping. Not used by the others: see **The design**
  below. Default: `NULL`.

- data:

  The sample metadata that `groups` and `given` name columns of: a data
  frame with a row per sample, matched to the samples of `dm` by row
  name. Default: `NULL`. Samples with a missing value (`NA`) in a
  variable the call uses are left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- given:

  Column names of `data` whose effect is removed before the ordination
  is constrained by `groups` (a partial analysis; in a formula,
  `Condition()`). For the methods whose design is `"model"`. Default:
  `NULL`.

- ...:

  Further arguments for the method's function, such as `n_axes`, `seed`,
  `cpus`, or `pcoa`'s `correction`. Each method keeps its own defaults;
  see [`capda()`](https://cmmr.github.io/mieco/reference/capda.md),
  [`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md),
  [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md),
  [`diffusion_map()`](https://cmmr.github.io/mieco/reference/diffusion_map.md),
  [`isomap()`](https://cmmr.github.io/mieco/reference/isomap.md),
  [`largevis()`](https://cmmr.github.io/mieco/reference/largevis.md),
  [`mds()`](https://cmmr.github.io/mieco/reference/mds.md),
  [`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md),
  [`pacmap()`](https://cmmr.github.io/mieco/reference/pacmap.md),
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md),
  [`phate()`](https://cmmr.github.io/mieco/reference/phate.md),
  [`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md), and
  [`umap()`](https://cmmr.github.io/mieco/reference/umap.md). `seed` is
  ignored by the methods that have no random parts (`capscale`, `dbrda`,
  `diffusion_map`, `isomap` and `pcoa`), so the same further arguments
  can be given to every method.

- formula:

  Instead of `groups` and `given`, for a model with interactions or
  transformed variables: a one-sided formula over the columns of `data`,
  such as `~ ph * site + Condition(batch)`. See
  [mieco_formula](https://cmmr.github.io/mieco/reference/mieco_formula.md)
  for what a formula may hold. Give it by name. Default: `NULL`.

- split:

  To make a separate ordination of each level of a column of `data`
  (each body site, say): its name, or one value per sample. The result
  then has the scores of every level, and its plot a panel per level:
  see "Splitting an ordination" below. `NULL` (the default) for one
  ordination of all the samples.

## Value

The method's result, as described in "Ordination result" below.
`dist_ord(dm, 'pcoa', ...)` is the same as `pcoa(dm, ...)`.

## Details

**List of Ordination Methods**

|  |  |
|----|----|
| Option / Function Name | Method Name |
| `capda` | Discriminant Canonical Analysis of Principal Coordinates (CAP), supervised |
| `capscale` | Constrained Analysis of Principal Coordinates |
| `dbrda` | Distance-based Redundancy Analysis (db-RDA) |
| `diffusion_map` | Diffusion Map |
| `isomap` | Isometric Feature Mapping (Isomap) |
| `largevis` | LargeVis (superseded by UMAP) |
| `mds` | Metric Multidimensional Scaling (MDS) |
| `nmds` | Non-metric Multidimensional Scaling (NMDS) |
| `pacmap` | Pairwise Controlled Manifold Approximation (PaCMAP) |
| `pcoa` | Principal Coordinates Analysis (PCoA) |
| `phate` | Potential of Heat-diffusion for Affinity-based Trajectory Embedding (PHATE) |
| `tsne` | t-distributed Stochastic Neighbor Embedding (t-SNE) |
| `umap` | Uniform Manifold Approximation and Projection (UMAP) |

[`pca()`](https://cmmr.github.io/mieco/reference/pca.md),
[`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
[`cca()`](https://cmmr.github.io/mieco/reference/cca.md),
[`ca()`](https://cmmr.github.io/mieco/reference/ca.md) and
[`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md) ordinate a
count table rather than distances, so they are run by
[`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md), or
called directly. PCA is PCoA of Euclidean distances:
`dist_ord(euclidean(counts), 'pcoa')` gives the same scores as
`pca(counts)`, up to each axis's sign, but
[`pca()`](https://cmmr.github.io/mieco/reference/pca.md) also returns
the features' loadings and never forms the distance matrix.
[`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md) and
mieco's other tests are run by
[`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md).

Default numbers of axes differ: `n_axes = 3` for the methods whose axes
have eigenvalues (`capscale`, `dbrda`, `diffusion_map`, `isomap`,
`pcoa`, and [`pca()`](https://cmmr.github.io/mieco/reference/pca.md) and
[`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md); `capda`
returns up to 3, and at most one fewer than the number of groups), and
`n_axes = 2` for those that fit a layout in a fixed number of dimensions
(`largevis`, `mds`, `nmds`, `pacmap`, `phate`, `tsne`, and `umap`).

**The design**

Each method's `design`, in
[`list_dist_ords()`](https://cmmr.github.io/mieco/reference/dist_ords.md),
says what it needs to know about the samples, so that code can run any
method without knowing it.

- `"none"` : No `groups` or `given` (`pcoa`, `nmds`, `umap`, and the
  other unconstrained methods).

- `"groups"` : One grouping, as `groups` (`capda`).

- `"model"` : One or more variables as `groups`, and optionally `given`
  (`dbrda`, `capscale`).
  `dist_ord(dm, 'dbrda', c('ph', 'site'), meta, given = 'batch')` is the
  model `~ ph + site + Condition(batch)`.

Giving a method an argument its design doesn't take is an error.

**Flexible name matching**

Case insensitive and partial matching, ignoring anything but letters.
E.g. `method = 'PCoA'` or `'principal coord'` selects `pcoa`. Common
other names also work: `'PCO'`, `'cmdscale'`, or `'classical MDS'` for
`pcoa`; `'MDS'` or `'metric MDS'` for `mds`; `'non-metric MDS'`,
`'metaMDS'`, `'monoMDS'`, or `'isoMDS'` for `nmds`;
`'isometric mapping'` for `isomap`; `'Rtsne'`, `'bhtsne'`, or
`'Barnes-Hut t-SNE'` for `tsne`; `'uwot'` for `umap`; `'lvish'` (uwot's
name) for `largevis`; `'PaCMAP'` for `pacmap`; and `'diffusion map'`,
`'diffmap'` (scanpy's name) or `'dmap'` for `diffusion_map`. `'dbRDA'`
or `'distance-based RDA'` select `dbrda`, and `'CAP'` selects `capscale`
(but `'CA'` names
[`ca()`](https://cmmr.github.io/mieco/reference/ca.md), which takes a
count table). `'CAPdiscrim'` (BiodiversityR's name) or
`'discriminant CAP'` select `capda`, Anderson & Willis's discriminant
CAP.

Finished code should always use the full primary option name to avoid
ambiguity with future additions to the list of methods.

**Same names in other packages**

`ape::pcoa()`, `vegan::pca()`, `vegan::dbrda()`, `vegan::capscale()`,
`vegan::isomap()` (whose `k` is the number of neighbours, not axes),
`uwot::umap()` and `phateR::phate()` share names with mieco's functions,
and whichever package was attached last masks the other's. Write
[`mieco::pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md) and so
on, or use `dist_ord()`, which always runs mieco's, to be sure.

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
and so `dist_ord()`) returns the same kind of object: a numeric matrix
with one row per sample and one column per axis, so that it can go
straight into a data frame. Rows are named after the samples, when the
input has names. Columns are named after the method: `"PCoA1"`, `"PC1"`,
`"RPCA1"`, `"dbRDA1"` or `"CAP1"` (then `"MDS1"` for unconstrained
axes), `"MDS1"`, `"NMDS1"`, `"Isomap1"`, `"DCA1"`, `"TSNE1"`, `"UMAP1"`,
`"DC1"`, and so on.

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

## See also

[`capda()`](https://cmmr.github.io/mieco/reference/capda.md),
[`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md),
[`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md),
[`diffusion_map()`](https://cmmr.github.io/mieco/reference/diffusion_map.md),
[`isomap()`](https://cmmr.github.io/mieco/reference/isomap.md),
[`largevis()`](https://cmmr.github.io/mieco/reference/largevis.md),
[`mds()`](https://cmmr.github.io/mieco/reference/mds.md),
[`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md),
[`pacmap()`](https://cmmr.github.io/mieco/reference/pacmap.md),
[`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md),
[`phate()`](https://cmmr.github.io/mieco/reference/phate.md),
[`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md),
[`umap()`](https://cmmr.github.io/mieco/reference/umap.md),
[`list_dist_ords()`](https://cmmr.github.io/mieco/reference/dist_ords.md);
[`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md) for
[`pca()`](https://cmmr.github.io/mieco/reference/pca.md),
[`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
[`cca()`](https://cmmr.github.io/mieco/reference/cca.md),
[`ca()`](https://cmmr.github.io/mieco/reference/ca.md) and
[`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md), which take a
count table;
[`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md) for
mieco's tests.

## Examples

``` r
    dm  <- bray(iris[, 1:4])
    ord <- dist_ord(dm, 'pcoa')
    plot(ord, 'Species', iris)

    ord
#> # A matrix: 150 samples × 3 axes
#> # Principal Coordinates Analysis of Bray-Curtis Dissimilarity
#> # % of variance: 89.0, 9.3, 2.9
#>    PCoA1   PCoA2    PCoA3
#>  1 0.169 -0.0259 -0.00505
#>  2 0.171  0.0235  0.0308
#>  3 0.187 -0.0032  0.0322
#>  4 0.18   0.0113  0.0372
#>  5 0.176 -0.03   -0.00613
#>  6 0.136 -0.0398 -0.0431
#>  7 0.186 -0.0182  0.0156
#>  8 0.167 -0.0165  0.00287
#>  9 0.194  0.0406  0.0413
#> 10 0.171  0.011   0.0286
#> # … 140 more samples
#> # Use print(x, n = ...) to see more samples
#> # Attributes: method, eig, prop, trace, correction, constant
    str(ord)
#>  'mieco' num [1:150, 1:3] 0.169 0.171 0.187 0.18 0.176 ...
#>  - attr(*, "dimnames")=List of 2
#>   ..$ : NULL
#>   ..$ : chr [1:3] "PCoA1" "PCoA2" "PCoA3"
#>  - attr(*, "method")= chr "pcoa"
#>  - attr(*, "eig")= num [1:3] 2.3473 0.2459 0.0766
#>  - attr(*, "prop")= num [1:3] 0.8901 0.0932 0.0291
#>  - attr(*, "trace")= num 2.64
#>  - attr(*, "correction")= chr "none"
#>  - attr(*, "constant")= num 0
#>  - attr(*, ".mieco")=List of 5
#>   ..$ fn     : chr "pcoa"
#>   ..$ kind   : chr "ord"
#>   ..$ title  : chr "Principal Coordinates Analysis of Bray-Curtis Dissimilarity"
#>   ..$ plots  : chr "scatter"
#>   ..$ history:List of 2
#>   .. ..$ :List of 2
#>   .. .. ..$ fn     : chr "bray"
#>   .. .. ..$ omitted: chr "counts"
#>   .. ..$ :List of 1
#>   .. .. ..$ fn: chr "pcoa"

    # Constrained by one variable, with another's effect removed first.
    meta <- transform(iris, size = Sepal.Length > 5.8)
    ord  <- dist_ord(dm, 'dbrda', 'Species', meta, given = 'size')
    attr(ord, 'prop')
#> [1] 0.74776733 0.05324625 0.14933856
```
