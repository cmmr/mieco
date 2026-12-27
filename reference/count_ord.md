# Count Table Ordination

Runs any of mieco's ordination methods that take a count table by name,
as [`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md)
does for the methods that take distances.

## Usage

``` r
count_ord(
  counts,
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

- counts:

  A numeric matrix of count data (samples \\\times\\ features).
  Typically contains absolute abundances (integer counts), though
  proportions are also accepted.

- method:

  The name of an ordination method: `"ca"`, `"cca"`, `"dca"`, `"dpcoa"`,
  `"lda"`, `"oplsda"`, `"pca"`, `"plsda"`, `"rda"`, `"rpca"`,
  `"rpca_phylo"`, or `"splsda"`. Flexible matching is supported (see
  below). Programmatic access via
  [`list_count_ords()`](https://cmmr.github.io/mieco/reference/count_ords.md).

- groups:

  For a method with a model of the samples, the variables that constrain
  the ordination: one or more column names of `data`, as in
  `count_ord(counts, 'rda', c('ph', 'site'), meta)`, or one vector with
  a value per sample. Several names are an additive model. A supervised
  method takes one grouping. Not used by the others: see **The design**
  below. Default: `NULL`.

- data:

  The sample metadata that `groups` and `given` name columns of: a data
  frame with a row per sample, matched to the samples of `counts` by row
  name. Default: `NULL`. Samples with a missing value (`NA`) in a
  variable the call uses are left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- given:

  Column names of `data` whose effect is removed before the ordination
  is constrained by `groups` (a partial analysis; in a formula,
  `Condition()`). For the methods whose design is `"model"`. Default:
  `NULL`.

- ...:

  Further arguments for the method's function, such as `n_axes`,
  `margin`, `cpus`,
  [`pca()`](https://cmmr.github.io/mieco/reference/pca.md)'s `norm`,
  `pseudocount`, and `scale`,
  [`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md)'s
  `n_features`,
  [`rpca_phylo()`](https://cmmr.github.io/mieco/reference/rpca_phylo.md)'s
  `tree`, or
  [`dpcoa()`](https://cmmr.github.io/mieco/reference/dpcoa.md)'s `tree`
  or `taxa_dm`. Each method keeps its own defaults; see
  [`ca()`](https://cmmr.github.io/mieco/reference/ca.md),
  [`cca()`](https://cmmr.github.io/mieco/reference/cca.md),
  [`dca()`](https://cmmr.github.io/mieco/reference/dca.md),
  [`dpcoa()`](https://cmmr.github.io/mieco/reference/dpcoa.md),
  [`lda()`](https://cmmr.github.io/mieco/reference/lda.md),
  [`oplsda()`](https://cmmr.github.io/mieco/reference/oplsda.md),
  [`pca()`](https://cmmr.github.io/mieco/reference/pca.md),
  [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md),
  [`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
  [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md),
  [`rpca_phylo()`](https://cmmr.github.io/mieco/reference/rpca_phylo.md),
  and [`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md).
  `seed` is ignored by the methods that have no random parts (all but
  [`cca()`](https://cmmr.github.io/mieco/reference/cca.md), whose
  adjusted \\R^2\\ is found by permutation), so the same further
  arguments can be given to every method.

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
`count_ord(counts, 'pca', ...)` is the same as `pca(counts, ...)`.

## Details

**List of Ordination Methods**

|  |  |
|----|----|
| Option / Function Name | Method Name |
| `ca` | Correspondence Analysis (CA) |
| `cca` | Canonical Correspondence Analysis (CCA), constrained |
| `dca` | Detrended Correspondence Analysis (DCA); prefer [`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md) |
| `dpcoa` | Double Principal Coordinate Analysis (DPCoA) (needs `tree` or `taxa_dm`) |
| `lda` | Linear Discriminant Analysis (LDA), supervised |
| `oplsda` | Orthogonal PLS Discriminant Analysis (OPLS-DA), supervised |
| `pca` | Principal Component Analysis (PCA) |
| `plsda` | Partial Least Squares Discriminant Analysis (PLS-DA), supervised |
| `rda` | Redundancy Analysis (RDA), constrained |
| `rpca` | Robust Aitchison PCA |
| `rpca_phylo` | Phylogenetic Robust Aitchison PCA (needs `tree`) |
| `splsda` | Sparse PLS Discriminant Analysis (sPLS-DA), supervised |

`rda` is constrained by sample metadata, given as further arguments:
`count_ord(counts, 'rda', 'treatment', meta)` is
`rda(counts, 'treatment', meta)`. Without them, it is a PCA. `cca` is
constrained the same way; without constraints, it is a correspondence
analysis. `lda`, `plsda`, `oplsda` and `splsda` need the groups to
separate, given the same way:
`count_ord(counts, 'plsda', 'treatment', meta)` is
`plsda(counts, 'treatment', meta)`. `oplsda` takes `n_orthogonal` rather
than `n_axes`. `rpca_phylo` needs a phylogenetic tree:
`count_ord(counts, 'rpca_phylo', tree = tree)`, and so does `dpcoa` (or
the dissimilarities among the taxa, `taxa_dm`):
`count_ord(counts, 'dpcoa', tree = tree)`.

Methods that ordinate distances, such as
[`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md) and
[`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md), are run by
[`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md).

**The design**

Each method's `design`, in
[`list_count_ords()`](https://cmmr.github.io/mieco/reference/count_ords.md),
says what it needs to know about the samples, so that code can run any
method without knowing it.

- `"none"` : No `groups` or `given` (`pca`, `ca`, `dca`, `rpca`,
  `rpca_phylo`, `dpcoa`).

- `"groups"` : One grouping, as `groups` (`lda`, `plsda`, `oplsda`,
  `splsda`).

- `"model"` : One or more variables as `groups`, and optionally `given`
  (`rda`, `cca`).
  `count_ord(counts, 'rda', c('ph', 'site'), meta, given = 'batch')` is
  the model `~ ph + site + Condition(batch)`.

Giving a method an argument its design doesn't take is an error. The
`tree` column of
[`list_count_ords()`](https://cmmr.github.io/mieco/reference/count_ords.md)
says which methods take a phylogenetic tree: `rpca_phylo`, which needs
it, and `dpcoa`, which needs it or `taxa_dm`.

**Flexible name matching**

Case insensitive and partial matching, ignoring anything but letters.
E.g. `method = 'PCA'` or `'principal comp'` selects `pca`. Common other
names also work: `'prcomp'` for `pca`; `'redundancy analysis'`,
`'tbRDA'`, or `'transformation-based RDA'` for `rda`;
`'canonical correspondence analysis'` or
`'constrained correspondence analysis'` for `cca`;
`'correspondence analysis'` for `ca`; and `'robust PCA'`, `'DEICODE'`,
or `'gemelli'` for `rpca`; `'phylogenetic RPCA'`, `'phylo-RPCA'`, or
`'phylogenetic DEICODE'` for `rpca_phylo`; `'DPCoA'` or
`'double principal coordinate analysis'` for `dpcoa`; and `'PLS-DA'`,
`'PLS'`, or `'partial least squares discriminant analysis'` for `plsda`;
and `'LDA'` or `'linear discriminant analysis'` for `lda`; and
`'OPLS-DA'`, `'OPLS'`, or `'orthogonal PLS-DA'` for `oplsda`; and
`'sPLS-DA'`, `'sparse PLS-DA'`, or
`'sparse partial least squares discriminant analysis'` for `splsda`.
`'CA'` selects `ca`, `'CCA'` selects `cca`, and `'DCA'` or `'decorana'`
selects `dca`.

Finished code should always use the full primary option name to avoid
ambiguity with future additions to the list of methods.

**Same names in other packages**

`vegan::pca()`, `vegan::rda()`, `vegan::cca()` and `vegan::ca()` (and
`ca::ca()`) share their names with mieco's
[`pca()`](https://cmmr.github.io/mieco/reference/pca.md),
[`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
[`cca()`](https://cmmr.github.io/mieco/reference/cca.md) and
[`ca()`](https://cmmr.github.io/mieco/reference/ca.md), as
`ade4::dpcoa()` does with
[`dpcoa()`](https://cmmr.github.io/mieco/reference/dpcoa.md),
`mixOmics::plsda()` and `caret::plsda()` do with
[`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md),
`mixOmics::splsda()` with
[`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md) and
[`MASS::lda()`](https://rdrr.io/pkg/MASS/man/lda.html) with
[`lda()`](https://cmmr.github.io/mieco/reference/lda.md), and whichever
package was attached last masks the other's. Write
[`mieco::pca()`](https://cmmr.github.io/mieco/reference/pca.md) and so
on, or use `count_ord()`, which always runs mieco's, to be sure.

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

[`ca()`](https://cmmr.github.io/mieco/reference/ca.md),
[`cca()`](https://cmmr.github.io/mieco/reference/cca.md),
[`dca()`](https://cmmr.github.io/mieco/reference/dca.md),
[`dpcoa()`](https://cmmr.github.io/mieco/reference/dpcoa.md),
[`lda()`](https://cmmr.github.io/mieco/reference/lda.md),
[`oplsda()`](https://cmmr.github.io/mieco/reference/oplsda.md),
[`pca()`](https://cmmr.github.io/mieco/reference/pca.md),
[`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md),
[`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
[`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md),
[`rpca_phylo()`](https://cmmr.github.io/mieco/reference/rpca_phylo.md),
[`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md),
[`list_count_ords()`](https://cmmr.github.io/mieco/reference/count_ords.md);
[`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md) for
the methods that take distances.

## Examples

``` r
    ord <- count_ord(ex_counts, 'pca', norm = 'clr', pseudocount = 1)
    ord
#> # A matrix: 4 samples × 3 axes
#> # Principal Component Analysis
#> # % of variance: 60.8, 37.7, 1.4
#>          PC1   PC2      PC3
#> Saliva -3.53 -1.34  0.879
#> Gums   -3.69 -1.38 -0.861
#> Nose    6.05 -2.66 -0.0108
#> Stool   1.17  5.38 -0.00789
#> # Attributes: method, eig, prop, trace, loadings, norm, scale
    str(ord)
#>  'mieco' num [1:4, 1:3] -3.53 -3.69 6.05 1.17 -1.34 ...
#>  - attr(*, "dimnames")=List of 2
#>   ..$ : chr [1:4] "Saliva" "Gums" "Nose" "Stool"
#>   ..$ : chr [1:3] "PC1" "PC2" "PC3"
#>  - attr(*, "method")= chr "pca"
#>  - attr(*, "eig")= num [1:3] 21.35 13.249 0.505
#>  - attr(*, "prop")= num [1:3] 0.6082 0.3774 0.0144
#>  - attr(*, "trace")= num 35.1
#>  - attr(*, "loadings")= num [1:6, 1:3] -0.4926 -0.0683 0.4635 -0.564 0.3082 ...
#>   ..- attr(*, "dimnames")=List of 2
#>   .. ..$ : chr [1:6] "Streptococcus" "Bacteroides" "Corynebacterium" "Haemophilus" ...
#>   .. ..$ : chr [1:3] "PC1" "PC2" "PC3"
#>  - attr(*, "norm")= chr "clr"
#>  - attr(*, "scale")= logi FALSE
#>  - attr(*, ".mieco")=List of 6
#>   ..$ fn     : chr "pca"
#>   ..$ kind   : chr "ord"
#>   ..$ title  : chr "Principal Component Analysis"
#>   ..$ plots  : chr [1:2] "scatter" "rank"
#>   ..$ norm   : chr "clr"
#>   ..$ history:List of 1
#>   .. ..$ :List of 3
#>   .. .. ..$ fn     : chr "pca"
#>   .. .. ..$ args   :List of 2
#>   .. .. .. ..$ norm       : chr "clr"
#>   .. .. .. ..$ pseudocount: num 1
#>   .. .. ..$ omitted: chr "counts"

    # The same arguments for every method (but lda, plsda, oplsda and
    # splsda, which need groups, and rpca_phylo and dpcoa, which need a tree).
    no  <- c('dpcoa', 'lda', 'oplsda', 'plsda', 'rpca_phylo', 'splsda')
    ids <- setdiff(list_count_ords('id'), no)
    lapply(ids, function (m) attr(count_ord(ex_counts, m, n_axes = 2), 'prop'))
#> [[1]]
#> [1] 0.4572664 0.4438732
#> 
#> [[2]]
#> [1] 0.4572664 0.4438732
#> 
#> [[3]]
#> [1] NA NA
#> 
#> [[4]]
#> [1] 0.5428410 0.3713532
#> 
#> [[5]]
#> [1] 0.5428410 0.3713532
#> 
#> [[6]]
#> [1] 0.5737685 0.4262315
#> 

    ord <- count_ord(ex_counts, 'rpca_phylo', tree = ex_tree, n_axes = 2)
    ord <- count_ord(ex_counts, 'dpcoa', tree = ex_tree, n_axes = 2)

    count_ord(ex_counts, 'plsda', c('a', 'a', 'b', 'b'), n_axes = 1)
#> # A matrix: 4 samples × 1 axis
#> # Partial Least Squares Discriminant Analysis
#> # % of variance: 53.9
#>        PLSDA1
#> Saliva -1.34
#> Gums   -1.48
#> Nose    2.1
#> Stool   0.718
#> # Attributes: method, eig, prop, trace, loadings, weights, y_loadings, vip,
#> #   groups, centroids
```
