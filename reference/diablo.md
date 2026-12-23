# DIABLO: Multi-Block Sparse PLS Discriminant Analysis

Supervised integration of several tables measured on the same samples (a
microbiome, a metabolome, a host transcriptome, ...): for each table
("block"), sparse components that both separate known groups and agree
with the other blocks' components, each built from a chosen number of
features. DIABLO (Singh et al. 2019) is a multi-block
[`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md): sparse
generalized canonical correlation analysis (SGCCA; Tenenhaus et al.
2014) with the groups' dummy matrix as one more block. Gives the same
results as `mixOmics::block.splsda()`, computed straight from sparse
input without forming any dense table.

## Usage

``` r
diablo(
  counts,
  groups,
  data = NULL,
  n_features = NULL,
  design = 0.1,
  margin = 1L,
  norm = "none",
  pseudocount = "auto",
  scale = TRUE,
  n_axes = 2L,
  max_iters = 500L,
  tol = 1e-06,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A named list of two or more tables (one is allowed) over the same
  samples: count tables of any type mieco reads, or numeric matrices or
  data frames of other measurements (such as log intensities, which may
  be negative, with `norm = "none"`). When every table has sample names,
  the samples are matched by name (the first table's order is kept);
  otherwise they must be in the same order. Unnamed lists are named
  `"block1"`, `"block2"`, etc.

- groups:

  The group of each sample: a vector with one value per sample, or the
  name of a column of `data`. As for
  [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md).

- data:

  A data frame with a column named by `groups`, its rows matched to the
  samples by name (or in order). Samples with a missing value (`NA`) in
  a variable the call uses are left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- n_features:

  The number of features each block's components keep (`mixOmics`'
  `keepX`): a list with one element per block (matched by name, or in
  order), each one whole number for every component or one per
  component, or `NULL` for all of that block's features. A single vector
  applies to every block. Values above a block's number of features keep
  them all. Default: `NULL`, every feature.

- design:

  How strongly the blocks' components are linked to each other (each
  block's link to the groups is always 1): one number between 0 and 1
  for every pair of blocks, `"full"` (1) or `"null"` (0), or a symmetric
  matrix with one row and column per block (matched by name when it has
  names). Default: `0.1` (Singh et al. 2019's recommendation: mostly
  discrimination; see Details).

- margin, norm, pseudocount, scale:

  As for [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md):
  one value for every block, or a list (or vector) with one per block.
  `scale` scales each block's features to unit variance. A `pseudocount`
  of `"auto"` (the default) adds nothing to a block without zeros, else
  half its smallest value above zero, to two significant digits, and one
  message gives the blocks' values (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md));
  `NULL` is the same.

- n_axes:

  The number of components of every block (`mixOmics`' `ncomp`).
  Default: `2`, or the length of `n_features`' vectors when they give
  one value per component. Reduced to \\n - 1\\ for \\n\\ samples, or to
  the smallest block's number of features; and, with a warning, to the
  number of components that the blocks can fit.

- max_iters:

  The most iterations to run for each component (`mixOmics`' `max.iter`,
  which allows one more). Default: `500`.

- tol:

  The iterations for a component stop once the largest squared change in
  any block's (unit-length) weights is below `tol` (`mixOmics`' `tol`).
  Default: `1e-6`.

- cpus:

  How many threads to use. Results are the same for any number.

## Value

A list, a mieco result of kinds `diablo` and `model` (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md) and
[mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md)):

- `scores`: a named list with one ordination per block (see "Ordination
  result" below), columns `"DIABLO1"`, `"DIABLO2"`, etc.: the block's
  components (`mixOmics`' `variates`), so that
  `plot(res$scores$metabolome)` plots one block. Each has
  [`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md)'s
  attributes: `method` (`"diablo"`), `eig`, `prop`, `trace`, `loadings`,
  `weights` (`mixOmics`' `loadings`), `y_loadings` (the block's
  regression of the groups' dummy matrix on its scores, for prediction),
  `groups`, `centroids`, `selected`, `center`, `scale`, `norm`,
  `pseudocount`; and `feature_cor` (the correlation of each selected
  feature with the block's components: `mixOmics::plotVar()`'s
  coordinates) and `group_means` (each selected feature's mean in each
  group, in the normalized table).

- `design`: the design matrix used, with a row and column for the groups
  (`"Y"`).

- `y_weights`, `y_scores`: the weights and components of the groups'
  dummy matrix (`mixOmics`' `loadings$Y`, `variates$Y`).

- `block_weights`: a matrix with one row per block and one column per
  component: the correlation of each block's component with the groups'
  (`mixOmics`' `weights`). Their means over the components weight the
  blocks' votes in [`predict()`](https://rdrr.io/r/stats/predict.html)
  (see **Predictions**).

- `correlation`: an array, blocks \\\times\\ blocks \\\times\\
  components, of the correlations between the blocks' components.

- `n_iters`: the iterations run for each component.

The list's attribute `method` is `"diablo"`, and its title is "DIABLO
(Block Sparse PLS-DA)".
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws each
block's samples
([`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md));
[`plot_diablo()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot_variables()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(the weights) and
[`plot_circos()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
are also available (see
[diablo_plots](https://cmmr.github.io/mieco/reference/diablo_plots.md)).
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) gives the
selected features: a data frame with `block`, `component`, `feature` and
`weight`.

## Details

**Method**

Each block \\X_q\\ (\\q = 1 \dots Q\\) is centred and, with `scale`,
scaled, and the groups' dummy matrix \\Y\\ likewise (scaled unless every
block has `scale = FALSE`). Component \\h\\ finds a unit weight vector
\\a_j\\ for every block (\\Y\\ included) that maximizes \$\$\sum\_{j \ne
k} c\_{jk} \mathrm{cov}(X_j a_j, X_k a_k)\$\$ with `n_features` non-zero
weights in each \\a_q\\, \\c\_{jk}\\ being the design (1 between each
block and \\Y\\). It is found by SGCCA's block relaxation with the Horst
scheme (Tenenhaus et al. 2014): start each \\a_q\\ from the top singular
vectors of \\X_q^T Y\\, then update the blocks in turn, \\a_j \leftarrow
S(X_j^T z_j) / \|S(X_j^T z_j)\|\\ with \\z_j = \sum\_{k \ne j} c\_{jk}
X_k a_k\\ and \\S\\
[`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md)'s
soft-thresholding (no thresholding for \\Y\\), until the largest squared
change in a weight vector is below `tol`. Each block is then deflated on
its own component, and \\Y\\ on the average of the blocks' regression
deflations (as `mixOmics::block.splsda()`'s regression mode).

**The design**

The links between blocks trade discrimination against agreement:
`design = 0` fits each block's sparse PLS-DA separately (they share only
the groups), and `design = 1` makes the blocks' components as correlated
as they can be. Singh et al. (2019) found 0.1 a good compromise, with
clearly better prediction than 1 and much of its agreement.

**Normalization per block**

Give each block the normalization that suits it:
`norm = list(microbiome = "clr", metabolome = "none")`, for instance,
with `pseudocount` as a list too. Blocks that aren't counts (log
intensities, already transformed values) are used as they are with
`norm = "none"`.

**Validate the separation**

Supervised components separate the groups whether or not the groups
differ, so judge the model by cross-validation:
[`diablo_tune()`](https://cmmr.github.io/mieco/reference/diablo_tune.md)
chooses `n_features` and `n_axes` and estimates how well the model
classifies new samples, and
[`predict()`](https://rdrr.io/r/stats/predict.html) classifies new ones
(see **Predictions**).

**Matching mixOmics**

`diablo()` gives the same components, weights, selected features,
explained variance (`prop_expl_var`) and block weights (`weights`) as
`mixOmics::block.splsda(X, Y, ncomp, keepX, design)` with the same
`scale`, `tol` and `max.iter` (and its default `init = "svd"`,
`scheme = "horst"`), fitted to the normalized tables, up to each
component's sign: the same iterations from the same start.

Differences:

- `design` defaults to 0.1; `mixOmics` uses 1 when `design` is missing.

- Features tied at a block's `n_features`-th largest weight are all
  kept, as by `mixOmics` and
  [`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md).

- The starting vectors' signs are aligned (each block's singular vector
  with \\Y\\ pointing the same way as the first block's); `mixOmics`
  takes LAPACK's signs, which can start the iterations elsewhere (the
  same fit when they converge to the same point).

- Each component's signs are set by the first block (its largest score
  is positive), for every block and \\Y\\ together.

- `mixOmics::block.splsda()`'s `near.zero.var`, missing values and the
  centroid and factorial schemes are not supported: tables must have no
  `NA`s.

**Relation to other methods**

With one block, `diablo()` is
[`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md) (at
convergence). Unsupervised methods for several tables give different
answers: co-inertia analysis finds the shared structure of exactly two
tables with no groups, and joint robust PCA gives all tables one set of
sample scores. Use DIABLO to discriminate known groups and select the
features of each table that do so together.

**Component signs and reproducibility**

Results are identical from run to run and for any number of `cpus`.

## Predictions

`predict(object, counts, margin = 1L, n_axes = NULL, prediction = 'max', vote = 'weighted', type = 'class', cpus = n_cpus())`
places new samples on each block's components of the fit, assigns them
to a group in each block by one of `mixOmics`' prediction distances, and
combines the blocks' groups by a (weighted) vote (see
[`predict.mieco()`](https://cmmr.github.io/mieco/reference/predict.mieco.md)):

- `counts`: the new samples: a named list of tables, a subset of the
  fit's blocks (matched by name), each with the fit's features (matched
  by name; extra features are ignored, missing ones taken as 0 with a
  warning). Blocks of the fit that are missing are left out of the vote,
  with a warning.

- `margin`: the margin containing samples in each table: one value, or
  one per block. Default: `1`.

- `n_axes`: how many of the fit's components to use. Default: all.

- `prediction`: how each block assigns a group (`mixOmics`' `dist`):
  `"max"` (the largest predicted dummy variable), `"centroids"` (the
  nearest group centroid of the block's components) or `"mahalanobis"`
  (the nearest in Mahalanobis distance), as for
  [`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md) (see
  its **Predictions**). Default: `"max"`.

- `vote`: how the blocks' groups are combined: `"weighted"` (each
  block's vote weighted by its `block_weights`, averaged over all the
  fit's components; `mixOmics`' `WeightedVote`) or `"majority"`
  (`MajorityVote`). Default: `"weighted"`.

- `type`: what to return: `"class"` (the voted group), `"blocks"` (each
  block's group: a data frame with one factor column per block),
  `"scores"` (a list of each block's components) or `"dummy"` (a list of
  each block's predicted dummy matrix). Default: `"class"`.

- `cpus`: how many threads to use for normalizing `counts`.

For `type = "class"`, it returns a factor with the fit's groups as
levels, named by sample; `NA` where the majority vote is tied (or a
block's Mahalanobis distances tie). Otherwise as `type` describes.

Each block predicts on its own, exactly as an
[`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md) fit of
that block would (its own components, Y loadings and centroids). The
majority vote takes the group that most blocks predict, or `NA` when two
or more groups tie for most. The weighted vote sums each group's block
weights and takes the largest; a tie goes to the group whose label sorts
last (as `mixOmics`'s does; sorted by bytes, as in the C locale), so it
is never `NA` unless every block is. A block whose Mahalanobis distances
tie exactly gives `NA` and doesn't vote (`mixOmics` labels it `"a/b"`, a
label of its own in the majority vote).

New samples are normalized as the fit's were (`norm`, `pseudocount`),
then centred and scaled by the fit's feature means and standard
deviations. Only normalizations that treat each sample on its own can be
used (see
[`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md)).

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

## References

Singh, A., Shannon, C. P., Gautier, B., Rohart, F., Vacher, M., Tebbutt,
S. J., & Lê Cao, K.-A. (2019). DIABLO: an integrative approach for
identifying key molecular drivers from multi-omics assays.
*Bioinformatics*, 35, 3055–3062.
[doi:10.1093/bioinformatics/bty1054](https://doi.org/10.1093/bioinformatics/bty1054)

Tenenhaus, A., Philippe, C., Guillemot, V., Lê Cao, K.-A., Grill, J., &
Frouin, V. (2014). Variable selection for generalized canonical
correlation analysis. *Biostatistics*, 15, 569–583.
[doi:10.1093/biostatistics/kxu001](https://doi.org/10.1093/biostatistics/kxu001)

Tenenhaus, A., & Tenenhaus, M. (2011). Regularized generalized canonical
correlation analysis. *Psychometrika*, 76, 257–284.
[doi:10.1007/s11336-011-9206-8](https://doi.org/10.1007/s11336-011-9206-8)

Lê Cao, K.-A., Boitard, S., & Besse, P. (2011). Sparse PLS discriminant
analysis: biologically relevant feature selection and graphical displays
for multiclass problems. *BMC Bioinformatics*, 12, 253.
[doi:10.1186/1471-2105-12-253](https://doi.org/10.1186/1471-2105-12-253)

Rohart, F., Gautier, B., Singh, A., & Lê Cao, K.-A. (2017). mixOmics: an
R package for 'omics feature selection and multiple data integration.
*PLoS Computational Biology*, 13(11), e1005752.
[doi:10.1371/journal.pcbi.1005752](https://doi.org/10.1371/journal.pcbi.1005752)

## See also

[`diablo_tune()`](https://cmmr.github.io/mieco/reference/diablo_tune.md),
[`predict.mieco()`](https://cmmr.github.io/mieco/reference/predict.mieco.md),
[diablo_plots](https://cmmr.github.io/mieco/reference/diablo_plots.md),
[`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md),
[`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md)

## Examples

``` r
    # Two blocks measured on the same 40 samples.
    set.seed(1)
    grp   <- rep(c('a', 'b'), each = 20)
    micro <- matrix(rpois(40 * 30, 5), 40, 30,
                    dimnames = list(paste0('s', 1:40), paste0('taxon', 1:30)))
    micro[grp == 'b', 1:3] <- micro[grp == 'b', 1:3] + 10
    metab <- matrix(rnorm(40 * 20), 40, 20,
                    dimnames = list(paste0('s', 1:40), paste0('m', 1:20)))
    metab[grp == 'b', 1:2] <- metab[grp == 'b', 1:2] + 2

    res <- diablo(list(micro = micro, metab = metab), grp,
                  n_features = list(micro = 5, metab = 3),
                  norm = list(micro = 'clr', metab = 'none'),
                  pseudocount = list(micro = 1, metab = NULL))
    res
#> DIABLO (Block Sparse PLS-DA): 2 blocks, 40 samples, 2 groups, 2 components
#>  block features kept DIABLO1 cor Y DIABLO1 kept DIABLO2 cor Y DIABLO2
#>  micro 30       5            0.970         5            0.385        
#>  metab 20       3            0.810         3            0.426        
#> Design: 0.1 between blocks, 1 with the groups
    res$scores$micro
#> # A matrix: 40 samples × 2 axes
#> # DIABLO: micro
#> # % of variance: 11.9, 7.9
#>     DIABLO1 DIABLO2
#> s1     1.26   4
#> s2     1.2   -0.957
#> s3     1.85  -1.44
#> s4     1.19  -1.09
#> s5     1.8    0.104
#> s6     1.18  -1.73
#> s7     1.44  -0.108
#> s8     1.81  -0.899
#> s9     1.44  -0.14
#> s10    2.52   0.892
#> # … 30 more samples
#> # Use print(x, n = ...) to see more samples
#> # Attributes: method, eig, prop, trace, loadings, weights, y_loadings, groups,
#> #   centroids, selected, feature_cor, group_means, center, scale, norm,
#> #   pseudocount
    plot(res)
#> Plotting with plot_scatter(). Also available for this object: plot_diablo(), plot_variables(), plot_bar(), plot_circos().

    plot(res, type = 'diablo')

    as.data.frame(res)
#>    block component feature      weight
#> 1  micro   DIABLO1  taxon2 -0.59345645
#> 2  micro   DIABLO1  taxon3 -0.58392635
#> 3  micro   DIABLO1  taxon1 -0.54850869
#> 4  micro   DIABLO1  taxon7  0.06788482
#> 5  micro   DIABLO1 taxon11  0.03700438
#> 6  micro   DIABLO2 taxon19 -0.88529050
#> 7  micro   DIABLO2 taxon10 -0.33784591
#> 8  micro   DIABLO2 taxon20  0.22605193
#> 9  micro   DIABLO2 taxon23 -0.22341191
#> 10 micro   DIABLO2 taxon22  0.03329452
#> 11 metab   DIABLO1      m2 -0.71944058
#> 12 metab   DIABLO1      m1 -0.68296021
#> 13 metab   DIABLO1     m12  0.12637483
#> 14 metab   DIABLO2     m18 -0.99661479
#> 15 metab   DIABLO2      m7  0.08068676
#> 16 metab   DIABLO2      m4 -0.01576729

    # Classify new samples.
    train <- c(1:15, 21:35)
    fit   <- diablo(list(micro = micro[train, ], metab = metab[train, ]),
                    grp[train], n_features = 5)
    predict(fit, list(micro = micro[-train, ], metab = metab[-train, ]))
#> s16 s17 s18 s19 s20 s36 s37 s38 s39 s40 
#>   a   a   a   a   a   b   b   b   b   b 
#> Levels: a b
    predict(fit, list(micro = micro[-train, ], metab = metab[-train, ]),
            type = 'blocks', prediction = 'centroids')
#>     micro metab
#> s16     a     a
#> s17     a     a
#> s18     a     a
#> s19     a     a
#> s20     a     a
#> s36     b     b
#> s37     b     b
#> s38     b     b
#> s39     b     b
#> s40     b     b
```
