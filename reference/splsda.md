# Sparse Partial Least Squares Discriminant Analysis (sPLS-DA)

Supervised ordination that selects features: the components of a
(normalized) count table that best separate known groups, each built
from a chosen number of features only. Sparse PLS-DA (Lê Cao et al.
2011) is [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md)
with an L1 penalty on each component's feature weights, so the features
it keeps are the ones that discriminate the groups. Gives the same
results as `mixOmics::splsda()`, computed straight from sparse input
without forming any dense table.

## Usage

``` r
splsda(
  counts,
  groups,
  data = NULL,
  n_features = 10L,
  margin = 1L,
  norm = "none",
  pseudocount = "auto",
  scale = TRUE,
  n_axes = 2L,
  max_iters = 500L,
  tol = 1e-06,
  split = NULL,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of feature abundances (samples \\\times\\ features),
  or any of the table types listed under "Input Types".

- groups:

  The known group of each sample: a vector or factor with one value per
  sample, matched to the samples in `counts` by name when both are
  named, else in the same order. Or, when `data` is given, the name of
  one of its columns (or a vector with one value per row of `data`).
  Every distinct value is a group, numbers included; there must be at
  least two. A factor's unused levels are dropped.

- data:

  Sample metadata: a data frame with one row per sample, holding the
  column named in `groups`. Rows are matched to the samples in `counts`
  by row name, and rows for other samples are ignored; without row
  names, they must be in the same order as the samples. Default: `NULL`.
  Samples with a missing value (`NA`) in a variable the call uses are
  left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- n_features:

  The number of features each component keeps (`mixOmics`' `keepX`): one
  whole number for every component, or one per component. Values above
  the number of features keep them all (and then the component is
  [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md)'s).
  Default: `10`.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- norm:

  Normalize the incoming counts. Options are:

  - `'none'`: No transformation.

  - `'percent'`: Relative abundance (sample abundances sum to 1).

  - `'hellinger'`: Square root of relative abundance (the Hellinger
    transformation).

  - `'binary'`: Unweighted presence/absence (each count is either 0 or
    1).

  - `'clr'`: Centered log ratio.

  - `'rclr'`: Robust centered log ratio.

  - `'log'`: Log relative abundance (log-TSS), with `pseudocount` added
    to every value first.

  - `'chisq'`: The chi-square transformation, which uses the whole
    table's feature totals (see
    [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md)).

  - `'css'`, `'tmm'`, `'rle'`, `'rle_poscounts'`, `'gmpr'`: Library-size
    normalizations (cumulative-sum scaling, trimmed mean of M-values,
    relative log expression, and geometric mean of pairwise ratios):
    each sample divided by its size factor, which depends on every
    sample in the table (see
    [`size_factors()`](https://cmmr.github.io/mieco/reference/size_factors.md)
    and
    [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md)).

  Default: `'none'`.

- pseudocount:

  Value added to counts to handle zeros when `norm = 'clr'` or `'log'`;
  ignored for other normalizations. `"auto"` (the default) adds nothing
  when `counts` has no zeros, else half the smallest value above zero,
  to two significant digits (0.5 for counts), and says so (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md));
  `NULL` is the same. See **Pseudocount** section.

- scale:

  Scale each feature to unit variance (after `norm`, before the
  analysis), and each column of the dummy matrix too, as scikit-learn's
  `PLSRegression(scale = True)` and `mixOmics::plsda(scale = TRUE)` do,
  so that every feature has equal weight. Features with constant values
  are left out: their weights, loadings and VIP are 0. Default: `TRUE`

- n_axes:

  The number of components to return. Default: `2`, or the length of
  `n_features` when it gives one value per component. Reduced to \\n -
  1\\ for \\n\\ samples, or to the number of features, if fewer; and,
  with a warning, to the number of components that the table can fit
  (see [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md)).

- max_iters:

  The most iterations to run for each component (`mixOmics`' `max.iter`,
  which allows one more). Default: `500`.

- tol:

  The iterations for a component stop once the squared change in its
  (unit-length) weights is below `tol` (`mixOmics`' `tol`). Default:
  `1e-6`.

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

A numeric matrix with one row per sample and one column per component,
named `"sPLSDA1"`, `"sPLSDA2"`, etc.: a mieco result of kinds `splsda`,
`model` (for [`predict()`](https://rdrr.io/r/stats/predict.html); see
**Predictions**) and `ord` (see "Ordination result" below, and
[mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md)).
The values are the X scores (`mixOmics`' `variates$X`). Attributes, as
[`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md)'s:

- `method`: `"splsda"`.

- `eig`, `prop`, `trace`: the variance of the table each component
  explains, its proportion of the total (`mixOmics`' `prop_expl_var$X`),
  and the total, as for
  [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md).

- `loadings`: the X loadings (one row per feature, one column per
  component). They are not sparse.

- `weights`: the X weights, unit-length columns that are zero except for
  the features each component keeps (`mixOmics`' `loadings$X`).

- `y_loadings`, `vip`, `groups`, `centroids`: as for
  [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md).

Then:

- `selected`: a list with one element per component: the features it
  keeps (names, or positions when the features have no names), ordered
  by decreasing absolute weight (`mixOmics::selectVar()`).

- `n_iters`: the iterations run for each component.

- `center`, `scale`: each feature's mean and standard deviation in the
  normalized table (`scale` only with `scale = TRUE`; 0 for constant
  features), and `norm` and `pseudocount`: the normalization. These are
  what [`predict()`](https://rdrr.io/r/stats/predict.html) needs to
  place new samples.

## Details

**Method**

As for [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md), let
\\X_a\\ and \\Y_a\\ be what is left of the centred (and scaled) table
and dummy matrix of the groups before component \\a\\, and \\M = X_a^T
Y_a\\. Sparse PLS (Lê Cao et al. 2008) starts from the top singular
vectors \\u\\ and \\v\\ of \\M\\ (PLS-DA's weights) and alternates

- \\u \leftarrow S(M v) / \|S(M v)\|\\, where \\S\\ soft-thresholds each
  element, \\S(z)\_j = \mathrm{sign}(z_j) \max(\|z_j\| - \lambda, 0)\\,
  with \\\lambda\\ chosen so that `n_features` features stay non-zero;

- \\v \leftarrow M^T u / \|M^T u\|\\ (the groups are not penalized);

until the squared change in \\u\\ is below `tol`, at most `max_iters`
times (with a warning if it doesn't settle). The weights are \\w = u\\;
scores, loadings and the deflation of both tables are then
[`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md)'s
(regression mode, as `mixOmics::splsda()`; Lê Cao et al. 2011).
\\\lambda\\ is the largest \\\|(Mv)\_j\|\\ of the features dropped: the
features kept are those whose \\\|(Mv)\_j\|\\ is at least the
`n_features`-th largest, so features tied at that value are all kept (as
by `mixOmics::splsda()`), and a component can keep more than
`n_features` when features are tied (such as identical columns).

With `n_features` at least the number of features, nothing is
thresholded and the result is
[`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md)'s.

**Choosing `n_features` and `n_axes`**

[`splsda_tune()`](https://cmmr.github.io/mieco/reference/splsda_tune.md)
chooses both by cross-validation, and estimates how well the model
classifies new samples. As for any supervised ordination, the plot
separates the groups whether or not they differ; see
[`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md)'s "Validate
the separation".

**Matching mixOmics**

`splsda()` gives the same scores, weights (`loadings$X`), selected
features (`selectVar()`) and explained variance (`prop_expl_var$X`) as
`mixOmics::splsda(X, Y, ncomp, keepX)` with the same `scale`, `tol` and
`max.iter`, fitted to the normalized table, up to the signs of the
components: the same iterations from the same start. Its loadings and Y
loadings are those of the PLS model, as for
[`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md).

**Same names in other packages**

`mixOmics::splsda()` shares its name with mieco's `splsda()`, and
whichever package was attached last masks the other's. Write
`mieco::splsda()`, or use
[`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md),
which always runs mieco's, to be sure.

**Component signs and reproducibility**

As for [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md):
each component is flipped so that its largest score in absolute value is
positive. Results are identical from run to run and for any number of
`cpus`.

## Predictions

`predict(object, counts, margin = 1L, n_axes = NULL, prediction = 'max', type = 'class', cpus = n_cpus())`
places new samples on the components of the fit and assigns each to a
group, by one of `mixOmics`' prediction distances (see
[`predict.mieco()`](https://cmmr.github.io/mieco/reference/predict.mieco.md)):

- `counts`: the new samples' table, with the same features as the fit's,
  in any of the types `splsda()` takes. Features are matched by name (in
  any order) when both have names, else by position. Features of the fit
  that are missing count as 0 (with a warning), and others are ignored.
  Normalized as the fit's table was.

- `margin`: the margin containing samples in `counts`: `1` if samples
  are rows, `2` if they are columns. Default: `1`.

- `n_axes`: how many of the fit's components to use. Default: all.

- `prediction`: how to assign a group (`mixOmics`' `dist`; see below):
  `"max"` (`max.dist`), `"centroids"` (`centroids.dist`) or
  `"mahalanobis"` (`mahalanobis.dist`). Default: `"max"`.

- `type`: what to return: `"class"` (the predicted group), `"scores"`
  (the new samples' scores) or `"dummy"` (the predicted dummy matrix).
  Default: `"class"`.

- `cpus`: how many threads to use for normalizing `counts`.

For `type = "class"`, it returns a factor with the fit's groups as
levels, one value per new sample (named by sample); `NA` where two
groups tie exactly under `"mahalanobis"`. For `"scores"`, a matrix with
one row per new sample and one column per component. For `"dummy"`, a
matrix with one row per new sample and one column per group.

The new samples are normalized as the fit's table, then centred and
scaled by the fit's feature means and standard deviations (attributes
`center` and `scale`). Their scores are \\T = X W (P^T W)^{-1}\\, for
the fit's weights \\W\\ and loadings \\P\\, so that the fit's own
samples get their own scores back. Then (Rohart et al. 2017, S1 Text):

- `"max"`: the predicted dummy matrix is \\T Q^T\\, for Y loadings
  \\Q\\, unscaled and uncentred back to the dummy matrix's scale; each
  sample's group is its largest column.

- `"centroids"`: the group whose centroid (the mean score of its samples
  in the fit) is nearest, in Euclidean distance.

- `"mahalanobis"`: `mixOmics`' Mahalanobis rule. With \\S\\ the pooled
  within-group covariance of the fit's scores (each sample centred on
  its group's centroid, divided by the number of samples) and \\\delta_k
  = t - G_k\\ for centroids \\G_k\\: with one component, the group with
  the smallest \\\delta_k^2 / S\\; with more, the group with the
  smallest \\\sum_j (\delta_k^T S^{-1} \delta_j)^2\\, which is not the
  usual Mahalanobis distance \\\delta_k^T S^{-1} \delta_k\\ (though with
  two groups it picks the same group). An exact tie gives no group
  (`NA`), and a singular \\S\\ is an error, as in `mixOmics`.

All three give the same groups (and `"max"` the same predicted values)
as `mixOmics`' [`predict()`](https://rdrr.io/r/stats/predict.html) with
`max.dist`, `centroids.dist` and `mahalanobis.dist`.

`norm` must be one that treats each sample on its own (`"none"`,
`"percent"`, `"chord"`, `"hellinger"`, `"binary"`, `"clr"`, `"rclr"` or
`"log"`), so that new samples are normalized as the fit's were.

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

Lê Cao, K.-A., Boitard, S., & Besse, P. (2011). Sparse PLS discriminant
analysis: biologically relevant feature selection and graphical displays
for multiclass problems. *BMC Bioinformatics*, 12, 253.
[doi:10.1186/1471-2105-12-253](https://doi.org/10.1186/1471-2105-12-253)

Lê Cao, K.-A., Rossouw, D., Robert-Granié, C., & Besse, P. (2008). A
sparse PLS for variable selection when integrating omics data.
*Statistical Applications in Genetics and Molecular Biology*, 7(1), 35.
[doi:10.2202/1544-6115.1390](https://doi.org/10.2202/1544-6115.1390)

Rohart, F., Gautier, B., Singh, A., & Lê Cao, K.-A. (2017). mixOmics: an
R package for 'omics feature selection and multiple data integration.
*PLoS Computational Biology*, 13(11), e1005752.
[doi:10.1371/journal.pcbi.1005752](https://doi.org/10.1371/journal.pcbi.1005752)

## See also

[`splsda_tune()`](https://cmmr.github.io/mieco/reference/splsda_tune.md),
[`predict.mieco()`](https://cmmr.github.io/mieco/reference/predict.mieco.md),
[`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md),
[`oplsda()`](https://cmmr.github.io/mieco/reference/oplsda.md),
[`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md),
[`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md)

## Examples

``` r
    # Sparse PLS-DA of iris, as if its measurements were counts.
    counts <- round(iris[, 1:4] * 10)
    ord    <- splsda(counts, 'Species', iris, n_features = c(2, 1))
    ord
#> # A matrix: 150 samples × 2 axes
#> # Sparse Partial Least Squares Discriminant Analysis
#> # % of variance: 71.3, 22.5
#>    sPLSDA1 sPLSDA2
#>  1   -1.87   0.479
#>  2   -1.87  -0.668
#>  3   -1.91  -0.221
#>  4   -1.83  -0.427
#>  5   -1.87   0.708
#>  6   -1.57   1.48
#>  7   -1.78   0.276
#>  8   -1.83   0.261
#>  9   -1.87  -0.898
#> 10   -1.92  -0.453
#> # … 140 more samples
#> # Use print(x, n = ...) to see more samples
#> # Attributes: method, eig, prop, trace, loadings, weights, y_loadings, vip,
#> #   groups, centroids, selected, n_iters, center, scale, norm, pseudocount
    plot(ord)
#> Plotting with plot_scatter(). Also available for this object: plot_rank().

    attr(ord, 'selected')
#> $sPLSDA1
#> [1] "Petal.Length" "Petal.Width" 
#> 
#> $sPLSDA2
#> [1] "Sepal.Width"
#> 

    # Predict held-out samples.
    train <- seq(1, 150, by = 2)
    fit   <- splsda(counts[train, ], iris$Species[train], n_features = 2)
    pred  <- predict(fit, counts[-train, ])
    table(pred, iris$Species[-train])
#>             
#> pred         setosa versicolor virginica
#>   setosa         24          0         0
#>   versicolor      1         17         2
#>   virginica       0          8        23

    # CLR-transformed microbiome counts, 5 features per component.
    grp <- rep(c('a', 'b'), length.out = nrow(ex_counts))
    ord <- splsda(ex_counts, grp, n_features = 5, norm = 'clr', pseudocount = 1)
    attr(ord, 'selected')
#> $sPLSDA1
#> [1] "Bacteroides"       "Propionibacterium" "Corynebacterium"  
#> [4] "Staphylococcus"    "Streptococcus"    
#> 
#> $sPLSDA2
#> [1] "Haemophilus"     "Staphylococcus"  "Bacteroides"     "Streptococcus"  
#> [5] "Corynebacterium"
#> 
    plot(ord, type = 'rank')

```
