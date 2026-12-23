# Linear Discriminant Analysis (LDA)

Supervised ordination of samples from a few features: Fisher's linear
discriminants, the axes along which known groups are furthest apart
relative to the variation within them. Gives the same scores,
coefficients and proportion of trace as
[`MASS::lda()`](https://rdrr.io/pkg/MASS/man/lda.html), and, up to a
constant factor, the same scores as scikit-learn's
`LinearDiscriminantAnalysis`.

## Usage

``` r
lda(
  counts,
  groups,
  data = NULL,
  margin = 1L,
  norm = "none",
  pseudocount = "auto",
  prior = NULL,
  n_axes = NULL,
  split = NULL,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of feature values (samples \\\times\\ features), or
  any of the table types listed under "Input Types". It needs more
  samples than features: at least the number of features plus the number
  of groups (see "Singular tables").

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

- prior:

  The prior probability of each group: a numeric vector with one
  positive value per group, named by group or else in the order of the
  groups (a factor's levels, otherwise sorted), adding up to 1. It
  weights each group's mean in the centre of the scores and in the
  between-group variance, as in
  [`MASS::lda()`](https://rdrr.io/pkg/MASS/man/lda.html). Default:
  `NULL`, the proportion of samples in each group.

- n_axes:

  The number of discriminant axes to return. Default: `NULL`, which
  means as many as there are, up to 3. There are at most \\g - 1\\ for
  \\g\\ groups, and no more than the number of features; a larger
  `n_axes` is reduced to that.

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

A numeric matrix with one row per sample and one column per discriminant
axis, named `"LD1"`, `"LD2"`, etc., as described in "Ordination result"
below. The values are the discriminant scores, as
`predict(MASS::lda(...))$x` gives them. Attributes:

- `method`: `"lda"`.

- `eig`: The ratio of the between-group to the within-group variance
  (mean squares) of the scores on each axis:
  [`MASS::lda()`](https://rdrr.io/pkg/MASS/man/lda.html)'s `svd`,
  squared (the "canonical F statistics").

- `prop`: Each axis's proportion of the sum of `eig` over all the
  discriminant axes:
  [`MASS::lda()`](https://rdrr.io/pkg/MASS/man/lda.html)'s "proportion
  of trace", and scikit-learn's `explained_variance_ratio_`.

- `scaling`: The coefficients of the discriminants: one row per feature
  and one column per axis
  ([`MASS::lda()`](https://rdrr.io/pkg/MASS/man/lda.html)'s `scaling`).
  The scores are the table, minus `prior %*% means`, times `scaling`.

- `means`: The mean of each feature in each group: one row per group and
  one column per feature.

- `prior`: The prior probabilities, named by group.

- `groups`: Each sample's group, as a factor whose levels are the
  groups, in the order of the rows of `means`.

## Details

**Method**

Let \\X\\ be the normalized table, \\m_k\\ the mean of group \\k\\ (of
\\n_k\\ samples, with prior \\\pi_k\\), and \\\bar{x} = \sum_k \pi_k
m_k\\. With \\W\\ the pooled within-group covariance (each sample minus
its group's mean, divisor \\n - g\\) and \\B\\ the between-group
covariance \\\sum_k n \pi_k (m_k - \bar{x})(m_k - \bar{x})^T / (g - 1)\\
(with the default priors, \\n \pi_k = n_k\\), the discriminant axes
\\a\\ maximize \\a^T B a / a^T W a\\, the ratio of the between-group to
the within-group variance of the scores (Fisher 1936). They are the
eigenvectors of \\W^{-1} B\\, and the ratios its eigenvalues, `eig`.
Each axis is scaled so that the pooled within-group variance of its
scores is 1, and the scores are \\(x - \bar{x})^T a\\, for every sample
\\x\\.

As in scikit-learn's `"svd"` solver, \\W\\ and \\B\\ are never formed:
the axes come from the SVD of the within-group residuals (each feature
scaled by its within-group standard deviation), which spheres \\W\\,
then the SVD of the weighted group means in that sphered space. Axes
whose singular value is below \\10^{-4}\\ times the first are dropped,
as both references do.

**Singular tables**

LDA needs \\W\\ to be invertible: more samples than features plus
groups, and no feature that is constant within every group or a linear
combination of others within groups (as relative abundances that add up
to 1 are). Otherwise `lda()` stops with an error (scikit-learn and
[`MASS::lda()`](https://rdrr.io/pkg/MASS/man/lda.html) drop the null
directions with a warning, but the axes they then report depend on
rounding). Microbiome tables have far more taxa than samples, so use
[`capda()`](https://cmmr.github.io/mieco/reference/capda.md) instead:
canonical analysis of principal coordinates (Anderson & Willis 2003)
runs LDA on the first few axes of
[`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md), choosing how
many by how well they classify the samples, and tests the separation of
the groups by permutation. `capda(dm, groups, n_pcoa_axes = 5)` gives
the same scores as `lda(pcoa(dm, n_axes = 5), groups)`. A few axes of
[`pca()`](https://cmmr.github.io/mieco/reference/pca.md) also work.

**Validate the separation**

LDA is supervised: it looks for the directions that separate the groups,
so its plots separate them, if not as readily as
[`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md)'s, even
when the groups don't differ. Don't read the plot as evidence of a
difference. Test it with a permutation test of the distances, such as
[`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md), or
estimate the error rate of classifying new samples by cross-validation.

**Matching MASS and scikit-learn**

`lda()` gives the same scores, `scaling`, group means and proportion of
trace as [`MASS::lda()`](https://rdrr.io/pkg/MASS/man/lda.html) and its
[`predict()`](https://rdrr.io/r/stats/predict.html), up to the sign of
each axis, and `eig` is the square of its `svd`. scikit-learn's
`LinearDiscriminantAnalysis(solver = "svd")` divides the within-group
covariance by \\n\\ rather than \\n - g\\, so its
[`transform()`](https://rdrr.io/r/base/transform.html) scores and
`scalings_` are larger by \\\sqrt{n / (n - g)}\\; its
`explained_variance_ratio_` is `prop`. Its priors that don't add up to 1
are rescaled with a warning; here they are an error.

**Same names in other packages**

[`MASS::lda()`](https://rdrr.io/pkg/MASS/man/lda.html) shares its name
with mieco's `lda()`, and MASS is often attached: whichever package was
attached last masks the other's. Write `mieco::lda()`, or use
[`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md),
which always runs mieco's, to be sure. Elsewhere, "LDA" also means
latent Dirichlet allocation (topic models), and LEfSe's "LDA score" is
an effect size from this method.

**Axis signs and reproducibility**

An axis's sign is arbitrary, so different software can return mirror
images of the same axis. `lda()` flips each axis so that its largest
score in absolute value is positive, and flips its column of `scaling`
with it. Results are identical from run to run and for any number of
`cpus`.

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

Fisher, R. A. (1936). The use of multiple measurements in taxonomic
problems. *Annals of Eugenics*, 7(2), 179-188.
[doi:10.1111/j.1469-1809.1936.tb02137.x](https://doi.org/10.1111/j.1469-1809.1936.tb02137.x)

Anderson, M. J., & Willis, T. J. (2003). Canonical analysis of principal
coordinates: a useful method of constrained ordination for ecology.
*Ecology*, 84(2), 511-525.
[doi:10.1890/0012-9658(2003)084\[0511:CAOPCA\]2.0.CO;2](https://doi.org/10.1890/0012-9658%282003%29084%5B0511%3ACAOPCA%5D2.0.CO%3B2)

Venables, W. N., & Ripley, B. D. (2002). *Modern Applied Statistics with
S* (4th ed.). Springer.
[doi:10.1007/978-0-387-21706-2](https://doi.org/10.1007/978-0-387-21706-2)

Pedregosa, F., et al. (2011). Scikit-learn: Machine learning in Python.
*Journal of Machine Learning Research*, 12, 2825-2830.
<https://jmlr.org/papers/v12/pedregosa11a.html>

## See also

[`capda()`](https://cmmr.github.io/mieco/reference/capda.md),
[`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md),
[`pca()`](https://cmmr.github.io/mieco/reference/pca.md),
[`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md),
[`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md),
[`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md)

## Examples

``` r
    # LDA of iris: three groups, so two discriminant axes.
    ord <- lda(iris[, 1:4], 'Species', iris)
    plot(ord)

    attr(ord, 'prop')
#> [1] 0.991212605 0.008787395
    attr(ord, 'scaling')
#>                     LD1         LD2
#> Sepal.Length  0.8293776  0.02410215
#> Sepal.Width   1.5344731  2.16452123
#> Petal.Length -2.2012117 -0.93192121
#> Petal.Width  -2.8104603  2.83918785

    # Microbiome tables have more taxa than samples: use a few PCoA axes,
    # or capda(), which chooses how many.
    grp <- rep(c('a', 'b'), length.out = nrow(ex_counts))
    pc  <- pcoa(bray(ex_counts), n_axes = 2)
    lda(pc, grp)
#> # A matrix: 4 samples × 1 axis
#> # Linear Discriminant Analysis
#> # % of variance: 100.0
#>            LD1
#> Saliva  0.0178
#> Gums   -0.033
#> Nose    1.45
#> Stool  -1.43
#> # Attributes: method, eig, prop, scaling, means, prior, groups

    # Supervised: always validate the separation, e.g. with PERMANOVA.
    permanova(bray(ex_counts), grp, permutations = 99)
#> Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity
#> 
#> F = 0.7124, p = 0.68, z = -0.6451
#> Permutations: 99 (free)
#> 
#> Model R2 = 0.2626. Model tested as a whole:
#> 
#>          Df SumOfSqs     R2     F Pr(>F)
#> Model     1   0.3390 0.2626 0.712   0.68
#> Residual  2   0.9517 0.7374             
#> Total     3   1.2907 1.0000             
```
