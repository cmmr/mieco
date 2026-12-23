# Joint Robust Aitchison PCA (Joint-RPCA) of Several Tables

Ordinates the same samples measured by several 'omics at once (16S,
metagenomics, metabolomics, ...): Joint-RPCA (Cordazzo Vargas et al.
2026), as gemelli's `joint_rpca()` and QIIME 2's `gemelli joint-rpca`
run it. Each table is robust-clr transformed, and one low-rank model
with **shared sample factors** and a feature factor per table is fitted
to all of them, treating zeros as missing values, as
[`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md) does for one
table. Held-out test samples give a cross-validated reconstruction error
after each iteration, to guide the choice of `n_axes`; they are then
projected onto the ordination. With one table, it is gemelli's
`rpca_with_cv()`.

## Usage

``` r
rpca_joint(
  counts,
  margin = 1L,
  n_axes = 3L,
  max_iters = 5L,
  n_test_samples = 10L,
  test_samples = NULL,
  data = NULL,
  norm = "rclr",
  min_sample_count = 0,
  min_feature_count = 0,
  min_feature_frequency = 0,
  shared_names = "error",
  distances = FALSE,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A list of two or more count tables (one is allowed) of the same
  samples, each a numeric matrix (samples \\\times\\ features) or any of
  the other objects listed in "Input Types", named by table:
  `list(taxa = otus, metabolites = mtb)`. Unnamed tables are called
  `"table1"`, `"table2"`, etc. Samples are matched by name; only those
  in every table are used (see "Method"). Without sample names in any
  table, the tables must have the same samples in the same order.
  Feature names must be unique across the tables (see `shared_names`); a
  table without feature names has them made from its name: `"taxa:1"`,
  `"taxa:2"`, etc.

- margin:

  The orientation of every table: `1` if samples are rows, `2` if
  samples are columns. Ignored for rbiom and phyloseq objects, which
  know their own. Default: `1`

- n_axes:

  The rank of the joint model, which is also the number of axes
  returned: a whole number from 1 to 10. Reduced, with a warning, to one
  less than the number of training samples or of features in the
  smallest table. Default: `3`

- max_iters:

  The number of iterations: they are all run (there is no tolerance, as
  in gemelli). Default: `5`

- n_test_samples:

  How many samples to hold out as test samples when `test_samples` is
  `NULL`, chosen spread along the first axis of an
  [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md) of the
  first table (see "Test samples"); `0` for none. Must be less than the
  number of samples used. Default: `10`

- test_samples:

  The test samples, instead of choosing them: the names of samples, a
  logical vector with one value per sample used (`TRUE` for a test
  sample), or the name of a column of `data` holding `"train"` or
  `"test"` for each sample (gemelli's `train_test_column`). Default:
  `NULL`, to choose `n_test_samples` of them.

- data:

  A data frame of sample metadata, with a row per sample (matched by row
  name, else in the first table's order), when `test_samples` names one
  of its columns. Default: `NULL`

- norm:

  `"rclr"`, the robust clr transform of each table (gemelli's default),
  or `"none"` for tables already transformed (or normalized): their
  values are used as they are, with `NA` as the missing values, and the
  filters are not applied (as gemelli's
  `rclr_transform_tables = False`). Default: `"rclr"`

- min_sample_count, min_feature_count, min_feature_frequency:

  [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md)'s filters,
  applied to each table. Default: `0`

- shared_names:

  What to do with feature names that more than one table has (a genus in
  a 16S and in a metagenomic table): `"error"` (the default) stops,
  naming them; `"suffix"` adds the table's name to each of them, in
  every table that has it (`"Prevotella:taxa"` and
  `"Prevotella:genes"`). The features stay apart in the model either
  way.

- distances:

  If `TRUE`, also return gemelli's distances between samples, as a
  `dist` object in attribute `dm`. See "Distances" below. Default:
  `FALSE`

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A numeric matrix with one row per sample used (the training and the test
samples, in the first table's order) and one column per axis, named
`"RPCA1"`, `"RPCA2"`, etc., as described in "Ordination result" below.
Its attributes are those of
[`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md) (`method`,
`eig`, `prop`, `trace`, `loadings`, `n_iters`, and `dm` with
`distances = TRUE`) except `cost`, and:

- `method`: `"rpca_joint"`.

- `eig`, `prop`, `trace`: as
  [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md)'s, from the
  training samples: `eig` is \\s^2 / (n - 1)\\ for \\n\\ training
  samples.

- `loadings`: One row per feature of every table (stacked, in the order
  of `counts`) and one column per axis: the unit-length feature
  loadings. Its attribute `table` is a factor naming each row's table,
  so
  `split(as.data.frame(attr(ord, "loadings")), attr(attr(ord, "loadings"), "table"))`
  gives each table's.

- `test`: A logical vector, `TRUE` for the rows of the test samples.

- `cv_error`: A data frame with one row per iteration: `iteration`,
  `mean` and `sd`, the mean and (population) standard deviation over the
  tables of the test samples' reconstruction error (gemelli's `mean_CV`
  and `std_CV`). `NA` without test samples.

## Details

**Method**

1.  **Filtering and samples.** Each table is filtered as by
    [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md)
    (including dropping samples with a single non-zero feature, with a
    warning); samples that are not in every table are dropped, with a
    warning; the tables, cut to the shared samples, are filtered again,
    and the samples still in every table are used. With `norm = "none"`
    there is no filtering.

2.  **Robust clr** of each table, as by
    [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md): zeros
    are missing.

3.  **Test samples** are held out (see "Test samples").

4.  **Joint matrix completion.** The training samples' tables, side by
    side, start the model as
    [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md)'s
    OptSpace does: their top `n_axes` singular vectors, and the matrix
    \\S\\ fitted to the observed values. Each iteration takes, for each
    table, one gradient step and line search from the shared sample
    factor \\U\\, that table's feature factor \\V_t\\ and \\S\\, giving
    the table's own \\U_t\\ and a new \\V_t\\; \\S_t\\ is fitted to the
    table, and the test samples' reconstruction error measured with it.
    Then \\U\\ becomes the mean of the \\U_t\\, and \\S\\ the diagonal
    of the top `n_axes` eigenvalues of the mean of \\U_t U_t^T\\,
    normalized to unit length, which also rescales each \\V_t\\.

5.  **PCA.** The completed matrix \\X = U S \[V_1; \dots; V_T\]^T\\ is
    centered (columns, then rows) and decomposed as for
    [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md): the
    training samples' scores are \\u\\\mathrm{diag}(s)\\, the feature
    loadings \\v\\.

6.  **Projection** of the test samples: their robust clr values over all
    the tables, centered by rows and then by columns over the observed
    values (zeros stay missing), times \\v\\, divided by \\\\s\\\\, the
    norm of all the singular values together (as gemelli's
    [`transform()`](https://rdrr.io/r/base/transform.html)), and
    multiplied by each axis's \\s\\ as the training samples' scores are.
    As in gemelli, the two sets are **not on the same scale**: the
    training samples' coordinates come from the model, whose overall
    size is not the data's (gemelli normalizes \\S\\ at every iteration,
    and \\V_t\\ shrinks with it), and the test samples' from their data,
    divided by \\\\s\\\\ rather than by each axis's \\s\\. Compare test
    samples with each other, and read their side of each axis, but not
    their distance from the training samples.

`rpca_joint()` takes several tables, so it is called directly rather
than through
[`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md).

**Test samples**

The cross-validation error is the root mean squared difference, over the
test samples' observed values, between their centered robust clr values
and their reconstruction from the model after each iteration; its mean
over the tables is the curve that `plot(ord, type = "curve")` draws. It
shows whether the model fits data it has not seen better with more
iterations, and comparing it across values of `n_axes` is gemelli's way
of choosing the rank.

With `test_samples = NULL`, `n_test_samples` test samples are chosen as
gemelli chooses them: an
[`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md) of the first
table (its defaults, with `n_axes`), its samples sorted by their scores
on the first axis, and the samples at evenly spaced positions in that
order (`round(seq(0, n - 1, length.out = n_test_samples))`, counting
from 0, rounding half to even), so that they span that axis. gemelli
sorts by the sign its SVD happens to give the axis, where mieco makes
the largest score positive; when a position falls exactly halfway
between two samples (as with 10 samples and 3 test samples: 0, 4.5, 9),
reversing the order picks the other one, so gemelli may then hold out a
neighbour of mieco's choice.

Give `test_samples` to choose them yourself, e.g. at random:

    ord <- rpca_joint(list(taxa = otus, metabolites = mtb),
                      test_samples = sample(rownames(otus), 10))

**Distances**

With `distances = TRUE`, `rpca_joint()` also returns gemelli's
distances: Euclidean distances between the samples' rows of gemelli's
sample loadings, the scores divided by each axis's singular value
(\\u\\), with the projected test samples in gemelli's units (before they
are multiplied by \\s\\). So, unlike those of
[`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md), they are
between the PCA's sample loadings, not OptSpace's factor \\U\\, and they
include the test samples, on their own scale (see "Method"). All
`n_axes` axes count equally in them.

**Relation to gemelli's results**

As for [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md):
gemelli reports the singular values \\s\\ as its "eigenvalues", and the
scores divided by them as its sample loadings, for the test samples too:
`sweep(ord, 2, sqrt(attr(ord, 'eig') * (n - 1)), '/')`, with \\n\\ the
number of training samples, is gemelli's `samples`. gemelli numbers the
iterations of its cross-validation table from 0; `cv_error` numbers them
from 1.

**Speed and memory**

As for [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md):
nothing of size samples \\\times\\ features is formed; every pass over
the observed values is threaded, and results are identical for any
`cpus`. The shared factor's eigenvalues, those of an \\n \times n\\
matrix in gemelli, come from a \\kT \times kT\\ one for \\T\\ tables.
Each iteration costs about one
[`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md) iteration per
table. On two tables of 1,000 samples (1,000 taxa with a fifth of their
counts non-zero, and 300 metabolites), with the defaults, `rpca_joint()`
took 0.6 seconds on one thread, and gemelli 0.0.13 9 seconds (0.06 and
1.2 seconds for 200 samples).

**Differences from gemelli**

`rpca_joint()` is a port of `gemelli.rpca.joint_rpca()` (gemelli
0.0.13). On the package's test tables, with the same test samples,
results agree with gemelli's to about \\10^{-10}\\ (relative), with
these exceptions:

- As for [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md): a
  value is missing exactly when its count is 0 (with `norm = "none"`,
  when it is `NA`), where gemelli's OptSpace also treats any value that
  is exactly 0 as missing, in the training samples (but not the test
  samples); and samples with a single non-zero feature in a table are
  dropped with a warning, where gemelli keeps them.

- gemelli requires \\2 \le k \le \min(n, m) - 1\\ for every table;
  `rpca_joint()` accepts `n_axes = 1` and reduces `n_axes` with a
  warning.

- gemelli's own training samples are in the order of a Python set, which
  changes from run to run; here they are in the first table's order.
  Results do not depend on the order, apart from rounding.

- Axes whose variance is at rounding-error level are dropped with a
  warning, as by
  [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md).

- gemelli's test-sample rule is followed with the sign of
  [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md)'s first
  axis (see "Test samples").

- `test_samples` given as a column of `data` must hold only `"train"`
  and `"test"`; gemelli leaves samples with any other value out of both.

## Sequencing depth

`rpca_joint()` uses the robust clr of
[`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md), so the same
caution applies: it is not a correction for uneven sequencing depth, and
depth can reach the result through which values are missing. Schloss
(2026) found that robust Aitchison PCA "was not insensitive to uneven
sequencing effort and did not perform as well as rarefaction" (see also
Schloss 2024). See "Sequencing depth" in
[`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md) for a check,
done table by table.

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

## References

Cordazzo Vargas, B., Martino, C., Dilmore, A. H., Metcalf, J. L.,
Burcham, Z. M., Lahti, L., ... & Shenhav, L. (2026). Joint-RPCA:
domain-aware multi-omics integration for systems microbiology.
*Molecular Systems Biology*, 22(11), 1789-1808.
[doi:10.1038/s44320-026-00236-3](https://doi.org/10.1038/s44320-026-00236-3)

Martino, C., Morton, J. T., Marotz, C. A., Thompson, L. R., Tripathi,
A., Knight, R., & Zengler, K. (2019). A novel sparse compositional
technique reveals microbial perturbations. *mSystems*, 4(1), e00016-19.
[doi:10.1128/mSystems.00016-19](https://doi.org/10.1128/mSystems.00016-19)

Keshavan, R. H., Montanari, A., & Oh, S. (2010). Matrix completion from
a few entries. *IEEE Transactions on Information Theory*, 56(6),
2980-2998.
[doi:10.1109/TIT.2010.2046205](https://doi.org/10.1109/TIT.2010.2046205)

Schloss, P. D. (2026). Rarefaction is better than robust Aitchison PCA
and other compositional data analysis methods at controlling for uneven
sequencing effort. *mSystems*, 11, e00930-26.
[doi:10.1128/msystems.00930-26](https://doi.org/10.1128/msystems.00930-26)

Schloss, P. D. (2024). Rarefaction is currently the best approach to
control for uneven sequencing effort in amplicon sequence analyses.
*mSphere*, 9, e00354-23.
[doi:10.1128/msphere.00354-23](https://doi.org/10.1128/msphere.00354-23)

## See also

[`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md), for one
table;
[`coinertia()`](https://cmmr.github.io/mieco/reference/coinertia.md),
the classical co-inertia analysis of two tables of the same samples,
with the RV coefficient and its test;
[`procrustes()`](https://cmmr.github.io/mieco/reference/procrustes.md)
and
[`procrustes_test()`](https://cmmr.github.io/mieco/reference/procrustes_test.md),
which compare ordinations of two tables of the same samples;
[`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md), which
integrates tables to separate known groups.

## Examples

``` r
    # Two tables measured on the same 30 samples, of two kinds; zeros
    # in the taxa.
    set.seed(1)
    grp  <- rep(c('a', 'b'), each = 15)
    taxa <- matrix(rpois(30 * 25, 20) * rbinom(30 * 25, 1, 0.7), 30, 25,
                   dimnames = list(paste0('s', 1:30), paste0('taxon', 1:25)))
    taxa[grp == 'b', 1:3] <- taxa[grp == 'b', 1:3] * 5
    mtb  <- matrix(rpois(30 * 15, 50), 30, 15,
                   dimnames = list(paste0('s', 1:30), paste0('m', 1:15)))
    mtb[grp == 'b', 1:2] <- mtb[grp == 'b', 1:2] * 3

    ord <- rpca_joint(list(taxa = taxa, metabolites = mtb), n_axes = 2,
                      n_test_samples = 5, cpus = 1)
    ord
#> # A matrix: 30 samples × 2 axes
#> # Joint Robust Aitchison PCA
#> # % of variance: 71.2, 28.8
#>      RPCA1    RPCA2
#> s1  -0.273 -0.0323
#> s2  -0.265  0.0716
#> s3  -0.249  0.0893
#> s4  -0.238 -0.00482
#> s5  -0.562  0.0356
#> s6  -0.501  0.128
#> s7  -0.232  0.0177
#> s8  -0.209  0.0309
#> s9  -0.24  -0.0371
#> s10 -0.283 -0.065
#> # … 20 more samples
#> # Use print(x, n = ...) to see more samples
#> # Attributes: method, eig, prop, trace, loadings, test, cv_error, n_iters
    attr(ord, 'cv_error')
#>   iteration      mean        sd
#> 1         1 2.4410225 1.5507114
#> 2         2 0.6932070 0.4083965
#> 3         3 0.3260647 0.1115598
#> 4         4 0.3255046 0.1781074
#> 5         5 0.3308623 0.1957668
    plot(ord, groups = grp)
#> Plotting with plot_scatter(). Also available for this object: plot_rank(), plot_curve().

    plot(ord, type = 'curve')


    # The loadings of each table.
    ld <- as.data.frame(ord, part = 'loadings')
    head(ld[ld$table == 'metabolites', ])
#>    feature       table       RPCA1        RPCA2
#> 26      m1 metabolites  0.30856857  0.033444723
#> 27      m2 metabolites  0.32915362 -0.042927677
#> 28      m3 metabolites -0.03645924 -0.013263705
#> 29      m4 metabolites -0.02736443  0.004250754
#> 30      m5 metabolites -0.05009562 -0.001546314
#> 31      m6 metabolites -0.04005755 -0.003990994
```
