# Compositional Tensor Factorization (CTF)

Ordinates the **subjects** of a study with repeated measures (time
points, or other conditions, of the same subjects): compositional tensor
factorization (Martino et al. 2021), as gemelli's `ctf()` and QIIME 2's
`gemelli ctf` run it. The samples are arranged in a tensor of subjects
\\\times\\ features \\\times\\ states, robust-clr transformed, and
factorized by a CP (PARAFAC) decomposition that treats zeros and the
missing samples as missing values, as
[`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md) does for a
table. It separates the differences **between subjects** (a subject
ordination, with feature loadings) from the **changes over states**
(state loadings, and each subject's trajectory), which an ordination of
all the samples confounds.

## Usage

``` r
ctf(
  counts,
  subjects,
  states,
  data = NULL,
  margin = 1L,
  n_axes = 3L,
  max_iters = 25L,
  max_power_iters = 25L,
  n_starts = 25L,
  tol = 1e-07,
  min_sample_count = 0,
  min_feature_count = 0,
  min_feature_frequency = 0,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of counts (samples \\\times\\ features, or features
  \\\times\\ samples with `margin = 2`), or any of the other objects
  listed in "Input Types": every sample of every subject, at every
  state.

- subjects:

  Which subject each sample comes from: a vector with one value per
  sample, or the name of a column of `data` (gemelli's
  `individual_id_column`). With
  [mieco_key_defaults](https://cmmr.github.io/mieco/reference/mieco_key_defaults.md)
  on, a moxi file's `subject_key` when not given.

- states:

  The state (time point, or other condition) of each sample: a vector
  with one value per sample, or the name of a column of `data`
  (gemelli's `state_column`). Numbers, text or a factor; their order
  (numeric, alphabetical, or the factor's levels) is the order of the
  results, but plays no part in the factorization. With
  [mieco_key_defaults](https://cmmr.github.io/mieco/reference/mieco_key_defaults.md)
  on, a moxi file's `time_key` when not given.

- data:

  A data frame of sample metadata with a row per sample, matched to the
  samples by row name (or else in the same order), when `subjects` or
  `states` name its columns; or an rbiom or phyloseq object, whose
  sample data is used. Samples with a missing value in `subjects` or
  `states` are left out (see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md)).
  Default: `NULL`

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- n_axes:

  The rank of the factorization (gemelli's `n_components`), which is
  also the number of axes returned: a whole number from 1 to 10, and at
  most the largest of the numbers of subjects, features and states.
  Default: `3`

- max_iters:

  The most iterations of alternating least squares (gemelli's
  `max_iterations_als`). Default: `25`

- max_power_iters:

  The most iterations of the power method from each random start
  (gemelli's `max_iterations_rptm`). Default: `25`

- n_starts:

  The number of random starts of the power method, for each component
  (gemelli's `n_initializations`). Default: `25`

- tol:

  Alternating least squares stops when the relative error of the model,
  \\\\T - \mathrm{mask} \odot \hat{T}\\ / \\T\\\\ over the observed
  values, is below `tol` (gemelli's `tol_als`). With real data the error
  stays well above it, and all `max_iters` iterations are run. Default:
  `1e-7`

- min_sample_count:

  Drop samples whose total count (after the feature filters) is not
  above this. Default: `0`

- min_feature_count:

  Drop features whose total count is not above this. Default: `0`

- min_feature_frequency:

  Drop features that are non-zero in no more than this percentage of
  samples (0 to 100). Default: `0`

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A numeric matrix with one row per **subject** and one column per axis,
named `"PC1"`, `"PC2"`, etc. (as gemelli's subject biplot), as described
in "Ordination result" below. Its attributes:

- `method`: `"ctf"`.

- `eig`, `prop`, `trace`: as
  [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md)'s, from the
  subject ordination: `eig` is \\s^2 / (n - 1)\\ for \\n\\ subjects, and
  `prop` is \\s^2 / \sum s^2\\ over the axes (see "Differences from
  gemelli").

- `loadings`: One row per feature and one column per axis: the
  unit-length feature loadings of the subject biplot.

- `state_loadings`: One row per state and one column per component of
  the factorization: the unit-length state factors.

- `trajectories`: A data frame with one row per sample: `sample`,
  `subject`, `state`, and one column per component (`PC1`, ...): the
  product of the subject's and the state's factors, centred over the
  (subject, state) cells that have samples. Each subject's rows are its
  trajectory over the states.

- `feature_trajectories`: A data frame with one row per feature and
  state: `feature`, `state` and one column per component, the product of
  the feature's and the state's factors, centred.

- `dm`: A `dist` object: the Euclidean distances between the samples'
  rows of `trajectories` (gemelli's distance matrix).

- `factors`: The CP decomposition itself: a list of `lambda` (the
  eigenvalues, decreasing), and the factor matrices `subjects`,
  `features` and `states` (one column per component).

- `cost`: The relative error of the model after each iteration of
  alternating least squares (see `tol`).

- `n_iters`: The number of iterations run.

## Details

**Method**

1.  **Filtering**, as by
    [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md)
    (including dropping samples with a single non-zero feature, with a
    warning).

2.  **The tensor.** Samples of the same subject at the same state are
    averaged (their counts, after filtering), with a warning. Each
    sample is robust-clr transformed (zeros are missing) and becomes the
    subject's fiber at its state; subjects without a sample at a state
    have that fiber missing. Features are ordered by decreasing total
    count (ties by name), and subjects and states by increasing total
    count of their samples (ties in their order in the results). These
    orders only decide which random numbers each one is given in step 3.

3.  **Initialization** by the robust tensor power method (Anandkumar et
    al. 2014), as modified by gemelli: for each component, `n_starts`
    random starts from numpy's `RandomState(42)` (the Mersenne Twister,
    re-seeded for every component, so every component has the same
    starts), each refined by `max_power_iters` power iterations, and the
    one with the largest eigenvalue kept.

4.  **Alternating least squares** over the observed values: each
    component in turn, its subject, feature and state factors fitted to
    what the other components leave; the state factor is normalized to
    unit length and its length is the component's eigenvalue
    \\\lambda\\. Components are then sorted by decreasing \\\lambda\\.

5.  **The subject biplot**: the PCA of
    \\A\\\mathrm{diag}(\lambda)\\B^T\\ (subjects \\\times\\ features,
    from the subject factors \\A\\ and feature factors \\B\\, both
    centred), as for
    [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md): scores
    \\u\\\mathrm{diag}(s)\\, loadings \\v\\.

6.  **Trajectories** and distances from the factors (see "Value").

The biplot's axes are principal axes of the subjects' part of the model,
and are not the components of the factorization: `PC1` of the biplot is
not `PC1` of `state_loadings` and `trajectories` (gemelli's names, for
the components in order of \\\lambda\\). The eigenvalues \\\lambda\\ are
all close to 1, because the subject and feature factors carry the
components' size; their order says little about the components'
importance.

`ctf()` takes subjects and states besides the table, so it is called
directly rather than through
[`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md).

**Relation to gemelli's results**

gemelli reports the subject biplot's singular values \\s\\ as its
"eigenvalues", and the scores divided by them as its subject
coordinates: `sweep(ord, 2, sqrt(attr(ord, 'eig') * (n - 1)), '/')`, for
\\n\\ subjects. gemelli's state biplot is `state_loadings` with these
feature loadings; its subject and feature trajectories are
`trajectories` (named by sample) and `feature_trajectories`.

**Speed and memory**

The tensor is never formed: every step works from the observed values,
because the terms subtracted from the tensor are rank one. The power
method shares the random starts among the threads, and the passes of
alternating least squares over the observed values are threaded too;
results are identical for any `cpus`. `feature_trajectories` has a row
for every feature and state, the largest part of the result when there
are many states. On 1,000 samples (250 subjects at 4 states, 1,000
features with a fifth of their counts non-zero), with the defaults,
`ctf()` took 1.9 seconds on one thread, and gemelli 0.0.13 94 seconds
(0.25 and 8.8 seconds for 200 samples).

**Differences from gemelli**

`ctf()` is a port of `gemelli.ctf.ctf()` (gemelli 0.0.13). Its
factorization (eigenvalues and factors), trajectories and distances
agree with gemelli's to about \\10^{-10}\\ on the package's test data.
Where gemelli is mistaken, `ctf()` corrects it, and its subject biplot
then agrees with gemelli's computation with the correction applied:

- **Subject and feature labels.** gemelli sorts the rows of the subject
  and feature factors by their first column before the biplot, but
  labels the result's rows in the original order, so its subject
  coordinates and feature loadings are attached to the wrong subjects
  and features. `ctf()` keeps the rows in place.

- **Eigenvalues paired with the wrong components.** gemelli sorts the
  eigenvalues in decreasing order but the factors' columns in increasing
  order, and so builds the biplot's matrix with each component's factors
  weighted by another's eigenvalue. `ctf()` pairs them.

- **Proportion explained.** gemelli gives \\s / \sum s\\; `ctf()` gives
  \\s^2 / \sum s^2\\, the share of the variance, as
  [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md).

- **State loadings.** gemelli labels the state factors `PC1`, `PC2`, ...
  in increasing order of eigenvalue, the reverse of its trajectories'
  order; `ctf()` orders both by decreasing eigenvalue.

- **Repeated samples.** For samples of one subject at one state, gemelli
  means to average them, but replaces the first one's counts by their
  mean truncated to whole numbers, keeps the others in the counts it
  orders subjects and states by, and names the cell after the last one.
  `ctf()` averages their counts, as if the table had one sample with the
  mean counts, and gives each of them the cell's trajectory (so they are
  at distance 0).

- **Filtering.** gemelli fails (`ValueError`) when its filters remove a
  sample; `ctf()` leaves the sample out.

- A value is missing exactly when its count is 0 (a robust clr value of
  exactly 0 is missing in gemelli), and samples with a single non-zero
  feature are dropped with a warning, where gemelli keeps them as
  missing samples, as for
  [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md).

- gemelli sorts subjects and states with numpy's (unstable) quicksort;
  `ctf()` breaks ties in their total counts by their order in the
  results. With ties, gemelli's random starts can be given to the
  subjects in another order, which changes the results slightly.

- With `n_axes = 2`, gemelli adds a third axis of zeros to its outputs
  (for its plotting tool); `ctf()` does not.

- Biplot axes whose variance is at rounding-error level (when there are
  no more subjects or features than axes) are dropped with a warning, as
  by [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md).

What gemelli does and `ctf()` keeps, because it defines the results: the
power method deflates each random start by the sum of the current
eigenvalues times the start's own outer product (not by the components
found so far), and measures each start's eigenvalue against all the
components, those not found yet still vectors of ones.

## Sequencing depth

`ctf()` uses the robust clr of
[`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md), so the same
caution applies: it is not a correction for uneven sequencing depth, and
depth can reach the result through which values are missing. Schloss
(2026) found that robust Aitchison PCA "was not insensitive to uneven
sequencing effort and did not perform as well as rarefaction" (see also
Schloss 2024). See "Sequencing depth" in
[`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md) for a check.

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

Martino, C., Shenhav, L., Marotz, C. A., Armstrong, G., McDonald, D.,
Vázquez-Baeza, Y., Morton, J. T., Jiang, L., Dominguez-Bello, M. G.,
Swafford, A. D., Halperin, E., & Knight, R. (2021). Context-aware
dimensionality reduction deconvolutes gut microbial community dynamics.
*Nature Biotechnology*, 39, 165–168.
[doi:10.1038/s41587-020-0660-7](https://doi.org/10.1038/s41587-020-0660-7)

Anandkumar, A., Ge, R., Hsu, D., Kakade, S. M., & Telgarsky, M. (2014).
Tensor decompositions for learning latent variable models. *Journal of
Machine Learning Research*, 15, 2773–2832.
<https://jmlr.org/papers/v15/anandkumar14b.html>

Matsumoto, M., & Nishimura, T. (1998). Mersenne twister: a
623-dimensionally equidistributed uniform pseudo-random number
generator. *ACM Transactions on Modeling and Computer Simulation*, 8,
3–30. [doi:10.1145/272991.272995](https://doi.org/10.1145/272991.272995)

Martino, C., Morton, J. T., Marotz, C. A., Thompson, L. R., Tripathi,
A., Knight, R., & Zengler, K. (2019). A novel sparse compositional
technique reveals microbial perturbations. *mSystems*, 4(1), e00016-19.
[doi:10.1128/mSystems.00016-19](https://doi.org/10.1128/mSystems.00016-19)

Schloss, P. D. (2026). Rarefaction is better than robust Aitchison PCA
and other compositional data analysis methods at controlling for uneven
sequencing effort. *mSystems*, 11, e00930-26.
[doi:10.1128/msystems.00930-26](https://doi.org/10.1128/msystems.00930-26)

Schloss, P. D. (2024). Rarefaction is currently the best approach to
control for uneven sequencing effort in amplicon sequence analyses.
*mSphere*, 9, e00354-23.
[doi:10.1128/msphere.00354-23](https://doi.org/10.1128/msphere.00354-23)

## See also

[`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md), for a table
without repeated measures;
[`first_differences()`](https://cmmr.github.io/mieco/reference/first_differences.md),
[`volatility()`](https://cmmr.github.io/mieco/reference/volatility.md)
and [`nmit()`](https://cmmr.github.io/mieco/reference/nmit.md), other
methods for repeated measures;
[`principal_response_curves()`](https://cmmr.github.io/mieco/reference/principal_response_curves.md),
which follows treatment groups over time.

## Examples

``` r
    # 8 subjects in two groups, sampled at 4 time points (one sample
    # missing); zeros in the counts.
    set.seed(1)
    meta <- data.frame(
      subject = rep(sprintf('p%d', 1:8), each = 4),
      day     = rep(c(0, 7, 14, 28), 8),
      group   = rep(c('a', 'b'), each = 16) )
    meta <- meta[-6, ]
    rownames(meta) <- sprintf('s%02d', seq_len(nrow(meta)))
    counts <- matrix(
      rpois(nrow(meta) * 20, 30) * rbinom(nrow(meta) * 20, 1, 0.7), nrow(meta), 20,
      dimnames = list(rownames(meta), paste0('f', 1:20)) )
    b <- meta$group == 'b'
    counts[b, 1:3] <- counts[b, 1:3] * (1 + meta$day[b] / 7)

    ord <- ctf(counts, 'subject', 'day', meta, cpus = 1)
    ord
#> # A matrix: 8 samples × 3 axes
#> # Compositional Tensor Factorization
#> # % of variance: 97.3, 2.2, 0.6
#>      PC1     PC2     PC3
#> p1  1.37 -0.193  -0.0632
#> p2  1.38  0.0607 -0.114
#> p3  2.2   0.301   0.185
#> p4  1.6  -0.143  -0.0948
#> p5 -1.11 -0.232   0.226
#> p6 -2.03  0.114   0.0249
#> p7 -1.53 -0.33   -0.0587
#> p8 -1.87  0.421  -0.105
#> # Attributes: method, eig, prop, trace, loadings, state_loadings,
#> #   trajectories, feature_trajectories, dm, factors, cost, n_iters
    attr(ord, 'state_loadings')
#>           PC1        PC2        PC3
#> 0  -0.2129298 -0.1091513 -0.1708677
#> 7  -0.1631524 -0.3125192 -0.2318039
#> 14 -0.6045743 -0.5621616 -0.6006944
#> 28 -0.7500214 -0.7578866 -0.7458133

    # The subjects, coloured by group: `data` may have a row per sample.
    plot(ord, groups = 'group', data = meta)
#> Plotting with plot_scatter(). Also available for this object: plot_rank(), plot_curve().


    # Each subject's trajectory on the first component.
    plot(ord, type = 'curve', groups = 'group', data = meta)


    # Distances between samples, from their trajectories. The groups are of
    # subjects, so whole subjects are permuted (p2, a sample short, stays
    # where it is, as a warning says).
    permanova(attr(ord, 'dm'), 'group', meta, plots = 'subject', permutations = 99, cpus = 1)
#> Warning: The `plots` differ in their numbers of samples, and only those with the same number change places (1 of 8 can't): the test has less power.
#> Permutational multivariate analysis of variance (PERMANOVA) of CTF Trajectory Distance
#> 
#> F = 4.523, p = 0.29, z = 0.519
#> Permutations: 99 (whole plots)
#> 
#> Model R2 = 0.1349. Model tested as a whole:
#> 
#>          Df SumOfSqs     R2     F Pr(>F)
#> Model     1    19.85 0.1349 4.523   0.29
#> Residual 29   127.28 0.8651             
#> Total    30   147.14 1.0000             
```
