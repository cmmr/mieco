# Pairwise Controlled Manifold Approximation (PaCMAP)

Ordinates samples from their distances, for plotting beta diversity, by
placing near neighbours in `dm` near each other on the plot while
keeping clusters that are far apart in `dm` apart. A parallel C port of
the `PaCMAP` Python package (Wang et al. 2021) that works from `dm`
directly.

## Usage

``` r
pacmap(
  dm,
  n_axes = 2L,
  n_neighbors = 10L,
  mn_ratio = 0.5,
  fp_ratio = 2,
  n_iters = 450L,
  init = "pcoa",
  learning_rate = 1,
  seed = 0L,
  data = NULL,
  split = NULL,
  cpus = n_cpus()
)
```

## Arguments

- dm:

  A `dist` object, such as from
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md) or
  [`bray()`](https://cmmr.github.io/mieco/reference/bray.md), or a
  symmetric numeric matrix of distances. Must not contain `NA`s.

- n_axes:

  The number of dimensions. Default: `2`

- n_neighbors:

  How many nearest neighbours of each sample (not counting the sample
  itself) to pull close. Reduced for small numbers of samples; see
  "Pairs" below. Default: `10`

- mn_ratio:

  How many mid-near pairs to sample per sample, as a multiple of
  `n_neighbors`. Mid-near pairs hold together samples that are
  moderately close, keeping the global structure. Default: `0.5`

- fp_ratio:

  How many further pairs to sample per sample, as a multiple of
  `n_neighbors`. Further pairs push apart samples that are not
  neighbours. Default: `2`

- n_iters:

  The number of iterations: a single number, the total, run as phases of
  100, 100, and the rest (so shorter runs stop part way through the
  schedule), or three numbers, the lengths of the three phases, as
  PaCMAP's `num_iters`. Default: `450` (phases of 100, 100 and 250). `0`
  returns the starting layout.

- init:

  The starting coordinates: `"pcoa"` (the default), `"random"`, or a
  numeric matrix with one row per sample and `n_axes` columns. See
  "Starting coordinates" below.

- learning_rate:

  The learning rate (step size) of the Adam optimizer. Default: `1`

- seed:

  An integer seed for the random parts of the method: the mid-near and
  further pairs, and random starting coordinates. The same seed gives
  the same result. Default: `0`

- data:

  Only for `split`: a data frame of sample metadata with the column that
  it names, whose rows are matched to the samples by row name (else in
  their order).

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

A numeric matrix with one row per sample and one column per dimension,
named `"PaCMAP1"`, `"PaCMAP2"`, etc., as described in "Ordination
result" below. `method` is `"pacmap"`; `eig` and `prop` are `NA`, as
PaCMAP has no eigenvalues. Then come:

- `init`: How the starting coordinates were chosen: `"pcoa"`,
  `"random"`, or `"matrix"` (given in `init`); `"none"` for fewer than 2
  samples, which are placed at 0.

- `n_iters`: The number of iterations run.

- `n_neighbors`, `n_mid_near`, `n_further`: The numbers of neighbour,
  mid-near and further pairs used per sample.

- `mn_ratio`, `fp_ratio`: The ratios given.

## Details

**Method**

PaCMAP (Wang et al. 2021) attracts and repels three kinds of pairs of
samples, with weights that change over the course of the fit.

1.  **Neighbour pairs.** The `n_neighbors + 50` nearest neighbours of
    each sample \\i\\ are found exactly from `dm` (ties go to the sample
    that comes first). Each distance \\d\_{ij}\\ is scaled to
    \\d\_{ij}^2 / (\sigma_i \sigma_j)\\, where \\\sigma_i\\ is the mean
    distance from \\i\\ to its 4th, 5th and 6th neighbours, and the
    `n_neighbors` neighbours with the smallest scaled distances are
    paired with \\i\\.

2.  **Mid-near pairs.** For each of sample \\i\\'s mid-near pairs, 6
    other samples are drawn at random, and the second closest of them to
    \\i\\ is paired with it.

3.  **Further pairs.** Samples drawn at random, other than \\i\\'s
    neighbour pairs, are paired with \\i\\.

4.  **Layout.** With \\\tilde d\_{ij} = 1 + \\y_i - y_j\\^2\\ on the
    plot, the loss is the sum of \\w\_{NB} \tilde d\_{ij} / (10 + \tilde
    d\_{ij})\\ over neighbour pairs, \\w\_{MN} \tilde d\_{ij} / (10000 +
    \tilde d\_{ij})\\ over mid-near pairs, and \\w\_{FP} / (1 + \tilde
    d\_{ij})\\ over further pairs. In the first phase, \\w\_{MN}\\ falls
    linearly from 1000 towards 3, with \\w\_{NB} = 2\\, \\w\_{FP} = 1\\;
    in the second, \\w\_{NB} = w\_{MN} = 3\\, \\w\_{FP} = 1\\; in the
    third, \\w\_{NB} = w\_{FP} = 1\\ and mid-near pairs are dropped.
    Each iteration computes every sample's gradient, then moves all of
    them by the Adam optimizer (\\\beta_1 = 0.9\\, \\\beta_2 = 0.999\\,
    \\\epsilon = 10^{-7}\\). Finally, the coordinates are centered, and
    each axis is flipped so that its largest absolute coordinate is
    positive.

**Pairs**

As in PaCMAP, `round(n_neighbors * mn_ratio)` mid-near and
`round(n_neighbors * fp_ratio)` further pairs are used per sample
(rounding halves to even). With \\n\\ samples, `n_neighbors` is reduced
to at most \\n - 1\\, the further pairs to at most \\n - 1 -\\
`n_neighbors`, and the mid-near pairs to at most \\n - 1\\; if all three
together still come to \\n\\ or more, they are set to \\\lfloor r
\rfloor\\, \\\lfloor r \cdot\\ `mn_ratio` \\\rfloor\\ and \\\lfloor r
\cdot\\ `fp_ratio` \\\rfloor\\, with \\r = n / (1 + \\ `mn_ratio` \\+\\
`fp_ratio`\\)\\. If that leaves no neighbour or no further pairs, it is
an error, as in PaCMAP: with the defaults, PaCMAP needs at least 4
samples. Then, because each mid-near pair needs 6 new candidates, there
are at most \\n - 6\\ mid-near pairs.

**Starting coordinates**

- `"pcoa"`: The first `n_axes` axes of
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md), times
  0.01. For Euclidean distances between samples with more than 100
  features, this is PaCMAP's default start (0.01 times the PCA scores).
  If `dm` has fewer than `n_axes` axes with positive eigenvalues, the
  `"random"` start is used instead.

- `"random"`: Normal coordinates with standard deviation 0.0001, as in
  PaCMAP.

- A matrix: Used as is. (PaCMAP standardizes a given matrix's columns
  and multiplies them by 0.0001; do that first to match it.)

**A faster start from
[`pca()`](https://cmmr.github.io/mieco/reference/pca.md).** The PCoA
start reads all the distances at every step of its eigensolver, and can
take about half of the run time for thousands of samples. When `dm`
holds Euclidean distances between the rows of a table you have at hand
(such as
[`euclidean()`](https://cmmr.github.io/mieco/reference/euclidean.md) of
counts, or Hellinger distances, the Euclidean distances after
`norm = "hellinger"`), a PCA of that table gives the same start (the
same axes, up to their signs, which don't change `pacmap()`'s result),
and is far faster when there are fewer features than samples: pass
`init = 0.01 * pca(counts, norm = ..., n_axes = 2)`, with the `norm`
that gave `dm` (see the examples). For other distances, such as
Bray-Curtis, a PCA of suitably transformed counts (e.g.
`norm = "hellinger"`) is a different start, but gave layouts of the same
quality in our tests.

**Differences from PaCMAP**

- PaCMAP takes a feature table, and finds approximate neighbours (with
  FAISS, Annoy or Voyager) under a Euclidean, Manhattan, angular or
  Hamming distance; it does not accept precomputed distances. `pacmap()`
  takes any distances, finds the neighbours exactly, and compares
  mid-near candidates by `dm`. PaCMAP also replaces a table with more
  than 100 features by its first 100 principal components before finding
  neighbours; with `dm`, nothing is approximated.

- PaCMAP computes in single precision; `pacmap()` in double precision.

- The random numbers come from `seed` (PCG streams), not from numba's
  generator, so [`set.seed()`](https://rdrr.io/r/base/Random.html) has
  no effect, and R's random number stream is left untouched. Each
  sample's mid-near and further pairs are drawn from its own two
  streams, so they don't depend on the number of threads. PaCMAP with
  `random_state` reseeds its generator with
  `random_state + i * n_MN + j` for sample \\i\\'s \\j\\th mid-near pair
  and `random_state + i` for its further pairs, so its streams overlap
  between samples. Given the same random draws, `pacmap()` picks the
  same pairs as PaCMAP, and given the same pairs and start, it gives the
  same layout as PaCMAP's code run in double precision.

- PaCMAP hangs when a sample needs more mid-near pairs than there are
  samples to draw 6 candidates from; `pacmap()` uses at most \\n - 6\\.

- \\\sigma_i\\ is the mean distance to the 4th to 6th neighbours, or,
  with fewer than 4 neighbours, to all of them (PaCMAP's would be
  `NaN`). Ties in scaled distance go to the closer neighbour.

- `n_iters` counts all iterations: PaCMAP's single-number `num_iters`
  counts only the third phase.

- A given matrix of starting coordinates is used as is (see above), and
  the result is centered and its axes' signs fixed.

**Speed and memory**

`pacmap()` reads the packed triangle of `dm` directly, keeping only the
`n_neighbors + 50` closest of each sample. Beyond `dm` itself, memory
use is proportional to \\n\\ times the number of pairs per sample.
`cpus` threads find the neighbours, sample the pairs, and compute each
iteration's gradients.

**Reproducibility**

Results are identical from run to run and for any number of `cpus`.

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

## References

Wang, Y., Huang, H., Rudin, C., & Shaposhnik, Y. (2021). Understanding
how dimension reduction tools work: An empirical approach to deciphering
t-SNE, UMAP, TriMap, and PaCMAP for data visualization. *Journal of
Machine Learning Research*, 22(201), 1-73.
<https://jmlr.org/papers/v22/20-1061.html>

Wang, Y., Huang, H., Rudin, C., & Shaposhnik, Y. PaCMAP: Pairwise
Controlled Manifold Approximation Projection. Python package, version
0.9.1 (Apache License 2.0), the basis of this port.
<https://github.com/YingfanWang/PaCMAP>

## See also

[`umap()`](https://cmmr.github.io/mieco/reference/umap.md),
[`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md),
[`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md),
[`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md),
[`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md)

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers.

## Examples

``` r
    dm  <- bray(iris[, 1:4])
    ord <- pacmap(dm)
    plot(ord, 'Species', iris)

    ord
#> # A matrix: 150 samples × 2 axes
#> # Pairwise Controlled Manifold Approximation of Bray-Curtis Dissimilarity
#>    PaCMAP1 PaCMAP2
#>  1    17.3   0.601
#>  2    16.9   3.18
#>  3    17     3.99
#>  4    16.9   3.77
#>  5    17.2   0.867
#>  6    17.1  -1.57
#>  7    17     3.54
#>  8    17.1   1.18
#>  9    16.9   4.08
#> 10    16.8   2.87
#> # … 140 more samples
#> # Use print(x, n = ...) to see more samples
#> # Attributes: method, eig, prop, init, n_iters, n_neighbors, n_mid_near,
#> #   n_further, mn_ratio, fp_ratio

    # The same start from a PCA of the table, for Euclidean distances.
    x   <- iris[, 1:4]
    ord <- pacmap(euclidean(x), init = 0.01 * pca(x, n_axes = 2))
```
