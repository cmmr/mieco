# LargeVis

Ordinates samples from their distances, for plotting beta diversity, by
placing samples that are near neighbours in `dm` near each other on the
plot (Tang et al. 2016).
**[`umap()`](https://cmmr.github.io/mieco/reference/umap.md) has
superseded LargeVis, and is usually preferable**: it grew out of the
same ideas, is faster, and is what most readers know. Use `largevis()`
to compare with earlier work, or for a layout between t-SNE's and
UMAP's. Gives the same layout as `uwot::lvish(batch = TRUE)` from the
same settings, starting coordinates and random seeds.

## Usage

``` r
largevis(
  dm,
  n_axes = 2L,
  perplexity = "auto",
  n_neighbors = "auto",
  n_epochs = "auto",
  learning_rate = 1,
  negative_sample_rate = 5,
  repulsion_strength = 7,
  init = "pcoa",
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
  symmetric numeric matrix of distances. Must not contain `NA`s or
  negative values. Its units don't matter (see "Reproducibility").

- n_axes:

  The number of dimensions. Default: `2`

- perplexity:

  Roughly, how many neighbours each sample's neighbourhood counts, as in
  [`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md): a number
  of at least 1. Change this, rather than `n_neighbors`, to show more
  local detail (lower) or more of the overall layout (higher). Values
  above \\(n - 1) / 3\\ for \\n\\ samples are reduced to that, with a
  warning. `"auto"` uses 50, or \\(n - 1) / 3\\ when that is smaller,
  and says which (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md)).
  Default: `"auto"`

- n_neighbors:

  How many nearest neighbours of each sample (counting the sample
  itself) to use. Must be more than `perplexity`. Values larger than the
  number of samples are reduced to it. `"auto"` uses 3 times the
  perplexity, and says so. When you set it and `perplexity` is `"auto"`,
  that is at most a third of it. Default: `"auto"`

- n_epochs:

  The number of optimization epochs; `0` returns the starting layout.
  `"auto"` uses as many as sample about 10,000 pairs of neighbours for
  each sample, the paper's recommendation, and says how many (see
  "Number of epochs" below). Default: `"auto"`

- learning_rate:

  The initial learning rate (step size) of the optimization. It
  decreases linearly to 0 over the epochs. Default: `1`

- negative_sample_rate:

  How many randomly chosen samples (negative samples) to push away for
  each neighbour pulled closer. Default: `5`

- repulsion_strength:

  The weight of the repulsion from negative samples, relative to the
  attraction of neighbours: the paper's \\\gamma\\. Default: `7`

- init:

  The starting coordinates: `"pcoa"` (the default), `"random"`, or a
  numeric matrix with one row per sample and `n_axes` columns, none of
  them constant. See "Starting coordinates" below.

- seed:

  An integer seed for the random parts of the method: the negative
  samples, and random starting coordinates. The same seed gives the same
  result. Default: `0`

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
named `"LargeVis1"`, `"LargeVis2"`, etc., as described in "Ordination
result" below. `method` is `"largevis"`; `eig` and `prop` are `NA`, as
LargeVis has no eigenvalues. Then come:

- `init`: How the starting coordinates were chosen: `"pcoa"`,
  `"random"`, or `"matrix"` (given in `init`); `"none"` for fewer than 2
  samples, which are placed at 0.

- `n_epochs`: The number of optimization epochs run.

- `perplexity`, `n_neighbors`: The settings used, after any reduction.

## Details

**Method**

1.  **Neighbours.** Each sample's `n_neighbors` - 1 nearest others are
    found exactly from `dm`. Ties go to the sample that comes first.

2.  **Weights.** As in t-SNE, a neighbour \\j\\ of sample \\i\\ gets the
    probability \\p\_{j\|i} \propto \exp(-\beta_i d\_{ij}^2)\\, with
    \\\beta_i\\ chosen by binary search so that the distribution's
    perplexity is `perplexity`. The weight of each pair is \\w\_{ij} =
    (p\_{j\|i} + p\_{i\|j}) / 2n\\.

3.  **Layout.** On the plot, two samples at distance \\d\\ are linked
    with probability \\1 / (1 + d^2)\\. LargeVis looks for the
    coordinates that make the neighbour graph likely: \$\$\sum\_{(i,j)}
    w\_{ij} \left( \log \frac{1}{1 + d\_{ij}^2} + \sum\_{k=1}^{M} \gamma
    \log \left( 1 - \frac{1}{1 + d\_{i j_k}^2} \right) \right),\$\$
    where the \\M\\ (`negative_sample_rate`) samples \\j_k\\ are drawn
    at random for each pair, and \\\gamma\\ is `repulsion_strength`.
    From `init`, stochastic gradient descent samples each pair in
    proportion to its weight, pulls its two samples together, and pushes
    them away from the negative samples.

Unlike t-SNE's, the plot's similarities are not normalized over all
pairs, which is what lets it work pair by pair. The coordinates have no
units, and distances between clusters mean little.

**Optimization, and how it departs from the paper**

The paper's scheme is asynchronous: several threads move samples at the
same time without waiting for each other, so that each move sees
whatever the others have written by then, and no two runs give the same
result. `largevis()` doesn't do that. It uses the optimizer of
[`umap()`](https://cmmr.github.io/mieco/reference/umap.md), uwot's batch
mode: each epoch computes every sample's gradient from the coordinates
at the start of the epoch, on `cpus` threads, then moves all samples at
once by the Adam optimizer (\\\beta_1 = 0.5\\, \\\beta_2 = 0.9\\,
\\\epsilon = 10^{-7}\\). The result is the same for any number of
threads, and keeps neighbours as well as moving the samples pair by pair
does.

These points follow uwot rather than the paper too:

- Negative samples are drawn uniformly, not in proportion to each
  sample's degree to the power 0.75.

- The gradient of the repulsion, \\2 \gamma d / (d^2 (1 + d^2))\\, has
  \\0.1 + d^2\\ in place of \\d^2\\, so that it stays finite; and each
  gradient is clipped to \[-5, 5\] on each axis.

- Pairs are sampled on a regular schedule, in proportion to their
  weights (a pair with half the largest weight in every other epoch),
  rather than at random; pairs too weak to come up once in `n_epochs`
  are left out.

- Neighbours are exact; the paper finds them approximately.

**Number of epochs**

An epoch samples each pair in proportion to its weight, the heaviest
once, so how many pairs an epoch covers depends on the data. The paper
sets the total instead: in proportion to the number of samples, with
10,000 million for 1 million samples. `n_epochs = "auto"` takes the
number of epochs that gives those 10,000 pairs per sample: \\10000 \\ n
\max(w) / \sum w\\, usually 500 to 6000. The time this takes grows in
proportion to the number of samples.

**Starting coordinates**

- `"pcoa"`: The first `n_axes` axes of
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md), each
  centered and scaled to standard deviation 0.0001 (`lvish()`'s
  `"spca"`). Without `n_axes` axes with positive eigenvalues, the random
  start is used instead.

- `"random"`: Normal, with standard deviation 0.0001, from `seed`, as in
  the paper (`lvish()`'s `"lvrandom"`).

- A matrix: Used as is.

**Differences from `uwot::lvish()`**

- `largevis()` always optimizes in batch mode, as `lvish(batch = TRUE)`,
  which is not uwot's default.

- `init` defaults to `"pcoa"`, which keeps more of the overall layout
  than uwot's random start, and doesn't depend on a seed.

- `lvish()`'s default number of epochs gives 1 billion sampled pairs or
  more however few the samples, as the original LargeVis program does:
  millions of epochs for a few hundred samples. See "Number of epochs".

- With fewer samples than `n_neighbors`, `perplexity` and `n_neighbors`
  are reduced instead of being an error.

- Samples that are exact duplicates count each other as neighbours, at
  distance 0. `lvish()` leaves out one duplicate of each such sample.

- A binary search that can't reach the perplexity is redone with no
  limit on its range, as in
  [`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md).

- The random numbers come from `seed`, not from R's random number
  generator. Given the same seeds and starting coordinates, the two give
  the same coordinates (to the last bit, in mieco's tests on x86-64
  Linux).

- Finally, each axis is flipped so that its largest absolute coordinate
  is positive.

**Speed and memory**

Finding the neighbours reads each distance twice, and the layout takes
time proportional to \\n\\: seconds for 1000 samples. `cpus` threads
share the search for neighbours, the weights, the PCoA start, and each
epoch's gradients. Beyond `dm` itself, memory use is proportional to
\\n\\ times `n_neighbors`.

**Reproducibility**

Results are identical from run to run, for any number of `cpus`, and,
from the same `dm`, on any platform (to rounding: the exponentials are
mieco's own, not those of the system's math library).
[`set.seed()`](https://rdrr.io/r/base/Random.html) has no effect, and
R's random number stream is left untouched.

As in [`umap()`](https://cmmr.github.io/mieco/reference/umap.md), the
layout amplifies any difference in the starting coordinates into another
(but equally good) one, and distances computed another way differ in
their last digits. So the `"pcoa"` start is rounded, to steps of
\\2^{-12}\\ (0.0002) of its standard deviation, which leaves none of
that but in very rare cases. `lvish()` doesn't round it.

`dm` is first multiplied by a power of 2 (which is exact) that brings
its largest distance to between 1 and 2, as in
[`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md). So `dm`
times a power of 2 gives exactly the same result. Times another number,
the weights are the same to the tolerance of the search for the
perplexity (about 1 part in 100,000), and the layout can differ as from
another `seed`.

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
`largevis()`,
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

Tang, J., Liu, J., Zhang, M., & Mei, Q. (2016). Visualizing large-scale
and high-dimensional data. *Proceedings of the 25th International
Conference on World Wide Web*, 287-297.
[doi:10.1145/2872427.2883041](https://doi.org/10.1145/2872427.2883041)

Melville, J. (2020). uwot: The Uniform Manifold Approximation and
Projection (UMAP) Method for Dimensionality Reduction. R package. Its
C++ header library (BSD 2-Clause License) is the basis of the graph and
layout code. <https://github.com/jlmelville/uwot>

## See also

[`umap()`](https://cmmr.github.io/mieco/reference/umap.md),
[`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md),
[`pacmap()`](https://cmmr.github.io/mieco/reference/pacmap.md),
[`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md),
[`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md),
[`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md)

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers.

## Examples

``` r
    dm  <- bray(iris[, 1:4])
    ord <- largevis(dm)
#> perplexity = 49.67: the most that 150 samples allow, (n - 1) / 3.
#> n_neighbors = 149: 3 times the perplexity.
#> n_epochs = 612: about 10,000 neighbour pairs sampled per sample.
    plot(ord, 'Species', iris)

    ord
#> # A matrix: 150 samples × 2 axes
#> # LargeVis of Bray-Curtis Dissimilarity
#>    LargeVis1 LargeVis2
#>  1      18.3      6.75
#>  2      15.7      8.74
#>  3      16.4      7.87
#>  4      14.4      6.14
#>  5      18.6      5.47
#>  6      16.4      3.53
#>  7      13.3      6.01
#>  8      14.4      5.1
#>  9      15.3      8.36
#> 10      15.9      7.31
#> # … 140 more samples
#> # Use print(x, n = ...) to see more samples
#> # Attributes: method, eig, prop, init, n_epochs, perplexity, n_neighbors
```
