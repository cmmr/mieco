# Detrended Correspondence Analysis (DCA)

Unconstrained ordination of samples from their feature abundances: a
correspondence analysis whose second and later axes have the arch that a
long gradient leaves there flattened out, and whose axes are stretched
to units of species turnover (Hill & Gauch 1980). Its first axis's
**gradient length** is still widely used to choose between linear and
unimodal methods. Gives the same results as `vegan::decorana()`.

## Usage

``` r
dca(
  counts,
  margin = 1L,
  n_axes = 3L,
  n_segments = 26L,
  n_rescales = 4L,
  downweight = FALSE,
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

- n_segments:

  How many segments the earlier axes are cut into to detrend a later
  one: a whole number from 10 to 46. More segments follow a sharper
  arch, and remove more besides. The same as `mk` in
  `vegan::decorana()`. Default: `26`

- n_rescales:

  How many times to rescale each axis, so that species turnover is even
  along it: a whole number from 0 to 20. With `0`, axes are neither
  stretched nor in units of turnover, though their average scale is. The
  same as `iresc` in `vegan::decorana()`. Default: `4`

- downweight:

  Give rare features less weight? Features that are less than a fifth as
  frequent as the commonest have their abundances reduced in proportion
  (see "Rare features" below). The same as `iweigh` in
  `vegan::decorana()`. Default: `FALSE`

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
`"DCA1"`, `"DCA2"`, etc., as described in "Ordination result" below. The
values are what `vegan::scores(vegan::decorana(counts))` returns, in
units of species turnover (SD), with 0 at the samples' weighted mean.
Its attributes are:

- `method`: `"dca"`.

- `eig`: The eigenvalue of each axis, from the averaging that finds it,
  detrended but not yet rescaled: `vegan`'s "Decorana values".

- `prop`: `NA`. The axes don't divide up the table's inertia, so there
  is no proportion explained.

- `axis_lengths`: **The gradient lengths**, in SD units: the range of
  the sample scores on each axis (`vegan`'s "Axis lengths"). `NA` for an
  axis that only separates samples that share no features.

- `loadings`: The species scores: one row per feature and one column per
  axis, on the same scale as the samples:
  `vegan::scores(x, display = "species")`. A sample's score is the
  weighted mean of its features'. Features with no observations get `0`.

- `dispersion`: The weighted variance of the sample scores over that of
  the species scores, on the finished axes: what `vegan` prints as
  "Eigenvalues". The same as `eig` for the first axis when
  `n_rescales = 0`.

- `origin`: How far each axis's origin is from its first sample. Add it
  to an axis for DECORANA's own scale, on which the lowest sample score
  is 0.

- `weights`: Each sample's weight, its share of the table's grand total
  (summing to 1), named by sample.
  [plot()](https://cmmr.github.io/mieco/reference/ord_plots.md) uses
  them for the centres and covariances of its group `ellipses` and
  `spiders`.

- `downweights`: With `downweight = TRUE`, what each feature's
  abundances were multiplied by.

`as.data.frame(x, part = "axes")` has the eigenvalues, dispersions and
gradient lengths in one table.

## Details

**Prefer NMDS for showing samples.** DCA is offered for the gradient
length, and for comparison with published work. Detrending removes any
second gradient that happens to depend on the first along with the arch,
and it can add shapes of its own, typically a triangle or a diamond. In
simulations of communities with known gradients, non-metric
multidimensional scaling recovered them more reliably (Minchin 1987).
Use [`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md) on a
[`bray()`](https://cmmr.github.io/mieco/reference/bray.md) distance
matrix instead, or
[`ca()`](https://cmmr.github.io/mieco/reference/ca.md) to see the arch.

**Gradient length: a linear or a unimodal method?**

An axis's length says how much the community turns over along it. A
species that rises and falls along the gradient as a normal curve has a
standard deviation of about 1, so it appears, peaks and disappears again
within about 4 units, and samples 4 units apart have hardly any species
in common. A common rule of thumb looks at the longest axis, usually the
first (Leps & Smilauer 2003):

- **More than 4 SD**: species peak and vanish along the gradient, so
  unimodal methods suit:
  [`cca()`](https://cmmr.github.io/mieco/reference/cca.md),
  [`ca()`](https://cmmr.github.io/mieco/reference/ca.md).

- **Less than 3 SD**: species mostly just increase or decrease, so
  linear methods suit:
  [`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
  [`pca()`](https://cmmr.github.io/mieco/reference/pca.md).

- **In between**, either will do.

It is a rule for choosing between those two families, and no test of
anything. Linear methods on Hellinger-transformed counts
(`rda(counts, norm = "hellinger")`), and distance-based ones
([`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md)) work for
long gradients too (Legendre & Gallagher 2001).

    attr(dca(counts), 'axis_lengths')

**Method**

Correspondence analysis averages back and forth: a sample's score is the
weighted mean of its species' scores, and a species' the weighted mean
of its samples', until neither changes but for a constant factor, the
eigenvalue. DCA changes two things.

*Detrending.* For the second and later axes, each round of averaging
first removes from the sample scores any trend along the axes already
found. An axis is cut into `n_segments` equal segments. The weighted
mean score is taken over every three neighbouring segments, then the
mean of every three neighbouring means, and that is subtracted from the
scores of the samples in the middle segment. For a third axis, this is
done along the first axis, the second, and the first again, and so on.

*Rescaling.* The axis found is then stretched where samples hold species
of similar scores, and shrunk where theirs are spread out, until the
variance of the species' scores within a sample is about 1 all along. In
each round, the axis is cut into five segments per unit of its length
(at least 10, at most 45). A segment's within-sample variance is that of
its samples, corrected for how few species they have, and smoothed over
the segments around it; with \\v\\ that variance and \\L\\ the axis's
length, the segment's length is divided by \\\sqrt{v + 0.2 / L}\\.
Before and after each round, the whole axis is scaled so that the
variance averages 1.

For given earlier axes, an axis is the leading eigenvector of a fixed
matrix (not a symmetric one), so `dca()` finds it by Arnoldi iteration,
from products with the table's non-zero values alone. A sparse table is
never made dense.

**Rare features**

`downweight = TRUE` measures how frequent a feature is by its effective
number of samples, \\(\sum x)^2 / \sum x^2\\ over its abundances \\x\\:
the number of samples it is in, if equally abundant in each. Features
with less than a fifth of the largest such number have their abundances
multiplied by their share of that fifth (Hill 1979), as
`vegan::downweight()` does.

**Matching vegan**

`dca()` gives the same sample and species scores, decorana values,
eigenvalues (`dispersion`) and axis lengths as `vegan::decorana()`,
which is DECORANA with the corrections of Oksanen & Minchin (1997),
signs of the axes included. The decorana values agree to 10 digits or
more, and the scores to between 5 and 9, which is as far as
`decorana()`'s own iteration goes before it stops; `dca()` goes on to
rounding. The differences:

- `n_axes` can be any number; `decorana()` always gives 4 axes. Axes
  with an eigenvalue of 0, common with few samples, are left out with a
  warning, where `decorana()` returns zeros.

- `ira = 1`, basic reciprocal averaging, is
  [`ca()`](https://cmmr.github.io/mieco/reference/ca.md). The piecewise
  transformation of the abundances (`before`, `after`) and the shortest
  gradient to rescale (`short`) are not offered.

- **Samples with a single feature** have no variance within them, and
  how far `decorana()` smooths around them depends on rounding, and on
  the units of the table: it can give other results for `counts / 100`.
  `dca()` gives the same results in any units, and usually
  `decorana()`'s for tables of large counts.

- **Samples that share no features** with the others make a first axis
  that only tells the groups apart, with an eigenvalue of 1 and nothing
  to scale it by. `dca()` warns, and gives the axis no length. With
  three groups or more, that axis isn't unique. Analyse such groups on
  their own.

Hill's original program could differ in the last decimals, and with the
order of the samples (Oksanen & Minchin 1997).

**Same names in other packages**

`vegan` calls this method `decorana()`, so nothing is masked.

**Axis signs and reproducibility**

An eigenvector's sign is arbitrary, and DCA's rescaling is not quite the
same from either end. `dca()` puts the species furthest from the centre
on the positive side, before rescaling, as `decorana()` does. Results
are identical from run to run and for any number of `cpus`.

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

Hill, M. O., & Gauch, H. G. (1980). Detrended correspondence analysis:
an improved ordination technique. *Vegetatio*, 42, 47-58.
[doi:10.1007/BF00048870](https://doi.org/10.1007/BF00048870)

Hill, M. O. (1979). *DECORANA: a FORTRAN program for detrended
correspondence analysis and reciprocal averaging*. Ecology and
Systematics, Cornell University, Ithaca, New York.

Minchin, P. R. (1987). An evaluation of the relative robustness of
techniques for ecological ordination. *Vegetatio*, 69, 89-107.
[doi:10.1007/BF00038690](https://doi.org/10.1007/BF00038690)

Oksanen, J., & Minchin, P. R. (1997). Instability of ordination results
under changes in input data order: explanations and remedies. *Journal
of Vegetation Science*, 8(3), 447-454.
[doi:10.2307/3237336](https://doi.org/10.2307/3237336)

Lepš, J., & Šmilauer, P. (2003). *Multivariate Analysis of Ecological
Data using CANOCO*. Cambridge University Press.
[doi:10.1017/CBO9780511615146](https://doi.org/10.1017/CBO9780511615146)

Legendre, P., & Gallagher, E. D. (2001). Ecologically meaningful
transformations for ordination of species data. *Oecologia*, 129(2),
271-280.
[doi:10.1007/s004420100716](https://doi.org/10.1007/s004420100716)

## See also

[`ca()`](https://cmmr.github.io/mieco/reference/ca.md),
[`cca()`](https://cmmr.github.io/mieco/reference/cca.md),
[`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
[`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md),
[`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md)

## Examples

``` r
    counts <- round(iris[, 1:4] * 10)
    ord    <- dca(counts)
    ord
#> # A matrix: 150 samples × 3 axes
#> # Detrended Correspondence Analysis
#> # Gradient lengths: 0.69, 0.22, 0.19 SD
#>      DCA1     DCA2     DCA3
#>  1 -0.386 -0.0509   0.0146
#>  2 -0.346 -0.0822  -0.0197
#>  3 -0.379 -0.05     0.0149
#>  4 -0.344 -0.0577  -0.00169
#>  5 -0.395 -0.0371   0.0277
#>  6 -0.345 -0.00718  0.0499
#>  7 -0.365 -0.00801  0.0515
#>  8 -0.366 -0.0557   0.00509
#>  9 -0.341 -0.0609  -0.0038
#> 10 -0.36  -0.0974  -0.0372
#> # … 140 more samples
#> # Use print(x, n = ...) to see more samples
#> # Attributes: method, eig, prop, axis_lengths, loadings, dispersion, origin,
#> #   weights

    # The gradient lengths, in SD units: far below 3, so a linear method
    # (rda() or pca()) suits these data.
    attr(ord, 'axis_lengths')
#>      DCA1      DCA2      DCA3 
#> 0.6895975 0.2158671 0.1884618 
    as.data.frame(ord, part = 'axes')
#>   axis   eigenvalue proportion  dispersion    length
#> 1 DCA1 0.0612873894         NA 0.060632768 0.6895975
#> 2 DCA2 0.0019162664         NA 0.003349670 0.2158671
#> 3 DCA3 0.0007236013         NA 0.002269693 0.1884618

    plot(ord, 'Species', iris)
#> Plotting with plot_scatter(). Also available for this object: plot_rank().

```
