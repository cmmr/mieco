# Potential of Heat-diffusion for Affinity-based Trajectory Embedding (PHATE)

Ordinates samples from their distances, for plotting beta diversity, by
where a random walk among near neighbours takes each of them: samples
whose walks spread alike, near and far, are placed close together. Shows
trajectories, branches and gradients, such as time series and
successions, in two dimensions, with much of the noise around them
smoothed away (Moon et al. 2019).

## Usage

``` r
phate(
  dm,
  n_axes = 2L,
  n_neighbors = "auto",
  decay = 40,
  t = "auto",
  gamma = 1,
  seed = 0L,
  cpus = n_cpus()
)
```

## Arguments

- dm:

  A `dist` object, such as from
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md) or
  [`bray()`](https://cmmr.github.io/mieco/reference/bray.md), or a
  symmetric numeric matrix of distances. Must not contain `NA`s or
  negative values.

- n_axes:

  The number of dimensions. Default: `2`. Reduced to \\n - 1\\ for \\n\\
  samples.

- n_neighbors:

  Which neighbour's distance sets how far each sample's kernel reaches:
  that of its `n_neighbors`-th nearest (not counting the sample itself).
  Larger values link more samples and smooth more. Values larger than
  \\n - 1\\ are reduced to \\n - 1\\, with a warning. `"auto"` uses 5,
  or \\n - 1\\ when that is smaller, and says which (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md)).
  Default: `"auto"`

- decay:

  How sharply the kernel falls off around that distance: the exponent
  \\\alpha\\ below. A number greater than 0; `2` is a Gaussian kernel,
  and large values are close to linking each sample to its `n_neighbors`
  nearest, equally. Default: `40`

- t:

  The diffusion time: how many steps the random walk takes. A whole
  number of at least 1. More steps smooth away more: first noise, then
  real structure. `"auto"` (the default) chooses it from 1 to 100, by
  the knee of the von Neumann entropy (see "Diffusion time" below), and
  says which.

- gamma:

  Which distance between the walks' probabilities to use, from `-1` to
  `1`: `1` (the default) compares their logarithms (PHATE's potential
  distance), `0` their square roots (the Hellinger distance), and `-1`
  the probabilities themselves. Lower values give more weight to near
  neighbours, and less to the overall shape.

- seed:

  An integer seed. Only used when the potential distances have fewer
  than `n_axes` dimensions, for the starting coordinates of the axes
  that are left over; otherwise the result is the same for any seed.
  Default: `0`

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A numeric matrix with one row per sample and one column per dimension,
named `"PHATE1"`, `"PHATE2"`, etc., as described in "Ordination result"
below. `method` is `"phate"`; `eig` and `prop` are `NA`, as metric MDS
has no eigenvalues. Then come:

- `t`: The diffusion time used.

- `n_neighbors`, `decay`, `gamma`: The settings used.

- `stress`: How well the coordinates' distances fit the potential
  distances, from 0 (a perfect fit) to 1, as
  [`mds()`](https://cmmr.github.io/mieco/reference/mds.md)'s.

- `converged`, `n_iters`: Whether the last step's fit had converged, and
  in how many iterations.

- `components`: The number of connected components of the kernel's
  graph. `1` if it is connected (see below).

- `membership`: Each sample's component, an integer vector named by
  sample. Components are numbered in order of their first sample.

- `entropy`: With `t = "auto"`, the von Neumann entropy at each
  diffusion time from 1 to 100. `plot(attr(x, 'entropy'), type = 'l')`
  shows the curve whose knee was chosen.

## Details

**Which ordination?**
[`diffusion_map()`](https://cmmr.github.io/mieco/reference/diffusion_map.md)
runs the same kind of walk, but needs an axis or more for each branch;
`phate()` fits all of them into the `n_axes` you ask for.
[`umap()`](https://cmmr.github.io/mieco/reference/umap.md) and
[`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md) show clusters
more sharply, but tend to break a gradient into pieces, whose places
relative to each other mean little. For distances that mostly follow one
or two linear trends,
[`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md) is simpler
and shows the distances themselves.

**Method**

1.  **Kernel.** With \\\varepsilon_i\\ the distance from sample \\i\\ to
    its `n_neighbors`-th nearest neighbour, two samples at distance
    \\d\_{ij}\\ are linked with the weight \$\$K\_{ij} = \frac{1}{2}
    \exp(-(d\_{ij} / \varepsilon_i)^\alpha) + \frac{1}{2} \exp(-(d\_{ij}
    / \varepsilon_j)^\alpha),\$\$ where \\\alpha\\ is `decay`. The
    kernel is wide where samples are sparse, and narrow where they are
    dense. An exponential below \\10^{-4}\\ counts as 0.

2.  **Random walk.** \\P\_{ij} = K\_{ij} / \sum_l K\_{il}\\ is the
    probability of a step from \\i\\ to \\j\\, and row \\i\\ of \\P^t\\
    holds the probabilities \\p^t_i\\ of where a walk from \\i\\ is
    after \\t\\ steps.

3.  **Potential distances.** \\V\_{ij} = \\ U_i - U_j \\\\, the
    Euclidean distance between the potentials \\U_i = -\log p^t_i\\. The
    logarithm makes them as sensitive to the chances of getting to
    far-away samples as to near ones, which is what shows the overall
    shape. For other values of `gamma`, \\U_i = (p^t_i)^h / h\\, where
    \\h = (1 - \gamma) / 2\\.

4.  **Embedding.** Metric MDS of \\V\\, by the SMACOF algorithm of
    [`mds()`](https://cmmr.github.io/mieco/reference/mds.md), from the
    PCoA solution alone (as `mds(V, n_starts = 0)`), for at most 1000
    iterations. The coordinates are centered and rotated to their
    principal axes, and each axis is flipped so that its largest
    absolute coordinate is positive.

Distances on the plot are in units of the potential, not of `dm`, and
`dm` times a constant gives the same result.

**Diffusion time**

The von Neumann entropy at time \\t\\ is the Shannon entropy of the
eigenvalues of \\P^t\\, \\\|\lambda_i\|^t\\, scaled to sum to 1: about
the logarithm of how many dimensions the walk still tells apart. It
falls fast while noise is smoothed away, then slowly, as structure is.
With `t = "auto"`, `phate()` computes it for \\t\\ from 1 to 100 and
takes the knee between the two: the \\t\\ for which two straight lines,
fitted by least squares to the curve up to \\t\\ and from \\t\\ on,
leave the smallest sum of absolute errors.

The plot is usually much the same over a range of times around the knee;
try a few. If it looks noisy, raise `t`; if branches have merged, lower
it.

**Disconnected neighbour graphs**

If the kernel links the samples in several separate groups (its graph
has more than one connected component), no walk gets from one to
another. Then how far apart those groups are placed only reflects the
constant that stands in for a probability of 0, not how far apart they
are in `dm`, while the structure within each is shown as usual.
`phate()` warns about it. Raise `n_neighbors` to connect the graph.

**Differences from PHATE**

`phate()` is mieco's own implementation, written from the paper; it
contains no code of the `phate` Python package or of `phateR`. It is the
exact method of the paper's Table S1. In comparison with the Python
package:

- It takes distances. PHATE takes a feature table, replaces one with
  many features by its first 100 principal components, and finds
  neighbours by Euclidean distance unless told otherwise
  (`knn_dist = "precomputed"` takes distances there).

- PHATE's faster approximation for many samples, by landmarks (from 2000
  samples, by default), is not offered.

- The logarithm of a probability of 0 is infinite, and the paper doesn't
  say what to do with it. `phate()` adds \\2^{-26}\\ (about \\1.5 \times
  10^{-8}\\, the square root of the machine precision) to the
  probabilities first. The choice changes the largest potential
  distances, those between samples that a walk of `t` steps hardly ever
  links, and with them the scale of the plot and slightly its shape.

- The automatic `t` follows the paper's description, and can come out a
  step or two from PHATE's.

- PHATE fits the last step by stochastic gradient descent by default,
  which is faster for many samples but ends with a somewhat higher
  stress; `phate()` uses SMACOF, as the paper did
  (`mds_solver = "smacof"`).

**Speed and memory**

The kernel is sparse (except for a small `decay`), so that `t` steps of
the walk take time in proportion to \\t n\\ times the number of links.
The potential distances take \\n^3 / 2\\ operations, choosing `t`
another \\4 n^3 / 3\\, and each iteration of the embedding \\n^2\\; all
are divided among `cpus` threads. Memory holds an \\n \times n\\ matrix
while `t` is chosen, then another for the potentials, and their
distances: about 24 \\n^2\\ bytes at most, with `dm` itself (600 MB for
5,000 samples).

**Reproducibility**

Given the same `dm` and arguments, results, including all attributes,
are bit-for-bit identical from run to run, in fresh R sessions, and for
any number of `cpus`. No random numbers are drawn from R, so
[`set.seed()`](https://rdrr.io/r/base/Random.html) has no effect and R's
random number stream is left untouched.

**Same names in other packages**

`phateR::phate()` takes a feature table and returns a list. Whichever
package was attached last masks the other's function; write
`mieco::phate()` to be sure.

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
[`umap()`](https://cmmr.github.io/mieco/reference/umap.md), `phate()`,
[`diffusion_map()`](https://cmmr.github.io/mieco/reference/diffusion_map.md),
and so
[`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md))
returns the same kind of object: a numeric matrix with one row per
sample and one column per axis, so that it can go straight into a data
frame. Rows are named after the samples, when the input has names.
Columns are named after the method: `"PCoA1"`, `"PC1"`, `"RPCA1"`,
`"dbRDA1"` or `"CAP1"` (then `"MDS1"` for unconstrained axes), `"MDS1"`,
`"NMDS1"`, `"Isomap1"`, `"TSNE1"`, `"UMAP1"`, `"DC1"`, and so on.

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

## References

Moon, K. R., van Dijk, D., Wang, Z., Gigante, S., Burkhardt, D. B.,
Chen, W. S., Yim, K., van den Elzen, A., Hirn, M. J., Coifman, R. R.,
Ivanova, N. B., Wolf, G., & Krishnaswamy, S. (2019). Visualizing
structure and transitions in high-dimensional biological data. *Nature
Biotechnology*, 37(12), 1482-1492.
[doi:10.1038/s41587-019-0336-3](https://doi.org/10.1038/s41587-019-0336-3)

de Leeuw, J. (1977). Applications of convex analysis to multidimensional
scaling. In J. R. Barra, F. Brodeau, G. Romier, & B. van Cutsem (Eds.),
*Recent Developments in Statistics* (pp. 133-145). North Holland.

Borg, I., & Groenen, P. J. F. (2005). *Modern Multidimensional Scaling:
Theory and Applications* (2nd ed.). Springer.
[doi:10.1007/0-387-28981-X](https://doi.org/10.1007/0-387-28981-X)

## See also

[`diffusion_map()`](https://cmmr.github.io/mieco/reference/diffusion_map.md),
[`umap()`](https://cmmr.github.io/mieco/reference/umap.md),
[`mds()`](https://cmmr.github.io/mieco/reference/mds.md),
[`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md),
[`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md)

## Examples

``` r
    dm  <- bray(iris[, 1:4])
    # Enough neighbours to link setosa to the other two species.
    ord <- phate(dm, n_neighbors = 30)
#> t = 12: the knee of the von Neumann entropy.
    plot(ord, 'Species', iris)

    ord
#> # A matrix: 150 samples × 2 axes
#> # Potential of Heat-diffusion for Affinity-based Trajectory Embedding of Bray-Curtis Dissimilarity
#>    PHATE1 PHATE2
#>  1   84.3 -0.443
#>  2   85.3 -1.14
#>  3   86.6 -2.12
#>  4   86.7 -2.13
#>  5   85.2 -1.05
#>  6   83.1  0.467
#>  7   85.8 -1.51
#>  8   84.4 -0.462
#>  9   86.8 -2.23
#> 10   84.3 -0.401
#> # … 140 more samples
#> # Use print(x, n = ...) to see more samples
#> # Attributes: method, eig, prop, t, n_neighbors, decay, gamma, stress,
#> #   converged, n_iters, components, membership, entropy

    # The entropy curve, and the time chosen at its knee.
    plot(attr(ord, 'entropy'), type = 'l', xlab = 't', ylab = 'Entropy')
    abline(v = attr(ord, 't'), lty = 2)

```
