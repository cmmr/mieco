# Cao dissimilarity (CYd)

The Cao (CY) index of dissimilarity (Cao et al. 1997), for counts.

## Usage

``` r
cao(counts, margin = 1L, pairs = NULL, clust = NULL, cpus = n_cpus())
```

## Arguments

- counts:

  A numeric matrix of count data (samples \\\times\\ features).
  Typically contains absolute abundances (integer counts), though
  proportions are also accepted.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- pairs:

  Which combinations of samples should distances be calculated for? The
  default value (`NULL`) calculates all-vs-all. Provide a numeric or
  logical vector specifying positions in the distance matrix to
  calculate. See examples.

- clust:

  Whether and how to cluster the samples (rows and columns) before
  returning the distance matrix: `NULL` (the default) or `FALSE` to keep
  them in their input order, or one of
  [`stats::hclust()`](https://rdrr.io/r/stats/hclust.html)'s linkage
  methods, `"average"` (UPGMA), `"complete"`, `"single"`, `"ward.D"`,
  `"ward.D2"`, `"mcquitty"` (WPGMA), `"median"` or `"centroid"`, or
  `"pcoa"` to order them along the first axis of
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md) (those at
  one place on it, and all of them when every distance is the same, stay
  in their input order). Samples or clusters that are equally far apart
  are merged in the input's order (see
  [mieco_clustering](https://cmmr.github.io/mieco/reference/mieco_clustering.md)).
  Clustering **reorders the samples** of the result, with their labels
  (samples without names are labelled with their positions in the
  input): its `order` attribute gives each one's position in the input,
  so that `meta[attr(d, "order"), ]` lines metadata up with them.
  mieco's ordinations and tests put the samples back in their input
  order before analysing them, so give them metadata in its usual order.
  Other packages see the reordered matrix: give them metadata reordered
  by `order`, or matched by name. The matrix's `.mieco` list keeps
  `clust` (`FALSE` as `"none"`; see
  [mieco](https://cmmr.github.io/mieco/reference/mieco.md)), which
  [`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  follows: with `NULL` it clusters the samples for the heatmap
  (`"average"`), and with `"none"` it keeps their order. `clust` needs
  every distance, so it cannot be used with `pairs`.
  [`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md)'s
  similarities are clustered as \\1 - \rho_p\\.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Details

The Cao dissimilarity is defined as:
\$\$\frac{1}{S}\sum\_{i=1}^{S}\left\[\ln\frac{X_i + Y_i}{2} -
\frac{X_i\ln Y_i + Y_i\ln X_i}{X_i + Y_i}\right\]\$\$

Where:

- \\X_i\\, \\Y_i\\ : Absolute counts of the \\i\\-th feature, each
  raised to at least 0.1 (so zeros count as 0.1).

- \\S\\ : The number of features found in either sample (the sum is over
  those).

It is 0 for identical samples, has no upper limit, and uses natural
logarithms. It is intended for counts: the 0.1 that stands in for zeros
assumes that the smallest non-zero value is 1. mieco doesn't check for
whole numbers (vegan warns).

It equals vegan's `vegdist(x, "cao")`. abdiv's `cy_dissimilarity()` is a
different scaling (base-10 logarithms).

Base R Equivalent:

    x <- ex_counts[1,]
    y <- ex_counts[2,]
    k <- x > 0 | y > 0
    x <- pmax(x[k], 0.1); y <- pmax(y[k], 0.1); n <- x + y
    mean(log(n / 2) - (x * log(y) + y * log(x)) / n)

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

Cao, Y., Williams, W. P., & Bark, A. W. (1997). Similarity measure bias
in river benthic Aufwuchs community analysis. *Water Environment
Research*, 69, 95-106.
[doi:10.2175/106143097X125227](https://doi.org/10.2175/106143097X125227)

## See also

[`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md),
[`vignette('bdiv')`](https://cmmr.github.io/mieco/articles/bdiv.md),
`vignette('bdiv_guide')`

Other Abundance metrics:
[`aitchison()`](https://cmmr.github.io/mieco/reference/aitchison.md),
[`alt_gower()`](https://cmmr.github.io/mieco/reference/alt_gower.md),
[`bhattacharyya()`](https://cmmr.github.io/mieco/reference/bhattacharyya.md),
[`binomial_deviance()`](https://cmmr.github.io/mieco/reference/binomial_deviance.md),
[`bray()`](https://cmmr.github.io/mieco/reference/bray.md),
[`canberra()`](https://cmmr.github.io/mieco/reference/canberra.md),
[`chao_jaccard()`](https://cmmr.github.io/mieco/reference/chao_jaccard.md),
[`chebyshev()`](https://cmmr.github.io/mieco/reference/chebyshev.md),
[`chisq_distance()`](https://cmmr.github.io/mieco/reference/chisq_distance.md),
[`chord()`](https://cmmr.github.io/mieco/reference/chord.md),
[`clark()`](https://cmmr.github.io/mieco/reference/clark.md),
[`divergence()`](https://cmmr.github.io/mieco/reference/divergence.md),
[`euclidean()`](https://cmmr.github.io/mieco/reference/euclidean.md),
[`gower()`](https://cmmr.github.io/mieco/reference/gower.md),
[`hellinger()`](https://cmmr.github.io/mieco/reference/hellinger.md),
[`horn()`](https://cmmr.github.io/mieco/reference/horn.md),
[`jensen()`](https://cmmr.github.io/mieco/reference/jensen.md),
[`jsd()`](https://cmmr.github.io/mieco/reference/jsd.md),
[`kulczynski()`](https://cmmr.github.io/mieco/reference/kulczynski.md),
[`lorentzian()`](https://cmmr.github.io/mieco/reference/lorentzian.md),
[`mahalanobis_distance()`](https://cmmr.github.io/mieco/reference/mahalanobis_distance.md),
[`manhattan()`](https://cmmr.github.io/mieco/reference/manhattan.md),
[`matusita()`](https://cmmr.github.io/mieco/reference/matusita.md),
[`minkowski()`](https://cmmr.github.io/mieco/reference/minkowski.md),
[`morisita()`](https://cmmr.github.io/mieco/reference/morisita.md),
[`motyka()`](https://cmmr.github.io/mieco/reference/motyka.md),
[`psym_chisq()`](https://cmmr.github.io/mieco/reference/psym_chisq.md),
[`robust_aitchison()`](https://cmmr.github.io/mieco/reference/robust_aitchison.md),
[`soergel()`](https://cmmr.github.io/mieco/reference/soergel.md),
[`squared_chisq()`](https://cmmr.github.io/mieco/reference/squared_chisq.md),
[`squared_chord()`](https://cmmr.github.io/mieco/reference/squared_chord.md),
[`squared_euclidean()`](https://cmmr.github.io/mieco/reference/squared_euclidean.md),
[`topsoe()`](https://cmmr.github.io/mieco/reference/topsoe.md),
[`wave_hedges()`](https://cmmr.github.io/mieco/reference/wave_hedges.md)

## Examples

``` r
    cao(ex_counts)
#> # A dist: 4 samples (lower triangle)
#> # Cao Dissimilarity (CYd)
#>       Saliva Gums Nose
#> Gums   0.535
#> Nose   4.11  3.9
#> Stool  3.06  2.83 4.15
#> # Attributes: method
```
