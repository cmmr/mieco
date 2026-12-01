# Hellinger distance

A distance metric related to the Bhattacharyya distance, often used for
community data with many zeros.

## Usage

``` r
hellinger(counts, margin = 1L, pairs = NULL, clust = NULL, cpus = n_cpus())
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
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md). Clustering
  **reorders the samples** of the result, with their labels (samples
  without names are labelled with their positions in the input): its
  `order` attribute gives each one's position in the input, so that
  `meta[attr(d, "order"), ]` lines metadata up with them. mieco's
  ordinations and tests put the samples back in their input order before
  analysing them, so give them metadata in its usual order. Other
  packages see the reordered matrix: give them metadata reordered by
  `order`, or matched by name. The matrix's `display` list keeps `clust`
  (`FALSE` as `"none"`; see
  [mieco_display](https://cmmr.github.io/mieco/reference/mieco_display.md)),
  which
  [`plot.mieco_dist()`](https://cmmr.github.io/mieco/reference/plot.mieco_dist.md)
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

The Hellinger distance is defined as:
\$\$\sqrt{\sum\_{i=1}^{n}(\sqrt{P_i} - \sqrt{Q_i})^{2}}\$\$

Where:

- \\P_i\\, \\Q_i\\ : Proportional abundances of the \\i\\-th feature.

- \\n\\ : The number of features.

Base R Equivalent:

    x <- ex_counts[1,]; p <- x / sum(x)
    y <- ex_counts[2,]; q <- y / sum(y)
    sqrt(sum((sqrt(p) - sqrt(q)) ^ 2))

## Input Types

The `counts` parameter is designed to accept a simple numeric matrix,
but seamlessly supports objects from the following biological data
packages:

- `phyloseq`

- `rbiom`

- `SummarizedExperiment`

- `TreeSummarizedExperiment`

For large datasets, standard matrix operations may be slow. See
[`vignette('performance')`](https://cmmr.github.io/mieco/articles/performance.md)
for details on using optimized formats (e.g. sparse matrices) and
parallel processing.

## References

Rao, C. R. (1995). A review of canonical coordinates and an alternative
to correspondence analysis using Hellinger distance. *Qüestiió*, 19,
23-63.

Hellinger, E. (1909). Neue Begründung der Theorie quadratischer Formen
von unendlichvielen Veränderlichen. *Journal für die reine und
angewandte Mathematik*, 136, 210–271.
[doi:10.1515/crll.1909.136.210](https://doi.org/10.1515/crll.1909.136.210)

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
[`cao()`](https://cmmr.github.io/mieco/reference/cao.md),
[`chao_jaccard()`](https://cmmr.github.io/mieco/reference/chao_jaccard.md),
[`chebyshev()`](https://cmmr.github.io/mieco/reference/chebyshev.md),
[`chisq_distance()`](https://cmmr.github.io/mieco/reference/chisq_distance.md),
[`chord()`](https://cmmr.github.io/mieco/reference/chord.md),
[`clark()`](https://cmmr.github.io/mieco/reference/clark.md),
[`divergence()`](https://cmmr.github.io/mieco/reference/divergence.md),
[`euclidean()`](https://cmmr.github.io/mieco/reference/euclidean.md),
[`gower()`](https://cmmr.github.io/mieco/reference/gower.md),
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
    hellinger(ex_counts)
#> # A dist: 4 samples (lower triangle)
#> # Hellinger Distance
#>       Saliva Gums Nose
#> Gums   0.487
#> Nose   1.29  1.27
#> Stool  1.32  1.33 1.34
#> # Attributes: method
```
