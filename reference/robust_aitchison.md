# Robust Aitchison distance

Calculates the pairwise Robust Aitchison distance for compositional
data. This method is specifically engineered for sparse datasets - such
as microbiome OTU/ASV tables - by calculating distances based only on
observed positive abundances, avoiding the need for pseudo-counts.

## Usage

``` r
robust_aitchison(
  counts,
  margin = 1L,
  pairs = NULL,
  clust = NULL,
  cpus = n_cpus()
)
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

The Robust Aitchison distance is defined as: \$\$\sqrt{\sum\_{i=1}^{n}
(X^\*\_i - Y^\*\_i)^2}\$\$

Where:

- \\X^\*\_i\\, \\Y^\*\_i\\ : The rclr-transformed counts for the
  \\i\\-th feature. For a given sample \\X\\, \\X^\*\_i = \ln(X_i) -
  X_L\\ if \\X_i \> 0\\, and \\0\\ otherwise.

- \\X_L\\, \\Y_L\\ : Mean log of strictly positive abundances. \\X_L =
  \frac{1}{\|P_X\|}\sum\_{j \in P_X} \ln{X_j}\\, where \\P_X\\ is the
  set of indices where \\X \> 0\\.

- \\\|P_X\|\\, \\\|P_Y\|\\ : The number of strictly positive features in
  the respective samples.

- \\n\\ : The total number of features.

Base R Equivalent:

    x <- ifelse(x > 0, log(x) - mean(log(x[x > 0])), 0)
    y <- ifelse(y > 0, log(y) - mean(log(y[y > 0])), 0)
    sqrt(sum((x-y)^2)) # Euclidean distance

**Sequencing depth.** It uses the same robust clr as
[`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md), so the
caveat about sequencing depth there applies too: an inference, since
Schloss (2026) benchmarked robust Aitchison PCA, not this distance
alone. See "Sequencing depth" in
[`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md) for a check,
and
[`beta_div_rarefied()`](https://cmmr.github.io/mieco/reference/rarefied_diversity.md)
for a rarefied alternative.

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

Martino, C., Morton, J. T., Marotz, C. A., Thompson, L. R., Tripathi,
A., Knight, R., & Zengler, K. (2019). A novel sparse compositional
technique reveals microbial perturbations. *mSystems*, 4(1), e00016-19.
[doi:10.1128/mSystems.00016-19](https://doi.org/10.1128/mSystems.00016-19)

Schloss, P. D. (2026). Rarefaction is better than robust Aitchison PCA
and other compositional data analysis methods at controlling for uneven
sequencing effort. *mSystems*, 11, e00930-26.
[doi:10.1128/msystems.00930-26](https://doi.org/10.1128/msystems.00930-26)

## See also

[`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md),
[`aitchison()`](https://cmmr.github.io/mieco/reference/aitchison.md)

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
[`soergel()`](https://cmmr.github.io/mieco/reference/soergel.md),
[`squared_chisq()`](https://cmmr.github.io/mieco/reference/squared_chisq.md),
[`squared_chord()`](https://cmmr.github.io/mieco/reference/squared_chord.md),
[`squared_euclidean()`](https://cmmr.github.io/mieco/reference/squared_euclidean.md),
[`topsoe()`](https://cmmr.github.io/mieco/reference/topsoe.md),
[`wave_hedges()`](https://cmmr.github.io/mieco/reference/wave_hedges.md)

## Examples

``` r
    robust_aitchison(ex_counts)
#> # A dist: 4 samples (lower triangle)
#> # Robust Aitchison Distance
#>       Saliva Gums Nose
#> Gums    3.28
#> Nose    8.35 9.71
#> Stool   9.46 9.42 9.83
#> # Attributes: method
```
