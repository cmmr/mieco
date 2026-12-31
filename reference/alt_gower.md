# Alternative Gower distance

The mean absolute difference over the features found in either sample
(Anderson et al. 2006), vegan's `"altGower"`.

## Usage

``` r
alt_gower(
  counts,
  margin = 1L,
  norm = "none",
  pseudocount = "auto",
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

The alternative Gower distance is defined as:
\$\$\frac{1}{N_Z}\sum\_{i=1}^{n}\|X_i - Y_i\|\$\$

Where:

- \\X_i\\, \\Y_i\\ : Absolute counts of the \\i\\-th feature.

- \\N_Z\\ : The number of features that are not zero in both samples.

- \\n\\ : The number of features.

Unlike [`gower()`](https://cmmr.github.io/mieco/reference/gower.md), it
doesn't scale each feature by its range, and it leaves out the features
absent from both samples. With `norm = 'binary'` it is \\(A + B - 2J) /
(A + B - J)\\, the Jaccard distance, as vegan's
`vegdist(x, "altGower", binary = TRUE)`. With `norm = 'clr'` no value is
zero, so \\N_Z = n\\.

Anderson et al. (2006) apply it to log-transformed counts, as vegan's
example does with `decostand(x, "log")`: \\\log_2(x) + 1\\ for \\x \>
0\\, and 0 for zeros. That is not mieco's `norm = 'log'` (the log of
proportions, see
[`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md));
transform the counts first to follow them.

It equals vegan's `vegdist(x, "altGower")` and abdiv's
`modified_mean_character_difference()`.

Base R Equivalent:

    x <- ex_counts[1,]
    y <- ex_counts[2,]
    sum(abs(x - y)) / sum(x != 0 | y != 0)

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

Anderson, M. J., Ellingsen, K. E., & McArdle, B. H. (2006). Multivariate
dispersion as a measure of beta diversity. *Ecology Letters*, 9(6),
683-693.
[doi:10.1111/j.1461-0248.2006.00926.x](https://doi.org/10.1111/j.1461-0248.2006.00926.x)

## See also

[`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md),
[`gower()`](https://cmmr.github.io/mieco/reference/gower.md),
[`vignette('bdiv')`](https://cmmr.github.io/mieco/articles/bdiv.md),
`vignette('bdiv_guide')`

Other Abundance metrics:
[`aitchison()`](https://cmmr.github.io/mieco/reference/aitchison.md),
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
[`robust_aitchison()`](https://cmmr.github.io/mieco/reference/robust_aitchison.md),
[`soergel()`](https://cmmr.github.io/mieco/reference/soergel.md),
[`squared_chisq()`](https://cmmr.github.io/mieco/reference/squared_chisq.md),
[`squared_chord()`](https://cmmr.github.io/mieco/reference/squared_chord.md),
[`squared_euclidean()`](https://cmmr.github.io/mieco/reference/squared_euclidean.md),
[`topsoe()`](https://cmmr.github.io/mieco/reference/topsoe.md),
[`wave_hedges()`](https://cmmr.github.io/mieco/reference/wave_hedges.md)

## Examples

``` r
    alt_gower(ex_counts)
#> # A dist: 4 samples (lower triangle)
#> # Alternative Gower Distance
#>       Saliva Gums Nose
#> Gums     145
#> Nose     217  307
#> Stool    159  248  269
#> # Attributes: method
```
