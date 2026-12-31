# Variance of Log Ratios

How far each pair of features is from being proportional: the variance,
across samples, of the log of their ratio. `0` means the two features
keep exactly the same ratio in every sample.

## Usage

``` r
vlr(counts, margin = 1L, pseudocount = "auto", clust = NULL, cpus = n_cpus())
```

## Arguments

- counts:

  A numeric matrix of non-negative abundances (samples \\\times\\
  features), or any of the objects listed under **Input Types**. Counts,
  proportions, and the output of
  [`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md)
  are all accepted: each sample's scale cancels out of the log ratios.
  Pairs are taken between the **features** (the columns when
  `margin = 1`), and the variance is over the samples.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- pseudocount:

  Added to every value before taking logs. `"auto"` (the default) adds
  nothing when `counts` has no zeros, else half the smallest value above
  zero, to two significant digits (0.5 for counts), and says so (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md));
  `NULL` is the same. `0` adds nothing, and is an error when `counts`
  has zeros. See **Zeros**.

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

## Value

A `dist` object **over the features** (the packed lower triangle, as
[`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md)
returns over samples), labelled with the feature names, a mieco result
of kind `dist` (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)), so that
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws it as a
heatmap (see
[dist_plots](https://cmmr.github.io/mieco/reference/dist_plots.md)).
Besides `dist`'s `Size`, `Labels`, `Diag` and `Upper`, it has the
attribute `method` (`"vlr"`), and with `clust`, `order`. Its title is
`"Variance of Log Ratios"`, as
[`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md)'s
results have the metric's.

It is a dissimilarity, so it can be given as `dm` to
[`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md),
[`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md) or
[`stats::hclust()`](https://rdrr.io/r/stats/hclust.html) to ordinate or
cluster the features. Use
[`as.matrix()`](https://rdrr.io/r/base/matrix.html) for the full \\D
\times D\\ matrix.

## Details

For features \\i\\ and \\j\\ measured in \\n\\ samples,
\$\$\mathrm{vlr}\_{ij} = \mathrm{var}\left(\log\frac{x_i + c}{x_j +
c}\right) = \frac{1}{n - 1} \sum\_{s=1}^{n} \left(\ell\_{si} -
\ell\_{sj} - \overline{\ell_i} + \overline{\ell_j}\right)^2\$\$ with
\\\ell = \log(x + c)\\, \\c\\ the pseudocount, natural logs, and the
sample variance's divisor \\n - 1\\ (scikit-bio's default `ddof = 1`).
It doesn't depend on the samples' totals, nor on any other feature, and
so equally the variance of the difference of the two features' clr or
alr coordinates. It is unbounded and grows with the features' own
variability;
[`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md) and
[`phi_s()`](https://cmmr.github.io/mieco/reference/phi_s.md) rescale it.

**Why not correlation?** Relative abundances are constrained to sum to a
constant, so their correlations are not those of the underlying
abundances: closure alone induces negative correlations, and the
correlation of two taxa changes when a third is dropped from the table
(Pearson 1897; Lovell et al. 2015). The ratio of two features is the
same whether their abundances are absolute or relative, so a constant
ratio (proportionality) is a property of the features themselves, and
holds after subsetting.

Results match scikit-bio's `pairwise_vlr()` (with features as its
columns) and `vlr()`. scikit-bio computes the variance from a covariance
matrix (\\c\_{ii} + c\_{jj} - 2c\_{ij}\\), which loses precision for
nearly proportional pairs; mieco sums the differences directly. Its
`vlr(robust = TRUE)`, which leaves out the samples where either feature
is zero (so each pair uses different samples), is not offered.

## Zeros

Logs of zero are undefined, so zeros need replacing first. With
`pseudocount = NULL` (the default), no pseudocount is used when `counts`
has no zeros; otherwise half the smallest non-zero value is added to
every value, with a warning. The recommended input is a table with its
zeros replaced by
[`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md),
which has none and is used as it is.

propr (Quinn et al. 2017) replaces only the zeros, by 1, which is not
`pseudocount = 1` (that adds 1 to every value). To reproduce it, write
`x[x == 0] <- 1` and then call these functions on `x`.

Pseudocounts are not neutral: in sparse tables the many zeros, all given
the same value, can dominate the variances. Filtering out rare features
first helps.

## Size

The result has \\D(D - 1)/2\\ values: 20,000 features give 2e8 pairs,
1.6 GB. Filter out rare features first for large tables. The table
itself stays sparse.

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

Aitchison, J. (1986). *The Statistical Analysis of Compositional Data*.
Chapman & Hall, London.

Lovell, D., Pawlowsky-Glahn, V., Egozcue, J. J., Marguerat, S., &
Bähler, J. (2015). Proportionality: a valid alternative to correlation
for relative data. *PLoS Computational Biology*, 11, e1004075.
[doi:10.1371/journal.pcbi.1004075](https://doi.org/10.1371/journal.pcbi.1004075)

Pearson, K. (1897). Mathematical contributions to the theory of
evolution. On a form of spurious correlation which may arise when
indices are used in the measurement of organs. *Proceedings of the Royal
Society of London*, 60, 489–498.

## See also

[`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md) and
[`phi_s()`](https://cmmr.github.io/mieco/reference/phi_s.md), scaled
versions;
[`log_ratio()`](https://cmmr.github.io/mieco/reference/log_ratio.md) and
[`balance()`](https://cmmr.github.io/mieco/reference/balance.md) for one
log ratio per sample;
[`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md).

## Examples

``` r
    # Zeros replaced first
    x <- replace_zeros(ex_counts, 'mult')
    vlr(x)
#> # A dist: 6 features (lower triangle)
#> # Variance of Log Ratios
#>                   Streptococcus Bacteroides Corynebacterium Haemophilus
#> Bacteroides               28.7
#> Corynebacterium            8.96        25.3
#> Haemophilus                1.86        23.5           13.2
#> Propionibacterium         24.7         12.7            7.22        25.8
#> Staphylococcus            15.1         22.7            2.35        16.4
#> # … 1 more column: Propionibacterium
#> # Attributes: method

    # The same as the variance of each log ratio
    var(log(x[, 'Streptococcus'] / x[, 'Bacteroides']))
#> [1] 28.72186

    # Cluster the features
    plot(hclust(vlr(x)))

```
