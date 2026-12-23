# Abundance-based Coverage Estimator (ACE)

A non-parametric estimator of species richness that separates features
into abundant and rare groups.

## Usage

``` r
ace(counts, cutoff = 10L, margin = 1L, cpus = n_cpus())
```

## Arguments

- counts:

  A numeric matrix of count data (samples \\\times\\ features).
  Typically contains absolute abundances (integer counts), though
  proportions are also accepted.

- cutoff:

  The maximum number of observations to consider "rare". Default: `10`.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Details

The ACE metric separates features into "abundant" and "rare" groups
based on a cutoff (usually 10 counts). It assumes that the presence of
abundant species is certain, while the true number of rare species must
be estimated.

**Equations:**

\$\$C\_{ace} = 1 - \frac{F_1}{X\_{rare}}\$\$

\$\$\gamma\_{ace}^2 = \max\left\[\frac{F\_{rare}
\sum\_{i=1}^{r}i(i-1)F_i}{C\_{ace}X\_{rare}(X\_{rare} - 1)} - 1,
0\right\]\$\$

\$\$D\_{ace} = F\_{abund} + \frac{F\_{rare}}{C\_{ace}} +
\frac{F_1}{C\_{ace}}\gamma\_{ace}^2\$\$

Where:

- \\r\\ : Rare cutoff (default 10). Features with \\\le r\\ counts are
  considered rare.

- \\F_i\\ : Number of features with exactly \\i\\ counts.

- \\F_1\\ : Number of features where \\X_i = 1\\ (singletons).

- \\F\_{rare}\\ : Number of rare features where \\X_i \le r\\.

- \\F\_{abund}\\ : Number of abundant features where \\X_i \> r\\.

- \\X\_{rare}\\ : Total counts belonging to rare features.

- \\C\_{ace}\\ : The sample abundance coverage estimator.

- \\\gamma\_{ace}^2\\ : The estimated coefficient of variation.

**Parameter: cutoff** The integer threshold distinguishing rare from
abundant species. Standard practice is to use 10.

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

Chao, A., & Lee, S. M. (1992). Estimating the number of classes via
sample coverage. *Journal of the American Statistical Association*,
87(417), 210-217.
[doi:10.1080/01621459.1992.10475194](https://doi.org/10.1080/01621459.1992.10475194)

## See also

[`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md),
[`vignette('adiv')`](https://cmmr.github.io/mieco/articles/adiv.md)

Other Richness metrics:
[`chao1()`](https://cmmr.github.io/mieco/reference/chao1.md),
[`margalef()`](https://cmmr.github.io/mieco/reference/margalef.md),
[`menhinick()`](https://cmmr.github.io/mieco/reference/menhinick.md),
[`observed()`](https://cmmr.github.io/mieco/reference/observed.md),
[`squares()`](https://cmmr.github.io/mieco/reference/squares.md)

## Examples

``` r
    ace(ex_counts)
#> Saliva   Gums   Nose  Stool 
#>    5.0    8.9    6.0    NaN 
```
