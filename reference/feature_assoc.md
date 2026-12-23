# Associations Between Features

Runs any of mieco's measures of association between the features of a
count table by name, as
[`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md)
does for ordinations. Every one returns a `dist` over the features.

## Usage

``` r
feature_assoc(counts, method, ...)
```

## Arguments

- counts:

  A numeric matrix of counts (samples \\\times\\ features), or any of
  the objects listed under **Input Types**.

- method:

  The name of an association measure: `"vlr"`, `"rho_p"`, `"phi_s"`,
  `"sparcc"`, `"spiec_easi_mb"`, `"spiec_easi_glasso"`,
  `"secom_pearson"`, `"secom_spearman"`, `"secom_dcor"`,
  `"assoc_spearman"` or `"assoc_pearson"`. Flexible matching is
  supported (see below). Programmatic access via
  [`list_feature_assocs()`](https://cmmr.github.io/mieco/reference/feature_assocs.md).

- ...:

  Further arguments for the method's function, such as `margin`,
  `pseudocount`, `clust` and `cpus`,
  [`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md)'s and
  [`phi_s()`](https://cmmr.github.io/mieco/reference/phi_s.md)'s
  `denominator`,
  [`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md)'s
  `n_draws`, `permutations` and `seed`,
  [`spiec_easi_mb()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md)'s
  `n_subsamples` and `max_instability`, or
  [`secom_pearson()`](https://cmmr.github.io/mieco/reference/secom_pearson.md)'s
  `bias_counts` and `n_splits`, or
  [`assoc_spearman()`](https://cmmr.github.io/mieco/reference/assoc_spearman.md)'s
  `norm`, `permutations` and `strata`. Each method keeps its own
  defaults. `seed` is ignored by the methods that have no random parts
  (all but
  [`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md), the
  `spiec_easi_*()` pair, the `secom_*()` trio and the `assoc_*()` pair).
  [`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md) takes
  no `pseudocount`: it handles zeros itself.

## Value

The method's result: a `dist` over the features, a mieco result of kind
`dist` (see [mieco](https://cmmr.github.io/mieco/reference/mieco.md)),
with attribute `method` set to the method's ID.
`feature_assoc(counts, 'sparcc', ...)` is the same as
`sparcc(counts, ...)`.

## Details

**List of Association Measures**

|  |  |  |  |
|----|----|----|----|
| Option / Function Name | Measure | Kind | Range |
| `vlr` | Variance of log ratios | dissimilarity | \\\[0, \infty)\\ |
| `rho_p` | Proportionality \\\rho_p\\ | similarity | \\\[-1, 1\]\\ |
| `phi_s` | Symmetric proportionality \\\phi_s\\ | dissimilarity | \\\[0, \infty)\\ |
| `sparcc` | SparCC correlation | similarity | \\\[-1, 1\]\\ |
| `spiec_easi_mb` | SPIEC-EASI, neighbourhood selection | similarity (sparse) | \\\[-1, 1\]\\ |
| `spiec_easi_glasso` | SPIEC-EASI, graphical lasso | similarity (sparse) | \\\[-1, 1\]\\ |
| `secom_pearson` | SECOM, Pearson correlation | similarity | \\\[-1, 1\]\\ |
| `secom_spearman` | SECOM, Spearman correlation | similarity | \\\[-1, 1\]\\ |
| `secom_dcor` | SECOM, distance correlation | similarity | \\\[0, 1\]\\ |
| `assoc_spearman` | Spearman correlation, with p-values | similarity | \\\[-1, 1\]\\ |
| `assoc_pearson` | Pearson correlation, with p-values | similarity | \\\[-1, 1\]\\ |

The similarities
([`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md),
[`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md), the
`spiec_easi_*()` pair, the `secom_*()` trio and the `assoc_*()` pair)
can be made into networks with
[`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md),
or listed with
[`assoc_pairs()`](https://cmmr.github.io/mieco/reference/assoc_pairs.md).
The `assoc_*()` pair also give every pair a p-value, for
[`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md)'s
`alpha`. The SPIEC-EASI networks are sparse: their zeros mean "no edge",
and
[`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md)
links the pairs whose weight is not 0.

**Flexible name matching**

Case insensitive and partial matching, ignoring anything but letters.
Other names also work: `'rho'` or `'propr'` for `rho_p`; `'phi'` or
`'phs'` for `phi_s`; `'FastSpar'` for `sparcc`; `'log ratio variance'`
for `vlr`; `'neighbourhood selection'`, `'Meinshausen-Buhlmann'` or
`'SE(MB)'` for `spiec_easi_mb`; `'glasso'`, `'graphical lasso'` or
`'SE glasso'` for `spiec_easi_glasso`; `'SECOM linear'` (ANCOMBC's
`secom_linear()`) or `'SECOM (Pearson1)'` for `secom_pearson`;
`'spearman'`, `'rcorr'` or `'Hmisc'` for `assoc_spearman`; `'pearson'`
for `assoc_pearson`. `'proportionality'` matches both `rho_p` and
`phi_s`, `'spiec_easi'` both SPIEC-EASI methods, and `'secom'` all three
SECOM methods, and so they are errors.

Finished code should always use the full primary option name to avoid
ambiguity with future additions to the list of methods.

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

## See also

[`vlr()`](https://cmmr.github.io/mieco/reference/vlr.md),
[`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md),
[`phi_s()`](https://cmmr.github.io/mieco/reference/phi_s.md),
[`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md),
[`spiec_easi_mb()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md),
[`secom_pearson()`](https://cmmr.github.io/mieco/reference/secom_pearson.md),
[`assoc_spearman()`](https://cmmr.github.io/mieco/reference/assoc_spearman.md),
[`list_feature_assocs()`](https://cmmr.github.io/mieco/reference/feature_assocs.md);
[`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md);
[`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)
for the associations between the features of two tables.

## Examples

``` r
    r <- feature_assoc(ex_counts, 'rho_p', pseudocount = 1)
    r
#> # A dist: 6 features (lower triangle)
#> # Proportionality (rho_p)
#>                   Streptococcus Bacteroides Corynebacterium Haemophilus
#> Bacteroides              -0.354
#> Corynebacterium          -0.753     -0.284
#> Haemophilus               0.887     -0.0663          -0.887
#> Propionibacterium        -0.491     -0.463            0.915      -0.668
#> Staphylococcus           -0.664     -0.253            0.955      -0.833
#> # … 1 more column: Propionibacterium
#> # Attributes: method

    # The same arguments for every log-ratio measure.
    lapply(c('vlr', 'rho_p', 'phi_s'), function (m)
      range(feature_assoc(ex_counts, m, pseudocount = 1)) )
#> [[1]]
#> [1]  0.3212435 23.7749710
#> 
#> [[2]]
#> [1] -0.8874735  0.9549243
#> 
#> [[3]]
#> [1]  0.0230575 16.7735862
#> 
```
