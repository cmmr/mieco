# Biplot Arrows of a Feature Table on Any Ordination

Fits the features of a table, such as taxa, onto the axes of a finished
ordination, so that they can be drawn as arrows over its samples:
`plot(ord, arrows = ord_biplot(ord, counts))`. The table need not be the
one the ordination was made from: an ordination of OTUs can carry arrows
for genera (`count_rollup(counts, "Genus")`) without being computed
again.

## Usage

``` r
ord_biplot(
  ord,
  counts,
  margin = 1L,
  norm = "none",
  pseudocount = "auto",
  axes = NULL,
  cpus = n_cpus()
)
```

## Arguments

- ord:

  An ordination of samples: a result of
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md) (with any
  `correction`),
  [`mds()`](https://cmmr.github.io/mieco/reference/mds.md),
  [`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md),
  [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md),
  [`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md),
  [`capda()`](https://cmmr.github.io/mieco/reference/capda.md),
  [`pca()`](https://cmmr.github.io/mieco/reference/pca.md),
  [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md),
  [`rpca_phylo()`](https://cmmr.github.io/mieco/reference/rpca_phylo.md),
  [`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
  [`cca()`](https://cmmr.github.io/mieco/reference/cca.md),
  [`ca()`](https://cmmr.github.io/mieco/reference/ca.md),
  [`dca()`](https://cmmr.github.io/mieco/reference/dca.md),
  [`dpcoa()`](https://cmmr.github.io/mieco/reference/dpcoa.md),
  [`lda()`](https://cmmr.github.io/mieco/reference/lda.md),
  [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md),
  [`oplsda()`](https://cmmr.github.io/mieco/reference/oplsda.md),
  [`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md) or
  [`procrustes()`](https://cmmr.github.io/mieco/reference/procrustes.md)
  (or of
  [`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md) or
  [`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md)
  with one of those methods), or a numeric matrix with one row per
  sample and one column per axis. One made with `split`
  ([mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md))
  has the features fitted to each level's axes: a split result, for the
  `arrows` of its plot. Not
  [`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md),
  [`umap()`](https://cmmr.github.io/mieco/reference/umap.md),
  [`pacmap()`](https://cmmr.github.io/mieco/reference/pacmap.md),
  [`phate()`](https://cmmr.github.io/mieco/reference/phate.md),
  [`largevis()`](https://cmmr.github.io/mieco/reference/largevis.md),
  [`isomap()`](https://cmmr.github.io/mieco/reference/isomap.md) or
  [`diffusion_map()`](https://cmmr.github.io/mieco/reference/diffusion_map.md):
  see **Embeddings** below.

- counts:

  A table of the samples in `ord` (samples \\\times\\ features when
  `margin = 1`): the features to draw, such as the ordination's own
  table summed to genera with
  [`count_rollup()`](https://cmmr.github.io/mieco/reference/count_rollup.md),
  or environmental variables. Any of the forms described in "Input
  Types" below. Must not contain `NA`s.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- norm:

  How to transform each sample's values before fitting them:

  - `'none'`: As given, as in scikit-bio.

  - `'percent'`: Relative abundance (sample abundances sum to 1).

  - `'chord'`: Each sample scaled to unit length (Euclidean norm 1).

  - `'hellinger'`: Square root of relative abundance (the Hellinger
    transformation).

  - `'binary'`: Presence/absence (each count is either 0 or 1).

  - `'clr'`: Centered log ratio.

  - `'rclr'`: Robust centered log ratio. Zeros stay 0.

  - `'log'`: Log relative abundance (log-TSS), with `pseudocount` added
    to every value first.

  - `'chisq'`: The chi-square transformation, which uses the feature
    totals of the samples that match `ord` (see
    [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md)).

  - `'css'`, `'tmm'`, `'rle'`, `'rle_poscounts'`, `'gmpr'`: Library-size
    normalizations (cumulative-sum scaling, trimmed mean of M-values,
    relative log expression, and geometric mean of pairwise ratios):
    each sample divided by its size factor, computed from the samples
    that match `ord` (see
    [`size_factors()`](https://cmmr.github.io/mieco/reference/size_factors.md)
    and
    [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md)).

  Default: `'none'`. See **Which table to use** below.

- pseudocount:

  Value added to counts to handle zeros when `norm = 'clr'` or `'log'`;
  ignored for other normalizations. `"auto"` (the default) adds nothing
  when `counts` has no zeros, else half the smallest value above zero,
  to two significant digits (0.5 for counts), and says so (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md));
  `NULL` is the same. See **Pseudocount** section.

- axes:

  Which axes of `ord` to fit onto: indices or column names. Default
  `NULL`: every axis.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A numeric matrix with one row per feature, named after the features, and
one column per axis fitted, named as `ord`'s columns (`"PCoA1"`,
`"PCoA2"`, ...): each row is the tip of the feature's arrow. A mieco
result (see [mieco](https://cmmr.github.io/mieco/reference/mieco.md)) of
kind `ord_biplot`, for the `arrows` of
[`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(see [ord_plots](https://cmmr.github.io/mieco/reference/ord_plots.md)).
Its attribute `r2` holds each feature's \\R^2\\: the share of its
variance that the axes fitted explain.

## Details

**Method**

Each feature \\v\\ (after `norm`), centered, is regressed on the
centered coordinates \\X\\ of the axes fitted, by least squares: \\v
\approx X \beta\\. Its arrow is \\\beta\\, the direction in which the
feature increases fastest across the plane, and as long as the rate at
which it does, in the units of `counts` (after `norm`) per unit along
the axes. These are the regressions of
[`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md), whose
arrows are \\\beta\\ scaled to unit length (with \\r^2\\ and permutation
tests beside them); `ord_biplot()` keeps the lengths, and runs no
permutations.

Where the axes are uncorrelated, as those of
[`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md),
[`pca()`](https://cmmr.github.io/mieco/reference/pca.md),
[`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md) and
[`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md) (which mieco
rotates to principal axes), each coefficient is the slope of the feature
on that axis alone, so the arrows on any two axes are the same whether
or not the other axes are fitted.

**A PCoA: scikit-bio's `pcoa_biplot()`**

For a [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md) result
the arrows are computed as scikit-bio's `pcoa_biplot()` computes its
scores, and equal them: Legendre and Legendre's (1998) equations 9.44
and 9.55. With \\Y\\ the table (\\n\\ samples by \\p\\ features) with
each feature centered, \\Z\\ the PCoA coordinates with each axis
standardized (centered and divided by its standard deviation), and
\\\lambda_j\\ axis \\j\\'s eigenvalue (`attr(ord, 'eig')`), \$\$S =
\frac{1}{n-1} Y^T Z, \qquad U\_{proj} = \sqrt{n-1}\\ S\\
\mathrm{diag}(\lambda_j^{-1/2})\$\$

A PCoA axis \\x_j\\ has \\\\x_j\\^2 = \lambda_j\\, so this is \\Y^T x_j
/ \lambda_j\\, the least-squares slope of the feature on the axis: the
regression above. The work is \\O(\mathrm{nnz} \times k)\\ for a table
with \\\mathrm{nnz}\\ non-zero values and \\k\\ axes: sparse tables stay
sparse, features are processed in parallel, and the results are
identical for any number of `cpus` and for dense and sparse versions of
the same table. Axes that
[`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md) dropped
(eigenvalues that aren't positive, after any `correction`) are absent;
scikit-bio returns columns of zeros for them. Differences from
scikit-bio:

- scikit-bio adds the scores to its ordination object; `ord_biplot()`
  returns them as a result of their own, with each feature's \\R^2\\.

- scikit-bio multiplies the uncentered table. The two are the same in
  exact arithmetic (the columns of \\Z\\ sum to 0); centering keeps
  rounding error proportional to each feature's spread rather than to
  its mean, and a feature with the same value in every sample scores
  exactly 0.

- `norm` optionally transforms the table first; scikit-bio uses it as
  given.

- scikit-bio replaces `NaN` scores (from `NaN`s in the table) with 0;
  here a table with `NA`, `NaN`, or infinite values is an error.

- As in scikit-bio, an axis whose coordinates have zero standard
  deviation is divided by 1.

This function was `pcoa_biplot()` in earlier versions of mieco, for PCoA
only.

**Which table to use**

Pass the table in the form the ordination saw: the rarefied table if the
distances came from one (see
[`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md)), and the
`norm` the distances or the method used. Raw counts give long arrows to
abundant taxa, while `norm = 'percent'` or `'clr'` put taxa on a more
even footing. With a phylogenetic metric, such as UniFrac, the axes
reflect the tree as well as the counts; the arrows still show how each
feature varies along the axes, but not how much it contributes to the
distances. Environmental variables in different units should be
standardized first, e.g. with
[`scale()`](https://rdrr.io/r/base/scale.html).

**What the arrows mean**

The arrows say which features change along the axes, and which way: a
feature's arrow points where the samples that have more of it lie. They
describe the ordination; they do not change it, nor say why the samples
lie where they do. Nor are they, in general, the `loadings` of
[`pca()`](https://cmmr.github.io/mieco/reference/pca.md),
[`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md),
[`rpca_phylo()`](https://cmmr.github.io/mieco/reference/rpca_phylo.md)
and the other methods that have them (the features' own weights in the
axes, which the ordination was computed from). Only for the very table a
[`pca()`](https://cmmr.github.io/mieco/reference/pca.md) decomposed,
with its `norm` (and `scale = FALSE`), are the two the same: the
regression of a column on the scores gives back its loadings exactly.
Arrows of another table, such as genera over an ordination of OTUs, or
of the counts under
[`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md) (whose
loadings are of its completed rclr table), are fits of that table to the
axes, which only resemble loadings where the tables agree.

The axes of a constrained ordination
([`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md),
[`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md),
[`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
[`cca()`](https://cmmr.github.io/mieco/reference/cca.md)) or a
supervised one
([`lda()`](https://cmmr.github.io/mieco/reference/lda.md),
[`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md),
[`capda()`](https://cmmr.github.io/mieco/reference/capda.md), ...) can
be correlated: then each arrow is the feature's multiple regression on
all the axes fitted, and those of two axes depend on which others are
fitted (`axes`). The regression is unweighted, also for
[`cca()`](https://cmmr.github.io/mieco/reference/cca.md) and
[`ca()`](https://cmmr.github.io/mieco/reference/ca.md), whose samples
have weights.

**Embeddings**

[`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md),
[`umap()`](https://cmmr.github.io/mieco/reference/umap.md),
[`pacmap()`](https://cmmr.github.io/mieco/reference/pacmap.md),
[`phate()`](https://cmmr.github.io/mieco/reference/phate.md),
[`largevis()`](https://cmmr.github.io/mieco/reference/largevis.md),
[`isomap()`](https://cmmr.github.io/mieco/reference/isomap.md) and
[`diffusion_map()`](https://cmmr.github.io/mieco/reference/diffusion_map.md)
place samples by their neighbours, along curved, stretched axes whose
directions mean nothing across the plot: a straight arrow would show a
trend the embedding doesn't have. They are refused. Colour the samples
by a feature's abundance instead.

**Samples**

Samples are matched by name, as in
[`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md): `counts`
must have every sample of `ord`, in any order; others are ignored. If
either has no sample names, they are matched by position, and must be
equal in number. Samples with missing coordinates (`NA`) are left out,
with a warning of class `mieco_na_dropped`.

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

Legendre, P., & Legendre, L. (1998). *Numerical Ecology* (2nd English
ed., chap. 9). Elsevier.

scikit-bio development team. scikit-bio: A Bioinformatics Library for
Data Scientists, Students, and Developers. <https://scikit.bio>

Dargie, T. C. D. (1984). On the integrated interpretation of indirect
site ordinations: a case study using semi-arid vegetation in
southeastern Spain. *Vegetatio*, 55, 37-55.
[doi:10.1007/BF00039980](https://doi.org/10.1007/BF00039980)

## See also

[`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md),
[ord_plots](https://cmmr.github.io/mieco/reference/ord_plots.md),
[`count_rollup()`](https://cmmr.github.io/mieco/reference/count_rollup.md),
[`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md)

## Examples

``` r
    ord <- pcoa(bray(ex_counts))
    arr <- ord_biplot(ord, ex_counts, norm = 'percent')
    arr
#>                        PCoA1       PCoA2        PCoA3
#> Streptococcus     -0.8444828 -0.11459333 -0.708698446
#> Bacteroides        0.7344978 -0.89905795  0.022583870
#> Corynebacterium    0.2513952  0.53803207 -0.019220678
#> Haemophilus       -0.3840530 -0.05002057  0.722996875
#> Propionibacterium  0.1235829  0.27157169 -0.006669624
#> Staphylococcus     0.1190599  0.25406808 -0.010991997
#> attr(,"method")
#> [1] "ord_biplot"
#> attr(,"r2")
#>     Streptococcus       Bacteroides   Corynebacterium       Haemophilus 
#>                 1                 1                 1                 1 
#> Propionibacterium    Staphylococcus 
#>                 1                 1 
    plot(ord, arrows = arr)


    # The same for a robust Aitchison PCA: not its loadings.
    ord <- rpca(ex_counts)
    plot(ord, arrows = ord_biplot(ord, ex_counts, norm = 'clr', pseudocount = 1))
#> Plotting with plot_scatter(). Also available for this object: plot_rank().

```
