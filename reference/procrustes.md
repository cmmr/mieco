# Procrustes Rotation of One Ordination onto Another

Rotates, reflects, and optionally dilates (uniformly scales) one
ordination, `ord`, to fit another of the same samples, `target`, as
closely as possible, and reports how close the fit is: the Procrustes
sum of squares, \\m^2\\. Use it to ask how similar two pictures of the
same samples are: the same samples under two beta diversity metrics,
say, or from 16S and from shotgun metagenomics. Gives the same results
as `vegan::procrustes()`.
[`procrustes_test()`](https://cmmr.github.io/mieco/reference/procrustes_test.md)
tests whether the fit is better than chance (PROTEST).

## Usage

``` r
procrustes(
  ord,
  target,
  axes = NULL,
  symmetric = FALSE,
  dilate = TRUE,
  n_axes = 3L,
  data = NULL,
  split = NULL,
  cpus = n_cpus()
)
```

## Arguments

- ord:

  The ordination to rotate onto `target`: a numeric matrix (or data
  frame) with one row per sample and one column per axis, such as from
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md),
  [`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md),
  [`pca()`](https://cmmr.github.io/mieco/reference/pca.md), or
  [`umap()`](https://cmmr.github.io/mieco/reference/umap.md); or a
  `dist` object, such as from
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md),
  which is first ordinated with
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md).

- target:

  The ordination that `ord` is fitted to, in any of the forms `ord`
  takes. When both `ord` and `target` have sample (row) names,
  `target`'s rows are matched to `ord`'s by name; otherwise they must be
  in the same order.

- axes:

  Which axes (columns) of `ord` and `target` to use: whole numbers, as
  in [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md).
  When one of the two has fewer columns than asked for, it is padded
  with columns of zeros, as in `vegan::procrustes()`. Default: `NULL`,
  the first `min(ncol(ord), ncol(target))` axes.

- symmetric:

  Use the symmetric Procrustes statistic: scale both `ord` and `target`
  to unit sum of squares first, so that \\m^2\\ is between 0 and 1 and
  is the same whichever of the two is rotated. As
  `vegan::procrustes()`'s `symmetric`. Default: `FALSE`.

- dilate:

  Allow a uniform dilation (scaling) of `ord`, as well as the rotation
  and reflection. `vegan::procrustes()`'s `scale`, renamed because
  `scale` means "standardise each feature" elsewhere in mieco. Default:
  `TRUE`.

- n_axes:

  When `ord` or `target` is a `dist` object, the number of PCoA axes to
  compute from it, as in
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md). Ignored
  otherwise. Default: `3`.

- data:

  Only for `split`: a data frame of sample metadata with the column that
  it names, whose rows are matched to the samples by row name (else in
  their order).

- split:

  To rotate the ordination separately within each level of a column of
  `data` (each body site, say), on that level's samples alone: its name,
  or one value per sample. Give distances, which are ordinated within
  each level; an ordination of all the samples is divided as it is. The
  plot has a panel per level. See "Splitting other analyses" below, and
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md).
  `NULL` (the default) for one analysis of all the samples.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

The rotated `ord`: a numeric matrix, a mieco result of kind `ord` (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)), with one row
per sample and one column per axis (named for `target`'s axes), as
`vegan::procrustes()`'s `Yrot`. It is centred, and in `target`'s frame:
`target`'s centred coordinates (scaled to unit sum of squares, if
`symmetric`) are attribute `target`. Its attributes:

- `method`: `'procrustes'`.

- `eig`, `prop`: `NA` for each axis, as Procrustes rotation has no
  eigenvalues.

- `ss`: The Procrustes sum of squares, \\m^2\\: the sum of squared
  distances between `target` and the rotated `ord`. vegan's `ss`.

- `rotation`: The \\k \times k\\ orthogonal matrix that rotates (and
  possibly reflects) the centred `ord` onto `target`. vegan's
  `rotation`.

- `translation`: The shift that takes the centroid of the rotated and
  dilated `ord` to that of `target`, one value per axis, so that
  `dilation * ord %*% rotation + translation` (adding `translation` to
  each row of the uncentred `ord`) gives the fitted coordinates. Zero
  when `symmetric`, as both are centred first. vegan's `translation`.

- `dilation`: The dilation factor applied to `ord`: 1 when
  `dilate = FALSE`. vegan's `scale`.

- `residuals`: Each sample's distance between `target` and the rotated
  `ord`, as [`residuals()`](https://rdrr.io/r/stats/residuals.html) of a
  `vegan::procrustes()` result.

- `symmetric`: Whether the symmetric statistic was used.

- `target`: `target`'s coordinates as fitted: centred, scaled to unit
  sum of squares if `symmetric`, and padded with zeros to the same axes.
  vegan's `X`.

## Details

**Method**

Procrustes analysis (Gower 1975; Gower & Dijksterhuis 2004) centres
`ord` (\\Y\\) and `target` (\\X\\), both \\n \times k\\, and finds the
orthogonal matrix \\A\\ (a rotation, possibly with a reflection) and the
dilation \\c\\ that minimise \$\$m^2 = \\ X - c Y A \\^2\$\$ (the sum of
squared differences). With \\X^\top Y = U \Sigma V^\top\\ (singular
value decomposition), \\A = V U^\top\\, as in SciPy's
`orthogonal_procrustes()`, and \\c = \mathrm{tr}(\Sigma) /
\mathrm{tr}(Y^\top Y)\\, or 1 when `dilate = FALSE`.

The ordinary (non-symmetric) \\m^2\\ depends on the scales of `ord` and
`target`, and on which one is rotated. With `symmetric = TRUE`, both are
first scaled to unit sum of squares, so that \\m^2 = 1 -
\mathrm{tr}(\Sigma)^2\\ lies between 0 and 1 and is the same either way
round: SciPy's `scipy.spatial.procrustes()` "disparity".
[`procrustes_test()`](https://cmmr.github.io/mieco/reference/procrustes_test.md)
reports \\r = \sqrt{1 - m^2}\\, this symmetric Procrustes correlation.

Rotation can't make up for a different number of axes: compare the same
number from each ordination, as the default `axes` does.

**Differences from vegan::procrustes()**

- The argument order: `procrustes(ord, target)` rotates `ord` onto
  `target`, as `vegan::procrustes(target, ord)` (vegan's
  `procrustes(X, Y)` rotates `Y` onto `X`).

- `dilate` is vegan's `scale`.

- By default, the axes both have in common are used; vegan pads the one
  with fewer axes with zeros. Give `axes` to do the same.

- `ord` and `target` may be `dist` objects, and their samples are
  matched by name.

- The result is the rotated ordination itself, with the rest as
  attributes. [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  draws it with an arrow from each sample to its place in `target` (see
  [ord_plots](https://cmmr.github.io/mieco/reference/ord_plots.md));
  there is no [`fitted()`](https://rdrr.io/r/stats/fitted.values.html)
  method.

**Same names in other packages**

`vegan::procrustes()` takes its arguments the other way round (see
above). When both packages are attached, the one attached last masks the
other: call `mieco::procrustes()` to be sure.

## Splitting other analyses

`split = "Body Site"` runs the function within each level of that
column, as if it were called on each level's samples alone, and combines
what it returns.

- **The result** is a table of every level's rows, with the split column
  first, a factor in the order of the levels (a factor's own, else
  sorted), and a column `reason` last. `as.data.frame(x, part = )` gives
  its other tables in the same way
  ([`result_parts()`](https://cmmr.github.io/mieco/reference/as.data.frame.mieco.md)
  lists them), and `part = "levels"` the levels with their numbers of
  samples. A result that is a list or a matrix without `split` is a
  table with it.

- **[`split_level()`](https://cmmr.github.io/mieco/reference/mieco_split.md)**
  gives one level's ordinary result: exactly that of the same call on
  its samples. What the function chooses from the data (`"auto"`, the
  depths of a curve, the detection limits) or draws from it (a null
  model's pool) is each level's own.

- **A level that can't be analysed** (too few samples, one group) is a
  row of `NA`s, with the `reason`.

- **Samples with a missing value** in the split column are left out,
  with a warning.

- **Plots** draw a panel per level, on shared axes, or one figure with
  the levels inside it. A plot that can do neither is an error that
  names those that can (see
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md)).

`split` or `groups`? `groups` are compared within one analysis and one
plot (a curve for each); `split` makes an analysis, and a panel, for
each level. Both can be given, for different columns.

## References

Gower, J. C. (1975). Generalized Procrustes analysis. *Psychometrika*,
40(1), 33-51.
[doi:10.1007/BF02291478](https://doi.org/10.1007/BF02291478)

Gower, J. C., & Dijksterhuis, G. B. (2004). *Procrustes Problems*.
Oxford University Press.

Peres-Neto, P. R., & Jackson, D. A. (2001). How well do multivariate
data sets match? The advantages of a Procrustean superimposition
approach over the Mantel test. *Oecologia*, 129(2), 169-178.
[doi:10.1007/s004420100720](https://doi.org/10.1007/s004420100720)

## See also

[`procrustes_test()`](https://cmmr.github.io/mieco/reference/procrustes_test.md),
[`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md),
[`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md),
[`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md)

## Examples

``` r
    # The same samples under two beta diversity metrics: 30 samples
    # along a gradient that favours some genera at one end and others
    # at the other.
    set.seed(1)
    grad   <- seq(-2, 2, length.out = 30)
    counts <- sapply(1:20, function (j) rpois(30, 5 * exp(grad * (j - 10.5) / 5)))
    rownames(counts) <- paste0('S', 1:30)

    bc <- pcoa(bray(counts), n_axes = 2)
    jc <- pcoa(jaccard(counts), n_axes = 2)

    fit <- procrustes(jc, bc)
    fit
#> # A matrix: 30 samples × 2 axes
#> # Procrustes Rotation
#>        PCoA1    PCoA2
#> S1  -0.444    0.029
#> S2  -0.308    0.0144
#> S3  -0.677    0.049
#> S4  -0.308    0.0144
#> S5  -0.261   -0.0104
#> S6  -0.0875  -0.00756
#> S7  -0.299    0.00662
#> S8  -0.299    0.00662
#> S9  -0.0104  -0.0404
#> S10 -0.00658 -0.0141
#> # … 20 more samples
#> # Use print(x, n = ...) to see more samples
#> # Attributes: method, eig, prop, ss, rotation, translation, dilation,
#> #   residuals, symmetric, target
    attr(fit, 'ss')
#> [1] 2.520756
    attr(fit, 'residuals')
#>         S1         S2         S3         S4         S5         S6         S7 
#> 0.34932591 0.36099692 0.36411311 0.27373695 0.23874099 0.33038984 0.12135288 
#>         S8         S9        S10        S11        S12        S13        S14 
#> 0.08004099 0.30050059 0.30933607 0.22656374 0.28374082 0.29777517 0.28249482 
#>        S15        S16        S17        S18        S19        S20        S21 
#> 0.29095713 0.26651277 0.27342894 0.27743497 0.37654038 0.30411042 0.18633496 
#>        S22        S23        S24        S25        S26        S27        S28 
#> 0.24588617 0.36725760 0.23591621 0.18771922 0.23811780 0.60565469 0.23559225 
#>        S29        S30 
#> 0.18422628 0.10820729 

    # Each sample's arrow points to where it lies in the target.
    plot(fit)


    # Symmetric: m^2 between 0 and 1.
    attr(procrustes(jc, bc, symmetric = TRUE), 'ss')
#> [1] 0.49545

    # Distances are ordinated with pcoa() first.
    attr(procrustes(jaccard(counts), bray(counts), n_axes = 2), 'ss')
#> [1] 2.520756
```
