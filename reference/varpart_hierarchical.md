# Hierarchical Partitioning

How much of the variation in a community each of several sets of
explanatory variables explains, shared fractions included: the
hierarchical partitioning of Chevan & Sutherland (1991), generalized to
redundancy analysis
([`rda()`](https://cmmr.github.io/mieco/reference/rda.md)),
distance-based redundancy analysis
([`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md)) and
canonical correspondence analysis
([`cca()`](https://cmmr.github.io/mieco/reference/cca.md)) by Lai et al.
(2022), with the same results as `rdacca.hp::rdacca.hp()`. Each set's
**individual** importance is the fraction it explains on its own plus an
equal share of every fraction it shares with other sets, so that the
individual importances add up to the adjusted \\R^2\\ of all the sets
together, and can be compared as percentages. An optional permutation
test of each individual importance is that of `rdacca.hp::permu.hp()`.

## Usage

``` r
varpart_hierarchical(
  x,
  ...,
  data = NULL,
  sets = NULL,
  norm = "none",
  pseudocount = "auto",
  margin = 1L,
  chisquare = FALSE,
  adjusted = TRUE,
  test_permutations = 0L,
  permutations = 1000L,
  seed = 0L,
  cpus = n_cpus()
)
```

## Arguments

- x:

  The community: a `dist` object of distances among the samples, such as
  from
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md) or
  [`bray()`](https://cmmr.github.io/mieco/reference/bray.md), for
  db-RDA; or a count table (samples \\\times\\ features, or any of the
  table types listed under "Input Types"), for RDA, or with
  `chisquare = TRUE` for CCA. A plain matrix is always a table; give
  distances as a `dist` object (`as.dist(m)`).

- ...:

  Two or more sets of explanatory variables, each one of:

  - a one-sided formula over the columns of `data`, such as
    `~ ph + temp`;

  - a data frame, whose factor and character columns are coded as dummy
    variables, as
    [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) codes
    them;

  - a numeric matrix, used as it is (such as spatial eigenvectors); or

  - a vector or factor (one variable).

  Or **one** formula, data frame or matrix alone, with two or more terms
  or columns: each term or column is then a set of its own (each
  variable's importance, as `rdacca.hp(iv = )` with a data frame), named
  by it. A factor is one set (all its levels together).

  As in
  [`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md), the
  kinds may be mixed, rows are matched to the samples of `x` by name,
  and sets given as named arguments take those names (otherwise they are
  `X1`, `X2`, and so on). At most 20 sets: the method fits all \\2^k -
  1\\ unions of \\k\\ sets, and warns above 13.

- data:

  Sample metadata for the sets given as formulas: a data frame with one
  row per sample, matched to the samples of `x` by row name (or, without
  row names, in the same order). Default: `NULL`. Samples with a missing
  value (`NA`) in a variable the call uses are left out, with a warning:
  see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- sets:

  The sets instead of `...`, for a program that names columns rather
  than writing formulas: a named list of sets, each a character vector
  of column names of `data` (an additive model of them) or a one-sided
  formula, such as `list(env = c("ph", "temp"), space = c("x", "y"))`. A
  list of one set is split into one set per column or term, as for one
  formula in `...`. Default: `NULL`, the sets of `...`.

- norm:

  Normalize the count table first, as in
  [`rda()`](https://cmmr.github.io/mieco/reference/rda.md): `'none'`,
  `'percent'`, `'chord'`, `'hellinger'`, `'binary'`, `'clr'`, `'rclr'`,
  `'log'`, `'chisq'`, or a library-size normalization (`'css'`, `'tmm'`,
  `'rle'`, `'rle_poscounts'` or `'gmpr'`; see
  [`size_factors()`](https://cmmr.github.io/mieco/reference/size_factors.md)).
  `vegan::varpart(transfo = 'hel')` is `norm = 'hellinger'`. Not used
  for distances, and only `'none'` with `chisquare = TRUE`. Default:
  `'none'`.

- pseudocount:

  Value added to counts to handle zeros when `norm = 'clr'` or `'log'`;
  ignored for other normalizations. `"auto"` (the default) adds nothing
  when `counts` has no zeros, else half the smallest value above zero,
  to two significant digits (0.5 for counts), and says so (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md));
  `NULL` is the same. See **Pseudocount** section.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- chisquare:

  Partition the chi-square inertia of the count table by CCA, rather
  than its variance by RDA, as `vegan::varpart(chisquare = TRUE)` does.
  Adjusted \\R^2\\ values are then estimated by permutation, as in
  [`cca()`](https://cmmr.github.io/mieco/reference/cca.md). Default:
  `FALSE`.

- adjusted:

  Partition the adjusted \\R^2\\ (`TRUE`, as
  `rdacca.hp(type = "adjR2")`), or \\R^2\\ itself (`FALSE`, as
  `type = "R2"`), which is biased upwards and grows with the number of
  variables in a set. Default: `TRUE`.

- test_permutations:

  Test each set's individual importance with this many permutations (as
  `rdacca.hp::permu.hp()`); `0` for no test. When the sets were split
  from one formula, data frame or matrix (each a variable), every
  permutation shuffles each set's values on its own; when they were
  given as separate sets, it shuffles the samples' rows of all the sets
  together. In the second case it may be a matrix with one permutation
  of the samples per row (such as from `permute::shuffleSet()`). For RDA
  and db-RDA only, and for at most 13 sets. Default: `0`.

- permutations:

  With `chisquare = TRUE` and `adjusted = TRUE`: the number of
  permutations for each adjusted \\R^2\\ of CCA (at least 1), or a
  matrix with one permutation of the samples per row, as in
  [`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md). Not
  the test's: see `test_permutations`. Default: `1000`.

- seed:

  The random seed for the permutations of `permutations` and of
  `test_permutations`. Default: `0`.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)) of kind
`varpart_hierarchical`: a data frame with one row per set, and columns:

- `set`: The set's name.

- `df`: The number of model columns of the set (its rank).

- `unique`: The fraction that the set explains on its own, given all the
  others
  ([`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md)'s
  unique fraction).

- `average_share`: Its share of the fractions it has in common with
  other sets: each such fraction divided by the number of sets that
  share it, summed. May be negative.

- `individual`: `unique + average_share`, the set's individual
  importance.

- `individual_percent`: `individual` as a percentage of the sum of all
  sets' individual importances, which is the \\R^2\\ (or adjusted
  \\R^2\\) of all the sets together.

- `p_value`: With `test_permutations`, the permutation p-value of
  `individual`: the share of permutations, counting the data as one,
  whose individual importance is at least the observed one.

Attributes:

- `explained`: The \\R^2\\, or adjusted \\R^2\\, of all the sets
  together (rdacca.hp's `Total_explained_variation`).

- `commonalities`: A data frame of every fraction of the commonality
  analysis (rdacca.hp's `Var.part`), the \\2^k - 1\\ regions of the Venn
  diagram of the sets: `sets` (the sets that share it, such as
  `"env & space"`), `n_sets`, `fraction` and `percent` (of `explained`).
  The fractions of one set are the unique ones. For two to four sets
  they are
  [`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md)'s
  fractions.

- `unions`: A data frame of every union of sets: `sets` (joined by `+`),
  `df` (its rank), `r_squared` and `adj_r_squared`.

- `adjusted`: Whether the adjusted \\R^2\\ was partitioned.

- `method`: `'rda'`, `'dbrda'`, or `'cca'`.

- `norm`: The normalization, for RDA.

- `total`: The total inertia, as in
  [`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md).

- `n`: The number of samples.

- `set_labels`: The sets as given, named by their names.

- `n_perm`: For CCA with `adjusted`, the number of permutations per
  adjusted \\R^2\\.

- With `test_permutations`: `n_perm_test`, the number of permutations;
  `permuted`, `"each set"` or `"all sets together"`; and
  `individual_perm`, the individual importances of every permutation
  (one row per permutation, one column per set).

[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) gives the
sets' table, and with `part = "commonalities"` or `"unions"` the others.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws
[`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) of
the individual importances, and, for two to four sets,
[`plot_venn()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
of the commonalities (see
[varpart_hierarchical_plots](https://cmmr.github.io/mieco/reference/varpart_hierarchical_plots.md)).

## Details

**Method**

For each of the \\2^k - 1\\ non-empty unions \\S\\ of the \\k\\ sets,
the constrained ordination of `x` on the union's model columns gives
\\R^2(S)\\ and its adjusted value, exactly as in
[`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md)
(Ezekiel's adjustment for RDA and db-RDA, permutations for CCA;
Peres-Neto et al. 2006), with \\R^2(\emptyset) = 0\\. Commonality
analysis (Seibold & McPhee 1979) turns them into the fraction \\C_W\\
shared by exactly the sets of \\W\\: with \\A\\ all the sets and \\g(T)
= R^2(A) - R^2(A \setminus T)\\, the variation lost when the sets of
\\T\\ are dropped, \$\$C_W = \sum\_{T \subseteq W} (-1)^{\|W\| - \|T\|}
g(T),\$\$ computed as a Möbius inversion over the lattice of subsets in
\\O(k 2^k)\\ steps. Set \\j\\'s unique fraction is \\C\_{\\j\\}\\, and
its individual importance (Lai et al. 2022) \$\$I_j = \sum\_{W \ni j}
C_W / \|W\|,\$\$ which equals the average, over every order in which the
sets can enter a model, of the increase in \\R^2\\ when set \\j\\ enters
(Chevan & Sutherland 1991). The \\I_j\\ add up to \\R^2(A)\\.

The test (`rdacca.hp::permu.hp()`'s, found from its documentation and
outputs) recomputes every individual importance for each permutation of
the sets' rows, and gives \\p = (b + 1) / (N + 1)\\ for \\b\\ of the
\\N\\ permutations whose importance is at least the observed one. Sets
split from one formula, data frame or matrix are each permuted
separately (so the variables lose their correlations with each other as
well as with `x`); sets given separately are permuted together (as
permuting the samples of `x` would).

**Speed**

For RDA and db-RDA, one pass over the table's non-zeros (or the
distances) gives the cross products of all the sets' columns, and every
union's \\R^2\\ follows from a small QR decomposition of its columns,
without another pass, as in
[`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md). The
test makes one such pass per permutation; when the sets are permuted
together, the unions' QR decompositions are the same in every
permutation and are made once, and when each set is permuted on its own
they are made again for each permutation, which is the slower case. For
CCA, each union is a
[`cca()`](https://cmmr.github.io/mieco/reference/cca.md) with its
permutations. Results are identical for any number of `cpus`.

**Differences from rdacca.hp**

- One function: the sets' table, the commonalities (`var.part = TRUE`)
  and the test (`permu.hp()`) are all in the result.

- rdacca.hp rounds its values to four decimals, and its test compares
  the rounded values (strictly greater); mieco keeps full precision, and
  counts permutations whose importance is at least the observed one.

- Permutations come from mieco's own generator (`seed`), so p-values
  differ by chance alone, unless sets permuted together are given a
  permutation matrix.

- Normalizations are mieco's (`norm`); there is no `scale`, no `add` and
  no `sqrt.dist` for distances, and no `dbrdatype = "capscale"`.

- The CCA test is not offered (it nests the adjusted \\R^2\\'s
  permutations in the test's).

**Same names in other packages**

`rdacca.hp::rdacca.hp()` and `hier.part::hier.part()` compute the same
partition under other names.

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

Chevan, A., & Sutherland, M. (1991). Hierarchical partitioning. *The
American Statistician*, 45(2), 90-96.
[doi:10.1080/00031305.1991.10475776](https://doi.org/10.1080/00031305.1991.10475776)

Lai, J., Zou, Y., Zhang, J., & Peres-Neto, P. R. (2022). Generalizing
hierarchical and variation partitioning in multiple regression and
canonical analyses using the rdacca.hp R package. *Methods in Ecology
and Evolution*, 13(4), 782-788.
[doi:10.1111/2041-210X.13800](https://doi.org/10.1111/2041-210X.13800)

Seibold, D. R., & McPhee, R. D. (1979). Commonality analysis: a method
for decomposing explained variance in multiple regression analyses.
*Human Communication Research*, 5(4), 355-365.
[doi:10.1111/j.1468-2958.1979.tb00649.x](https://doi.org/10.1111/j.1468-2958.1979.tb00649.x)

Peres-Neto, P. R., Legendre, P., Dray, S., & Borcard, D. (2006).
Variation partitioning of species data matrices: estimation and
comparison of fractions. *Ecology*, 87(10), 2614-2625.
[doi:10.1890/0012-9658(2006)87\[2614:VPOSDM\]2.0.CO;2](https://doi.org/10.1890/0012-9658%282006%2987%5B2614%3AVPOSDM%5D2.0.CO%3B2)

## See also

[`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md),
[`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
[`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md),
[`cca()`](https://cmmr.github.io/mieco/reference/cca.md),
[`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md)

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers.

## Examples

``` r
    # 40 samples: two environmental variables, and coordinates.
    set.seed(1)
    meta <- data.frame(
      ph   = runif(40, 5, 8),
      temp = runif(40, 10, 20),
      x    = runif(40),
      y    = runif(40) )
    counts <- matrix(rpois(40 * 15, 4), 40, 15)
    counts[, 1:5] <- counts[, 1:5] + round(3 * meta$ph + 4 * meta$x)

    # Each variable's importance in a tb-RDA of the Hellinger table.
    hp <- varpart_hierarchical(
      counts, ~ ph + temp + x + y, data = meta, norm = 'hellinger' )
    hp
#> Hierarchical partitioning of the adjusted R-squared by RDA (hellinger): 40 samples, 4 sets
#> Total inertia: 0.746472 (sum of squares; variance 0.0191403)
#> Explained by all sets (adjusted R-squared): 0.0476
#> 
#>   set df  unique average_share individual individual_percent
#>    ph  1  0.0358        0.0023     0.0381              79.97
#>  temp  1 -0.0101        0.0017    -0.0083             -17.43
#>     x  1 -0.0005        0.0044     0.0039               8.28
#>     y  1  0.0115        0.0024     0.0139              29.18
    plot(hp)
#> Plotting with plot_bar(). Also available for this object: plot_venn().


    # Two sets of variables, on Bray-Curtis distances, with a test.
    hp <- varpart_hierarchical(
      bray(counts), env = ~ ph + temp, space = ~ x + y, data = meta,
      test_permutations = 99 )
    hp
#> Hierarchical partitioning of the adjusted R-squared by db-RDA: 40 samples, 2 sets
#> Total inertia: 0.344959
#> Explained by all sets (adjusted R-squared): 0.4026
#> Test: 99 permutations of all sets together
#> 
#>    set df unique average_share individual individual_percent p_value
#>    env  2 0.3027        0.0112     0.3140              77.98    0.01
#>  space  2 0.0774        0.0112     0.0887              22.02    0.01
    plot_venn(hp)

```
