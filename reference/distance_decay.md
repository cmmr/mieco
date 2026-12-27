# Distance Decay of Similarity

How fast does community similarity fall as samples get farther apart?
Fits the distance-decay relationship (DDR; Nekola & White 1999) to the
pairs of samples: similarity (\\1 - d\\) against geographic, temporal or
environmental distance, as a straight line or an exponential or
power-law curve. Gives each fit's slope (the rate of decay), its
permutation test (a Mantel test), the halving distance, and comparisons
of the slopes of groups of samples (habitats, seasons) by a site-block
bootstrap, as betapart's `decay.model()` and `zdep()` do.

## Usage

``` r
distance_decay(
  dm,
  space,
  groups = NULL,
  data = NULL,
  model = "linear",
  fit = "ols",
  log_space = FALSE,
  similarity = TRUE,
  permutations = 999L,
  strata = NULL,
  compare = TRUE,
  n_draws = 1000L,
  p_adjust = "holm",
  seed = 0L,
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)
```

## Arguments

- dm:

  A `dist` object of community dissimilarities, such as from
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md) or
  [`bray()`](https://cmmr.github.io/mieco/reference/bray.md), or a
  symmetric numeric matrix of them. With `similarity = TRUE`, they must
  be at most 1.

- space:

  The samples' positions, whose distances are the x axis:

  - **Distances:** a `dist` object (such as great-circle distances from
    [`geo_dist()`](https://cmmr.github.io/mieco/reference/geo_dist.md))
    or a square symmetric matrix with a zero diagonal.

  - **Coordinates:** a data frame, or a matrix that isn't square, with
    one row per sample and one numeric column per coordinate, or, with
    `data`, the names of two or more of its numeric columns. Distances
    between them are Euclidean. Project longitudes and latitudes first,
    or give great-circle distances from
    [`geo_dist()`](https://cmmr.github.io/mieco/reference/geo_dist.md).

  - **One value per sample**, such as a sampling time or a depth: a
    numeric vector, or the name of one numeric column of `data`. The
    distances are the absolute differences.

  Samples are matched to `dm`'s by name when both have names, otherwise
  taken in the same order.

- groups:

  Fit each group of samples apart, from the pairs within the group
  (pairs of samples in different groups are left out), and compare the
  groups' slopes. With `data`, the name of one of its columns, or a
  vector with one value per row of `data`; without `data`, a vector with
  one value per sample. Default: `NULL` (one fit of every pair).

- data:

  Optional sample metadata: a data frame with one row per sample, whose
  columns `space`, `groups` and `strata` can name. Rows are matched to
  the samples in `dm` by row name, and rows for other samples are
  ignored; without row names, they must be in the same order as `dm`.
  Default: `NULL`. Samples with a missing value (`NA`) in a variable the
  call uses are left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- model:

  The shape of the decay, with \\S\\ the similarity (or dissimilarity,
  with `similarity = FALSE`) and \\x\\ the distance:

  - `'linear'`: \\S = a + b x\\, the most common in microbial studies,
    often with `log_space = TRUE` (\\x = \log\_{10}\\ distance).

  - `'exponential'`: \\\ln S = a + b x\\, the negative exponential
    model, whose similarity halves every \\-\ln 2 / b\\ (the halving
    distance).

  - `'power'`: \\\ln S = a + b \ln x\\, the power law.

  Default: `'linear'`.

- fit:

  How the exponential and power models are fitted:

  - `'ols'`: least squares on \\\ln S\\, as Nekola & White (1999) and
    most papers. Pairs whose similarity is 0 are an error, as their
    logarithm is \\-\infty\\.

  - `'glm'`: a Gaussian GLM with a log link, \\S = e^{a + b x} +
    \varepsilon\\, least squares on the similarities themselves, as
    betapart's `decay.model()` fits them. Pairs with similarity 0 are
    kept.

  The linear model is always fitted by least squares (`'ols'`). Default:
  `'ols'`.

- log_space:

  `TRUE` to use the base-10 logarithm of the distances as \\x\\, with
  `model = 'linear'`. Pairs at distance 0 are then an error. Default:
  `FALSE`.

- similarity:

  `TRUE` to fit the similarities, \\1 - d\\, as Nekola & White (1999)
  do; `FALSE` to fit the dissimilarities `dm` as they are (an increase
  of dissimilarity with distance), with `model = 'linear'` only.
  Default: `TRUE`.

- permutations:

  The number of permutations for each fit's test. Default: `999`.
  Alternatively, without `groups`, a matrix with one permutation of
  `1:n` per row, as from `permute::shuffleSet()`, to use instead of
  random ones. Each permutation shuffles the samples of `dm`, with
  `space` held fixed, as in
  [`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md). `0`
  skips the tests.

- strata:

  Permute samples only within these groups (blocks), for designs such as
  repeated measures. With `data`, the name of one of its columns, or a
  vector with one value per row of `data`. Without `data`, a vector with
  one value per sample, matched to the samples by name when it has
  names, otherwise in the same order. Default: `NULL` (free
  permutation).

- compare:

  `TRUE` to compare the slopes of every pair of groups, when there are
  two groups or more, by a site-block bootstrap with `n_draws` draws.
  Default: `TRUE`.

- n_draws:

  The number of bootstrap draws for comparing the slopes. Default:
  `1000`.

- p_adjust:

  How to adjust the comparisons' p-values for multiple testing: one of
  [`stats::p.adjust.methods`](https://rdrr.io/r/stats/p.adjust.html)
  (`'holm'`, `'hochberg'`, `'hommel'`, `'bonferroni'`, `'BH'`, `'BY'`,
  `'fdr'`, or `'none'`). Default: `'holm'`.

- seed:

  An integer seed for the permutations and bootstrap draws. The same
  seed gives the same results. Default: `0`.

- split:

  To fit the decay separately within each level of a column of `data`
  (each body site, say), on that level's samples alone: its name, or one
  value per sample. Unlike `groups`, whose slopes are compared, it makes
  an analysis of its own in each level, with its own `groups`. The
  slopes' p-values are then adjusted by `p_adjust` over the levels (and
  groups), and so are the comparisons'. The plot has a panel per level.
  See "Splitting" below, and
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md).
  `NULL` (the default) for one analysis of all the samples.

- split_adjust:

  With `split`: `'all'` (the default) adjusts the p-values by `p_adjust`
  over all the levels together, `'level'` within each level alone.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)) of kind
`distance_decay`: a data frame with one row per fit (per group, or one
row without `groups`):

- `group`: The group (`NA` without `groups`).

- `n_samples`: The group's samples.

- `n_pairs`: The pairs of samples fitted, \\n(n - 1)/2\\.

- `intercept`, `slope`: The fit's \\a\\ and \\b\\, on the scale of
  `model`: \\\ln S\\ for the exponential and power models, so that
  \\e^a\\ is the similarity at distance 0 (or 1 for the power model),
  betapart's `first.parameter`, and \\b\\ its `second.parameter`. The
  slope is `NA` when there are fewer than 2 pairs (a group of 2 samples
  has one), or the distances are all the same.

- `p_value`: The slope's two-sided permutation p-value. `NA` for fewer
  than 3 samples, or `permutations = 0`.

- `r_squared`: \\R^2\\ of the pairs' regression (on the scale of \\\ln
  S\\ for the exponential and power models fitted by least squares); for
  `fit = 'glm'`, betapart's pseudo-\\R^2\\, \\1 - RSS / TSS\\ on the
  similarities.

- `slope_se`: The bootstrap standard error of the slope, from the
  comparison's draws; `NA` when no comparison was made.

- `halving_distance`: For the exponential model, the distance over which
  similarity halves, \\-\ln 2 / b\\, when the slope is negative;
  otherwise `NA`.

Attributes: `model`, `fit`, `log_space`, `similarity`, `units` (the
distances' units, such as
[`geo_dist()`](https://cmmr.github.io/mieco/reference/geo_dist.md)'s
`"km"`, when `space` is a distance matrix that records them; the slope
is per unit, and the halving distance in units), `n_perm`, `permutation`
(`'free'`, `'within strata'`, or `'supplied matrix'`), `n_draws` and
`p_adjust`; `comparisons`, a data frame with a row per pair of groups
(`group1`, `group2`, `slope_diff`, the difference of their slopes, `z`,
`p_value` and `p_adjusted`), or `NULL` when there was no comparison; and
`pairs`, the pairs fitted, for the plot.
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) gives the
fits, and with `part = "comparisons"` or `part = "pairs"` the
comparisons or the pairs (`item1`, `item2`, `group`, `distance`, and
`similarity` or `dissimilarity`).
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the pairs
and the fitted curves with
[`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(see
[distance_decay_plots](https://cmmr.github.io/mieco/reference/distance_decay_plots.md)).

## Details

**Method**

Each pair of samples is a point: its distance in `space` (\\x\\) and its
community similarity, \\S = 1 - d\\ (Nekola & White 1999). The slope
\\b\\ of the fitted line or curve is the rate of distance decay: how
much similarity is lost per unit of distance (per tenfold distance with
`log_space = TRUE`). Microbial studies mostly fit a straight line to
similarity against log distance (Martiny et al. 2011); the exponential
model's slope gives the halving distance, and the power law is a
straight line on log-log axes.

The pairs share samples, so they are not independent, and the usual
standard errors and p-values of a regression do not apply. The slope is
tested by permutation instead: the samples of `dm` are shuffled (within
`strata`), with `space` held fixed, the model is refitted, and the
p-value is the proportion of permutations, counting the observed one,
whose slope is at least as far from 0, \\(1 + \\\\\|b\_{perm}\| \ge
\|b\|\\) / (1 + permutations)\\. For least squares this is the two-sided
Mantel test of the fit's \\S\\ (or \\\ln S\\) against its \\x\\: a
permutation keeps the variances of both, so the permuted slopes are the
permuted Pearson correlations times a constant. mieco computes it as
[`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md) does. For
`fit = 'glm'` every permutation is refitted. Within groups, each group's
samples are permuted among themselves.

**Comparing slopes**

Papers compare slopes between groups by ANCOVA, which treats the pairs
as independent and so finds differences too often. The comparison here
is Martín-Devasa et al.'s (2022) \\Z\_{dep}\\, as betapart's `zdep()`:
\$\$Z = \frac{b_1 - b_2}{sd(b_1^\* - b_2^\*)}\$\$ where \\b_1^\*\\ and
\\b_2^\*\\ are the two groups' slopes in the same bootstrap draw, and
the p-value is \\2 \Phi(-\|Z\|)\\. Each draw is a site-block resample
(Martínez-Santalla et al. 2022), as betapart's `boot.coefs.decay()`
makes them: the group's \\n\\ samples are drawn with replacement; each
brings its \\n - 1\\ pairs with the group's other samples; and \\n(n -
1)/2\\ of those \\n(n - 1)\\ pairs are drawn without replacement and
refitted. `slope_se` is the standard deviation of a group's bootstrap
slopes. The comparisons' p-values are adjusted with `p_adjust`, over the
pairs of groups.

**Speed and reproducibility**

Least-squares tests are one pass over the pairs per permutation, as in
[`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md); GLM
permutations and the bootstrap draws refit in parallel C, with no \\n
\times n\\ matrix. The permutations and draws come from `seed`, each
from a random number stream of its own, not from R's random number
generator, so [`set.seed()`](https://rdrr.io/r/base/Random.html) has no
effect and results are identical from run to run and for any number of
`cpus`.

**Differences from betapart**

- betapart's `decay.model()` fits the exponential and power models by
  nonlinear least squares (`minpack.lm`), the same estimates as
  `fit = 'glm'`, to its convergence tolerance (about 1e-8). Its
  `first.parameter` is \\e^a\\, the similarity at distance 0. For
  `y.type = "dissimilarities"` it fits \\1 - d\\, as here.

- Its p-value is for the model's pseudo-\\R^2\\ over 100 permutations;
  here it is for the slope, over `permutations`.

- `zdep()` also compares the intercepts; here only the slopes are
  compared, for every pair of groups, with adjusted p-values.

## Splitting

`split = "Body Site"` runs the function within each level of that
column, as if it were called on each level's samples alone, and combines
what it returns:

- **One result, of the same kind.** Every table has the split column
  first, a factor in the order of the levels (a factor's own, else
  sorted), and a column `reason` last.
  [`split_level()`](https://cmmr.github.io/mieco/reference/mieco_split.md)
  gives one level's ordinary result.

- **P-values are adjusted over all the levels** (`split_adjust = "all"`,
  by `p_adjust`): `p_adjusted` corrects for every level tested, within
  each metric (and model term), and for differential abundance for every
  feature of every level. Where a pairwise test compares several pairs,
  over every pair of every level. With `split_adjust = "level"`, each
  level is adjusted alone. `p_value` is never adjusted.

- **A level that can't be tested** (one group only, too few samples) is
  a row of `NA`s, with the `reason`, and doesn't count in the
  adjustment.

- **Plots** draw a panel per level, or one figure with the levels inside
  it. A plot that can do neither is an error that names those that can.

**`split` is not `strata`.** `strata` belongs to one test of all the
samples, which compares only samples of the same block (a subject, a
study): one p-value, for "does the effect hold, given that the blocks
differ?". `split` makes a separate analysis in each level: a p-value per
level, for "what is the effect in each level?". Both can be given, for
different columns.

**Separate tests don't compare the levels.** An effect that is
significant in the gut and not in the mouth is not evidence that the two
sites differ: the difference between significant and not significant may
itself be far from significant. To ask whether the effect differs
between levels, fit one model with the interaction, such as
`alpha_lm(x, ~ diet * site, data)`,
`permanova(dm, ~ diet * site, data, by = "margin")` or
`da_lm(counts, ~ diet * site, data)`.
[`print()`](https://rdrr.io/r/base/print.html) ends with that call, in
your columns' names. See
[mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md) for
an example.

## References

Nekola, J. C., & White, P. S. (1999). The distance decay of similarity
in biogeography and ecology. *Journal of Biogeography*, 26, 867-878.
[doi:10.1046/j.1365-2699.1999.00305.x](https://doi.org/10.1046/j.1365-2699.1999.00305.x)

Martiny, J. B. H., Eisen, J. A., Penn, K., Allison, S. D., &
Horner-Devine, M. C. (2011). Drivers of bacterial beta-diversity depend
on spatial scale. *PNAS*, 108, 7850-7854.
[doi:10.1073/pnas.1016308108](https://doi.org/10.1073/pnas.1016308108)

Gómez-Rodríguez, C., & Baselga, A. (2018). Variation among European
beetle taxa in patterns of distance decay of similarity suggests a major
role of dispersal processes. *Ecography*, 41, 1825-1834.
[doi:10.1111/ecog.03693](https://doi.org/10.1111/ecog.03693)

Martínez-Santalla, S., Martín-Devasa, R., Gómez-Rodríguez, C.,
Crujeiras, R. M., & Baselga, A. (2022). Assessing the nonlinear decay of
community similarity: permutation and site-block resampling significance
tests. *Journal of Biogeography*, 49, 968-978.
[doi:10.1111/jbi.14351](https://doi.org/10.1111/jbi.14351)

Martín-Devasa, R., Martínez-Santalla, S., Gómez-Rodríguez, C.,
Crujeiras, R. M., & Baselga, A. (2022). Comparing distance-decay
parameters: a novel test under pairwise dependence. *Ecological
Informatics*, 72, 101894.
[doi:10.1016/j.ecoinf.2022.101894](https://doi.org/10.1016/j.ecoinf.2022.101894)

Baselga, A., & Orme, C. D. L. (2012). betapart: an R package for the
study of beta diversity. *Methods in Ecology and Evolution*, 3, 808-812.
[doi:10.1111/j.2041-210X.2012.00224.x](https://doi.org/10.1111/j.2041-210X.2012.00224.x)

## See also

[`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md),
[`mantel_correlogram()`](https://cmmr.github.io/mieco/reference/mantel_correlogram.md),
[`mantel_regression()`](https://cmmr.github.io/mieco/reference/mantel_regression.md),
[`geo_dist()`](https://cmmr.github.io/mieco/reference/geo_dist.md),
[distance_decay_plots](https://cmmr.github.io/mieco/reference/distance_decay_plots.md)

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers.

## Examples

``` r
    # 30 sites on a 2-D landscape in two habitats, whose communities
    # change gradually across it.
    set.seed(1)
    sites <- data.frame(
      row.names = paste0('S', 1:30),
      east    = runif(30, 0, 100),
      north   = runif(30, 0, 100),
      habitat = rep(c('forest', 'grassland'), 15) )
    counts <- matrix(rpois(30 * 20, 5), 30, 20, dimnames = list(rownames(sites), NULL))
    counts[, 1:6] <- counts[, 1:6] + round(sites$east / 5)

    dm <- bray(counts)

    # How fast does similarity fall with distance?
    res <- distance_decay(dm, c('east', 'north'), data = sites, permutations = 199)
    res
#> # A data.frame: 1 × 9
#> # Distance decay of Bray-Curtis Dissimilarity
#> # Model: S = a + b x (least squares), S = 1 - d (similarity)
#>   group n_samples n_pairs intercept    slope p_value r_squared slope_se
#>   <chr>     <int>   <int>     <dbl>    <dbl>   <dbl>     <dbl>    <dbl>
#> 1 NA           30     435     0.882 -0.00261   0.005     0.459       NA
#> # … 1 more column: halving_distance <dbl>
#> # Attributes: model, fit, log_space, similarity, n_perm, permutation, pairs
    plot(res)


    # The exponential model, and its halving distance.
    distance_decay(dm, sites[, 1:2], model = 'exponential', permutations = 199)
#> # A data.frame: 1 × 9
#> # Distance decay of Bray-Curtis Dissimilarity
#> # Model: ln S = a + b x (least squares), S = 1 - d (similarity)
#>   group n_samples n_pairs intercept    slope p_value r_squared slope_se
#>   <chr>     <int>   <int>     <dbl>    <dbl>   <dbl>     <dbl>    <dbl>
#> 1 NA           30     435    -0.112 -0.00362   0.005     0.463       NA
#> # … 1 more column: halving_distance <dbl>
#> # Attributes: model, fit, log_space, similarity, n_perm, permutation, pairs

    # The two habitats' slopes, compared.
    res <- distance_decay(
      dm, c('east', 'north'), 'habitat', sites,
      permutations = 199, n_draws = 200 )
    res
#> # A data.frame: 2 × 9
#> # Distance decay of Bray-Curtis Dissimilarity
#> # Model: S = a + b x (least squares), S = 1 - d (similarity)
#>   group     n_samples n_pairs intercept    slope p_value r_squared slope_se
#>   <chr>         <int>   <int>     <dbl>    <dbl>   <dbl>     <dbl>    <dbl>
#> 1 forest           15     105     0.901 -0.00282   0.005     0.503 0.000431
#> 2 grassland        15     105     0.872 -0.00256   0.005     0.442 0.000315
#> # … 1 more column: halving_distance <dbl>
#> # Attributes: model, fit, log_space, similarity, n_perm, permutation, n_draws,
#> #   p_adjust, comparisons, pairs
#> 
#> # Slope comparisons (Z_dep, 200 site-block bootstrap draws)
#>   group1 group2    slope_diff      z p_value p_adjusted
#>   <chr>  <chr>          <dbl>  <dbl>   <dbl>      <dbl>
#> 1 forest grassland  -0.000255 -0.478   0.632      0.632
    attr(res, 'comparisons')
#>   group1    group2    slope_diff          z   p_value p_adjusted
#> 1 forest grassland -0.0002549351 -0.4783062 0.6324323  0.6324323
    plot(res)

```
