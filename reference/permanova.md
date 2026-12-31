# Permutational Multivariate Analysis of Variance (PERMANOVA)

Tests whether sample metadata, such as treatment groups, explain the
differences between samples in a distance matrix. Gives the same table
as `vegan::adonis2()`: degrees of freedom, sums of squares, \\R^2\\, and
pseudo-\\F\\ statistics, with permutation p-values. Computes them in
parallel C, straight from the distances, without the \\n \times n\\
matrices that `adonis2()` builds for every permutation.

## Usage

``` r
permanova(
  dm,
  formula = NULL,
  data = NULL,
  groups = NULL,
  by = "overall",
  pairwise = FALSE,
  p_adjust = "holm",
  permutations = 999L,
  strata = NULL,
  plots = NULL,
  seed = 0L,
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)
```

## Arguments

- dm:

  A `dist` object, such as from
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md) or
  [`bray()`](https://cmmr.github.io/mieco/reference/bray.md), or a
  symmetric numeric matrix of distances. Must not contain `NA`s or
  negative values. Alternatively, as in `vegan::adonis2()`, a formula
  with the distances on its left-hand side and the terms to test on its
  right, such as `dm ~ treatment`, in place of `dm` and `formula`; the
  metadata may then be given second, as in
  `permanova(dm ~ treatment, meta)`.

- formula:

  Instead of `groups`, for models of several variables: a one-sided
  formula naming the variables in `data` to test, such as `~ treatment`
  or `~ treatment * site + ph`. Factors, numeric covariates, and
  interactions are all allowed. Wrap variables in `Condition()` to
  remove their effect before the other terms are tested, as in
  `vegan::dbrda()`. A left-hand side, if given, is ignored. Give
  `groups` or `formula`: there is no default model (as in
  `vegan::adonis2()`). See
  [mieco_formula](https://cmmr.github.io/mieco/reference/mieco_formula.md)
  for what a formula may hold. Default: `NULL`. As the second argument,
  one variable is also accepted (a column name of `data`, or one value
  per sample): the same as `groups`.

- data:

  Sample metadata: a data frame with one row per sample, holding the
  columns named in `groups`, `formula`, or `strata`. Rows are matched to
  the samples in `dm` by row name, and rows for other samples are
  ignored; without row names, they must be in the same order as `dm`.
  Default: `NULL`. Samples with a missing value (`NA`) in a variable the
  call uses are left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- groups:

  The one variable to test: a vector or factor with one value per
  sample, matched to the samples in `dm` by name when both are named,
  else in the same order as `dm`. Or, when `data` is given, the name of
  one of its columns (or a vector with one value per row of `data`).
  Categories (factor, character, or logical) or a numeric covariate. The
  same as `formula = ~ groups`. Give `groups` or `formula`, not both.

- by:

  How to test the terms of `formula`:

  - `'overall'`: One test of all the terms together. The default, as in
    `adonis2()` since vegan 2.6-8; earlier versions of `adonis2()`
    defaulted to `by = "terms"`, so compare with those using
    `by = 'terms'`.

  - `'terms'`: Each term in turn, after the ones before it (sequential,
    or type I, sums of squares). Their order in `formula` matters.

  - `'margin'`: Each term after all the others (marginal sums of
    squares), for the terms that can be dropped without breaking
    marginality: in `~ a * b`, only `a:b`.

  - `'onedf'`: Each column of the model matrix in turn, such as each
    contrast of a factor.

- pairwise:

  Also test each pair of groups: run the same test on just the two
  groups' samples, for every pair, and adjust the pairs' p-values for
  multiple testing with `p_adjust`. See **Pairwise comparisons**.
  Default: `FALSE`.

- p_adjust:

  With `pairwise = TRUE` (or `split`), how to adjust the pairs' p-values
  for multiple testing: one of
  [`stats::p.adjust.methods`](https://rdrr.io/r/stats/p.adjust.html)
  (`'holm'`, `'hochberg'`, `'hommel'`, `'bonferroni'`, `'BH'`, `'BY'`,
  `'fdr'`, or `'none'`), matched as
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) matches
  them. Giving it without either is an error. Default: `'holm'`.

- permutations:

  The number of permutations. Default: `999`. Alternatively, a matrix
  with one permutation of `1:n` per row, as from
  `permute::shuffleSet()`, to use instead of random ones.

- strata:

  Permute samples only within these groups (blocks), for designs such as
  repeated measures. With `data`, the name of one of its columns, or a
  vector with one value per row of `data`. Without `data`, a vector with
  one value per sample, matched to the samples by name when it has
  names, otherwise in the same order. Default: `NULL` (free
  permutation).

- plots:

  Permute whole plots, the units that were sampled repeatedly (subjects,
  cages, ponds), in place of samples: the name of a column of `data`,
  such as `'subject'`, or one value per sample, given as `strata` is.
  For a variable that is the same in all the samples of a plot, such as
  each subject's treatment. Give at most one of `strata`, `plots` and a
  `permutations` matrix. A tested variable that changes within plots is
  an error. See **Repeated samples**. Default: `NULL`: samples are
  permuted, not whole plots. With
  [mieco_key_defaults](https://cmmr.github.io/mieco/reference/mieco_key_defaults.md)
  on, a moxi file's `subject_key` when neither this, `strata` nor a
  `permutations` matrix is given.

- seed:

  An integer seed for the random permutations. The same seed gives the
  same p-values. Default: `0`

- split:

  To run the test separately within each level of a column of `data`
  (each body site, say), on the distances between that level's samples:
  its name, or one value per sample, as `groups`. The result then has a
  row per level, with p-values adjusted over all of them, and a chart of
  them: see "Splitting" below, and
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md)
  (which says how it differs from `strata`). `NULL` (the default) for
  one test of all the samples.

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
`c("permanova", "test")`: a list, which prints as a summary and the
table of terms.
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) gives its
first four fields as one row, with the same columns as mieco's other
permutation tests. The first four fields are for the model as a whole,
whatever `by` is (the `"Model"` row of `by = 'overall'`):

- `statistic`: The model's pseudo-\\F\\, named `F`.

- `p_value`: Its permutation p-value.

- `z`: Its standardized effect size, `(F - mean(f_perm)) / sd(f_perm)`,
  as `summary(vegan::permustats())`.

- `n_perm`: The number of permutations.

- `r2`: The model's \\R^2\\: the proportion of the total sum of squares
  it explains.

- `table`: The table of `vegan::adonis2()`: a data frame (of class
  `"anova"`, so it prints like
  [`stats::anova()`](https://rdrr.io/r/stats/anova.html) tables) with
  one row per term tested (or one `"Model"` row when `by = 'overall'`),
  then `"Residual"` and `"Total"` rows. When `formula` has `Condition()`
  terms, a `"Conditional"` row comes first. Its columns are `Df`
  (degrees of freedom), `SumOfSqs` (sum of squares), `R2` (proportion of
  the total sum of squares), `F` (pseudo-\\F\\), and `Pr(>F)`
  (permutation p-value). Its attribute `f_perm` is a matrix of the \\F\\
  statistics of each permutation (rows) for each test (columns), as
  `adonis2()`'s `F.perm`.

- `by`: The `by` used.

- `pairwise`: With `pairwise = TRUE`, a data frame with one row per pair
  of groups, named like `"a-b"`, and columns `F`, `R2`, `z`, `n` (the
  pair's samples), `n_perm`, `p_value`, and `p_adjusted`. Pairs are the
  groups of one categorical variable: `groups`, or the only term of a
  `formula` with no `Condition()`. See **Pairwise comparisons**.
  Otherwise `NULL`.

- `p_adjust`: With `pairwise = TRUE`, the `p_adjust` method used.
  Otherwise `NULL`.

- `permutation`: How samples were permuted: `'free'`, `'within strata'`,
  `'whole plots'`, or `'supplied matrix'`.

Attribute `f_perm` holds the model's \\F\\ for each permutation, which
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws with
[`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(see
[test_plots](https://cmmr.github.io/mieco/reference/test_plots.md)).

## Details

**Method**

PERMANOVA (Anderson 2001) partitions the variation in the distances
among the terms of a linear model, following McArdle & Anderson (2001):
with \\A\\ the squared distances, \\G = -\frac{1}{2}JAJ\\ Gower's
centred matrix, and \\H\\ the hat matrix of the (centred) model, a
model's sum of squares is \\trace(HGH)\\, out of a total \\trace(G) =
\frac{1}{n}\sum\_{i\<j}d\_{ij}^2\\. The pseudo-\\F\\ of a term with
\\q\\ degrees of freedom is \$\$F = \frac{SS\_{term} / q}{SS\_{residual}
/ (n - 1 - p)}\$\$ where \\p\\ counts the degrees of freedom of the
whole model. For each permutation, the samples' distances are shuffled
relative to the metadata and \\F\\ is recomputed. The p-value is the
proportion of permutations, counting the observed one, with an \\F\\ at
least as large: \\(1 + \\\\F\_{perm} \ge F\\) / (1 + permutations)\\. As
in `adonis2()`, permuted statistics within `sqrt(.Machine$double.eps)`
of the observed one count as ties.

Partial models, with `Condition()` terms, follow `vegan::dbrda()` and
`vegan::anova.cca()`'s default "reduced" model: the conditions' effect
is removed from the distances, and the residuals are permuted.

Every term is tested with the same permutations of the (conditioned)
distances, as in `adonis2()`. PERMANOVA+ for PRIMER instead permutes the
residuals of a separate reduced model for each term (Freedman & Lane
1983), which can give slightly different p-values for terms after the
first.

**Repeated samples**

Several samples of one subject are alike, and are not independent.
Freely permuted, they make groups of subjects look different when they
are not: with 5 samples of each of 20 subjects, a test at 5% can be
wrong most of the time. Which permutation is right depends on the
variable tested:

- *The same in all of a subject's samples* (treatment, sex, disease):
  the subjects are the replicates. `plots = 'subject'` exchanges whole
  subjects, each one's samples kept together and in their order in `dm`,
  as
  `permute::how(plots = Plots(strata = subject, type = "free"), within = Within(type = "none"))`
  does for `adonis2()`.

- *Changing within subjects* (time point, body site):
  `strata = 'subject'` permutes the samples of each subject among
  themselves.

Each call tests one kind of variable. With `plots`, a tested term whose
variables all change within plots is an error, as its p-value would mean
nothing: account for such a variable in `Condition()`, as in
`~ treatment + Condition(time)`. Its interaction with one that is the
same within plots can be tested:
`~ treatment + treatment:time + Condition(time)`. Then sort each
subject's samples the same way (by time, say), as exchanged subjects
swap their first samples, their second ones, and so on. With `strata`,
nothing is checked: the p-value of a variable that is the same in all of
a subject's samples is 1.

Only plots with the same number of samples can be exchanged. `permute`
refuses a design whose plots differ in that; `permanova()` exchanges
each plot with those of its own size, with a warning, as the test is
then still right, but has less power. With few plots, there are few
different permutations: two groups of 3 subjects can be split in 20
ways, of which 2 are the observed one, so that p can't be below 0.1.

**Speed and memory**

With \\Q\\ an orthonormal basis of the model matrix, \\trace(HGH) =
\sum_c q_c^T G q_c\\, and each \\q^T G q = -\sum\_{i\<j} q_i q_j
d\_{ij}^2\\ is read straight from `dm`. A permutation of the samples
permutes the rows of \\Q\\, so each permutation costs one pass over the
distances, shared by many vectors at once, with no \\n \times n\\
matrix. For a single factor, the sum of squares within groups is summed
over the pairs of samples in the same group instead (Anderson 2001),
which is faster still. Permutations run in parallel.

**Reproducibility**

The permutations come from `seed`, not from R's random number generator,
so [`set.seed()`](https://rdrr.io/r/base/Random.html) has no effect, and
each permutation has a random number stream of its own. P-values are
identical from run to run and for any number of `cpus`. The random
permutations differ from `adonis2()`'s, so p-values agree with it only
up to sampling error, unless the same `permutations` matrix is given to
both.

**Differences from adonis2()**

- `permanova()` takes distances, not a community table: compute them
  first with
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md) or
  a metric function such as
  [`bray()`](https://cmmr.github.io/mieco/reference/bray.md). One
  variable can be given as `groups`, like mieco's other tests; several
  as `formula`, with `data`. `adonis2()`'s style,
  `permanova(dm ~ terms, data)`, also works.

- `adonis2()`'s table is the `table` field, and its permuted \\F\\
  statistics (`F.perm`) are `attr(res$table, 'f_perm')`.

- A term with no degrees of freedom left (aliased with the terms before
  it) has no \\F\\ or p-value (`NA`), where `adonis2()` reports an
  infinite or undefined \\F\\.

- `strata` permutes freely within strata, and `plots` permutes whole
  plots. For other restricted designs, pass a `permutations` matrix from
  `permute::shuffleSet()`.

- When there are fewer possible permutations than requested, `adonis2()`
  (via `permute`) runs each of them once instead. `permanova()` always
  draws random permutations.

## Pairwise comparisons

With `pairwise = TRUE`, each pair of groups is also tested on its own,
as q2-diversity's `beta_group_significance(pairwise=True)` does: the
distances are cut down to the two groups' samples, and the same test is
run on them, with the same number of `permutations`, the same `strata`
(cut down too), and the test's other arguments. The overall test is
unchanged.

- **Permutations:** Each pair has random permutations of its own, drawn
  from `seed` and the pair's position in the table, never from the
  number of `cpus`. So a pair's p-value is reproducible, but differs (by
  sampling error) from that of the same test run by hand on the pair's
  samples with the same `seed`. A supplied `permutations` matrix is cut
  down to each pair's samples by following each permutation's cycles:
  each of the pair's samples goes to the next of the pair's samples on
  its cycle. That gives a permutation of the pair's samples, uniformly
  distributed when the full one is, which keeps any restriction the
  matrix has, such as permuting only within strata.

- **Multiple testing:** The pairs' permutation p-values are adjusted
  together with `stats::p.adjust(method = p_adjust)`. The default,
  Holm's method, controls the family-wise error rate whatever the
  dependence between the pairs' tests. `'BH'` controls the false
  discovery rate instead, as q2-diversity's q-values do. The raw
  p-values are kept as well.

- **Pairs that can't be tested:** A pair the test can't be run on, such
  as two groups of one sample each, gets `NA`s, with a warning, rather
  than an error. A test's other warnings for a pair, such as all of its
  distances being 0, are passed on, naming the pair.

The `pairwise` field of the result is a data frame with one row per pair
of groups, named like `"a-b"`, in the order of the groups' factor levels
(sorted values, for other vectors). Its columns are the test's
statistics for the pair, `z`, `n` (the pair's number of samples),
`n_perm`, `p_value` (unadjusted) and `p_adjusted`. The `p_adjust` field
names the method, and [`print()`](https://rdrr.io/r/base/print.html)
shows both.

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

Anderson, M. J. (2001). A new method for non-parametric multivariate
analysis of variance. *Austral Ecology*, 26(1), 32-46.
[doi:10.1111/j.1442-9993.2001.01070.pp.x](https://doi.org/10.1111/j.1442-9993.2001.01070.pp.x)

Freedman, D., & Lane, D. (1983). A nonstochastic interpretation of
reported significance levels. *Journal of Business & Economic
Statistics*, 1(4), 292-298.
[doi:10.1080/07350015.1983.10509354](https://doi.org/10.1080/07350015.1983.10509354)

McArdle, B. H., & Anderson, M. J. (2001). Fitting multivariate models to
community data: a comment on distance-based redundancy analysis.
*Ecology*, 82(1), 290-297.
[doi:10.1890/0012-9658(2001)082\[0290:FMMTCD\]2.0.CO;2](https://doi.org/10.1890/0012-9658%282001%29082%5B0290%3AFMMTCD%5D2.0.CO%3B2)

## See also

[`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md),
[`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md),
[`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md)

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers.

## Examples

``` r
    # 30 samples in three treatment groups. The 'high' group has more
    # of the first five genera.
    set.seed(1)
    counts <- matrix(rpois(30 * 20, 5), 30, 20)
    rownames(counts) <- paste0('S', 1:30)
    meta <- data.frame(
      row.names = rownames(counts),
      treatment = rep(c('ctrl', 'low', 'high'), each = 10),
      ph        = round(rnorm(30, 7, 0.3), 1) )
    high <- meta$treatment == 'high'
    counts[high, 1:5] <- counts[high, 1:5] + 5

    dm <- bray(counts)

    # Does treatment explain differences in community composition?
    res <- permanova(dm, 'treatment', meta)
    res
#> Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity
#> 
#> F = 3.442, p = 0.001, z = 7.895
#> Permutations: 999 (free)
#> 
#> Model R2 = 0.2032. Model tested as a whole:
#> 
#>          Df SumOfSqs     R2     F Pr(>F)    
#> Model     2   0.1813 0.2032 3.442  0.001 ***
#> Residual 27   0.7111 0.7968                 
#> Total    29   0.8924 1.0000                 
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

    # The pseudo-F of each permutation, and the observed one.
    plot(res)


    # The same, with the groups as a vector.
    permanova(dm, meta$treatment)
#> Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity
#> 
#> F = 3.442, p = 0.001, z = 7.895
#> Permutations: 999 (free)
#> 
#> Model R2 = 0.2032. Model tested as a whole:
#> 
#>          Df SumOfSqs     R2     F Pr(>F)    
#> Model     2   0.1813 0.2032 3.442  0.001 ***
#> Residual 27   0.7111 0.7968                 
#> Total    29   0.8924 1.0000                 
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

    # F, p-value and z-score as one row, and adonis2()'s table.
    as.data.frame(res)
#>        test stat_name statistic p_value        z n_perm n_samples
#> 1 permanova         F  3.442219   0.001 7.895231    999        30
    res$table
#> Permutation test for PERMANOVA
#> Model tested as a whole
#> Permutation: free
#> Number of permutations: 999
#> 
#>          Df SumOfSqs      R2      F Pr(>F)    
#> Model     2  0.18132 0.20317 3.4422  0.001 ***
#> Residual 27  0.71110 0.79683                  
#> Total    29  0.89242 1.00000                  
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

    # Several variables: a formula. Each term in turn, after the ones
    # before it.
    permanova(dm, ~ treatment + ph, meta, by = 'terms')
#> Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity
#> 
#> F = 2.415, p = 0.001, z = 5.437
#> Permutations: 999 (free)
#> 
#> Model R2 = 0.2179. Terms added sequentially (first to last):
#> 
#>           Df SumOfSqs     R2     F Pr(>F)    
#> treatment  2   0.1813 0.2032 3.377  0.001 ***
#> ph         1   0.0131 0.0147 0.490  0.927    
#> Residual  26   0.6980 0.7821                 
#> Total     29   0.8924 1.0000                 
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

    # The same, in adonis2()'s style.
    permanova(dm ~ treatment + ph, meta, by = 'terms')
#> Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity
#> 
#> F = 2.415, p = 0.001, z = 5.437
#> Permutations: 999 (free)
#> 
#> Model R2 = 0.2179. Terms added sequentially (first to last):
#> 
#>           Df SumOfSqs     R2     F Pr(>F)    
#> treatment  2   0.1813 0.2032 3.377  0.001 ***
#> ph         1   0.0131 0.0147 0.490  0.927    
#> Residual  26   0.6980 0.7821                 
#> Total     29   0.8924 1.0000                 
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

    # pH, after removing the effect of treatment.
    permanova(dm, ~ ph + Condition(treatment), meta)
#> Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity
#> 
#> F = 0.4895, p = 0.941, z = -1.408
#> Permutations: 999 (free)
#> 
#> Model R2 = 0.01473. Model tested as a whole:
#> 
#>             Df SumOfSqs     R2    F Pr(>F)
#> Conditional  2   0.1813 0.2032            
#> Model        1   0.0131 0.0147 0.49  0.941
#> Residual    26   0.6980 0.7821            
#> Total       29   0.8924 1.0000            

    # Two samples of each of 15 subjects: the treatment is the subjects',
    # so whole subjects are permuted.
    meta$subject <- rep(1:15, each = 2)
    meta$group   <- rep(c('a', 'b', 'c'), each = 10)
    permanova(dm, 'group', meta, plots = 'subject')
#> Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity
#> 
#> F = 3.442, p = 0.001, z = 5.597
#> Permutations: 999 (whole plots)
#> 
#> Model R2 = 0.2032. Model tested as a whole:
#> 
#>          Df SumOfSqs     R2     F Pr(>F)    
#> Model     2   0.1813 0.2032 3.442  0.001 ***
#> Residual 27   0.7111 0.7968                 
#> Total    29   0.8924 1.0000                 
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

    # Which treatments differ? Each pair of groups, with Holm-adjusted
    # p-values.
    res <- permanova(dm, 'treatment', meta, pairwise = TRUE)
    res$pairwise
#>                   F         R2         z  n n_perm p_value p_adjusted
#> ctrl-high 5.9754504 0.24923204 10.517225 20    999   0.001      0.003
#> ctrl-low  0.6324614 0.03394406 -1.001657 20    999   0.851      0.851
#> high-low  4.6962047 0.20691586  8.599311 20    999   0.001      0.003

    # False discovery rate instead.
    permanova(dm, 'treatment', meta, pairwise = TRUE, p_adjust = 'BH')$pairwise
#>                   F         R2         z  n n_perm p_value p_adjusted
#> ctrl-high 5.9754504 0.24923204 10.517225 20    999   0.001     0.0015
#> ctrl-low  0.6324614 0.03394406 -1.001657 20    999   0.851     0.8510
#> high-low  4.6962047 0.20691586  8.599311 20    999   0.001     0.0015
```
