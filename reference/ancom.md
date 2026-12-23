# Analysis of Composition of Microbiomes (ANCOM)

Finds features whose abundance differs between groups without assuming
that the samples' totals mean anything (Mandal et al. 2015). Every log
ratio between two features is tested for a difference between the
groups; a feature whose abundance really changed makes most of its log
ratios differ. Each feature's \\W\\ is the number of its log ratios that
differ significantly, and the features with a large \\W\\ are declared
differentially abundant.

## Usage

``` r
ancom(
  counts,
  groups,
  data = NULL,
  margin = 1L,
  pseudocount = "auto",
  zeros = NULL,
  alpha = 0.05,
  tau = 0.02,
  theta = 0.1,
  p_adjust = "BH",
  sig_test = "anova",
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of non-negative abundances (samples \\\times\\
  features), or any of the objects listed under **Input Types**. Counts,
  proportions, and the output of
  [`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md)
  are all accepted: each sample's scale cancels out of the log ratios.

- groups:

  Each sample's group: a vector or factor with one value per sample,
  matched to the samples in `counts` by name when both are named, else
  in the same order. Or, when `data` is given, the name of one of its
  columns (or a vector with one value per row of `data`). Every distinct
  value is a group, numbers included; there must be at least two. A
  factor's unused levels are dropped.

- data:

  Sample metadata: a data frame with one row per sample, holding the
  columns named in `groups` or `strata`. Rows are matched to the samples
  in `counts` by row name, and rows for other samples are ignored;
  without row names, they must be in the same order as the samples.
  Default: `NULL`. Samples with a missing value (`NA`) in a variable the
  call uses are left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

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

- zeros:

  A zero replacement to use instead of a pseudocount: the name of a
  method of
  [`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md)
  (`"mult"`, `"czm"`, `"gbm"`, `"sq"` or `"bl"`; flexible matching). The
  method is then given `replace_zeros(counts, zeros, margin = margin)`,
  proportions without zeros, which need no pseudocount; so `zeros` can't
  be given with `pseudocount`.
  [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
  varies it. Default: `NULL` (no replacement).

- alpha:

  The significance level of each log ratio's (adjusted) p-value.
  Strictly between 0 and 1. Default: `0.05`.

- tau:

  How much the proportion of features above a cutoff may change between
  neighbouring cutoffs for the cutoff to count as stable (see
  **Details**); small values are conservative. Strictly between 0 and 1.
  Default: `0.02`.

- theta:

  The smallest largest \\W\\, as a proportion of the number of features,
  for anything to be declared differentially abundant. Strictly between
  0 and 1. Default: `0.1`.

- p_adjust:

  How to adjust each feature's p-values for testing its log ratios with
  every other feature: `'BH'` (the default; or `'fdr'`), `'holm'`,
  `'bonferroni'`, `'BY'`, or `'none'`, as in
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). Each
  feature's p-values are one family (see **Details**).

- sig_test:

  The test of each log ratio across the groups: `'anova'` (the default;
  scikit-bio's `"f_oneway"`), a one-way ANOVA, which is Student's t-test
  for two groups; or `'kruskal'`, the Kruskal-Wallis rank sum test,
  which the original ANCOM paper used.

- split:

  To run ANCOM separately within each level of a column of `data` (each
  body site, say): its name, or one value per sample, as `groups`. The
  result then has the rows of every level: see "Splitting" below, and
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md).
  `NULL` (the default) for one analysis of all the samples.

- split_adjust:

  With `split`: ANCOM decides within each level (`'level'`), as a
  feature's \\W\\ is a count of its rejected log ratios there and not a
  p-value, so `'all'` is an error, unless it is left at the default.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)): a data frame
of kind `c("ancom", "da", "features")` (see
[mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md);
[`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
draws it, see
[ancom_plots](https://cmmr.github.io/mieco/reference/ancom_plots.md)),
one row per feature, in the order of `counts`, with columns:

- `feature`: the feature's name (its index, as text, when `counts` has
  no feature names).

- `W`: the number of other features whose log ratio with this one
  differs significantly between the groups (integer, `0` to \\D - 1\\).

- `reject`: `TRUE` for the features declared differentially abundant
  (scikit-bio's `Signif`).

Attributes: `method` (`"ancom"`), `groups` (the groups, in order),
`sig_test`, `p_adjust`, `alpha`, `tau`, `theta`, `cutoff` (the chosen
\\\nu\\, as a proportion of the number of features, or `NA` when nothing
could be rejected because the largest \\W\\ was below `theta`), and
`pseudocount` (the pseudocount used; `0` for none).

ANCOM gives **no effect size and no p-value per feature**, only \\W\\
and a decision. For effect sizes and their uncertainty, see
[`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md);
for bias-corrected estimates of each feature's log fold change, with
p-values, see
[`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md) and
[`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md).

## Details

With \\L = \log(x + c)\\ (natural logs, \\c\\ the pseudocount) and \\D\\
features:

1.  For every pair of features \\i \< j\\, the log ratio \\L_i - L_j\\
    of each sample is tested across the groups with `sig_test`, giving
    \\p\_{ij} = p\_{ji}\\.

2.  Each feature's \\D - 1\\ p-values are adjusted for multiple testing
    as one family (`p_adjust`).

3.  \\W_i\\ is the number of features \\j\\ with adjusted \\p\_{ij} \<
    \alpha\\.

4.  If the largest \\W\\, as a proportion of \\D\\, is below `theta`,
    nothing is rejected. Otherwise, with \\c_0 = \max(W)/D\\, five
    cutoffs \\c_0 - 0.05, \ldots, c_0 - 0.25\\ are tried: the
    proportions of features with \\W \> D \cdot \mathrm{cutoff}\\, and
    the changes between neighbouring proportions, decide which cutoff
    \\\nu\\ is stable (the first change below `tau` picks \\c_0 -
    0.10\\, and so on, as in scikit-bio). Features with \\W \ge \nu D\\
    are rejected.

**Matching scikit-bio.** The results (\\W\\ and the decisions) are those
of scikit-bio's `ancom()` (0.7.4), whose rules are followed exactly,
including two of its quirks:

- Each feature's family of p-values for the adjustment includes a 0 for
  the feature against itself. For Holm this changes nothing; for
  Bonferroni, BH and BY it makes the adjustment slightly more stringent
  (\\D\\ tests instead of \\D - 1\\). In R terms, feature \\i\\'s
  adjusted p-values are `p.adjust(c(0, p[i, -i]), p_adjust)[-1]`.

- Its cutoffs are \\c_0 - \\ `numpy.linspace(0.05, 0.25, 5)`, whose
  third value is one rounding step above `0.15`.

A log ratio that is constant within every group but differs between
groups has \\F = \infty\\ and \\p = 0\\ with `sig_test = 'anova'`, as
with SciPy's `f_oneway()`; one that is the same in every sample has no
p-value (`NaN`, as in SciPy), and is left out of the feature's family
and never counted in \\W\\. The Kruskal-Wallis test uses average ranks
for ties and SciPy's tie correction, with ties by exact equality, as
SciPy's `kruskal()`; a log ratio with every value tied has no p-value
(SciPy sometimes returns an infinite statistic there, by rounding, and
so a p-value of 0). The F and \\\chi^2\\ p-values are R's
[`stats::pf()`](https://rdrr.io/r/stats/Fdist.html) and
[`stats::pchisq()`](https://rdrr.io/r/stats/Chisquare.html), which agree
with SciPy's to about `1e-13`. The F statistics come from two-pass sums
of squares; SciPy's one-pass ones differ from them by up to about
`1e-12` (relative), from rounding.

Groups are sorted as scikit-bio sorts them (`sort(method = 'radix')`),
unless `groups` is a factor, whose levels' order is kept. The order
changes nothing but the `groups` attribute.

scikit-bio's `percentiles` table (each group's percentiles of each
feature's raw abundance) is not returned: use
[`stats::quantile()`](https://rdrr.io/r/stats/quantile.html). ANCOM-II's
covariate adjustment and structural-zero detection (Kaul et al. 2017)
are not offered.

**Computation.** The \\D(D - 1)/2\\ tests run in parallel C, each
straight from its log ratios (no \\n \times D\\ log table is made for a
sparse `counts`), and the p-values take \\4 D^2\\ bytes: 5,000 features
need 100 MB. Results are identical for any number of `cpus`.

## Zeros

Logs of zero are undefined, so zeros need replacing first. With
`pseudocount = "auto"` (the default), no pseudocount is used when
`counts` has no zeros; otherwise half the smallest value above zero, to
two significant digits, is added to every value, and a message says so.
The recommended input is a table with its zeros replaced by
[`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md),
which has none and is used as it is. (scikit-bio's `ancom()` refuses
zeros; the original ANCOM paper added a pseudocount of 0.001.)

## Same names in other packages

scikit-bio (Python) has `ancom()`, which this matches. R's ANCOMBC
package has `ancom()` too, an implementation of ANCOM-II with its own
zero handling and defaults; it is not what this function reproduces.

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

Mandal, S., Van Treuren, W., White, R. A., Eggesbø, M., Knight, R., &
Peddada, S. D. (2015). Analysis of composition of microbiomes: a novel
method for studying microbial composition. *Microbial Ecology in Health
and Disease*, 26, 27663.

Kaul, A., Mandal, S., Davidov, O., & Peddada, S. D. (2017). Analysis of
microbiome data in the presence of excess zeros. *Frontiers in
Microbiology*, 8, 2114.
[doi:10.3389/fmicb.2017.02114](https://doi.org/10.3389/fmicb.2017.02114)

## See also

[`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md),
[`vlr()`](https://cmmr.github.io/mieco/reference/vlr.md),
[`simper()`](https://cmmr.github.io/mieco/reference/simper.md).

## Examples

``` r
    # scikit-bio's example: b2 is more abundant under placebo.
    x <- rbind(
      c(12, 11, 10, 10, 10, 10, 10),
      c( 9, 11, 12, 10, 10, 10, 10),
      c( 1, 11, 10, 11, 10,  5,  9),
      c(22, 21,  9, 10, 10, 10, 10),
      c(20, 22, 10, 10, 13, 10, 10),
      c(23, 21, 14, 10, 10, 10, 10) )
    colnames(x) <- paste0('b', 1:7)
    grp <- rep(c('treatment', 'placebo'), each = 3)
    res <- ancom(x, grp)
    res
#> # A data.frame: 7 × 3
#> # ANCOM: placebo vs treatment
#>   feature     W reject
#>   <chr>   <int>  <lgl>
#> 1 b1          0  FALSE
#> 2 b2          4   TRUE
#> 3 b3          1  FALSE
#> 4 b4          1  FALSE
#> 5 b5          1  FALSE
#> 6 b6          0  FALSE
#> 7 b7          1  FALSE
#> # Attributes: method, groups, sig_test, p_adjust, alpha, tau, theta, cutoff,
#> #   pseudocount, n_samples
    plot(res)


    # A table with zeros: replace them first.
    grp <- c('oral', 'oral', 'other', 'other')
    ancom(replace_zeros(ex_counts, 'mult'), grp, sig_test = 'kruskal')
#> # A data.frame: 6 × 3
#> # ANCOM: oral vs other
#>   feature               W reject
#>   <chr>             <int>  <lgl>
#> 1 Streptococcus         0  FALSE
#> 2 Bacteroides           0  FALSE
#> 3 Corynebacterium       0  FALSE
#> 4 Haemophilus           0  FALSE
#> 5 Propionibacterium     0  FALSE
#> 6 Staphylococcus        0  FALSE
#> # Attributes: method, groups, sig_test, p_adjust, alpha, tau, theta, cutoff,
#> #   pseudocount, n_samples
```
