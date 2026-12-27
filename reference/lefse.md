# LEfSe: LDA Effect Size Biomarker Discovery

Finds the features that differ between groups of samples with LEfSe
(Segata et al. 2011): a Kruskal-Wallis test of each feature, pairwise
Wilcoxon tests between subgroups for those that pass, and a bootstrapped
linear discriminant analysis whose effect size, the "LDA score", ranks
them. A port of LEfSe 1.1.2, the program papers cite.

## Usage

``` r
lefse(
  counts,
  groups,
  data = NULL,
  subgroups = NULL,
  taxonomy = NULL,
  margin = 1L,
  zeros = NULL,
  total = 1e+06,
  alpha = 0.05,
  wilcoxon = TRUE,
  wilcoxon_alpha = 0.05,
  lda_threshold = 2,
  n_bootstraps = 30L,
  boot_fraction = 0.67,
  min_subgroup = 10L,
  one_against_one = FALSE,
  same_subgroups = FALSE,
  p_adjust = "BH",
  seed = 0L,
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of non-negative abundances (samples \\\times\\
  features), or any of the objects listed under **Input Types**.

- groups:

  The classes to compare: the name of a column of `data`, or a vector
  with one value per sample. Two or more classes. A factor's levels give
  their order; other values are sorted.

- data:

  A data frame of sample metadata, with the variables of `groups` or
  `formula`. Its rows are matched to the samples of `counts` by name
  when both have names, else by position. Samples with a missing value
  (`NA`) in a variable the call uses are left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- subgroups:

  Subclasses within the classes, for the Wilcoxon step: the name of a
  column of `data`, or one value per sample. `NULL` (the default) makes
  each class one subgroup.

- taxonomy:

  To test every clade of a taxonomy instead of the features, as LEfSe
  does with a hierarchical table: a table with one row per feature and
  one column per rank, highest rank first (a matrix or data frame, such
  as phyloseq's `tax_table()` or rbiom's taxonomy; its rows are matched
  to the features by row name, by an `.otu` column, or else by
  position); a character vector of `";"`-separated lineages, one per
  feature; or `TRUE`, for the table held in a phyloseq, rbiom,
  (Tree)SummarizedExperiment or moxi `counts`. See **Clades**. Default
  `NULL`: test the features.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- zeros:

  A zero replacement: the name of a method of
  [`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md)
  (`"mult"`, `"czm"`, `"gbm"`, `"sq"` or `"bl"`; flexible matching). The
  analysis is then of `replace_zeros(counts, zeros, margin = margin)`,
  proportions without zeros.
  [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
  varies it. Default: `NULL` (no replacement).

- total:

  Each sample is rescaled to sum to `total` before testing: the default,
  `1e6`, gives counts per million, as LEfSe's Galaxy instructions and
  lefser do (LEfSe's `-o 1000000`), and is the scale the `lda_threshold`
  of 2 was set for. `NULL` uses the values as given (LEfSe's
  command-line default).

- alpha:

  The significance level of the Kruskal-Wallis step: a feature passes
  when its adjusted p-value is below `alpha` (LEfSe's `-a`). Default
  `0.05`.

- wilcoxon:

  Whether to run the Wilcoxon step (LEfSe's `--wilc`). Default `TRUE`.

- wilcoxon_alpha:

  The significance level of the Wilcoxon step (LEfSe's `-w`): each
  comparison's two-sided p-value must be below `2 * wilcoxon_alpha`, as
  in LEfSe. Default `0.05`.

- lda_threshold:

  Features are reported (`reject`) when their LDA score is above this
  (LEfSe's `-l`). Default `2`. A negative value reports every feature
  that passes the tests.

- n_bootstraps:

  The number of bootstrap subsamples the LDA is fitted to (LEfSe's
  `-b`). Default `30`.

- boot_fraction:

  The size of each bootstrap subsample, as a fraction of the samples
  (LEfSe's `-f`), above 0 and at most 1. Default `0.67`.

- min_subgroup:

  Subgroups with fewer samples than this are compared by their medians
  alone, without a test (LEfSe's `--min_c`). Default `10`.

- one_against_one:

  With three or more classes: `FALSE` (the default) passes a feature
  when one class differs from every other one ("one against all");
  `TRUE` needs every pair of classes to differ (LEfSe's `-y 1`,
  stricter).

- same_subgroups:

  With `subgroups`: whether to compare only the subgroups of the same
  name in different classes (LEfSe's `-e`). Default `FALSE`: every
  subgroup of one class against every subgroup of the other.

- p_adjust:

  How to adjust the Kruskal-Wallis p-values for testing every feature:
  any method of
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html): `'BH'`
  (the default, as mieco's other DA methods and the benchmarks), or
  `'none'` (LEfSe, which has no adjustment).

- seed:

  An integer seed for the jitter and the bootstrap subsamples. The same
  `seed` gives the same scores, for any `cpus`.

- split:

  To run the method separately within each level of a column of `data`
  (each body site, say): its name, or one value per sample, as `groups`.
  The result then has the rows of every level, with p-values adjusted
  over all of them: see "Splitting" below, and
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md),
  also for what it takes to run and for the features that a level lacks.
  `NULL` (the default) for one analysis of all the samples.

- split_adjust:

  With `split`: `'all'` (the default) adjusts the p-values by `p_adjust`
  over the features of all the levels together, `'level'` within each
  level alone. `reject` comes from the tests and the LDA score of each
  level, not from the pooled `p_adjusted`: it is the level's own, either
  way.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)): a data frame
with a row per feature, in the order of `counts` (with `taxonomy`, a row
per clade: see **Clades**), of kind `c("lefse", "da", "features")` (see
[mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md);
its plots are described in
[lefse_plots](https://cmmr.github.io/mieco/reference/lefse_plots.md)),
with columns:

- `feature`: the feature's name, or its index as text; with `taxonomy`,
  the clade's names joined by `"|"`.

- `rank`, `clade` (with `taxonomy` only): the clade's rank (a factor of
  the ranks, in order) and its own name.

- `enriched`: the class where its mean is largest (LEfSe's output names
  it for the reported features).

- `log_max_mean`: \\\log\_{10}\\ of that mean, at least 0 (LEfSe's
  second column).

- `kw_stat`, `p_value`: the Kruskal-Wallis statistic and p-value.

- `p_adjusted`: the p-value adjusted with `p_adjust`.

- `wilcoxon`: whether the feature passed the Wilcoxon step; `NA` when it
  failed the Kruskal-Wallis step or `wilcoxon = FALSE`.

- `lda_score`: the LDA score, for the features that passed both steps;
  `NaN` for the others.

- `reject`: `TRUE` for the features LEfSe reports: passed both steps,
  with `lda_score > lda_threshold`.

Missing values are `NaN` (all of a feature's values tied gives `NaN`
Kruskal-Wallis statistics and p-values, and the feature fails).
Attributes: `method` (`"lefse"`), `groups` (the classes, in order),
`subgroups` (the subgroups' names, or `NULL`), `alpha`,
`wilcoxon_alpha`, `lda_threshold`, `n_bootstraps`, `boot_fraction`,
`total` (`NA` for none), `p_adjust`, `log_base` (`NA`: the score is a
\\\log\_{10}\\ of a difference, not a log fold change), and `means` (the
class \\\times\\ feature matrix of class means of the rescaled table);
with `taxonomy`, also `tree` (the clade tree, a `phylo` whose tip and
node labels are the `feature` values, every branch of length

1.  and `ranks` (the ranks' names).

## Details

**The steps.** Each sample is first rescaled to sum to `total`. Then:

1.  **Kruskal-Wallis.** Each feature is tested across the classes, as
    [`stats::kruskal.test()`](https://rdrr.io/r/stats/kruskal.test.html)
    does (average ranks, the tie correction). It passes when its
    adjusted p-value is below `alpha`.

2.  **Wilcoxon** (when `wilcoxon = TRUE`), for the features that passed.
    For each pair of classes, every subgroup of one is compared with
    every subgroup of the other (with `same_subgroups`, only those of
    the same name). When both subgroups have at least `min_subgroup`
    samples, the comparison is a two-sided Wilcoxon rank-sum test (the
    normal approximation with the variance corrected for ties and no
    continuity correction, as `coin::wilcox_test()`'s asymptotic test),
    which must give a p-value below `2 * wilcoxon_alpha`; otherwise only
    the medians are compared. Every comparison must find the medians in
    the same direction, and differ. The pair of classes differs when all
    its comparisons do. With two classes the feature passes when they
    differ; with more, when one class differs from all others (or, with
    `one_against_one`, every pair does).

3.  **LDA effect size**, for the features that passed. In each class
    where a feature has few distinct values (at most half the class's
    samples, or 4), each of its values \\v\\ is jittered to \\\|v +
    e\|\\, \\e \sim N(0, \max(0.05 v, 0.01)^2)\\. Then, `n_bootstraps`
    times, a subsample of `boot_fraction` of the samples is drawn with
    replacement (drawn again, up to 1000 times, while a class has too
    few samples or a feature too few distinct values in a class), and a
    linear discriminant analysis of the classes on all these features is
    fitted to it, as `MASS::lda(tol = 1e-10)` would. With \\u\\ its
    first discriminant's coefficients scaled to unit length, each pair
    of classes \\(a, b)\\ gives feature \\j\\
    \$\$\frac{\|\bar{x}\_{aj} - \bar{x}\_{bj}\| + \|u_j\| \\
    \|(\bar{x}\_a - \bar{x}\_b)^\top u\|}{2},\$\$ with the subsample's
    class means. These are averaged over the subsamples; \\m_j\\ is the
    largest over the pairs of classes, and the LDA score is
    \\\log\_{10}(1 + m_j)\\.

A feature is reported (`reject`) when it passed both tests and its score
is above `lda_threshold`.

**Clades.** With `taxonomy`, the clades are tested instead of the
features. A clade is a lineage prefix, the names from the first rank to
one rank, so the same name under two parents is two clades; a lineage
stops at its first missing name (`NA` or `""`). A clade's value in a
sample is the sum of its features' values, and each sample is rescaled
to `total` by the sum of its first-rank clades (and of any features with
no first-rank name), as LEfSe rescales a hierarchical table by its top
level. Lineage strings are split on `";"`, each name trimmed of spaces;
nothing else is parsed (prefixes such as `"g__"` stay as written). The
result has a row per clade, in the order of a walk of the clade tree
(each clade before its children, children sorted by name), and
[`plot_tree()`](https://cmmr.github.io/mieco/reference/plot_tree.md)
draws LEfSe's cladogram (`plot_tree(x)`, or `plot(x, type = "tree")`;
another layout with `layout =`, see
[lefse_plots](https://cmmr.github.io/mieco/reference/lefse_plots.md)). A
result without `taxonomy` can be drawn on a phylogenetic tree of its
features with `plot_tree(tree, values = x)`. The features themselves are
not tested; to test each one too, add a last column of feature names.

The LDA score is LEfSe's effect size, not one of
[`lda()`](https://cmmr.github.io/mieco/reference/lda.md)'s discriminant
axes or eigenvalues: half the difference between class means, in the
units of `total`, plus a term of the same size from the discriminant, on
a log scale. It grows with a feature's abundance.

**Use with care.** LEfSe is the most used differential-abundance method
in microbiome papers, and mieco offers it because readers and reviewers
expect it, not because it is recommended. In Nearing et al. (2022, 38
datasets), it was among the methods calling the most features
significant, with among the highest false discovery rates when samples
were split at random, and its results were among the least consistent
with the other methods'; the authors advised against using it without a
correction of the p-values (`p_adjust = 'BH'`). LEfSe itself adjusts
nothing (`p_adjust = 'none'` reproduces it); the Wilcoxon step's level
is twice `wilcoxon_alpha`; with fewer than `min_subgroup` samples a
class (or subgroup) is not tested at all in that step, only its median
compared; the score is larger for abundant features; and it compares
relative abundances (each sample rescaled to `total`), not absolute
ones. The scores, though not the two tests, depend on `seed`. The plain
per-feature tests,
[`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
[`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
and [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
did better in the benchmarks;
[`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
shows whether the features found survive other ways of handling the
zeros.

**Differences from LEfSe.**

- Random numbers come from mieco's own generator (PCG), not Python's, so
  the jitter and the subsamples, and with them the scores, differ as
  they would with another seed. Given the same jitter and subsamples,
  the scores agree to rounding.

- Clades come from `taxonomy`, never from feature names: LEfSe sums the
  features of a hierarchical table (names joined by `|`) into their
  parent clades. Here each clade is the sum of every feature in it;
  LEfSe double-counts a table that mixes levels without their parents
  (`A|B` and `A|B|C` but no `A`), and a feature named like a clade (a
  genus missing, so named by its family) replaces that clade's sum
  instead of adding to it. Names are kept as given (LEfSe removes spaces
  and punctuation, and prefixes names that start with a digit with
  `f_`). LEfSe rescales by the top level only when the names hold more
  `|` separators than there are features, and by all features otherwise
  (so a two-rank table is rescaled by both levels); here `taxonomy`
  always rescales by the first rank. Without `taxonomy`, every column is
  a feature, and a sample's total is the sum of all of them.

- `p_adjust` is new, and its default (`'BH'`) adjusts the Kruskal-Wallis
  p-values; LEfSe adjusts nothing (`'none'`).

- Not offered: LEfSe's `-s` (which *widens* the Wilcoxon level to \\1 -
  (1 - \alpha)^k\\ or \\k\alpha\\ for \\k\\ comparisons), `-c` (a
  beta-version Wilcoxon rule), `-r svm` (disabled in LEfSe 1.1.2) and
  subjects (`-u`, used only to sort samples).

- When a feature is constant within every class of a subsample, MASS's
  [`lda()`](https://cmmr.github.io/mieco/reference/lda.md) stops, and
  LEfSe with it; here the feature is left out of that subsample's
  discriminant (its coefficient is 0).

- With `same_subgroups`, subgroups are matched by name. LEfSe matches
  the ends of their names after dropping as many characters as the
  class's name has, which also matches some subgroups of different names
  when those names occur in one class only.

**Differences from lefser** (lefser 1.12.1, Bioconductor 3.18): lefser
allows two classes only; its Wilcoxon step runs only with subclasses
(`blockCol`), tests every pair of subclasses whatever their size (no
`min_subgroup` median rule), and asks the z statistics' signs to agree
instead of the medians'; it fits
[`MASS::lda()`](https://rdrr.io/pkg/MASS/man/lda.html) with its default
tolerance (\\10^{-4}\\, LEfSe's is \\10^{-10}\\); its jitter's standard
deviation is one value per class (from the class's largest value), not
one per value; its subsamples are \\2/3\\ of the samples; its scores are
signed, from the difference of the second class's mean and the first's
(so a feature richer in the first class gets a smaller magnitude than
LEfSe gives it); it keeps scores *at least* the threshold (LEfSe: above
it); its `relativeAb()` gives proportions, not counts per million; and
it uses R's random numbers.

**Computation.** The tests run in parallel C over features, from a
sparse table without a dense copy (only the features that reach the LDA
are made dense); the subsamples' discriminant analyses run in parallel,
each subsample with its own random stream, so results are identical for
any `cpus`. The discriminant takes a singular value decomposition of the
scaled within-class residuals, keeping the directions above the
tolerance, so more features than samples are fine (MASS warns that
"variables are collinear" there, and so does nothing here); with such
collinear features the direction found depends on rounding, in MASS too.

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

Segata, N., Izard, J., Waldron, L., Gevers, D., Miropolsky, L., Garrett,
W. S., & Huttenhower, C. (2011). Metagenomic biomarker discovery and
explanation. *Genome Biology*, 12, R60.
[doi:10.1186/gb-2011-12-6-r60](https://doi.org/10.1186/gb-2011-12-6-r60)

Khleborodova, A., Gamboa-Tuz, S. D., Ramos, M., Segata, N., Waldron, L.,
& Oh, S. (2024). lefser: implementation of metagenomic biomarker
discovery tool, LEfSe, in R. *Bioinformatics*, 40(12), btae707.
[doi:10.1093/bioinformatics/btae707](https://doi.org/10.1093/bioinformatics/btae707)

Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome
differential abundance methods produce different results across 38
datasets. *Nature Communications*, 13, 342.
[doi:10.1038/s41467-022-28034-z](https://doi.org/10.1038/s41467-022-28034-z)

Fisher, R. A. (1936). The use of multiple measurements in taxonomic
problems. *Annals of Eugenics*, 7(2), 179-188.
[doi:10.1111/j.1469-1809.1936.tb02137.x](https://doi.org/10.1111/j.1469-1809.1936.tb02137.x)

## See also

[`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md),
[`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
[`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
[`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md),
[`lda()`](https://cmmr.github.io/mieco/reference/lda.md) (a discriminant
analysis of the samples, not LEfSe's score),
[lefse_plots](https://cmmr.github.io/mieco/reference/lefse_plots.md),
[`plot_tree()`](https://cmmr.github.io/mieco/reference/plot_tree.md).

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers.

## Examples

``` r
    # Features 1 to 4 are richer in group 'b'.
    set.seed(1)
    x <- matrix(rpois(40 * 12, 50), 40, 12, dimnames = list(NULL, paste0('F', 1:12)))
    x[21:40, 1:4] <- x[21:40, 1:4] * 4
    grp <- rep(c('a', 'b'), each = 20)

    res <- lefse(x, grp, cpus = 1)
    res
#> # A data.frame: 12 × 9
#> # LEfSe: a vs b
#>     feature enriched log_max_mean kw_stat  p_value p_adjusted wilcoxon lda_score
#>     <chr>   <chr>           <dbl>   <dbl>    <dbl>      <dbl>    <lgl>     <dbl>
#> F1  F1      b                5.21    29.3 6.29e-08   7.33e-08     TRUE      4.76
#> F2  F2      b                5.24    29.3  6.3e-08   7.33e-08     TRUE      4.72
#> F3  F3      b                5.2     29.3  6.3e-08   7.33e-08     TRUE      4.73
#> F4  F4      b                5.23    29.3  6.3e-08   7.33e-08     TRUE      4.72
#> F5  F5      a                4.92    29.3  6.3e-08   7.33e-08     TRUE      4.53
#> F6  F6      a                4.9     29   7.33e-08   7.33e-08     TRUE      4.52
#> F7  F7      a                4.91    29.3  6.3e-08   7.33e-08     TRUE      4.72
#> F8  F8      a                4.92    29   7.33e-08   7.33e-08     TRUE      4.44
#> F9  F9      a                4.93    29.3  6.3e-08   7.33e-08     TRUE      4.63
#> F10 F10     a                4.92    29.3  6.3e-08   7.33e-08     TRUE      4.45
#> F11 F11     a                4.92    29.3  6.3e-08   7.33e-08     TRUE      4.56
#> F12 F12     a                4.92    29   7.33e-08   7.33e-08     TRUE      4.58
#> # … 1 more column: reject <lgl>
#> # Attributes: method, groups, alpha, wilcoxon_alpha, lda_threshold,
#> #   n_bootstraps, boot_fraction, total, p_adjust, log_base, means, n_samples
    plot(res)


    # As LEfSe reports it, without adjusting the p-values.
    lefse(x, grp, p_adjust = 'none', cpus = 1)
#> # A data.frame: 12 × 9
#> # LEfSe: a vs b
#>     feature enriched log_max_mean kw_stat  p_value p_adjusted wilcoxon lda_score
#>     <chr>   <chr>           <dbl>   <dbl>    <dbl>      <dbl>    <lgl>     <dbl>
#> F1  F1      b                5.21    29.3 6.29e-08   6.29e-08     TRUE      4.76
#> F2  F2      b                5.24    29.3  6.3e-08    6.3e-08     TRUE      4.72
#> F3  F3      b                5.2     29.3  6.3e-08    6.3e-08     TRUE      4.73
#> F4  F4      b                5.23    29.3  6.3e-08    6.3e-08     TRUE      4.72
#> F5  F5      a                4.92    29.3  6.3e-08    6.3e-08     TRUE      4.53
#> F6  F6      a                4.9     29   7.33e-08   7.33e-08     TRUE      4.52
#> F7  F7      a                4.91    29.3  6.3e-08    6.3e-08     TRUE      4.72
#> F8  F8      a                4.92    29   7.33e-08   7.33e-08     TRUE      4.44
#> F9  F9      a                4.93    29.3  6.3e-08    6.3e-08     TRUE      4.63
#> F10 F10     a                4.92    29.3  6.3e-08    6.3e-08     TRUE      4.45
#> F11 F11     a                4.92    29.3  6.3e-08    6.3e-08     TRUE      4.56
#> F12 F12     a                4.92    29   7.33e-08   7.33e-08     TRUE      4.58
#> # … 1 more column: reject <lgl>
#> # Attributes: method, groups, alpha, wilcoxon_alpha, lda_threshold,
#> #   n_bootstraps, boot_fraction, total, p_adjust, log_base, means, n_samples

    # Every clade of a taxonomy (matched to the features by position),
    # and LEfSe's cladogram.
    tax <- data.frame(
      Phylum = rep(c('Firmicutes', 'Bacteroidetes'), each = 6),
      Family = rep(c('Lachnospiraceae', 'Ruminococcaceae',
                     'Bacteroidaceae',  'Prevotellaceae'), each = 3),
      Genus  = paste0('G', 1:12) )
    res <- lefse(x, grp, taxonomy = tax, cpus = 1)
    res
#> # A data.frame: 18 × 11
#> # LEfSe: a vs b
#>                                feature                          rank
#>                                <chr>                            <fct>
#> Bacteroidetes                  Bacteroidetes                    Phylum
#> Bacteroidetes|Bacteroidaceae   Bacteroidetes|Bacteroidaceae     Family
#> Bacteroidetes|Bacteroidaceae|… Bacteroidetes|Bacteroidaceae|G7  Genus
#> Bacteroidetes|Bacteroidaceae|… Bacteroidetes|Bacteroidaceae|G8  Genus
#> Bacteroidetes|Bacteroidaceae|… Bacteroidetes|Bacteroidaceae|G9  Genus
#> Bacteroidetes|Prevotellaceae   Bacteroidetes|Prevotellaceae     Family
#> Bacteroidetes|Prevotellaceae|… Bacteroidetes|Prevotellaceae|G10 Genus
#> Bacteroidetes|Prevotellaceae|… Bacteroidetes|Prevotellaceae|G11 Genus
#> Bacteroidetes|Prevotellaceae|… Bacteroidetes|Prevotellaceae|G12 Genus
#> Firmicutes                     Firmicutes                       Phylum
#> Firmicutes|Lachnospiraceae     Firmicutes|Lachnospiraceae       Family
#> Firmicutes|Lachnospiraceae|G1  Firmicutes|Lachnospiraceae|G1    Genus
#> Firmicutes|Lachnospiraceae|G2  Firmicutes|Lachnospiraceae|G2    Genus
#> Firmicutes|Lachnospiraceae|G3  Firmicutes|Lachnospiraceae|G3    Genus
#> Firmicutes|Ruminococcaceae     Firmicutes|Ruminococcaceae       Family
#> Firmicutes|Ruminococcaceae|G4  Firmicutes|Ruminococcaceae|G4    Genus
#> Firmicutes|Ruminococcaceae|G5  Firmicutes|Ruminococcaceae|G5    Genus
#> Firmicutes|Ruminococcaceae|G6  Firmicutes|Ruminococcaceae|G6    Genus
#> # … 9 more columns: clade <chr>, enriched <chr>, log_max_mean <dbl>,
#> #   kw_stat <dbl>, p_value <dbl>, p_adjusted <dbl>, wilcoxon <lgl>,
#> #   lda_score <dbl>, reject <lgl>
#> # Attributes: method, groups, alpha, wilcoxon_alpha, lda_threshold,
#> #   n_bootstraps, boot_fraction, total, p_adjust, log_base, means, tree,
#> #   ranks, n_samples
    plot_tree(res)

```
