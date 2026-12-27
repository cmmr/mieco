# Compact Letter Display of Pairwise Tests

Summarizes all the pairwise comparisons of a test as letters, one string
per group ("a", "ab", "b"), such that **two groups share a letter if and
only if their comparison is not significant**: the compact letter
display (CLD) that papers put above box plots and in tables of group
means.

## Usage

``` r
pairwise_letters(
  x,
  alpha = 0.05,
  column = NULL,
  order_by = NULL,
  decreasing = TRUE,
  sweep = TRUE
)
```

## Arguments

- x:

  The pairwise comparisons: a mieco result with pairs (one made with
  `split` gives letters for each level, see
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md)),
  a named list of them, or plain p-values (see "Input").

- alpha:

  The significance level: a pair differs when its p-value is at most
  `alpha`. Ignored for logical input. Default: `0.05`.

- column:

  Which column of a pairwise table decides: `NULL` takes `p_adjusted`
  when the table has it, else `p_value`, so adjusted p-values decide
  wherever there are any. A column name picks another, such as
  `"p_value"` for raw p-values or
  [`permdisp()`](https://cmmr.github.io/mieco/reference/permdisp.md)'s
  `"p_adjusted_perm"` for its permutation p-values. A logical column is
  read as "differs" (`TRUE`). Only for tables: an error for a matrix or
  vector.

- order_by:

  Which group gets "a", then "b", and so on:

  - `NULL` (the default): the groups' own order (the levels of the
    factor the test compared, as its pairs list them);

  - `"mean"` or `"median"`: the groups' means or medians of the tested
    values, for the tests of alpha diversity values, which keep them (of
    each metric for each metric's letters);

  - a character vector of group names: those groups first, in that
    order, then the others in their own order;

  - a named numeric vector: the groups ranked by their values (such as
    [`permdisp()`](https://cmmr.github.io/mieco/reference/permdisp.md)'s
    `dispersions`), those without one last.

- decreasing:

  With a numeric ranking (`"mean"`, `"median"`, or values): `TRUE` gives
  "a" to the largest, `FALSE` to the smallest. Default: `TRUE`.

- sweep:

  Run Piepho's sweep, which removes the letters that no comparison
  needs. `FALSE` keeps every maximal set of groups that don't differ, as
  `multcompView::multcompLetters()` does. Default: `TRUE`.

## Value

A data frame (a mieco result of kind `pairwise_letters`) with one row
per group of each test, in the groups' own order:

- the columns that tell the tests apart, if there are several: `test`
  (the names of a list), `metric` (for tests of several alpha diversity
  metrics), the variables `at` sets
  ([`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)),
  `feature`
  ([`ancombc_pairwise()`](https://cmmr.github.io/mieco/reference/ancombc_global.md),
  [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md))
  and the column that `split` named (`split_group` when it is called
  `group`);

- `group`: the group;

- `letters`: its letters.

Attributes: `alpha`, `column` (the column that decided; `NA` for logical
input) and `sweep`.

## Details

**The algorithm** (Piepho 2004). Start with one letter that every group
has. For each significant pair, split every letter that both groups have
into two, one without each of them (*insert*), then drop every letter
whose groups all have another letter too (*absorb*). The letters are
then exactly the largest sets of groups no two of which differ, whatever
the order of the pairs. The *sweep* then visits each letter, and each
group that has it, and takes the letter from the group when every other
group with that letter shares another letter with it.

**What is guaranteed.** Groups share a letter if and only if their
comparison is not significant (with non-transitive results, such as a
and b alike, b and c alike, but a and c different, a group has several
letters). Every group has at least one letter. After the sweep, every
letter of every group is needed: taking it away would leave a pair that
doesn't differ without a common letter (or the group without any).
Neither step promises the fewest letters overall, which is a much harder
problem (Gramm et al. 2007); for the results of real tests the two
rarely differ.

**Which group gets "a".** Letters are named in the order of the groups
(`order_by`): the first letter is the one of the first group (with
several, the one shared with the next groups in order), and so on, by
sorting the letters' groups. Beyond 52 letters (`a`-`z`, `A`-`Z`) they
continue as `.a`, `.b`, ..., `..a`, as multcompView's do.

**Matching multcompView and multcomp.** With `sweep = FALSE`,
`pairwise_letters()` gives `multcompView::multcompLetters()`'s letters,
string for string, on the same significance pattern and group order.
Without redundant letters (most results of real tests) the sweep changes
nothing, and the letters are also those of `multcomp::cld()`, which
names its letters the same way.

**Differences from multcompView and multcomp.**

- A pair differs when its p-value is at most `alpha`, mieco's rule
  wherever it rejects (`reject` columns); both references use `<`, so
  they differ for a p-value of exactly `alpha`.

- multcompView doesn't sweep (its documentation says so), so it can
  return letters that no comparison needs.

- Missing comparisons and `NA` p-values are taken as not significant,
  with a warning; multcompView stops with an error.

- `order_by` replaces multcompView's `multcompLetters2()` to
  `multcompLetters4()` (ordered by means) and `reversed`, and multcomp's
  `decreasing` (which reverses the letters).

**Same names in other packages**

None. The same displays come from `multcomp::cld()`,
`multcompView::multcompLetters()`, `rcompanion::cldList()` and the
`groups` of `agricolae`'s tests. `cld()` was not used as the name, to
leave `multcomp::cld()` (a generic that `emmeans` users call) unmasked.

## Input

`x` can be:

- **A mieco result with pairwise comparisons:**
  [`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  or
  [`alpha_ttest()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  of two groups or with `pairwise = TRUE`;
  [`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  and
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  with `pairwise = TRUE` (also with `at` and `trend`); the same through
  [`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md);
  [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md),
  [`anosim()`](https://cmmr.github.io/mieco/reference/anosim.md),
  [`mrpp()`](https://cmmr.github.io/mieco/reference/mrpp.md) and
  [`permdisp()`](https://cmmr.github.io/mieco/reference/permdisp.md)
  with `pairwise = TRUE`;
  [`ancombc_pairwise()`](https://cmmr.github.io/mieco/reference/ancombc_global.md);
  and [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  with `pairwise = TRUE` (its `p_adjusted`, over the features for each
  pair, decides by default). Each metric (and each value of `at`, and
  each feature) is a test of its own, with letters of its own.

- **A named list** of such results, as from running a test in each site
  or stratum: letters for each, told apart by a `test` column.

- **A data frame** with columns `group1`, `group2` and the p-values (see
  `column`), one row per pair, from mieco or elsewhere; with a `metric`
  column, one test per metric.

- **A matrix** of p-values (or logicals: `TRUE` where groups differ),
  with the groups' names on its rows and columns: square, or one
  triangle, as the `p.value` of
  [`stats::pairwise.wilcox.test()`](https://rdrr.io/r/stats/pairwise.wilcox.test.html)
  and
  [`stats::pairwise.t.test()`](https://rdrr.io/r/stats/pairwise.t.test.html)
  (whose results can be given as they are); or a `dist` of p-values.
  Where both triangles have a value they must agree.

- **A named vector** of p-values or logicals whose names are pairs,
  `"a-b"`, as `multcompView::multcompLetters()` takes them (and
  `TukeyHSD(fit)$group[, "p adj"]` gives them). Each name must have one
  "-"; give a data frame for group names that contain one.

A pair whose p-value is `NA`, or that is missing, cannot show a
difference: it is taken as not significant, so the two groups may share
a letter, and a warning names it.

## References

Piepho, H.-P. (2004). An algorithm for a letter-based representation of
all-pairwise comparisons. *Journal of Computational and Graphical
Statistics*, 13(2), 456-466.
[doi:10.1198/1061860043515](https://doi.org/10.1198/1061860043515)

Gramm, J., Guo, J., Hüffner, F., Niedermeier, R., Piepho, H.-P., &
Schmid, R. (2007). Algorithms for compact letter displays: comparison
and evaluation. *Computational Statistics & Data Analysis*, 52(2),
725-736.
[doi:10.1016/j.csda.2006.09.035](https://doi.org/10.1016/j.csda.2006.09.035)

## See also

[alpha_test_plots](https://cmmr.github.io/mieco/reference/alpha_test_plots.md)
(`letters = TRUE` draws them on box plots),
[`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md),
[`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md),
[`alpha_table()`](https://cmmr.github.io/mieco/reference/alpha_table.md)

## Examples

``` r
    set.seed(1)
    counts <- matrix(rpois(32 * 40, 4), 32, 40)
    counts[1:8, 1:10]   <- 0
    counts[25:32, 1:20] <- 0
    grp  <- rep(c('ctrl', 'low', 'mid', 'high'), each = 8)
    adiv <- sapply(c('shannon', 'observed'), alpha_div, counts = counts)

    # Letters per metric, from Dunn's tests after Kruskal-Wallis.
    res <- alpha_kruskal(adiv, grp, pairwise = TRUE)
    pairwise_letters(res)
#> # A data.frame: 8 × 3
#> # Compact Letter Display
#>   metric   group letters
#>   <chr>    <chr> <chr>
#> 1 shannon  ctrl  ab
#> 2 shannon  high  a
#> 3 shannon  low   bc
#> 4 shannon  mid   c
#> 5 observed ctrl  a
#> 6 observed high  a
#> 7 observed low   b
#> 8 observed mid   b
#> # Attributes: alpha, column, sweep

    # "a" for the group with the largest mean; raw p-values.
    pairwise_letters(res, order_by = 'mean', column = 'p_value')
#> # A data.frame: 8 × 3
#> # Compact Letter Display
#>   metric   group letters
#>   <chr>    <chr> <chr>
#> 1 shannon  ctrl  b
#> 2 shannon  high  b
#> 3 shannon  low   a
#> 4 shannon  mid   a
#> 5 observed ctrl  b
#> 6 observed high  b
#> 7 observed low   a
#> 8 observed mid   a
#> # Attributes: alpha, column, sweep

    # On the box plot.
    plot_box(res, letters = TRUE)


    # Pairwise PERMANOVA.
    pairwise_letters(permanova(bray(counts), grp, pairwise = TRUE))
#> # A data.frame: 4 × 2
#> # Compact Letter Display of Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity
#>   group letters
#>   <chr> <chr>
#> 1 ctrl  a
#> 2 high  b
#> 3 low   c
#> 4 mid   c
#> # Attributes: alpha, column, sweep

    # p-values from elsewhere.
    pw <- pairwise.wilcox.test(adiv[, 'shannon'], grp, exact = FALSE)
    pairwise_letters(pw)
#> # A data.frame: 4 × 2
#> # Compact Letter Display
#>   group letters
#>   <chr> <chr>
#> 1 ctrl  a
#> 2 high  b
#> 3 low   c
#> 4 mid   c
#> # Attributes: alpha, column, sweep
    pairwise_letters(c('a-b' = 0.01, 'a-c' = 0.2, 'b-c' = 0.03))
#> # A data.frame: 3 × 2
#> # Compact Letter Display
#>   group letters
#>   <chr> <chr>
#> 1 a     a
#> 2 b     b
#> 3 c     a
#> # Attributes: alpha, column, sweep
```
