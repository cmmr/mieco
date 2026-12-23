# `pairwise_letters()`: compact letter display of pairwise tests

**Priority:** 126. **Tier:** **clean room**, from the paper. Piepho
(2004) states the whole algorithm (insert, absorb, sweep). The references
are GPL-2 and **output-only**: CRAN **multcompView 0.1-12**
(`multcompLetters()`) and **multcomp 1.4-32** (`cld()`), both
`License: GPL-2` in their `DESCRIPTION` (read 2026-12-15, the first thing
checked, from `/opt/rlib-cld`). Work only from Piepho (2004), their Rd
pages and their outputs; never print a function body or open their `R/`
directories. `rcompanion::cldList()` (GPL-3) wraps `multcompLetters()`
and needs R >= 4.4 on CRAN now, so it adds nothing and is not used. No
permissive implementation was found worth porting (the algorithm is a
dozen lines). Read [README.md](README.md) first, then
[pairwise_tests.md](pairwise_tests.md), whose tables this reads.

Added 2026-12-15 out of score order (D − E = +1, see TODO.md) because two
guides' outlines list it as a gap ([guides.md](guides.md): env_backbone,
"Compact letter display for pairwise tests"; the soil_succession case
study, whose paper's Fig. 3 uses letters that disagree with its text).


## What it is

A compact letter display (CLD) summarizes all pairwise comparisons of k
groups: each group gets a string of letters, and **two groups share a
letter if and only if their comparison is not significant**. It is how
most papers mark box plots and tables of group means ("a", "ab", "b").
Piepho's insert-and-absorb algorithm builds one:

1. Start with one letter (a column) held by every group.
2. **Insert**, for each significant pair (i, j): every column holding both
   i and j is split in two, one without i and one without j.
3. **Absorb**: drop every column whose groups are all in another column.
4. **Sweep** (after all pairs): for each column, and each group in it,
   drop the group's letter when every other group in the column also
   shares another letter with it.

After steps 1-3 the columns are exactly the maximal sets of groups no two
of which differ (the maximal cliques of the "not different" graph), whatever
the order the pairs are taken in: each step keeps the invariant that the
columns are the maximal sets with no processed significant pair in them.
So insert-absorb is deterministic up to the order of the columns, and
implementations differ only in how they name the columns (which column is
"a") and in whether and how they sweep. The sweep removes letters that are
redundant, keeping validity; its result depends on the order it visits
columns and groups. Neither step finds the fewest letters in general (that
is an NP-hard covering problem); Piepho's sweep makes every remaining
letter necessary (no single letter of a group can be removed without
breaking the display), which is what is claimed and tested.


## Names

- `pairwise_letters()`. Not `cld()`: that is `multcomp::cld()`, a generic
  that `emmeans` users call on their own objects, and a mieco function of
  that name would mask it with one that refuses them. Rule 2 of the scheme
  sorts it with "pairwise"; the docs name "compact letter display (CLD)",
  multcomp, multcompView, rcompanion and agricolae. Not a base-R name
  (checked).
- Arguments, reusing the glossary: `alpha` (a significance level, as in
  every test), `column` (new: which column of a pairwise table holds the
  p-values or the logical "differs"), `order_by` (as the UpSet plot's: what
  things are ordered by), `decreasing` (new, `sort()`'s and
  `multcomp::cld()`'s name), `sweep` (new, Piepho's step).


## API

```r
pairwise_letters(x, alpha = 0.05, column = NULL, order_by = NULL,
                 decreasing = TRUE, sweep = TRUE)
```

- **`x`**, any of:
  - a mieco result with pairs: `alpha_wilcoxon()`, `alpha_ttest()` (two
    groups or `pairwise = TRUE`), `alpha_kruskal(pairwise = TRUE)`,
    `alpha_lm(pairwise = TRUE)` (also with `at` or `trend`), or
    `alpha_test()` running them; `permanova()`, `anosim()`, `mrpp()` and
    `permdisp()` with `pairwise = TRUE` (their `$pairwise` tables, whose
    row names "a-b" are split using the pairs' `combn()` order, so group
    names may contain "-"); `ancombc_pairwise()` (letters per feature;
    its comparisons are "b - a");
  - a named list of those (per-site splits, several tests), giving a
    `test` column of the names;
  - a plain data frame with columns `group1`, `group2` and the p-values
    (or a logical "differs" column), one row per pair;
  - a square or triangular matrix of p-values or logicals with group
    names on its dimnames (lower or upper triangle, or both if they
    agree), such as `pairwise.wilcox.test()`'s `$p.value`; a `dist`; a
    `pairwise.htest` (its `$p.value`);
  - a named vector, numeric or logical, with names "a-b"
    (`TukeyHSD(fit)$g[, 'p adj']`, multcompView's form).
- **`alpha`**: a pair differs when its p-value is `<= alpha` (mieco's
  rule for `reject`; multcompView and multcomp use `<`, which differs only
  for p exactly `alpha`). Ignored for logical input.
- **`column`**: `NULL` takes `p_adjusted` when the table has it, else
  `p_value` (so adjusted p-values decide by default); a name picks another
  (`permdisp()`'s `p_adjusted_perm`, or `p_value` for raw p-values).
  A logical column is used as "differs".
- **`order_by`**: which group gets "a", then "b", ...: `NULL`, the groups'
  own order (the factor's levels, as the test compared them); `'mean'` or
  `'median'`, the groups' means or medians of the tested values (alpha
  tests only, which keep them); a character vector of group names (named
  groups first, in that order, then the others); or a named numeric
  vector, groups ranked by their values (e.g. `permdisp()`'s
  `dispersions`).
- **`decreasing`**: with a numeric ranking, `TRUE` gives "a" to the
  largest (agricolae's and multcompView's `multcompLetters2()` order).
- **`sweep`**: run Piepho's sweep (default). `FALSE` gives the maximal
  cliques, which is what `multcompView::multcompLetters()` returns (its
  docs say it does not sweep).

**Columns' order (naming).** Columns are sorted by their groups, in the
display order: the column holding the first group comes first, ties
broken by the next group, and so on (membership vectors sorted with TRUE
before FALSE). Letters are `a`-`z`, then `A`-`Z`, then `.a`, `.b`, ...
(multcompView's documented scheme). Sorting happens after insert-absorb
(the sweep visits columns in that order, and groups in display order) and
again after the sweep.

**Missing comparisons.** A pair whose p-value is `NA`, or that is absent,
cannot show a difference, so it is treated as not significant (the groups
may share a letter), with one warning naming the pairs per test. Every
group named in any pair of a test gets letters.

**Result.** A data frame of kind `pairwise_letters`, one row per group per
test: the test's key columns (`test` for a list, `metric` for alpha tests,
the `at` variables of `alpha_lm()`, `feature` for `ancombc_pairwise()`),
`group`, `letters`. Rows in the groups' own order. Attributes: `alpha`,
`column` (the column used; `NA` for logical input), `sweep`. Title
"Compact Letter Display of <input's title>".

**Plot.** `plot_box()` of an alpha test gains `letters = FALSE`: `TRUE`
draws each box's letters above it, from `pairwise_letters()` at level
`p_max` (default 0.05) on the pairs the brackets would use, instead of the
brackets, with a caption saying what the letters mean. Only the alpha test
box plot draws pairwise brackets today (`alpha_plot_box()`); the other box
plots (`types`, `first_differences`, `species_accumulation`) have no
pairwise tests, and permdisp's bar plot has none either. The change to
`R/plot_alpha.r` is kept to a few isolated lines; drawing is in
`R/pairwise_letters.r`.


## Implementation

Pure R (`R/pairwise_letters.r`). The work is a few logical-matrix
operations on k groups; tables of many tests (features) reuse the letters
of a significance pattern already seen. No C: nothing is heavy, and
nothing is random or threaded.


## Parity and fixtures

`data-raw/expected/pairwise_letters.r` (fixtures in
`tests/full/expected/pairwise_letters.rds`):

- **multcompView**, `multcompLetters()` on random logical patterns (k = 2
  to 12; densities 0.1-0.9; many non-transitive), plus hand cases:
  mieco with `sweep = FALSE` must give **the same letter matrix and the
  same strings** on every case (the documented algorithm, without the
  sweep, is deterministic; the column order is the same lexicographic
  rule). With `sweep = TRUE`, the strings are identical whenever the sweep
  removes nothing; report how often that is.
- **multcomp**, `cld()` of Tukey `glht()` fits on simulated one-way data
  (k = 3 to 8, graded or shuffled means), storing `signif` and the
  letters: compare with mieco on the same significance pattern; report the
  agreement rate, and why cases differ.
- **Validity, exhaustively, in the tests** (no reference needed): for
  many random patterns (k up to 10, all densities, non-transitive), and
  every pattern of k <= 5 (2^10 for k = 5): groups share a letter iff not
  significant; with `sweep = FALSE` the columns are exactly the maximal
  cliques (brute force); with `sweep = TRUE` every letter is necessary
  and no group is left without one.


## Tests (`tests/full/{build,validation}/test-pairwise_letters.r`)

The above; every input form gives the same letters for the same pattern;
each mieco result type (alpha tests with several metrics, `at` groups,
two-group tests; the four beta tests, group names with "-"; ancombc
pairwise; a list); `column`, `alpha`, `order_by` in each form,
`decreasing`; missing and NA pairs (warning); invalid arguments with
their messages; more than 52 letters; the plot option. Smoke line.


## Docs

Rd with the algorithm in words, what validity and minimality mean here,
the column naming, missing pairs, "Differences from multcompView and
multcomp" (sweep; `<=`; NA handling), "Same names in other packages"
(none masked; `multcomp::cld()`, `multcompView::multcompLetters()`,
`rcompanion::cldList()`, `agricolae`'s `groups`). NEWS. The soil
succession case study shows mieco's letters next to the paper's Fig. 3a.


## References

- Piepho, H.-P. (2004). An algorithm for a letter-based representation of
  all-pairwise comparisons. *Journal of Computational and Graphical
  Statistics*, 13(2), 456-466. doi:10.1198/1061860043515
- Gramm, J., Guo, J., Hüffner, F., Niedermeier, R., Piepho, H.-P., &
  Schmid, R. (2007). Algorithms for compact letter displays: comparison
  and evaluation. *Computational Statistics & Data Analysis*, 52(2),
  725-736. doi:10.1016/j.csda.2006.09.035


## Decisions made while implementing (2026-12-15)

- **Groups' own order** is `unique(c(group1, group2))` over the pairs as
  given: the levels for mieco's tables (pairs in `combn()` order), the
  rows then columns of a matrix's dimnames, and multcompView's order for
  its named-vector input (checked: for `"g1-g2", "g1-g3", "g3-g2"`
  multcompView orders g1, g3, g2, not by first appearance).
- **Column naming** is the lexicographic sort of the letters' groups in
  that order (TRUE first). It reproduces multcompView's strings in 1320
  of the 1360 fixture cases; in the other 40 (6 to 12 groups, 4 or more
  letters) multcompView names the same sets of groups in an order that is
  not lexicographic in any group order (shown on one case: two pairs of
  columns need opposite orders of two groups). Not pursued further: the
  sets are identical in all 1360.
- **multcomp's `cld()`** sweeps too (none of its 72 displays has a
  redundant letter, while mieco without the sweep differs from it in 7)
  and names its letters in an order of its own (not the means' order, not
  lexicographic). Its `decreasing` reverses the letters' names, which
  `order_by` doesn't imitate.
- **`<=` against `alpha`**, mieco's `reject` rule, not the references'
  `<` (documented under "Differences").
- **The beta tests' "a-b" row names** are split by finding the one reading
  that gives back all the labels in `combn()` order; `permdisp()` and
  `mrpp()` keep the levels as names (`dispersions`, `class_n`) and use
  them. Two groups whose names both contain "-" can be ambiguous: an
  error asks for a data frame.
- **Named vectors** need one "-" per name (no `combn()` order to lean on).
- **`ancombc_pairwise()`'s comparisons "b - a"** are read as pairs
  (a, b), so the groups come in level order.
- **alpha_lm()'s `at` columns** are found as the pairwise table's columns
  other than its own (the list `alpha_plot_pairs()` uses).
- **A plain data frame with a `metric` column** is split by metric, so
  that `as.data.frame()` of an alpha test's pairs gives the same letters.
- **Plot:** `letters = TRUE` on `plot_box()` of alpha tests (an argument of
  `plot_mieco_alpha_test()`, registered in the schema for `'box'`), at
  level `p_max`; the letters sit in one row above the data, in the room
  the brackets would take, with the caption "Groups differ (p <= 0.05)
  when they share no letter". `R/plot_alpha.r` changed in 15 lines (the
  argument passed through three functions, six lines in
  `alpha_plot_box()`); the drawing helpers are in `R/pairwise_letters.r`.
- **The soil succession case study** shows that FDR-adjusted Wilcoxon
  tests (the paper's methods) give a, a, b for pastures, young and old
  forests, while Fig. 3a has a, ab, b, which is what Bonferroni-adjusted
  p-values give (the paper's adjustment for its pairwise PERMANOVA); the
  article says this is a guess. Letters for every community and site
  follow, from a list of per-site tests.


## Outcome

- Fixtures (`data-raw/expected/pairwise_letters.r`): multcompView
  0.1-12 on 1360 logical patterns (264 random, k = 2 to 12, densities
  0.05 to 0.95, pairs shuffled and flipped; every pattern of 3, 4 and 5
  groups); multcomp 1.4-32 `cld()` on 72 Tukey `glht()` fits (k = 3 to 8).
- multcompView, `sweep = FALSE`: the same letters (as sets of groups) in
  1360 of 1360 cases, the same strings in 1320 (97%). With the sweep: 150
  of multcompView's displays have redundant letters, which mieco removes;
  on the other 1210 mieco's strings are identical in 1208 (the 2 others
  among the 40 naming differences).
- multcomp: mieco's letters (levels' order, with the sweep) are the same
  sets in 71 of 72 cases and the same strings in 63; the other case is a
  different irredundant display (the sweep removed other letters). Both
  references' displays are valid in every case.
- Validity, in the tests: every pattern of 2 to 5 groups (1,098) and 600
  random ones of up to 10: shared letter iff not significant, every group
  lettered, every letter needed after the sweep, and without it exactly
  the maximal cliques (brute force, k <= 8).
