# Faceting: `split_analysis()` (one analysis per level of a column) and `facet_by` (one result in panels)

**Priority:** 138 (the owner's request, 2026-12-22: "Can we add support
for faceting in the new atima/mieco packages? … consider the best way to
incorporate a user's faceting variable into tables of the resultant
statistics and other outputs, particularly the adjustment of p-values").
**Tier:** mieco's own R code; no C, nothing ported. rbiom (MIT, the same
owner) was read for its behaviour. **Status:** design only.
Read [README.md](README.md) first, then
[da_sensitivity.md](da_sensitivity.md) (the closest existing function: it
reruns a method, stacks the tables and keeps the fits) and
[pairwise_tests.md](pairwise_tests.md).

Claims marked ✱ were not verified.


## The recommendation in short

1. Two things with two names, never one argument for both:
   - **`split_by`** changes the analysis: it is run again within each level
     of a column, and the results are combined. One new function,
     `split_analysis()`, does this for any mieco analysis.
   - **`facet_by`** changes only the drawing: one result, computed once,
     drawn in a panel per level. An argument of the few plots that draw
     samples (ordinations, composition bars, the abundance heatmap,
     ternary plots).
2. P-values are adjusted by default over every level together, within the
   family the function itself uses (`adjust_over = 'all'`);
   `adjust_over = 'level'` adjusts within each level. `p_value` is always
   kept.
3. A panel is a region of the page made with outer margins (`par(omi)`).
   Tested on the current code: 215 of the 230 plots that the schema's
   probes reach already draw correctly in such a region, unchanged.
4. atima gets one "Split by" control per page, off by default.


## What rbiom and the old atima did

Read in `/home/user/rbiom` at `origin/master` (4.0.0 in development).

| Where | Behaviour |
|:------|:----------|
| `facet.by` in every plot; `split.by` in every table and statistic | the plots pass `facet.by` on as `split.by`, documented as "Dataset field(s) that the data should be split by prior to any calculations": facets are analysis strata |
| `bdiv_ord_plot(facet.by)` | **an ordination of its own per level** (`bdiv_ord_table()` runs distances, ordination and test inside the split); the strips carry each level's % variance and statistics, as the axis titles can't be shared |
| `taxa_stacked(facet.by)` | display only |
| `stats_table()`, `adiv_stats()`, `bdiv_stats()` | adjust over the whole table: levels, pairs, `at` positions, and metrics (`.adiv` is just another split column) |
| `taxa_da()` | **not** the whole table: "adjusted across taxa separately for each comparison (and each rank and `split.by` subset)" |
| A level that can't be tested | an `NA` row and a warning (`stats_run()`); in `taxa_da()`, no rows and a warning |
| Several columns | any number; two make a grid, the first across the columns, the second down the rows |
| Axes | fixed or free by a rule on the panels' ranges, or as the user says |

So whole-table adjustment is rbiom's rule for comparisons of groups but
not for differential abundance. This matters below ("Adjustment").

Not checked: `cmmr/atima-old` is not available here. atima's
`RENOVATION.md` describes the old screens: a "Facet By" bar beside
"y-Axis", "Stat By", "x-Axis" and "Limit By", counted among the basic
controls. Nothing in atima's `legacy-convert.R` or `legacy-atima2.R` mentions facets
now, so a converted project loses them.


## Design

### Alternatives considered

| | For | Against |
|:--|:----|:--------|
| **A. One function, `split_analysis()`** (recommended) | One place for splitting, missing values, failures, adjustment, printing, history; every current and future analysis gets it; no function's return type changes; atima's worker needs one branch | One more function to discover: every splittable function's help links to it |
| B. `split_by =` on every analysis function | Found where users look | ~60 functions; `permanova()` would return a list or a table depending on an argument, against the kinds' promises (`test` "gives one row") and `alpha_test()`'s ("the test's result, unchanged"); every plot and reader would need both shapes |
| C. `split_by =` on the five design wrappers only | Five functions | The same change of return type; methods called by name lack it; the functions outside the wrappers (`simper()`, `cross_assoc()`, `envfit()`) lack it too |
| D. Leave it to `lapply(split())` | No code | No adjustment over levels, no combined table, no Methods text, nothing for atima |

A is also what mieco already does: `da_sensitivity()` takes a method by
name and its arguments in `...`, reruns it, and returns a stacked table
with `fits` and `skipped`. `split_analysis()` follows its structure and
its schema entry.

Functions that already fit one model per group (`neutral_model()`,
`distance_decay()`, `stochasticity_ratio()`, `core_features()`,
`hill_extrapolation()`) keep `groups`: there the groups *are* the
question, and some compare them. They can be split too, by another column.

### `split_analysis()`

```r
split_analysis(
  x, fn, split_by, data = NULL, ...,
  p_adjust = NULL, adjust_over = c('all', 'level') )
```

| Argument | Meaning |
|:---------|:--------|
| `x` | the input of `fn`: a count table, distances, alpha diversity values, or (phase 4) a `split_analysis()` result, whose levels are then taken one by one |
| `fn` | the analysis, by name: a method (`'permanova'`) or a wrapper (`'dist_test'`, with `test = 'permanova'` in `...`). A string, so that history, the schema and a web request can hold it |
| `split_by` | one or two columns of `data` (or one vector, one value per sample): factor, text or logical. A numeric column is an error that says to use `factor()` |
| `data`, `...` | as `fn` takes them: `groups`, `given`, `formula`, `strata`, `subjects`, `pairwise`, `permutations`, `seed`, `cpus`, ... |
| `p_adjust` | the adjustment; `NULL` is `fn`'s own default (`'BH'` over features, else `'holm'`). Used over the levels, and passed to `fn` where it has a use there (not without `pairwise = TRUE` for the group tests, which refuse it) |
| `adjust_over` | what a family of tests spans: `'all'` levels together, or each `'level'` alone. After `...`, so it matches only exactly |

Checked against every formal of mieco's exports and drawing functions
(2026-12-22): `split_by`, `facet_by`, `adjust_over`, `shared_axes`,
`panels` and `max_panels` are new, and no argument that a caller could
pass through `...` is a prefix of one placed before it. `split_analysis`
is not a name in R's own packages.

**What it does**

1. Finds `fn`'s entry in a new registry, `SPLIT_FNS` (below); a function
   that can't be split is an input error that says why.
2. Leaves out, once, the samples with a missing value in `split_by` or any
   variable the call uses, with one `mieco_na_dropped` warning.
   `na_rule()` (`R/design.r`) already finds every per-sample argument
   (columns, vectors, formulas, tables, distances between the samples) and
   subsets each. Its subsetting half becomes `sample_subset(env, kept)`,
   shared by both. A `permutations` matrix is an error, as it is there.
3. For each level, in the factor's order (else sorted), subsets the
   inputs and calls `fn`. Unused levels of `groups` are dropped. For a
   count table, features with no counts in the level are left out of that
   level (as rbiom's `subset_samples()` does): they can't be tested, and
   would add constants to a log-ratio transform.
4. Combines the tables, adjusts, and keeps the fits.

Every level uses the same `seed`, so each level's numbers are identical
to those of the same call on that level's samples alone, and do not depend
on which other levels exist. Levels run one after another; `cpus` works
inside each, so results are identical for any `cpus`.

**Distances are split, not recomputed.** `split_analysis(dm, ...)` takes
each level's part of `dm`. For most metrics this equals computing them
from the level's samples (checked: Bray-Curtis, Jaccard, Euclidean,
Aitchison with the same pseudocount, alt-Gower); it does not for metrics scaled by the whole table
(Gower, chi-square, Mahalanobis: differences of 0.07, 0.01 and 1.9 in the
same check), or when `pseudocount = "auto"` would choose differently for
the subset. The help says so.

**Failures.** A level whose call raises a `mieco_error` (one group only,
too few samples, a covariate that is constant there) gives one row with
`NA` statistics and the message in `reason`; it counts in no family. When
every level fails, the first message is raised as an error, so a mistyped
argument is reported as usual. Other errors (bugs) are not caught.
Warnings are given once each, naming the levels.

### The result

A data frame of class `c('mieco', 'data.frame')`, kinds
`c('split_test', 'split')`, `c('split_alpha_test', 'split')`,
`c('split_da', 'split')`, `c('split_ord', 'split')`, ... It does not carry
the inner kinds: `is_mieco(x, 'test')` promises one hypothesis.

- **Columns:** the split column(s) first, under their own names, as
  factors in level order; then `fn`'s main table as
  `as.data.frame()` gives it; `p_adjusted` (added after `p_value` where
  `fn` alone has none, as for one test per level); `reason` last (`NA` for a
  tested row; `print()` leaves it out when it is all `NA`).
- **A split column whose name the table already uses** (`group`, `n`,
  `feature`) is written `split_group`, .... `attr(x, 'split')$columns` has
  the names used, so programs never guess.
- **Attributes:**
  - `split`: a list of `by` (as given), `columns` (as in the table),
    `levels` (the part below), `grid` (`c(rows, columns)` of the panels),
    `fn`, `method`, `p_adjust`, `adjust_over`;
  - `fits`: `fn`'s own result per level, unchanged, named by level
    (`"gut"`, or `"gut / female"` for two columns).
- **Parts** of `as.data.frame(x, part = )`: every table `fn`'s result has,
  stacked with the split columns (`test`, `table`, `pairwise`; `pairwise`
  and `means` for the alpha tests and `da_lm()`), and `levels`: one row per
  level with `n_samples`, `n_features` (count tables), `tested` and
  `reason`. The alpha tests' `pairwise` and `means` are attributes today,
  not parts: phase 1 makes them parts of the plain results too.
- **Two columns:** only the combinations that occur are analysed.
- **`alpha_table()` and `da_table()`** accept the result and put the split
  columns first.

```r
res <- split_analysis(dm, 'permanova', 'Body Site', meta,
                      groups = 'diet', pairwise = TRUE, seed = 1)
res
#> PERMANOVA by diet, separately for each of 4 levels of Body Site
#>   Body Site      test  stat_name statistic p_value ... p_adjusted reason
#> 1 gut       permanova          F      3.42   0.002 ...      0.006 <NA>
#> 2 oral      permanova          F      1.10   0.310 ...      0.620 <NA>
#> 3 skin      permanova          F      0.97   0.480 ...      0.620 <NA>
#> 4 vaginal   permanova         NA        NA      NA ...         NA `groups` has one level ...
#> p-values adjusted by Holm's method over the 3 levels tested.
#> These tests don't say whether the effect differs between levels: for
#> that, test the interaction, permanova(dm, ~ diet * `Body Site`, by = 'terms').

as.data.frame(res, part = 'pairwise')   # Body Site, pair, F, R2, ..., p_value, p_adjusted
as.data.frame(res, part = 'levels')     # Body Site, n_samples, tested, reason
attr(res, 'fits')$gut                   # the gut's permanova() result

split_analysis(adiv, 'alpha_test', 'Body Site', meta, test = 'kruskal', groups = 'diet')
split_analysis(counts, 'da_test', c('Body Site', 'sex'), meta, test = 'linda',
               groups = 'diet', adjust_over = 'level')
```

(The numbers above are invented, to show the layout.)

### The registry, `SPLIT_FNS` (`R/split_analysis.r`)

One row per function (a wrapper's methods inherit its row unless they have
their own), with what the generic code can't know:

| Column | Meaning |
|:-------|:--------|
| `fn` | the function |
| `tables` | its tables: parts, or attributes to stack |
| `family` | per table, the columns whose combinations are separate families in `fn`'s own adjustment (`metric`; `covariate`; `pair`; none) |
| `p`, `adjusted`, `reject` | the p-value columns, their adjusted ones, and how the decision is made again from them (`<=` or `<` `alpha`, and any further condition) |
| `adjust` | `'pool'`: `p_adjusted` can be recomputed over the levels; `'own'`: it can't, and each level keeps the function's own |

A test runs every row and checks, with `adjust_over = 'level'`, that the
recomputed `p_adjusted` and `reject` are identical to the function's own.
That test is what makes the registry trustworthy: a wrong family or
comparison fails it.


## `split_by` is not `strata`

| | `strata` (exists) | `split_by` (new) |
|:--|:--|:--|
| What runs | **one** test of all the samples, whose permutations or ranks stay within blocks | **a separate** test in each level |
| Answer | does the effect hold, given that blocks differ? | what is the effect in each level? |
| Typical column | subject, study, batch | body site, sex, time point |
| Output | one p-value | one per level, adjusted |

- The same column in `split_by` and in `strata`, `groups`, `given`,
  `subjects` or `formula` is an error whose message gives this
  distinction.
- Both can be used together: `split_by = 'site', strata = 'subject'`.
- Each `strata` help text gets one sentence ("one test, blocked; for a test
  within each level, see [split_analysis()]"). mieco's docs never call the
  levels of `split_by` strata.
- atima already labels `strata` "Block by"; the new control is "Split by".
- Glossary rows to add to `parameter_names.md`: `split_by`, `facet_by`,
  `adjust_over`, `fn` (as an argument), `panels`, `max_panels`,
  `shared_axes`.


## Adjustment

### The rule

A family is the function's own family, extended over the levels.
Metrics and covariates are never pooled, because `alpha_test()` documents
that they aren't ("across the pairs of each metric only, never across
metrics or covariates") and because pooling a model's nuisance
covariates with its term of interest has no reader. This differs from
rbiom, whose whole table includes the metrics.

| Family of functions | Main table, `'all'` | Further tables | `'level'` |
|:--|:--|:--|:--|
| `alpha_wilcoxon`, `alpha_ttest`, one pair | per metric, over levels | | no family: `p_adjusted` = `p_value` |
| the same, `pairwise = TRUE` | per metric, over levels × pairs | | the function's own |
| `alpha_kruskal`, `alpha_cor`, `alpha_gam` | omnibus: per metric, over levels | pairs: per metric, over levels × pairs | omnibus: none; pairs: the function's own |
| `alpha_lm` | per metric and term, over levels | pairs, means: per metric, over levels × rows | as above |
| `permanova`, `anosim`, `mrpp`, `permdisp`, `mirkat`, `mantel` | over levels | `table`: per term, over levels; `pairwise`: over levels × pairs (`permdisp`: both of its adjusted columns) | as above |
| `da_test`: models | per covariate, over levels × features | `da_lm()` pairs and means: per pair or mean, over levels × features; F-tests over levels × features | per covariate, over features |
| `maaslin2`, `maaslin3` | over levels × features × covariates, as MaAsLin adjusts; each of `maaslin3`'s p-value columns apart | | the function's own |
| `da_wilcoxon`, `da_ttest`, `dirmult_ttest`, `edger_exact`, `metagenomeseq`, `indicator_species` | over levels × features | | the function's own |
| `ancom`, `fastancom`, `lefse` | `reject` comes from W or the LDA score, so it stays each level's own; `p_adjusted`, where there is one, is pooled | | the function's own |
| `cross_assoc` | over levels × features × variables | | the function's own |
| `simper` | per pair, over levels × taxa | | the function's own |
| `envfit` | per variable, over levels (it reports no adjustment alone) | | none |
| `mantel_correlogram` (progressive), `halla`, `titan`, ANCOM-BC's post-hoc tests | `'own'`: the procedure is not `p.adjust()` of a column; `adjust_over = 'all'` given by the user is an error that says so, and the default falls back to `'level'` with a note | | the function's own |
| ordinations, networks, `core_features`, `random_forest` and others without p-values | nothing to adjust | | |

**DESeq2.** Independent filtering chooses its cut-off per level; the
filtered features (`p_adjusted` `NA`) stay `NA` and are left out of the
pooled family.
**`dirmult_ttest()`** also requires its interval to exclude 0, and
**`ancombc2()`** has `reject_robust`: both are made again from the pooled
`p_adjusted` and the stored conditions.
**`NA`** p-values never count in a family's size.

**Omnibus and post-hoc** tests are separate families, as they are without a split. The pairs are
not gated on the level's omnibus test (mieco doesn't gate them now).

**Permutation tests.** With Holm over m tests, the smallest adjusted
p-value possible is m / (permutations + 1): with the default 999 and more
than 50 tests (ten levels of four groups are 60 pairs), nothing can reach
0.05. `split_analysis()` says so in a warning that names the number of
permutations needed.

### Is `'all'` the right default?

The evidence is mixed, and the help should say it plainly:

- **For pooling.** One table read as one list of findings is one family;
  with several levels and no true effect, per-level adjustment gives some
  "significant" level far more often than 5%. One threshold serves every
  level: limma's `decideTests(method = "global")` is documented as useful
  "when it is important that the same t-statistic cutoff should correspond
  to statistical significance for all the contrasts". rbiom's
  `stats_table()` does it.
- **For per-level.** It is the default of limma (`method = "separate"`)
  and of emmeans (`cross.adjust = "none"`: "each group is treated as a
  separate family"), and of rbiom's own `taxa_da()`. Sun et al. (2006)
  give conditions under which stratified FDR control finds at least as
  many true positives as pooling; Efron (2008) argues that combining
  unlike problems can mislead.
- **BH pools in both directions.** Unlike Holm, pooled BH can make a
  level's results *less* strict: a level full of signal lowers the bar for
  the others, whose own false discovery rate is then not controlled. So
  for differential abundance the two settings answer different questions
  ("which taxa differ somewhere" and "which taxa differ in gut").

Recommendation: `'all'` everywhere, as one rule that every table,
caption and Methods sentence can state, with `'level'` one argument away.
Levels that share subjects are dependent; Holm holds under any
dependence, and BH under the positive kind expected there.

### Separate tests are not a comparison of levels

"Significant in gut, not in skin" is not evidence that the effect differs
(Gelman & Stern 2006; Nieuwenhuis et al. 2011). Pointers to the test that is:

- `print()` ends with one line naming the interaction, as code with the
  user's columns, when `fn` has one group variable and its family has a
  model: `alpha_lm()` for every alpha test, `permanova()` for the distance
  tests, `da_lm()` or `linda()` for differential abundance, as
  `~ groups * split_by`.
- The help page has a section on it, with a worked example.
- `methods_text()` does not mention it: it reports only what was run.


## What faceting means, per result

| Result or plot | `split_by` (rerun) | `facet_by` (panels of one result) | Panels' axes by default |
|:--|:--|:--|:--|
| Alpha tests: box, scatter, curve, forest | yes | no: its brackets and subtitle are statistics, which must be the panel's own | y shared (box: every panel keeps every group's place); forest: x shared |
| Ordination scatter | yes: an ordination per level, each with its own axes and % variance | **yes**: one ordination, each panel its level's samples; ellipses, hulls and spiders of the panel's samples; loadings, constraint arrows and centroids in every panel | split: free, as axes of separate ordinations can't be compared; facet: both shared |
| Ordination rank and curve plots | yes | no | free |
| Distance tests: null, bar | yes; plus a new default, `dotchart`: a row per level with its statistic (R² for PERMANOVA) and p-value, more use than a page of null histograms | no | bar: y shared; null: free |
| Composition bars | no analysis to rerun | **yes**: features, colours, order rule and legend chosen once from all samples; `groups` still orders and labels the bars within a panel | y shared (0 to 1) |
| Abundance heatmap, ternary | no | yes (one key, one feature order) | shared |
| Distance heatmap | no | no: pairs across levels would vanish silently; `groups` already blocks it | |
| DA: volcano, effect, MA, forest, rank | yes | no | both shared, except each forest and rank panel's own features |
| `simper`, `indicator_species`, `lefse`, `cross_assoc`, `envfit`, `varpart`, `mantel*`, `core_features`, `shared_features`, curves | yes | no | free unless listed |
| Networks, random forest, elastic net | yes (the fits side by side) | no | free |
| Transformations, `alpha_div`, `beta_div`, `batch_correct`, power | no: they give a value per sample or table; split what follows | no | |

Shared x for a volcano hides nothing but can squeeze a level with small
effects; `shared_axes` frees it.

**The ordination default.** In mieco there is none to choose: each call
says which it is. In atima one must come first; see "Decisions".

```r
plot_scatter(ord, 'diet', meta, facet_by = 'Body Site')          # one ordination
ords <- split_analysis(dm, 'pcoa', 'Body Site', meta, n_axes = 2)
plot_scatter(ords, 'diet', meta)                                  # four ordinations
plot_composition(counts, 'diet', meta, facet_by = c('Body Site', 'sex'))
```


## The panels

### Survey

Every probe result of `tests/full/schema_probes.r` was drawn, with each of
its plots, four times into the cells of one page (R 4.6.2, scratch
script, mieco `4fa05d0`), checking that one page came out and that no ink
of a panel fell outside its cell:

| | Plots |
|:--|--:|
| Drawn correctly, code unchanged | **215 of 230** |
| Start new pages, because they divide the device themselves | 14 |
| Not reached by its probe (`dbmem` `map`, which needs coordinates) | 1 |

This works because `plot_frame()` measures the *figure* (`par('fin')`),
not the device. The exceptions, by code: `coda_lasso`,
`coda_lasso_pairwise` and `elastic_net` (`signature`), `neutral_model` (2
plots, with groups), `feature_volatility`, `assoc_network_compare`,
`assoc_network_robustness`, `assoc_network_random`, `diablo` (3), `shared_features`
(`upset`), `zero_pattern`; and by reading, `dbmem` (several maps),
`plot_composition(heatmap = TRUE)` and `plot_frequency()` of several
features. None is in phases 1 to 3's main cases.

### The mechanism

`R/plot_panels.r`, internal. A cell is made with **outer margins**, not
`par(fig)`: `par(mfrow = c(1, 1))`, then `par(omi = <what lies outside the
cell>)`, then `par(new = TRUE)`, then the kind's ordinary drawing function.
`layout()` and `par(mfrow)` divide the area inside the outer margins, so a
plot that divides its figure can do so within a cell; with `par(fig)` they
would take the whole device back.

Those plots need one change each: `plot_divide(mat, widths, heights, oma =
)` in place of `layout()`, `par(mfrow)` and `par(oma)`. Inside a cell it
adds its `oma` to the cell's and sets `par(mfg = c(1, 1))`, so that the
first sub-figure doesn't start a page. A trial with only the `mfg` half
fixed 6 of the 14; the other 8 set `oma` themselves, which is the other
half. `par('din')` in `zero_pattern`, `feature_volatility` and
`plot_legend_outer_draw()` becomes the cell's size.

`plot_panels(draw, levels, args, ...)` then:

1. **Figure text, once.** Title, subtitle (statistics that hold for the
   whole figure, if any) and caption, by the README's rules, with
   `plot_top_text()` and `plot_caption_text()`; the caption states the
   adjustment, e.g. "p-values adjusted by Holm's method over 15 pairs in 5
   levels of Body Site".
2. **Strips.** The panel's title is the level (`main = "gut"`), drawn by
   the plot itself, which measures and wraps it already. Its subtitle stays
   the level's own statistics. No strip code is needed.
3. **Legend, once,** when every panel has the same (`legend = NULL` to the
   panels, `plot_legend_spec()` outside the grid). Colours come from the
   groups of all levels, so a group has one colour everywhere.
4. **Shared axes** without touching the plots: a measuring pass draws the
   panels to `pdf(NULL)` at the same size and reads `par('usr')`; the
   second pass gives the joined range as `xlim` / `ylim`, which every plot
   accepts. (Tried on the alpha box plots: the brackets' room is kept.) A category axis
   needs its levels instead: `alpha_plot_box()` gains an internal argument
   for the groups to keep places for.
5. **Values adjusted over all levels.** Brackets, letters, filled points
   and colours use the pooled `p_adjusted`: before drawing, a level's fit
   gets the main table's values.
6. **Not drawn:** a level that wasn't tested gets its panel, with the reason as text, so a
   gap is never a mystery. Unused cells of the grid stay empty.

Arguments, for split results and wherever `facet_by` is taken:

| Argument | Default | Meaning |
|:--|:--|:--|
| `panels` | all | which levels to draw, by name or number |
| `max_panels` | 12 | the most drawn, the first in level order; the caption says how many were left out |
| `shared_axes` | per plot | `'both'`, `'x'`, `'y'` or `'none'` |
| `facet_by` | `NULL` | (plots of samples) one or two columns of `data` |

- **Grid:** one column: `ncol = ceiling(sqrt(n))`, filled by rows. Two
  columns: the first across, the second down, as rbiom; a combination
  that has no samples is an empty cell.
- **One level:** drawn as the plain plot, titled with the level.
- **Small cells:** the plots already shrink type and margins
  (`plot_squash_mai()`). Below about 1.8 × 1.5 inches a cell is not
  legible; `plot_panels()` then draws as many as fit and the caption says so,
  as `plot_mieco_simper()` does.
- **More than two columns:** an error that suggests
  `interaction()`.

### Work and risk by plot family

| Family | Work | Risk |
|:--|:--|:--|
| Alpha box, scatter, forest | category places; pooled p-values | low: tried, below |
| Distance tests | the `dotchart`; nothing for `null`, `bar` | low |
| Ordination scatter, `facet_by` | subset the drawn rows and row-wise attributes (`weights`, `target`, `test`); colours from all groups | medium: many overlays |
| Composition | selection and colours before the panels, one legend; `heatmap = TRUE` through `plot_divide()` | medium: `cb_draw()` lays out its own margins |
| DA plots | `alpha`, effect and p columns differ by method, but `da_plot()` is shared | low |
| Forest and rank with many features | fewer rows per panel (`plot_rows_fit()`) | low |
| Heatmaps with keys | each panel its key, or one shared key with a joined colour range | medium |
| The 17 drawing paths that divide the device | `plot_divide()`, 12 files | medium: visual checks |
| Trees, circos | shrink poorly | low demand; last |

The alpha box plot of a Kruskal-Wallis test in five body sites was drawn
this way as a trial, on the unchanged code: title, strips, statistics
and brackets fit at 10 × 7.5 inches.


## Other outputs

- **History:** one step:
  `list(fn = 'split_analysis', args = list(fn = 'permanova', split_by =
  'Body Site', groups = 'diet', ...), split = list(n_levels, n_tested,
  p_adjust, adjust_over))`. `args$fn` is the method that ran, not the
  wrapper, as elsewhere. `mieco_begin()` records named arguments in `...`
  already; the `split` field is new.
- **`methods_text()`:** the inner method's own sentence, name and
  references (`methods_sentence()` of a step made from `args`), with a
  tail: "…, separately within each of 5 levels of Body Site (4 could be
  tested); p-values were adjusted by Holm's method over the levels". With
  `'level'`: "adjusted within each level". Where there are no p-values, the
  first half only.
- **R code** (atima's `page_code()`) writes from history, so the step is
  the one line `split_analysis(dm, "permanova", "Body Site", biom, groups =
  "diet")`.
- **Schema:**
  - the entry of `split_analysis`: `fn` a choice whose `choices` are
    `SPLIT_FNS`; its `...` has `to = 'fn'`. When `fn` is a wrapper, the wrapper's own `...`
    still leads to the method: `mieco_resolve()` must follow two steps
    where it follows one today (`da_sensitivity()`'s `via` is the
    precedent). This is the one real change to the resolver.
  - every splittable function's entry gets `split`:
    `list(columns = 2, adjust = 'pool' | 'own' | 'none')`; absent when it
    can't be split. That is how a UI knows.
  - `facet_by` and the panel arguments appear among the plot arguments of
    the kinds that take them; kind `split` lists the panel arguments and
    points to the inner kind for the rest.
  - `split_by`: type `columns`, class `categorical`, `max_n` 2, with rules
    that forbid the columns of `groups`, `given`, `strata`, `subjects`.
  - Whether each *level* has two groups can't be known from
    `mieco_data()`'s summary (one column at a time), so it isn't judged
    there: such a level becomes an `NA` row when it runs.
- **Performance.** A split does not multiply the time as feared, because each level has
  fewer samples. Timed on 600 samples × 300 features in 6 levels (one run,
  a busy 4-core machine), whole against split: `permanova` 0.11 / 0.03 s,
  `linda` 0.14 / 0.09, `da_wilcoxon` 0.09 / 0.11, `ancombc2` 0.15 / 0.31,
  `deseq2` 0.97 / 1.23, `maaslin3` 0.38 / 1.27, `random_forest` 12.7 / 6.0.
  Methods with a fixed cost per feature or per draw grow most (about 3
  times here). mieco sets no cap on levels; levels too small to
  test become `NA` rows.


## atima

**Where the control lives: on each page, not a role.** Roles are facts
about the study that quietly set defaults on every page. A split
changes the question of every page it touches and divides the samples, so
it should be on only where someone chose it. "Split by" is a control of
its own above the steps' boxes. (The project's columns already offer the
choices; a remembered last choice can come later.)

- **Request:** a field beside `steps`, `plot` and `preparation`:
  `split = list(by = "Body Site", adjust_over = "all", shared = FALSE)`.
  Left out when unset, so the cache, visit and Report keys of existing
  results don't change, and kept results still open.
- **Page registry:** `page(split = c('test', 'ord'))` names the steps that
  are rerun. The rest run once: on Ordination, Compare and Group tests the
  distances or diversity values are computed once and the later steps split. `check_page_request()`
  refuses a `split` on a page without one.
- **The worker:** one branch in `work_page_run()`: a split step calls
  `split_analysis(x, fn, split_by, data, ...)` instead of `fn(x, ...)`,
  inside the same `run_captured()` and `with_cache()`. Tables, Methods and
  code follow from the result.
- **The group role:** the column chosen as Groups (or as Block by, or a
  covariate) is not offered in Split by, and the reverse, with the reason. The subject
  role's column isn't offered. Columns with one level or more than 30 are
  shown disabled; 30 is atima's cap, given its 60-second limit on shared
  servers.
- **Adjustment** appears under Split by once it is set, on pages with p-values:
  "Adjust p-values: over all levels / within each level".
- **Ordination** has one more switch when split: "One ordination, shown in
  panels" (`shared`), which draws with `facet_by` and leaves the
  ordination step whole. The page's test is split either way.
- **Composition pages** (Stacked bars, Heat map, Ternary) have only
  `facet_by`; the same control, without the adjustment.
- **The interaction:** the results box says "These tests don't compare the
  levels with each other", with a button that opens the page with the
  model test and `~ group * site`.
- **The figure's height** follows the number of panels
  (`attr(x, 'split')$grid`); the browser knows the number of levels
  beforehand and uses the same rule. Figure descriptions
  (`plot-descriptions.R`) get a sentence for panels.
- **Guided workflows:** `split` in a step's `preset`, filled from an
  answer (`{ "answer": "split" }`), with an optional question in "Compare
  groups". A split step applies to every page of the workflow, so that its
  steps agree.
- **MCP:** `run_page` and `keep_result` take `split` within `request`;
  `describe_page` lists whether the page can be split, and by which
  columns. No new tool.
- **Report and downloads** need nothing: items store the request; the
  tables carry the split columns; the CSV has the `levels` table too.
- **Pages to leave unsplit at first:** those whose need is a design over
  the whole study (Longitudinal, Batch effects, Contaminants, Source
  tracking, Planning, Spatial).


## Phases

Each is mergeable alone. Sizes are estimates of lines of R with roxygen
(tests apart), and an effort score as in TODO.md (1 to 5).

| Phase | Scope | Size |
|:--|:--|:--|
| **1. Alpha and distance tests** | `split_analysis()` for `alpha_test()`, `dist_test()` and their methods; `SPLIT_FNS`; `sample_subset()`; both adjustment scopes; parts, `alpha_table()`, print, history, `methods_text()`, schema and resolver; `plot_panels()` with strips, shared axes and one legend; alpha plots, `null`, `bar`, the `dotchart`. One or two split columns, drawn in a wrapped grid | ~1,300; effort 3 |
| **2. Ordination and composition** | `facet_by` for ordination scatter and `plot_composition()`; split ordinations; the two-column grid | ~600; effort 2 |
| **3. Differential abundance** | the DA rows of `SPLIT_FNS` (families, `reject`, further tables of 24 methods), `da_table()`, the DA plots' panels; a features × levels heatmap of effects, marked where rejected, which reads better than panels above about six levels | ~700; effort 3 (the registry, not the plots) |
| **4. The rest** | `simper`, `cross_assoc`, `envfit`, `varpart*`, `mantel*`, `core_features`, networks, prediction; `facet_by` for the abundance heatmap and ternary plots; `plot_divide()` in 12 files; a split result as input, so that `envfit()` follows split ordinations and ANCOM-BC's post-hoc tests follow split fits | ~800; effort 3 |
| **atima A** (after 1) | control, request, registry, worker branch, needs, Report key, MCP, descriptions; Compare and Group tests | effort 3 |
| **atima B** (after 2 and 3) | Ordination with its switch, Composition, Differential abundance; workflows | effort 2 |
| **atima C** (after 4) | the other pages; `facet.by` of legacy projects in `legacy-convert.R` | effort 1 |

Phase 1 fixes the result's shape, so it settles everything the others
build on. Differential abundance comes third although its plots are easy, because its
adjustment needs 24 methods checked one by one. Phase 1 touches
`design.r`, `mieco.r`, `methods_text.r`, `mieco_schema.r`,
`mieco_resolve.r` and `schema_specs.r`, which every new method also
edits: expect merges there; most of the rest is in new files
(`split_analysis.r`, `plot_panels.r`).


## Tests

**cran:** `split_analysis()` of one alpha test and one distance test on
the smoke data: class, a row per level, finite values.

**build** (`tests/full/build/test-split_analysis.r`, `test-plot_panels.r`):

- a probe (then `regression.r`);
- **each level's fit is `identical()` to the plain call on that level's
  samples**, for a vector, a matrix, a dist, and dense and sparse tables on
  either margin, with columns, vectors and formulas as arguments;
- `p_adjusted` is `p.adjust()` over the stated family for both scopes, and
  `NA` rows don't count in it;
- every `SPLIT_FNS` row: with `adjust_over = 'level'`, the recomputed
  `p_adjusted` and `reject` equal the function's own;
- every result-returning export is in `SPLIT_FNS` or on its list of
  exceptions with a reason, so a new method can't be forgotten;
- a level with one group, one sample or a constant covariate: `NA` row and
  `reason`; all levels failing: the error; a bug's error passes through;
- one level; two columns with an empty combination; `NA` in `split_by`;
  names such as "Body Site"; a column named `group`; `split_by` equal to
  `strata`, `groups` or `given`; numeric `split_by`; a `permutations`
  matrix; the permutation warning;
- `methods_text()` for both scopes and with an untested level; parts;
  `mieco_check()` and `mieco_resolve()` through `fn` to a wrapper's method;
- panels: one page each (counted with one file per page), for alpha,
  tests, ordination, composition and volcano, with 1, 5 and 13 levels;
  shared ranges equal; `max_panels`; an untested level's panel.

**validation:**

- against rbiom's `stats_table(split.by = , test = 'wilcox')` and
  `test = 'kruskal'`, one metric (whole-table adjustment), and against
  `wilcox.test()` and
  `adonis2()` per subset with `p.adjust()` over all (fixtures from
  `data-raw/expected/split_analysis.r`; vegan output-only);
- `taxa_da(split.by = )`'s LinDA per subset against `adjust_over =
  'level'`, where the two implementations' settings agree ✱;
- the sweep of the survey above as a test: every probe's plots in a cell,
  one page, no ink outside it (a BMP read with `readBin()`, so no package
  is needed);
- `identical()` for `cpus` 1, 2 and 4;
- simulated nulls: the family-wise error of `'all'` with Holm over 5
  levels × 3 pairs.


## Decisions for the owner

(Whole-table adjustment as the default, and the scheduling, have been
asked already.)

1. **What "whole table" spans.** This plan reads it as every level
   together within mieco's existing families, so metrics and model
   covariates are still not pooled (rbiom pools metrics). Confirm.
2. **Differential abundance.** Should `'all'` be the default there too?
   rbiom's `taxa_da()`, limma and emmeans adjust within each subset, and
   pooled BH can loosen as well as tighten a level's results. The plan
   keeps one rule (`'all'`); the alternative is `'level'` for `da_test()`
   methods only.
3. **atima's Ordination page when split:** start with an ordination per
   level (recommended: rbiom's behaviour, hence presumably the old atima's
   ✱, and consistent with "Split by" everywhere else), or with one
   ordination shown in panels (what a ggplot2 user expects of a facet)?
   The other is one switch away.
4. **Names:** `split_analysis()`, `split_by`, `facet_by`, `adjust_over`.


## References

- Efron, B. (2008). Simultaneous inference: When should hypothesis testing
  problems be combined? *Annals of Applied Statistics*, 2(1), 197–223.
  doi:10.1214/07-AOAS141
- Gelman, A., & Stern, H. (2006). The difference between "significant" and
  "not significant" is not itself statistically significant. *The American
  Statistician*, 60(4), 328–331. ✱
- Nieuwenhuis, S., Forstmann, B. U., & Wagenmakers, E.-J. (2011). Erroneous
  analyses of interactions in neuroscience: a problem of significance.
  *Nature Neuroscience*, 14, 1105–1107. ✱
- Sun, L., Craiu, R. V., Paterson, A. D., & Bull, S. B. (2006). Stratified
  false discovery control for large-scale hypothesis testing with
  application to genome-wide association studies. *Genetic Epidemiology*,
  30, 519–530. (Volume and pages ✱)
- limma, `decideTests()` help page; emmeans, `summary.emmGrid()` help page
  (`cross.adjust`), both read 2026-12-22.

✱ on a reference: cited from memory; check before it goes into
`list_references()`.
