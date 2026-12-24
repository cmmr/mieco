# Splitting ("faceting"): `split =` on the functions that compute, panels in the plots

**Priority:** 138 (the owner's request, 2026-12-22: "Can we add support
for faceting in the new atima/mieco packages? … consider the best way to
incorporate a user's faceting variable into tables of the resultant
statistics and other outputs, particularly the adjustment of p-values").
**Tier:** mieco's own R code; no C, nothing ported. rbiom (MIT, the same
owner) was read for its behaviour. **Status:** decided 2026-12-23; see
"Phases" for what is built.
Read [README.md](README.md) first, then
[da_sensitivity.md](da_sensitivity.md) (it too reruns a method and stacks
the tables) and [pairwise_tests.md](pairwise_tests.md).

This plan was rewritten on 2026-12-23 to the owner's decisions. The first
version (2026-12-22) proposed an exported wrapper, `split_analysis()`, and
a `facet_by` argument on the plots; the owner rejected both. What it said
about rbiom, the adjustment, the panels and their survey still holds and is
kept below.

Claims marked ✱ were not verified.


## The owner's decisions (2026-12-23)

Purpose: "Before, I used it as a visualization feature, to enable a user to
visually skim a collection of related plots to identify different trends
among them. But since mieco plotting functions only use the data provided
them, any splitting will need to occur in the upstream computation
function."

1. **A bare `split`, on the function that computes.** "I don't think a
   wrapper approach is ideal. People are used to passing the name of the
   faceting/splitting variable to the function itself. Users are hesitant to
   use functions that take a function as input." And, on the name: "A bare
   'split'. It's a parameter, so I don't care if a base R function shares the
   name." So `split = "<column of data>"`, beside `groups` and `data`; values
   per sample wherever `groups` takes them. No wrapper and no
   function-as-argument in the public API. One split column in this work,
   with room for two.
2. **Ordination is computed per level** ("Ordination per level"): one
   ordination per level, on its own axes, whose direction and rotation are
   arbitrary within each level (the help says so).
3. **A plot that cannot show a split result stops with an error** ("Stop
   with an error") that names the plots of that result that can, and
   `split_level()` for one level. No silent unsplitting, and no silent
   "first level only". The requirement: "One data object can be plotted with
   different plotting functions. We need to ensure that if the data object is
   facetted/split, then the plotting functions it could go into should be able
   to handle it."
4. **P-values are adjusted across all levels** ("Across all levels") by
   default, within each family as mieco already defines them; within each
   level as an option. `p_value` is always kept. A level that can't be tested
   is an `NA` row with a `reason`, and doesn't count. The caption and
   `methods_text()` say what was split, into how many levels, and what the
   adjustment spans. Procedures that are not `p.adjust()` of a column stay per
   level; asking to pool them is an error that says so.
5. **`split` is not `strata`** (below). Both can be given together.
6. **Which plots:** "We may not need to support faceting/splitting on all
   plot types. See which plots it makes the most sense to do so." Shared axes
   are "not a hard and fast rule, but rather part of an overall weighting to
   determine suitability for displaying in faceted panels". The owner approved
   the tiers below.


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


## Shape

- **Opting in** is a line in the function; everything else is one internal
  helper, `split_run()` (`R/split.r`), and a row of its registry,
  `SPLIT_FNS`. It runs the function once per level, on that level's samples,
  and combines the results.
- **The result keeps its kind.** A split `alpha_kruskal()` result is an
  `alpha_kruskal`, `alpha_test` result (with a last kind, `split`): the same
  table for every level, one under the other, with the split column first and
  `reason` last. The same holds for each of its other tables (`pairwise`,
  `means`, ...).
- **Attributes:** `split` (what was split, its levels, the adjustment) and
  `fits` (each level's own result).
- **`split_level(x, level)`** returns a level's ordinary result: the one the
  same call on that level's samples gives.
- **History:** one step, with `split` among its arguments, and a field
  `split` (the number of levels, how many were tested, the adjustment),
  from which `methods_text()` writes.
- **`print()`** ends by naming the model that does test whether the effect
  differs between levels, in the user's columns, where the family has one.
- **Levels** run one after another, in the factor's order (else sorted);
  `cpus` works inside each, so thread pools are never nested. Every level
  gets the call's own `seed`: its numbers are then those of the same call on
  its samples alone, whatever the other levels are, and in whatever order.
- **Missing values** in the split column, or in any variable the call uses,
  leave the sample out, by the one rule ([mieco_missing]) with its one
  warning, before anything is split.
- **A level that fails** with an input error (one group only, too few
  samples, a constant covariate) is an `NA` row with a `reason`: what the
  level lacks, in words that name columns, not arguments, made from the
  message by `split_why()` (`R/split_reasons.r`; a new function's own
  messages about few samples, one group or no counts may need a line there). When every level fails, the error is raised, so that a mistyped
  argument is reported as usual. An error that isn't mieco's (`poly()` of too few values, a bug)
  is a `reason` too, and a warning, so that it is seen. Warnings
  and messages are given once each, naming the levels.


## `split` is not `strata`

| | `strata` (exists) | `split` (new) |
|:--|:--|:--|
| What runs | **one** test of all the samples, whose permutations or ranks stay within blocks | **a separate** analysis in each level |
| Answer | does the effect hold, given that blocks differ? | what is the effect in each level? |
| Typical column | subject, study, batch | body site, sex, time point |
| Output | one p-value | one per level, adjusted |

- The same column in `split` and in `strata`, `groups`, `given`, `subjects`
  or `formula` is an error; for `strata` its message gives this distinction.
- mieco's docs never call the levels of `split` strata.
- atima already labels `strata` "Block by"; the new control is "Split by".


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
| `maaslin2`, `maaslin3` | over levels × features × covariates, as MaAsLin adjusts; `maaslin3`'s abundance and prevalence p-values together (as MaAsLin 3 does in one table), its joint ones apart | | the function's own |
| `da_wilcoxon`, `da_ttest`, `dirmult_ttest`, `edger_exact`, `metagenomeseq`, `indicator_species` | over levels × features | | the function's own |
| `fastancom`, `lefse` | `reject` comes from W or the LDA score, so it stays each level's own; `p_adjusted` is pooled | | the function's own |
| `ancom` | no p-value per feature: `'own'`, as the next-to-last row | | the function's own |
| `cross_assoc` | over levels × features × variables | | the function's own |
| `simper` | per pair, over levels × taxa | | the function's own |
| `envfit` | per variable, over levels (it reports no adjustment alone) | | none |
| `mantel_correlogram` (progressive), `halla`, `titan`, ANCOM-BC's post-hoc tests | `'own'`: the procedure is not `p.adjust()` of a column; `split_adjust = 'all'` given by the user is an error that says so, and the default falls back to `'level'` with a note | | the function's own |
| ordinations, networks, `core_features`, `random_forest` and others without p-values | nothing to adjust | | |
| `mantel_correlogram`, `phylo_signal` with `progressive = FALSE` | over levels × classes | | over the classes |
| `distance_decay` | slopes: over levels × groups (it adjusts none alone) | comparisons: over levels × pairs | slopes: none; comparisons: the function's own |
| `stochasticity_ratio` | (no p-values) | comparisons: per index, over levels × pairs | the function's own |
| `coinertia`, `procrustes_test` | over levels | | none |

**DESeq2.** Independent filtering chooses its cut-off per level; the
filtered features (`p_adjusted` `NA`) stay `NA` and are left out of the
pooled family.
**`dirmult_ttest()`** also requires its interval to exclude 0, and
**`ancombc2()`** has `reject_robust`: both are made again from the pooled
`p_adjusted`, the first with the stored interval, the second with the
sensitivity analysis's p-values of each pseudocount pooled as well.
**`NA`** p-values never count in a family's size.

**Omnibus and post-hoc** tests are separate families, as they are without a split. The pairs are
not gated on the level's omnibus test (mieco doesn't gate them now).

**Permutation tests.** With Holm over m tests, the smallest adjusted
p-value possible is m / (permutations + 1): with the default 999 and more
than 50 tests (ten levels of four groups are 60 pairs), nothing can reach
0.05. The split helper says so in a warning that names the number of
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
  `~ groups * split`.
- The help page has a section on it, with a worked example.
- `methods_text()` does not mention it: it reports only what was run.

## Which plots

Weighed for each plot: comparable at a glance (shared scales help most;
free scales are fine when shape or separation is what is compared); how
much text each panel holds; one legend or key for the figure; whether the
plot already divides the page; and whether one combined figure reads
better. `SPLIT_PLOTS` (`R/plot_types.r`) holds the answer for every plot of
every kind: `panels`, `combined`, or `none` (the error of decision 3).

| Tier | Plots |
|:--|:--|
| **Panels** (one per level; one title, caption and legend for the figure; the level as each panel's title; at most 12, the caption saying how many were left out; a level that could not be analysed still gets its panel, with the reason as text) | box (alpha tests, dysbiosis score, first differences and distances, stochasticity ratios); ordination scatter with its contour and fitted-vector overlays (free axes); other scatters (alpha against a number, distance decay, cohesion, occurrence and neutral-model plots); `plot_composition()` bars; volcano and MA of every `da_test()` method; curves (rarefaction, accumulation, Hill extrapolation, GAM fits, core detection, power, volatility); correlograms; bars of groups or samples (dispersion by group, assembly processes, source proportions) |
| **Combined** (one figure with the levels inside it) | distance tests: a row per level with its statistic (R² for PERMANOVA) and p-value (`dotchart`, a plot that only split results have); the forest of an alpha test: levels as row groups; ROC and precision-recall: a curve per level; the abundance heatmap: column blocks per level (it already draws blocks by group) |
| **Later, with limits** (`none` until then; not in phases 1–4) | forest, rank, effect and dot charts of features; bars of features; ternary; histograms (but those of a distance test's permutations are panels, since phase 3) and model diagnostics |
| **Not supported** (`none`) | plots that divide the page themselves (signature, path and cv plots of the lasso models, DIABLO's plots, UpSet, PRC, dbMEM maps); heatmaps labelled on two sides (associations, distances, HAllA); networks, circos, trees, Venn diagrams |


## Which functions take `split`

Alpha tests, the dysbiosis score and first differences; ordination
functions; distance tests; the `da_test()` family; the curve-producing
functions; distance decay, the Mantel correlogram and phylogenetic signal;
the neutral model and core occupancy; stochasticity ratios and assembly
processes; source tracking; `plot_composition()`; `random_forest()` (for the
combined ROC and PR curves).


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

### The mechanism (as built, `R/plot_panels.r`)

A cell is made with **outer margins**, not `par(fig)`: `par(mfrow =
c(1, 1))`, then `par(omi = <what lies outside the cell>)`, then `par(new =
TRUE)`, then the kind's ordinary drawing function (`panel_cell()`).
`layout()` and `par(mfrow)` divide the area inside the outer margins, so a
plot that divides its figure can do so within a cell; with `par(fig)` they
would take the whole device back.

`plot_route()` hands a split result to `plot_split()`, which looks up the
plot's tier. `plot_panels()` draws the figure twice: a measuring pass on a
null device of the page's size (three rounds: each panel as it would be;
with every panel's categories; with the shared limits, for the margins), then
the page. What the panels share is drawn around them.

1. **The drawing functions hardly change.** The state of the panel being
   drawn is `PANEL$now`, which `plot_frame()` and `plot_do()` read: the title
   becomes the level's name; the caption, the axis titles and the legend are
   kept for the figure; the margins are the ones all panels share. A plot
   that uses neither function draws in a cell too, but with its own texts.
2. **Figure text, once:** the title is the plot's own with ", Split by <column>";
   captions are joined; the adjustment is explained when a panel shows a
   p-value (`panel_shows_p()`).
3. **Legend, once,** from the panel with the most entries. `panel_keys()` gives
   a drawing the groups of every panel, so a group has one colour everywhere.
4. **Shared axes:** numeric limits are the joined range of `par('usr')`,
   passed as `xlim` / `ylim`; a category axis keeps a place for the categories
   of every panel (`panel_places()`). Room above the data that is fixed in
   inches (brackets) is reported with `panel_above()`, and solved for in
   `panel_ylim()`. With a shared axis only the panels at its edge have tick
   labels, which gives the plots the space.
5. **Values adjusted over all levels:** `split_fit()` gives a level's fit with
   the combined result's `p_adjusted`, so brackets, letters, filled points and
   subtitles show those.
6. **A level that wasn't tested** gets its panel, with the reason as text and
   the shared axes. Unused cells stay empty.
7. **Combined figures** are drawn by `plot_combined_mieco_<kind>(x, type,
   .levels, .of, ...)`.

Arguments of the plots of split results:

| Argument | Default | Meaning |
|:--|:--|:--|
| `panels` | all | which levels to draw, by name or number |
| `max_panels` | 12 | the most drawn, the first in level order; the caption says how many were left out |
| `shared_axes` | per plot (`split_axes()`: `'both'`, but `'none'` for ordinations and `'y'` for power curves) | `'both'`, `'x'`, `'y'` or `'none'` |

Since phase 2:

- **What differs between the panels stays in them.** An axis title that is not
  the same in every panel (`PCoA1 (35.3%)`) is each panel's own, and the
  margins are measured with it.
- **Each panel its own arguments** (`split_args_mieco_<kind>()`). A drawing
  function that takes something for every sample (`groups`, `data`, `col`) or
  for every level (`arrows`) can't be given the same by every panel. This hook
  returns `args` (what all take), `each` (by level, its own) and `skip` (by
  level, why this plot can't draw it: a panel with that text).
- **`add = TRUE`** (`panel_add()`): `plot_panels()` leaves in `PANEL$last` where
  its panels are and their coordinates, and the plot of a split result with
  `add = TRUE` draws over them, level by level. It checks that they are still
  the last thing drawn on the device (its size and `par('usr')`).
- **A function that draws without making a result** calls
  `plot_split_panels(info, draw, args, share)` itself, with an `info` like
  `split_info()`'s (`plot_composition()`).
- **The legend** goes on the side asked for even if a cell alone had no room
  for it there, and the measuring pass leaves it its room.

- **Grid** (`panel_grid()`): the rows and columns that give the largest
  panels on this page, a little wider than high, filled by rows. (Two split
  columns, later: the first across, the second down, as rbiom.)
- **One level:** drawn as the plain plot, its title ending in the column and
  level.
- **Small pages:** as many panels as fit at 1.4 × 1.3 inches (`PANEL_MIN`),
  the caption saying so; type shrinks with the cell, to 0.65.

**`plot_divide()` is not built.** No plot of phases 1 to 4 divides the page
(`plot_composition(heatmap = TRUE)`, which does, is an error with `split`). A plot
that does (`layout()`, `par(mfrow)`, `par(oma)`) needs `plot_divide(mat, widths,
heights, oma = )` in their place: inside a cell it adds its `oma` to the
cell's and sets `par(mfg = c(1, 1))`, so that the first sub-figure doesn't
start a page. In the trial the `mfg` half alone fixed 6 of the 14 above; the
other 8 set `oma` themselves. `par('din')` in `zero_pattern`,
`feature_volatility` and `plot_legend_outer_draw()` becomes the cell's size.
Of the plots with a tier of `panels`, `neutral_model()`'s with `groups` would
need it: in a split figure they draw one group (`group`), and without it stop
with an error that says so (decision 48). `plot_composition(heatmap = TRUE)`
stays an error. The others that divide the page have the tier `none`:
`coda_lasso()`, `coda_lasso_pairwise()`, `elastic_net()` (`signature`),
`feature_volatility()`, the network comparisons, `diablo()`, `shared_features()`
(`upset`), `zero_pattern()`, `dbmem()` (`map`).

### Work and risk by plot family

| Family | Work | Risk |
|:--|:--|:--|
| Alpha box, scatter, curve, forest | done in phase 1 | |
| Distance tests | done in phase 3: the `dotchart`; places and exact limits for `bar`, no label over the line for `null` | |
| Ordination scatter, envfit, contours | done in phase 2 | |
| Composition | done in phase 2, without `heatmap = TRUE` | |
| DA volcano, MA | done in phase 3 | |
| Forest and rank with many features | fewer rows per panel (`plot_rows_fit()`) | low |
| Heatmaps with keys | each panel its key, or one shared key with a joined colour range | medium |
| The 17 drawing paths that divide the device | `plot_divide()`, 12 files | medium: visual checks |
| Trees, circos | shrink poorly | low demand; last |


## How to add `split` to a family

1. **Arguments.** `split = NULL, split_adjust = c('all', 'level')` just before
   `cpus` (or last), and as the first line after `mieco_begin()`:

   ```r
   if (split_given(split, split_adjust)) return (split_run(environment()))
   ```

   (One whose decisions can't be pooled, `own` in `SPLIT_FNS`, needs a rule in
   `FN_RULES` that forbids `split_adjust = 'all'`, as `ancom()`'s; and a kind with
   a `split_merge_mieco_<kind>()`, its condition in `SPLIT_ONE_FIGURE`.)

   A function without p-values takes `split` only: `if (!is.null(split))
   return (split_run(environment()))`. If the function refuses `p_adjust`
   without `pairwise = TRUE`, leave it so: `split_run()` keeps `p_adjust` for
   the levels and passes it on only with `pairwise = TRUE`. A function
   without `p_adjust` gets one, refused without `split` (`alpha_cor()`).
2. **A row of `SPLIT_FNS`** (`R/split.r`, whose comment explains the fields):
   `input` and `vars` as the function gives them to `na_rule()`; `tables`, the
   parts with p-values and the columns that tell their families apart (the
   adjustment table above); `unit`; `keep`, the attributes that are settings;
   `draws` for a permutation or bootstrap test; `model`, whose interaction
   compares the levels.
3. **The wrapper:** `split = NULL` after `formula`, added to the method's
   arguments when it isn't `NULL` (`alpha_test()`).
4. **Parts:** `as.data.frame(x, part = )` must give every table of the plain
   result (`RESULT_PARTS`, `as_data_frame_mieco_<kind>()`): they are what is
   stacked. The combined result keeps the tables as attributes.
5. **Printing:** `print_split_result()` prints the header
   (`print_split_label()`), the table without empty `reason`s
   (`print_split_tables()`), the further tables with p-values and the notes
   (`print_split_notes()`). A data frame kind whose `print` method ends in
   `print_table_result()` gets it; a kind that is a list calls it
   (`print_split_test()`). A new part with p-values needs its heading in
   `SPLIT_PART_NAMES`.
6. **Plots:** check the kind's row of `SPLIT_PLOTS`; a kind that a function
   in `SPLIT_FNS` returns is shown by the schema from then on. Look at each
   plot in 5 and 12 panels. Pass category axes through `panel_places()`, legend
   groups through `panel_keys()`, p-values through `panel_shows_p()`. A
   `combined` plot needs `plot_combined_mieco_<kind>()`.
   Arguments that hold something for every sample or level (`groups`, a
   coefficient), and levels with nothing to draw, go through
   `split_args_mieco_<kind>(x, levels, args)`: a list of `args` (every
   panel's), `each` (by level, its own) and `skip`. A function that draws
   without making a result uses `plot_split_panels()`. What is under a shared x
   axis but is the panel's own is said with `panel_see('names', TRUE)`.
7. **Schema:** nothing for `split` itself (`schema_split()` reads the
   registry) but what a level must hold, which `mieco_resolve()` says before the
   run: the fewest samples in `SPLIT_LEAST` where not 2, and `SPLIT_ONE_GROUP`
   where one group will do (`R/split.r`; the validation tier's
   `test-schema_needs.r` compares them with the runs); rules on the number of groups get `when_null('split')`, and
   `p_adjust`'s `when` becomes `PAIRWISE_OR_SPLIT`.
8. **Docs:** `@param split, split_adjust` and `@inheritSection mieco_split
   Splitting`; name the function in `?mieco_split`. The section is worded for
   the alpha tests' metrics; widen it.
9. **Tests:** a call in `SPLIT_PROBES`; the family in the loops of
   `test-split.r` (both tiers) and `test-plot_panels.r`, or files of its own
   (`test-split_ord.r`, `test-split_composition.r`).

More cases, from phase 2:

- **A function without p-values** has no `tables` in its row (`split_ord()`), and
  takes `split` alone. `split$adjust` and `split$p_adjust` are then `NULL`, and a
  level without a result is "No result", not "Not tested"
  (`split_untested()`).
- **A function that didn't take `data`** gains it, for `split`, before `split`;
  its schema `when` is `when_set('split')`.
- **A function of a result** (`envfit()` of an ordination) has no `split`: it
  follows its input's. Its row has `follows = TRUE`, and its first line is
  `if (split_follows(ord, missing(p_adjust), split_adjust)) return
  (split_run(environment()))`. `split_follow()` puts the levels' own results in
  place of the input and matches the other arguments to the samples, which
  `split$samples` keeps in their order. Every other function that is given a
  split result stops (`stop_split_input()`, from `mieco_begin()`), unless
  `SPLIT_READERS` names it: a function that reads a split result
  (`da_table()`) goes there.
- **`dm ~ terms`** is taken apart by `split_run()` (`split_lhs()`). The line that
  calls it comes after the lines that sort out `groups` and `formula`.

From phase 3, what a row of `SPLIT_FNS` can say for a family that isn't like
the alpha tests (its comment has the details):

| What | How |
|:--|:--|
| Results that are lists (tests) | `main = 'test'`, `unit = NULL`. The combined table is `as.data.frame()`'s, `more` adds columns (an effect size), `keep` reads fields (renamed by its names: `c(correlation = 'method')`), and `split_untestable()` makes a level whose statistic is undefined an untested one, its warning the `reason` |
| One family for the whole table | `character(0)` in `tables`; a function of the table for families that the call decides (`da_lm()`'s `at`) |
| Several adjusted columns, `reject` | `columns`: `c(<p>, <adjusted>, <reject>)` per part; `DA_REJECTS_BELOW` for `<` |
| Decisions that need more than the adjusted p-value | `decide`, a function in `R/split_da.r` |
| A level that ran but shows nothing | `refuse`, a function that says why (`split_no_axes()`) |
| A procedure that can't be pooled | `own`, why: the default is `'level'`, `'all'` an error |
| Count tables of a differential abundance method | `absent = TRUE` (for these alone: an ordination keeps such features, as zeros): features that are 0 throughout a level are left out of it (`split_drop_features()`) and have rows with a `reason` (`split_da_rows()`); a `taxonomy` follows them; `margin` is the table's as read |
| Permutation tests | `draws = c('permutations', 'permutations')`: the floor is 1 / (B + 1), and tests that used none don't warn; a matrix of permutations is refused (`split_check()`). `repeats`, where one test fills several rows |
| A result with parts | an entry in `RESULT_PARTS`: the parts are found by it |

From phase 4:

| What | How |
|:--|:--|
| A function without p-values | `split_plain(vars, main, keep, ...)`; name its table (`main`), and the further tables that `print()` shows (`show`) |
| A result that is a list or a matrix | nothing: it needs `as.data.frame(x, part = )` for each of its tables, the first of which is `main`. `makes` names a function that builds the main table where none of its tables has a row per level (`coinertia()`'s RV test) |
| `x` may be a column of `data` | `input = split_x_input`: the rows of `data` are then the samples. `table_x` when it may be a table with a `margin` |
| A missing value that means something (`sources`), or that the function refuses itself | `na_ok` |
| An argument for all the samples at once (`pairs`) | `whole`: an error with `split` |
| `data` that the function refuses without another argument | `alone`: not passed on |
| A level with nothing in its table, and only a warning | `empty = TRUE`: untested, for that reason |
| A procedure that can be pooled in some calls only | `own` as a function of the call |
| Levels with one bar, box or curve each | `split_merge_mieco_<kind>(x, type)`: NULL when they have several groups, else a function of the levels' names that gives a plain result with the levels as its groups; the kind's own plot draws it, once (`plot_split_merged()`) |
| What a drawing says that is only one panel's (its number of samples, counts in a legend's labels) | leave it out when `panel_is_one()` |
| A number that every panel computes and that must agree (where 0 goes on a logarithmic axis) | `panel_least()` |
| `groups` for all the samples, given at plotting time | `split_args_mieco_<kind>()` with `split_group_args()` |

`tests/full/build/test-split_contract.r` fails for an export that neither takes
`split` nor stops at a split result, for a plot without a tier, for a field of
`SPLIT_FNS` it doesn't know (a field whose name begins another's is found by `$`
in its place: `spec$row` finds `rows`), and when the help's table is not the
registries' (run roxygen).

A plot that only split results have is a row of `SPLIT_PLOTS` that
`MIECO_PLOTS` lacks (`split_own_plots()`): it is the default, and the
schema marks it `split_only`.

What `split_run()` doesn't do yet:

- **Functions with `...`** (their arguments must join `given`).
- **"auto" settings** are said and recorded per level (`say_auto()` treats each
  level as a call of its own); two levels that choose differently give two
  lines.


## atima

(Phase 5.) A "Split by" control on each page, shown only where the schema
says that the function (`mieco_schema(fn)$split`) and the plot
(`mieco_schema(plot_fn)$kinds$<kind>$split`) support it. It is a control of
the page, not a role: roles are facts about the study that quietly set
defaults on every page, and a split changes the question of the page it is
on. The adjustment ("over all levels / within each level") appears under it
once it is set, on pages with p-values. The request, cache and Report keys of
existing results don't change while it is unset. The interaction sentence of
`print()` goes beside the results. The column chosen as Groups, Block by or a
covariate is not offered in Split by, and the reverse; columns with one level
or more than 30 are shown disabled.


## Phases

1. **Core** (done 2026-12-23): this plan; the shared helper; the panel layout
   (`R/plot_panels.r`); the panels / combined / error rule for every plot
   type, driven by the registry; `split_level()`; schema fields;
   `methods_text()`, `print()`, `as.data.frame()`; and the alpha tests, with
   box and scatter panels and the combined forest. Usable by itself.
2. **Ordination per level,** and `plot_composition()` (done 2026-12-23):
   `dist_ord()`, `count_ord()` and all 25 of their methods; `envfit()`,
   `ord_surface()` and `ord_biplot()` of a split ordination; panels of the
   scatter, envfit and contour plots, also with `add = TRUE`; bars of
   `plot_composition()`.
3. **Distance tests** (the combined chart) and `da_test()` (volcano, MA). Done
   2026-12-23.
4. **The rest** (done 2026-12-23): curves, correlograms, ecology scatters, group
   bars, source tracking; `dysbiosis_score()` and `first_differences()`;
   `coinertia()` and `procrustes_test()`; `random_forest()`; `plot_abundance()`;
   and the contract enforced for every export.
5. **atima:** the "Split by" control.


## Tests

**cran:** one split alpha test on the smoke data.

**build:** the contract (table shape, the split column first, reason rows,
the adjustment for both scopes checked against `p.adjust()` on the stacked
table, `split_level()` identical to the direct call on that level's samples,
history, methods text, print, seeds independent of the other levels, the
same for any `cpus`, the error for an unsupported plot, an unsplit result
unchanged); every plot of the phase in panels (one page, no ink outside a
panel's cell, shared ranges); every (kind, plot) in `SPLIT_PLOTS`.

**validation:** sweeps (many levels, empty and one-sample levels, two-group
levels, every alpha test × plot); against rbiom's `stats_table(split.by =)`
where both adjust over the whole table ✱; simulated nulls: the family-wise
error of `'all'` with Holm.


## Decisions made while implementing

Phase 1, 2026-12-23.

1. **`split_adjust`**, not the first plan's `adjust_over`: it sorts beside
   `split`, and says what it needs.
2. **The last kind is `split`**, so that `is_mieco(x, 'split')` works and a
   program that passes a result's kinds to `mieco_check()` says that it is
   split. Dispatch goes by the first kind that has a method, as before.
3. **One seed for every level,** the call's own, instead of a stream derived
   per level: only so is `split_level()` identical to the call on that
   level's samples, which is also what makes a level's numbers independent of
   the others. Levels with the same number of samples then share their
   resampling pattern, which Holm allows (any dependence).
4. **Levels one after another,** threads inside each: `run_parallel()`'s pool
   is never nested, and results don't depend on `cpus`.
5. **Missing values** in the split column leave the sample out, with the
   usual one warning (`mieco_na_dropped`). A level whose samples all go this
   way stays in the result, untested, with that reason. A factor's `NA` level
   (`addNA()`) is a level, as it is a group.
6. **Numbers can be split by** (days, doses), as they can be `groups`; the
   first plan made them an error. What is refused is a `split` with more than
   one level per two samples, whatever its type.
7. **Any error of one level is that level's `reason`,** not only mieco's: a
   formula's `poly()` fails in a level with too few values. Those that aren't
   mieco's are warnings too, so that a bug is seen.
8. **Every table has the `NA` rows and `reason`,** the pairs too; one row per
   metric.
9. **`p_adjusted` is in every table with p-values,** for both scopes. With
   `split_adjust = 'level'`, where the function adjusts nothing itself (one
   test per level and metric; the model's means), it equals `p_value`.
10. **Subtitles show adjusted p-values** in the panels, as the brackets do; the
    caption says so.
11. **The two-group forest** (every level compares the same pair) has a row per
    level and names the pair on the axis.
12. **`dysbiosis_score()` and `first_differences()` are in phase 4.** They
    compute one value per sample (or pair), not a test: their values can be
    given to the alpha tests with `split` now, and what splitting them changes
    (the controls of each level; subjects sampled in one level only) belongs
    with the other functions of that shape. `backward_select()` and
    `alpha_power()` don't take `split`.
13. **`alpha_gam()`'s curves** are drawn in panels already, being its default
    plot.
14. **Parts for plain results:** `alpha_kruskal()`, `alpha_lm()` and
    `alpha_gam()` results have their tables as parts, named as their
    attributes; the first is `tests`, as `alpha_clme()`'s.
15. **`plot_box(sub = )`** and the like never worked for the alpha tests: `sub`
    matched an argument of the drawing function and shifted the rest. Fixed.

Phase 2, 2026-12-23.

16. **`split` on the 25 methods of `dist_ord()` and `count_ord()`.** Left out:
   `rpca_joint()` and `ctf()`, whose inputs are not one table of independent
   samples (several tables with test samples held out; subjects by states, of
   which a level may hold only some states); `coinertia()`, `procrustes()` and
   `procrustes_test()`, which compare two configurations of the same samples:
   what they give per level is a statistic and a p-value, a row of a combined
   chart, as `mantel()`'s, not a picture. They can follow phase 3's tests.
17. **A result is a table of scores,** a data frame, as every split result, not
   a matrix with every level's rows: their axes are not the same axes. The
   functions that read an ordination stop with an error that names
   `split_level()`, or follow the split.
18. **Following, rather than splitting again:** `envfit(ord, meta)` of a split
   ordination is split by the same column. Asking for `split` again would let
   the two disagree. The split column itself, constant in each level, is left
   out of the variables.
19. **`p_adjust` and `split_adjust` of `envfit()` and `ord_surface()`:** each
   variable's tests over the levels. A factor's rows (one per level of the
   factor) are one test.
20. **Features that no sample of a level has stay in its table, as zeros,** as
   the direct call on those samples has them. All the methods take them but
   `lda()`, for which a constant feature makes the covariance singular: its
   levels then have that as their reason. (The differential abundance methods
   drop them: there each feature is a test.)
21. **A level of one sample has no result** in any method, though some
   (`tsne()`, `umap()`) place a single point. A level of two has one axis: it
   is in the tables, and its panel of a two-axis figure says so.
22. **The part `fit`,** for plain results too: the numbers that say how good an
   ordination is had no table, and comparing them between levels is one of the
   uses of a split.
23. **Not in panels:** `rank` (a name per feature in every panel, of loadings on
   axes that differ between levels), and `curve`, which only `rpca_joint()` and
   `ctf()` have.
24. **Loadings in a panel:** 3 to 10 names by the panel's size, where a plot of
   its own has 10.
25. **`plot_composition()`** chooses features and colours from every level's
    samples, and orders the samples by one ordering of all of them (the first
    axis of one PCoA), so that the panels read the same way. Whether the
    samples' names are drawn is decided for all the panels, by the fullest.
    `split` with `heatmap = TRUE` is an error: the heatmap would need
    `plot_divide()`, and its rows' names again in every panel. The value
    gains `level` and `split`; `x` is within each panel.
26. **`split$fn` and `split$samples`** are new fields of every split result:
    the function whose row of `SPLIT_FNS` applies, and each sample's level in
    the input's order, for arguments given by position at plotting time.
27. **A bug of phase 1:** arguments given by position alone to the plot of a
    split result were dropped (`plot_box(res, 'observed')`).

Phase 3, 2026-12-23.

28. **Which distance tests:** those of `dist_test()`. `mantel_correlogram()` and
    `phylo_signal()` are in phase 4 with their correlogram panels: their
    progressive adjustment stays per level. `mantel_regression()` and
    `distance_decay()` aren't tests of one variable, and aren't in
    `DIST_TESTS`.
29. **The chart shows an effect size, not the statistic,** where the statistic
    can't be compared between levels: R² for the pseudo-F, MRPP's A for delta.
    PERMDISP has none (F is shown), and MiRKAT's Q has no scale, so its row
    shows -log10 of the p-value. Behind each dot is the range of 95% of the
    permutations: R² is larger by chance in small levels, and without it the
    chart would invite the wrong comparison.
30. **Permutation histograms are panels.** They were in the "later" tier with
    other histograms; by the plan's weights they do well (one short axis, no
    legend, one number of text), and drawing them needed no more than leaving
    out the label over the line. They share the x axis only: the bins' widths
    differ, so the counts can't be compared.
31. **A distance test whose statistic is undefined in a level** (one group,
    which `mrpp()` and `permdisp()` only warn of) is an untested level, with the
    warning as its reason, not a warning.
32. **Absent features are left out of a level** before the method sees its table,
    for every method, not by each method's rules: those that replace zeros
    give such a feature a p-value (0.7 for ANCOM-BC in a trial of 24 samples),
    which only reflects depth and would count in the pooled family. So
    `split_level()` is the call on the level's samples and the features they
    have. Their rows come after the level's own. An untested level has a row
    for every feature and coefficient of the others, so that the table is
    rectangular.
33. **Coefficients that differ between levels** (a level without the reference
    group) are kept, under the same name, with a warning that says which level
    compares with what. Dropping them, or making them NA, would hide a valid
    result of that level.
34. **`maaslin3()`'s two columns of p-values are one family,** as MaAsLin 3's own
    adjustment is; the first plan had them apart. The rule "the function's own
    family, extended over the levels" wins.
35. **`ancom()`** has no adjusted p-values to pool, so the default falls back to
    `'level'`, which `print()` says, and `'all'` given by the user is an error.
    `fastancom()` and `lefse()` have a `p_adjusted` that doesn't decide: it is
    pooled, and `print()` says that `reject` isn't made from it.
36. **Volcano and MA panels** name 3 features each, the most significant that
    have room, within the panel; the coefficient is the first of the term of
    interest that most levels have, and the panel of a level without it says
    so. What is compared is the figure's subtitle, said once
    (`panel_about()`).
37. **The interaction line** names the method itself where it is a model
    (`linda(counts, ~ diet * site, data)`), else `da_lm()`. The distance
    tests' has `by = "margin"`, which tests the interaction alone, and keeps
    `strata` or `plots`.


The merge of phases 2 and 3, 2026-12-23.

38. **One rule for a function given a split result:** `mieco_begin()` stops it
    with `stop_split_input()` unless `SPLIT_READERS` names it; a function that
    doesn't begin with `mieco_begin()` calls `stop_split_input()` itself
    (`rank_source()`).
39. **Zeros of a level:** kept in ordinations (decision 20), left out of
    differential abundance (decision 32). The field `absent` decides, not the
    input's name.
40. **The names of `plot_composition()`'s groups** are written alike in every
    panel (level, wrapped or turned), as the narrowest place of each needs.
    With `shared_axes = 'both'` or `'x'` every panel still has what is under
    its bars: the samples are the panel's own.


Phase 4, 2026-12-23.

41. **What takes `split` now, and what shows it,** is the table of `?mieco_split`,
    made from the registries (`split_help_md()`) when the help is. The weighing,
    where it wasn't settled above:
    - `core_features()`: its **detection** heatmap is `none`, though "core
      detection" is in the approved tier: it names up to 30 features at the
      side of every panel, different ones in each, and has a colour key
      and tick labels on a second side, like the other heatmaps that are not
      supported. The **curve** (the core's size against prevalence) is the
      panel plot. Without `groups` it draws several detection limits, which
      are each level's own (their grid ends at its largest abundance) and so can't
      have one legend: then the figure is one plot with a curve per level, at
      `detection`.
    - `random_forest()`: **predictions against observations** (`scatter`) are
      panels: one square plot with a diagonal and shared axes. Without them the
      split of a regression forest had no plot.
    - `beta_partition()`'s scatter: panels. `beta_partition_multi()`: a bar per
      level in one figure; its densities of draws become their means, which are
      what compares levels of different sizes.
    - `procrustes_test()`, `coinertia()`: the distance tests' chart (r, RV: both
      are larger by chance in small levels, which the grey range shows), and
      their scatter in panels with free axes.
    - `permanova_power()`, `alpha_power()`: panels. (Decision 12 left
      `alpha_power()` out; a pilot per body site is a plain use of it.)
42. **Left out:** `feature_volatility()` (its figure divides the page, and its
    fitted forest is what `random_forest()` splits); `niche_breadth()` and
    `niche_breadth_test()`, `titan()`, `bioenv()`, `coda_lasso()` and
    `elastic_net()` (not in the approved scope; they have tiers already where
    their plots would suit); `species_pool()`, `core_abundance()`,
    `hill_standardize()` (their `groups` already give a row, or a value per
    sample, for each group on its own); `rpca_joint()`, `ctf()` (decision 16);
    the networks; `backward_select()`, which is a search, not a test.
43. **`dysbiosis_score(split = )` takes the controls of each level.** The other
    reading, one set of controls with the scores shown by level, needs no
    `split`: it is the plain score with `split` in the test of the scores. The
    help has a section on the difference. The result is a table, not the vector
    of the plain call, so a test takes its columns.
44. **`first_differences()`, `first_distances()`:** a subject sampled at several
    sites at each time is an error without `split` (replicates), and is what
    `split` is for here.
45. **Sources and sinks** are paired within the level, as FEAST's
    `different_sources_flag`. A source that serves every level has no value in the
    split column and would be left out; repeat its rows in each level.
46. **One figure in place of panels with one bar.** `stochasticity_ratio()`,
    `assembly_processes()`, `icamp()` and `core_features()` without `groups` have
    one bar (box, strip, curve) per level, and a page of panels holding one bar
    each compares nothing. Their split figure is the plain plot with the levels
    as its groups. The registry still says `panels` (with `groups`, or an
    explicit `shared_axes`, they are), and `panels` and `max_panels` work.
47. **`split_adjust` of correlograms:** with `progressive = TRUE`, the default,
    `'all'` is an error; with `FALSE` the adjustment is `p.adjust()` of a column
    and is pooled like the others. Sidak's method, which only correlograms take,
    is pooled too.
48. **`neutral_model()` with `groups` and `split`** draws one group per panel,
    named by `group`: the plot of several groups divides the page, and
    `plot_divide()` for this one case isn't worth its risk.
49. **`plot_abundance(split = )` and `groups`** are the same blocks. `split` alone
    is the figure of `groups` without its coloured bar (each block's name is
    under it), leaves out samples without a value, as `split` does everywhere
    (`groups` draws them as a block "NA"), and takes `panels` and `max_panels`.
    With both, `groups` orders and colours the samples within the blocks. The
    features and the order of the samples are chosen once, as in
    `plot_composition()` (decision 25).
50. **ROC and precision-recall of several classes** have one curve per level: the
    average that has a curve (macro for ROC, micro for precision-recall), as the
    caption says.
51. **Given to a model that needs them whole:** `procrustes()` and `coinertia()` of
    an ordination of all the samples use the level's rows of it. The help asks
    for distances, which are ordinated within the level. Split ordinations
    aren't followed: two would have to agree on the split.
52. **A small page** loses the panels' subtitles before it loses panels, and ends
    with an ordinary plot of the first level; before, R stopped with "figure
    margins too large".
53. **A coefficient's name** in a volcano or MA plot's subtitle is
    `term_label()`'s, with the model's levels: "diet = fibre", in panels and in
    plain plots, which showed "dietfibre" too.
54. **`mieco_schema()`'s `takes_split`** says which functions take a split result
    as input. Its name doesn't begin with `split`, for `entry$split` would then
    find it in an entry that has no `split`.

Fixes, 2026-12-24.

55. **Which columns `envfit()` fits by default** is judged within each level, as
    all that a level's own call would do: a subject's name that repeats over
    the levels, but not in them, is left out of each. The message names the
    levels.
56. **One figure in place of panels (decision 46) is without `groups` only.** With
    `groups` the figure is panels even where every level has one group (diets
    of cages): each bar is then in its group's place, under the group's name.
    `SPLIT_ONE_FIGURE` says so, and a test compares it with the figures.
57. **Before the run,** `split_outlook()` says from the data's summary which levels
    will have no result, in `split_why()`'s words: a note, and a problem when
    it is every level. It claims only what is sure (too few samples for the
    function whatever its other arguments, one group in the whole level); a
    level can still fail for another reason.


## References

- Efron, B. (2008). Simultaneous inference: When should hypothesis testing
  problems be combined? *Annals of Applied Statistics*, 2(1), 197–223.
  doi:10.1214/07-AOAS141
- Gelman, A., & Stern, H. (2006). The difference between "significant" and
  "not significant" is not itself statistically significant. *The American
  Statistician*, 60(4), 328–331. doi:10.1198/000313006X152649
- Nieuwenhuis, S., Forstmann, B. U., & Wagenmakers, E.-J. (2011). Erroneous
  analyses of interactions in neuroscience: a problem of significance.
  *Nature Neuroscience*, 14(9), 1105–1107. doi:10.1038/nn.2886
- Sun, L., Craiu, R. V., Paterson, A. D., & Bull, S. B. (2006). Stratified
  false discovery control for large-scale hypothesis testing with
  application to genome-wide association studies. *Genetic Epidemiology*,
  30, 519–530. (Volume and pages ✱)
- limma, `decideTests()` help page; emmeans, `summary.emmGrid()` help page
  (`cross.adjust`), both read 2026-12-22.

✱ on a reference: cited from memory; check before it goes into
`list_references()`.
