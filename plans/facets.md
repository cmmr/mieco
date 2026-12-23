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
  samples, a constant covariate) is an `NA` row with the message as its
  `reason`. When every level fails, the error is raised, so that a mistyped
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
| `maaslin2`, `maaslin3` | over levels × features × covariates, as MaAsLin adjusts; each of `maaslin3`'s p-value columns apart | | the function's own |
| `da_wilcoxon`, `da_ttest`, `dirmult_ttest`, `edger_exact`, `metagenomeseq`, `indicator_species` | over levels × features | | the function's own |
| `ancom`, `fastancom`, `lefse` | `reject` comes from W or the LDA score, so it stays each level's own; `p_adjusted`, where there is one, is pooled | | the function's own |
| `cross_assoc` | over levels × features × variables | | the function's own |
| `simper` | per pair, over levels × taxa | | the function's own |
| `envfit` | per variable, over levels (it reports no adjustment alone) | | none |
| `mantel_correlogram` (progressive), `halla`, `titan`, ANCOM-BC's post-hoc tests | `'own'`: the procedure is not `p.adjust()` of a column; `split_adjust = 'all'` given by the user is an error that says so, and the default falls back to `'level'` with a note | | the function's own |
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
| **Combined** (one figure with the levels inside it) | distance tests: a row per level with its statistic (R² for PERMANOVA) and p-value; the forest of an alpha test: levels as row groups; ROC and precision-recall: a curve per level; the abundance heatmap: column blocks per level (it already draws blocks by group) |
| **Later, with limits** (`none` until then; not in phases 1–4) | forest, rank, effect and dot charts of features; bars of features; ternary; histograms and model diagnostics |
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

Arguments of the plots of split results:

| Argument | Default | Meaning |
|:--|:--|:--|
| `panels` | all | which levels to draw, by name or number |
| `max_panels` | 12 | the most drawn, the first in level order; the caption says how many were left out |
| `shared_axes` | per plot | `'both'`, `'x'`, `'y'` or `'none'` |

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
| Ordination scatter | subset the drawn rows and row-wise attributes (`weights`, `target`, `test`); colours from all groups | medium: many overlays |
| Composition | selection and colours before the panels, one legend; `heatmap = TRUE` through `plot_divide()` | medium: `cb_draw()` lays out its own margins |
| DA plots | `alpha`, effect and p columns differ by method, but `da_plot()` is shared | low |
| Forest and rank with many features | fewer rows per panel (`plot_rows_fit()`) | low |
| Heatmaps with keys | each panel its key, or one shared key with a joined colour range | medium |
| The 17 drawing paths that divide the device | `plot_divide()`, 12 files | medium: visual checks |
| Trees, circos | shrink poorly | low demand; last |

The alpha box plot of a Kruskal-Wallis test in five body sites was drawn
this way as a trial, on the unchanged code: title, strips, statistics
and brackets fit at 10 × 7.5 inches.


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

1. **Core:** this plan; the shared helper; the panel layout
   (`R/plot_panels.r`); the panels / combined / error rule for every plot
   type, driven by the registry; `split_level()`; schema fields;
   `methods_text()`, `print()`, `as.data.frame()`; and the alpha tests, with
   box and scatter panels and the combined forest. Usable by itself.
2. **Ordination per level,** and `plot_composition()`.
3. **Distance tests** (the combined chart) and `da_test()` (volcano, MA).
4. **The rest:** curves, correlograms, ecology scatters, group bars, source
   tracking; `dysbiosis_score()` and `first_differences()`.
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
