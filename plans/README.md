# Plans for new mieco methods

Each file in this folder is a brief for one new method, or a small set of
related methods, written so that a fresh Claude session can implement it
without the conversation that produced it. Start with:

1. **[TODO.md](TODO.md)**: what to build next, in priority order.
2. **This file**: the rules every method follows.
3. **The method's own plan**, linked from TODO.md.

[new_methods.md](new_methods.md) is the original survey and
decision record, kept for reference. [compositional.md](compositional.md)
is the same for the compositional-data methods (zeros, log ratios,
proportionality, differential abundance, QMP and the gemelli ports). The per-method plans hold everything
from it that a method needs. **Where they differ** (function names, in
particular), **the per-method plans and this README win.**

`plans/` is in `.Rbuildignore`, so none of this goes into the CRAN package.


## What mieco promises (non-negotiable)

- **Same results as the established implementation.** Match the reference
  to rounding (relative difference around 1e-10) wherever the method is
  deterministic. For methods with random starts or stochastic steps, match
  the deterministic parts exactly, and compare final results on quality
  measures (stress, KL divergence, neighbours kept). Differences that amount
  only to a different random seed are fine.
- **Less CPU time and memory:** multithreaded C (pthreads) through
  `run_parallel()` in `src/core/parallel.c`, which uses a persistent thread pool.
  Keep sparse tables sparse (`src/core/ecomatrix.c` reads every supported table
  type), and never form an n × n matrix when a packed triangle or a
  matrix-free product will do (see `src/core/pcoa.c` and `src/core/lanczos.c`).
- **Deterministic:** the same inputs and `seed` give bit-identical results
  on every run and for **any `cpus`**.
  - Split work into pieces that don't depend on the thread count.
  - Sum in a fixed order; no shared floating-point accumulators.
  - Random parts take `seed = 0L` and draw from `src/core/random.h`'s streams
    (PCG; [core_random.md](core_random.md)), one per piece of work, never
    R's RNG. mieco never touches `.Random.seed`. One exception: where a reference's
    results depend on numpy's legacy generator with a fixed seed, port
    those draws: `ctf()` starts from `RandomState(42)`, as gemelli does
    (no `seed` argument), with `random_forest.c`'s MT19937
    (`mt19937_seed()`, `mt19937_double()`).
  - **On every platform, the same arithmetic** (2026-12-25; the owner's
    rule): the core computes in doubles only. `long double` is 80 bits on
    x86, 128 on Arm Linux and 64 on Arm Macs, so it is in no file under
    `src/` (`test-core_doubles.r` and `core.yaml` check), and
    `mieco_core.h` turns off fused multiply-adds. A long sum (over samples
    or features: totals, means, variances, dot products) is a compensated
    sum, `mi_sum_t` of `src/core/sum.h`, or `mi_sum()`, `mi_mean()` and
    `mi_var()` of `stats.h`; a short one (over a design's coefficients) is a
    plain one. Results may differ from R's `sum()` and `mean()` in the last
    bit, which is fine.
    What still differs between platforms is the last bit of the C library's
    `exp()`, `log()`, `pow()` and `hypot()`, so where last bits get
    amplified:
    - an iteration that amplifies them (the embeddings: `tsne()`, `umap()`,
      `pacmap()`, and `lanczos.c`, which starts them) takes its functions
      from `src/core/fixed_math.h`;
    - a maximum is found by its derivatives, not by whether the last step
      seems to gain: near it a gain is below the rounding of the function,
      and to insist on one leaves the answer right to 1e-8 only, by chance
      (`ds_disp_fit()` in `deseq2.c`, `ls_newton()` in `lmm_slopes.c`);
    - a choice or a rank must not turn on whether two numbers that are equal
      but for rounding come out equal: allow a tolerance (`bsel_worst()`,
      `BE_TIE` in `bioenv.c`), or, where the reference itself turns on the
      last bit and must be matched, take the function from `fixed_math.h`
      (TMM's ranks: `fx_log2()`, glibc's bits).
- **No new dependencies, with one exception** (the owner's rule,
  2026-12-16): mieco may list in **Suggests** a package that is one of R's
  "recommended" packages, which ship with the standard R distributions
  from CRAN (boot, class, cluster, codetools, foreign, KernSmooth,
  lattice, MASS, Matrix, mgcv, nlme, nnet, rpart, spatial, survival).
  Nothing else is added, and nothing is added to Imports or Depends.
  - A recommended package can still be absent (R built without them, or a
    distribution that packages them apart), so a function that uses one
    checks with `requireNamespace()` and stops with a message naming the
    package; its examples and tests run only when the package is there.
  - Calling such a package through its exported functions is not porting
    it: the licensing rules below are about copying code, and do not
    change.
- Code under `tests/` never calls a reference package (a suggested
  recommended package that a mieco function itself calls is not one).
- **Any name is accepted, and results carry the names as given**
  (2026-12-17): any column, feature, sample or level name, syntactic or not
  ("Body Site", "Age (yr)", "pH:water", "g__[Eubacterium] hallii"). Term
  labels and coefficients write a column as R does, in backticks
  ("`` `Body Site`gb ``"); columns, attributes and messages name it as it
  is. A formula written as text needs the backticks too
  (`` "~ `Body Site`" ``): without them it is an input error that says
  so; text without "~" that is a column's own name (`"Body Site"`) stands
  for that column. Match a column's name to a term label with `label_name()` and the other way
  with `name_code()` (`R/names.r`), never by pasting it into code; a
  function that must hand names to code that re-parses them (mgcv) fits
  with stand-ins (`alpha_gam()`). `test-nonsyntactic_names.r` sweeps the
  functions that take metadata (the sweep is in the validation tier).


## Licensing (read before porting anything)

- mieco is MIT. Port code **only** from permissively licensed sources:
  MIT, BSD-2/3, Apache-2.0, Artistic-2.0 or public domain. Each method plan
  names the source and its license.
- **GPL / LGPL / AGPL / CeCILL / non-commercial code is output-only:** run
  it to make test fixtures, but don't read its source to write mieco's.
  This covers vegan, ade4, adespatial, ecodist, BiodiversityR, mixOmics,
  MiRKAT, CompQuadForm, phyloseq, destiny, ropls, pairwiseAdonis,
  RVAideMemoire, graphtools and PHATE. Where a plan says "clean room", work
  only from the cited papers and the reference's *documentation and
  outputs*.
- When you port code:
  - put its copyright and license text in the ported C file's header (as
    `src/core/nmds.c` does for scikit-learn);
  - add a `Files:` stanza to `inst/COPYRIGHTS`;
  - add a `ctb`/`cph` person to `Authors@R` in `DESCRIPTION` if the source
    isn't already credited.
- Apache-2.0 code keeps the Apache text and notices (as
  `src/core/pcg_basic.c` does); it can't be relabelled MIT.
- **Artistic-2.0 code** (allowed since 2026-11-19) keeps the Artistic text
  and its copyright notice in each ported file; it can't be relabelled MIT.
  Its section 4 also asks a modified version to:
  - **document how it differs** from the original: say in the file header
    that it is a modified port (e.g. "C port of <function> from <package>
    <version>; restructured for mieco, see the method's plan"), and list
    user-visible differences in the roxygen docs' "Differences from ..."
    section;
  - **bear a different name** and not stop the original being installed
    (section 4(b)): mieco is a separate package, so this holds.
- **Code derived from Artistic-2.0 code** but distributed under a
  permissive licence (e.g. scikit-bio's `ancombc()`, written from ANCOMBC's
  source and released as BSD-3) carries **both** notices: the permissive
  one it was released under, and the Artistic-2.0 one of the code it came
  from, with the "how it differs" line above. Then the file complies
  whichever licence is held to apply.


## Where things go

| What | Where |
|:-----|:------|
| R function and roxygen docs | `R/<name>.r` (one file per method or family) |
| C code | What computes: `src/core/<name>.c`, with nothing of R's (declarations in `src/core/mieco_core.h`; list the file with `sh data-raw/to_core.sh`). Its `.Call` entry points: `src/r_<name>.c`, registered in `src/init.c` (declarations that take a `SEXP` in `src/mieco.h`). See [core_library.md](core_library.md), "How a file moves into the core" |
| Exports | `NAMESPACE` **by hand**: it is not roxygen-managed |
| Rd files | Generated: never edit `man/*.Rd` by hand. Run `roxygen2::roxygenise()` once, after the roxygen comments are final, and commit whatever it writes (see "Tooling") |
| Reference index | `pkgdown/_pkgdown.yml` (the Ordination or Hypothesis Tests section) |
| News | `NEWS.md`, under the version being developed |
| The schema as a file | `inst/schema/schema.json`, never edited by hand: after any change to an export's arguments, the text on them, a schema spec, a registry or the version, install mieco and run `Rscript data-raw/schema_json.r`, which writes the core's `src/core/schema_data.c` too: install again ([core_schema.md](core_schema.md)). The specs are in `tests/full/schema/specs.r`. `test-schema_json.r` fails until then |
| Fixture generators | `data-raw/expected/<name>.r`, plus `<name>.py` for Python references, whose text outputs are committed under `data-raw/expected/<name>/` |
| Fixtures | `tests/full/expected/<name>.rds`, written with `saveRDS(version = 2)` and kept small; read as `'../expected/<name>.rds'` |
| Tests | `tests/full/build/test-<name>.r` and `tests/full/validation/test-<name>.r`, a probe in `tests/full/schema_probes.r` (then `Rscript data-raw/expected/regression.r`), and one line per new export in `tests/cran/test-smoke.r`: see "Tests" |


## Internals worth reusing

- **Result attributes and titles:** see "Result attributes and plots"
  below. `ord_result(from =)`, `new_mieco_test(from =)` and
  `dist_result()` set `.mieco$title` for every ordination, test and
  distance matrix; pass the input distance matrix's title
  (`dist_vector()`'s `title`) as `from`.
- **Ordination results:** `ord_result()` in `R/ord_utils.r` builds the
  sample × axis matrix of kind `ord`. Its attributes start with
  `method`, `eig` and `prop` (`NA` where undefined); method-specific
  attributes follow. `ord_flip()` fixes axis signs; `ord_k()` and
  `ord_keep()` check `n_axes` and drop non-positive axes.
- **Test results:** `new_mieco_test()` in `R/mieco_test.r` builds the
  object.
  - Core fields come first: `statistic` (named), `p_value`, `z`, `n_perm`.
  - Permuted statistics go in attribute `<stat>_perm`.
  - Kinds are `c('<name>', 'test')`, with a
    `test_details_mieco_<name>()` function for printing.
  - `test_groups()` and `test_group_values()` handle `groups` and `data`
    the same way for every test.
  - `perm_p()` and `perm_z()` compute p-values and z-scores.
- **Permutations:** `perm_matrix()` in `R/design.r` turns `permutations`
  (a count or a matrix) into a matrix, and `src/core/permute.c` (`perm_source_*`)
  generates permutations reproducibly, with `strata`. A supplied matrix
  makes p-values comparable exactly with vegan's.
- **Metadata and formulas:**
  - `model_design()` handles `groups` / `data` / `formula`, including
    `Condition()`.
  - `match_rows()` and `per_sample()` align metadata with the samples.
  - `condition_basis()` and `design_basis()` build QR bases.
  - `perm_ss()` computes permuted sums of squares.
- **"Every column of `data`"** as a default is never every column:
  `default_columns()` (or `columns_informing()`, for rows already matched)
  leaves out those of one value and names (fewer than two samples per
  category, `few_per_level()`, the limit that `split` has), says so and gives the
  result its `left_out`; the `formula`'s spec has `default_columns =
  DEFAULT_COLUMNS()`. A column that is named is used.
- **Constrained ordination:** `R/dbrda.r` (`constrained_ord()`,
  `dbrda_core()`, `dbrda_r_squared()`, `dbrda_centroids()`) and
  `src/core/dbrda.c`.
- **JSON, and numbers as text:** `R/cli_json.r` has a strict reader
  (`json_parse()`), a writer (`json_text()`), and `number_text()` and
  `strtod()`, which keep every bit of a double. An R object without loss is
  `cli_result_write()` and `cli_result_read()`, a moxi file.
- **The command line** ([cli.md](cli.md)) needs nothing from a new
  function: its flags come from the schema, and the validation tier's
  `test-cli.r` runs its probe as a command. A probe that has no form on a
  command line gets another call in `CLI_PROBES`
  (`tests/full/cli_probes.r`); a function that can't have a command, a
  reason in `CLI_REASONS` (`R/cli.r`).
- **Eigen and SVD:** block Lanczos in `src/core/lanczos.c` (`lanczos()`,
  `lz_*`), used by pcoa, pca, dbrda and umap. `gower_mult()` is a
  matrix-free Gower product.
- **Neighbours:** `knn_from_dist()` in `src/core/knn.c`.
- **Count tables:** `validate_counts()`, `validate_norm()`,
  `validate_pseudocount()` and `validate_margin()` in `R/validate.r`, and
  `normalize()` in C (norms: none, percent, chord, hellinger, binary, clr,
  rclr).
- **Group kernels:** `src/core/group_kernel.h`, the within- and between-group
  distance sums that mrpp, anosim and permdisp share.
- **The uwot SGD port:** `src/core/umap.c`, which follows uwot's BSD-2 C++
  headers.


## Result attributes and plots (set 2026-12-03; replaces the 2026-11-20 rules)

Every result has the class `mieco`, ahead of its base class (`matrix`,
`dist`, `data.frame`, or none), and one attribute for mieco's own use,
`.mieco`. There are no `mieco_<kind>` classes (only condition classes
keep that prefix). `R/mieco.r` has the constructors and accessors;
users read about it at `?mieco`.

1. **Results**, at the top level, as before: what the function computed
   or chose from the data (`eig`, `prop`, `loadings`, `stress`), the
   settings that qualify those results as reference packages return them
   (`correction`, `perplexity`, `alpha`, `threshold`), units (`log_base`),
   `method`, and R's own conventions (`Size`, `Labels`, `dim`, `order`).
2. **`.mieco`**, a plain named list, set by `new_mieco()` or
   `mieco_stamp()`:
   - `fn`: the exported function that made the result.
   - `kind`: the kinds, most specific first: `c('permanova', 'test')`,
     `c('deseq2', 'da', 'features')`, `'dist'`, `'ord'`. Internal
     dispatch goes by kind: `mieco_method('print', x)` finds
     `print_mieco_<kind>()`; likewise `plot_mieco_`, `format_mieco_`,
     `predict_mieco_`, `as_data_frame_mieco_`, `as_matrix_mieco_`,
     `test_details_mieco_` and `after_math_mieco_`. Test for a kind with
     `is_mieco(x, 'test')`, never `inherits()`.
   - `title`: the default title, "<method> of <direct input's title>"
     (`title_of()`). A title must be right or absent.
   - `plots`: the suffixes of the exported `plot_*()` functions that can
     draw this object, default first. `MIECO_PLOTS` in `R/plot_types.r`
     has each kind's; a constructor passes `plots =` when they depend on
     what the object holds.
   - `norm`: what mieco did to the counts, in order (`?mieco_norm`).
     `norm_gate()` reads it to refuse a distorting second transformation.
   - `history`: one step per exported function, each
     `list(fn, args, omitted, inputs)`: the arguments given a non-default
     small value, the names of the other arguments given, and the
     histories of further mieco inputs. Never tables, trees or metadata.
     A step of a function run with `split` also has `split`: `by`,
     `n_levels`, `n_tested`, `adjust`, `p_adjust`; that of one level's
     result, `by` and `level`.
     `methods_text()` writes a methods paragraph from it.
   - plot-only extras, such as `clust` on a distance matrix.

Rules:

- **Every exported function that returns a result starts with
  `mieco_begin('<name>')`.** It records the call, and inherits the
  history and `norm` of the first argument that carries `.mieco`.
  Constructors pick the record up from the call stack; nothing is passed
  around.
- **Functions that return a transformed count table end with
  `mieco_table(x, '<norm id>')`.**
- **One `plot_<type>()` per kind of figure, shared by every result that
  has one** (the user's rule, 2026-12-03): scatter, heatmap, bar,
  dotchart, box, curve, ... Give a new result's plot an existing name
  when it is that kind of figure; add a function only when sharing one
  would make it hard to get at an aspect of the data (two scatters of one
  result need two names). Better too many than too few. A new one is an
  exported `plot_<type>()` in `R/plot_fns.r` (one line,
  `plot_route('<type>', x, ...)`), a row in the table on `?mieco_plots`,
  an entry in `PLOT_NAMES`, and an entry in `MIECO_PLOTS`. The drawing code is the
  kind's `plot_mieco_<kind>(x, type = , ...)`, whose `type` values are
  exactly the kind's plots. Its arguments are documented on a page named
  `<kind>_plots`, which has no usage. Plot functions cater to mieco
  results first; `plot_input()` turns plain data of the right shape into
  a result where that is cheap.
- **A split result** (`split =`, 2026-12-23; [facets.md](facets.md)) keeps
  the kinds of the same result without it, plus a last kind, `split`:
  `is_mieco(x, 'split')`. It is a data frame of every level's rows, the split
  column first and `reason` last, with the attributes `split` (what was
  split, its levels, the adjustment) and `fits` (each level's own result).
  Code that reads a kind's result must take a split one (by its rows, or level
  by level with `split_fit()`, as `alpha_table()`, `da_table()` and `pairwise_letters()`
  do) or stop with an error that names `split_level()`. Functions opt in with
  one line and a row of `SPLIT_FNS` (`R/split.r`); facets.md has the recipe.
  `mieco_begin()` stops a function given a split result as an argument unless
  `SPLIT_READERS` names it; `validate_counts()` does for those that begin
  without it. **A new function either takes `split` or does nothing about it**:
  `tests/full/build/test-split_contract.r` checks every export, and that the
  table in `?mieco_split`, made from the registries, is up to date.
- **Every plot of every kind has a row in `SPLIT_PLOTS`**
  (`R/plot_types.r`): what it draws for a split result, `panels`,
  `combined` or `none`. A new kind without one gets `none`, which is an
  error that names the plots that can; give it a tier when you add the plot.
  A drawing function that uses `plot_do()` or `plot_frame()` draws in panels
  as it is; one with categories on its x axis or a legend of groups takes
  them through `panel_places()` and `panel_keys()`, and one that shows
  p-values says so with `panel_shows_p()` (`R/plot_panels.r`).
- **`print()` never shows `.mieco`.** `print_attrs()` skips it; anything
  printed by a base printer goes through `mieco_plain()`.
- **Facts about a method live in a registry keyed by `method`**, never as
  flags on the result.
- **Computations never read `title` or the plot-only extras.**
- **Arithmetic drops the label.** `Ops` and `Math` on a distance matrix
  remove `method` and the title but keep `clust` and `order`; on other
  results they give plain values.
- **Names are carried forward**: row names, column names and a distance
  matrix's `Labels` reach the result whenever the input had them.

## Plot layout (set 2026-12-02)

Base graphics fix margins in lines and let `axis()` drop any label that
would touch its neighbour, silently. mieco's plots measure their text
first (`R/plot_layout.r`); the user's decisions, 2026-12-02:

- **No category label is dropped or overprinted.** `plot_fit_labels()`
  tries, in this order: level; level with the labels that are too wide
  wrapped at a space onto two lines; 45 degrees; 90 degrees; and only then
  smaller type (down to cex 0.5), drawing every label even at the last
  step. A plot with a category axis uses it, through `plot_do(xcat =,
  ycat =)`, `plot_frame()`, or the drop-in `plot_axis()` (for plots whose
  margins are already set; it shrinks the type to fit, or wraps and turns
  level x labels within the margin). Never call `graphics::axis()` with
  category labels, or `barplot(names.arg =)` / `boxplot(names =)` with
  their own axis, in new code.
- **Margins come from the text.** `plot_frame()` opens the next figure
  (`plot.new()`, then `par(new = TRUE)`, so `par(mfrow)` and `layout()`
  work as usual and `strwidth()` measures in the right figure), sizes all
  four margins to the title and subtitle, the tick labels, the axis
  titles and the caption (the three wrapped to the figure's width), then lets the high-level function draw with those turned off;
  `plot_annotate()` draws them. Text stays inside the figure (centred on
  the plot, moved in when it would run off an edge).
- **Titles and subtitles are left-aligned** (the user's decision,
  2026-12-02): they start at the plot region's left edge, as ggplot2's do,
  wrap to the figure's right edge (`plot_title_w()`), and move left only
  when a wide left margin leaves them too little room (`plot_left_x()`).
  Plots that leave their titles to the high-level function get them from
  `plot_do()`, which blanks `main` and `sub` in the call and draws them
  after with `plot_title_left()`; a direct `graphics::title()` or outer
  `mtext()` title in new code passes `adj = 0`. Axis titles stay centred.
- **Names of points and arrows inside a plot** (2026-12-23) go through
  `plot_place_labels()` and `plot_draw_placed()` (`R/plot.r`): inside the
  plot region, clear of each other and of the boxes `taken`, beyond an
  arrow's tip, on two lines or smaller or cut short when long. In a small
  panel, leave out what has no room (`ord_loading_room()`).
- Plots drawn this way **leave their margins set**, so that `abline()`,
  `points()` and the like added afterwards land where they should; the
  heatmaps, which change `layout()` and draw keys outside the plot, still
  restore theirs.
- Sample names on bars and heatmap columns shrink to the bars' spacing,
  and are left out (all of them) when that would be smaller than cex 0.35.
- Box-plot brackets pack into levels (`alpha_bracket_layout()`), each a
  text line high; when they need more than 60% of the plot's height, only
  those with p <= 0.05 are drawn and the caption says so.
- **Title, subtitle, caption** (the user's rule, 2026-12-02): the title
  (`main`) says what the plot shows; the subtitle (`sub`), directly under
  the title, holds statistics only (test statistics, p-values, fit,
  stress, counts that are findings); the caption (`caption`), under the
  plot below the x axis title, small and grey (`plot_caption_par()`),
  holds notes on method and display (ordering, clustering, thresholds,
  null models, permutations, what marks and bands mean, what was left
  out, plain data sizes). Show either only when it adds something; never
  repeat the title or an axis title. `plot_do()` and `plot_frame()` take
  both (`caption` is never passed to the base function); plots with their
  own layout use `plot_top_text()` / `plot_caption_text()` and
  `plot_draw_caption()`. The user's `sub =` and `caption =` replace
  mieco's; `""` drops one.

## Naming and wrappers

- **Function names follow the scheme in the next section.**
- **Methods with several named variants get one function each,** as the
  UniFrac family does (`unweighted_unifrac()`, `weighted_unifrac()`, ...).
  Use an argument only for options that every reference also treats as an
  argument (e.g. `pcoa(correction)`, `permdisp(type)`, `mantel(method)`).
- **Zero replacements** join `replace_zeros()`: add a row to
  `ZERO_REPLACEMENTS` (see [zero_replacement.md](zero_replacement.md)).
  **Differential-abundance methods** join `da_test()`: add a row to
  `DA_TESTS` (see [da_test.md](da_test.md)).
  **Tests of alpha diversity values** join `alpha_test()`: add a row to
  `ALPHA_TESTS` in `R/alpha_test.r` (see [alpha_test.md](alpha_test.md)).
  **Associations between features** join `feature_assoc()`: add a row to
  `FEATURE_ASSOCS` in `R/feature_assoc.r` (its columns say what the
  network functions need to know). **Ordinations of distances** join `dist_ord()`: add a row to `ORDINATIONS`
  in `R/dist_ord.r`. **Ordinations of a count table** join `count_ord()`:
  add a row to `COUNT_ORDS` in `R/count_ord.r`. **Tests of `dm` against
  one variable** join `dist_test()`: add a row to `DIST_TESTS` in
  `R/stat_tests.r`. Methods that return tables or take two inputs are plain
  functions, with no wrapper.
- **Aliases:**
  - Matching tries an exact name or alias first (`match_name()` in
    `R/utils.r`), then prefixes.
  - Keep `cap` for `capscale`.
  - Check every new alias against all the registries with the snippet
    below.
  - One exception (the user's decision, 2026-11-28): `ALPHA_TESTS` and
    `DA_TESTS` share the classical tests' names and aliases (`wilcoxon`,
    `ttest`, `lm`, "Welch t-test", ...): the same test on different inputs,
    behind different wrappers. Each matcher looks in its own registry
    first; `match_dist_test('wilcoxon')` names both wrappers.
  - A second (the user's decision, 2026-12-08): `FEATURE_ASSOCS` shares
    `spearman` and `pearson` (`assoc_spearman`, `assoc_pearson`) with
    `ALPHA_TESTS` (`alpha_cor`). Each wrapper looks only in its own
    registry.
  - If a wrapper's matcher should point to another wrapper, follow how
    `match_dist_ord()` and `match_count_ord()` do it.
- **Argument names:** reuse existing ones where the meaning is the same
  (the full glossary is [parameter_names.md](parameter_names.md) §1):
  - `n_axes` (the number of axes returned), `axes` (**which** axes of an
    input ordination to use, as in `envfit()`), `cpus`, `seed`,
    `permutations`, `strata`;
  - `groups`, `data`, `formula`, `term` (see [parameter_names.md](parameter_names.md) §7);
  - `given` (what is partialled out), `space` (sample positions:
    coordinates, geographic distances or spatial weights);
  - `margin`, `norm`, `pseudocount`;
  - `split` (one analysis per level of a column; not `strata`),
    `split_adjust`;
  - `max_iters` (a cap), `n_iters` (attribute: the number run), `tol`,
    `n_starts`.
- **Arguments must pass cleanly through the wrappers.** R matches named
  arguments to a function's arguments before `...`, exactly or by
  **prefix**, so the wrappers' own arguments shadow a method's:

  | Wrapper | Its arguments | A method it runs must not take |
  |:--------|:--------------|:-------------------------------|
  | `dist_ord()` | `dm`, `method`, `groups`, `data`, `given`, then (after `...`) `formula` | an argument named `method`, or any prefix of `method`, `dm`, `groups`, `data`, `given` or `formula` other than the pass-through `groups`, `data`, `given`, `formula` themselves (`m`, `me`, `d`, `g`, `f`, ...) |
  | `count_ord()` | `counts`, `method`, `groups`, `data`, `given`, then (after `...`) `formula` | an argument named `method`, or any prefix of `method`, `counts`, `groups`, `data`, `given` or `formula` other than the pass-through `groups`, `data`, `given`, `formula` themselves (`m`, `c`, `co`, `d`, `g`, `f`, ...) |
  | `dist_test()` | `dm`, `test`, `groups`, `data`, `given`, then (after `...`) `formula` | an argument named `test`, or any prefix of `test`, `groups`, `data`, `given` or `formula` other than the pass-through `groups`, `data`, `given`, `formula` themselves (`t`, `g`, `gr`, `d`, `da`, `f`, ...) |
  | `replace_zeros()` | `counts`, `method` | an argument named `method`, or any prefix of `method` or `counts` (`m`, `c`, `co`, ...) |
  | `da_test()` | `counts`, `test`, `groups`, `data`, `given`, then (after `...`) `formula` | an argument named `test`, or any prefix of `test`, `counts`, `groups`, `data`, `given` or `formula` other than the pass-through `groups`, `data`, `given`, `formula` themselves (`t`, `te`, `c`, `co`, `g`, `gr`, `d`, `da`, `f`, `fo`, ...) |
  | `da_sensitivity()` | `counts`, `test`, then (after `...`, so matched only exactly) `crossed`; the settings it varies are the methods' own arguments, in `...` | what `da_test()` forbids, and an argument named exactly `crossed` |
  | `feature_assoc()` | `counts`, `method` | an argument named `method`, or any prefix of `method` or `counts` (`m`, `c`, `co`, ...) |
  | `alpha_test()` | `x`, `test`, `groups`, `data`, `given`, then (after `...`) `formula` | an argument named `test`, or any prefix of `test`, `groups`, `data`, `given` or `formula` other than the pass-through `groups`, `data`, `given`, `formula` themselves (`t`, `te`, `g`, `gr`, `d`, `da`, `f`, `fo`, ...) |

  `alpha_test()`, `dist_test()`, `da_test()`, `dist_ord()` and `count_ord()`
  also have `split`, after `formula` (matched only exactly), which they pass on
  as it is (the last two with `data`, for the methods that have no model);
  `split_adjust` goes through their `...`. The
  other wrappers with a design get it with their family
  ([facets.md](facets.md)).

  `groups`, `data`, `given` and `formula` themselves are fine in the five
  wrappers that have a design: they pass them through on purpose (see
  the next item). Tests may take a `method` argument (as
  `mantel()` does, for the correlation), because `dist_test()` names its
  selector `test`. Plain functions with no wrapper are free of this
  constraint. `tests/full/build/test-wrapper_args.r` enforces the rule for
  every registered method, so adding a registry row whose function breaks
  it fails the tests.
- **One design for the wrappers** (2026-12-01): `dist_ord()`,
  `count_ord()`, `dist_test()`, `alpha_test()` and `da_test()` are all
  `wrapper(input, method, groups = NULL, data = NULL, given = NULL, ...,
  formula = NULL)`, so that a caller names columns and never builds a
  formula. Each registry's `design` column says what a method takes:
  - `none`: no `groups`, `given` or `formula` (an error if given);
  - `groups`: one variable, a column name or values; no `given`;
  - `model`: one or more column names as `groups`, and `given`.
    `wrapper_design()` in `R/wrappers.r` turns them into the method's
    arguments: `~ groups + Condition(given)` for the ordinations and
    `permanova()`; `~ groups + given` with `term` the first of `groups`
    for the differential abundance and alpha diversity models; a formula
    of `given` alone for `mirkat()`'s covariates. `mantel_partial()` gets
    `given` as it is. `formula`, named, replaces `given` for interactions
    and random effects.

  A new method needs its `design` in its registry row, and nothing else.
  `batch_correct()` is not part of this: its methods take `batch` and a
  `formula` of covariates to keep (`design` is `batch`).
- **Every result has a kind** (2026-12-01; `?mieco_kinds` is the public
  map). A new function returns one of these, with the parent kind after
  its own in `.mieco$kind`, or says in its brief why it cannot:

  | Kind | Parent kind | Promise |
  |:-----|:-------------|:--------|
  | Distances | `dist` | a `dist`, with `method` |
  | Ordination | `ord` | a samples x axes matrix |
  | Test | `test` | a list starting `statistic`, `p_value`, `z`, `n_perm`; `as.data.frame()` gives one row |
  | Alpha values | `alpha` | a named numeric vector, with `method` and a title (`?mieco_alpha`) |
  | Alpha test | `alpha_test` | a data frame starting `metric`, with `p_value`; read by `alpha_table()` |
  | Feature table | `features` | a data frame with a `feature` column (never `taxon`, `otu`, ...) |
  | Differential abundance | `da`, then `features` | as registered in `DA_TESTS`; read by `da_table()` |
  | Types | `types` | a data frame with a type per sample |
  | Split | the kinds of the same result without `split`, then `split` | every level's rows, the split column first, `reason` last; `split_level()` gives a level's own result |
  | Model | `model` | `predict()` works on it (`predict_mieco_<name>()`) |

  Count tables that mieco transformed carry `.mieco` with a `norm` record
  (the user's decision of 2026-12-03; `mieco_table()`), and a base matrix
  among them has the class `mieco`. Alpha diversity values were plain
  vectors until the user's decision of 2026-12-02: `alpha_div()`,
  `alpha_div_rarefied()` and every metric function return kind
  `alpha`, with `method` (the metric's ID) and a title (its
  name, with its order `q` and the rarefactions), so tests and plots of
  `adv <- shannon(counts)` say "Shannon Diversity Index", not "adv". The
  class is as light as it can be: it prints as the plain vector, and
  arithmetic, maths, `[`, `c()` and `data.frame()` give plain vectors.
  The numbers stay identical to ecodive's.
- **Function names** (2026-12-01): a published method keeps its name
  (`combat()`, not `batch_combat()`); a general procedure applied to one
  kind is `<kind>_<procedure>` (`alpha_kruskal()`, `da_ttest()`,
  `replace_zeros_czm()`); functions that only draw end in `_plot`
  (`plot_frequency()`, renamed from `plot_frequency()` on
  2026-12-02; `coda_dendrogram()` keeps its published name); a `_distance` suffix
  is only for a distance whose bare name is taken
  (`mahalanobis_distance()`).
- **Standard registry columns.** Every lister returns `id`, `name`,
  `design` first and `seed`, `tree`, `added` last (`registry_table()`),
  with the registry's own columns between. `seed` and `tree` are read
  from the method's formals; `added` is `'0.1.0'` unless the id is in
  `METHOD_ADDED` (`R/wrappers.r`): add an entry there for every method
  added after the first release. `list_wrappers()` and
  `list_methods(wrapper)` are the entry points for other packages. An
  `id`, a standard column and a wrapper argument are not renamed or
  removed without a deprecation cycle (documented in `?list_wrappers`).
- **Pairwise tests** take `pairwise = FALSE` and `p_adjust = 'holm'`; per-feature tests take `p_adjust = 'BH'`
  (see [pairwise_tests.md](pairwise_tests.md)).
- **Masking:** many names will mask vegan, ade4 or MASS functions when both
  packages are attached. Say so in a "Same names in other packages"
  section, as `dist_ord()`'s docs do.
- **Name clashes** (the user's rule, 2026-12-02): a name shared with
  another package is fine; a name that R itself exports is not. That
  means the packages that come with R: base, compiler, datasets,
  grDevices, graphics, grid, methods, parallel, splines, stats, stats4,
  tcltk, tools and utils. Check a new name with
  `exists('<name>', asNamespace('<pkg>'), inherits = FALSE)` over those. This is why
  `mahalanobis_distance()` has its suffix (`stats::mahalanobis()`).
- **Test families keep their names** (decided 2026-12-02): `alpha_test()`
  and its `alpha_*` tests, and `da_test()` and its `da_*` tests, are named
  for the analysis users know them by, although the `alpha_*` tests accept
  any per-sample number. A rename to prefixes for the input (`value_`,
  `feature_`, ...) was considered and set aside. Shared internals are
  free to change.

## Function names: the scheme (set 2026-11-18)

Every planned name follows these rules, so that names group sensibly and
can't be mistaken for one another:

1. **A base method is its standard lowercase acronym or short name,** as
   R users know it from vegan and the literature: `pcoa`, `nmds`, `rda`,
   `cca`, `ca`, `dca`, `simper`, `bioenv`, `varpart`.
2. **A variant or companion of a base method is `<base>_<modifier>`,** so
   that a family sorts together in the index and in autocompletion:
   - `pcoa_biplot`;
   - `mantel_partial`, `mantel_correlogram`, `mantel_regression`;
   - `procrustes_test`.
3. **Every discriminant (supervised) method ends in `da`:** `lda`,
   `plsda`, `oplsda`, `splsda`, `capda`.
4. **Spell a name out when its acronym would be mistaken for something
   else:**
   - `principal_response_curves`, not `prc`, which looks like `prcomp`
     and would prefix-match pca's `prcomp` alias;
   - `mantel_regression`, not `mrm`, which looks like `mrpp`;
   - `moran_i`, not `moran`, which could be read as `dbmem`'s Moran's
     eigenvector maps;
   - `procrustes_test`, not `protest`, which reads as "pro test".

   The familiar acronym becomes an alias in the registry, where the
   function joins one, and is named in the docs.
5. **Use snake_case for multi-word names**, as the existing
   `pcoa_biplot`, `diffusion_map`, `forward_select` and `*_unifrac` do.
   Never use dots.
6. **Don't reuse vegan's name when vegan's meaning differs.** vegan's
   `capscale` is db-RDA, so Anderson's discriminant CAP is `capda`, and
   the `cap` alias stays with `capscale`.

**All functions**, existing and planned. ✓ means it exists.

| Family | Functions |
|:-------|:----------|
| Wrappers | ✓ `dist_ord`, ✓ `count_ord`, ✓ `dist_test`, ✓ `replace_zeros`, ✓ `da_test`, ✓ `feature_assoc`, ✓ `alpha_test`, ✓ `batch_correct` (+ `list_*` / `match_*`) |
| Unconstrained, distances | ✓ `pcoa`, ✓ `mds`, ✓ `nmds`, ✓ `isomap`, ✓ `tsne`, ✓ `umap`, ✓ `diffusion_map`, ✓ `pacmap` (item 88), ✓ `phate` (item 121), ✓ `largevis` (item 124) |
| Unconstrained, counts | ✓ `pca`, ✓ `rpca`, ✓ `rpca_phylo`, ✓ `ca`, ✓ `dca` (item 123), ✓ `dpcoa` |
| Unconstrained, several tables or time series | ✓ `rpca_joint`, ✓ `ctf` |
| Constrained | ✓ `dbrda`, ✓ `capscale`, ✓ `rda`, ✓ `cca`, ✓ `principal_response_curves` |
| Discriminant (`*da`) | ✓ `lda`, ✓ `plsda`, ✓ `oplsda`, ✓ `splsda` (+ ✓ `splsda_tune`, item 85), ✓ `capda`, ✓ `diablo` (+ ✓ `diablo_tune`; DIABLO, mixOmics' `block.splsda`, item 95) |
| Fitting onto ordinations | ✓ `envfit`, ✓ `pcoa_biplot`, ✓ `vif` (item 107), ✓ `ord_surface` (item 133: vegan's `ordisurf()`, with mgcv) |
| Comparing ordinations | ✓ `procrustes`, ✓ `procrustes_test`, ✓ `coinertia` (item 115) |
| Model building | ✓ `varpart`, ✓ `forward_select`, ✓ `bioenv`, ✓ `varpart_hierarchical` (item 104), `backward_select` (item 129: backward elimination of `alpha_lm()`'s terms, as `lmerTest::step()`) |
| Tests of `dm` against one variable (`dist_test`) | ✓ `permanova`, ✓ `permdisp`, ✓ `anosim`, ✓ `mrpp`, ✓ `mantel`, ✓ `mantel_partial`, ✓ `mirkat` (item 97) |
| Other distance tests and models | ✓ `mantel_correlogram`, ✓ `mantel_regression`, ✓ `distance_decay` (item 105), `dysbiosis_score` (item 106) |
| Composition | ✓ `simper`, ✓ `indicator_species`, ✓ `titan` (item 125) |
| Alpha metrics (`alpha_div`) | ✓ `pielou`, ✓ `heip`, ✓ `simpson_evenness`, ✓ `mcintosh_evenness`, ✓ `goods_coverage`, ✓ `hill`, ✓ `renyi`, ✓ `tsallis`, ✓ `dominance`, ✓ `strong`, ✓ `gini` (id `gini`, not `gini_index`: the user's choice, 2026-11-24), ✓ `mpd`, ✓ `mntd`, ✓ `weighted_mpd`, ✓ `weighted_mntd` (item 72), ✓ `hill_phylo`, ✓ `shannon_phylo`, ✓ `bwpd` (item 91; Rao's Q is `weighted_mpd`'s aliases `raoq`, `raosquadraticentropy`, `quadraticentropy`) |
| Alpha diversity tests (`alpha_test`) | ✓ `alpha_wilcoxon`, ✓ `alpha_kruskal`, ✓ `alpha_ttest`, ✓ `alpha_lm`, ✓ `alpha_cor`, ✓ `alpha_gam` (item 134: GAMs with mgcv), ✓ `alpha_clme` (item 135: order-restricted trend tests) |
| Splitting by a column | ✓ `split_level` (item 138: one level of a result made with `split`) |
| Presenting pairwise tests | ✓ `pairwise_letters` (item 126: compact letter displays; not `cld`, to leave `multcomp::cld()` unmasked) |
| Sampling effort | ✓ `rarefaction_curve`, ✓ `hill_extrapolation`, ✓ `hill_standardize` (both with ✓ `incidence = TRUE`, item 89), ✓ `species_accumulation`, ✓ `species_pool`, ✓ `species_pool_accumulation` (item 75) |
| Beta metrics (`beta_div`) | ✓ `beta_mpd`, ✓ `beta_mntd`, ✓ `weighted_beta_mpd`, ✓ `weighted_beta_mntd` (item 73), ✓ `philr_distance`, ✓ `sorensen_turnover`, ✓ `sorensen_nestedness`, ✓ `jaccard_turnover`, ✓ `jaccard_nestedness`, ✓ `bray_balanced`, ✓ `bray_gradient`, ✓ `soergel_balanced`, ✓ `soergel_gradient`, ✓ `kulczynski`, ✓ `mountford`, ✓ `raup_crick`, ✓ `binomial_deviance`, ✓ `chao_jaccard`, ✓ `cao`, ✓ `mahalanobis_distance`, ✓ `alt_gower`, ✓ `chisq_distance` |
| Beta partitioning | ✓ `beta_partition`, ✓ `beta_partition_multi` |
| Community assembly | ✓ `mpd`, ✓ `mntd`, ✓ `weighted_mpd`, ✓ `weighted_mntd` (also alpha metrics), ✓ `mpd_ses`, ✓ `mntd_ses`, ✓ `beta_mntd`, ✓ `beta_mpd`, ✓ `weighted_beta_mntd`, ✓ `weighted_beta_mpd` (also beta metrics; item 73), ✓ `beta_nti`, ✓ `raup_crick_bray`, ✓ `raup_crick_null`, ✓ `assembly_processes`, ✓ `neutral_model`, ✓ `stochasticity_ratio` (item 110), ✓ `phylo_signal` (item 111), ✓ `icamp` (item 117) |
| Zero replacement (`replace_zeros`) | ✓ `replace_zeros_mult`, ✓ `replace_zeros_czm`, ✓ `replace_zeros_gbm`, ✓ `replace_zeros_sq`, ✓ `replace_zeros_bl` |
| Log-ratio transforms | ✓ `alr`, ✓ `ilr`, ✓ `philr` (clr and rclr stay `norm` choices) |
| Log ratios | ✓ `log_ratio`, ✓ `balance`, ✓ `log_ratio_features` |
| Proportionality | ✓ `vlr`, ✓ `rho_p`, ✓ `phi_s` |
| Differential abundance (`da_test`) | ✓ `ancom`, ✓ `ancombc`, ✓ `ancombc2`, ✓ `ancombc_global`, ✓ `ancombc_pairwise`, ✓ `ancombc_dunnett`, ✓ `ancombc_trend`, ✓ `structural_zeros`, ✓ `dirmult_ttest`, ✓ `dirmult_lm`, ✓ `da_wilcoxon`, ✓ `da_ttest`, ✓ `da_lm`, ✓ `linda`, ✓ `maaslin3`, ✓ `fastancom`, ✓ `rademu` (item 122), ✓ `lefse`, ✓ `deseq2` (item 84), ✓ `maaslin2`, ✓ `limma_voom`, ✓ `limma` (item 87), ✓ `edger` (item 93), ✓ `metagenomeseq`, ✓ `metagenomeseq_zig` (item 94), ✓ `da_sensitivity`, `corncob` (item 116) |
| Absolute abundance | ✓ `qmp_scale`, ✓ `qmp_rarefy` |
| Rarefied diversity | ✓ `beta_div_rarefied`, ✓ `alpha_div_rarefied` |
| Normalization | ✓ `normalize`, ✓ `size_factors` (✓ `norm` choices `css`, `tmm`, `rle`, `rle_poscounts`, `gmpr`: see [normalization_factors.md](normalization_factors.md)) |
| Associations and networks (`feature_assoc`) | ✓ `vlr`, ✓ `rho_p`, ✓ `phi_s`, ✓ `sparcc`, ✓ `assoc_pairs`, ✓ `spiec_easi_mb`, ✓ `spiec_easi_glasso`, ✓ `secom_pearson`, ✓ `secom_spearman`, ✓ `secom_dcor` (item 96), ✓ `assoc_network`, ✓ `assoc_network_compare`, ✓ `assoc_network_diff`, ✓ `assoc_network_robustness`, ✓ `assoc_network_vulnerability`, ✓ `assoc_cohesion`, ✓ `assoc_spearman`, ✓ `assoc_pearson` (item 86), ✓ `assoc_rmt` (item 109), ✓ `assoc_network_random` (item 112) |
| Associations between two tables | ✓ `cross_assoc`, `halla` |
| Community types | ✓ `enterotype`, ✓ `valencia`, ✓ `dmm` |
| Compositional plots | ✓ `plot_ternary`, ✓ `variation_array`, ✓ `zero_pattern`, ✓ `plot_composition`, ✓ `coda_dendrogram` (item 102), ✓ `plot_tree` (item 92) (plus new `plot()` types and `scaling`; see [compositional.md](compositional.md)) |
| Spatial | ✓ `moran_i`, ✓ `dbmem`, ✓ `geo_dist` (item 131: great-circle and geodesic distances from longitudes and latitudes) |
| Compositional regression | ✓ `coda_lasso`, ✓ `coda_lasso_pairwise` |
| Source tracking | ✓ `sourcetracker`, ✓ `feast` (item 108) |
| Quality control | ✓ `decontam`, ✓ `decontam_not` |
| Batch correction (`batch_correct`) | ✓ `mmuphin`, ✓ `combat`, ✓ `combat_seq`, ✓ `conqur`, ✓ `conqur_tune`, `percentile_norm` (item 114) |
| Longitudinal | ✓ `first_differences`, ✓ `first_distances`, ✓ `volatility`, ✓ `nmit`, ✓ `feature_volatility`, ✓ `subject_summary` |
| Prediction | ✓ `random_forest`, `elastic_net` (item 100) |
| Summaries and figures | ✓ `core_features` (and `core_abundance`), ✓ `core_occupancy` (item 113), `abundance_classes` (item 103), ✓ `shared_features`, ✓ `plot_abundance` (and ✓ ellipses, hulls and spiders on `plot()` of ordinations, item 68) |
| Nestedness and niche breadth | ✓ `nodf`, ✓ `weighted_nodf`, ✓ `nodf_test` (item 90), ✓ `niche_breadth`, ✓ `niche_breadth_test`, ✓ `niche_breadth_community` (item 82) |
| Power analysis | ✓ `permanova_power`, ✓ `alpha_power`, ✓ `composition_power` (item 83) |
| Trees | ✓ `read_tree`, ✓ `root_midpoint` (item 81), ✓ `prune_tree` (2026-12-15, from the animal_elephants case study) |
| Filtering | ✓ `filter_features` (item 132: features by abundance and prevalence; the owner's request, 2026-12-16) |

The names added on 2026-11-28 (the second gap review's items) are proposals: several are
open questions in their plans (`hill_phylo` or `phylo_hill`,
`assoc_cohesion`, `block_splsda` or `diablo` (the user chose `diablo`, item 95), `metagenomeseq`).
The names added on 2026-12-03 (the workflow review's items, numbered 108–124 until 2026-12-08) are
proposals too; their plans list the alternatives to ask the user about
(`elastic_net`, `abundance_classes`, `varpart_hierarchical`,
`assoc_rmt`, `phylo_signal`, `percentile_norm`).

Names still worth a word of warning in the docs:
- `lda` also means latent Dirichlet allocation (topic models) and LEfSe's
  "LDA score" in microbiome work.
- `cca` also means canonical *correlation* analysis (scikit-learn, Julia).
- `rpca` also means robust or randomized PCA elsewhere.
- `mds` is SMACOF, not classical MDS (that's `pcoa`).


To check a new alias (run with mieco installed):

```r
for (reg in c('METRICS', 'ORDINATIONS', 'COUNT_ORDS', 'DIST_TESTS', 'ZERO_REPLACEMENTS', 'DA_TESTS', 'ALPHA_TESTS'))
  print(grep('^newalias', names(mieco:::exact_names(reg)), value = TRUE))
```


## Tests

Three tiers (set 2026-12-21; the reasons, measurements and a table of
every file are in [testing.md](testing.md)). `tests/tinytest.r` runs them;
the environment variable `MIECO_TESTS` says how far:

| Tier | Where | Runs | Budget |
|:-----|:------|:-----|:-------|
| **cran** | `tests/cran/test-smoke.r` | everywhere, CRAN included (the only tier in the tarball) | ~10 s |
| **build** | `tests/full/build/test-<name>.r` | every push and pull request, every platform (`MIECO_TESTS` unset or `build`) | under 5 min: 284 s of CPU here (2026-12-21); keep it there |
| **validation** | `tests/full/validation/test-<name>.r` | `MIECO_TESTS=validation`: weekly, by hand (R CMD check workflow, `tiers: validation`), before every release, and on R-hub (sanitizers, valgrind) | no limit; ~17 min of CPU now |

`tests/full/` also holds what both of its tiers share: `helper.r` (sourced
by the runner), the fixtures `expected/<name>.rds`, and the probe tables
`schema_probes.r`, `schema_needs.r`, `cli_probes.r` and `regression.r`,
`alpha_gam_mgcv.r` (mgcv's own fits of `alpha_gam()`'s cases),
`core_math.r` (the core's distribution functions beside R's), and
`schema/` (the source of `mieco_schema()`, [core_schema.md](core_schema.md)). A test
reads them as `'../expected/<name>.rds'` and
`source('../schema_probes.r')`.
`^tests/full$` in `.Rbuildignore` keeps all of it out of the tarball; the
workflows delete that line before building.

**Which tier?** Ask what a failure would mean. *"This change broke
something"*: build. *"The method may not match its reference, or be right,
in this configuration"*: validation. Concretely:

- **cran**: one line per new export in `test-smoke.r`: it runs on the
  small data there, with at most 2 threads, and returns the right class
  and shape with finite values. No stored or BLAS-computed values.
- **build**, in `tests/full/build/test-<name>.r`, for each new export:
  - its **probe** in `tests/full/schema_probes.r` (the schema tests need
    it anyway), then `Rscript data-raw/expected/regression.r` to store
    what it returns: `test-regression.r` then checks that every probe
    returns those values, to 1e-6 of each value, or of 1/1000 of the
    largest value in its vector where that is more (2026-12-22: the
    check is for changes, not for numerics across BLAS and maths
    libraries, which moved an iterative fit by 1e-7 on Windows and a
    near-zero difference by 1e-10 of its vector's scale with OpenBLAS;
    `regression_diff()` in `tests/full/regression.r`). That is the
    method's regression check;
    re-run the script, after the validation tier passes, whenever a
    result is meant to change, and commit `expected/regression.rds` with
    the change;
  - its **argument checks and their messages** (`expect_error(...,
    'message')`), and the warnings and messages it gives;
  - its **result contract**: class, the `.mieco` list, `as.data.frame()`,
    `methods_text()`, each plot draws without error;
  - **behaviour users rely on**: edge cases (n = 2 or 3, ties, zero rows or
    columns, a singleton group, NA handling), metadata alignment, names
    kept;
  - where it runs threads: **one** check that `cpus = 1` and `cpus = 2`
    give `identical()` results, on an input large enough to start threads
    (`run_parallel()` starts them at 100 tasks: e.g. `big_mtx` in
    `helper.r`, 104 samples);
  - whatever else it takes for **cran + build to reach every line** of
    the method's R and C code (below).
  Each block small: under 0.25 s and at most a few dozen checks. No
  reference fixture is needed here; if one is read, keep it small.
  Nothing here compares with a reference's stored output at 1e-8 unless
  the reference gives that output on every platform: a function that
  calls a recommended package (`alpha_gam()`, with mgcv) is compared
  with that package called in the test, on the same machine
  (`alpha_gam_mgcv.r`), because mgcv's smoothing parameters and some of
  its statistics move by 1e-7 to 1e-2 between BLAS libraries
  (2026-12-21).
- **validation**, in `tests/full/validation/test-<name>.r`: the evidence
  that the method is right.
  - fixtures from the reference (`data-raw/expected/<name>.r`, matched at
    about 1e-10 where deterministic), across datasets and options;
  - option sweeps, large inputs, identities over many configurations;
  - `identical()` results for `cpus` 1, 2 and 4 (more at home: the tier
    runs with `at_home()` TRUE);
  - long permutation and bootstrap checks.
- A method usually has a file in each tier with the same name. Top-level
  code a file's tests need (reading the fixture, making the input) is
  repeated in each file that needs it.
- **Coverage**: cran + build must cover 100% of `R/` and `src/`
  (`test-coverage.yaml` measures exactly that). Mark what no test can
  reasonably reach (allocation failures, "can't happen" branches,
  interrupts, platform-specific code) with `# nocov start` / `# nocov end`
  (in C, inside a comment: `// # nocov start`), with a few words on why.
  Don't mark lines a short test could reach.
- **Run** against an `-O2` install, not `load_all()`:

  ```sh
  rm -f src/*.o src/*.dll src/*.so
  R CMD INSTALL --preclean --library=<scratch lib> .
  cd tests && R_LIBS=<scratch lib> Rscript tinytest.r                          # cran + build
  cd tests && R_LIBS=<scratch lib> MIECO_TESTS=validation Rscript tinytest.r   # all three
  ```

  For the CRAN suite alone, `MIECO_TESTS=cran`, or run `tinytest.r` from
  the `tests/` directory of an extracted `R CMD build` tarball, which has
  no `full/`. One file: `tinytest::run_test_file('tests/full/build/test-<name>.r')`
  after `source('tests/full/helper.r')` with the namespace attached as
  `tests/tinytest.r` does it (without `.__NAMESPACE__.`, or it is slow).
- A test file directly in `tests/full/` (the layout before 2026-12-21) stops
  the run with a message: split it with `data-raw/split_tests.r`
  (testing.md, "Moving a file into the tiers").
- `devtools::test()` runs nothing: mieco uses tinytest.
- **R 3.6** is supported: no function or argument that R's own packages
  gained since (`sequence(from = )`, `deparse1()`, `%||%` is mieco's own).
  `test-r36_api.r` reads mieco's code and the test files for them, from
  the list `data-raw/expected/r36_api.r` makes with the two versions of R.
- R 3.6's CI job gets tinytest 1.4.1: package tests there have no
  `expect_match()` (write `expect_true(grepl(..., fixed = TRUE))`), and
  its `exit_if_not()` always exits, skipping the rest of the file (write
  `if (!requireNamespace('slam', quietly = TRUE)) exit_file('...')`).
  `test-test_files.r` refuses both.


## Tooling gotchas

- **roxygen (set by the user, 2026-11-19):** `man/*.Rd` is generated from
  the roxygen comments in `R/`, so don't spend time on it.
  - Never edit an Rd file by hand; change the roxygen comment instead.
  - **Use the roxygen2 version named in `DESCRIPTION`'s
    `Config/roxygen2/version`** (8.1.1 as of 2026-11-20), installed from CRAN
    into a scratch library: e.g.
    `install.packages("roxygen2", lib = "<scratch lib>")`, then run with that
    library first in `R_LIBS`. An older roxygen2 (such as Debian's 7.3.1)
    rewrites dozens of Rd files you didn't touch and adds a `RoxygenNote`
    line to `DESCRIPTION`; if that happens, you used the wrong version.
    `DESCRIPTION` has no `RoxygenNote` line; don't add one.
  - Run `roxygen2::roxygenise()` (or `devtools::document()`) **once**, when
    the roxygen comments are final, and commit everything it writes under
    `man/` as written: no reverting, no hand-curation.
  - Don't inspect or diff the Rd output beyond that. `R CMD check` (codoc,
    examples) is the check that the docs are right.
  - `man/` stays committed because the GitHub workflows (R CMD check,
    pkgdown) use it as is and never run `document()`.
- **Stale object files:** `load_all()` and `roxygenise()` leave `-O0`
  `src/*.o` files, which a later `R CMD INSTALL` silently reuses (benchmarks
  then run about 10× slow). Delete them before installing.
- **Line endings:** LF only. Check with `git ls-files --eol`.
- **Windows `Rscript -e`:** an argument that starts with a newline crashes
  R 4.6.1. Write a script file instead.
- **Ignored `.r` files:** `vignettes/articles/.gitignore` ignores `*.R`,
  which on Windows matches `.r` too; `git add -f` is needed there.


## Git

- Commit straight to `main`; don't create branches. (Exception: a worktree
  session under `.claude/worktrees/` commits to its own `claude/*` branch,
  and the parent session merges it.)
- Commit freely, with pathspecs, because the user also edits and stages in
  this checkout. Never push without asking.
- End each commit message with the attribution line that your session's
  system prompt gives.
