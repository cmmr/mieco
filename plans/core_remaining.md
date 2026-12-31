# The functions still computed in R

2026-12-29. 291 of the package's functions were calls of the core's (`native_fn()`, `R/native_call.r`;
[core_call.md](core_call.md), "R functions as calls of the native ones"). This is the list of those that
weren't, what each takes from R, and whether it can move; then what was moved, and how. **Now 299 are:**
`geo_dist()`, `dbmem()`, `moran_i()`, `beta_partition()`, `beta_partition_multi()`, `subject_summary()`,
`composition_power()` and `da_sensitivity()` are the core's, in R, Python and the C program. What still
computes in R is what mgcv fits, and tables that are made to be drawn. (Since 2026-12-31 also the listers,
`alpha_table()`, `da_table()`, `split_level()` and `methods_text()`, 317: "The small functions", below; and the five that draw a
table, 322: [core_plots.md](core_plots.md), "Functions that draw what they compute"; and the ten `match_*()`, 332: "One method by name", below.
Only mgcv's two are left.)

The list is every export of `NAMESPACE` whose body has neither `native_fn()` nor `native_predict()`, without
what computes nothing of its own: printing, the replay of plots (`plot_<kind>()`, one line each in `R/plot_fns.r`),
the command line (`mieco_cli()`), the schema (`mieco_schema()`, `mieco_check()`, `mieco_resolve()`), and accessors
(`list_*()`, `match_*()`, `is_mieco()`, `methods_text()`, `n_cpus()`, `mieco_data()`). (Of these the listers, the
matchers and `methods_text()` are the core's since.)

## The list

| Function | R code | What it took from R | |
|:--|:--|:--|:--|
| `geo_dist()` | 200 lines | nothing: reads two columns; its kernel is `geo_dist.c` | **moved** |
| `dbmem()` | 110 | nothing; `dbmem.c` | **moved** |
| `moran_i()` | 400 | sums, a normal's tail; `moran_i.c` | **moved** |
| `beta_partition()`, `beta_partition_multi()` | 210 | R's `split_run()`, for `split`; `beta_div.c` | **moved**, `split` too |
| `subject_summary()` | 150 | plain sums by subject | **moved** |
| `composition_power()` | 220 | a chi-square quantile; `composition_power.c` | **moved** |
| `da_sensitivity()` | 700 | `withCallingHandlers()` around runs of `da_test()`, which is native | **moved**: `mi_try()` around `mi_call()` |
| `alpha_gam()`, and `alpha_test(test = "gam")` | 900 | **mgcv** (GPL): `gam()`, `predict.gam()`, `summary.gam()`, `s()`, `nb()`, `betar()` | not started: below |
| `ord_surface()` | 600 | **mgcv**: `gam()`, `te()`, `nb()`, `tw()`; `glm()`, `poly()` for the plain surfaces | not started: below |
| `split_run()` (not exported; `R/split.r`) | 1,800 | it runs *R* functions, with their environments and calls | goes with the last function that needs it: below |
| `coda_dendrogram()` | 450 | draws, and returns a table; `log_ratio_coords`, `hclust_tree()` are the core's | **moved** |
| `plot_abundance()`, `plot_composition()`, `plot_ternary()`, `plot_frequency()` | 1,900 | the table that is drawn is made in R (kernels in C: `composition_barplot.c`, `ternary_plot.c`), the drawing is the core's | **moved** ([core_plots.md](core_plots.md)) |
| `alpha_table()`, `da_table()`, `split_level()` | 150 | only re-arrange a result | **moved** (`result_parts()` is `.result_parts` in the core, for the other bindings) |
| `read_biom()`, `write_biom()`, `read_moxi()`, `read_result()`, `write_result()` | 250 | R's objects of other packages around the core's readers | are calls of the core already, under other names |
| `blas_threads()` | 10 | sets R's BLAS | no: about R itself |


## What was built

All of it is ported from mieco's own R code (MIT, the owner's). No other source was read. The kernels, and
whose they are, are as they were (`inst/COPYRIGHTS`).

| Functions | File |
|:--|:--|
| `geo_dist()`, `dbmem()`, `moran_i()` | `src/core/call_space.c`, new |
| `da_sensitivity()` | `src/core/call_sensitivity.c`, new; `DA_SETTINGS` and each method's effect come to the core by `data-raw/frame_tables.r` (`MI_DA_SETTINGS`, `MI_DA_EFFECTS`) |
| `beta_partition()`, `beta_partition_multi()` | `call_beta.c`; `mi_dist_clust_as()` (`call_clust.c`) puts one matrix in the order of another; `split` knows `whole` and the table `value` (`frame_split.c`), and has these tables from `mi_result_frame()` |
| `subject_summary()` | `call_longitudinal.c` |
| `composition_power()` | `call_power.c`, on `alpha_power()`'s sizes and table |

**`da_sensitivity()`** runs `da_test()` by `mi_call()`. The base run's warnings are passed on as they came; the others'
are collected and given once; a run that fails with a value that the call didn't give is left out, with its reason, else its
error is the call's. What "auto" chose is said once for each method and argument, as `say_auto()` did. Its `data` is
an argument in `...`, so a study given as `counts` (`dataset.c`, `native_data()`) is asked for its metadata as for `da_test()`.

**In the C program** `--pseudocount 0.5 1`, `--zeros true` and `--crossed` work: `.schema_takes` already
widened the settings, and only a guard in `data-raw/cli_schema.r` had kept the function out. **Galaxy and nf-core** have a tool
and a module of each of the others but `geo_dist()` in nf-core (the example study has no places), and none of `da_sensitivity()`, whose
form would need every method's own arguments. An argument that says where the samples are (`space`) is a
choice of columns there, or a file (`with_places()`, `galaxy_tools.py`).

### How it was tested

For each function: a parity test in the way of the recipe (every form of input, every argument at good and bad
values, `split`), then stored as digests in `tests/full/expected/native_{space,partition,subjects,composition,sensitivity}.rds`, which
`test-native_stored.r` runs; and random calls compared once.

| | Stored cases (with a result) | Random calls (with a result) | Differing |
|:--|--:|--:|:--|
| `geo_dist()`, `dbmem()`, `moran_i()` | 2,736 (883) | 6,000 (4,160) | 0 |
| `beta_partition()`, `beta_partition_multi()` | 2,275 (1,051) | 4,000 (2,724) | 0 |
| `subject_summary()` | 1,054 (475) | 2,000 (1,989) | 0 |
| `composition_power()` | 745 (227) | 2,000 (1,564) | 0 |
| `da_sensitivity()` | 747 (314) | 2,600 (2,153) | 3: an error, below |

"0" is `identical()`: every bit, attribute, its place, warning and message. Before that, the R code's sums were made
the core's (`mi_sum()`), and compared with the release's by random calls: `moran_i()` differs in 215 of 3,944 calls, by at most
1.1e-14 of the number (no p-value of a permutation test changed); `subject_summary()` and `composition_power()` in none of 2,000 each.
`test_core` has 24 calls with R's numbers (1e-9 of the sum of their sizes), and Python 15 fixtures.

**What was run** (2026-12-30): the build tier with the C program (71,276 results; R 4.3.3); the stored cases and these functions' own tests with
R 4.5.2 and 3.6.3 as well; CTest with `MIECO_SAME_BITS=1` (`core`, `core_exits`, `cli`); `test_core` with the address and undefined-behaviour sanitizers, for
Windows (MinGW, under Wine) and for Arm (QEMU); Python's tests; nf-test for the six new modules, whose snapshots it made; the examples of the help pages and calls
as people write them, in the old package and the new. *Not run:* macOS; Galaxy's tools (`planemo`), which are only as their generator writes them.

### Where the two differ

- `moran_i(style = )`, `alternative`: a choice that is none has mieco's words, not `match.arg()`'s, and is a `mieco_input_error`.
- `da_sensitivity()` with the default pseudocounts, of a table with missing values or of text: base R's error of `if` or `round()` came
  first; now the test's own, "`counts` must not contain NA ...".
- `da_sensitivity()` of a model without covariates (`~ 1`): an error of `data.frame()`'s before; a result without rows now.
- Settings and groups in `...` without a name, or by the start of one, are recorded in the history by their whole names.
- `subject_summary()`: a list as `subjects` is an input error. Columns of `data` without names are called V1, V2, ..., and so can be in
  the result; R's function left them out.
- `geo_dist()`: a missing name of a column says nothing of what the column holds; R stopped with "missing value where TRUE/FALSE needed".

### Found on the way

- `cpus` in a wrapper's `...` went into the core's record of the call, as R's `mieco_begin()` never had it: only `da_sensitivity()` showed it (its result
  is its own; the wrappers' are their methods'). Mended in `mi_frame_begin()`. The parity test hadn't given `cpus`; the validation tier did.
- The rules of a method's arguments (`mieco_check()`, and so the command line) refuse `--zeros` beside `--pseudocount`, which the test itself can't take
  together but `da_sensitivity()` can vary both of. As it was: not changed.
- `data-raw/bindings/common.py` and the generators took an `object` that is a table *or* columns (`space`) as a file only.
- A study (`Dataset`, a moxi file) given to `da_test(test = "lefse", taxonomy = TRUE)` didn't hand over its taxonomy, as R does. Mended
  in the line that `da_sensitivity()` needed (`dataset.c`).
- `composition_power()` warns "NaNs produced" when a pilot's groups vary less than a multinomial, so that Cramer's phi has no value: kept
  as it was. *It should be `NA`, without a word, or with mieco's.*


## The small functions

2026-12-31. Ported from mieco's own R code (MIT, the owner's); no other source was read.

| Functions | File | What they took from R |
|:--|:--|:--|
| the 14 `list_*()` | `call_registry.c` | data frames, `match.arg()`, functions as values. The rows are the schema's (`MI_SCHEMA_ROWS`), so there is no second copy |
| `list_references()` | the same; `references.c`, `references_data.c` | two regular expressions; `sort()`, by the locale |
| `methods_text()` | `call_methods.c`, with its sentences | `format()`, help pages' titles, formals' defaults; `sort()` |
| `alpha_table()`, `da_table()`, `split_level()` | `call_reread.c` | nothing |

- **What stays in R's glue** (`native_read()`, `R/native_call.r`): the core gives a function by its name, and R puts the function there;
  `split_level()` asks the core which level it is, and takes the level's result out itself, so that its formulas keep their environments
  and nothing large is copied; `methods_text()` is given the record alone, and what ran the analyses (`.software`).
- **The registries' source.** The listers read what the installed package was built with, so the schema's generator can't ask them any more:
  `tests/full/schema/registries.r` makes the rows, of R's tables and of `METHOD_INFO` and `METHOD_GUIDE`, which moved there. The order after a
  change to a registry: install, `data-raw/schema_json.r`, install, `data-raw/frame_tables.r`, `data-raw/references.r`, install, `data-raw/cli_schema.r`, the bindings'.
- **A new reference**: `R/references.r` (from which the help pages have it), then `data-raw/references.r`.
- **A new function that returns a result**: a row of `SENTENCES` in `call_methods.c`.
- **Tests:** every value of every argument of the listers (3,474 calls), `methods_text()` of 21,177 results' histories and 52,000 made-up ones, 12,290 tables and
  7,684 levels were compared once with the R code's; `native_reread.rds` and `methods_text.rds` hold some. The listers are held to the registries (`test-registries.r`).
- **Not done:** tools in Galaxy and nf-core (`ABOUT`, `galaxy_tools.py`): none, on purpose. (The `match_*()` functions: next.)


## One method by name

2026-12-31. The ten `match_*()` (`match_metric()`, `match_norm()`, `match_dist_ord()`, `match_count_ord()`, `match_dist_test()`,
`match_alpha_test()`, `match_da_test()`, `match_feature_assoc()`, `match_zero_replacement()`, `match_batch_correction()`), ported from mieco's
own R code (MIT, the owner's); no other source was read.

- **Which method a name is** was in the core already, for the wrappers, with its errors: `mi_match_row()`, `mi_match_da_test()`,
  `mi_match_metric()`, `mi_zero_method()`. The ten ask the same (`call_registry.c`), so a wrapper and its matcher can't differ. New are the matching
  among some of a registry (`mi_match_row_of()`, `mi_match_metric_of()`: `groups`; `div`, `phylo`, ...) and the normalizations that a name
  fits (`mi_schema_norms()`, taken out of `mi_schema_match()`).
- **What it gives of the method** is a row of the schema's, as `list_*(val = "list")` gives it (`one_method()`); `func` is a name, for which R
  puts the function (`native_read()`).
- **They are commands** of both programs, as the listers are: a table of `name` and `value`. They were not until now (`CLI_REASONS`).
- **Gone from R:** `match_name()`, `exact_names()`, `make_haystack()`, `registry_info()` and each registry's own. The tests that no name is
  taken twice have two of them in `tests/full/kernels/utils.r`.

**How it was tested.** 46,540 calls of the old code: every id, name and alias of every registry with every matcher, every beginning of its own,
2,500 misspelt ones each, what is no name (numbers, `NA`, factors, text in other alphabets), and `match_metric()`'s and `match_dist_test()`'s other
arguments, in the C locale and in UTF-8.

| | Calls | Identical | Differing |
|:--|--:|--:|--:|
| `match_metric()` | 13,551 | 12,213 | 1,338 |
| `match_dist_test()` | 8,912 | 8,911 | 1 |
| the other eight | 24,077 | 24,071 | 6 |

"Identical" is `identical()`: the value, or the error's words, class and argument (of an error that lists options, in the C locale: next). 4,072 of the calls
are kept, `native_match.rds`; what is said of each method is held to R's registries (`test-registries.r`).

Of the calls that the other bindings can write, 9,000 in Python and 2,187 by the program in C gave R's result, or its error, every one.

**What was run** (2026-12-31, Linux x86-64, R 4.3.3): the build tier with the C program (75,282 results); 20 files of the validation tier; CTest with
`MIECO_SAME_BITS=1`, and with gcc's address and undefined-behaviour sanitizers; Python's tests. *Not run:* other versions of R, Windows, Arm, macOS; nf-test
and `planemo` (their files didn't change).

**Where the two differ**

- `match_metric(div = NA)` was an error of `match.arg()`'s, against its help; it is both kinds now, as in `list_metrics()`.
- `div`, `phylo`, `weighted`, `int_only`, `true_metric` that are none of their values: the words of `list_metrics()`, an input error; they were base R's ("the
  condition has length > 1", "missing value where TRUE/FALSE needed"). `list(TRUE)` is refused, which was taken as `TRUE`.
- A 1 x 1 matrix of text as the name was an error of `Ops.data.frame()`'s, and is taken as the text.
- Options in an error are in the order of their bytes in every locale, where R's `sort()` went by the locale ("chao_jaccard, chao1" in UTF-8).
- In R's C locale, letters beyond ASCII whose lower case is an ASCII letter (the Kelvin sign) count as that letter, as in UTF-8.

**Found, not changed**

- `match_metric("Chao1")`, the metric's own name, is ambiguous: without its digit it is also an alias of `chao_jaccard`. (`"chao1"` is the id, and
  `alpha_div(x, "Chao1")` looks among alpha's only.) *An exact name with its digits first, as `match_da_test()` has it.*
- `match_norm()` doesn't give `negative`, though its help, and `list_norms("list")`, have it. *Give it.*
- `match_metric(NA_character_)` says "missing value where TRUE/FALSE needed", as `alpha_div()` does; its nine siblings say "must not be NA". *Say so too, in
  `mi_match_metric()`.*


## What is left

### `alpha_gam()` and `ord_surface()`

They call mgcv, which is GPL: its source must not be read, and was not. What a core version would take, from the papers that mgcv's
help cites (Wood 2003, thin plate regression splines; 2011, REML by P-IRLS; 2013, p-values of smooths; Wood, Pya and Saefken 2016,
the extended families; Wood 2017, the book):

1. **Bases and penalties**: thin plate regression splines in one and two dimensions (the default, `bs = "tp"`: a truncated
   eigendecomposition of the radial basis with its null space), cubic (`"cr"`, `"cc"`), random effects (`"re"`), `by =`, tensor products
   (`te()`), shrinkage (`"ts"`, `select = TRUE`), and the constraints that make smooths of one model identifiable.
2. **Fitting**: penalized least squares, and P-IRLS for the Poisson, Gamma, beta, negative binomial (its theta estimated) and Tweedie families;
   the smoothing parameters by Newton steps on REML, ML or GCV, which needs the derivatives of the fit in each. This is the bulk.
3. **Inference**: effective degrees of freedom, the Bayesian covariance, the tests of smooths (a statistic of fractional rank, whose
   null distribution is a weighted sum of chi-squares), the test of a random effect, `AIC` with its correction.

Some 3,000 to 4,000 lines of C. The numbers would not be mgcv's to the digit: where a search stops, and the choice of a basis's
signs, are its own. Data with an answer (a well determined smooth) could agree to about 1e-6 in fitted values.

*Recommendation:* **leave both to R.** In the other bindings `alpha_test(test = "gam")` says that the core has no `alpha_gam()`. What
users of Python and the command line would miss most is a smooth of time or of pH for one alpha metric. If one asks, a small
function of the core's own (a Gaussian model with cubic splines and random intercepts, by REML, under a name that isn't `alpha_gam`) is
the first tenth of the work, can be written from the papers and tested against mgcv's output, and doesn't have to match it.

### `split_run()`

R's own is now needed by three kinds of call: `alpha_gam(split = )`, `ord_surface()` of a split ordination, and `alpha_*(x ~ g, split = )`,
whose left side only R can look up. It turns on what only R has: the frames of the function that called it, `substitute()`, `sys.call()`.
It does not fit the core, which has its own (`frame_split.c`). *Recommendation:* evaluate the left side of `x ~ g` in the binding
(`native_sides()` does it already for `alpha_test()`), and then cut `R/split.r` to what the two mgcv functions need: some 600 of its 1,800 lines, with
no change for a user. Not done here: the registry `SPLIT_FNS` in the same file is the source of the core's table, and
its help pages are made from it, so it wants a pass of its own.


## Open decisions, each with a recommendation

1. **A module and a tool for `da_sensitivity()`**: in Galaxy as an option of each test's tool ("try other settings"), rather than a tool of its own. *When someone asks.*
2. **`geo_dist()`'s example**: the study of the bindings has no longitudes and latitudes, so its help in Python has no example and nf-core no module. *Add two columns to
   `example_study.py` at its next change*: every snapshot of it changes with them.
3. **`da_sensitivity(~ 1)`**: a result without rows says little. *An input error that the model has no covariate*; not changed, for it is no longer a crash.
