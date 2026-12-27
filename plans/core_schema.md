# The schema, the check of a call and the resolving of its arguments, in the core

**Status:** built, 2026-12-27. Roadmap A5 of [core_library.md](core_library.md).
What the schema *says* is in [fn_schema.md](fn_schema.md) and `?mieco_schema`; this is
where it is held and what reads it.

`mieco_schema()`, `mieco_check()` and `mieco_resolve()` are the C core's, one
implementation for R, Python (`mieco.schema()`, `.check()`, `.resolve()`) and the
command-line program in C (`mieco schema`, `mieco check`, and the check before each
command). R's evaluator (about 2,900 lines) and the program's own port of it
(`src/cli/rules.c`, most of `src/cli/schema.c`) are gone.


## Where it is

| What | Where |
|:--|:--|
| The source: what each argument is, per name and per function; rules, needs, results | `tests/full/schema/specs.r` (was `R/schema_specs.r`) |
| What makes an entry of them, of `formals()`, the registries and the help pages | `tests/full/schema/entries.r` |
| What writes the entries: for the core, as `schema.json`, and their shape and version | `tests/full/schema/core.r`, `json.r`, `shape.r`; `load.r` loads all |
| **The command that writes them** | `Rscript data-raw/schema_json.r` |
| The entries as the core holds them | `src/core/schema_data.c` (generated) |
| The core's interface | `src/core/mi_schema.h` |
| Reading the entries; methods by their names | `src/core/schema_read.c` |
| What is known of the data; one value; conditions and rules; a split; a whole request; messages | `src/core/schema_facts.c`, `schema_values.c`, `schema_rules.c`, `schema_split.c`, `schema_resolve.c`, `schema_words.c`; `schema_ask.h` for them all |
| By name, for the bindings: `.schema`, `.check`, `.resolve`, `.schema_functions`, `.schema_arg`, `.schema_takes`, `.schema_match`, `.kind_functions`, `.check_value`, `.condition` | `src/core/call_schema.c` |
| R, Python, the program | `R/mieco_schema.r`, `R/mieco_resolve.r`; `python/mieco/_schema.py`; `cli_check_args()` in `src/cli/schema.c` |

**After a change** of an export's arguments, a spec, a registry, or the help text
on an argument: install, `Rscript data-raw/schema_json.r`, install again (then
`data-raw/cli_schema.r` and `data-raw/bindings/`, as before).
`tests/full/build/test-schema_json.r` fails until that is done: it makes the entries
anew and compares them with `mieco_schema()`, field by field, and with the file.

**Why the source is not in `R/`.** Nothing in the package reads it any more: what
R's own functions asked of it (the limits of `check_limits()`, the norms that a metric
takes, `list_methods()`'s computed columns) they ask of the core (`schema_spec()`,
`spec_min()`). It lies in `tests/full/`, as the text of `schema.json` did, because the
tests that hold the schema to the functions need it wherever they run, `data-raw/`
not being in the package that CI checks.

**The form of the data.** An entry is text that reads back as the same R value, integer or
double, one value or several, NULL or missing (`tests/full/schema/core.r` has the
notation). Each distinct argument (1,658 of 4,000) and each registry's row (235) is
there once. A call reads the entries that it needs: there is no state between calls.
0.7 MB in the library. In the tarball, compressed: the entries 137 KB and the code that reads
them 43 KB; the R code went from 85 KB to 20 KB (6,208 lines to 1,180). In all, the tarball grew
by 0.12 MB, to 5.76.


## What `mieco_check()` finds, and what only running finds

The line is the **summary of the data**: `mieco_check()` has the arguments, and of the data
what `mieco_data()` can say in a few numbers (or the metadata itself). So it finds

- everything about an argument alone: its name, type, number of values, limits, choices,
  whether `NULL` or `"auto"` will do, a formula that can't be read or holds what the
  function doesn't take;
- everything between arguments: the entry's and the method's rules, the design that a
  wrapper's method takes;
- of the data, what a column's class, levels, samples per level, missing values and the
  columns constant within it settle; the columns, levels, features and ranks that are
  there; the numbers of samples and features; whether there is a tree; whether the
  table holds counts; whether a split leaves a level with a result.

It leaves to the function

- **what needs the table**: a sample without counts, a feature that is constant, names of
  samples that don't match, a filter that leaves nothing, a singular covariance;
- **what needs all the metadata at once**: aliased covariates, a design of deficient rank,
  a random effect confounded with a fixed one;
- **arguments that are objects** (`r_only`): that `dm` holds distances, that `tree` has the
  features. Whether they are *given* is known from `supplies`;
- **what is found on the way**: no convergence, all-zero groups after rarefying.

A fact that the summary lacks is never a problem: a condition about it holds. The
handlers' own first checks are kept, for callers that don't check first; the drift tests
(`test-mieco_schema.r`, `test-schema_choices.r`, `test-schema_needs.r`) run the functions
beyond each limit and need, and fail where the two disagree.


## `schema_version`

A whole number, 1 now, in every entry (`mieco_schema("bray")$schema_version`) and once in
`schema.json`. It is not a member of `mieco_schema()`'s list, whose names are the
functions'. The rule, in `tests/full/schema/shape.r` and `?mieco_schema`: it changes when a
field is added, taken out or renamed; when one holds another type, or several values
where it held one; when there is a new word for `type` or in `forms`. Not when a function,
argument, choice, rule, row or text is added. The shape is stored
(`tests/full/expected/schema_shape.txt`, a line per field); a test fails when the schema
has another, and `data-raw/schema_json.r` doesn't write a new one under the old version.


## Findings as data

A problem of `mieco_resolve()` had `arg`, `message` and `type`; it has, after them, **`code`**
(`?mieco_resolve`, "Codes": 32 words that don't change with the wording or with `labels`)
and, where it is about any, `columns`, `levels` and `features`. `mieco_check()` still
returns the arguments, or fails with the first problem; the error now has these fields too, and
`problems`, all of them. Nothing that was there moved.

The command line's JSON has the same fields under the same names: in the `problems` of
`mieco check`, and in an error of `--messages json` that comes from the check
([cli.md](cli.md)). Its messages lacked `code`, `levels` and `features`, which were added
there; `samples` it had, and no check of a summary can name one.


## Parity

Against the R code of `98e2cac6`, before it went:

- `mieco_schema()`: identical for all 391 functions, `schema_version` aside, types and all.
- `mieco_check()` and `mieco_resolve()`, the whole answer by `identical()`: 14,000 random calls
  of every function (half of them of wrappers and the models), with 17 states of the data,
  good and bad values of every type, `kind`, `supplies` and `labels`; and 1,668 plots of
  304 results. `mieco_resolve()` and `mieco_check()` differ in 52 and 34 of the 4,000 that hold
  the oddest values, in 11 and 10 of the other 10,000, and in one of the plots, all as below. 2,843 of the random calls are stored with the old
  answers (`tests/full/expected/schema_calls.rds`), and `test-schema_calls.r` compares; 476 of
  them, as JSON, Python's `test_schema.py`.
- The two command-line programs: no difference in the shared commands
  (`test-cli_c.r`), as before, now with one check.

**Where they differ from before, and why:**

1. *Values that no argument can take* (a complex number, a call, a function where a word is
   asked for): refused as before, but the message can't show them ("not \"1+2i\""), and a
   call isn't counted as several values. The core has no such type.
2. *A formula* where a choice is asked for is one of these: `not "~", "status"` is gone from the
   message. *A list of vectors* is shown as its values, not as R code (`c("y", "z")`).
3. *A complex vector as values per sample*, and *an index of a feature above 2^31 - 1*
   (which became `NA`), were accepted, and are refused.
4. *Four kinds of request stopped* with an error of R's own ("cannot coerce type 'builtin'",
   "arguments must have same length": a `split` given as values with `groups` as a
   column's name) *or a warning*, though `mieco_resolve()` is not to stop: they have an answer.
5. *The order of the functions* (`names(mieco_schema())`), and of a plot's `kinds`, is that of
   the letters' codes, no longer the session's language's.


## Tests

| | |
|:--|:--|
| The entries, the file and the shape are as the sources make them | `build/test-schema_json.r` |
| What a condition, a value, a rule says; every function's limits and needs | `build/test-schema_*.r`, `test-resolve_rules.r`, `test-mieco_{schema,check,resolve}.r`, and their twins in `validation/` |
| The old code's answers; the codes | `build/test-schema_calls.r` (`data-raw/schema_calls.r` shows and stores what a meant change changes) |
| atima | `build/test-atima_contract.r` |
| Python, against the file and R's answers | `python/tests/test_schema.py` |
| The core alone, on every platform and with the sanitizers | `test_schema()` in `src/core/tests/test_core.c`; `src/cli/tests/run_cases.py` |

Once, not kept: the 476 calls of Python's test, each damaged 24 times at random (any value in any
place), under the address and undefined-behaviour sanitizers: an answer each time.


## Speed

In ms, this machine, before and after:

| | Before | After |
|:--|--:|--:|
| `mieco_schema()`, the first time in a session | 11,560 | 42 |
| ... again | 0.8 | 0.0 |
| `mieco_check()` of `da_test()`, 100 samples | 1.6 | 1.1 |
| ... of `alpha_lm()` with a formula | 2.2 | 0.25 |
| ... with metadata of 5,000 samples and 150 columns | 49 | 6 |
| ... with its summary | 3.0 | 2.4 |
| `mieco_resolve()` of `da_test()` | 10.4 | 2.6 |
| ... of `beta_div()` | 57 | 2.4 |
| 4,000 random calls: `mieco_resolve()`, `mieco_check()` | 29,500; 7,600 | 3,800; 1,900 |


## atima

`tests/full/build/test-atima_contract.r`: what atima (569498f) calls and what it reads of the
answers, as expectations, for each of the 85 functions of its pages' 79 steps; its header says how to
refresh it (`data-raw/atima_contract.r`). atima calls `mieco_schema()`, `mieco_resolve()` and
`mieco_data()`; not `mieco_check()`.

What it could do with the new fields, when the owner wants:

- `R/result-notes.R`, `plots_words()`: matches the words "must be the same in all the samples of
  each of" and takes two columns out of the message by a pattern: `code == "column_varies"`,
  whose `columns` are these two.
- `R/split.R`, `split_need_entry()`: matches "both use": `code == "split_column"`.
- `R/needs.R`, `needs_no_metadata()`: matches "column|variable" in the message: a finding with
  `columns`, or `code` `missing` of an argument whose type is `samples`.
- `R/schema.R`, `mieco_schema_hash()`: serializes the whole schema to know that it changed;
  `schema_version` tells the browser's code that its *shape* did, which the hash can't.
- `R/mieco-calls.R` guards against `mieco_resolve()` running text as R code (its `REVAMP.md`,
  2026-12-24). The core reads a formula and has nothing to run it with; of the texts tried, the R code
  of `98e2cac6` ran none either. A model that calls a function on the *left* of its `~`
  (`(f()) ~ x`) is still `ok`, as before, so atima's own check must stay for what a worker is given.


## Left, and open decisions

1. **`mieco_data()` is still R's** (it reads objects; its `constant` is R code). Python takes the
   metadata itself, or a summary made by hand. *Recommendation: move the summary of a table and
   metadata into the core with the first Python form that needs it.*
2. **`schema.json`** stays in the repository and in the Python package, where only the QIIME 2
   plugin reads it, for the registries and references. *Recommendation: leave it until
   `list_references()` is native, then drop it from the wheel.*
3. **The command-line program's own table of arguments** (`src/cli/schema_data.c`, 0.36 MB) has what
   the core has too (types, choices, help): it is kept for the help's texts and flags.
   *Recommendation: read the core's (`mi_schema_takes()`) once `plot_*` commands are in.*
4. **`list_methods()` and the other listers** could give the core's rows. *Recommendation: with
   the registries' own move.*
5. **`inst/schema/` isn't in the package that `R CMD build` makes** (its size), and atima's test
   of the browser's conditions reads `system.file("schema", "conditions.json")` from an
   installed mieco. *Recommendation: let `conditions.json` (3 KB compressed) in.*
