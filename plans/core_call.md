# `mieco_call()`: every function by name, natively

**Status:** being built (2026-12-25), on the owner's word. Part of
[core_library.md](core_library.md) (its order, step 4); read that plan's
"Review and revised approach" and "How a file moves into the core" first,
and [cli.md](cli.md) for result files and call records, which this plan
gives a second, native, maker.

**What it is.** One entry point in the core,
`mieco_call(fn, args, pool, &result)`, that runs a mieco function from its
arguments to its finished result, the same result that the R function
returns, attribute for attribute: values, names, class, `method`, and
`.mieco` (fn, kind, title, plots, norm, history). A binding then needs one
routine that turns its objects into nodes and back, and nothing per
function.

**What it is not, yet.** Only functions whose every step is already C can
be native: the R function is `mieco_begin()`, `validate_args()`, one
`.Call` and a result wrapper. The pilot is those: the alpha and beta
diversity metrics, UniFrac, then rarefaction and ordination of distances.
A function with formulas, model fits or R's own statistics waits for the
stages of core_library.md that move those.


## The pieces

| What | Where |
|:--|:--|
| The public interface: nodes, pools, `mieco_call()`, `mi_call()` | `src/core/mieco_api.h` |
| Nodes and pools | `src/core/value.c` |
| The table of functions, `mi_call()`, `.echo` and `.fail` for bindings' tests | `src/core/call.c`, `call.h` |
| `mieco_call()` (the guard around `mi_call()`) | `src/core/standalone.c` |
| The frame of a call: arguments, checks, history, stamping a result | `src/core/frame.c`, `frame.h` |
| Tables, trees and distances from nodes | `src/core/frame_inputs.c`, on `ecomatrix.h` (a count table from plain arrays) |
| The functions, by family | `src/core/call_alpha.c`, `call_beta.c`, ... |
| R's binding of it | `src/mieco_call.c` (`C_mieco_call`), `R/native_call.r` |
| Python's | `python/` |


## Nodes

A node (`mi_node`) is a value as R has it: a typed array and R's
attributes, in order. It is the node of a result file (cli.md, "Nodes"),
in memory. `mieco_api.h` says how a matrix, a factor, a data frame and a
`dist` are written. Missing values are R's bit patterns.

Inputs that are not plain arrays:

- **A count table** is one of:
  - a double or integer node with `dim` and maybe `dimnames` (R's
    matrix, column by column);
  - a list node of class `dgCMatrix` with elements `i`, `p`, `x`, `Dim`
    and `Dimnames`, named as the Matrix package's slots are (compressed
    columns, 0-based). R's binding makes it from the S4 object; Python's
    from SciPy's `csc` (and from `csr`, transposed: `.margin`, below);
  - the same for `dgTMatrix` (`i`, `j`, `x`, `Dim`, `Dimnames`: triplets,
    0-based, in any order, repeats summed) and `dgeMatrix` (`x`, `Dim`,
    `Dimnames`: dense), and slam's `simple_triplet_matrix`, which is a
    list already;
  - a vector without attributes but `names`: one sample's values.
  Whatever else R's functions take (phyloseq, rbiom, moxi objects, a data
  frame) is R's binding's to turn into a matrix before the call, with
  `validate_counts()` itself (`native_counts()`, `R/native_call.r`).
- **What a binding says of a table it made**, in attributes of the node
  that begin with a dot. The history must show the call as the user made
  it, not as the binding passes it on:
  - `.margin` (1 or 2): where the node's samples are, whatever the
    argument `margin` says. **A binding that transposes must use this, and
    not change `margin`,** which history records when it isn't the
    default: a C-ordered NumPy array or a `csr`, as here; an rbiom object
    in R. (`margin` is then not checked, as R's functions don't for such an
    object: leave `.margin` out when the user's `margin` is neither 1 nor
    2, and the core says so);
  - `.given`: the value that history keeps in place of the table's name,
    when the table was made from a short vector (`step_value()`);
  - `.mieco`: the record that the original carried.
- **A tree** is a list node of class `phylo`: `edge` (an integer matrix),
  `edge.length`, `Nnode`, `tip.label`, as ape has them. A table may carry
  one, as its attribute `tree`: it is used when the argument is NULL.
- **Metadata** is a data frame node.
- **A mieco result** given as an argument (a `dist` to `pcoa()`) is its
  node, `.mieco` included: its history becomes the new result's.


## The frame of a call

R's functions share a skeleton, and the core's handlers share its twin.
Each line of the R function has one line in the handler:

```r
shannon <- function (counts, margin = 1L, cpus = n_cpus()) {
  mieco_begin('shannon')
  norm <- 'percent'
  validate_args()
  alpha_values_result(.Call(C_alpha_div, ADIV_SHANNON, counts, margin, norm, cpus, NULL), 'shannon')
}
```

- **Arguments by a table per function** (`mi_arg_t`: name, type, default),
  in the R function's order, written by hand beside the handler. A test of
  the R package compares every native function's table with
  `mieco_schema()`: names, order, defaults. So the table can't drift from
  the R function, as the schema can't.
- **`mieco_begin()`** becomes `mi_frame_begin()`: the step of the history
  (`fn`; `args`, the arguments given a value other than the default, when
  small; `omitted`, the other arguments given; `inputs` and `prior`, the
  histories of results among the arguments; `norm`). Follow
  `mieco_begin()`, `step_value()`, `step_is_default()` and
  `step_history()` in `R/mieco.r` line by line: what counts as small, as
  default, and the order of the fields.
- **`validate_args()`** becomes one check per argument name, shared by all
  functions that have the argument, in `validate_args()`'s order (counts,
  norm, pseudocount, margin, then the rest by name). **The same messages,
  word for word, with the same `arg`**: they are part of what atima and
  the tests read. Limits come from the function's table, as R's come from
  `PARAM_SPECS`.
- **The result wrapper** (`alpha_values_result()`, `dist_result()`,
  `new_mieco()`, `mieco_stamp()`) becomes `mi_stamp()`: the class, the
  `.mieco` list with its fields in R's order, the title from the metric's
  name (a table in C of the registry rows the native functions need:
  id, name; the same test compares it with `list_metrics()`).
- **Warnings** (`warn_unrooted()`) are `mi_warning()`, with R's words.
- **`cpus`:** the default is `n_cpus()`, which is R code over
  `src/core/cpus.c`; the core gets the same rule.

What a handler must not do: reorder or redo arithmetic. It calls the
kernel that the R glue calls, with the same arguments.


## The frame, as built

What the author of a handler needs to know (`src/core/frame.h` has the
declarations). A handler is its R function, line for line:

```c
static mi_node *run_chao1 (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "chao1", args);       // mieco_begin('chao1')
  mi_frame_norm(&f, NORM_NONE);            // norm <- 'none'
  mi_validate_args(&f);                    // validate_args()
  mi_assert_integer_counts(&f);            // assert_integer_counts()
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_CHAO1, f.bias_corrected), "chao1", NULL);
}
```

**To add a function:**

1. Its table of arguments (`mi_arg_t`), in the R function's order, and a
   row in its family's table (`FNS_ALPHA`): name, handler, arguments. A
   new family is declared in `call.h` and listed in `call.c`'s `FAMILIES`.
2. A check for each argument name that has none yet: a function in
   `frame.c`, a row in `CHECKS` (counts, norm, margin, then by name, as
   `validate_args()` goes), and a field of `mi_frame_t` for the value that
   it leaves. Limits go in `LIMITS`. An argument without a check is an
   error at the first call.
3. Its name in `METRICS` (`frame.c`), if it is a metric.
4. Nothing in the tests, for a metric: they go through
   `native_functions()`. New arguments need a value other than the default
   in the table `other` of `test-native_call.r`.

**What happens where:**

- **`mi_frame_begin()`** finds the arguments by name (an unknown one is an
  input error), notes which were given, and records what history will say:
  `f.kept` (`args`), `f.omitted`, `f.inputs`, `f.prior`, `f.prior_norm`.
  The step is written only by `mi_new_mieco()`, so that a check can still
  add to it, as `say_auto()` does in R for a value that "auto" chose.
- **`mi_validate_args()`** leaves the values in the frame: `f.margin` (the
  table's own, when it has one), `f.cpus` (no more than allowed), `f.q`,
  `f.tree`. Read those, and not the arguments' nodes.
- **`mi_table_matrix()`** builds the `ecomatrix_t`, and
  `mi_table_by_tip()` the one whose features are the tree's tips, in the
  tree's order: what `validate_tree()` does to `counts`. Both
  `safe_malloc()`, so the handler's kernel function starts with
  `init_n_ptrs()` and ends with `free_all()`, as the R glue does.
- **`mi_new_mieco()`** is `new_mieco()`: the class, and `.mieco` with its
  fields in R's order. Attributes set before it come before the class, so
  set them in the order that the R function does.

**Memory.** A result's nodes are made in `mi_result_pool()`; a node of the
arguments that goes into the result (names, a history) passes through
`mi_result_node()`, which copies it when the result outlives the call.
Everything else is `mi_alloc()`'s, or `mi_text()`'s for text.

**Errors** are raised on the main thread only. A kernel that calls R's
maths library from its threads would raise "no maths library" there when
it runs outside R, so call the function once before (`run_brillouin()`).
**`brillouin()` works only in R** until stage "Distributions" writes
`lgammafn()`: elsewhere it is an error that says so.

**An input error with a class of its own** (`mieco_norm_error`) is
`mi_class_error()`: R's binding makes the condition of that class, and
others ask `mieco_error_class()`.

**`cpus`.** R's binding passes `cpu_limits()` with each call
(`set_cpu_limits()`), so R's options count. Otherwise `cpu_limits()` of
`src/core/cpus.c` reads the machine, `R_MIECO_CPUS`, `MC_CORES` and the
schedulers' variables (Slurm, PBS, LSF, SGE, PJM); parallelly's settings
and the files of SGE and HTCondor stay R's.

**For the bindings' tests**, beside `.echo` and `.fail`: `.args` (a
function's table: `name`, `required`, `default`), `.limits` and
`.metrics`. A binding can make its signatures from `.args`.

### What the next families need

- **Beta metrics.**
  - **`clust`** runs `stats::hclust()`, which is not in the core. Until it
    is, no beta metric is native: there is no partly native function.
  - `norm` as an argument: `validate_norm()` uses `match.arg()`, so its
    error is R's own, in the session's language and quotes. Give it
    `match_norm()`'s words first (a change to the R package), then a check
    here. The frame has the gate and the record (`mi_new_mieco()`'s
    `norm`).
  - `pseudocount = "auto"`: `say_auto()` prints a line and signals a
    condition of class `mieco_auto`. That needs a hook, and adds the value
    to `f.kept`.
  - Warnings with a class and samples (`mieco_invalid_distances`,
    `dist_values_check()`): `mi_warning()` has neither.
  - `pairs` given as a function is evaluated by the binding, before the
    call.
  - `hellinger()` and others compute on the finished `dist` in R
    (`sqrt()`, `2 *`), which keeps its attributes: do the arithmetic in
    the kernel function, and set `Size`, `Diag`, `Upper`, `Labels` in the
    order of `src/beta_div.c`.
- **UniFrac:** `f.tree`, `mi_table_by_tip()`, `mi_tree_nodes()` and
  `mi_warn_unrooted()` are what it needs, besides `clust` and `pairs`.
- **`alpha_div()`** calls every alpha metric, and four are not native:
  `mpd()`, `mntd()` and their weighted forms, whose tree is cut to the
  table's taxa in R (`philr_tree()`). It waits for them. (Its result is
  the metric function's own: `fn` and `history` say `hill`, not
  `alpha_div`.)
- **`pcoa()`:** its `split` runs an analysis per level, in R; `dm` may be
  a matrix, or a `dist` that `clust` reordered, which `dist_vector()` puts
  back. The history of `dm` becomes `f.prior` as it is.


## Parity is the test

`R/native_call.r` has `native_call(fn, ...)` (not exported: for tests and
for a later switch of the R functions to the core), which turns R's
objects into nodes, runs `mi_call()` and turns the result back.
`tests/full/build/test-native_call.r` and its validation twin then hold
the native functions to R's:

- `identical(native_call('shannon', counts = m), shannon(m))` for every
  native function, over dense and sparse tables, both margins, integer
  and double counts, each argument at its default and away from it, with
  and without names: the whole object, `.mieco` and all;
- the same error for the same bad input: condition class, message, `arg`,
  `samples`;
- the same warnings;
- the drift tests above, and `mieco_version()` against `DESCRIPTION`.

**Where the two differ, and why.** Each is written as a test that says so:

- An unknown or repeated argument, or one without a name: R's evaluator
  refuses the first two before the function runs, in its own words.
- `ace(cutoff = )` above 2^31 - 1: refused natively; the R function warns
  and gives its C code `NA`.
- A complex or raw table: nodes have no such type, so it is refused as any
  bad `counts` is; the R function fails later, with "Input must be
  numeric".
- Counts above about 2^63, where whole numbers are asked for: R's `%%`
  warns of "loss of accuracy in modulus", from a size that depends on R's
  version. The values are the same.
- A tree that is none (its edges reach a node twice, or its numbers don't
  add up): refused natively; the R function gives it to its C code.
- Titles write `q` and `theta` as `format()` does with R's default
  options. The R functions follow the session's `options(digits = )`,
  `scipen` and `OutDec`.

A function is listed as native (`mieco_has()`) only when all of this
holds for it. There is no partly native function.


## Python

`pip install git+https://github.com/cmmr/mieco` builds the core into one
extension module. Layout as in core_library.md: `pyproject.toml` and
`CMakeLists.txt` at the root, the package in `python/mieco/`, its tests in
`python/tests/`.

- **Stable ABI** (`abi3`, Python >= 3.9) and the buffer protocol, never
  NumPy's C interface: one wheel per platform. NumPy is needed at run
  time, as a Python package; pandas and SciPy are used when they are
  there, and never required.
- **One routine each way**, node to and from Python:
  - a C-ordered 2-d array is passed without a copy as the transposed
    matrix, with `.margin` saying where its samples are ("Nodes"); a
    Fortran-ordered one as it is;
  - a pandas data frame of counts gives its index and columns as names;
  - SciPy's `csc` and `csr` become `dgCMatrix` nodes without a copy of
    their values;
  - a result is a `mieco.Result`: `.values` (an array, a copy), names,
    `.kind`, `.title`, `.fn`, `.history`, `.attrs` for the rest, a
    `to_frame()` like `as.data.frame()` when pandas is there, and
    `save(path)` / `mieco.read_result(path)` in the format of cli.md, so
    that a result made in R or on the command line opens in Python and
    the other way.
- **A function per native function**, made at import from
  `mieco_function()`: `mieco.shannon(counts, margin=1)`, with its
  signature and help from `schema.json`, which the package carries.
  `mieco.call(fn, **args)` is the same by name.
- **Errors** are `mieco.InputError` (with `.arg` and `.sample`) and
  `mieco.Error`; warnings are Python's; Ctrl-C stops a call (the
  interrupt hook); the GIL is released while the core runs, and the
  core's lock makes calls from several threads take turns.
- **Tests** read result files that the R package wrote
  (`python/tests/data/`, made by `python/tests/make_data.r` through the
  command line): the same call in Python must give the same file, byte
  for byte where the format fixes the bytes.
- **Windows:** MinGW-w64 (UCRT), as for the core.


## Order

1. The interface, nodes, `mi_call()`, `.echo` (done 2026-12-25).
2. The frame, the R binding and its parity tests, with the alpha metrics
   that take no tree (done 2026-12-24).
3. In parallel with 2: the Python package, against `.echo` and `.fail`
   first.
4. The alpha metrics with a tree (done 2026-12-24); `alpha_div()`, after
   `mpd()` and `mntd()`; the beta metrics, `beta_div()`, UniFrac ("What
   the next families need").
5. Then by demand: `rarefy()`, `pcoa()`, the tests on distances that have
   no formula.


## Progress

- 2026-12-25: `mieco_api.h`, `value.c`, `call.c`, `call.h`, `mieco_call()`
  in `standalone.c`; checked in `src/core/tests/test_core.c`, also under
  the address and undefined-behaviour sanitizers.
- 2026-12-24: **the frame, R's binding and 28 alpha metrics** (all but
  `mpd()`, `mntd()` and their weighted forms). Count tables are made from
  plain arrays in the core (`ecomatrix.h`), which R's glue now uses too:
  8,428 `.Call()` results over every table class and `norm` are identical
  before and after. Each native function's result is `identical()` to its
  R function's, the order of attributes included.
  - **Bugs seen in the R functions, not fixed here:** `ace()` reads
    outside its memory, a crash, for a count or a `cutoff` of 2^31 or more
    (the native `ace()` shares the first, which is the kernel's);
    `fisher()`'s search may never end when `digits` asks for more places
    than a double has (`digits = 10` with a large index).
