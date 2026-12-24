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
| Tables, trees and distances from nodes | `src/core/frame_inputs.c` |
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
    from SciPy's `csc` (and from `csr` by swapping the margin).
  Whatever else R's functions take (triplets, slam, phyloseq, rbiom, moxi
  objects, a bare vector) is R's binding's to turn into one of these two
  before the call, as `validate_counts()` does now.
- **A tree** is a list node of class `phylo`: `edge` (an integer matrix),
  `edge.length`, `Nnode`, `tip.label`, as ape has them.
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
- the same error for the same bad input: condition class, message, `arg`;
- the same warnings;
- the drift tests above, and `mieco_version()` against `DESCRIPTION`.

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
    matrix, with the margin swapped; a Fortran-ordered one as it is;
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
   that take no tree.
3. In parallel with 2: the Python package, against `.echo` and `.fail`
   first.
4. The alpha metrics with a tree, `alpha_div()`; the beta metrics,
   `beta_div()`, UniFrac.
5. Then by demand: `rarefy()`, `pcoa()`, the tests on distances that have
   no formula.


## Progress

- 2026-12-25: `mieco_api.h`, `value.c`, `call.c`, `call.h`, `mieco_call()`
  in `standalone.c`; checked in `src/core/tests/test_core.c`, also under
  the address and undefined-behaviour sanitizers.
