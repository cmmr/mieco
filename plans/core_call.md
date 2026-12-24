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


## Python, as built

2026-12-24, step 3 of the order. [python/README.md](../python/README.md)
has the rules for users: types, missing values, errors. Here is what was
decided and why.

| What | Where |
|:--|:--|
| The extension module: nodes as tuples, the call, the hooks | `python/mieco/_core.c` |
| `Node`, NA, nodes as plain Python | `_node.py` |
| NumPy's, pandas' and SciPy's objects as nodes | `_convert.py` |
| `mieco.call()`, the swapped margin, a function per native function | `_call.py`, `_schema.py` |
| `Result` | `_result.py` |
| Result files | `_file.py`, `_numbers.py` |
| The version, from R's to Python's | `_version.py`, `pyproject.toml` |

**The C is thin, and the conversion is Python.** `_core.c` turns nested
tuples `(type, values, attributes)` into nodes and back, and nothing in it
knows of a data frame or a margin. What needs judgement (dtypes, pandas'
missing values, which table can be turned) changes often, needs libraries
that may be absent, and costs nothing in Python, as the arrays themselves
are never touched there.

- **The buffer protocol through `PyObject_AsReadBuffer()`.** `Py_buffer`
  and `PyObject_GetBuffer()` joined the stable ABI only in Python 3.11, so
  3.9's stable ABI and "the buffer protocol" are at odds. The older function
  is in the stable ABI of every version (3.13's headers dropped it; the ABI
  keeps it), but lets go of the buffer at once. So a `memoryview` is made,
  which holds the buffer until the call is over, and asked for the address.
  abi3audit finds nothing newer than 3.9. When 3.11 is the oldest Python
  supported, use `PyObject_GetBuffer()`.
- **A table that lies row by row** is given as the transposed matrix with
  the other `margin` only to a function that takes one table of counts and a
  `margin`, and whose result is `alpha` or `dist`: the result is then the
  same. Two things follow:
  - the core records the margin it was given, so the binding puts the
    caller's back in the last step of `history` (`restore_margin()`);
  - an error may speak of rows and columns, so a call that fails is made
    again with the table as given, copied, and that error is raised.
- **`mieco.call()` always returns a `Result`,** also for a list or one
  number. The node inside it (`.node`) loses nothing; `.values` is a
  convenience and may (a list of one string and a string look the same).
- **Missing values.** An NA among doubles is R's own NaN, bit for bit, and
  `mieco.is_na()` tells it from others. Integers and logicals with missing
  ones are masked arrays, since INT_MIN would be taken for a number. In what
  pandas gives, NaN is NA, as pandas means it, but not in a table of counts,
  which is passed uncopied.
- **Numbers take the type of the argument** in the schema: Python writes `1`
  for R's `1` and `1L`. `hill(x, q=1)` then has the history that R and the
  command line give it.
- **A lock in Python around the core's.** A thread that waits for the core's
  lock can't be interrupted, and one that waits for Python's can. It also
  covers the making of nodes, for the reason given below (`mi_call_depth`).
- **Interrupts** are looked for 20 times a second at most: each look needs
  the GIL, which another thread may hold for 5 ms. A signal's handler that
  raises another exception ends the call with that one, and one that calls
  mieco gets a `RuntimeError` in place of a deadlock. The exception ends the
  call whatever status the core gives, since the kernels that free memory of
  their own first report an interrupt as an error (`mi_error("Interrupted.")`).
- **The version:** 0.1.0.9000 is 0.1.0.post0.dev9000, which Python sorts
  after 0.1.0 and before 0.1.1, as R does.
- **`.Rbuildignore` must not list `^build$`:** R keeps files of its own in
  `build/` in the tarball (the index of the vignettes). A CMake build
  directory of that name at the root would therefore go into a tarball made
  there; build elsewhere, or from a clean clone.

**What differs from the plan above:**

- A result file written in Python has no `call` (a record of files, which a
  call in Python hasn't) and no `methods` (`methods_text()` is R's). R reads
  it all the same, and `.mieco` has the history. One read from a file keeps
  both, and is written back byte for byte.
- The tests of parity compare everything but those two members. They take
  each call from the `call` member of a file that R wrote, so a new fixture
  in `make_data.r` is a new test, and a function that becomes native is
  tested without an edit.
- `to_frame()` has the tables of alpha diversity, distances, count tables
  and data frames; others say that they have none yet.

**What the core's interface could give** (nothing is worked around but as
said above):

- `value.c`'s `mi_pool_alloc()` reads `mi_call_depth` to tell whether a
  call runs. That is one variable for all threads, and an error leaves it
  above 0 until the next call. Without memory, a binding that makes nodes
  then jumps into another thread's call, or, after a failed call, aborts.
  `mieco_call()` should set it to 0 when it returns, and it should be the
  thread's own.
- A node for a matrix that lies row by row (a flag, or an attribute that
  only the core sees) would end the business with the margin.
- A status for memory, so that Python can raise `MemoryError`.

**Open decisions,** each with a recommendation:

1. **Names for sparse tables.** SciPy's have none, so their results have
   none. *Add `samples=` and `features=` to a small `mieco.table()`* when the
   first user asks; AnnData objects would come the same way.
2. **Integers beyond 32 bits are an error,** also in a table of counts, whose
   sums reach that in deep sequencing. *Keep it for arguments; for counts,
   turn them into doubles without a word,* as the command line does. The
   brief for this work asked for the error.
3. **A fallback for functions that aren't native,** through the command line
   or R. `NotNativeError` is where it would start. *Not now:* two ways to
   run a function, with other speeds and other needs, are hard to explain.
4. **Trees.** There is no `read_tree()` in Python; a tree is a `Result` read
   from a file, or a `Node`. *Make `read_tree()` native* with the metrics that
   need it.
5. **The oldest Python, 3.9,** has had no fixes since October 2025. *Keep it
   while it costs nothing:* QIIME 2's environments lag behind.
6. **Windows wheels** are a job that may fail, until it has been seen to
   work.
- 2026-12-25: **the Python package** (`pyproject.toml`, `python/`): see
  "Python, as built". Installed here from the tree and from an sdist;
  154 tests pass, and 195 parity cases wait for native functions. Its
  workflow (`python.yaml`) has not run; the Windows wheel job is marked
  `continue-on-error`, never having been loaded on Windows. It found that
  `mi_call_depth` (`value.c`) stays above 0 after a failed call and is
  shared by threads: to fix once the frame is merged.
