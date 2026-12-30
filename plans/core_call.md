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
| Tables and trees from nodes | `src/core/frame_inputs.c`, on `ecomatrix.h` (a count table from plain arrays) |
| A tree cut to a table's features, and distances in any form | `src/core/frame_taxa.c` (`philr_tree()`, `dist_vector()`) |
| Results that are tables: `mieco_table()`, `table_output()`, `filter_features()`'s and `rarefy()`'s cuts | `src/core/call_tables.c`, `call_tables.h` |
| Sample metadata, factors, missing values, results that are data frames, `split` | `src/core/frame_data.h`: `frame_data.c`, `frame_vectors.c`, `frame_split.c`, `frame_taxonomy.c`, `frame_tables.c` (see "The frame for data, as built") |
| The functions, by family | `src/core/call_alpha.c`, `call_beta.c`, ... |
| What several of a family share | `alpha_input.c` (`x` and `groups` of the alpha tests), `two_sample.c`, `frame_zeros.c` (`zeros`) |
| The metrics' registry, and `alpha_div()` and `beta_div()` | `src/core/metrics.c` |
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
  - `.object` (TRUE), beside `.margin`: it is the object, and no binding, that
    says where its samples are. R's functions then have that as their `margin`,
    and the levels of a split record it; of a table that a binding turned they
    record what the user gave;
  - `.mieco`: the record that the original carried.
- **`.found`** (TRUE), on `data`: nobody gave it; the binding found it in the
  object that is `counts` (`native_data()`). History doesn't mention it.
- **... and of any other argument that it made something else of:** `.given`
  again, the value as the user gave it. (`pairs` given as a function has an
  empty list there, which history keeps no more than it keeps a function;
  `power = "2"` in R has the text.) `.error`, on `pairs`: the message of the
  function that failed, which the core raises in its turn.
- **A tree** is a list node of class `phylo`: `edge` (an integer matrix),
  `edge.length`, `Nnode`, `tip.label`, as ape has them. A table may carry
  one, as its attribute `tree`: it is used when the argument is NULL.
- **Distances** are a `dist` (a double or integer node of that class with
  `Size` and maybe `Labels`; `order` when `clust` moved its samples), a square
  matrix, or a sparse one as above. R's binding makes a matrix of anything
  else that `as.matrix()` takes (`native_dm()`: a data frame, a mieco
  result), with `.given` and `.mieco` as for a table.
- **Metadata** is a data frame node: ["The metadata's node"](#the-metadatas-node).
- **What a vector is called** (`alpha_label(substitute(x))`): the attribute
  `.label` of `x`, a string, where the binding knows the variable's name.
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
- **Warnings** (`warn_unrooted()`) are `mi_warning()`, with R's words;
  those with a class and samples, `mi_class_warning()`. **Messages**
  (`say_auto()`) are `mi_say_auto()`.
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
   it leaves. Limits are `MI_LIMITS`' (`frame_tables.c`, written from
   `PARAM_SPECS`). An argument without a check is an error at the first call
   of `mi_validate_args()`.
3. Its row in `METRICS` (`metrics.c`), if it is a metric: R's table, row for
   row, whose order counts. `alpha_div()` and `beta_div()` then run it.
4. Nothing in the tests, for a metric: they go through
   `native_functions()`. New arguments need a value other than the default
   in the table `other` of `test-native_call.r` (alpha) or
   `test-native_beta.r` (distances). Those of a tree or of `taxa_dm` are in
   `test-native_taxa.r`.
5. For Python, a call in `python/tests/make_data.r`, which is a test there.

**When you rebuild** after a change to a header, delete the old objects: R's
Makevars don't know which files include it, and an object that has the old
`mi_frame_t` reads the wrong fields.

**What happens where:**

- **`mi_frame_begin()`** finds the arguments by name (an unknown one is an
  input error), notes which were given, and records what history will say:
  `f.kept` (`args`), `f.omitted`, `f.inputs`, `f.prior`, `f.prior_norm`.
  The step is written only by `mi_new_mieco()`, so that a check can still
  add to it, as `say_auto()` does in R for a value that "auto" chose.
- **`mi_validate_args()`** leaves the values in the frame: `f.margin` (the
  table's own, when it has one), `f.cpus` (no more than allowed), `f.q`,
  `f.tree`, `f.norm`, `f.pseudocount` (0 for a norm without logs),
  `f.pairs` and `f.n_pairs`, `f.clust`, `f.power`, `f.alpha`. Read those, and
  not the arguments' nodes.
- **A function that doesn't call `validate_args()`,** but some of its
  checks in an order of its own (`mpd()`, `beta_mpd()`, `philr_distance()`),
  calls `mi_check_arg(&f, "margin")` for each, in that order.
- **`mi_taxa_read()`** is what `phylo_core()` and `bphylo_inputs()` do with
  `tree` and `taxa_dm`: the edges of a binary tree over the table's features,
  or their distances. Under it, `mi_cut_tree()` is `philr_tree()` but for what
  only `philr()` returns (the names of the coordinates, and the tree as a
  `phylo`), and `mi_dist_read()` is `dist_vector()`, for any argument:
  `pcoa()`'s `dm` can use it as it is.
- **A wrapper** (`run_metric()`, `metrics.c`) finds its method, gives it
  those of its arguments that the method takes, and runs it by
  `mi_call()`. The result and its history are the method's, as in R.
  The attribute `.caller` of the arguments names the wrapper: what "auto" chose
  is said of the function that the user called (`f.caller`).
- **`norm`** is an argument (`f.norm` is what it says) or fixed
  (`mi_frame_norm()`, which then wins over an argument of that name, as in
  `divergence()`). `mi_norm_id()` gives its name for the record.
- **`mi_table_matrix()`** builds the `ecomatrix_t`, and
  `mi_table_by_tip()` the one whose features are the tree's tips, in the
  tree's order: what `validate_tree()` does to `counts`. Both
  `safe_malloc()`, so the handler's kernel function starts with
  `init_n_ptrs()` and ends with `free_all()`, as the R glue does.
- **`mi_new_mieco()`** is `new_mieco()`: the class, and `.mieco` with its
  fields in R's order. Attributes set before it come before the class, so
  set them in the order that the R function does. `mi_set_mieco()` adds a
  field to `.mieco` after that (`clust`).
- **Distances** end in `dist_result()` of `call_beta.c`: `method`, the check
  of the values with its warning, the record, `clust`. A function that
  computes on the finished distances does so in place, before it
  (`square_root()`, `squared()`).

**Memory.** A result's nodes are made in `mi_result_pool()`; a node of the
arguments that goes into the result (names, a history) passes through
`mi_result_node()`, which copies it when the result outlives the call.
Everything else is `mi_alloc()`'s, or `mi_text()`'s for text.

**Errors** are raised on the main thread only. The core's distribution
functions (`dist.h`) never raise, so a kernel's threads may call them.

**An input error with a class of its own** (`mieco_norm_error`) is
`mi_class_error()`: R's binding makes the condition of that class, and
others ask `mieco_error_class()`.

**A valid argument that asks for what the core lacks** is
`mi_not_native(arg, ...)`, raised once every argument is checked and before
anything is computed. The message says what R's function would do and what to
do instead. `mieco_call()` returns `MIECO_NOT_NATIVE`; R's binding raises a
condition of class `mieco_not_native` with `arg`; Python, a
`mieco.NotNativeError` with `.arg`. So far: `clust`, for any clustering.

**What a call says.** `mi_say_auto(&f, arg, shown, why, value)` is
`say_auto()`: the message, and `value` in the history, where R puts it (last
in the step when no argument was kept there before). It goes through
`mi_message()` to the binding's hook: R signals and prints the same condition
(`signal_line()`, `R/conditions.r`), Python logs it (logger `mieco`, `INFO`),
and the core alone writes to stderr. `mi_class_warning(cls, samples, n, ...)`
is a warning with a class: the binding's `warning()` hook asks
`mi_warning_class()` and `mi_warning_samples()`.

**`signif()`** is `mi_fprec()`: R's own where R is, and the core's elsewhere,
the same between 1e-20 and 1e20.

**`cpus`.** R's binding passes `cpu_limits()` with each call
(`set_cpu_limits()`), so R's options count. Otherwise `cpu_limits()` of
`src/core/cpus.c` reads the machine, `R_MIECO_CPUS`, `MC_CORES` and the
schedulers' variables (Slurm, PBS, LSF, SGE, PJM); parallelly's settings
and the files of SGE and HTCondor stay R's.

**For the bindings' tests**, beside `.echo` and `.fail`: `.args` (a
function's table: `name`, `required`, `default`), `.limits` and
`.metrics`. A binding can make its signatures from `.args`.

### What the next families need

- **`philr()`:** done (`mi_philr()`, `call_log_ratio.c`), and `philr_distance()`
  is made of it.
- **`mpd_ses()`, `mntd_ses()`, `beta_nti()`:** the inputs are there
  (`mi_taxa_read()`, which then also needs the tips that the table lacks, for
  the null models that draw from all); a data frame as a result is new.
- **`pcoa()`:** built ("Family B3, as built").


## The frame for data, as built

2026-12-25: roadmap A1 of [core_library.md](core_library.md). What a function
of sample metadata needs, natively; proven on `alpha_wilcoxon()`,
`alpha_ttest()` and `alpha_kruskal()`, with every argument, `split` too.
[The recipe](#the-recipe-how-the-next-function-becomes-native) is for whoever
makes the next ones native.

### The metadata's node

For every reader and binding (the C program's reader of delimited tables, too):

```
list node                      one element per column, each n values
  names      string node       the columns' names, unique
  row.names  string node       the samples' names, unique; or
             integer node      1 .. n: rows without names. (Other integers count as names.)
  class      "data.frame"
column: double | integer | logical | string node, and
  a factor   integer node (from 1) with `levels` (string node) and class "factor", or c("ordered", "factor")
  a date     double node, days since 1970-01-01, class "Date"
missing: MI_NA_REAL, MI_NA_INT, NULL for a string
```

A reader of text gives string columns, not factors: the unified rules sort text
by code point, which is what a factor of it would be. It may leave the samples in
a column `.sample`, and the row names 1 .. n: `mi_frame_begin()` then makes
these the row names (`sample_data()`). A matrix node (`dim`, `dimnames`) or a
vector (one column, `group`) will do as well. Columns that no argument names
are never read, so they may hold anything.

### The pieces

| R | Core (`frame_data.h`) |
|:--|:--|
| `mieco_begin()`'s `sample_data(data)` | done by `mi_frame_begin()` |
| `alpha_data()`; `.row_names_info()` | `mi_data_read()` |
| `match_rows()` | `mi_match_rows()` (`formula.h`) |
| `per_sample()`; `sample_values()` | `mi_per_sample()`; `mi_sample_values()` |
| `alpha_variable()` | `mi_variable_read()` |
| `alpha_na_level()`, `alpha_factor()` | `mi_factor_read()`, `mi_factor_node()` |
| `na_input_samples()`, `na_input_subset()` | `mi_samples_read()`, `mi_samples_keep()`: a vector, a table by rows, a `dist` or square matrix, a count table of any class, a list of these |
| `sample_scan()`, `na_rule()`, `sample_subset()` | `mi_sample_scan()`, `mi_na_rule()`, `mi_sample_subset()` |
| `stop_input(arg, samples, columns, class)` | `mi_raise()` (`mi_input_error()` when there is only an `arg`) |
| `warn_na_dropped()`, other warnings with fields | `mi_warn()` |
| `message(...)` | `mi_note()` |
| `alpha_flag()`, `alpha_conf_level()`, `pairwise_method()`, `!missing(x)` | `mi_flag_arg()`, `mi_conf_level()`, `mi_pairwise_method()`, `mi_given()` |
| `dirmult_contrast()` | `mi_contrast_sides()` |
| `taxonomy_table()`; `feature_groups_rank()`, `rollup_groups()` | `mi_taxonomy_read()`; `mi_feature_groups()` |
| `data.frame()`, `rbind()`, `cbind()`, `alpha_rows()` | `mi_df_new()` and `mi_df_add()`, `mi_df_stack()`, `mi_df_bind()`, `mi_df_by_row()` |
| `attr(x, name) <- value` | `mi_set()` (nothing for a NULL) |
| `new_mieco()`, `mieco_stamp()` | `mi_stamp()` |
| `title_of()`, `alpha_metric_name()` | `mi_title_of()`, `mi_value_title()` |
| `split_given()`, `split_run()` | `mi_split_given()`, `mi_split_run()` |
| `two_sample_stats()` and what is around it; `two_sample_mode()`, `paired_index()`, `strata_index()` | `two_sample.h` (of the tests of features too) |
| `alpha_group_input()`, `alpha_values()` | `mi_alpha_input()`, `mi_alpha_values()` (`alpha_input.h`) |
| `test_groups()`, `test_group_values()` | `mi_test_groups()`, then `mi_groups_read()` (`dirmult_contrast()`'s groups: two numbers of one text are two) |
| `da_zeros()` | `mi_zeros_arg()` |
| `say_auto()` of text, or of several values | `mi_say_chosen()` (`mi_say_auto()`: of one number) |
| `match_name()`, `exact_names()` | `mi_match_name()`, `mi_is_name()`; the wrappers' registries are `MI_METHODS` |

**The frame's values change, as those of an R function's environment do:**
`mi_na_rule()` replaces the inputs, `data` and the arguments with those of the
samples kept, and `mi_frame_value()` gives these from then on. Read an
argument after it.

**Factors** are made by the formulas' code (`mi_column_read()`); numbers and
dates, which a formula doesn't take as categories, by `mi_factor_read()`
itself: in their order, called by their 15 digits.

**Registries** are R's: `frame_tables.c` has every argument's limits, function's
title, kind's plots and parts, and `SPLIT_FNS`' rows. `data-raw/frame_tables.r`
writes it from the installed package, and `test-native_data.r` says when it is
out of date. **A function made native needs no row of its own there.**

**Conditions** have R's fields: `mi_condition()` gives a binding's hook what
`mi_raise()` or `mi_warn()` was given, and `mieco_error_fields()` a caller of
`mieco_call()` the last error's. Samples without names are integers: positions
from 1.

**`mi_try()`** is `tryCatch()` with `withCallingHandlers()`: it runs a function
and comes back with its error, and the warnings and messages that it gave, which
the binding hasn't heard. Made for `split`; `pairwise_table()`, which goes on
after a pair that fails, will need it too. Not to be used around a kernel that
holds memory of `safe_malloc()`'s for its caller: an error frees all of it.
What the core lacks (`mi_not_native()`) leaves the whole call, from within a
level too: it is never taken for a level's failure.

### `split`

`mi_split_run()` is `split_run()`: the levels, the samples with a missing value,
a call of the function for each level (`mi_call()` within `mi_try()`), what the
levels said, the tables one under the other with the p-values of all levels
adjusted together, the levels' table, the reasons (`split_why()`, whose patterns
`pattern.c` matches) and the record. What it knows of a function is its row of
`SPLIT_FNS`.

A row that has more than these (`more` in `MI_SPLIT_FNS`) is not native yet:
`mi_not_native("split")`, checked before anything else. The families add what
they need, once each, to `frame_split.c`, and its name to `KNOWN` in
`data-raw/frame_tables.r`:

| Of `SPLIT_FNS` | Needed by | Where it goes |
|:--|:--|:--|
| (Since B3, built: `main` of ordinations and tests, `refuse`, `draws`, `makes`, `follows`, `rows`.) `main` other than `tests` and `power`: where the result is a data frame, a name in `FRAMES` (`mi_split_run()`); where it is a list, `split_table()`'s `as.data.frame()` | tests of distances, ordinations | `part_of()` |
| `more`, `makes`, `refuse`, `empty` | tests of distances, ordinations, curves | a function per name, beside `part_of()` |
| `floor` (of `split_floor_warning()`; `draws` is built) | distance decay | `floor_warning()` |
| `repeats` | `envfit()` | `split_p_adjust()` |
| `columns`, `decide` (`R/split_da.r`); other methods' flags in `split_da_reasons()`; `taxonomy`, `bias_counts` | differential abundance by models and counts | `split_p_adjust()`, and after it; `reference_warning()`; `own_reasons()`; before the runs |
| `follows`, `rows` | `envfit()`, `ord_biplot()`, `ord_surface()` | before the levels |
| `na_ok`, `whole`, `alone`, `table_x`, `named`, `own`, `adjusts` | a few functions each | where `split_run()` has them |

`absent` is built (`read_features()`, `drop_features()`, `with_absent()`,
`reference_warning()`): the features that a level lacks are left out of its run,
and have rows that say so; `reject` is decided again by the function's `alpha`.

The core has no `split_level()`: a level's own result is an element of the
attribute `fits`. `pairwise_letters()` reads a split result, and so has
`split_fit()` (`call_letters.c`), which others that do can share.

### Where the two differ, beyond "Parity is the test"

Each is written as a test that says so, or noted here because base R's own
words are not the core's to give:

- **`strata_method` that is none of its choices**: R has `match.arg()`'s words,
  with quotes that depend on its version; the core, those that both have for a
  value that isn't text.
- **Groups (`split`, strata, subjects) that are times** (`POSIXct`) or of
  another class that has an order or a text of its own: `MIECO_NOT_NATIVE`, with
  the argument. Dates are native. Before R 4 the R functions lose all dates (below).
- **A list as a column**, named as the groups: an input error of the argument;
  R has an error of `order()`'s, or a result from the list's text.
- **Complex and raw vectors** as groups: refused, as nodes have no such type.
- **`data` that is a vector, or a matrix, with a missing name**: R's
  `data.frame()` stops, or makes "NA." of it; the core takes the vector's rows
  as unnamed, and the matrix's name as "NA".
- **`x`, a data frame with a matrix as a column**: refused.
- **A formula as `x`** with `split`: `MIECO_NOT_NATIVE`; R looks its left side
  up in the formula's environment. (R's binding could do so before the call.)
- **`tolower()`**, by which `feature_groups` are sorted: Latin, Greek and
  Cyrillic letters, as R has them in a UTF-8 locale.
- A list, or a table, among the *unused* columns of `data` is no error in either.
- **A sparse table that stores nothing above zero** in some level, with a norm of
  logs: as for a whole table ("Parity is the test"), R's `range()` warns too.
- **Names beyond ASCII in the errors of a normalization or of `zeros`**, in a
  session whose encoding hasn't them (`LC_ALL=C`): base R writes `<U+00E9>` in one
  and the bytes in the other.
- **`alpha` of `pairwise_letters()` as a 1 x 1 matrix**: refused by R in base R's
  words, of a comparison; the core takes it as the number.

**Dates as groups before R 4** (fixed 2026-12-25, `alpha_factor()`): what lost them
was not `sort()`, as was written here, but `factor(x, levels = <dates>)`, which
matched the text of the values to the numbers of the levels. Times had the same
fault in every version, when one was at midnight. The same call with dates is
still in `alpha_gam()` (`R/alpha_gam.r`), `coda_lasso()` and `diablo()`.

### The recipe: how the next function becomes native

Read "The frame, as built" and this section, `frame.h`, `frame_data.h`, and
`call_alpha_tests.c` as the example. Then, for a function `fn` of family F:

1. **See what stands in the way.** `fn` can be native when all that it does is
   in the core: its kernel (`src/core/<name>.c`, which `src/r_<name>.c` calls),
   its formula (`formula.h`), its distributions, noncentral ones too,
   `p.adjust()`, sums and sorts, `uniroot()` (`dist.h`, `stats.h`, `select.h`,
   `linalg.h`). Not yet: random draws (A2), mgcv. Port the R code that
   lies between arguments and kernel, and between kernel and result, into a file
   beside the handler when several functions share it (as `two_sample.c`).
2. **Where its arithmetic is base R's** (`rowSums()`, `sum()`, `mean()`, `%*%`,
   `cumsum()`, `var()`), R adds in `long double` on x86 and the core doesn't.
   Give the *R function* the core's (`core_row_sums()`, `core_mean()`,
   `R/core_stats.r`, `R/linalg.r`), measure what changes, and say so in NEWS.md
   if a user can see it; then both are the same bits. Plain `+ - * / sqrt()` on
   vectors are the same as they are, if the order of the operations is.
3. **A file `src/core/call_<family>.c`** with a table `FNS_<FAMILY>[]` that ends
   with a NULL name; one line in `call.h`, one in `FAMILIES` of `call.c`; then
   `sh data-raw/to_core.sh`. A shared file needs an edit for: an argument that
   `validate_args()` checks (step 5; a check of one function's own stays in its
   file); a default of a new form (step 4); a `split` that needs more; a function
   that reads split results (`reads_split()`, `frame.c`: R's `SPLIT_READERS`).
   What two files of a family share goes in a file with a header of its own.
4. **The table of arguments**, in the R function's order: `MI_ARG` (no default),
   `MI_ARG_NULL`, `MI_ARG_LGL`, `_INT`, `_DBL`, `_STR`, `MI_ARG_CHOICES` for
   `c("a", "b")`, `MI_ARG_SEQ` for `seq(from, to, by)`, `MI_ARG_FORMULA` for `~ 1`,
   `MI_ARG_OF_FIRST` for `attr(fit, 'term')`, `MI_ARG_CPUS`. A test
   compares it with the R function's.
5. **The handler, line by line.** Keep R's order of checks: which error comes
   first, and whether a warning comes before it, are compared. The kernels raise
   errors too (a sample without counts, for a norm of size factors): make the
   table, or whatever may fail, where the R function's first `.Call()` is, after
   its own messages.

   | The R function has | Write |
   |:--|:--|
   | `mieco_begin('fn')` | `mi_frame_begin(&f, "fn", args);` |
   | `if (split_given(...)) return (split_run(environment()))` | `if (mi_split_given(&f)) return mi_split_run(&f);` |
   | `validate_args()` | `mi_validate_args(&f);` (each argument then needs a row in `CHECKS`, `frame.c`) |
   | `validate_counts()`, `validate_cpus()`, ... one by one | `mi_check_arg(&f, "cpus");` for each |
   | `na_rule(environment(), 'dm', c('groups', 'strata'))` | `mi_na_rule(&f, INPUTS, VARS, 0);` with `static const char *const INPUTS[] = { "dm", NULL }`. **Of `counts`, check `counts` and `margin` again after it**: `f.counts` is the table as it was when it was checked |
   | groups | `mi_variable_read()`, then `mi_factor_read()`; codes are from 0, and -1 for a missing one |
   | `subjects`, `strata`, `y`, `time`, ... | `mi_sample_values()`, then `mi_factor_read()` or `mi_doubles()` |
   | a formula with `data` | `mi_match_rows()` for the rows, then `mi_model_design()` or `mi_da_design()`; `mi_formula_raise(&err)` |
   | distances | `mi_dist_read()`; their samples, `mi_samples_read()` |
   | the count table | `mi_table_matrix(&f.counts, f.margin)` between `init_n_ptrs()` and `free_all()` |
   | a choice of its own, a number with limits | the function's own code, as in `run_kruskal()` for `posthoc` |
   | `stop_input(...)`, `warning()`, `message()`, `say_auto()` | `mi_input_error()`, `mi_warning()`, `mi_note()`, `mi_say_auto()` |
   | what needs R | `mi_not_native("<argument>", ...)`, once every argument is checked |

6. **The result**, by its kind:
   - *a data frame*: `mi_df_new(n)`, `mi_df_add()` for each column (`mi_strings()`,
     `mi_ints()`, `mi_dbls()`: these make NaN of a missing double, as `alpha_nan()`;
     where R keeps NA, as in a power's bounds, fill a node of `mi_node_new()`),
     `mi_df_row_names()` for rows with names;
   - *a matrix* (an ordination): `mi_matrix()`;
   - *a list* (a test of distances): `mi_list(n, "name", node, ...)`, where a NULL
     stays R's NULL;
   - *a named vector or distances*: as `call_alpha.c` and `call_beta.c`;
   - *a count table*, in the class of `counts`, or a dense matrix: `call_tables.h`.
     It ends in `mi_table_result()`, which is `mieco_table()`, in place of `mi_stamp()`.

   Then `mi_set()` for each attribute **in the order in which the R function sets
   them**, and last `mi_stamp()`: `kind` as `new_mieco()` has it, `title` or
   `auto_title`, `plots` if they depend on the result (NULL: those of the kind),
   `norm` if the function changed the counts.
7. **Memory.** Nodes of the result, and the text in them, belong to
   `mi_result_pool()`: use the makers above, or `mi_pool_string()`, never a string
   of `mi_text()` in `v.s[k]`. In R there is no pool, and a mistake shows only in
   `test_core` under the address sanitizer and in Python.
8. **R's binding** needs nothing, but for objects that only R can read:
   `native_call()` turns `counts`, `tree`, `taxa_dm`, `pairs`, and `data` (an
   object's metadata; that of `counts`, when an argument names a column of it)
   into nodes. An argument of another such type (`y`, a second table; `dm` as a
   data frame) gets a line there, with `.given` if history would keep it. For
   `taxonomy` and `feature_groups`, the binding gives what
   `taxonomy_embedded(counts)` finds as the attribute `.taxonomy` of the table
   (`NA` for an object without one): `native_taxonomy()`, for `count_rollup()` and
   `lefse()`.
   (`native_call()` makes numbers of text, as `as.numeric()`, for a metric's
   `alpha` and `power` alone: other functions refuse it.)
9. **Tests.** Copy `tests/full/build/test-native_alpha_tests.r` and its twin in
   `validation/`. Lists of cases by argument, through `native_differ()`: every
   form of input, every argument at good and bad values (the list `bad`), names
   permuted, missing, twice, in other scripts; factors with empty levels, one
   level, `addNA()`; `split` if it has it. `native_where(a, b)` (helper.r) shows
   where two results differ. What can't be the same is a test of its own that
   says why, and a line in this file. In the validation tier, thousands of
   random calls with a fixed seed: these found what the lists didn't. Look at what
   the calls come to (`table()` of the errors): half of them should give a result.
   Give names beyond ASCII only where `l10n_info()` has UTF-8.
   A part that no native function uses yet can be tested alone, as
   `src/core/frame_test.c` does.
10. **`test_core.c`**: a function of your own, with numbers from R with 17 digits
    (`sprintf("%.17g")`), through `mieco_call()`, and
    `mi_node_identical(mi_node_copy(copy, res), res)`, which reads every string of
    the result. Run it with the sanitizers, and under Wine and QEMU. (`test_alpha()`
    calls every function whose first argument is `counts` with that alone: exempt
    one that needs more, there.)
11. **Python** has the function as soon as the core does. Add calls to
    `python/tests/make_data.r` (each is a test there). It empties `data/` first and
    takes minutes, so run a copy of it in another directory, in a UTF-8 locale,
    and copy the new files. (A flag of the command line may take one value where
    the argument takes several.) `_convert.py` needs an edit for a type of
    argument that it doesn't know (`_call.py`, `convert()`).
12. **The C program**: with the package installed, `Rscript data-raw/cli_schema.r`, *in
    the C locale* (it sorts names), and `data-raw/cli_cases.r`. A function that
    `src/cli/` can't run yet is left out by the rule in both `cli_schema.r` and
    `tests/full/cli_c.r`: change both.
13. Before you hand over: the build tier; your files with R 4.0 and the newest
    (`/opt/R`), and with `LC_ALL=C.UTF-8` as well as `C`; `pytest`.

**What went wrong here, so that it needn't again:** a data frame that
`data.frame()`, `cbind()` or `rbind()` made has `row.names` after `class`
(`mi_df_built()`), and one that `[`, `[[<-` or `rownames<-` made, before it, as
`mi_df_new()` has it: only a test of parity tells. `head(df)` has row names 1, 2, 3 that *count* as names.
`is.na()` keeps names, so the positions of samples left out may have some. A flag
such as `var_equal = c(a = TRUE)` is kept with its names. And an expectation
inside a loop is seen only by `run_test_dir()`, not by `source()`.

### Open decisions, each with a recommendation

1. **Do the R functions switch to these now?** `alpha_wilcoxon()` could be one
   line, `native_call(...)`, and `R/alpha_tests.r` lose 500. *Not family by
   family: when a family's plots and `print()` read nothing of the R code any
   more, and the native call is as fast.* Until then the tests hold the two
   together, and the core is what Python and the C program run.
2. **Times as groups** (`POSIXct`): *leave them to R*. Their text depends on the
   time zone and on R's version; a day or a month is what is meant.
3. **`alpha_factor()` and dates in R 3.6**: done.
4. **A Python `Result.level("gut")`** for one level of a split: *yes, with the
   first user*; `result.node.attrs["fits"]` has it now.
5. **`python/tests/data/` was written before the command line had `--samples`.**
   `make_data.r` works again; the older 119 files differ from a new run only in
   their member `call`, and were left alone to keep this change small. *Commit a
   full run after the merge.*


## Family B2, as built

2026-12-25: the tests of features between two groups, and what was left of the
tests of alpha diversity. All of it is mieco's own R code, ported.

| Function | File | Native |
|:--|:--|:--|
| `da_wilcoxon()`, `da_ttest()` | `call_da_tests.c` | all of it: every `norm`, `pseudocount`, `zeros`, `subjects`, `strata`, `split` |
| `alpha_cor()` | `call_alpha_tests.c` | all of it |
| `pairwise_letters()` | `call_letters.c` | all of it: any result with pairs, split ones too, whatever function made it; lists of them, tables, matrices, `dist`, vectors |
| `alpha_power()` | `call_power.c` | the closed forms (`"alpha_ttest"`, `"alpha_lm"`), solving for the size, `split`. Resampling (`analytic = FALSE`, `"alpha_wilcoxon"`, `"alpha_kruskal"`) is `MIECO_NOT_NATIVE`, with the argument `analytic` or `test`: it draws random numbers |

With `alpha_wilcoxon()`, `alpha_ttest()` and `alpha_kruskal()`, that is 101 native
functions. `R/pairwise.r` has none of its own to make native:
`pairwise_method()` is `mi_pairwise_method()`, and `pairwise_table()` belongs to
the tests of distances (B4).

**Left to R, and why:**

- **`alpha_lm()`**: family B5, with `da_lm()`, which shares every line of it. The
  fits, the formula and the distributions are the core's; the tables around them
  (`lm_models()`, 600 lines, and `lm_grid()`) are not yet.
- **`alpha_gam()`**: mgcv's fits. **`alpha_clme()`**: B5, with its bootstrap.
- **`alpha_test()`, `da_test()`**: they run a method by name, so they wait for the
  methods. `MI_METHODS` has their registries, and `match_test()`
  (`call_power.c`) is `match_alpha_test()`.

**What there is now for others:** `zeros` for every test of features that takes it
(`mi_zeros_arg()`; `replaced()` in `frame_zeros.c` is most of
`replace_zeros_mult()` and its kin, for B1); and `da_input()` (`read_input()`,
`call_da_tests.c`), which `da_lm()` calls too: move it to a header with the second
function that needs it.

**Changed in R:** `alpha_factor()` ("Where the two differ"); `power_effect()` and
`power_analytic()` add with `core_sum()` and `core_mean()`, and
`pairwise_letters(order_by = 'mean')` ranks by `core_mean()` and `core_median()`.
Of 20,000 random effect sizes, and 3,000 sizes solved for, none is another number.

**Tested** (`test-native_da_tests.r`, `test-native_alpha_tests.r`,
`test-native_letters.r` in both tiers, `test-native_power.r`): every argument at good
and bad values, some 35 forms of table, and 12,600 random calls, each `identical()`
to the R function's result, errors, warnings and messages: 4,000 of the tests of
features, 4,000 of alpha diversity (a quarter of them `alpha_cor()`), 3,600 of
letters, 1,000 of power. In Python, 27 fixtures.

**Speed** (medians, one thread, 200 samples; R's function, then the native call):
`da_wilcoxon()` of 2,000 features 73 and 56 ms, `da_ttest()` 28 and 19, split in
four 65 and 45; `alpha_cor()` of 50 metrics 20 and 2; `pairwise_letters()` of 500
features 152 and 3; `alpha_power()` of 50 metrics 23 and 7.

**Bugs seen, not fixed here:**

- `pairwise_letters()` of a result that is split by a column called "group" (or
  "letters") gives the levels twice, as `group` and `group.1`, and loses the
  groups. The core does the same.
- `factor(x, levels = sort(unique(x)))` of dates, in R 3.6: "Where the two differ".
- 185 object files, `src/core/*.o`, are committed, of an older core. `R CMD
  INSTALL` of a checkout may take them for up to date.

The rule by which `data-raw/cli_schema.r` leaves out functions of `data` read
`names(entry$params)`, which are none: only their `split` kept them out. Fixed, for
`pairwise_letters()` has neither.

### Open decisions, each with a recommendation

1. **`alpha_power()`'s resampling.** *Native as soon as the generator is settled* (A2):
   its draws are `power_draws()`, a kernel of the core with a stream of its own,
   and its tests are all here.
2. (Built 2026-12-26, for "letters" too.) **A split column called "group" in `pairwise_letters()`.** *Name it `split_group`*, as
   the tables of a split do (`split_column()`), in R and here.
3. **Python copies a C-ordered array for the tests of features,** where it gives it to a
   metric as it lies. *Leave it*: a copy costs little beside a test, and the core
   gives the same bits for both (tested), should it ever matter.


## Family B1, as built

2026-12-25: the functions that take a count table and return one. mieco's own R
code, ported (with what it follows of scikit-bio and of QMP, both BSD-3; the
notices are in the files and in `inst/COPYRIGHTS`).

| Function | File | Native |
|:--|:--|:--|
| `normalize()` | `call_tables.c` | all of it: the 14 norms, every class of table |
| `rarefy()` | `call_tables.c` | all of it: `depth` (one, or per sample), `coverage`, `times`, `drop`, `warn`; R's stream, as the kernel is the same |
| `qmp_scale()`, `qmp_rarefy()` | `call_tables.c` | all of it |
| `count_rollup()` | `call_tables.c` | all of it, the name of a rank too |
| `filter_features()` | `call_tables.c` | all of it, data frames too |
| `percentile_norm()` | `call_tables.c` | all of it but `batch` or `groups` that are times (`MIECO_NOT_NATIVE`, as everywhere) |
| `alr()`, `ilr()`, `philr()` | `call_log_ratio.c` | all of it: a basis or partition in any form, weights by name or as numbers |
| `replace_zeros()`, and `_mult()`, `_czm()`, `_gbm()`, `_sq()`, `_bl()` | `frame_zeros.c` | all of it |

That is 117 native functions. (`clr` and `rclr`, logs, presence/absence, CSS, TMM,
RLE and GMPR are norms of `normalize()`, not functions.)

**Left to R:** `size_factors()`, whose result is a vector per sample and not a table
(small: the kernel is `sf_compute()`); `batch_correct()` and the corrections that fit
models (B11). `percentile_norm()` has `batch_input()`, `batch_design()` without a
formula and `batch_result()` in `run_percentile_norm()`: move them to a header with
the second correction.

**The pieces,** for whoever returns a table (`call_tables.h`):

- **`mi_table_result(f, x, norm)`** is `mieco_table()`: the record, the class of a base
  matrix, and an object's table turned to have its samples in rows (`object_rows()`).
- **A table in the class of `counts`:** `table_output()` for an `ecomatrix_t`;
  `sparse_table()` and `dense_table()` for cells and matrices. `keep`: with the other
  attributes that the R code leaves on the object that it changes. Static so far.
- **`mi_check_values()`**: "must be numeric", finite, not negative, of the stored
  values or (`MI_V_SUMMED`) of the sums of repeated cells: R's functions differ there.
- `mi_whose()`, `mi_norm_and()`, `mi_make_unique()`, `mi_starts()`, `mi_unmatched()`
  (`frame_data.h`, `frame.h`); `validate_seed()`, `validate_times()` and those of
  `rarefy()` are rows of `CHECKS`.
- **`warn` is never recorded,** as `cpus` isn't. Its default, `interactive()`, is FALSE
  in the core; R's binding gives the session's.
- **`.frame`** on `counts` (R's binding, for `filter_features()`): the data frame that
  the matrix was made of, whose columns the result has.

**What went wrong here, so that it needn't again:** `[` leaves `dimnames` of two NULLs
on a matrix whose names are all gone, where `dimnames<-` leaves none, and slam none
either. `counts@x <- ...` keeps an object's other attributes in their places, and
`structure()` puts them after `row.names`. A binding's attributes that begin with a dot
must not reach a result that keeps the input's (`keep_attributes()`).

**Changed in R:**

- `filter_features()` adds with the core's sums (`Other`, and the table's total for a
  fractional `total`): of 60,000 sums of decimals 9 are another number, in the last
  bit, and of 915,000 decisions none.
- `rarefy(drop = TRUE)` returns a table of the Matrix package that loses no sample as
  it is, as `[` has done since Matrix 1.6. (Older ones sorted a `dgTMatrix`.)
- `filter_features(other = TRUE)` of a slam table without names, samples in columns:
  its dimnames were a list of one.

**Tested:** `test-native_tables.r`, build tier: 45 forms of table by 16 functions, both
margins, six objects, every argument at good and bad values: some 4,500 calls.
Validation tier: 8,000 random calls (70,000 more were run once, with other seeds: 6
differed, all of repeated column names of a data frame or of slam tables left without
samples; both fixed), of which 85 in 100 give a result. Each is `identical()` to the
R function's result, errors, warnings and messages. `test_core.c`'s `test_tables()`:
14 calls, dense and by compressed columns, against R's numbers. In Python 25 new
fixtures.

**Where the two differ,** beyond what is listed above:

- `replace_zeros()` with an argument that its method lacks: R's evaluator has words of
  its own ("unused argument").
- `rarefy()` where "auto" chooses a depth above 2^31 - 1: an input error of `depth`; R's
  function takes it as `NA` (below).
- `philr()` with a tree that has labels for its nodes but no `Nnode`: the coordinates
  are called n1, n2, ...; R stops.
- `ilr(basis = )`, a matrix with attributes of its own: these aren't kept in the
  attribute `basis`.
- With Matrix before 1.6 (R 3.6), a table left without samples has names
  `character(0)` where the core has NULL.

**Speed** (medians, one thread, 200 samples by 2,000 features, dense then sparse; R's
function, then the native call, in ms): `normalize(norm = "clr")` 18 and 14, 19 and 13;
`"tmm"` 126 and 112, 121 and 114; `rarefy()` 52 and 46, 52 and 35; `qmp_rarefy()` 68 and
78, 89 and 87; `count_rollup()` 7 and 7; `filter_features()` 26 and 10, 46 and 15;
`percentile_norm()` 72 and 69; `alr()` 20 and 12; `ilr()` 21 and 12; `philr()` 24 and 16;
`replace_zeros_czm()` 27 and 17.

**Size:** 25 kB of a compressed `src/core` (1,601 to 1,626 kB, without its tests).

**Bugs seen, not fixed here:**

- `mieco rarefy --coverage 0.9` (the command line on R) refuses: "--coverage can't be
  given when --depth is given", though `--depth` isn't.
- `rarefy()` of samples with more than 2^31 - 1 reads: "auto" chooses `NA`, and the
  result has rows of `NA`. `rarefy(depth = )` of a table with negative whole counts
  gives numbers without meaning: only `coverage` checks for them.
- `count_rollup()` and the others take slam tables with repeated cells, and
  `rarefy(drop = TRUE)` stops on them, in slam's words.
- `python/tests/data/rarefy.json` was from before the generator changed. Written anew.

### Open decisions, each with a recommendation

1. (Built 2026-12-26.) **`rarefy()`'s two faults above.** *An input error for both,* in R and in the core:
   negative counts can't be rarefied, and a depth must be an integer.
2. **`size_factors()`.** *With the next family that needs a slot:* 40 lines.
3. **Python's tables are copied** for these functions, as their results lie as the input
   does. *Leave it* until someone has a table for which it matters.


## Family B3, as built

2026-12-25: the ordinations and what goes with them. All of it is mieco's own R
code, ported.

| Functions | File | Native |
|:--|:--|:--|
| `pca()`, `ca()`, `dca()`, `dpcoa()`, `pcoa()`, `nmds()`, `mds()` | `call_ord.c` | all of it |
| `ord_biplot()` | `call_ord.c` | all of it: any ordination, matrix or data frame, and a split one, whose levels it follows |
| `rda()`, `cca()`, `dbrda()`, `capscale()` | `call_ord_model.c` | all of it: formulas, `groups`, `Condition()`, a formula with the table on its left side (R alone can write one), permutations |
| `capda()` | `call_ord_model.c` | all of it |
| `procrustes()`, `procrustes_test()`, `coinertia()` | `call_ord_pairs.c` | all of it |

16 functions, 117 with those before, each with `split`; nothing of them falls back
to R. The scores, loadings, biplot scores, centroids, inertia, R-squared and
inflation factors are attributes of these results. **Not here:** `ellipses`, `hulls`
and `scaling` are arguments of `plot_scatter()`, not functions: they come with the
plots (C1). `envfit()`: see the open decisions, below. `count_ord()` and `dist_ord()`
wait for their other methods (LDA, PLS-DA, robust PCA; t-SNE and its kin: B10).

**What there is now for others:**

- **`ord.h`**: an ordination's result (`mi_ord_new()`, `mi_ord_end()`), numbers and
  matrices whose NA stay NA and whose dimnames R sets to two NULLs
  (`mi_numbers()`, `mi_named_matrix()`), coordinates (`mi_coords_read()`), and for
  a test of an ordination `perm_matrix()`, `strata_codes()`, `perm_p()` and
  `new_mieco_test()` (`mi_perms_read()`, `mi_perms_strata()`, `mi_perms_source()`,
  `mi_perm_p()`, `mi_test_new()`), which are B4's (`dist_tests.h`) in fewer words.
- **`split` of results that are no data frames.** `mi_result_table()` is
  `as.data.frame(fit, part = )`, to extend with a kind of result. Of a row of
  `SPLIT_FNS`, `mi_split_run()` now knows `main` = `scores`, `test` and `arrows`, and
  `refuse`, `draws` (permutations), `makes`, `follows` and `rows`: the list `MORE`
  there, so that `frame_tables.c` needed no change. What B4 added: its section.
- **`seed`** is checked by `mi_check_arg(&f, "seed")`, and in `f.seed`.
- **`.lhs`, `.rhs`** (attributes of a table or of distances): R's binding has looked up
  the left side of the formula that the user gave as `counts` or `dm`; the first is
  that formula, for history, and the second what is left of it. `.error`, as with
  `pairs`: why it has no value.
- **`mi_df_matrix()`**: `as.matrix()` of a data frame of numbers.

**Changed in R.** `sum()`, `mean()`, `colMeans()`, `rowSums()`, `%*%` and `crossprod()` in
`R/procrustes.r`, `coinertia.r`, `capda.r`, `dbrda.r`, `cca.r`, `envfit.r`,
`ord_biplot.r` and `pcoa_biplot.r` are the core's (`core_*()`, and `la_matmul()`,
`la_crossprod()`, `la_tcrossprod()`, new in `R/linalg.r`). Of 4,000 random calls none has
another shape or error; the largest changes are 5e-13 of `coinertia()`'s `z`, 5e-15
otherwise, and one `translation` of `procrustes()` that is 0 but for rounding. The fourth powers of
`coinertia()` are squares of squares, not `pow()`. Three faults were in the way and are
fixed (NEWS.md): a factor with the level NA in a formula, `dm` as a data frame with
`split` or missing metadata, `ord_biplot()` of axes without names. The message that names
aliased columns has plain quotes in every locale. Of two centroids, those are one that are the
same numbers, not the same 15 digits. The power of 2 by which `nmds()` and `mds()` scale
distances is found from the largest itself, not from `log2()`, whose last bit differs
between platforms.

**Size:** 38,300 bytes of `src/core/` compressed (without its tests), 2.6 % of it.

**Tested** (`test-native_ord.r` in both tiers): 37 forms of table and 34 of distances, 63
formulas and values of `groups`, 15 of `data`, 24 values of every argument, 32
configurations against each other, 17 splits; and 6,000 random calls, of which 78 % give a
result (from 48 % for `rda()` to 96 % for `pcoa()`), all `identical()`. R 3.6.3, 4.3.3 and 4.5.2, in the C and
a UTF-8 locale. In `test_core.c`, 32 results, each by the count and a weighted sum of all its
numbers, on Linux (x86-64, Arm), Windows (Wine) and with the sanitizers. In Python, 31
fixtures.

**Speed** (medians, one thread, 200 samples of 1,000 features; R's function, then the native
call): the kernels take the time, so whole calls are alike (`pca()` 25 and 29 ms, `nmds()`
581 and 561, `coinertia()` 222 and 217), and what is around them is less: `rda()` split in
four 28 and 5 ms, `pcoa()` split 24 and 9, `dbrda()` 1.6 and 0.4.

**What the recipe did not say:**

- **`mi_formula_err_t err = { 0 };`** Neither `mi_match_rows()` nor `mi_model_design()`
  clears it, and `mi_formula_raise()` then reads what was there.
- **`mi_dbls()` makes NaN of NA,** as `alpha_nan()`: right for a table of tests, wrong for an
  ordination, whose unknown eigenvalues are NA.
- **`dimnames(x) <- list(NULL, NULL)` leaves an attribute,** a list of two NULLs, in every
  version of R, which `mi_matrix()` doesn't set.
- **`mi_check_arg()` of an argument that the function hasn't** gives the check no node.
- **`mi_note()` cuts at 2,048 bytes:** a line that lists the user's columns is `mi_message()`'s.
- **With R's binding there is no pool, so `mi_result_node(&local)` is the address of a
  local.** Only a pool copies it.
- **An argument that the function sets itself** (`groups <- formula`) is no longer
  `missing()`, and a level of a split is given it: set `f.given` too.
- **After the rule for missing metadata, `counts` and `margin` alone are checked again:** a check
  of `pseudocount` would say again what "auto" chose.
- `split` passes on what reading an object has set: its `margin` and its `tree`.
- Labels that aren't as many as the samples (a damaged `dist`) are an error of base R's in
  both, in other words where a model comes first.

### Open decisions, each with a recommendation

1. **`plot_scatter()`'s ellipses in the core.** Their formulas are 200 lines of R, and only a plot
   asks for them. *With C1's display list, as marks.*
2. **`envfit()`** is still R's: not small. Its R code is 400 lines, of which the core has the kernel
   (`envfit.c`), `coords` and `axes` (`mi_coords_read()`, `read_axes()`), the regressions on a
   table (`run_ord_biplot()`), the permutations, and `default_columns()`' choice
   (`dt_default_columns()`, which reads `dm` and must be told of `ord`). It lacks:
   `formula_variables()`, the factors' centroids and codes, both kinds of rows in the order of
   `data`, its own `na.rm`, and in `split` the word `repeats` (`split_p_adjust()`,
   `floor_warning()`) and a `data` and `strata` that follow the levels of `ord`. *A task of
   its own, some 300 lines of C, with `ord_surface()`, which follows an ordination too.*
3. **Four files have their own `doubles()`,** `mi_alloc()` of numbers. *Make it one, in
   `frame_data.h`,* when the three branches are merged.


## Family B5, as built

2026-12-25: linear models, selection, the ordered trend test and variance
partitioning. All of it is mieco's own R code, ported. 140 native functions.

| Function | File | Native |
|:--|:--|:--|
| `alpha_lm()`, `da_lm()` | `call_lm.c` | all of it: every `by`, `statistic`, `reml`, random intercepts and slopes, `pairwise`, `at`, `trend`, `norm`, `zeros`, `split` |
| `backward_select()` | `call_lm.c` | all of it; each step is a call of the native `alpha_lm()`, as in R |
| `alpha_clme()` | `call_clme.c` | all of it, its bootstrap too: the kernel draws from the core's generator, by `seed`, so the stream is the one that R's function has |
| `varpart()`, `varpart_hierarchical()` | `call_varpart.c` | all of it: distances, tables, CCA, both kinds of permutations, `sets` and R's `...` |
| `vif()` | `call_varpart.c` | all of it (of a result that has them) |

No path falls back but those of the frame itself (times as groups). Left to R:
`alpha_gam()` (mgcv), and `forward_select()`, which is an ordination's: what it
shares with `varpart()` is `varpart.c`'s now, and `read_model()` of
`call_varpart.c` reads its response.

**The pieces**, for the next functions with a model:

| R | Core |
|:--|:--|
| `da_term()`; `formula_random()`; the alignment of `data`, `groups` and the formula's text in `alpha_lm_fit()` and `da_design()`; `da_design()` | `lm_model.h`: `mi_lm_term()`; `mi_lm_formula()`; `mi_lm_data()`; `mi_lm_design()`, whose `mi_lm_t` is the list that `da_design()` returns |
| `formula_with_random()`, `attr(X, 'xlevels')` | `mi_lm_formula_node()`, `mi_lm_levels()` |
| `lm_models()`, `lm_grid()`, `lm_emm_tables()`, `random_effects_table()` | `mi_lm_models()` (`lm_tables.c`), `mi_lm_random()` for its checks of a random term |
| `lmm_ftest()`, `lmm_ftest_kr()`, `lmm_wald()`, `lm_contrast()`, `lmm_kr_df()` | `lm_tests.c`, **which the R functions call too** |
| `subset_inertia()`, `hp_unions()`, `hp_commonality()`, `hp_individual()` | `varpart.c`, which the R functions call too |
| `da_input()`, `da_source()` | `mi_da_input()`, `mi_da_source()` (`da_input.h`) |
| `validate_seed()`; `alpha_missing_warning()`; the title of an alpha test | `mi_check_arg(&f, "seed")`, which sets `f.seed`; `mi_alpha_missing()`; `mi_alpha_title()` |
| `mieco_step_levels()` | `f.levels` |
| `...` | an `MI_ARG("...")` in the table: what no other argument is, is in `f.dots`, with how it was written as `.label` |

**In `split`**, for all families: `draws` (`split_floor_warning()`), a table whose
family is every column that sets a row apart (`means:*`), and the references of a
model's variables (`model_references()`).

**The recipe needed:**

- *An error struct is the caller's to clear*: `mi_formula_err_t err = { 0 };`.
  Only `mi_data_read()` and `mi_per_sample()` clear it; a stale `cls` crashes
  `mi_formula_raise()`.
- *Step 2 (R's arithmetic)*: `%*%` is one more. With a NaN anywhere R leaves the
  BLAS for a loop in `long double`, so one metric that can't be fitted changed the
  last bits of the others. Small dense algebra is best moved to a kernel that both
  call: less R code, and no parity to win. So is `mean()` of TRUE and FALSE: sum
  over count, in `long double`, then rounded twice.
- *Step 4*: a function with `...` has it in its table (above).
- *Step 6*: which of `mi_df_new()`'s two orders of attributes a result has can
  depend on the arguments (`out$p_value <- ` after `data.frame()`).
- *Step 9*: give the cases names. `native_differ()` returns the names of those that
  differ, and of a list without names that is NULL. A formula of a random call needs
  the global environment, or none is `identical()`; a result's formulas have the
  environment of the argument `formula` (`native_formula()`).
- *Step 11*: text in place of `...` that holds a `~` is a formula in Python.

**Changed in R** (NEWS.md): the kernels above. Of 6,000 random calls (1,000 of
each function), the results before and these are the same bits in all but 121, 11 of
them for the dates below. In the others the numbers differ by rounding, most by 1e-13
or less and with random slopes, the furthest by 1.4e-11 (an interval's end, of
`da_lm()`); `varpart()` and `alpha_clme()` have none. Fixed, as parity needed them: `lm_grid()`
took a date for a category, and stopped in base R's words; the rule for missing
metadata passed over an object given as `x` to `varpart()`; `alpha_clme(formula =
<no formula>)` crashed R (`mi_formula_read()` of NULL); a `test_permutations` matrix
without rows is an input error; history keeps `sets` without the class that the
command line's lists have. Long random terms in messages are on one line.

A split of `da_lm(~ 1, by = 'terms')`, which has no row in any level, is a table
without rows (R stopped with "subscript out of bounds", and the core crashed).

**Random calls found what the chosen cases had not**, in the validation tier's last
full run: that crash, and base R's warning "NaNs produced" of a standard error from a
variance below zero (random slopes of 8 samples). Run all of that tier's files before
a family is called done, and with seeds of its own.

**Where the two differ:** `nodes` above 2^31 - 1 in `alpha_clme()`, where R warns of
the conversion too (as `pairs`); a list as the `x` of `varpart()` with a norm of
logs, where the core has another of base R's errors.

**Tested**: `test-native_lm.r` and `test-native_varpart.r` (build), and in the
validation tier `test-native_lm.r`, `test-native_clme.r`, `test-native_varpart.r`:
10,000 random calls, half of which give results, and the same with three other seeds
(40,000 in all, none differs): 2,500 each of `alpha_lm()` and
`da_lm()`, 1,000 of `backward_select()`, 2,000 of `alpha_clme()`, 2,000 of variance
partitioning. In Python, 25 fixtures.

**Speed** (medians of 5, one thread, 200 samples, ms; R's function as it was, as it
is, native): `alpha_lm()` of 50 metrics 21, 22, 1.3, with pairs 28, 30, 1.8, with a
random intercept 30, 29, 7.5, random slopes 115, 70, 46; `da_lm()` of 2,000 features
35, 28, 22, split in two 90, 70, 55, F-tests with a random intercept 618, 326, 271;
`backward_select()` of 10 metrics 206, 174, 9; `alpha_clme()` of 10 with 1,000
bootstraps 157, 151, 142; `varpart()` 5.7, 5.6, 1.5; `varpart_hierarchical()` of 8
sets with 99 permutations 33, 24, 17.

**Seen, not changed:** `na_rule()` doesn't know the columns that a `.` in a formula
stands for. `alpha_lm()` leaves those samples out itself, in older words and without
the class `mieco_na_dropped` (its code is marked `# nocov` as if it weren't
reached); `da_lm()` and `alpha_clme()` stop. The core does the same.

`alpha_clme()` of a term with many values is slow, in R as natively: `~ age +
dose` without `term` tests `age`, and its 25 values as groups in a valley take 3.7 s
a bootstrap (of two metrics, on a busy machine), so an hour for the default 1,000.
Nothing says so.

### Open decisions, each with a recommendation

1. (Built 2026-12-26.) **`.` and missing metadata** (above). *Expand it in `na_rule()` and
   `formula_columns()`* (`frame_data.c`), and drop `alpha_keep()` and
   `complete_cases()` (`call_lm.c`).
2. (Built 2026-12-26: ["R functions as calls of the native ones"](#r-functions-as-calls-of-the-native-ones).) **The R functions as calls of these.** `backward_select()` is 20 times as fast
   natively, and `alpha_lm()` 15. *First of all for these two*, when their plots and
   `print()` need nothing else of the R code: `lm_models()`, `lm_grid()` and their
   helpers, 700 lines, would go.
3. **`forward_select()`** belongs to no family yet. *With the constrained
   ordinations*, whose permutation tests it runs.


## Family B4, as built

2026-12-25: the tests of distances. mieco's own R code, ported (with what
`bioenv()` follows of scikit-bio, BSD-3; the notice is in `bioenv.c` and in
`inst/COPYRIGHTS`).

| Function | File | Native |
|:--|:--|:--|
| `permanova()` | `call_dist_tests.c` | all of it: groups and models, every `by`, `Condition()`, pairs, strata, whole plots, a matrix of permutations, `split`, `dm ~ a + b` |
| `anosim()`, `mrpp()`, `permdisp()` | `call_dist_tests.c` | all of it, pairs and `split` too |
| `mantel()`, `mantel_partial()`, `mantel_correlogram()` | `call_mantel.c` | all of it, the three correlations, `y` in every form |
| `mantel_regression()` | `call_mantel.c` | all of it; up to 36 terms in `...` (more: `MIECO_NOT_NATIVE`) |
| `bioenv()` | `call_mantel.c` | all of it |
| `distance_decay()` | `call_mantel.c` | all of it |
| `mirkat()` | `call_mirkat.c` | all of it: one matrix or several, the four p-values, both omnibus tests |
| `dist_test()` | `call_dist_tests.c` | all of it, but arguments in `...` by position or by the start of a name |

That is 152 native functions with B3's and B5's. Everywhere: groups, strata or plots that are times
(`POSIXct`) are `MIECO_NOT_NATIVE`, and so is `dm ~ a` in the functions that have no
`formula`, with `split`. **Left to R:** `permanova_power()` (it draws studies, as
`alpha_power()`'s resampling) and `phylo_signal()`, whose kernel is now
`run_correlogram()`: take the part from "The classes" on out of it.

**The pieces,** for whoever tests or compares distances (`dist_tests.h`):

| R | Core |
|:--|:--|
| `dist_vector()` with its `title` | `dt_dist()`, `dt_dm()` (a data frame too: `dt_as_matrix()`) |
| `perm_matrix()`; "within strata" and the like | `dt_perm_matrix()`, `dt_source()`; `dt_how()` |
| `test_group_values()`; `strata_codes()`; `test_groups()$data` | `dt_groups()`; `dt_strata()`; `dt_data()` |
| `match.arg()`; `decay_choice()` | `dt_choice()`; `dt_one_of()` |
| `perm_p()`, `perm_z()`, `mantel_std()` | `dt_perm_p()`, `dt_perm_z()`, `dt_std()` |
| `pairwise_table()` | `dt_pairwise()` |
| `new_mieco_test()` | `dt_result()` |
| `default_columns()`, `say_left_out()` | `dt_default_columns()` (`envfit()` and `forward_select()` need it too) |
| `formula_dm()` | `dt_formula_dm()` |

- **An argument that the R function assigns** (`by <- match.arg(by)`,
  `groups <- formula`) counts as given from then on, which `split` passes to its
  levels, whose histories have it: `dt_assign()`, in the same order.
- **A pair of groups** is a call of the function itself (`mi_call_apart()`,
  `call.c`), by `mi_try()`, whose nodes are the call's memory and not the result's:
  freed after each pair, unless it said something.
- **`dm ~ a + b`:** R's binding looks the left side up and gives it as the attribute
  `.left` of the formula (or `.error`, the text of what went wrong). (For `rda()` and its
  kin, B3's, it is the other way round: the value has the formula, `.lhs`.)
- **`...`** (`f.dots`): arguments that the table lacks, for a function whose table has
  "...": recorded in the history as R does. In `.label`, how it was written, for
  `mantel_regression()`'s names of terms.
- **What "auto" says beside its value:** attributes of the value, `.columns` (the
  columns left out) and `.record` (its form in the history), which R's binding takes off.
- **An S4 matrix** that nodes have no form for, given as `y`, `given` or `space`, comes as a
  base matrix with `.object`: R's functions can't read its samples (`split`, missing values),
  and nor does the core then. As `dm`, they can (since B3).
- **An error of class `mieco_error` that is no input error** (`stop_mieco()`):
  `mi_raise()` with that class.

**`split` has more** (`frame_split.c`), beside B3's: `main` = `classes` and `fits`; the words
`own`, `adjusts` and `floor`; `more`, a column of the test's own (the table `EXTRAS`); `columns`,
a second pair of p-value columns; `keep` by another name ("correlation:method" in
`frame_tables.c`). The parts `table`, `pairwise`, `kernels` and `pairs` are `dt_table()`'s, which
`mi_result_table()` asks. A function with any other word isn't native with `split`.

**Faults of the shared code found here, fixed:** a formula's error could have a number of
`samples` that nobody had set (`mi_formula_fail()`); a level of `split` whose tables have no
rows in any level read memory that wasn't its own, and so did the reasons where a factor has
the level `NA` (`addNA()`), which the levels' histories called "NA" (`frame_split.c`).

**Changed in R:** sums, means and matrix products are the core's (NEWS.md): of 19,500
results (1,500 random data sets by 13 calls) 57 have a number that changed, by at most
1.7e-14 of its size: `mantel()` 3, the correlograms 47, `mantel_regression()` 2,
`mirkat()` 5; `permanova()`, `mrpp()`, `permdisp()`, `bioenv()`, `distance_decay()` none.
No p-value changed. The breaks of a correlogram are worked out without `seq()`: the
same bits in 200,000 tries. `mantel_regression()` with a factor that has the level `NA`:
NEWS.md.

**Where the two differ,** beyond what is listed above:

- `by`, `type`, `method`, `alternative` and `metric` that are none of the choices: R has
  `match.arg()`'s words; the core, "`by` must be one of ...".
- `y` or a term that is one number, without `data`: R stops in `rep.int()`'s words.
- Pairs of groups whose names come out alike ("a-b" and "c", "a" and "b-c"): the same
  error, but R warns too.
- `mantel()` and its kin without `dm`: R warns of "restarting interrupted promise
  evaluation" too.
- `permanova(plots = )` with `data` that is a plain list: other words.
- A warning longer than the 8,191 bytes that R's `warning()` keeps, as the reason why no level
  of `split` could be tested (`permdisp()` with 25 groups): whole natively.
- `dist_test()`: an argument that the test lacks is "`anosim()` has no argument `x`", where
  R's evaluator has words of its own.

**Tested:** `test-native_dist_tests.r`, build tier: some 35 forms of `dm`, 25 of the groups and
strata, 15 of the metadata, 20 of formulas, 30 of what distances are compared with, every
argument at 45 good and bad values. Validation tier: 6,000 random calls of the 12 functions
(60,000 more were run once, with other seeds: one differed, by the length of a warning,
above), 62 in 100 of which give a result: each
`identical()` to the R function's result, permuted statistics and all, errors, warnings and
messages; with R 3.6.3, 4.3.3 and 4.5.2, in the C locale and in UTF-8. `test_core.c`'s
`test_distances()`: 15 calls against R's numbers, on x86-64, Arm (QEMU) and Windows (Wine).
In Python 37 fixtures and a file of tests.

**Speed** (CPU time, medians, one thread, 100 samples, 999 permutations; R's function, then the
native call, in ms): `permanova()` 4 and 2, with 6 pairs of groups 29 and 8, split in four 27
and 2, by margin 30 and 27; `anosim()` 4 and 3, with pairs 26 and 7; `mrpp()` 4 and 3;
`permdisp()` with pairs 5 and 1; `mantel()` 11 and 11, Kendall's 195 both; the correlogram 25
and 22; `mantel_regression()` 74 and 64; `bioenv()` 13 both; `distance_decay()` 35 and 32;
`mirkat()` 6 and 4, of three matrices 28 and 21.

**Size:** 53 kB of a compressed `src/core` without its tests. The CRAN tarball with it, B3 and B5
(`data-raw/cran_tarball.sh`): 5,046,919 bytes, 46,919 over the limit; before it, 4,998,134.

**Bugs seen, not fixed here:**

- `anosim()` stops ("duplicate row.names") for a group called "Between"; `permanova()` for a
  term called "Residual" or "Total" (`by = "terms"`); and the pairs of groups for names that come out alike.
- `mirkat()` of an outcome whose squares overflow (1e200) has p = 0; it should refuse it.
- `mantel(d, 5)`, one number without `data`: "invalid 'times' value".
- `dist_test(test = "mirkat")` with two columns as `groups` and no `given`: "attempt to use
  zero-length variable name".
- `mantel_regression(backward = TRUE)` of terms that fit exactly, one without effect: "missing
  value where TRUE/FALSE needed".

### Open decisions, each with a recommendation

1. **`match.arg()`'s words** in `permanova()`, `permdisp()`, `bioenv()` and the Mantel tests
   depend on R's version and language. *Give the R functions mieco's own, as `norm_id()` has
   them;* `decay_choice()` is there for it, and the core says them already.
2. (Built 2026-12-26, but for the last three.) **The faults above.** *Name the row "Between groups" where a group has the name, and an input
   error for the others,* in R and in the core.
3. **`phylo_signal()`:** native since family B8.


## Family B8, as built

2026-12-26: phylogenetic structure, trees and community ecology. mieco's own R code,
ported (MIT, the owner's); no new code from elsewhere.

| Function | File | Native |
|:--|:--|:--|
| `mpd_ses()`, `mntd_ses()`, `beta_nti()`, `raup_crick_bray()`, `raup_crick_null()` | `call_phylo.c` | all of it, every null model |
| `assembly_processes()`, `icamp()` | `call_phylo.c` | all of it, groups and `split`, results given |
| `phylo_signal()` | `call_phylo.c` | all of it, `split` too; its correlogram is `call_mantel.c`'s |
| `read_tree()`, `root_midpoint()`, `prune_tree()` | `call_trees.c` | all of it, but the binding reads a file or an address: `read_tree()` of one is `MIECO_NOT_NATIVE` in the core alone |
| `nodf()`, `weighted_nodf()`, `nodf_test()` | `call_ecology.c` | all of it |
| `niche_breadth()`, `niche_breadth_test()`, `niche_breadth_community()`, `simper()`, `indicator_species()` | `call_ecology.c` | all of it |
| `core_features()`, `core_abundance()`, `abundance_classes()`, `core_occupancy()`, `shared_features()` | `call_core.c` | all of it, `split` too |
| `neutral_model()`, `stochasticity_ratio()`, `titan()` | `call_neutral.c` | all of it, `split` too; the option `mieco.titan_store` (how much memory `titan()` keeps, never its numbers) isn't read |
| `species_accumulation()`, `species_pool()`, `species_pool_accumulation()`, `hill_extrapolation()`, `hill_standardize()` | `call_curves.c` | all of it, `split` too |
| `rarefaction_curve()`, `alpha_div_rarefied()` | `call_curves.c` | all of it, every alpha metric |

That is 186 native functions (209 with B6's). The phylogenetic Hill numbers (`hill_phylo()`, `faith()`,
`bwpd()`) were native before. **Left to R:** `beta_div_rarefied()` (its iterations are
`draw()`'s of `call_curves.c` with a beta metric; the medians and medoids go by blocks of
pairs, and the result takes the attributes of the first draw's) and `taxonomy_tree()`, which
isn't exported and whose callers aren't native either.

**The pieces** (`eco.h`; `dist_tests.h` for the last three):

| R | Core |
|:--|:--|
| `assembly_n_draws()`; "must be a whole number from ..." | `mi_draws_arg()`; `mi_num_arg()` |
| `niche_match()` | `mi_choice_arg()` |
| `niche_values()` | `mi_count_values()` |
| `data`, and each sample's row of it; one group per sample | `mi_rows_read()`; `mi_groups_of()` |
| "samples with no counts were left out" | `mi_empty_samples_out()` |
| `validate_pairs()`, `assembly_dist()`; pairs within groups | `mi_pairs_read()`, `mi_pairs_dist()`; `mi_pair_groups()` |
| `tree_check()`, `warn_unrooted()` | `mi_tree_check()`, `mi_warn_unrooted_tree()` |
| `phylo_taxa_dm()` of some features, or with all the tips | `mi_taxa_of()`, `mi_taxa_read(f, all, )` |
| `rarefied_draw()`, `sample_sums()`, `say_auto_depth()` | `mi_rarefied()`, `mi_sample_sums()`, `mi_auto_depth()` (`call_tables.h`) |
| the numeric columns of `data`; `bioenv_vars()` | `dt_numeric_columns()`; `dt_env_vars()` |
| `correlogram_core()` | `dt_correlogram()` |
| `perm_matrix(unit = )` | `dt_perms()` |

**The recipe, corrected:**

- **A kernel called in a loop** needs `init_n_ptrs()` and its table made anew for each call,
  and `free_all()` after it ("Insufficient n_ptrs").
- **Another function by name, again and again** (`draw()`, `call_curves.c`): `mi_call()` inside
  `mi_try()`, its nodes in the call's memory (`mi_result_pool_swap(NULL)`), freed after each
  (`mi_mark()`, `mi_release()`) unless it said something new. Without the swap a hundred
  rarefied tables stay until the end.
- **Which order `row.names` and `class` have** (`mi_df_built()`): a column put in or taken out
  with `$<-` or `[<-`, and rows taken with `[`, leave the other one; the tests of parity
  name it.
- **"auto" where it isn't the default** (`n_classes` of `phylo_signal()`) keeps its place in
  the history (`mi_say_auto()`); a default that is several numbers (`q = c(0, 1, 2)`) is
  `MI_ARG_SEQ` and is compared as one (`step_is_default()`).
- **Name the test cases.** `native_differ()` gives the names of what differs, and an unnamed
  list has none: it passes.
- **`permutations` a matrix, a number that is a 1 x 1 matrix, a factor with a level `NA`**
  (`addNA()`): each found a difference in most functions. `ECO_BAD` and the generators of
  `tests/full/native_eco.r` have them, for any function of features and groups.
- **Integers and doubles** in a Python fixture's arguments aren't told apart (a record
  is JSON): leave out an argument whose history would differ by that.

**`split` has more** (`frame_split.c`): `main` = `pairs`, `features`, `groups`, `curves` and
`size`; the words `input` (the samples are those of a result given), `empty` (a level whose
table has no rows failed, for the reason that it gave) and `alone` (an argument that isn't
passed on); a list's tables, those with rows alone; and the parts `fit` and `optima`, which
are made (`mi_neutral_table()`, `mi_optima_table()`).

**Changed in R** (each in NEWS.md; the old functions' results against the new ones', 1,000
random calls each, 400 to 500 of the curves'):

- `neutral_model()`'s fit is a kernel now (`neutral_fit()`): 7 results of 1,000 changed, by at
  most 2.8e-12 of their size. `titan()`: 1, a sum of z near 0. `rarefaction_curve()` with
  `average = "median"`: `sd`, by at most 8.1e-14. `simper()`, `niche_breadth()`,
  `shared_features()`, `species_accumulation()`, `hill_standardize()`: none.
- `core_occupancy()`: the depth of proportions that add up to 1 (23 of 1,000 had `NA`).
- `assembly_processes()` with `taxa_dm` and a table that has a tree of its own: it stopped.
- `hill_extrapolation()` with `split`, a level of empty samples: its asymptotes were stacked
  into the table of sizes (`split_empty()` looked at the first table with rows).
- A factor's level `NA` is a group called "NA" in all of these, as in the tests.
- `icamp()` and `phylo_signal()` take a moxi object's tree.
- Refused where they went wrong: thresholds that are 1 x 1 matrices, `beta_nti` and `rc_bray`
  that aren't square, `min_bin_size` above the largest integer, `max_order` that is infinite or
  huge, and over 2^31 - 1 pooled reads in `species_accumulation(method = "rarefaction")`.

**Where the two differ,** beyond "Parity is the test": `phylo_signal()`'s `method` that is
none of the choices (`match.arg()`'s words, as in B4); a table of slam's with a cell given twice,
in `nodf_test()`'s `fill`.

**Tested:** build tier: `test-native_phylo.r`, `_ecology.r`, `_core.r`, `_neutral.r` and
`_curves.r`: every argument at some 25 good and bad values, 25 forms of the table, 20 of the
groups, 35 of the tree. Validation tier: 21,500 random calls of the 34 functions, eight in ten of which
give a result (and 20,400 more, run once with another seed): each `identical()` to the R function's, seeded draws and all, errors,
warnings and messages. `test_core.c`'s `test_eco()`: 55 calls against R's numbers. In Python,
60 fixtures and `test_trees.py`. The R tests with R
3.6.3, 4.3.3 and 4.5.2, in the C locale and in UTF-8; `test_core` on x86-64, plain and with the
sanitizers, on Arm (QEMU) and Windows (Wine, which needs a clean environment: `env -i HOME=...`,
or it aborts by itself). R's own tests on Windows, Arm or a Mac: not run.

**Speed** (CPU time, medians of five, one thread, 200 samples of 300 features, or 60 where
marked *; R's function, then the native call, in ms): most of
the time is the kernel's, which both share: `mpd_ses()` 106 and 107 and `mntd_ses()` 145 and 144 (99 draws),
`beta_nti()`* 56 both, `raup_crick_bray()`* 130 both, `assembly_processes()`* 155 and 150, `icamp()`* 207
both, `phylo_signal()` 26 and 20, `nodf()` 7 both, `nodf_test()` 1,817 and 1,812, `simper()` 516 and 510 (99
permutations), `indicator_species()` 3 and 2, `core_features()` 7 and 5, split in four 19 and 6,
`shared_features()` 4 and 3, `neutral_model()` 20 and 18, `titan()` 15,912 and 16,037 (100 features),
`species_accumulation()` 4 both, `hill_extrapolation()`* 373 and 361, `rarefaction_curve()` 306 and 268,
`alpha_div_rarefied()` 425 and 394. The trees take less than a millisecond, natively two or three
times R's (0.2 and 0.5): the tree is copied in and out.

**Size:** 70 kB of a compressed `src/core` without its tests (1,651,984 bytes before,
1,722,259 after). The CRAN tarball
(`data-raw/cran_tarball.sh`): 4,389,027 bytes.

### Open decisions, each with a recommendation

1. **The command-line program** doesn't run these yet: they are in `CLI_C_LATER`. *Take them
   out family by family, as the program learns numbers without limits in the schema and
   results of several tables.*
2. **`beta_div_rarefied()`.** *With whoever next works on the distances:* `draw()` is ready for it.
3. **`match.arg()`'s words** (B4's first decision) are `phylo_signal()`'s too. *The same answer.*


## Family B6, as built

2026-12-26: differential abundance by models of counts, with ANCOM, ANCOM-BC's
post-hoc tests and LEfSe. 25 functions, 175 native ones. All of it is mieco's own R code, ported.

| Functions | File | Native |
|:--|:--|:--|
| `deseq2()`, `deseq2_lrt()` | `call_deseq2.c`, `deseq2_steps.c` | all of it |
| `edger()`, `edger_lrt()`, `edger_exact()` | `call_edger.c` | all of it |
| `limma()`, `limma_voom()` | `call_limma.c` | all of it |
| `metagenomeseq()`, `metagenomeseq_zig()` | `call_metagenomeseq.c` | all of it |
| `corncob()` | `call_corncob.c`, `corncob_separated.c` | all of it, its bootstrap by `seed` too |
| `linda()` | `call_linda.c` | all of it |
| `maaslin2()`, `maaslin3()` | `call_maaslin.c` | all of it |
| `fastancom()`, `ancom()` | `call_fastancom.c` | all of it |
| `ancombc()`, `ancombc2()`, `ancombc_global()`, `ancombc_pairwise()`, `ancombc_dunnett()`, `ancombc_trend()`, `structural_zeros()` | `call_ancombc.c` | all of it; the sensitivity analysis calls the handler again, as R's does |
| `lefse()` | `call_lefse.c` | all of it, `taxonomy` too (`taxonomy_tree()` is there) |

Every argument, random effects and `split` where the function has them; no path
falls back but those of the frame itself. **Not here:** `da_test()` waits for
`dirmult_ttest()`, `dirmult_lm()`, `indicator_species()` and `rademu()`.

**The pieces** (`da_model.h`), on top of B5's `lm_model.h` and `da_input.h`, for the
next functions of a table and a model:

| R | Core |
|:--|:--|
| the formula or `groups`, then `da_design()` with the checks of its rank | `mi_da_formula()`, `mi_da_model()`, `mi_da_random()`, `mi_da_rank()` |
| `contrast`; `reduced`; which coefficients are tested | `mi_da_contrast()`, `mi_da_pair()`, `mi_da_sides()`; `mi_da_reduced()`; `mi_da_tested()` |
| `ebayes_squeeze()` | `mi_da_squeeze()` |
| the input of a function of logs (`zeros`, `pseudocount`) | `mi_da_log_input()`, and `mi_log_pseudocount()`'s flags `MI_PC_*` |
| a kernel's error for a sample | `mi_da_try()` (which has no `arg`, as `c_sample_error()`) |
| the table, a row per feature or per feature and coefficient | `mi_da_rows()`, `mi_da_add()`, `mi_da_tests()` |
| `coef`, `vcov`, `design` and the other attributes, `new_mieco()` | `mi_da_by_feature()`, `mi_da_covariances()`, `mi_da_end()` |
| numbers with limits; a choice in the function's own words | `MI_DA_NUMBER()`, `mi_da_fraction()`; `mi_da_word()` |
| the arguments of another call | `mi_da_with()`, `mi_da_bare_table()` |

**In the frame:** the default `~ 1` (`MI_ARG_FORMULA`), and a default that is an
attribute of the first argument, `attr(fit, 'term')` (`MI_ARG_OF_FIRST`).

**In `split`:** `columns` (several sets, as `corncob()`'s), `own` and `decide`
(`maaslin3()`, `ancombc()`), the reasons that a method's own flags give, clades that
other levels have, and `bias_counts`. *`decide` is let through for every function*: one
with a rule of its own, as `dirmult_ttest()`, needs its code before it is made native.

**The recipe needed:**

- *Step 2*: an estimate that a search ends on is as good as its tolerance. The prior of
  `deseq2()` with 3 or fewer residual degrees of freedom was 1e-7 off, and not the same
  in two languages; it is now the zero of the derivative. Small iterations in R (separation,
  the shorth, a pseudoinverse) became kernels that both call.
- *Step 6*: `data.frame()` takes row names from the first column that has names:
  `lefse()`'s are its features'.
- *Step 7*: a string of `mi_text()` in the call's *record* (`norm`) is as wrong as one in
  the result. Only the sanitizer showed it.
- *Step 8*: a second table (`bias_counts`) has a line in `native_call()`; `lefse()` has
  `.taxonomy`. What a binding `.found` in another argument must not go on to a call within a
  call (`mi_da_bare_table()`).
- *Step 9*: `identical()` takes 0 for -0. Python's fixtures, compared as text, don't.

**Changed in R** (NEWS.md): the steps above. 150 random calls of each function before
and after: `deseq2()` by up to 6e-7 of a number, only with 3 or fewer residual degrees
of freedom; `limma()` and `limma_voom()` 1.1e-14; `ancombc2()`, 13 calls, 2.7e-13 (and a
covariance that is 0 but for rounding); nothing else but the faults: `corncob()` gave
p-values where the null fit of a likelihood-ratio test hadn't converged, and stopped for
integers as `max_iters` and `tol`; `lefse()` stopped for a feature without a name and
for `wilcoxon = matrix(TRUE)`; a level NA in its `subgroups` is "NA"; a formula without
terms in `fastancom()`; `zero_handling` of `linda()`; two of base R's "NaNs produced". In the core, a factor
with the level NA in a `split` crashed it (`split_reason()`).

**Where the two differ:** a result's formulas have the environment of the argument
`formula`; `phi_formula` of `corncob()` has in R that of its own.

**Tested**: `test-native_da_models.r` in both tiers: 536 results over some
thousands of chosen cases, and 7,200 random calls (400 of each of 18 functions, half or
more of which give results), 400 of `structural_zeros()`, and the four post-hoc tests of 400
random fits, where these work (`MIECO_NATIVE_CALLS` sets how many). None differs. With two other
seeds, 1,200 of each of the 18, and the post-hoc tests of 1,200 fits: 2 of `corncob()` differed
(a standard error that is NaN, not NA), fixed. R 3.6.3 and 4.5.2 too, with
fewer random calls. `test_core` has 50 cases with R's numbers: Linux, with the sanitizers, Windows (Wine), Arm (QEMU).
In Python, 65 fixtures.

**Speed** (one thread, 60 samples, 400 features, ms; R's function, native): `deseq2()`
46, 33; `edger()` 36, 35; `edger_exact()` 82, 75; `limma()` 5.1, 2.3; `limma_voom()` 13, 11;
`metagenomeseq()` 30, 27; `corncob()` 28, 26; `linda()` 5.7, 3.8; `maaslin2()` 2.6, 1.3;
`maaslin3()` 92, 89; `fastancom()` 5.4, 3.4; `ancom()` 69, 66; `ancombc()` 29, 29; `ancombc2()` 68,
57; `lefse()` 3.5, 1.7; `ancombc_pairwise()` 19, 4.7. The kernels were in C already.

**Size:** 75,300 bytes of a compressed `src/core` without its tests (77,800 with them). The CRAN
tarball with this family and B3 to B5: 5,113,572 bytes with R's roxygen comments, 4,391,519
without them, as `data-raw/cran_tarball.sh` now makes it.

**Taken out with R's** (2026-12-26): `stopped_warning()` of `call_ancombc.c`, the warning of an EM stopped
at `max_iters`, which the owner has decided against (core_library.md, 2026-12-26).

**Seen, not changed** (the command line): `mieco deseq2 --formula "~ gap + three"
--contrast c b` checks the contrast against the formula's first variable, so it needs
`--term three`; `--norm iterate` isn't taken; `--taxonomy` of `lefse` takes lineages but not the
file that its help promises; `--sensitivity` takes no pseudocounts.

### Open decisions, each with a recommendation

1. **`da_test()`.** *With the next family*: `dirmult_ttest()`, `dirmult_lm()`,
   `indicator_species()` and `rademu()`, with `split_decide_dirmult_ttest()`; the wrapper
   itself is `alpha_test()`'s twin.
2. **The command line's four gaps** (above). *Fix them with the C program's second
   table arguments*, so that both programs have one rule.
3. **The environment of `phi_formula`.** *Leave it*: no function of mieco reads it.


## Family B7, as built

2026-12-26: associations and networks, samples over time, and the rest of what takes a
table and gives one or describes it. 39 functions, 214 native ones (248 with family B8). All of it is
mieco's own R code, ported; `decontam.c` keeps decontam's notice (Artistic 2.0) for the two
scores that moved there from `R/decontam.r`.

| Functions | File | Native |
|:--|:--|:--|
| `vlr()`, `rho_p()`, `phi_s()`, `sparcc()`, `spiec_easi_mb()`, `spiec_easi_glasso()`, `secom_pearson()`, `secom_spearman()`, `secom_dcor()`, `assoc_spearman()`, `assoc_pearson()`, `feature_assoc()`, `assoc_pairs()` | `call_assoc.c`, `cross_patterns.c` | all of it |
| `cross_assoc()`, `halla()` | `call_cross.c` | all of it, `given` too |
| `assoc_network()`, `assoc_network_compare()`, `assoc_network_diff()`, `assoc_network_random()`, `assoc_network_robustness()`, `assoc_network_vulnerability()`, `assoc_cohesion()`, `assoc_rmt()` | `call_network.c`, `network_analyze.c`, `assoc_rmt.c` | all of it |
| `first_differences()`, `first_distances()`, `volatility()`, `nmit()`, `dysbiosis_score()` | `call_longitudinal.c` | all of it |
| `decontam()`, `decontam_not()`; `size_factors()` | `call_decontam.c`, `decontam.c`; `call_tables.c` | all of it |
| `batch_correct()`, `combat()`, `combat_seq()`, `mmuphin()`, `conqur()`, `conqur_tune()` | `call_batch.c` (which `percentile_norm()` shares) | all of it |
| `principal_response_curves()` | `call_prc.c` | all of it; its RDA is `rda()`'s handler, called again |
| `envfit()` | `call_envfit.c` | all of it, of a split ordination too |

No path falls back but those of the frame itself. **Not here:** `feature_volatility()`
needs `random_forest()`, so it goes with that family. `log_ratio()`, `balance()`,
`log_ratio_features()`, `variation_array()` and `zero_pattern()` were in nobody's list: see "Ratios and zeros, as built".

**The pieces** (`assoc.h`), for the next functions:

| R | Core |
|:--|:--|
| `check_limits()`; a whole number; a word, or the start of one | `mi_limits()`; `mi_count_arg()`, `mi_whole()`; `mi_one_of()`, `mi_word_start()` |
| the samples of any input with their rows of `data`, then `per_sample()` | `mi_samples_of_t`, `mi_samples_data()` |
| `sort(unique(x))`, and each value's place | `mi_sort_unique()` |
| `stop_mieco()` | `mi_stop()` |
| a call within a call, its error and what it said | `mi_call_apart()`, with `mi_outcome_raise()` and `mi_outcome_say()` |
| a `dist` of features | `mi_assoc_new()`, `mi_assoc_end()` |
| `columns_informing()`, `formula_variables()` | `dt_columns_informing()`; `dt_formula_terms()`, `dt_variable_of()` |
| `envfit_ord()`, `envfit_table()`'s match | `mi_axes_read()`, `mi_sample_map()` |
| a corrected table as a result | `finish()` of `call_batch.c` |

**In the frame:** the defaults `c(0.05, 0.95)` (`MI_ARG_TWO`), `c(FALSE, TRUE)`
(`MI_ARG_FLAGS`) and `list()` (`MI_ARG_LIST`); a result's `norm` may be several steps,
`"clr batch"`.

**In `split`:** an input that is `x` or `data` (`split_x_input()`), arguments that may all
be missing (`na_ok`), an `x` that is a table with its samples in columns (`table_x`),
tests that fill several rows (`repeats`), and, where the levels are those of a split
input (`follows`), the call's own `data` and `strata`.

**The recipe needed:**

- *Step 2*: dense algebra in R (a logistic fit and its predictions, a design's scaling)
  moves into the kernel that both call: `conqur_presence()`, `network_analyze()`,
  `rmt_spacings()`. It is less code than porting it beside the R. The mean of `TRUE` and
  `FALSE` rounds twice in R: `sum(x) / n`.
- *Step 2*: `rowsum()` and `colMeans()` are not the core's sums. A mean for each group is
  `core_col_means()` of the group's rows.
- *Step 5*: an argument of another name that holds a table (`x`, `y`) is checked by a
  frame of its own whose `counts` it is, and the errors are restated (`check_as()`); what
  that frame chose is copied back.
- *Step 5*: a value that "auto" chose replaces the one kept in the step in its place.
- *Step 6*: `df$x <- ...` turns the order of a data frame's attributes round, and
  `data.frame()` doesn't: `mi_df_built()` for the second only.
- *Step 7*: what is allocated between `mi_mark()` and `mi_release()` must hold nothing that
  a warning still points to: release only if nothing was said.
- *Step 7* (again): a vector of `mi_text()` strings goes through `mi_strings()`. The
  sanitizer found one put in by hand.
- *Step 9*: give each case a name. `native_differ()` returns the names of those that
  differ, and a case without one looks like none.

**Changed in R** (NEWS.md). Random calls before and after: associations and networks,
3,000: none has another number, but for `assoc_rmt()`, whose spacings change by up to 3e-14, and
where rounding put one below 0 (now 0) other chi-square p-values, in 41 of 149 scans, and
another cutoff in 2. Samples over time (400), batch corrections (500), contaminants and size
factors (400): none. `principal_response_curves()`: the coefficients of 102 of 300, by up to 4e-16 of
the largest. `envfit()`: a factor's centroids, in 261 of 400, by up to 9e-15 of the largest
on the axis (a centroid that is 0 but for rounding is another such number). Faults: `cross_assoc()` of a sparse table with
negative values and `norm = "rclr"` read outside its table; `assoc_rmt()` of one cutoff named its row
`"chisq_poisson"`; `principal_response_curves(scaling = NULL)`, `first_differences(NULL)` in R 4.4 and a
1 x 1 matrix as a flag of `combat()`.

**Where the two differ**, each beside its test: an argument that `batch_correct()`'s method lacks
("`combat()` has no argument `seed`"), as `dist_test()`'s; base R's own words for a list as a column
of `envfit()`'s `data`; and its warnings where a required argument is missing ("restarting
interrupted promise evaluation"), where text is given for a number, and of `range()` for a
sparse table of nothing above 0.

**Tested**: `test-native_assoc.r`, `_cross`, `_network`, `_longitudinal`, `_decontam`, `_batch`, `_prc` and
`_envfit`: every argument with some 40 odd values, each table class, both margins; and in the
validation tier 23,650 random calls, half or more with results. None differs.
R 3.6.3 and 4.5.2 too, in the locales C and C.UTF-8, with 3,000 random calls each. `test_core` has 62 cases with
R's numbers: Linux, with the sanitizers, Windows (Wine), Arm (QEMU). In Python, 67 fixtures. On the way the
sweeps found what the chosen cases hadn't: 3 calls of `cross_assoc()`, and 3 of `conqur()`, whose `adjusted` said that
a taxon it could not fit was.

**Speed** (one thread, 60 samples, 100 features, or 30 where marked *, ms; R's function, native):
`vlr()` 1.7, 1.3; `rho_p()` 1.6, 1.3; `phi_s()` 1.6, 1.3; `sparcc()`* 15, 15; `spiec_easi_mb()`* 0.9, 0.7;
`spiec_easi_glasso()`* 1.2, 1.0; `secom_pearson()`* 3.7, 3.6; `secom_spearman()`* 6.8, 6.7; `secom_dcor()`* 38, 37;
`assoc_spearman()` 3.2, 3.2; `assoc_pearson()` 3.4, 2.8; `assoc_pairs()` 1.0, 0.7; `cross_assoc()` 8.0, 7.9;
`halla()`* 2.8, 1.4; `assoc_network()` 7.7, 6.5; `assoc_network_compare()` 96, 1.2; `assoc_network_diff()` 2.0,
1.8; `assoc_network_random()` 11, 10; `assoc_network_robustness()` 50, 50; `assoc_network_vulnerability()` 19, 19;
`assoc_cohesion()` 49, 48; `assoc_rmt()` 2.2, 1.7; `first_differences()` 2.2, 0.5; `first_distances()` 0.7, 0.4;
`volatility()` 1.6, 0.9; `nmit()` 1.1, 1.0; `dysbiosis_score()` 1.3, 0.4; `decontam()` 1.6, 0.8; `decontam_not()`
1.1, 0.6; `size_factors()` 2.3, 2.5; `combat()` 1.1, 0.6; `combat_seq()` 32, 32; `mmuphin()` 1.8, 1.0; `conqur()`*
20, 20; `conqur_tune()` (10 features) 42, 5.9; `principal_response_curves()` 16, 12; `envfit()` 4.2, 1.6, of a split
ordination 8.8, 1.2. The kernels were in C already.

**Size:** 93,000 bytes of a compressed `src/core` without its tests (97,000 with them); 5,000 less of `R/`. The CRAN
tarball with this family and all others to B8: 4,539,225 bytes.

**Seen, not changed:** `spiec_easi_glasso()` with weights that are NaN ends in base R's "missing
value where TRUE/FALSE needed"; `cross_assoc()` takes a moxi object as `x` but not as `y`; `rule` of
`spiec_easi_*()` and `sign` of a network without edges (logical, not text); `envfit()` refuses a list column
in base R's.

### Open decisions, each with a recommendation

1. **`feature_volatility()`.** *With `random_forest()`* (family B10).
2. **The functions of log ratios in nobody's list** (above): done, "Ratios and zeros, as built".
3. **An ordered `treatment`** in `principal_response_curves()`. *Take it*, as an unordered
   factor in its order: a dose is one. One line in each language. (Done in B11.)
4. **`conqur_tune()` with no feature in a band.** *An input error about `prevalence`.* (Done in B11.)


## Ratios and zeros, as built

2026-12-26: the five functions of log ratios that were in no family's list. `src/core/call_ratios.c`, all of
it mieco's own R code, ported; the kernels are those that R calls.

| Function | From | Native |
|:--|:--|:--|
| `log_ratio()`, `balance()` | `R/log_ratio.r` | all of it |
| `log_ratio_features()` | `R/log_ratio.r`, `rank_source()` and `da_rank_covariate()` (`R/plot_rank.r`), `da_term_covariate()` | all of it; ordinations, results of differential abundance, vectors |
| `variation_array()`, `zero_pattern()` | `R/coda_diagnostics.r` | all of it |

**The pieces were there** (`mi_log_ratio_table()`, `mi_feature_set()`, `mi_assoc_new()`, whose `clust` orders a matrix by a
`dist` that is thrown away). New: `mi_record_auto()` (`frame.h`), `record_auto()`'s record without a message. The effect column of each method
whose effect has a direction (`DA_TESTS$effect` where `signed`) is a table of the file's own, `EFFECTS`: a test runs a table of
every `id` of `DA_TESTS`, so a method added to R and not there fails it.

**The recipe needed:** nothing new. *Step 2*: `variation_array()`'s `sum()` and `rowSums()` are the core's in R now. *Step 5*: `clust = FALSE` is "none" in the
result, so the value to record is the frame's, not the argument.

**Changed in R** (NEWS.md): `clr_var` and `total_var` by a last bit in some tables; `log_ratio_features()` without `x` has the words of anything that can't be ranked.

**Where the two differ:** nowhere found.

**Tested:** `test-native_ratios.r`: every form of a table, each argument with 34 odd values, 21 kinds of sides, all methods of `DA_TESTS`; validation tier, 6,000 random calls, more than
half with a result: none differs. `test_core` has 6 digests, a ranking and an error. In Python, 8 fixtures.
The program in C runs all five since its third stage, with nothing written for them.

**Seen, not changed:** `plot_rank()` and `coda_dendrogram()` have `rank_source()` and `norm_gate()` in R still; the first can read `read_ranking()` here
when its plot moves.
## Family B10, as built

2026-12-26: what the other families left, the embeddings of distances, and the functions that
learn from a table. 33 functions, and the resampling of `alpha_power()`: 281 native ones. All of it is mieco's own R code, ported.

| Functions | File | Native |
|:--|:--|:--|
| `dirmult_ttest()`, `dirmult_lm()` | `call_dirmult.c` | all of it |
| `rademu()` | `call_rademu.c` | all of it |
| `da_test()`, `alpha_test()`, `dist_test()`, `count_ord()`, `dist_ord()` | `call_wrappers.c` | every method but `alpha_gam` (mgcv's), `rpca` and `rpca_phylo` |
| `alpha_power()`, `permanova_power()` | `call_power.c` | all of it, resampling too (not `alpha_gam`) |
| `beta_div_rarefied()` | `call_curves.c` | all of it |
| `forward_select()` | `call_varpart.c` | all of it |
| `tsne()`, `umap()`, `largevis()`, `pacmap()`, `phate()`, `diffusion_map()`, `isomap()` | `call_embed.c` | all of it |
| `lda()`, `plsda()`, `oplsda()`, `splsda()`, `splsda_tune()` | `call_discrim.c` | all of it |
| `diablo()`, `diablo_tune()` | `call_diablo.c` | all of it |
| `dmm()`, `enterotype()`, `valencia()` | `call_community.c` | all of it; `valencia()` without `centroids` only in R, whose data they are |
| `sourcetracker()`, `feast()` | `call_source.c` | all of it |
| `random_forest()` | `call_forest.c` | all of it |
| `elastic_net()`, `coda_lasso()`, `coda_lasso_pairwise()` | `call_lasso.c` | all of it |

What isn't native says so by its argument (`method`, `test`, `centroids`; `folds` as a data
frame of text beside numbers that aren't whole). `predict()` stays R's.

**The pieces**, for the next functions of this kind:

| R | Core |
|:--|:--|
| `splsda_groups()`, `splsda_dummy()`, `splsda_classify()`, `splsda_error()`, `pls_vip()` | `learn.h`: `mi_learn_groups()`, `mi_dummy()`, `mi_classify()`, `mi_error_rate()`; `call_discrim.c` |
| `default_folds()`, `rf_folds()`, the argument `folds` | `mi_default_folds()`, `mi_folds_new()`, `mi_tune_folds()` |
| `splsda_triplets()`, `splsda_rows()`: a table of some of a table's samples | `mi_rows_table()`, `mi_rows_of()` |
| `rf_pr_curve()`, `rf_roc_curve()`, their areas and tables | `mi_pr_curve()`, `mi_roc_curve()`, ... (`learn.h`) |
| `match_da_test()` and its kin; a method run by name | `mi_match_row()`; `call_wrappers.c` |
| `smacof_solve()`; `ord_result()` of more kinds | `mi_smacof()`; `mi_ord_end_as()` (`ord.h`) |
| a list of tables: `mieco_step_tables()` | `mi_step_tables()`, and `counts` a list in `mi_samples_read()` |

**In the frame:** the defaults `c(5, 10, 15)` (`MI_ARG_NUMBERS`) and another argument's value
(`MI_ARG_OF`: `sink_depth = depth`); `mi_format_all()`, `format()` of several numbers at once.
**In `split`:** `na_ok`'s variables are the function's own, `decide` of `dirmult_ttest()`, the
reasons of `rademu()`, and the tables of source tracking and of forests. **In Python:** `diablo()` takes a dict of
tables, or a list; an argument that is columns or a formula (`given`) is a formula when it has
a tilde; `pairs` of `beta_div_rarefied()` can't be a function (its samples are those that rarefying keeps).

**The recipe needed:**

- *Step 2*: `mean()`, `colSums()`, `rowsum()`, `crossprod()` and `%*%` were in every one of these
  functions. `core_group_means()` and `core_row_means()` (`R/core_stats.r`) stand for two more.
  A power of two that R makes with `^` can be off by a bit (`tsne_scale()`).
- *Step 4*: NaN decides which branch R takes: `max(m, NaN)` is NaN, `which(diff(s) != 0)` drops it,
  `which.min()` has no answer. Random tables without empty or constant features never show it.
- *Step 6*: `df$x <- v` moves `row.names` before `class`; `data.frame()`, `cbind()` and `rbind()` leave it last.
- *Step 7*: `mi_result_node()` returns its argument itself where the result is the call's:
  a node on the stack must be copied (`mi_node_copy()`).
- *Step 9*: a digest of all of a result's numbers (`test_by_name()` in `test_core.c`; count, and a
  weighted sum) checks a function with one line per call.

**Changed in R** (NEWS.md): the sums and products above, whose last digits may differ; and faults:
`random_forest()` of an ordered factor; `diablo_tune()` with a block of fewer features than components;
the first `lambda` of `coda_lasso(standardize = TRUE)` with several constant features; samples of one name in
`dmm()`, `enterotype()` and `valencia()`; whole numbers beyond R's integers; `forward_select()` with an
object's missing metadata; the row name of `permanova_power()` of one size; `umap()` and `pacmap()` of huge distances.

**What sizes memory has an upper bound**, checked before anything is allocated: `at_most()` (`R/validate.r`) and
`mi_at_most()` (`frame_data.h`), 1,000,000 but for `n_lambdas` (10,000) and `sourcetracker()`'s passes (1e8); NEWS.md lists them.
Of what is capped by the samples or the features (axes, neighbours, types) nothing needed one.

**Where the two differ:** without `counts`, `da_test()` in R also warns of "restarting interrupted
promise evaluation". An argument in `...` that a method lacks is an error of R's evaluator, which the core
words itself. `pairs` as a formula, or beyond 2^31 - 1, warns in R. The words of `match.arg()` are R's.

**Tested**: in both tiers, `test-native_wrappers.r`, `test-native_embed.r`, `test-native_learn.r`,
`test-native_types.r` and `test-native_forest.r`, and more of `test-native_da_models.r`, `test-native_curves.r`,
`test-native_varpart.r` and `test-native_power.r`: some thousands of chosen cases, and random calls: 600 each of `dirmult_ttest()`,
`dirmult_lm()` and `rademu()`, 1,500 of `forward_select()`, 1,000 of `beta_div_rarefied()`, 500 of each embedding, and 2,000 of
each of the 16 of the last six rows. None differs (one did: the class of an error that R marked as out of reach, fixed). `MIECO_NATIVE_CALLS` and `MIECO_NATIVE_FNS` set how many and of which.
R 3.6.3 and 4.5.2 (in the C locale) too, with 100 random calls of each. `test_core` has 70 calls with R's numbers: Linux, with the
sanitizers, Windows (Wine), Arm (QEMU). In Python, 52 fixtures.

**Speed** (one thread, 60 samples, 100 features, ms; R's function, native): `diablo_tune()` 62, 6.0;
`splsda_tune()` 31, 6.6; `rademu()` 3.2, 0.9; `da_test()` 4.6, 1.4; `forward_select()` 4.1, 1.3; `diablo()` 3.3, 1.2;
`lda()`, `plsda()`, `oplsda()`, `splsda()` 1.2 to 1.5, 0.6 to 0.9; `valencia()` 2.2, 1.0; `sourcetracker()` 4.6, 2.9;
`enterotype()` 7.0, 4.8; `random_forest()` of 100 trees 28, 24; `elastic_net()` 47, 43. The embeddings, `dmm()`, `feast()` and
`coda_lasso()` are as they were: their time is the kernels'. None is slower.

**Size:** 98,400 bytes of a compressed `src/core` without its tests (101,900 with them). The CRAN tarball with all
families: 4,695,315 bytes, and 4,912,600 with `main`'s moxi files and plots.

**Seen, not changed:** the validation tier's `test-feast.r` holds `feast()` and `sourcetracker()` within 0.05 of each other on
one simulated table, where they are 0.09 apart (as they always were: "Family B11, as built"); the command line read `--given "~ a"` as a
column's name (until B11).

### Open decisions, each with a recommendation

1. **VALENCIA's centroids in the core** (16 kB compressed, MIT), so that `valencia()` needs no `centroids` in
   Python. *Not now*: Python's package can carry them as a file of its own, which costs CRAN's tarball nothing. (Done so in B11.)
2. **`alpha_gam()`** calls mgcv. *Leave it R's*: `alpha_test(test = "gam")` says so elsewhere.
3. **`rpca()`, `rpca_phylo()`, `rpca_joint()` and `ctf()`** belong to no family yet. *Next*, together: their
   kernels are in C, and `count_ord()` is then whole. (Done in B11.)


## Family B11, as built

2026-12-26: the last functions that the core lacked, what a fitted model says of new samples, an
upper bound for every number that sizes memory, and a test that had failed. 291 native functions, with the log ratios that came beside them. All of
it is mieco's own R code, ported.

| Functions | File | Native |
|:--|:--|:--|
| `rpca()`, `rpca_phylo()`, `rpca_joint()`, `ctf()` | `call_rpca.c` | all of it |
| `feature_volatility()` | `call_longitudinal.c`, on `mi_forest_run()` (`call_forest.c`) | all of it, recursive feature elimination too |
| `predict()` of `random_forest()`, `splsda()`, `diablo()`, `elastic_net()`, `coda_lasso()`, `coda_lasso_pairwise()` | `.predict`: `call_predict.c`, `call_forest.c`, `call_diablo.c` | all of it; R's methods are calls of it |
| `valencia()` without `centroids` | the bindings | below |

**What is left to R:** `alpha_gam()` and what calls it (`alpha_test(test = "gam")`), whose fits are mgcv's. Every method
of `count_ord()` is the core's. `taxonomy_tree()` is no function of the package's; what native `lefse()` needs of it is in
`call_lefse.c`, and its other caller is `plot_tree()`.

**`.predict`** takes `object` (the model), `counts`, and what the method of the model's kind takes, and runs that
kind's (`.predict_splsda`, ...). It has a name with a dot because it is no exported function: R has it as `predict()`'s methods
(`native_predict()`, `R/native_call.r`), Python as `result.predict(counts, ...)`. A model may come from a file or from
another program, so its parts are checked before they are followed (a forest's nodes, the sizes of matrices). `learn.h` has
the pieces: `mi_fit_columns()` (the new table's features among the fit's), `mi_fit_table()`, `mi_project()`. In the C program
it waits for a command: `mieco predict` (cli.md, "Not done").

**VALENCIA's centroids** are data of the R package. For the others they are
`data-raw/reference/valencia_centroids.moxi`, a result file of 21,016 bytes, written by `data-raw/valencia_centroids.r` with
the R package's: in the Python package as a file (21 kB of a wheel), and in the C program itself, 21 kB of it, made into C by
`CMakeLists.txt`. *In* the program and not beside it, for a
program of one file is copied as one. The core has none (a caller of its own is told to
give `centroids`), and CRAN's tarball is as it was. The owner's answer, 2026-12-26: yes, so.

### Numbers that size memory

`COUNT_LIMITS` and `COUNT_LIMITS_OF` (`R/validate.r`) are the most that each argument that counts something may be; the
comment there has the rule, and `NEWS.md` the numbers. A bound is against typing errors. Checked by
`check_count()` in `mieco_begin()`, and in the core by `check_sizes()` in `mi_frame_begin()` with the table that
`data-raw/frame_tables.r` writes: so before anything else in both, with the same words, and **a new function needs no line for it if
its arguments have the usual names**. `mieco_schema()` shows it as `max`. `COUNT_CAPPED` has those that need none, for more
than there are samples is taken as that many before anything is allocated (`pcoa(n_axes = 1e10)`, which people write for "all").

- **How they were found:** each of the 713 numbers without a `max` that native functions took, one at a time in the function's
  probe call (`tests/full/schema_probes.r`), as 2^31 - 1, for 8 seconds. 22 asked for memory that Linux refused, up to
  1,600 GB (`rarefy(times =)`, `sparcc(n_draws =)`, `spiec_easi_*(n_subsamples =, n_lambdas =)`, `secom_*(n_splits =, n_thresholds =)`,
  `maaslin3(n_draws =)`, `nodf_test()`, `niche_breadth_test()`, `hill_*()`, `rarefaction_curve(n_depths =)`, `species_pool(cutoff =)`, `n_axes` of
  `dca()`, `splsda()` and `diablo()`), and 14 were still running; the other 677 ended, with a result or an error. With the bounds, the 564 numbers
  still without one all ended. (Not tried: a run at the bounds' own values. On large data those may still ask for more than there is, and get the error below.)
- **`test-native_sizes.r`** gives each of the bounded arguments (one row for each function) more than its bound, and the bound itself, in R and natively; and
  has the numbers that have none, each in a list that says why (the data bound it; it is a measure). A new one has to go into one.
- **Where memory is refused**, `mi_no_memory()` ends the whole call: `mi_error()` was caught by `mi_try()`, so that a level of a
  `split` without memory became a level without a result (in Python and the C program; not in R). `test_core` makes
  each of its calls by name again with one allocation refused, or that one and all after it, at six random places (a long call at one)
  (`starved_call()`; the linker's `--wrap`, so not on macOS): the call must end with an error that says so, or give the same result.
  It found that; `spiec_easi_*()` calling it an input error; and **results that were wrong without a word**: a worker of
  `hill_standardize()` and `hill_extrapolation()`, `dmm()`, `dirmult_lm()` (more than 16 coefficients) or `pacmap()` (more than 64 axes) that got no scratch memory left
  its share undone. Such a worker now calls `mi_worker_no_memory()`, and `run_parallel()` ends the call.

### `test-feast.r`

It did not fail since the random streams changed: **it has failed since it was written** (805293cc, 2026-12-22:
`feast()` and `sourcetracker()` 0.0976 apart on that mixture, 0.05 allowed; 0.0976 before the streams changed, 0.0920 since). Over 40 seeds
of `sourcetracker()` it is 0.094 (sd 0.003). SourceTracker2 itself (2.0.1-dev, four seeds) gives `sourcetracker()`'s
answer: 0.437 (0.438) for the share whose truth is 0.34, where `feast()` has 0.35. Neither is off; the methods differ, by SourceTracker's prior of its
unknown source (`alpha2`), which is smooth where the simulator's is sparse. Over 100 mixtures the largest difference is 0.013 to 0.24, median
0.06, so the test asked for what about half of all mixtures don't have. It now asks for the mean difference (median 0.015, at most 0.044), for
each method's distance from the truth, and for SourceTracker2's answer on the mixture that failed.

### Small things, on the owner's word

- **`write_result()` and `read_result()`** (`R/result_file.r`): R's users write and read the result files that the program and Python have, by
  `cli_result_write()` and `cli_result_read()`, without a call or a study in them. Of the 349 functions with a probe, 339 results come back the same (12 of
  them but for the environments of formulas); nine `match_*()` and `ord_surface(keep_gam = TRUE)` hold functions, an input error.
- The generated wrappers (packaging.md) have the family: five Galaxy tools and Python functions more, and the bounds in all. `calls.py` got rows
  for `ctf()`, `feature_volatility()` and `rpca_joint()`; `predict()` has no wrapper.
- **`principal_response_curves()`** takes an ordered `treatment`; **`conqur_tune()`** names `prevalence` when no feature is in a band.
- **`--given "~ a"`**: one word that starts with `~` is a formula for each argument whose `forms` in the schema have `formula`
  (`is_formula_word()`, `check_value()` in `src/cli/schema.c`). The record keeps the words as they were written.

**In the recipe:**

- *Step 5*: a list of tables whose errors say which one: `of_table()` (`call_rpca.c`) passes on what was said, `of_block()` (`call_diablo.c`)
  makes one warning of it, as their R functions do.
- *Step 6*: `rep()` of a factor sets its class before its levels, where `[` has them the other way; `$<-` with a vector that has
  names keeps none of them in a column; `set_mieco()` puts `.mieco` last (`mi_mieco_last()`).
- A result that isn't in a registry of methods needs its title in `method_name()` (`call_ord.c`).

**Changed in R** (NEWS.md): the sums and means of `ctf()`, of `rpca()` and its kin and of the recursive elimination are the core's (250 random calls
of each function against the code before: the same bits, but for `global_variance` and what is made of it in 2 calls of `feature_volatility()`, 1.3e-16 of themselves); `rfe_step` beyond R's integers; `rpca_joint()` of a table of one feature; the bounds, and the words of some that were there;
`predict()`'s errors for a `type` that is none and for missing values.

**Tested**: `test-native_rpca.r` and `test-native_feature_volatility.r` in both tiers (chosen cases, and 1,000 random calls of each
function, 77 to 97 % of which give a result), all `identical()`; `test-native_predict.r`: 700 calls of 24 models against what the R code gave (3,000
in scratch: the same bits). In `test_core`, 15 calls with R's numbers, and every bound. In Python, 23 fixtures.

### Open decisions, each with a recommendation

1. **`mieco predict`** in the command-line programs: *next*, `mieco predict --model fit.moxi --counts new.tsv`; the core and the files are ready.
2. **`feature_volatility()`'s `...`** has no flags there (cli.md: `to = "random_forest"` in the schema). *With 1.*
3. **R's own `split_run()`** still takes memory that R refuses for a level's failure, with a warning that quotes it. *Leave it*: it goes when the
   functions become calls of the native ones.


## R functions as calls of the native ones

2026-12-26, on the owner's word: `alpha_lm()` and `backward_select()` first; 2026-12-27, **all the
others: the body of each of the 291 is one line**.

```r
backward_select <- function (x, formula, data, statistic = c('f', 'lrt', 'wald'), ..., cpus = n_cpus() ) {
  native_fn('backward_select')
}
```

`native_fn()` (`R/native_call.r`) gives the core the arguments that the caller gave, and
only those (`missing()`, by the function's own formals), so that history records them as
`mieco_begin()` did; how `x` was written, for a vector is called by its variable; what is in
`...`; and the user's call. The function keeps its signature, its help and its place in the
schema. It checks nothing.

The order: first the tests and models, which had the most R code for a kernel and the most stored cases; the
metrics last, whose R code was a line or two each and whose calls are the most frequent, once the binding's overhead was
measured. One commit each (lines of `R/`, added and removed):

| Family | | Family | |
|:--|--:|:--|--:|
| tests of alpha diversity and features, power, letters, varpart | +15 -4,224 | learning, community types, source tracking | +17 -4,716 |
| differential abundance by models of counts, `da_test()` | +27 -5,336 | ecology, phylogeny | +35 -5,324 |
| tests of distances | +12 -2,872 | tables, zeros, log ratios, batches, contaminants | +30 -3,008 |
| ordinations, embeddings | +32 -5,717 | metrics, `alpha_div()`, `beta_div()` | +93 -1,206 |
| associations, networks, over time | +28 -3,328 | what only tests called; shared checks | -733 |

### The pattern, step by step

For the next function that has both R code and a native one:

1. **See that nothing is left to R.** Run the parity tests, and read "Where the
   two differ" for the function. Each entry is something a user would see change: make the core
   do it, or say it in NEWS. `grep mi_not_native src/core` for what the core refuses.
2. **Store what the R code gives, before touching it.** Commit first; install that commit; then

   ```sh
   Rscript data-raw/expected/native_stored.r Inf 0 <family> [<function> ...]
   ```

   runs the family's parity tests (`test-native_<family>.r`) with `native_differ()` and
   `native_agrees()` replaced by one that takes notes, and those that `more` in the script adds (what the parity
   tests could not hold, because the core left it to R). Add the commit to the script's header. The file,
   `tests/full/expected/native_<family>.rds`, is self-contained (each distinct argument once), so the parity
   tests then go.
3. **Compare thousands of random calls once**, without keeping them: the same script with
   `MIECO_STORED=<folder>`, `MIECO_STORED_BIG=Inf` and `0 600`, then `native_stored_differ(path = , tol = 0)` with the new version installed. A change that is meant to be one: `native_stored_again.r`.
4. **Replace the body**, and delete what only it used. What nothing refers to any more is found by
   following the names from the exported functions, the methods, the C code and the text of the registries
   (`<generic>_mieco_<kind>()`, `validate_<argument>()` are called by names that are pasted together).
5. **Run every test**, not only the family's: wrappers, split, schema, plots, examples. A test of a deleted
   helper goes, or tests what the helper was for by the function. One that gives a *kernel* its reference's own draws
   keeps its R code in `tests/full/kernels/` (below).
6. **Compare a user's session**, errors with their calls: calls written as people write
   them (`f(y)`, `f(y * 2)`, `lapply(l, f)`, a misspelled argument, an argument that fails), and every help page's
   examples, in both versions, and `diff`.
7. **Measure**, and say in `NEWS.md` what a user may notice.

**Stored outcomes are digests.** 137,934 calls (45,886 give a result) take 1.6 MB, 0.8 MB more than the 5,095 that
were stored whole. Errors, warnings and messages are kept as they are; of a value, four numbers
(`native_digest()`, `helper.r`): one that tells its bits, one that tells all but its numbers (types, names, attributes and their
order, what is missing), a weighted sum of its numbers, and how many these are. Where the bits are others, on a platform with other
logarithms, the second must be the same and the third within 1e-9. The rule for what is kept: **every chosen case of the build tier, and no
random one** (a chosen case costs some 10 bytes, a random table some kB, which don't compress), but for `alpha_clme()`, which has
random ones alone (60). To see what the R code gave in a case, install ee46c41 beside.

**An R body that must stay for some calls** goes into `native_fn()`, by a test of the arguments, not after a
failure. There are two:

- `alpha_lm(shannon ~ g, data = d, split = "site")`, whose left side only R can look up, runs R's `split_run()`, whose levels are
  native calls again (`native_two_sided()`). (Without `split`, a formula as `x` is an error. Nobody documented that it works with it.)
- `alpha_test(test = "gam")`: the core checks the call and works out the design, and gives them back (`.back`, `call_wrappers.c`), for
  R to call `alpha_gam()` with, whose fits are mgcv's.

### What the binding does now that R's functions did

- **Names of arguments in `...`** that a wrapper passes on: the start of a name, and none, as R matches them (`native_dot_names()`).
- **Errors within an argument** are raised once, with the user's call (`native_force()`). `mieco_begin()` tried each argument
  and let the function fail on it later, with one to three warnings of "restarting interrupted promise evaluation" before.
- **What "auto" chose**, within an R function of mieco's that is running (`da_sensitivity()`, a plot): is that function's to say and
  record (`native_said()`, `native_within()`, `say_auto()`).
- **Values that only R can put in order**, times above all: the attribute `.order` (`native_order()`), `list(values, labels)`, which
  `read_factor()` (`frame_vectors.c`) takes and which no result carries out. `native_call()` doesn't give it.
- **Text beyond ASCII without a mark of its encoding, in the C locale**: its bytes go in and come back as they are.
- **Memory**: a result's long vectors are R's own from the start (the hook `vector()`, `mi_node_new()`), and given as they are, not
  copied (`own_vector()`, `src/mieco_call.c`).

### What was found on the way

The parity tests had not shown these; the package's other tests, the examples and odd data frames did. Fixed in the core or the binding:

- A data frame whose columns have no names, or lack one (`unname(meta)`), **crashed R**, in `alpha_lm()` since it is native and in any
  call by name (`strcmp()` of a NULL): columns are numbered, or called "NA" (`mi_columns_named()`), and `mi_names_add()` takes a NULL.
- `envfit()` numbers columns without names. `pairwise_letters(order_by = tapply(...))`, an array of one dimension.
- A table of slam's class without the element `dimnames`, with `split`: its absent features were in other rows.
- slam's tables without slam loaded: `pairs` as a function, `taxa_dm`.
- A tree with too few edge lengths says so. `corncob()`'s `phi_formula` keeps its own environment.

### Before and after

| | Before (ee46c41) | After |
|:--|--:|--:|
| `R/`, lines; bytes | 129,722; 5,888,801 | 93,678; 4,529,425 |
| installed package, bytes | 37,296,393 | 35,137,920 |
| CRAN tarball (`data-raw/cran_tarball.sh`), bytes | 5,750,818 | 5,370,823 |
| `tests/`, bytes tracked (none is in the tarball but `cran/`) | 20,743,745 | 21,309,893 |

| CPU time, one thread, ms: before, after (peak memory beyond the input, MB) | small: 24 x 30 | 2,000 x 5,000, dense | the same, sparse |
|:--|--:|--:|--:|
| `shannon()` | 0.8, 0.5 | 136, 119 (0, 0) | 56, 58 (0, 0) |
| `alpha_div(, 'hill')` | 1.5, 1.1 | 151, 150 (0, 0) | 72, 78 (0, 0) |
| `bray()` | 1.0, 0.6 | 18,176, 17,791 (91, 38) | 17,718, 17,761 (99, 38) |
| `normalize(, 'percent')` | 0.8, 0.5 | 285, 252 (76, 76) | 115, 133 (46, 84) |
| `rarefy()` | 1.2, 0.5 | 842, 744 (229, 191) | 313, 337 (83, 75) |
| `filter_features()` | 0.9, 0.6 | 442, 228 (236, 114) | 373, 113 (221, 84) |
| `count_rollup()` | 0.7, 0.6 | 138, 136 (0, 0) | 58, 59 (0, 0) |
| `replace_zeros_mult()` | 0.5, 0.5 | 532, 352 (153, 76) | 289, 215 (114, 76) |
| `alpha_wilcoxon()` | 4.9, 0.7 | 13, 8 (0, 0) |  |
| `alpha_kruskal()` | 3.3, 0.6 | 5, 3 (0, 0) |  |
| `da_ttest()` | 3.2, 0.8 | 536, 340 (198, 46) | 250, 204 (76, 46) |
| `da_wilcoxon()` | 3.4, 1.0 | 1402, 1194 (152, 42) | 1149, 1091 (91, 42) |
| `da_lm()` | 4.0, 1.1 | 525, 334 (198, 46) | 244, 194 (76, 46) |
| `linda()` | 3.9, 1.4 | 1559, 1215 (259, 46) | 1151, 1072 (107, 46) |
| `permanova()` | 2.7, 0.8 | 56, 31 (0, 0) |  |
| `anosim()` | 2.0, 0.8 | 246, 187 (84, 61) |  |
| `mantel()` | 1.5, 0.8 | 194, 85 (152, 30) |  |
| `pcoa()` | 1.1, 0.7 | 653, 493 (0, 0) |  |
| `pca()` | 0.9, 0.6 | 62, 95 (0, 0) |  |
| `rda()` | 2.1, 0.7 | 169, 186 (0, 0) |  |
| `random_forest()` | 9.0, 2.8 | 243, 227 (40, 31) |  |
| `splsda()` | 2.2, 0.7 | 208, 183 (46, 46) |  |
| `core_features()` | 2.7, 0.6 | 686, 525 (192, 46) | 353, 328 (152, 46) |
| `assoc_spearman()` | 1.2, 0.8 | 603, 713 (106, 84) |  |
| `decontam()` | 2.1, 0.9 | 362, 375 (122, 69) | 159, 214 (61, 69) |

(Distances of 200 features in the large tests of them; `pca()` and `rda()` of 500, forests of 300 samples; a busy machine.) No function takes more memory
than before but `normalize()` and `decontam()` of a sparse table: the handlers of tables list its cells first (`read_cells()`, `call_tables.c`). A call by name has 0.3 to 0.5 ms around its kernel, less than the R code had.

### `tests/full/kernels/`

12,026 lines of the R code that went, which no longer ship: how a test gives a kernel what its reference drew (null models' tables,
permutations, folds, dispersions, starts). No exported function takes these. Its README says what it is for, and what would replace it.

### What is left in R, with a recommendation

| Functions | Why | |
|:--|:--|:--|
| `beta_partition()`, `beta_partition_multi()`, `composition_power()`, `geo_dist()`, `dbmem()`, `moran_i()` | their kernels are the core's, their arguments and results nobody's yet | *next: one family, some 950 lines of R* |
| `da_sensitivity()`, `subject_summary()` | R code over native calls | *with them* |
| `alpha_gam()`, `ord_surface()` | mgcv's fits | *stay* |
| `split_run()` (`R/split.r`, 94 kB) | `alpha_gam()`, `ord_surface()`, `beta_partition()` and `x ~ g` with `split` | *cut to what these four need, after the first row* |
| `alpha_table()`, `da_table()`, `result_parts()`, `methods_text()`, the schema and `mieco_resolve()` | read results and registries | the core has the first three by name with a dot; *when the plots are done* |
| `print()`, `as.data.frame()`, `[` and the other methods | R's own | *stay* |
| the entries of `src/init.c` that only `tests/full/kernels/` calls | | *go with them, file by file* |


## Parity is the test

(Since 2026-12-27 the R functions *are* calls of the native ones, and the parity tests that this section and the families'
name, `test-native_<family>.r`, are gone: their cases are in `tests/full/expected/native_<family>.rds`, with what the R code gave, and
`test-native_stored.r` runs them. For the next function with both, all of this holds again: write such a test, and then store it.)

`R/native_call.r` has `native_call(fn, ...)` (not exported: for tests and
for a later switch of the R functions to the core), which turns R's
objects into nodes, runs `mi_call()` and turns the result back.
`tests/full/build/test-native_call.r` (the frame, alpha diversity) and
`test-native_beta.r` (distances), and their validation twins, then hold the
native functions to R's:

- `identical(native_call('shannon', counts = m), shannon(m))` for every
  native function, over dense and sparse tables, both margins, integer
  and double counts, each argument at its default and away from it, with
  and without names: the whole object, `.mieco` and all;
- the same error for the same bad input: condition class, message, `arg`,
  `samples`;
- the same warnings, with their class and samples, and the same messages, with
  their fields;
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
  `scipen` and `OutDec`. So does the message of a pseudocount.
- `clust` that asks for a clustering: `MIECO_NOT_NATIVE`, below.
- A table without a stored value above zero, sparse, with a log: the same
  error; the R function's `range()` first warns, twice, of "no non-missing
  arguments".
- `pairs` above 2^31 - 1: the same error; R warns of the conversion too.
- `pairs` that is a formula, a call, a symbol or an environment: an input error
  of `pairs` in both; R's says that `anyNA()` can't look into it.
- A complex or raw value for an argument that the call doesn't read
  (`pseudocount`, with a norm without logs), or that `as.numeric()` makes a
  number of (`alpha`): refused natively; the R function keeps it in its
  history.
- The few errors and warnings that are base R's own ("NaNs produced", of
  `jensen()`; "missing value where TRUE/FALSE needed", in one about `pairs`)
  are in English natively, and in the session's language in R.

- An argument that is not given and has no default: `metric` in
  `alpha_div()` and `beta_div()`, and `x` in `pairwise_letters()`, has R's own words, in English, and the class
  that R gave such an error before 4.5. Without `counts`, `mpd()`, `beta_mpd()`
  and the like warn too in R, of "restarting interrupted promise evaluation".
- `metric` as a matrix of one name: used natively; R can't compare it.
- An argument of `alpha_div()` or `beta_div()` that is a symbol or a call: R's
  `do.call()` evaluates it; natively it is refused, or not read.
- The list of every metric, in the error for a `metric` that is none, has
  lines for a width of 80 and the order of the letters' codes. R wraps it for
  `options(width = )` and sorts by the session's language. So does the
  list of those that a partial name begins. (Tested for the width: no language
  installed here sorts these names otherwise.)
- A tree with labels for its inner nodes, but without `Nnode`:
  `philr_distance()` works natively, as distances need no names of
  coordinates; R stops with "missing value where TRUE/FALSE needed".

A function is listed as native (`mieco_has()`) only when all of this
holds for it. **It may be native for part of an argument's values only where
the rest needs something that the core lacks, and the core says so** with the
status `MIECO_NOT_NATIVE` (`mi_not_native()`): never by another result, and
never silently. An invalid value of that argument is still R's input error,
and everything that the function does return is identical. The one case so far
is `clust`: `NULL`, `FALSE` and `"none"` are native, and the clusterings, which
are `stats::hclust()`'s (GPL, so not to be copied) or `pcoa()`'s, are not.
`mieco_has()` is 1 for such a function.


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
- **Errors** are `mieco.InputError` (with `.arg` and `.sample`),
  `mieco.NotNativeError` (with `.arg`) and `mieco.Error`; warnings are Python's; Ctrl-C stops a call (the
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
4. The alpha metrics with a tree (done 2026-12-24); the beta metrics and
   UniFrac (done 2026-12-25); `philr_tree()` in the core, the nine metrics
   that need it, and `alpha_div()` and `beta_div()` (done 2026-12-25).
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
- 2026-12-25: **the frame, R's binding, and 28 alpha metrics** (all but
  `alpha_div()`, which waits for `mpd` and `mntd`): see "The frame, as
  built". Each is `identical()` to its R function, attributes in order,
  over dense and sparse tables, both margins and about 35 odd values per
  argument; errors and warnings are the same. Where they can't be the
  same is listed there, each with a test.
- 2026-12-25: `mi_call_depth` is each thread's own, and a failed call
  leaves none running. `brillouin()` needs R's `lgammafn()`: where no
  binding gives the maths library, the core hasn't that function at all
  (`mieco_has()`), so Python has 27 of the 28.
- 2026-12-25: **Python on real functions.** The binding marks a table that
  lies row by row with `.margin`, and no longer changes `margin` or the
  history. 266 tests pass: every fixture of a native function gives the
  same result file from Python as from R, byte for byte but for `call`
  and `methods`. 83 cases wait for functions that are not native yet.
- 2026-12-25: **54 distances: the beta metrics and the five UniFracs**
  (`call_beta.c`), each `identical()` to its R function over every table
  class, `norm` and about 60 odd values per argument, with its errors,
  warnings and messages. What stood before them:
  - `clust`: native without a clustering, and `MIECO_NOT_NATIVE` with one;
  - `norm`: `validate_norm()` has a message of mieco's own (`norm_id()`,
    `R/validate.r`), in place of `match.arg()`'s, and the core the same;
  - `pseudocount = "auto"`: a message hook;
  - `mieco_invalid_distances`: warnings with a class and samples;
  - `pairs` as a function: R's binding (`native_pairs()`) and Python's
    (`pairs_from()`) evaluate it before the call, both with positions from 1.

  Python has 53 of them (`raup_crick()` needs `lgammafn()`), so 80 functions,
  and its parity cases are live.
  - **Bug seen in the R function, not fixed here:** `jensen()` is NaN, with a
    warning, for two samples that differ in the last digits: the divergence
    comes out a hair below 0 (-3e-17), and has no root.
- **Next:** `philr_tree()` in the core (see "Order"); `pcoa()`, which would
  also give `clust = "pcoa"`; a clustering of mieco's own for the rest of
  `clust`.
- 2026-12-25: **54 of the 59 beta metrics, the five UniFracs among
  them**, merged; 82 native functions in R, 80 in Python (`brillouin()`
  and `raup_crick()` need R's `lgammafn()` until the core has its own).
  The build tier and Python's 565 tests pass on the merged tree.
- 2026-12-25: **the core has its own maths** (core_library.md,
  "Distributions"), so `brillouin()` and `raup_crick()` are in every
  binding: 82 native functions in Python too, 573 tests. The "auto"
  pseudocount is rounded by `mi_fprec()` in R's own functions as well
  (`auto_pseudocount()`): R's `signif()` bit for bit between 1e-15 and
  1e15 (112,000 values tried), and the same in every binding beyond.
  `ace()` no longer writes before its array for a negative count (NaN for
  that sample), nor casts a count of 2^31 to int.
- 2026-12-25: **`clust` is native** (the eight linkages and `'pcoa'`:
  [core_hclust.md](core_hclust.md)); what earlier entries and "The
  frame, as built" say of `mi_not_native()` for `clust` is history. The
  one difference: an error for infinite distances names the first sample
  natively and all of them in R.
- 2026-12-25: **every metric, and `alpha_div()` and `beta_div()`**: 93
  native functions. All of it is mieco's own R code, ported:
  - `philr_tree()`, with its checks and messages, and `dist_vector()`, for
    `taxa_dm` in any form (`src/core/frame_taxa.c`): `mpd()`, `mntd()`,
    `beta_mpd()`, `beta_mntd()`, their weighted forms, and `philr_distance()`;
  - `METRICS`, `match_metric()` and `match_name()` (`src/core/metrics.c`).

  One function of R's own stood in the way, `isSymmetric()`: what differences
  between a matrix and its transpose are rounding. `is_symmetric()`
  (`frame_taxa.c`) is written from the documented behaviour of it and of
  `all.equal()` as its author knew it (the help pages were not open; R's
  source was not read), and from its answers: the same as R's 3.6.3, 4.3.3 and 4.5.2 for 60,000 matrices near
  its limits, 20,000 of them in the validation tier.
  - **Not tested alike:** an object whose own tree or table is damaged (a moxi
    object without matrices) stops R's binding before the core has checked
    `clust`, which `beta_mpd()` and the like check first.
- 2026-12-25: **the frame for data**, and `alpha_wilcoxon()`, `alpha_ttest()`
  and `alpha_kruskal()` on it: 96 native functions. Every argument, `split` too;
  20,000 random calls gave R's results to the last bit, or its errors, warnings
  and messages. All of it is mieco's own R code, ported. R 3.6.3, 4.3.3 and
  4.5.2; the core's own test on Linux (x86-64, Arm) and Windows. The one R
  function that changed is `kw_stat()`, whose `rowSums()` is the core's now: of
  30,000 values of H none is another number.
- 2026-12-25: **family B2**: `da_wilcoxon()`, `da_ttest()`, `alpha_cor()`,
  `pairwise_letters()` and the closed forms of `alpha_power()`: 101 native
  functions. See "Family B2, as built"; the recipe is corrected where it did not
  work as written.
- 2026-12-25: **family B1**: `normalize()`, `rarefy()`, QMP, `count_rollup()`,
  `filter_features()`, `percentile_norm()`, the log-ratio transforms and zero
  replacement: 117 native functions. See "Family B1, as built".
- 2026-12-25: **family B3**: the ordinations, `ord_biplot()`, Procrustes and
  co-inertia: 133 native functions. See "Family B3, as built".
- 2026-12-25: **family B5**: `alpha_lm()`, `da_lm()`, `backward_select()`,
  `alpha_clme()`, `varpart()`, `varpart_hierarchical()` and `vif()`: 140 native
  functions. See "Family B5, as built".
- 2026-12-25: **family B4**: the tests of distances, `permanova()` to `mirkat()`, and
  `dist_test()`: 152 native functions with B3's and B5's. See "Family B4, as built".
- 2026-12-26: **family B6**: the models of counts, `deseq2()` to `corncob()`, with ANCOM, ANCOM-BC and
  LEfSe: 175 native functions. See "Family B6, as built".
- 2026-12-26: **family B7**: associations, networks, samples over time, contaminants, size factors,
  batch corrections, response curves and `envfit()`: 248 native functions with the others. See "Family B7, as built".
- 2026-12-26: **decided and built** (the owner's answers of that day): no warning of
  `ancombc()`; `split_group`; a formula's `.` in the rule of missing metadata (of the
  61,216 calls of the parity tests of models, ordinations and distances 104 come to something else: most
  stopped with "Missing values (NA)" and now leave the samples out); the faults listed under B1, B4 and
  B5 (`rarefy()`, "Between", "Residual", pairs of one name, `mirkat()`'s unit, `alpha_clme()`'s
  many values), each in R and the core, each with its parity cases; and `alpha_lm()` and
  `backward_select()` as calls of the native ones (above). Not changed: `simper()`, which gives two
  pairs of one name without a word.
- 2026-12-26: **family B8**: phylogenetic structure, trees, assembly processes,
  `phylo_signal()`, niches, `simper()`, `indicator_species()`, the core microbiome, the neutral
  model, TITAN, species accumulation, Hill numbers and rarefaction curves: 209 native
  functions with B6's. See "Family B8, as built".
- 2026-12-26: **family B10**: what the others left (`dirmult_ttest()`, `rademu()`, `da_test()`, `forward_select()`, ...),
  the embeddings, and the learning functions, `lda()` to `random_forest()`: 281 native functions with the others. See "Family B10, as built".
- 2026-12-26: **family B11**: `rpca()` and its kin, `ctf()`, `feature_volatility()`, `predict()`, VALENCIA's centroids outside R, and an
  upper bound for every number that sizes memory: 291 native functions with the log ratios. See "Family B11, as built".
- 2026-12-27: **R's functions are calls of the native ones**, all 291. See "R functions as calls of the native ones".
- 2026-12-25: **every alpha and beta metric and both wrappers are
  native**: 93 functions, in R and in Python (637 tests). With `clust`
  native too, nothing of the two families is left to R.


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
- **What the core says.** Warnings and messages are kept until the call is over
  and delivered then, in order: a warning as a `mieco.MiecoWarning` whose
  `.kind` is R's class and whose `.samples` are those at fault, a message to
  the logger `mieco` at the level `INFO`, which shows nothing unless the
  program asks.
- **`pairs` as a function** is called as R calls it: positions from 1, the
  lower first, in the order of the distances. An exception of its own goes
  through as it is, where R says "`pairs` could not be evaluated".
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
