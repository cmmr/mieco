# A core C library, with R, Python and command-line bindings

**Status:** being implemented, on the owner's word (2026-12-24), in the
order of "Review and revised approach" below, which wins wherever the
older sections differ from it. It has no number in [TODO.md](TODO.md),
which ranks methods. Read [README.md](README.md) first: its promises (same
results as the reference, deterministic for any `cpus`, no new
dependencies) hold for every binding. "Progress" at the end says what is
done.

**The question:** can mieco become a C library (`libmieco`) that an R
package, a Python package and a command-line program all call, so that the
three give the same numbers and the same figures?

**The answer:** yes for the C that exists, which is about half of mieco.
The other half is R that does real work (formulas, fits, p-values, plots),
and it has to move into C before a second binding can share it. Stage 1
below is worth doing on its own; the later stages are a decision for the
owner.


## Review and revised approach (2026-12-24)

A review of this plan against the code, before any of it was built. The
layout stands. The approach changes: **fix the contract first, and treat
the move of R's arithmetic into C as work behind it**, scheduled by
demand.

### What the review found in the code

- **The C is not reentrant.** About 1,000 file-level variables in 108
  files hold a call's state, shared with its worker threads
  (`permanova.c`'s `pm_*`, `unifrac.c`, `tsne.c`, most others). R runs one
  call at a time; two Python threads would not.
  - **One lock around every call into the core** (`mi_begin()` takes it).
    A call already uses all its threads, so little is lost. New code may
    pass a struct instead; old code need not change.
- **Windows compilers differ.** `long double` is used in 36 files, and
  pthreads are found by their header. Microsoft's compiler has neither
  (its `long double` is a double), so a wheel built with it would differ
  from R in the last digits and run on one thread without saying so.
  - Wheels and the CLI are built on Windows with MinGW-w64 (UCRT), as
    Rtools builds R packages. A build without threads fails in CI.
- **The fixtures are R's.** All 164 files of `tests/full/expected/` are
  `.rds`. Other bindings need them in a format they can read.
- **The schema exists only inside R**: defaults come from `formals()`,
  descriptions from the installed help pages.
  - R stays the source. `inst/schema/schema.json` is written from it
    (`data-raw/schema_json.r`), committed, and a test fails when it is
    stale. Flags, signatures, wrappers and atima's forms read the JSON.

### What changes in the design

- **One entry point, not 386.** `mieco_call(name, inputs, options, &result)`
  with a generic result (named tables, arrays, strings and attributes).
  A binding is then one routine that converts values each way, and a new
  method needs no binding code. The typed kernels behind it are internal.
  This replaces "generate ... the C option structs" under "Arguments,
  defaults and messages".
- **The result and the call record are part of the contract.** Titles,
  the history that re-runs a call, `methods_text()`, references and
  `split` are about 4,000 lines of R that atima builds on, and the plan
  left them out. A result outside R carries the same `.mieco` fields, and
  a call is recorded as JSON (function, arguments, inputs by name) that
  any binding can run again.
- **The CLI's contract first, on R.** Its flags and files are fixed now,
  and a launcher runs them through the R package (mieco needs only base
  R). Bioconda, Galaxy and nf-core then have every function at once; a
  function moves to native code behind the same flags when all of it is
  in the core. This replaces stage 7's rule that the CLI offers a method
  only then. See [cli.md](cli.md).
- **Python on the stable ABI** (`abi3`), with the buffer protocol and
  not NumPy's C interface: one wheel per platform, which QIIME 2's pinned
  environments can install.
- **New C goes into the core.** A workflow compiles `src/core/` where R's
  headers are not to be found, so nothing there can come to need them.
- **One list of the core's files:** `src/core/SOURCES`, which
  `CMakeLists.txt` reads and `data-raw/makevars_objects.r` writes into
  both Makevars; a test fails when they differ.
- **The core is always compiled into its binding,** never installed as a
  shared library, so its ABI is no one's to depend on.

### atima

atima's server is R, so the R package stays the first of the bindings,
and what atima reads is frozen through every stage: `mieco_schema()`,
`mieco_check()`, `mieco_resolve()`, `mieco_data()`, messages with
`labels`, and the result contract (`test-result_contract.r`). Those
tests pass before any stage is pushed.

What the restructure gives it:

- `schema.json`, read without a call to R;
- **figures as data:** the display list as JSON, drawn by the browser.
  Each mark then needs the row of the plot's table it stands for (a
  sample, a feature), for hover and selection: `mieco_mark` gains `row`;
- **one font:** a server cannot ask the browser how wide a string is, so
  the layout uses the compiled-in metrics of one openly licensed font,
  which atima loads (licence to be checked when it is chosen);
- **reports that travel:** from the call record, a result's R, Python or
  command-line equivalent.

If p-values move in their last digits (stage "Distributions"), atima's
cached results do too: its cache keys should include mieco's version.

### Order

1. **The core's runtime and the split** (`src/core/`): hooks for memory,
   errors and interrupts, the call lock, the files that need no R moved
   there, then every other file split into kernel and glue. No result
   changes.
2. **The contract:** `schema.json`; the CLI's flags and files; the result
   and call record as JSON; fixtures other bindings can read.
3. **The CLI on R,** then bioconda, Galaxy and nf-core.
4. **`mieco_call()`, the native pilot and the Python package.**
5. **The display list,** then distributions, linear algebra, formulas
   and the methods, as in "Stages".

## How a file moves into the core

The rules of stage 1, for whoever splits the next file. `src/core/` is
the core; `src/` is R's binding. `src/core/mieco_core.h` has the table of
what replaces each thing the C took from R.

**A file with no `SEXP` in it** moves whole:

```
sh data-raw/to_core.sh knn.c lanczos.c
```

which moves it, renames what it took from R's headers (`R_alloc()` to
`mi_alloc()`, `error()` to `mi_error()`, `NA_REAL` to `MI_NA_REAL`, ...),
and rewrites `src/core/SOURCES` and both Makevars' lists of objects.

**A file with `.Call` entry points** is split in two, the glue's name
beginning with `r_` (since 2026-12-25: two files of one name were
hard to tell apart in an editor and in a compiler's messages):

- `src/core/<name>.c`, the kernel: everything that computes. It includes
  `mieco_core.h` and nothing of R's. Where the `SEXP` function read its
  arguments into the file's variables, ran the threads and filled a
  result, the kernel gets one function that takes plain C (pointers,
  lengths, numbers, the core's structs) and does the same, declared in
  `mieco_core.h` under the file's heading.
- `src/r_<name>.c`, the glue: `#include "mieco.h"`, and the `SEXP`
  functions alone, each of which reads R's objects, calls the kernel and
  builds R's result. `src/init.c` and the R code don't change.
- Run `sh data-raw/to_core.sh` with no file, or
  `(cd src/core && ls *.c | LC_ALL=C sort > SOURCES)` and
  `Rscript data-raw/makevars_objects.r`, to list the new file.

**Rules:**

- **No result changes, not in the last bit.** The same operations in the
  same order. A split that needs arithmetic reordered is not ready.
- **The kernel allocates with `mi_alloc()`** (or `safe_malloc()`, as
  before), and the glue allocates R's result. A kernel that fills a
  result takes the buffer from the glue (`REAL(result)`); one whose
  result's size is known only afterwards returns `mi_alloc()`ed memory
  and its size, and the glue copies. Results are never built in the
  kernel.
- **Errors keep their words.** `mi_error()` and `mi_input_error()` take
  what `error()` and `mieco_input_error()` took. Never from a worker
  thread (R's could not be called there either).
- **Names of samples and features** reach a kernel as `const char **`
  (or as an index the glue turns into a name), not as a `SEXP`.
- **Tables and trees:** `ecomatrix_t` and `ecotree_t` are the core's
  (`new_ecomatrix()` and `new_ecotree()`, which fill them from R's
  objects, are glue). `em->sample_names` is the binding's own handle for
  the samples' names (R's: the character vector): only glue reads it.
- **R's maths library** (`Rmath.h`: `pt()`, `lgammafn()`, ...) is not
  the core's; the core has its own of each function a kernel has needed,
  and more (`src/core/dist.h`): `mi_pt()` for `pt()`, with the same
  arguments (but `mi_psignrank()` takes scratch). They have no state and
  raise no errors, so worker threads may call them. The numbers differ
  from R's in the last digits: see "Distributions". One that is missing is
  written there, from the mathematics, never from R's source. Sorting:
  `sort_values()` for `R_rsort()` and for `R_qsort()` of plain values,
  `select_kth()` for `rPsort()` (`select.h`). `mi_p_adjust()` is
  `p.adjust()`. `special.h` and `fixed_math.h` are the core's.
- **A kernel's own header.** Declarations that only a file's kernel and
  its glue share go in `src/core/<name>.h`, which both include, not in
  `mieco_core.h`: files split at the same time then don't meet there.
- **A declaration that takes a `SEXP`** stays in `src/mieco.h`; all
  others are in `mieco_core.h`. `mieco.h` includes the core's header
  first, so every file of `src/` sees both.
- **`# nocov` marks** move with their lines.
- **Check:** the core alone (`cmake -B build && cmake --build build &&
  ctest --test-dir build`), then the R package's build tier. Where a
  kernel can be called without R, add a call to
  `src/core/tests/test_core.c`.

## What the core still takes from R

The one list of what has to be written anew (R's own code is GPL, so
none of it may be copied) before the core stands without R. Keep it
current: a call left in glue, or an R function found in the way of a
native function goes here.

### 1. R's maths library: done (2026-12-25)

Every kernel in every binding calls the core's own functions
(`src/core/dist.h`), and the hook table (`mi_math_t`, `NEEDS_MATH`) is
gone. "Distributions" says what each was written from and how accurate it
is.

| Function | Kernels that call it |
|:--|:--|
| `mi_lgammafn` | alpha_div (`brillouin`), beta_div, dmm |
| `mi_pt`, `mi_qt` | dirmult, dirmult_lm |
| `mi_pf`, `mi_df` (F density) | ancom (`pf`), ebayes |
| `mi_pchisq` | ancom |
| `mi_pbeta`, `mi_pgamma`, `mi_qgamma` | edger_disp |
| `mi_pnbinom_mu`, `mi_qnbinom_mu` | batch_combat_seq |
| `mi_dnorm`, `mi_plogis` | metagenomeseq (from worker threads) |
| `mi_pnorm`, `mi_qnorm`, `mi_qchisq`, `mi_qf`, `mi_qbeta`, `mi_pnbinom`, `mi_qnbinom`, `mi_psignrank`, `mi_digamma`, `mi_trigamma`, `mi_choose`, `mi_lchoose` | none yet: for part 4 |

### 2. R's routines called from glue, around a kernel

| What | Where | |
|:--|:--|:--|
| `R_rsort()` | `src/secom.c` | done: `sort_values()` (`select.h`) |
| `R_qsort()` | `src/nmds.c` | done: `sort_values()`. It sorted values alone, with none missing, so the order of ties can't be seen |
| `eval()` of `p.adjust()` | `src/dirmult_lm.c` | done: `mi_p_adjust()` (`p_adjust.c`), in the kernel |
| `errorcall()` (an error with no call) | `src/proportionality.c`, `src/ancom.c`, `src/ancombc.c` | the check itself, made by each binding |

`sort_values()` was compared with `R_rsort()` and `R_qsort()` on 5,000
arrays, and `mi_p_adjust()` with `p.adjust()` on 60,000 (every method, `n`
given or not, ties, zeros, missing values): the same bits. In 'BY', R adds
1 + 1/2 + ... + 1/n in long doubles; `mi_p_adjust()` rounds each sum as
x86's do, on every platform.

Done earlier, for the record: `rPsort()` (`select_kth()`), `R_isort()`
(`qsort()`), `vmaxget()` / `vmaxset()` (`mi_mark()` / `mi_release()`).

### 3. R functions that stand before a native function

Found while making functions native ([core_call.md](core_call.md)):

| R function | Stands before |
|:--|:--|
| `stats::hclust()` | done 2026-12-25: `hclust_tree()` ([core_hclust.md](core_hclust.md)), which R's `dist_clust()` takes too. `cross_assoc.r`, `coda_dendrogram.r`, `icamp.r` and `abundance_heatmap.r` take it too since 2026-12-25 (nothing in `R/` calls `stats::hclust()`); before that they called R's |
| done 2026-12-25 (`mi_cut_tree()`, `frame_taxa.c`): `philr_tree()` (R code that cuts the tree) | `mpd`, `mntd`, `beta_mpd`, `beta_mntd`, their weighted forms and `philr_distance`: nine metrics, and so `alpha_div()` and `beta_div()` |
| `match.arg()`'s own message | done 2026-12-25: `norm_id()` raises mieco's own |
| `message()` through `say_auto()` | done 2026-12-25: `mi_message()` |
| `dist_vector()` (a `taxa_dm` in any form) | done 2026-12-25: `mi_dist_read()` |
| `match_metric()` | done 2026-12-25: `metrics.c` |
| `format()` of a number, under `options(digits=)` | titles with `q` or `theta` |

### 4. R's statistics used by the R code itself

Not in any kernel: the R half of the package, counted on 2026-12-24
("What was measured"). These are what stage "Formulas" and the methods
must provide before those functions can be native. The core now has
`p.adjust()` and every distribution function in this table; the R code
still calls R's.

| What | Calls in `R/` |
|:--|:--|
| `p.adjust()` | 78 |
| `pnorm` 29, `pt` 24, `pchisq` 20, `qnorm` 20, `qt` 17, `pf` 13, `qf` 7, `pbeta` 3, `qchisq` 3 | about 140 |
| `terms()`, `model.matrix()`, `model.frame()`, `as.formula()` | 87 files |
| `qr()` 51, `solve()` 13, `svd()` 6, `eigen()` 6, `chol()` | 55 files |
| `hclust()` 26, `quantile()` 21, `cor()` 13, `dist()` 15 | |
| `glm.fit()`, `lm.fit()`, `uniroot()`, `optimize()` | 21 files |
| `t.test()`, `wilcox.test()`, `cor.test()` | 13 |
| mgcv (`alpha_gam()`) | stays in R |

## What was measured (2026-12-24, at commit ce10bae)

Counts are of lines that are neither blank nor comments.

| | |
|:--|:--|
| C | about 61,000 lines in 157 files under `src/` |
| R | about 61,000 lines in 219 files under `R/` (plus 47,000 of roxygen) |
| `.Call` entry points | 177 `SEXP` functions, against about 640 plain C functions |
| `.Call` sites in R | 449; 72 R files have none |
| Exports | 386 |

**What already suits a library:**

- No BLAS or LAPACK is called from C, and R's RNG is never used: PCG and
  MT19937 are in `src/`, with `lanczos.c`, `fixed_math.h` and `special.h`.
- Threads are mieco's own pool (`src/parallel.c`), on pthreads.
- In most C files under a tenth of the lines touch R's API, at the top
  (reading arguments) and the bottom (building the result).
- `data-raw/expected/` holds the references' outputs as CSV and TSV, so
  another binding can be tested against the same numbers.

**What ties the C to R:**

| What | How much | In a core library |
|:-----|:---------|:------------------|
| `R_alloc()` | 2,031 calls, 123 files | An arena that is freed when the call returns |
| `error()` | 485 calls, 120 files | A jump to the entry point, which returns a code and a message |
| `PROTECT`, `SEXP` arguments and results | every entry point | Plain structs; the `SEXP` code moves to the R binding |
| `NA_REAL`, `ISNAN`, `R_FINITE`, ... | about 800 uses | Macros of the same meaning (`NA_REAL` is one NaN payload, `NA_INTEGER` is `INT_MIN`) |
| `R_CheckUserInterrupt()` | 55 calls, 35 files | A callback the binding sets |
| R's maths library (`pt`, `qt`, `pf`, `lgammafn`, `psignrank`, `pnbinom`, ...) | 24 calls, 14 files | mieco's own functions (done): see "Distributions" |

**What is done in R, and so is not in the library at all:**

| What | Where |
|:-----|:------|
| Formulas and design matrices (`terms`, `model.frame`, `model.matrix`) | 87 files; `R/design.r` (`model_design()`) is the centre |
| Linear algebra (`qr` 51 calls, `solve` 13, `svd` 6, `eigen` 6, `chol`) | 55 files |
| Fits and root-finding (`glm.fit`, `lm.fit`, `optimize`, `uniroot`) | 21 files |
| p-values and quantiles (`pnorm` 29, `pt` 24, `pchisq` 20, `qnorm` 20, `qt` 17, `pf` 13) and `p.adjust` (78) | about 50 files |
| Other of R's statistics (`hclust` 26, `quantile` 21, `cor` 13, `t.test`, `wilcox.test`, `cor.test`) | scattered |
| Plots | about 7,500 lines in the `plot_*.r` files and their kin, and drawing calls in 107 files |
| Arguments: checks, defaults, messages (`stop_input()`), `split`, the schema | every file; `mieco_resolve.r`, `mieco_schema.r`, `schema_specs.r`, `split.r`, `validate.r` |
| Suggested packages (mgcv in `alpha_gam()`, Matrix, slam) | 12 files |


## Design

### Layout

One repository. The R package stays at its root, so that
`pak::pak('cmmr/mieco')` installs it as now; the Python package and the
CLI are built from the same tree, and reach into `src/core/`.

```
DESCRIPTION  NAMESPACE  R/  man/  tests/  inst/  vignettes/   the R package, as now
src/               the R binding: SEXP in, SEXP out, one thin file per
                   family; Makevars and Makevars.win
src/core/          libmieco: no R headers. mieco.h is its public header.
python/mieco/      the Python package (cffi or a C extension, numpy arrays)
python/tests/
cli/               main.c and the readers and writers of tables
pyproject.toml     at the root
CMakeLists.txt     at the root: the core, the CLI and the Python extension
q2/                q2-mieco, the QIIME 2 plugin: Python only, its own pyproject.toml
galaxy/            Galaxy tool XML, .shed.yml and test-data/
conda/             a copy of the bioconda recipe, built in a workflow
```

The last three are described under "Where the field installs and runs
tools". The bioconda recipe itself and the nf-core modules are kept in
those projects' repositories, not here.

- **The core's files are under `src/`, and nowhere else.** `R CMD build`
  packages only what is inside the package's directory, and CRAN wants a
  package that builds from its own tarball: the R package compiles
  `src/core/` itself (as it compiles `src/moxi/` now) and never links a
  `libmieco` installed elsewhere.
  - No symbolic links (Windows) and no git submodules: GitHub's source
    tarballs, which pak downloads, leave submodules out. Vendored code
    stays in the tree, as Zstandard's is.
- **`.Rbuildignore`** gains `^python$`, `^cli$`, `^q2$`, `^galaxy$`,
  `^conda$`, `^pyproject\.toml$` and `^CMakeLists\.txt$`. pak builds a source package from the tree before
  it installs, so these never reach R, as `plans/` doesn't now.

**The three builds, each from a clone or from GitHub directly:**

| | Command | Built by | Needs |
|:--|:--|:--|:--|
| R | `pak::pak('cmmr/mieco')` | `src/Makevars`, `src/Makevars.win` | a C compiler and make (Rtools, Xcode's command line tools, `r-base-dev`): what a source install needs now |
| Python | `pip install git+https://github.com/cmmr/mieco` | scikit-build-core, which runs `CMakeLists.txt` | a C compiler; pip fetches CMake itself |
| CLI | `cmake -B build && cmake --build build && cmake --install build` | `CMakeLists.txt` | a C compiler and CMake |

- **R never needs CMake.** Nothing in `Makevars` calls it, and
  `CMakeLists.txt` is not in the source package.
- **`Makevars` lists the core's objects by name** (`OBJECTS = ...`, in
  both files). R compiles only the `.c` files directly in `src/`, and
  `$(wildcard core/*.c)` is a GNU make extension, which CRAN lets a
  package use only if it declares `SystemRequirements: GNU make`. A
  script under `data-raw/` writes the list.
- **`pyproject.toml` is at the root, not in `python/`.** A source
  distribution holds only what is under the directory of its
  `pyproject.toml`, so one in `python/` could not include `src/core/`.
  It names the package's directory (`python/mieco`), since Python's tools
  would otherwise take `src/` to be it.
- **`CMakeLists.txt` unpacks `src/moxi/zstd.tar.gz`** as `Makevars` does.

**What two build descriptions cost:**

- `Makevars` and `CMakeLists.txt` each name the core's files and flags.
  A workflow builds and tests all three on every push; a check fails if
  a `.c` file under `src/core/` is missing from either list. (The rule
  against fused multiply-adds is a pragma in `mieco.h`, so both get it.)
- **One version number:** `DESCRIPTION`'s. `pyproject.toml` and CMake
  read it from there.
- **Licence files:** R's `LICENSE` is the two lines CRAN asks for;
  `pyproject.toml` points at `LICENSE.md` and `inst/COPYRIGHTS`.

**Releases** are what most users should install, because they can be
binaries: CRAN or r-universe for R (`pak::pak('cmmr/mieco@v0.2.0')` for a
tag from source), wheels built with cibuildwheel on PyPI (whether the
name `mieco` is free there has not been checked), and executables
attached to the GitHub release. The default branch is for developers and
for fixes not yet released.

### The call convention

Every public function takes a context and returns a status:

```c
int mieco_bray_curtis(mieco_ctx *ctx, const mieco_table *counts,
                      const mieco_opts_beta *opts, mieco_dist *out);
```

- **`mieco_ctx`** holds the arena, the error (code, the argument and sample
  at fault, the message: what `mieco_input_error()` carries now), the
  interrupt callback, the thread count and the text-measuring callback
  (see "Plots").
- **Memory:** `mi_alloc(ctx, n)` replaces `R_alloc()` and is freed by
  `mieco_ctx_reset()`. Results are allocated by the caller, or by a
  callback the binding gives (R: `allocVector()`; Python: a numpy array),
  so that nothing is copied on the way out.
- **Errors:** `mi_error(ctx, ...)` does a `longjmp` to a `setjmp` in the
  public function, which returns non-zero. Never from a worker thread
  (R's `error()` can't be called from one either, so the C should
  already keep to this: check it during stage 1). The R binding
  turns the code into the same condition classes as now.
- **No globals** that a second caller would share: `memory.c`'s pointer
  table and the thread pool's state move into the context, or behind a
  lock. Python's callers may be threads.
- **Inputs:** `mieco_table` is what `ecomatrix_t` is without its `SEXP`
  (sparse triplets, sample and feature names as `char **`), `mieco_tree`
  is `ecotree_t`, and metadata is a `mieco_frame` of typed columns
  (double, integer, factor with levels, string). `ecomatrix.c`'s reading
  of dgCMatrix, slam, phyloseq and the rest stays in the R binding.

### Distributions

R's standalone `libRmath` is GPL, and mieco is MIT (see "Licensing" in the
README), so the core has its own (2026-12-25), **used by every binding, R's
included**, so that all give the same numbers. Boost.Math was not needed.

**What they were written from.** No code was ported, so there is nothing
to add to `inst/COPYRIGHTS`; each file's header names its formulas. R's
source, GSL's and the ACM's algorithms were not read; R was run, for test
values.

| File | Functions | From |
|:--|:--|:--|
| `dist_dd.h`, `dist_dd.c` | sums of two doubles, their logarithm and log-gamma | Dekker (1971), Knuth; Tang (1990) for a table of logarithms; Stirling's series (A&S 6.1.41) |
| `dist_normal.c` | `pnorm`, `dnorm`, `plogis`, `qnorm` | one Chebyshev series over the whole tail, as Shepherd and Laframboise (1981), with our own coefficients; Wichura (1988), AS 241, coefficients from the paper |
| `dist_gamma.c` | `pgamma`, `qgamma`, `pchisq`, `qchisq` | A&S 6.5.29 and 6.5.31; for shapes from 60 on, Gauss-Legendre quadrature of the integral in log(x) |
| `dist_beta.c` | `pbeta`, `qbeta`, `pt`, `qt`, `pf`, `qf`, `df` | A&S 26.5.4; Didonato and Morris's (1992) continued fraction, from the paper; the same quadrature, in the log odds |
| `dist_discrete.c` | `pnbinom`, `qnbinom`, `_mu`, `psignrank` | A&S 26.5.26 and 26.4.21; Wilcoxon's recursion |
| `special_gamma.c` | `lgammafn`, `digamma`, `trigamma`, `choose`, `lchoose` | A&S 6.1.17, 6.1.33, 6.3.18, 6.4.12 |
| `dist_tables.c` | the constants | `data-raw/dist_tables.py`, with mpmath |

**Why two doubles:** a p-value of 1e-300 is exp(-690), and a double holds
690 to 1e-13 only. The exponent of every density is a sum of two doubles,
so a tail keeps its digits however far out it is. No `long double`; no
fused multiply-adds.

**Accuracy**, against exact values in ball arithmetic (python-flint:
`data-raw/expected/core_math.py`, and about 20,000 random arguments during
the work): tails, densities and quantiles are within 25 units in the last
place (6e-15), and within 1 on average, for shapes and degrees of freedom
from 1e-8 to 1e6 (13 units at 1e15), and probabilities to 1e-290, plain or
as logarithms. The largest errors are where a shape is below 2 and the
other end's mean is near 1.5 (the continued fraction's slowest corner).
`digamma()` and `lgamma()` of negative arguments lose digits next to their
zeros there, as R's do.

**Against R 4.3.3** (4.5.2 is the same in all of this). Where they differ
by more than a few units, every case checked was R's error:

| Function | Largest difference | Where |
|:--|:--|:--|
| `pnorm`, `dnorm`, `plogis`, `psignrank`, `trigamma` (x > 0), `lchoose` | 1e-14 | |
| `lgamma`, `digamma`, `trigamma` | 3e-12, 3e-11, 5e-10 | next to a zero or a pole, among 200,000 arguments; `digamma` below 0, 5e-9; elsewhere 1e-14 |
| `choose` | 2e-13 | k from 30 on |
| `pgamma`, `pchisq`, `pt`, `pf`, `pbeta`, `pnbinom`, shapes to 100 | 2e-13 | probabilities near 1e-250; 2e-14 near 1e-50 |
| the same, shapes to 10,000 | 1e-12 | the same; `pt` with 1e4 to 1e12 df, 1.3e-13 |
| `pbeta`, `pf` below about 1e-250 | **all digits** | `pf(84.3884, 50.2726, 814.823, lower.tail = FALSE)` is 3.007e-286; R says 4.575e-286, and 0 for others |
| `df` | 2e-12 | shapes to 10,000; 7e-12 for logarithms near 0 |
| `qnorm`, `qnbinom` | 1e-14, none | |
| `qgamma`, `qchisq` | 3e-9 | upper tails near 1e-14 with a small shape; else 2e-13 |
| `qbeta`, `qt`, `qf` | **all digits** | `qt()` with fewer than 2 df below about 1e-15, `qf()` and `qbeta()` with a shape below 1 or a tiny p: `qt(1.94407e-247, 1.00527)` is -8.39e244, R's -9.85e244. With shapes above 1 and p from 0.01 to 0.99, 1e-11 |

Special values are R's (test-core_math.r has 12 values of every argument,
in every combination), but for a few where R's answer isn't the limit: a
gamma of infinite shape (R: NaN for some x), `df(Inf, ...)` with few df
(NaN), `qt(0.5, ...)` for some df (3e-16).

**Tested** at 2e-14 against the exact values (and R's, where those are
within 1e-14 of them) in `src/core/tests/test_core.c`, on every platform
without R, and in the validation tier; against R at 1e-12 in the build
tier, and in the validation tier at 1e-12 (shapes to 100) and 5e-12 (to
10,000) for probabilities above 1e-200.

**Speed:** 2 to 5 times R's time per call (`pt()` 0.5 microseconds, R's
0.13; `qt()` 2 to 2.7, R's 0.3 to 0.5). `dirmult_ttest()` on 1,000 features
takes a tenth more; `edger_exact()` 0.35 s for 0.23. `pt()` and `qt()` can
now be called from worker threads, which `dirmult.c` and `dirmult_lm.c`
don't do yet.

### Formulas

Only the CLI has no formula system of its own, but if R and Python each
build the design matrix their own way, they disagree on level order,
contrasts, aliased columns and names ("`` `Body Site`gb ``" against
formulaic's `Body Site[T.gb]`). So the core parses formulas itself:

- the grammar mieco's functions accept and no more: `+`, `-`, `:`, `*`,
  `^`, `/`, `-1`, `I()`, `Condition()`, backticked names, and random
  terms (`(1 | subject)`, as `alpha_lm()` takes);
- treatment contrasts in the level order given, with R's rule for when a
  factor is coded in full;
- term labels and coefficient names exactly as R writes them, which
  `label_name()` and `name_code()` (`R/names.r`) depend on.

Test it against `model.matrix()` on every formula in the test suite and
on `test-nonsyntactic_names.r`'s sweep. Functions inside a formula
(`log(x)`, `poly()`, `ns()`) are R expressions and cannot be supported
outside R: decide whether the R binding keeps them (and so differs) or
whether they become an input error that says to transform the column
first. `alpha_gam()` stays in R, on mgcv.

### Plots

The core lays the figure out and returns a **display list**; each binding
replays it with its own graphics. Not SVG or PostScript as the
interchange: a binding would need a parser for it, and it fixes the size
and fonts when it is made.

```c
typedef struct {
  int    kind;      // MI_POLYLINE, MI_POLYGON, MI_RECT, MI_SEGMENTS,
                    // MI_POINTS, MI_TEXT, MI_AXIS, MI_PANEL, MI_CLIP
  int    n;         // coordinates
  double *x, *y;    // in the panel's data coordinates
  mieco_style style;// stroke, fill, width, dash, shape, size, alpha
  const char *text; // MI_TEXT, MI_AXIS: label; anchor and angle in style
} mieco_mark;
```

- **Replay:** the R binding maps marks to `graphics::polygon()`,
  `segments()`, `text()`, `axis()`; Python to matplotlib's `Axes`
  methods. A few hundred lines each.
- **SVG from the core too.** A writer of the display list as SVG gives
  the CLI its figures, and every binding a figure that is the same on
  every platform.
- **Text size** is what the core cannot know: `strwidth()`,
  `strheight()` and `grconvertX/Y()` are used in 22 files, to size
  margins and keep labels apart. Two sources, behind one callback in the
  context:
  1. the binding measures (R: `strwidth()`; Python: matplotlib's
     renderer), for the native replay;
  2. width tables for one sans-serif font, compiled in, for the SVG
     writer and for tests, which then don't depend on a device.
- **Already in C:** `plot_tree.c`, `euler.c`, `ternary_plot.c`,
  `composition_barplot.c`. The rest of the layout is in R.
- **To decompose:** `boxplot()`, `barplot()`, `hist()`, `dotchart()`,
  `image()`, `contour()` and `legend()` (about 100 calls) compute what
  they draw. Each becomes marks built in C.
- **What users lose:** a figure is drawn shapes, not something `par()`
  restyles afterwards. The table behind each plot (`plot_tables.r`) is
  returned beside the display list, for those who draw their own.

### Arguments, defaults and messages

`schema_specs.r` already describes each function's arguments as data.
Make that the single source: generate from it the C option structs and
their checks, the Python signatures and docstrings, and the CLI's flags
and `--help`. Messages are then worded once, in the core. Until that
exists, each binding would repeat the checks of 219 R files, which is
the duplication this plan is meant to avoid.

### The CLI

`mieco <function> --counts table.moxi --tree tree.nwk --data meta.tsv
--formula "~ `Body Site`" --out result.tsv --plot figure.svg`.
[cli.md](cli.md) is the contract; where this section differs, it wins.

- Reads moxi and Newick with the C that exists (`moxi_lib.c`,
  `read_tree.c`); TSV tables and metadata need a reader, with rules for
  column types that are written down (what is a factor, what is missing).
  BIOM (HDF5) would be a dependency: leave it to moxi's converters.
- Writes TSV, and JSON for results with attributes.

### Where the field installs and runs tools

Decided against more language bindings for now (2026-12-24): R and Python
are what nearly all microbiome analysis is written in, and the CLI serves
the rest. These three reach more users than another language would, and
each is a thin layer over the Python package or the CLI. A binding for
another language (WebAssembly and Julia are the plausible ones) is left to
later, and costs little then if the public API stays plain C with memory
the caller owns.

**1. Bioconda** (first: the other two install mieco from it).

- The recipe is not in this repository: it is a `meta.yaml` in
  `bioconda/bioconda-recipes`, which names a release's source tarball and
  its checksum. One recipe can build both the CLI and the Python package
  from that tarball, with the same `CMakeLists.txt`.
- A copy is kept in `conda/` and built in a workflow, so that a release
  is known to build before the pull request to bioconda is opened.
- R packages reach conda through conda-forge, from CRAN, as `r-mieco`.
  The names of the other two are an open decision (below).
- Bioconda builds for Linux and macOS, not Windows.
- Each bioconda package gets a container (BioContainers) without further
  work, which is what Galaxy and nf-core run.

**2. A QIIME 2 plugin** (`q2-mieco`), in `q2/`.

- A second Python distribution, of Python only, with its own
  `pyproject.toml`: it depends on `mieco` and on QIIME 2, which is
  installed from conda and not from PyPI, so the main package must not
  depend on it. It has no C, so it can be in a subdirectory
  (`pip install "git+https://github.com/cmmr/mieco#subdirectory=q2"`).
- It registers each function as a QIIME 2 method or visualizer, and
  converts between QIIME 2's types and the binding's:
  `FeatureTable[Frequency]` (a `biom.Table`, sparse) to a `mieco_table`
  without making it dense, `Phylogeny[Rooted]`, `DistanceMatrix`,
  `PCoAResults`, `SampleData[AlphaDiversity]`, and `Metadata` to a
  `mieco_frame`.
- A visualization is a directory with an `index.html`: the core's SVG and
  the table behind the plot go in it. No matplotlib needed.
- Tests need a QIIME 2 environment, so they run in their own workflow,
  against the QIIME 2 release current then.
- Several of mieco's methods were ported from QIIME 2 plugins
  (q2-longitudinal, q2-sample-classifier, q2-diversity, q2-feature-table).
  Say in each action's description which it follows, so users of both
  know they are the same method.

**3. Galaxy tools and nf-core modules**, over the CLI.

- **Galaxy:** one tool XML per function or family in `galaxy/`, with
  `.shed.yml` and small inputs in `galaxy/test-data/`; checked and
  published to the Tool Shed with planemo. Each names the bioconda
  package as its requirement.
- **nf-core:** modules are in `nf-core/modules`, not here: one per
  subcommand, each with a `meta.yml` and nf-test tests, running the
  bioconda package's container.
- **What they ask of the CLI:**
  - `mieco --version`, and every subcommand's exit status non-zero on an
    error, with the message on stderr;
  - nothing interactive, and outputs only where the flags say;
  - `--cpus`, which both set from what the job was given;
  - tables as TSV or BIOM, since that is what these users have: moxi is
    not a Galaxy datatype. This weighs against leaving BIOM to moxi's
    converters ("The CLI").

**All three from the schema.** A QIIME 2 action's parameters, a Galaxy
tool's `<inputs>` and help, and a module's `meta.yml` are the arguments,
their types, defaults and descriptions over again. Generate them from
`schema_specs.r`, as the CLI's flags are ("Arguments, defaults and
messages"); written by hand, they are three more copies to keep in step
with 386 functions.


## Stages

Each stage leaves the R package passing all three test tiers, with
results unchanged unless the stage says otherwise.

1. **Shims, in place.** `mi_alloc()`, `mi_error()`, `mi_interrupt()` and
   the NA macros, defined in terms of R's for now; a pass over `src/`
   that replaces the calls. Split each file into its kernel (no `SEXP`)
   and its glue. No result changes. *Worth doing even if nothing follows:
   kernels can then be tested and fuzzed without R.*
2. **A pilot that stands alone.** Alpha and beta diversity, UniFrac,
   `rarefy()`, `pcoa()` and `permanova()` with a grouping only: the code
   that came from ecodive, with the least R around it. Build
   `src/core/` without R's headers; a Python binding and a CLI for these
   functions; their tests read `data-raw/expected/`. This settles the
   context, the structs, the build and the wheel.
3. **Distributions and linear algebra.** The functions under
   "Distributions", and QR, Cholesky, symmetric eigen and SVD in C (dense,
   small: design matrices, not tables). Then move the R that uses them,
   one function at a time, each with its results compared before and
   after. *Results may change in the last digits here; NEWS says where.*
4. **Formulas and metadata** in the core, then the tests and models that
   take a formula.
5. **Arguments from the schema:** the generated structs, checks,
   signatures and flags.
6. **Plots:** the display list, the R replay first (figures compared
   with the present ones), then SVG, then matplotlib.
7. **Method by method**, in TODO.md's manner. The differential-abundance
   ports (`deseq2()`, `maaslin3()`, `linda()`, `coda_lasso()`,
   `conqur()`) lean most on R's `glm.fit()` and `uniroot()` and come
   last. A method is offered in Python and the CLI only when all of it
   is in the core.
8. **Bioconda, then the QIIME 2 plugin, Galaxy tools and nf-core
   modules.** Bioconda can follow stage 2, with the pilot's functions;
   the generated wrappers need stage 5. Each covers only the functions
   that are whole in the core.

What can stay R-only without harm: `alpha_gam()` (mgcv), conversion from
and to phyloseq and its like, and anything a stage has not reached.


## Tests

- **One set of expected values, three callers.** Move the comparisons
  that don't depend on R objects into a form each binding can run: a
  call (function, inputs, options) and its expected output, as files.
  The R tests stay as they are.
- **Bit-identical across bindings** on one platform, for any `cpus`:
  the same core, so anything else is a bug in a binding.
- **Before-and-after fixtures** for every function whose arithmetic
  moves from R to C (stages 3 and 4), kept until the release after.
- **Sanitizers and valgrind on the core alone**, without R's allocator
  in the way; `rchk` covers only the binding afterwards.


## Risks and open decisions

For the owner; none is settled.

- *(Settled 2026-12-25)* **The last digit of a p-value may change:** every
  binding uses the core's distribution functions.
- **Function calls inside formulas:** an error everywhere, or kept in R
  alone?
- **Python's reason to exist.** Many methods were ported *from* Python
  (scikit-bio, scikit-learn, gemelli, q2-longitudinal). There the
  binding offers speed, memory and one interface, not new methods.
- **Names in Python:** the R names as they are (`beta_div()`), and
  results as numpy arrays and pandas data frames with the same
  attributes?
- **Names outside R.** `mieco` on PyPI and on bioconda has not been
  checked. On conda, one name for the CLI and the Python package
  together, or two?
- **The QIIME 2 plugin here or in its own repository?** Here, its tests
  run against every change to the binding. On its own, as `q2-*` plugins
  usually are, it can follow QIIME 2's releases without a mieco release.
  This plan puts it in `q2/` until that becomes a burden.
- **BIOM in the CLI:** HDF5 is a dependency the core must not have.
  Read it in the CLI alone (linked only there), or convert before
  mieco, in each wrapper?
- **Size.** Stages 1 and 2 touch every C file but change little in each.
  Stages 3 to 7 rewrite a large part of 61,000 lines of R in C, under the
  rule that results match the references to 1e-10. During that time new
  methods (TODO.md) compete for the same effort, and every method added
  in R first is one more to move.
- **CRAN:** the tarball grows little (the core is the present `src/`),
  but `src/core/` must build with R's flags on every CRAN platform, so
  the core stays C99 with pthreads optional, as now.


## Progress

- 2026-12-24: plan, review and go-ahead.
- 2026-12-24: **the core's runtime** (`src/core/mieco_core.h`,
  `runtime.c`): the hooks, the guarded entry point and the call lock;
  R's hooks in `src/r_hooks.c`. The thread pool and `memory.c` are the
  core's. Moved whole: `pcg_basic`, `knn`, `lanczos`, `gower`,
  `null_models`, `edger_glm`, `nb_glm`, `rank_tests`, `norm_css`,
  `rng_binomial`, and the headers `fixed_math.h`, `special.h`,
  `group_kernel.h`. Split: `rng_dist`, `parallel`. 14 of 157 files.
  `CMakeLists.txt` builds the core without R and runs
  `src/core/tests/test_core.c`; `.github/workflows/core.yaml` does so on
  Linux, macOS and Windows (MinGW-w64), under the sanitizers, and checks
  that nothing of R's is in `src/core/`. Run here: gcc on x86-64 Linux,
  with the address, undefined-behaviour and thread sanitizers. The
  workflow itself has not run yet.
- 2026-12-24: `ecomatrix_t` without R (its `sample_names` is the
  binding's handle); `permute.c` and `ecomatrix.c` split
  (`perm_source_set()`); R's maths library and `Rprintf()` through hooks
  (`mi_math_t`, `mi_printf()`), so that files which call them can move
  with no digit changed.
- 2026-12-24: **`inst/schema/schema.json`** (981 KB; 156 KB compressed),
  written by `data-raw/schema_json.r` and checked by
  `tests/full/build/test-schema_json.r`: all 386 exports, 1,645 distinct
  arguments, 13 registries and the references they cite.
  [fn_schema.md](fn_schema.md), "schema.json", has the layout and what in
  it is R's alone. Any change to an argument, a default, a help sentence
  or the version now needs `Rscript data-raw/schema_json.r` on an
  installed build. Two gaps it found for readers outside R: a function
  has no title or description in the schema, and how a wrapper applies
  its method's rules is only in `R/mieco_resolve.r`.
- 2026-12-24: **36 files split** (tests, models and networks: `lowess`
  to `spiec_easi`), each with its own `src/core/<name>.h`; 52 `.c` files
  in the core. Every `.Call` result the build tier makes was hashed
  before and after: identical. What did not fit the rules:
  - `secom`: `R_rsort()` stays in the glue, which has the loop over
    features around it;
  - `proportionality`: one check stays in the glue (`errorcall()`), so
    another binding must make it itself;
  - `wilcox_dist`, `anosim`: the glue still releases scratch with
    `vmaxget()` / `vmaxset()`, which the core has no like of;
  - `random_forest`: `rf_grow()` returns `malloc()`ed trees that the
    glue copies and frees.
  Not yet linkable without R, for want of `normalize()`, `qp_solve()`
  (ancombc.c) and `ysrc_column()` (da_tests.c), which other splits bring.
- 2026-12-24: **the other three families split** (diversity, tables and
  trees; ordination; differential abundance, batch and assembly): 142
  `.c` files in the core, and the build tier passes on all of it
  together. Each family's `.Call` results were hashed before and after:
  identical. `mi_df()`, `mi_plogis()`, `mi_mark()` and `mi_release()`
  (R's `vmaxget()` / `vmaxset()`) are hooks now.
  - **Still whole in `src/`:** `dca.c`, `rademu.c` (they release scratch:
    `mi_mark()` now serves), `ebayes.c` (`df()`), `metagenomeseq.c`
    (`plogis()`), `splsda.c` and `diablo.c` (`rPsort()`, of which only
    the k-th value is read), `assembly.c` (`R_isort()` of distinct
    integers).
  - **Checks left in glue** that another binding must make itself:
    `proportionality` and `ancom` (`errorcall()`); `ancombc_fit()`
    returns its message for the glue to raise. `dirmult_lm`'s kernel
    calls back to R for its p-value adjustment through a function
    pointer.
  - **Step-wise kernels:** `phate`, `nmds` (R's `R_qsort()` between two
    calls), `read_tree`, `species_accumulation`, `phylo_structure`.
  - **Samples' names in errors:** `sf_compute()` asks the binding
    (`sf_set_sample_name()`, `size_factors.h`).
  - **Bugs seen in passing, as they were before, not fixed here:**
    `dca()` reuses buffers that `vmaxset()` has released (`cca.c`'s
    `grow_buffers()`), so a garbage collection at the wrong moment
    changes its results; `int` products overflow in `unifrac.c`,
    `beta_div.c` and `rarefy.c` on very large tables;
    `tests/full/validation/test-feast.r` line 183 fails on main as it
    was; `metagenomeseq.c` line 1277 allocates long doubles without
    `alloc_ldouble()`.
- 2026-12-24: **the command line, on R** ([cli.md](cli.md)):
  `mieco_cli()` and the launcher `exec/mieco`; 366 of 387 exports are
  commands, with flags from the schema, result files in JSON that keep
  `.mieco` and every bit of a double, and a call record that
  `mieco run` repeats. Its nine open decisions are at the end of cli.md.
  Found for atima: `mieco_check()` drops the names of a list where a
  vector is also allowed (`alpha_lm()`'s `at = list(age = 30)`).
- 2026-12-24: **R CMD check's "compiled code"** warned of `abort`,
  `stderr` and `stdout` once `runtime.c` was in the package (seen on
  GitHub, in run 113). The core's own hooks and guarded entry point are
  now `src/core/standalone.c`, which R's binding does not compile
  (`data-raw/makevars_objects.r`). `core.yaml` has passed on Linux
  (x86-64 and Arm), macOS, Windows (MinGW-w64) and under the sanitizers.
  The source tarball is 4.7 MB, of CRAN's 5.
- 2026-12-24: **stage 1's split is complete.** The last seven files are
  split; only `conditions`, `get`, `init`, `r_hooks` and `moxi_*` are R's
  alone. 151 `.c` files in the core, which now links by itself
  (`mieco_core_links` in `CMakeLists.txt` fails on an undefined symbol).
  - `select_kth()` (`src/core/select.c`, written anew) replaces
    `rPsort()` in `splsda`; `qsort()` replaces `R_isort()` in `assembly`.
  - **`dca()` fixed** (its own commit, NEWS, `test-dca.r`): cca's scratch
    is reserved before dca's first mark (`cca_reserve()`), so a garbage
    collection no longer changes its results.
  - `wilcox_dist` is one kernel call; `phate` two.
  - **For stage "Distributions":** `metagenomeseq` calls `mi_plogis()`
    from worker threads. Outside R the stub would raise an error there,
    which no thread may: write `plogis()` first, or check before the
    threads start.
  - **For `mieco_call()`:** a binding must itself make the length and
    argument checks that stayed in the glue of `assembly`, `diablo`,
    `splsda` and `rademu`, and call `assembly_whole()` and
    `spls_new_table()`.
- 2026-12-25: **three regressions that only other platforms showed,**
  found in GitHub's runs and fixed:
  - **Windows, wrong results in `metagenomeseq()`** since its split.
    `to_core.sh` wrote C's `isnan()` for R's `ISNAN()`, which is 1 or 0;
    MinGW's is some other value than 1, and that kernel keeps the answer
    as a flag and counts them. The core now has `mi_isnan()` and
    `mi_isfinite()` (1 or 0), used in every kernel. No test on Linux or
    macOS could see it, and valgrind had nothing to say.
  - **macOS with R-devel's clang, no build:** R's `NORET` is now C23's
    `[[noreturn]]`, which is not part of a function's type, so R's error
    hooks didn't fit the hooks' type. They are `MI_NORET`.
  - **Windows, one test of the command line:** the test wrote its file
    as text, so a line with a stray `\r` ended with two.
  **So: a split is not checked until R CMD check has run on Windows.**
  The Python workflow's first run passed everywhere, Windows wheel
  (MinGW-w64 UCRT) included.
- 2026-12-25: R CMD check on GitHub after those fixes: Windows with R
  release, devel and oldrel passes, which confirms `mi_isnan()`. Four
  more, each on one kind of machine, fixed:
  - **R 3.6:** a data frame through the native binding came back with
    row names `c(NA, n)`, not `c(NA, -n)` (`src/mieco_call.c`). Checked
    here with R 3.6.3.
  - **Windows with R before 4.2:** numbers in the core's messages read
    `1e+030` (the old runtime's printf, where R's `error()` wrote them
    itself). The core uses MinGW's C99 printf
    (`__USE_MINGW_ANSI_STDIO`).
  - **Windows Server 2022:** a test named its file `nul.tsv`, which is
    the null device there.
  - **macOS with R-devel:** no cairo, so no svg or png; the command
    line's tests draw a pdf then.
  None could be run here but the first; the next R CMD check will say.
- 2026-12-25: **the core's own distribution functions, p.adjust() and
  sort**, used by R too ("Distributions", and parts 1 and 2 of "What the
  core still takes from R"). `brillouin()` is in every binding. Of the 372
  probe results of `test-regression.r`, 6 changed at all:
  `edger_exact()`'s p-values by up to 5e-12, and `brillouin()`, `dmm()`,
  `dirmult_ttest()` and `dirmult_lm()` in the last bit or two. On
  simulated tables (12 to 200 samples, mean counts of 3 to 3,000):
  `ancom()`, `combat_seq()`, `dmm()` (its starts and types), `edger_lrt()`,
  the limma ports and `metagenomeseq_zig()` the same bits; `dirmult_ttest()`,
  `metagenomeseq()` and `edger()` within 5e-12. **`edger_exact()` can move
  more**: edgeR finds its common dispersion with an optimizer that stops
  at 1e-6, on pseudo-counts made with `qgamma()`, so differences of 1e-13
  in those moved the dispersion by 1e-9, and p-values near 1e-50 by up to
  8e-8 of themselves (200 samples of 3,000 counts per feature). The core's
  test passes on x86-64 (gcc, clang, the sanitizers), on aarch64 under
  QEMU and as a MinGW-w64 program under Wine, with the same largest error
  on each. (Wine and QEMU both install with `apt`, so a split can be tried
  on both before GitHub does: run Wine with `env -i`.)
- 2026-12-25: the next runs on GitHub confirmed R 3.6 on Linux and
  Windows Server 2022, and showed three more:
  - **macOS:** `r_not_native()` was `NORET` as the two before it were.
  - **Windows with R 3.6:** `__USE_MINGW_ANSI_STDIO` changes nothing
    there: MinGW's own printf writes three digits too where the old
    runtime does. The core's messages go through `mi_vsnprintf()`,
    which takes the zero out on MinGW. Its rule was tried here on text;
    no machine here writes such exponents.
  - **Python on macOS and Windows:** `mountford()` differs from the
    fixtures in the last bit (the C library's `exp()` and `log()`).
    The parity tests ask for the same bytes on x86-64 Linux, where the
    fixtures were written, and for 1e-12 of each number elsewhere.
  **A rule for what follows:** whatever a kernel writes as text, and
  whatever it computes with `exp()`, `log()` or `pow()` in an iteration,
  is not the same on every machine until GitHub has said so.
- 2026-12-25: **the owner's word: every function the core needs, ported
  where the licence allows and written clean-room where not.** Six
  workers; merged so far:
  - **Formulas, team A of two** ([formula_spec.md](formula_spec.md)):
    R's formulas, model frames and design matrices specified from
    documentation and outputs alone, with 2,022 vectors. Team B writes
    the C from that document only.
  - **Clustering** ([core_hclust.md](core_hclust.md)): a modified port
    of fastcluster (BSD-2). `stats::hclust()`'s tree to the bit on
    x86-64 (804,112 random trees), in half its time. `clust` is native
    in every binding, and R's `dist_clust()` takes it. On Arm, R's own
    `hclust()` rounds otherwise: tied samples may come in another order
    than before there.
  - **Statistics** ([core_stats.md](core_stats.md)): sums, means,
    variances, medians, quantiles, ranks, orders, correlations and the
    classical tests, clean-room. **The core adds as R does on x86, on
    every platform** (`ext80.h` does the 64-bit arithmetic in integers
    where the processor can't): the worker's recommendation, built, and
    the owner's to confirm. Six R functions take them with no bit
    changed. Its survey: mieco's R code never calls `wilcox.test()`,
    `cor.test()`, `kruskal.test()` or `fisher.test()`; it makes p-values
    in R from its kernels' statistics.
  - **Platforms:** `mi_isnan()` and `mi_isfinite()` read the bits (the
    toolchain of R 3.6 on Windows called finite distances not finite).
    A guarded call sets the x87 to 64 bits and puts it back
    (`standalone.c`): python.exe on Windows starts with 53, so the
    kernels that add in long doubles would differ from R there.
  Still out: tree metrics and dispatch, linear algebra and fits, and
  the formulas' team B.
- 2026-12-25: **tree metrics and dispatch, and linear algebra, merged.**
  - All 32 alpha and 59 beta metrics, `alpha_div()` and `beta_div()`
    are native ([core_call.md](core_call.md)): `philr_tree()`,
    `dist_vector()` and `match_metric()` ported from mieco's own R, and
    `isSymmetric()` written from its documented behaviour.
  - **Linear algebra, fits and searches**
    ([core_linalg.md](core_linalg.md)): `qr()` and all that is made of
    it, `lm.fit()`, `chol()`, `chol2inv()`, `backsolve()`, `solve()`,
    eigenvalues, `glm.fit()` (logistic; Gamma with the identity link),
    `uniroot()`, `optimize()`: R's bits on the reference BLAS, in 20,000
    designs and 25,000 GLMs. LINPACK (public domain) and LAPACK 3.12.0
    (BSD-3) ported; R's column rule in `qr()` from `?qr` and outputs;
    `glm.fit()` and Brent's two methods written anew. `eigen()` with
    vectors and `svd()` are the core's own, to 1e-13 and a sign rule.
    Nine R files take them, 7,766 calls the same. **The core's own
    arithmetic is the definition**: R on OpenBLAS, MKL or Accelerate
    differs from it in the last digits.
  - On the merged tree: the build tier, 57,628 results; Python, 637;
    the core's test, also under the sanitizers.
  - **Open, for the owner** (each plan file has its list): the unswitched
    functions that would move by about 1e-14 (`ancombc`, `procrustes`,
    `phate`, `coinertia`, the F-tests of `alpha_tests.r`, the p-values of
    the Wilcoxon and t helpers); one QR in the core (`feature_lm.c`'s
    own adds in long doubles); `da_tests.c`'s own variance and quantile;
    `power.r` needs the noncentral t and F.
  Still out: the formulas' team B.
- 2026-12-25: **formulas, team B** ([core_formula.md](core_formula.md)):
  the parser, terms, model frame and design matrix in the core
  (`src/core/formula*.c`), written from the specification alone. All
  1,644 vectors of R's behaviour pass, bit for bit but polynomial
  contrasts (1e-15: computed as defined, not as R does); 372 of the 378
  of mieco's own layer, and the other 6 are errors that R words itself
  and the core words as the specification proposes. 220,000 random
  formulas under the sanitizers. **No R function takes it yet:** it waits
  for the owner on the ten questions of the specification's section 11
  (function calls in a formula, the order of text levels, contrasts for
  ordered factors, `offset()`). It left 14 questions for the
  specification, row matching and rank checks to do.
  With this, all six workers are merged: the build tier, 57,681 results;
  184 `.c` files in the core.
- 2026-12-25: **the owner's decisions** (asked and answered in the
  conversation):
  1. **The core computes in doubles only: no `long double` anywhere.**
     The same arithmetic on every platform matters more than R's last
     digits ("fine if the results are slightly different from what R
     would calculate"). This replaces the statistics worker's rule of
     x86's 80-bit sums, and `ext80.h` with it.
  2. **Long sums (sum, mean, variance) are compensated** (Neumaier's,
     in doubles): the same on every platform, and at least as accurate
     as R's extended sums.
  3. **A formula may call the functions that the core defines and
     runs** (amended the same day; first answered "an error everywhere"):
     "so that formulas can be used identically through any language
     binding - R, Python, or cli". R does not evaluate them: the core
     does, for every binding, with R's column names. A call to a
     function the core hasn't is an input error everywhere, R included.
     The set starts from what mieco's own formulas use: `log()` and its
     kin, arithmetic in `I()`, `scale()`, `poly()`; splines when they can
     be held to R's.
  4. **One rule for factors, before release:** a text column's levels
     are sorted by code point everywhere (no locale), and ordered
     factors get treatment contrasts everywhere.
  5. **Wilcoxon tests:** R 4.6 changed `wilcox.test()`; the core's are
     those of R up to 4.5. To be investigated before a decision: what
     changed, and which is the more accurate.
  The other questions of formula_spec.md's section 11 follow its
  recommendations (`offset()` an input error; `options(contrasts =)`
  not read), the owner not having said otherwise.
- 2026-12-25: GCC 4.9 (R 3.6 on Windows) folded `MI_NA_REAL` into a NaN
  without NA's low word: `mi_na_real()` now reads the bits through a
  volatile. R 4.6's own `pwilcox()` gives chances below 0 for some
  arguments (the core's are right: 41/66 for `pwilcox(11, 2, 10)`).
- 2026-12-25: **Wilcoxon, investigated**
  ([core_wilcoxon.md](core_wilcoxon.md)); nothing changed. R 4.6.0 made
  p-values exact with ties below 50 values and ranks zeros (Pratt): an
  improvement, which mieco's own R code already follows from its own
  counts, so its results are the same on every R from 3.6.3 to devel.
  R 4.6.x also has bugs (`pwilcox()` in one vectorised call; the upper
  tail of the normal approximation), fixed in R-devel. R-devel (4.7.0)
  lets values tie at 7 digits. The core has both exact rules
  (`MI_EXACT_UNTIED`, `MI_EXACT_ANY`). **For the owner:** keep fixed
  definitions in R 4.6's form (recommended); let paired differences tie
  when only rounding separates them (8 eps); rank zeros at 50 pairs and
  more too.
- 2026-12-25: the owner on Wilcoxon: fixed definitions in R 4.6's form;
  paired differences tie when only rounding separates them; zeros ranked
  at every size ([core_wilcoxon.md](core_wilcoxon.md), "Decided"). To be
  built after the doubles-only change.
- 2026-12-25: **the glue files are `src/r_<name>.c`** (136 renamed, at
  the owner's word); the kernel keeps `src/core/<name>.c`. Paths in
  `inst/COPYRIGHTS` and in comments follow.
- 2026-12-25: **doubles only** ([core_doubles.md](core_doubles.md)): no
  `long double` under `src/`; long sums are `mi_sum_t` (`src/core/sum.h`,
  Neumaier's), about 300 of them; `ext80.h` is gone. A workflow step and
  `test-core_doubles.r` keep it so. No fixture needed making again; no
  comparison with a reference got worse (validation tier: the one old
  failure, `test-feast.r` line 183). What moved most was not the sums:
  `deseq2()` and random slopes took or refused a Newton step by rounding
  near the maximum, and were right to about 1e-7 only; the whole step is
  taken there now (its own commit and NEWS entry: dispersions move by up
  to 7e-7, p-values by 4e-6).
- 2026-12-25: **R's functions take their formulas from the core**
  ([core_formula.md](core_formula.md), "In use"): every function with a
  `formula`, but `alpha_gam()`, which is mgcv's. A formula may call
  `log()` and its kin, `I()`, `scale()`, `poly()`, `ns()`, `bs()`,
  `cbind()` and `factor()`, which the core runs (`formula_functions.c`,
  clean-room: within 1e-12 of R's, `poly()` above degree 5 excepted,
  where R's own is wrong); anything else is an input error. Text levels
  by code point; treatment contrasts for ordered factors (`stage.L` is
  `stagemid` now); `offset()` an error. Six fixtures made again with
  vegan asked for treatment contrasts. **To confirm with the owner:**
  `log(0)`, `1/0` or `log(-1)` in a formula is now an error that names
  the call.
  On the two together: the build tier, 58,124 results; Python, 637.
- 2026-12-25: three more from GitHub's runs:
  - **Windows with R 3.6, at last:** the old C runtime's `sqrt()` gives
    its own NaN for a NaN, so the NA of a pair not asked for became NaN
    in the three native distances that take a root at the end
    (`hellinger`, `jensen`, `matusita`); R's `sqrt()` keeps it.
    `square_root()` leaves a missing value alone. (The NA constant and
    `isfinite()` were not it, but are the safer for having been
    changed.) **A rule:** no C library function is given a missing
    value whose kind must survive.
  - `exit_file()` in a test must be called bare: `tinytest::exit_file()`
    does not leave the file, so the formulas' vectors were still compared
    on Windows and with R-devel.
  - R 4.6's `pwilcox()` is wrong only where one call has several sizes,
    which a call of one size could not show: the comparison with it is
    left out for 4.6.x by its version.
- 2026-12-25: **Wilcoxon's tests, once, in the core**
  ([core_wilcoxon.md](core_wilcoxon.md), "As built"):
  `mi_ranksum_test()`, `mi_signrank_test()`; `da_wilcoxon()`,
  `alpha_wilcoxon()`, `alpha_power()`, the stratified test and `lefse()`
  take them. Paired differences tie within 8 eps of the largest value
  (percentages now give the counts' p-values); zeros are ranked at every
  size. Held to exact arithmetic (43 cases in `test_core.c`) and to
  stored results of R 4.5.3 and R-devel, on R 4.3 to devel, with no
  tolerance of `Inf` left. The build tier, 58,643 results; Python, 637.
  **For the owner:** with 50 pairs or more and few differences that are
  not zero, the normal approximation with zeros ranked gives p-values
  too small (4 of 60: 0.046, exactly 0.125): count exactly whenever
  fewer than 50 differences are not zero? And two groups whose every
  value is equal, 50 and more a side, give `NaN` where fewer give 1.
- 2026-12-25: **the owner's three answers** ([core_wilcoxon.md](core_wilcoxon.md),
  the last "Decided"): the signed rank test's p-value is exact whenever
  fewer than 50 differences are not 0, however many the pairs; two samples
  of one value have p = 1 at any size; a formula's `log(0)` stays an
  error. The build tier, 58,653 results; Python, 637.
- 2026-12-25: **the last four callers of `hclust()`** take the core's
  ([core_hclust.md](core_hclust.md), "The last four"): no result changed on
  x86-64 (750 results and 200 heatmaps compared). The core also cuts a
  tree, gives cophenetic distances and reorders leaves (`hclust_cut.c`,
  clean room, R's to the bit): nothing in `R/` uses them yet; they are
  there for the bindings. The build tier, 58,709 results.
- 2026-12-25: **the crash on macOS with R 4.5** was not `jsonlite`: the
  address of the fault read as text of `libXrender.1.dylib`. `cli_cairo()`
  tried a cairo device, which can't load without XQuartz, and in R 4.5 the
  next `dyn.load()` after that failure crashes. The device isn't tried
  where CRAN's R would look for XQuartz and it isn't there.
- 2026-12-25: **the rest, switched** ([core_stats.md](core_stats.md),
  [core_linalg.md](core_linalg.md), "The rest, switched"): R's functions
  take the core's distributions (about 130 calls), `p.adjust()`, t-tests,
  descriptive statistics and every `qr()`, `solve()`, `chol()`, `svd()`,
  `eigen()`, `lm.fit()`, `optimize()` and `uniroot()` but `power.r`'s
  noncentral ones and mgcv's. One QR in the core (`feature_lm.c` on
  `la_qr()`: `lm()`'s to the bit on 3,000 designs); `da_tests.c` on
  `stats.h`. 80 functions move, most by 2e-13 or less; `ancombc()` by
  6e-8, since its Nelder-Mead stops within 1e-8 (**for the owner:** Newton
  steps after it would fix its results to 1e-12, and put them up to 4e-8
  from scikit-bio's). `la_svd()` did not end for 28 of a million designs
  without full rank: fixed. Slower by more than a fifth: `neutral_model()`
  (0.06 to 0.16 s), `coinertia()` (0.26 to 0.43 s), `da_lm()` (17 to 29
  ms) and six by less. Left: `cross_assoc.r` and `coda_dendrogram.r`'s
  last calls; five kernels' own quantile; `deseq2_filter()` stops when
  nothing passes its threshold (an old fault).
  The build tier, 58,822 results; Python, 637.
- 2026-12-25: **`--samples rows|columns`** in the R-backed program
  ([cli.md](cli.md), "Where the samples are"): columns by default for a
  plain table of counts; `--margin` is refused with a message that names
  it; the program turns the table itself, so every function's `margin`
  stays 1; tables written back have the input's side; the check looks at
  both sides (metadata, other inputs, a tree's tips); the record stores
  `"samples"`. The build tier, 59,008 results. **For the owner:** a last
  column `taxonomy` is dropped only under `#OTU ID`; drop it whenever
  samples are in columns?
- 2026-12-25: **`ancombc()`'s M-steps end at their maximum**
  ([core_linalg.md](core_linalg.md), "ANCOM-BC's Newton steps, as built"):
  `nm_polish()` after the unchanged Nelder-Mead. Results no longer move
  with the order of sums, a last bit of `exp()` or the starts (biases
  1e-14, p-values 3e-12; before, 6e-8 and, for starts moved by 1e-6, 6e-3).
  **Further from scikit-bio than foreseen** (4e-8 was said): SciPy's
  bounded Nelder-Mead also sticks at 0, in 34 of 11,486 M-steps of the
  fixtures, where the maximum is elsewhere; the steps leave 0. Fixtures:
  up to 7e-6 (two cases at `max_iters`, 6e-5); 200 simulated tables: 18 of
  800 biases by more than 1e-4, the largest 4.8e-3; no decision of 145,896
  changed. A second reference (`ancombc_exact.py`: scikit-bio with its
  M-steps finished by Brent's method) is matched to 9e-13, and those
  tests are tighter than before. **For the owner:** keep leaving 0 (the
  maximum), or stay at 0 as scikit-bio does (one line, 3.8e-8 from it,
  but then a start moved by 1e-6 can still move a bias by 6e-3); and a
  warning when the EM stops at `max_iters` (it does for most covariates,
  by the references' defaults). The build tier, 59,026 results.
- 2026-12-25: **the program in C, first stage** ([cli_native.md](cli_native.md)):
  `mieco`, built by CMake from `src/cli/` (which R never compiles, nor
  its tarball holds) on the core, runs the 93 native functions with no R
  and no Python: 0.78 MB, needing libc and libm (1.9 MB static, needing
  nothing). The core reads and writes the program's files
  (`text_table.c`, `json.c`, `result_file.c`; `.read_table`, `.read_tree`,
  `.read_result` for every binding). gzip and MD5 from the RFCs' text. The
  same commands through R's program and this one give the same bytes,
  statuses and messages (`test-cli_c.r`, 1,729 cases; six differences by
  design, listed there). 67,000 damaged files under the sanitizers found
  two overflows in the tree checks and a table claiming 2 billion rows:
  fixed. Not covered yet, each refused with status 3 and the R program's
  name: metadata, moxi files, figures, `mieco schema`, other functions.
  **Faults found in R's program:** a truncated `.gz` table is read up to
  the damage with status 0 (first to fix); `ace --cutoff 1e10` crashes R;
  five lesser ones. The build tier with both programs, 59,608 results.
- 2026-12-25: **the frame for data (A1)** ([core_call.md](core_call.md),
  "The frame for data, as built", with the recipe of 12 steps for the
  next families): metadata as a node and its matching to samples;
  arguments with a value per sample; factors by the unified rules,
  through the formulas' code; `na_rule()`; data frames as results;
  `split` once for all (the basic rows of `SPLIT_FNS`); conditions with
  R's fields. `alpha_wilcoxon()`, `alpha_ttest()` and `alpha_kruskal()`
  are native with every option, in R and Python: **96 native functions**,
  identical to R's in 40,000 random calls, from half to 1/37 of R's
  time. Not mirrored: `POSIXct` groups, list columns, a formula as `x`
  with `split` (each `mi_not_native()` or refused, in the plan's list).
  The program in C runs the native functions that take no metadata (93),
  until its second stage. The build tier with both programs, 61,902
  results; Python, 745.
- 2026-12-25: **the noncentral t, chi-squared, F and beta, and the
  leftovers (A3, A4)** ([core_stats.md](core_stats.md),
  [core_linalg.md](core_linalg.md), "Leftovers, done"):
  `dist_noncentral.c`, clean room, within 1.4e-14 of exact values at
  24,000 random arguments (R's own `pt()` is wrong for ncp above 37.62,
  its `pf()` off by up to 1e-9); `alpha_power()` takes them (no size
  changed in 15 designs; powers agree with statsmodels to 1e-10). Five
  kernels on one quantile (no bit changed); seven more private ones
  found. `maaslin3()` on `la_glm_fit()`; `metagenomeseq()` not, since
  `tau` would move by 1.7e-8 (**for the owner:** the core's fit is
  `glm.fit()`'s to 2e-16 and the old one is off by 1e-10: switch?).
  `cross_assoc()`'s `clust` is checked like every other (`'ave'` and
  `'ward'` are errors now). `ancombc.c` has no static state. Speed:
  `coinertia()`, `da_lm()`, `limma()`, `maaslin2()` back to what they
  were; `neutral_model()` 108 ms (59 before the switch, 218 after).
  `alpha_power()` with two sizes whose product passes the integers gave
  NA: fixed. The build tier with both programs, 61,957 results; Python, 745.
- 2026-12-25: **the owner's answers** (yes to each recommendation):
  - `ancombc()`: the Newton steps leave 0 where the maximum is elsewhere
    (as built); **a warning when the EM stops at `max_iters`**, the
    defaults as they are. To do.
  - **`metagenomeseq()` takes `la_glm_fit()`** (`glm.fit()`'s to 2e-16;
    `tau` moves by 1.7e-8 with `shrink_zero = TRUE`), with a NEWS line.
    To do.
  - A last column `taxonomy` of a plain table is dropped whenever samples
    are in columns: with the C program's second stage, in both programs.
  - Both programs are `mieco`, and the C one never falls back to R
    silently; the static Linux build is for releases.
  - `alpha_factor()` and dates on R 3.6: fixed with B2. The seven private
    quantiles left (`metagenomeseq.c`, `species_accumulation.c`,
    `feature_prevalence.c`, `size_factors.c`; `edger.c`, `deseq2.c`,
    `longitudinal.c`, whose last bits move) are merged by whoever next has
    those files.
  **Queued for the next free worker:** the EM's warning, `metagenomeseq()`'s
  fit and the seven quantiles, as one package.
- 2026-12-25: **random numbers (A2)** ([core_random.md](core_random.md)).
  The survey found the premise wrong: nothing draws from R's generator;
  all 91 functions with a `seed` already drew from PCG32 in the core.
  What it found and fixed instead: neighbouring streams of one seed were
  not independent (chi-squared/df 0.67 to 1.33 across streams, results
  of seeds s and s + 2 correlated by up to 0.085: p-values' Monte Carlo
  error 0.85 to 1.25 of nominal, no result wrong): `(seed, stream)` goes
  through SplitMix64's mixer now. `rarefy()` and `sourcetracker()` drew
  with `%` (a bias of depth / 2^32): exact now. Normal, gamma and count
  draws used the platform's `log()` and `exp()`: fixed math now, the same
  bits on every platform tested. **Every seeded result changes but
  `secom_*()`'s**; no tolerance against a reference was loosened.
  `seed = NULL` stays an error (`?mieco_seed` says how to follow
  `set.seed()`): **the owner may say otherwise.** Left: `secom.c`'s three
  seedings; `ancombc.c:1854` draws two numbers in one expression (the
  compiler's order: `ancombc_dunnett()` can differ between compilers);
  draws asked of R through `.Call` for CV folds and plots.
  The build tier with both programs, 62,170 results; Python, 745.
- 2026-12-25: **moxi** (the owner): atima will take moxi files as its
  preferred type, so mieco drops JSON for data and results once moxi
  holds them; `cmmr/moxi` is being extended on its branch
  `claude/mieco-dataset` (threads, processes, a dataset in memory with
  shared immutable arrays, results in a file), kept light. mieco's
  dataset type will be a thin adapter over it; functions called with
  plain objects in memory must not get slower (measured at adoption).
  BIOM as JSON is not built.
- 2026-12-25: **JSON, the owner's answer:** only the files of data and of
  results go (to moxi); the schema (`inst/schema/schema.json`,
  `mieco schema`) and the record of a call stay JSON. BIOM as JSON is
  read and written by moxi's own program (not HDF5), which is how a BIOM
  file reaches mieco. moxi's work is committed to its `main`.
  **Amended the same day:** mieco itself reads and writes BIOM files,
  tabular and JSON, through the vendored moxi code in its core (moxi's
  BIOM code is to be a separate optional pair of files beside `moxi.c`,
  which mieco vendors and every binding calls); not HDF5. This replaces
  the core's own `#OTU ID` handling when moxi's is vendored.
- 2026-12-25: a mistake of the merges: `git add -A src/core` took 185
  object files of a local build into the repository at the merge of the
  frame for data, and R's build then linked them (every job of R CMD
  check failed to build on two pushes). Removed; `.gitignore` has `*.o`
  now. **Stage by name, or with `git add -u`.**
- 2026-12-25: the owner: **`seed = NULL` stays an error.** And **the
  CRAN tarball stays under 5 MB**: a job of R CMD check (`tarball`)
  builds it as CRAN would get it, says where its bytes are, warns above
  4.8 MB and fails above 5. Measured here without the built vignettes:
  4.80 MB (compressed: `R/` 1.79, `src/` 1.69 of which `src/core` 1.21
  and moxi with its zstd 0.32, `man/` 1.11, `inst/` 0.19). Every
  package that adds to the core adds to it; what can give when it must:
  the help pages' repeated text, `inst/schema/schema.json` (0.15), NEWS
  (0.27 MB raw), the vendored zstd (0.25), and R code that a native
  function replaces (the largest: a function made native can lose its R
  body once the R function calls the core).
- 2026-12-25: **the C program, second stage** ([cli_native.md](cli_native.md)):
  a reader of metadata in the core (`.read_table(as = "data")`); the
  three tests of alpha diversity with all their flags and `split`; the
  generator's rule is "is native" (96 functions); moxi files as input
  (moxi's library now under `src/core/moxi/`, `.read_moxi` for every
  binding); `mieco schema`; the seven faults of R's program fixed in both,
  and two more found (`rule_holds()`, a tree with an unnamed tip); a last
  column `taxonomy` dropped when samples are in columns. BIOM as JSON
  was built before the owner's word and is **left out** (commit 17e33ec
  of the worker's branch, not merged): moxi's will be vendored. The
  program: 1.65 MB, needing libc and libm. The build tier with both
  programs, 62,500 results; Python, 745.
- 2026-12-25: **the tarball was over.** What was called 4.80 MB above was
  mebibytes: 5,033,000 bytes, and 5,053,907 after this merge, without
  the built vignettes; CRAN counts 5,000,000. `inst/schema/` (the
  schema as JSON, for the bindings without R: Python's package and CMake
  take it from the repository) is left out of the CRAN tarball by
  `.Rbuildignore`, and put back by the workflows that run the full tests:
  **4,890,302 bytes**, still without the vignettes.
- 2026-12-25: **family B2** ([core_call.md](core_call.md), "Family B2,
  as built"; the recipe corrected in nine places by its first reader):
  `da_wilcoxon()`, `da_ttest()` (all 13 norms, the zeros' five methods,
  `subjects`, `strata`, `split`), `alpha_cor()`, `pairwise_letters()`
  and `alpha_power()`'s closed forms are native: **101 native functions**,
  identical to R's in 13,600 random calls, 1.3 to 50 times as fast.
  Left to R: `alpha_power()` that resamples, `alpha_lm()` (with B5),
  `alpha_clme()`'s bootstrap, `alpha_gam()`. Dates as groups on R 3.6:
  `factor(x, levels = <dates>)` matched text to numbers; the same fix
  cures `POSIXct` groups in every R (all `NA` when one was at midnight).
  The program in C leaves the five out until its third stage
  (`CLI_C_LATER` in `data-raw/cli_schema.r`). **For the owner:** a split
  by a column called "group" loses the groups in `pairwise_letters()`
  (name it `split_group`?). The build tier with both programs, 62,812
  results; Python, 830.
- 2026-12-25: **the decisions, built** ([core_linalg.md](core_linalg.md),
  [core_random.md](core_random.md), "Decided and built"):
  `ancombc()` warns once a call when its EM stops at `max_iters`
  (`mieco_not_converged`: covariates, `max_iters`, `tol`) — **93% of
  calls on simulated tables warn at the default 100**, 45% at 1,000, 3% at
  10,000: for the owner, whether the default should rise;
  `metagenomeseq()` on `la_glm_fit()` (its zero part is `glm.fit()`'s to
  the bit; outputs move by 1e-14, with `shrink_zero` 3e-11, `tau` 4e-9);
  the last seven private quantiles (only `longitudinal.c`, 4e-14, and
  `edger.c`, 1e-12 in p-values, moved); `secom_*()` on the shared
  seeding; `ancombc_dunnett()`'s draws in a fixed order (gcc's, so no
  stored value moved); `assembly_processes()`'s two null models on
  separate streams.
- 2026-12-25: **the tarball** ([tarball_size.md](tarball_size.md)): with
  vignettes, 5,848,394 bytes by GitHub's job before any saving. Saved
  without a decision: `inst/schema` out (157 kB), Zstandard's decoder
  without its comments (170 kB; the same object code), the vignettes'
  and README's figures as 256-colour palettes (293 kB). A plain
  `R CMD build` is then 5,088,300 here; `sh data-raw/cran_tarball.sh`
  (pngquant, zopfli) gives **4,857,844**, and the CI job runs it.
  **For the owner:** `--strip-roxygen` (the roxygen comments of `R/`,
  which are `man/`'s text a second time: 758 kB; installed code and help
  identical) gives 4,134,801; else `ordination` and `stat_tests` to the
  website and NEWS split, about 430 kB together. Vendoring moxi's
  dataset and BIOM code will add about 45 kB, and the compressor when
  moxi files are written.
  The build tier with both programs, 62,833 results; Python, 830.
- 2026-12-25: **family B1, tables** ([core_call.md](core_call.md),
  "Family B1, as built"): `normalize()` (14 norms), `rarefy()`,
  `qmp_scale()`, `qmp_rarefy()`, `count_rollup()`, `filter_features()`,
  `percentile_norm()`, `alr()`, `ilr()`, `philr()`, `replace_zeros()`
  and its five methods are native: **117 native functions**, identical
  to R's in 78,000 random calls (8 differences found by them, fixed).
  Speed about R's (the R functions already ran these kernels).
  `src/core` grew by 26.6 kB compressed. Left to R: `size_factors()`,
  `batch_correct()`. Bindings: an object's taxonomy is the attribute
  `.taxonomy` now. **Faults seen:** `mieco rarefy --coverage 0.9` is
  refused as if `--depth` were given; `rarefy()` with library sizes past
  2^31 - 1, or negative counts and a `depth`, gives nonsense (to become
  input errors). The build tier with both programs, 63,394 results;
  Python, 945.
- 2026-12-25: from GitHub's runs: **Windows with R 3.6 ended without a
  word in the native tests of alpha diversity**, at the first `split`:
  `mi_try()` kept its `jmp_buf` in memory of `mi_alloc()`'s, and 64-bit
  Windows' `setjmp()` saves vector registers with aligned moves, which
  want 16 bytes. The trap is on the stack now. **A rule: a `jmp_buf` is
  a variable, never allocated memory.** (Unconfirmed until that job
  runs.) `metagenomeseq()`'s zero part is compared with `glm.fit()` for
  separated features only on R's reference BLAS. On Windows with R 4.5,
  `da_ttest()` natively differs from R's in a last bit somewhere:
  `native_differ()` now says where.
- 2026-12-26: **family B3, ordination** ([core_call.md](core_call.md),
  "Family B3, as built"): `pca`, `pcoa`, `nmds`, `mds`, `ca`, `dca`,
  `dpcoa`, `ord_biplot`, `rda`, `cca`, `dbrda`, `capscale`, `capda`,
  `procrustes`, `procrustes_test`, `coinertia` are native with every
  option and `split`: **133 native functions**, identical to R's in
  6,000 random calls. `split` now runs ordinations, permutation tests and
  functions of a split ordination. In R, this family's sums, means and
  products are the core's (worst movement 5e-13, in `coinertia()`'s
  `z`); three faults fixed (a factor with `NA` as a level in a
  constrained ordination's formula; `dm` as a data frame with `split`;
  `ord_biplot()` of a `pcoa()` without axis names). `src/core` +38 kB
  compressed. Left: `envfit()` (with B4); ellipses and hulls are the
  plots' (C1). The merge with B1 had 13 conflicts, all of two families
  adding at one place, and one function (`check_seed`) that both had
  added. The build tier with both programs, 63,914 results; Python, 1,050.
- 2026-12-26: from GitHub's runs: **Windows with R 3.6 runs the native
  tests through** (the `jmp_buf` was it). What then differs there and on
  Windows with R 4.5, not 4.6: `da_ttest()`'s `pooled_sd`, 0.125 by R and
  0.12499999999999999 natively. R's own `sqrt()` on those toolchains
  rounds twice; the core's is the right one. The parity helper allows a
  last bit on Windows before R 4.6; the cure is the R function taking
  the value from the core, which comes with R's functions calling the
  native ones. The tarball by GitHub's job: 4,931,494 bytes at 9eaabf9,
  before B3's 38 kB.
- 2026-12-26: **family B5, linear models** ([core_call.md](core_call.md),
  "Family B5, as built"): `alpha_lm()`, `da_lm()`, `backward_select()`,
  `alpha_clme()`, `varpart()`, `varpart_hierarchical()`, `vif()` are
  native with every argument: **140 native functions**, identical to R's
  in 50,000 random calls; from the same speed to 23 times as fast
  (`backward_select()`). The R functions run the shared kernels
  (`lm_tests.c`, `varpart.c`: worst movement 1.4e-11). Fixed on the way:
  `da_lm(~ 1, by = "terms", split = )`; dates among a model's variables;
  an R crash of `alpha_clme()` with a `formula` that is none. The worker
  merged main itself before reporting (the rule from now on). **The
  tarball by its measure: 4,998,134 bytes, 1,866 under the limit.**
  **For the owner:** `--strip-roxygen` (4,275,335 for this tree); `.` in a
  formula is not expanded by `na_rule()`; R's functions as calls of the
  native ones (`backward_select()`, `alpha_lm()` first: about 700 lines of
  R could go). The build tier with both programs, 64,544 results;
  Python as below.
- 2026-12-26: **family B4, tests of distances** ([core_call.md](core_call.md),
  "Family B4, as built"): `permanova()`, `anosim()`, `mrpp()`,
  `permdisp()`, `mantel()`, `mantel_partial()`, `mantel_correlogram()`,
  `mantel_regression()`, `bioenv()`, `distance_decay()`, `mirkat()`,
  `dist_test()` are native: **152 native functions**, identical to R's,
  seeded permutations too, in 78,000 random calls. Its worker merged B3
  and B5 into its branch (eleven regions of `frame_split.c`: B3's frame
  kept, the tables of this family moved to `dt_table()`; one "too few
  draws" warning for three families; `ord.h`'s permutation helpers call
  `dist_tests.h`'s). `envfit()` is not small (about 300 lines of C): a
  task of its own, with `ord_surface()`. Seen, to fix: a group called
  "Between" stops `anosim()`; a term "Residual" or "Total" stops
  `permanova(by = "terms")`; `mirkat()` gives p = 0 where squares
  overflow. **The tarball: 5,046,919 bytes, 46,919 over.** The build
  tier with both programs, 64,922 results; Python as below.
- 2026-12-26: **the owner's answers:**
  - **The tarball: both.** The roxygen comments of `R/` are left out of
    the CRAN tarball (done: the default of `data-raw/cran_tarball.sh`);
    the `ordination` and `stat_tests` vignettes go to the website
    (`vignettes/articles/`) and NEWS is split. To do.
  - **moxi's seven commits are pushed to its `main`** (73a4b2a).
    `computed_from` and `method` as registered keys, the preferred field
    names of results, a helper for a history row, and waiting as the
    lock's default: all yes. To do, in moxi.
  - **`ancombc()`: `max_iters` stays 100 and there is no warning** (the
    references' behaviour): the warning built yesterday is taken out.
  - `pairwise_letters()`: a split column called "group" is `split_group`.
  - A formula's `.` is expanded for the rule of missing values, in R and
    the core.
  - **R's functions become calls of the native ones, `backward_select()`
    and `alpha_lm()` first**; before an R body goes, its outputs are
    stored, so that parity is still held to the old implementation.
  - To fix, in R and the core together: `rarefy()`'s library sizes past
    2^31 - 1 and negative counts with a depth (input errors), and
    `mieco rarefy --coverage`; the reserved names ("Between", "Residual",
    "Total", pairs' names that collide); `mirkat()`'s overflow;
    `alpha_clme()` with a term of many values (a warning or a refusal).
  **Queued as one package for the next free worker** (mieco), and one for
  moxi.
- 2026-12-26: **family B6, models of counts** ([core_call.md](core_call.md),
  "Family B6, as built"): `deseq2`, `deseq2_lrt`, `edger`, `edger_lrt`,
  `edger_exact`, `limma`, `limma_voom`, `metagenomeseq`,
  `metagenomeseq_zig`, `corncob`, `linda`, `maaslin2`, `maaslin3`,
  `fastancom`, `ancom`, `ancombc`, `ancombc2` and their four post-hoc
  tests, `structural_zeros`, `lefse` are native with every argument:
  **175 native functions**, identical to R's in some 30,000 random calls
  (two `corncob()` differences found, fixed). `da_test()` waits for
  four methods (`dirmult_ttest`, `dirmult_lm`, `indicator_species`,
  `rademu`). `deseq2()`'s prior is solved exactly (moves by up to 6e-7
  with 3 or fewer residual degrees of freedom). Six faults of R's
  functions fixed (NEWS). `src/core` +75 kB compressed. **The tarball by
  the script, roxygen left out: 4,391,425 bytes.** Faults of the command
  line seen: `--contrast` checked against the first variable; `--norm
  iterate` refused for `deseq2`; `lefse --taxonomy <file>` refused;
  `--sensitivity` takes no pseudocounts. The machine's disk had filled
  (45 GB of finished workers' scratch, removed). The build tier with
  both programs, 65,552 results (14 minutes now); Python as below.
- 2026-12-26: **family B8, phylogeny and community ecology**
  ([core_call.md](core_call.md), "Family B8, as built"): 34 functions —
  `mpd_ses`, `mntd_ses`, `beta_nti`, the Raup-Crick pair,
  `assembly_processes`, `icamp`, `root_midpoint`, `prune_tree`,
  `read_tree`, `phylo_signal`, `nodf` and its kin, `niche_breadth` and
  its kin, `simper`, `indicator_species`, the core-microbiome five,
  `neutral_model`, `stochasticity_ratio`, `titan`, species accumulation
  and pools, Hill extrapolation and standardization, `rarefaction_curve`,
  `alpha_div_rarefied`: **209 native functions**, identical to R's in
  41,900 random calls. Left: `beta_div_rarefied()`, `taxonomy_tree()`.
  Five faults of R's functions fixed (NEWS); a factor's level `NA` is a
  group "NA" in several functions now. `src/core` +73 kB compressed.
  The build tier with both programs, 66,494 results (21 minutes on a busy
  machine); Python as below.
- 2026-12-26: **CRAN's limit is 10 MB, not 5** (the owner's doubt, checked):
  the policy says "Source package tarballs should if possible not exceed
  10MB" (5 MB is for data and documentation), and `R CMD check
  --as-cran` notes a tarball above 1e7 bytes from R 4.6 on (5e6 in R 4.5
  and before). The move of two vignettes and the split of NEWS are held;
  whether the roxygen comments stay out, and the job's threshold, wait
  for the owner.
- 2026-12-26: **the owner's answers of this morning, built**
  ([core_call.md](core_call.md), "R functions as calls of the native
  ones"): no warning of `ancombc()`'s EM; `split_group` (and
  `split_letters`); a formula's `.` counts for the rule of missing values
  (104 of 61,216 parity calls moved, most of which had stopped);
  **`alpha_lm()` and `backward_select()` are calls of the core** (their
  old R code's outcomes in 5,095 calls stored first and matched to the
  bit; 17 kB of R gone; 25 ms to 1.0 ms and 215 ms to 9.7 ms); the faults
  (`rarefy()`'s, `--coverage`, the reserved names, `mirkat()`'s scale,
  `alpha_clme()`'s warning). `da_lm()` is next for the pattern. The move
  of the vignettes and the split of NEWS are built on the worker's branch
  (commit 375c60bf, on hold, not merged).
- 2026-12-26: **R CMD check passed on every platform for the first time
  since the split** (at ac95aff; the tarball by GitHub's job, roxygen left
  out: 4,411,467 bytes). The core's test on Windows with UCRT: one case,
  `maaslin3()` with a random intercept of three levels in twelve samples
  and 20 draws, ends 1e-3 from Linux's (not seen under Wine, on Arm, or
  with msvcrt): allowed there for now, **to look into** with that
  toolchain.
  The build tier with both programs, 66,454 results; Python as below.
- 2026-12-26: **family B7, associations, networks and the rest**
  ([core_call.md](core_call.md), "Family B7, as built"): 39 functions —
  `vlr`, `rho_p`, `phi_s`, `sparcc`, the two SPIEC-EASI, the three SECOM,
  `assoc_spearman/_pearson`, `feature_assoc`, `assoc_pairs`,
  `cross_assoc`, `halla`; `assoc_network` and its five, `assoc_cohesion`,
  `assoc_rmt`; `first_differences`, `first_distances`, `volatility`,
  `nmit`, `dysbiosis_score`; `decontam`, `decontam_not`, `size_factors`,
  `batch_correct`, `combat`, `combat_seq`, `mmuphin`, `conqur`,
  `conqur_tune`, `principal_response_curves`, `envfit`: **248 native
  functions**, identical to R's in 23,650 random calls. Left:
  `feature_volatility()` (with random forest, B10); `log_ratio()`,
  `balance()`, `log_ratio_features()`, `variation_array()`,
  `zero_pattern()`, which were in nobody's list. `assoc_rmt()`'s
  spacings move by 3e-14, and one that rounding had put below 0 is 0
  now: 41 of 149 scans have other chi-square p-values, 2 another cutoff.
  `src/core` +97 kB compressed. The build tier with both programs,
  67,321 results; Python as below.
- 2026-12-26: **moxi 0.5.0** is on its `main` (01ed281), green on every
  platform: `computed_from`, `method`, the results' field names,
  `moxi_add_step()`; the format's version stays 0.2. mieco's taking of
  it is under way ([core_moxi.md](core_moxi.md) to come), and so is the
  display list for plots ([core_plots.md](core_plots.md) to come).
- 2026-12-26: from GitHub's runs after B6, B8 and the owner's answers:
  - **`maaslin3()` with a random intercept is determined to 1e-3 only**:
    Linux, Windows and macOS each end elsewhere (the core's test and
    Python's fixture both show it). As with `deseq2()` and `ancombc()`
    before: a search that stops early, most likely. **To look into and
    solve exactly**; allowed for off Linux until then.
  - Python's parity tests compare fits by iteration (`FITS` in
    `test_parity.py`) to 1e-6 everywhere, not to the bit.
  - On Arm, R's `mean()` refines a quotient that was right (no long
    double): `icamp()`'s shares differ from the core's in a last bit.
    The parity helper allows a last bit there, as on Windows before
    R 4.6; the cure is R's function calling the native one.
  - **Windows with R 4.5 and later ends without a word two thirds
    through `test-native_phylo.r`** (R 3.6 there runs it through). Not
    found: the cases name themselves there now, for the next run's log.
  - A stored outcome of `backward_select()` with random slopes was 4e-8
    off on Windows with R 3.6: the stored comparison allows 1e-6.
- 2026-12-26: **plots from the core, first family** ([core_plots.md](core_plots.md):
  the survey of 11,563 lines and 10 families, the design, the recipe and
  estimates for the other families): a figure is a node of panels and
  marks (points, lines, polygon, rect, segments, text, axis, frame;
  legends are marks) that the core lays out (`figure*.c`, `plot_ord.c`,
  `overlays.c`); R replays it on base graphics, Python on matplotlib, and
  the core writes SVG with the widths of Arimo 1.31 (Apache-2.0)
  compiled in. **The ordination scatter is drawn by it**, with its
  ellipses, hulls and splits: in 1,453 figures no coordinate is more
  than 0.01 points from the old code's. The old code stays behind
  `options(mieco.old_plots = TRUE)` (and still draws `log =` and line
  types). Seen and now otherwise: split figures after `par(ps = )`
  (margins up to 13 points: the old code measured with one line height
  and drew with another); hulls start at another vertex. `src/core` +64
  kB compressed. **For the owner:** the font; `log` and `type = "l"` of
  an ordination as input errors; a fixed layout on resize; when the old
  code goes; `Result.plot()` returning mieco's own figure; colour names
  with R's meaning everywhere. The build tier with both programs,
  68,811 results; Python as below.
- 2026-12-26: **what ended R on Windows** in `test-native_phylo.r`:
  `phylo_signal(n_classes = 3e9)`, a case of the tests' odd values, asks
  for 22 GB. Linux refuses the allocation and R says so; Windows grants
  it and the machine dies. `n_classes` is a whole number from 1 to
  1,000,000 now, in R and the core (`mantel_correlogram()` too). **A
  rule: a number that sizes memory has an upper bound checked before the
  allocation.** `secom_pearson()`'s p-value on Windows before R 4.6 is
  ten last bits from the core's (R's `sqrt()` there): the helper allows
  1e-13.
- 2026-12-26: **mieco has moxi 0.5.0** ([core_moxi.md](core_moxi.md)):
  vendored with its writer and BIOM code; `read_biom()`, `write_biom()`
  and `mieco convert` (BIOM as text and JSON; a `#OTU ID` table is a BIOM
  table now and keeps its taxonomy; it has a rule of its own for the default
  matrix, [core_moxi.md](core_moxi.md), 8: `default` is written only for a
  matrix that the command names, or for a result that is a table of counts.
  That it keeps this rule, whatever moxi's own program does, is the owner's
  decision, recorded 2027-01-02); a study as a dataset
  (`mi_dataset_t`; Python's `mieco.Dataset`) that can stand for the
  counts, metadata or tree of any call, while calls with plain objects
  keep their direct path (timed before and after on 200 by 2,000: within
  noise either way); **results are moxi files** (the study, the result by
  the specification's 15.6, a history row, the rest under `mieco:`):
  all 349 storable probe results come back identical, both programs
  write the same bytes, and the JSON result files are gone (old ones are
  not read; the schema and the record of a call stay JSON). Not storable:
  `match_*()` (functions), `ord_surface()` with its mgcv model. The
  tarball: 4,819,732 bytes (+217 kB). A family merged later is migrated
  by `python/tests/make_data.r` with `.moxi` names (and
  `data-raw/cli_cases.r`). **For the owner:** R has no exported function
  to read or write a result file (Python has). The build tier with both
  programs, 69,072 results; Python as below.
- 2026-12-26: **family B10, the last** ([core_call.md](core_call.md),
  "Family B10, as built"): `dirmult_ttest`, `dirmult_lm`, `rademu`;
  `da_test`, `alpha_test`, `count_ord`, `dist_ord`; `alpha_power`'s
  resampling, `permanova_power`; `beta_div_rarefied`; `forward_select`;
  `tsne`, `umap`, `largevis`, `pacmap`, `phate`, `diffusion_map`,
  `isomap`; `lda`, `plsda`, `oplsda`, `splsda`, `splsda_tune`, `diablo`,
  `diablo_tune`; `dmm`, `enterotype`, `valencia`; `sourcetracker`,
  `feast`; `random_forest`; `elastic_net`, `coda_lasso`,
  `coda_lasso_pairwise`: **281 native functions**, identical to R's in
  some 40,000 random calls. Upper bounds on every number that sizes
  memory in them. Nine faults of R's functions fixed (NEWS). Not
  native: the methods `rpca`, `rpca_phylo` (with `rpca_joint` and `ctf`:
  in no family yet), `alpha_gam` (mgcv), `predict()`, `valencia()`'s own
  centroids (R's data), `feature_volatility()`, `taxonomy_tree()`.
  `src/core` +100 kB compressed; the tarball 4,912,600 bytes.
  `test-feast.r` line 183 (validation tier) has failed since the random
  streams changed (0.092 apart, 0.05 allowed). The build tier with both
  programs, 69,971 results; Python as below.
- 2026-12-26: the `tarball` job and `data-raw/cran_tarball.sh` fail above
  **10,000,000** bytes now (warning above 8,000,000): CRAN's limit, as
  looked up. Whether the roxygen comments stay out, and the held move of
  two vignettes, are still the owner's to say.
- 2026-12-26: **the program in C, third stage** ([cli_native.md](cli_native.md)):
  it runs **every native function that has a command, 280**;
  `CLI_C_LATER` is empty; no function has code of its own in `src/cli/`
  (tables and parts of any result are the core's `result_table.c`). A
  later family is one command (`Rscript data-raw/cli_schema.r`). The two
  programs differ in none of 985 shared commands (eight differences by
  design, in the plan). The seven faults of the command line are fixed
  in both. Figures: SVG for ordinations, `coinertia`, `procrustes_test`.
  Not in it (status 3, with the R program's name): 47 `plot_*`, 14
  `list_*`, 25 others. The binary: 7.0 MB, needing libc and libm (8.0 MB
  static). Found and fixed: `diablo_tune()` returned strings from
  released memory (R's binding had hidden it).
- 2026-12-26: from GitHub's runs: the address sanitizer saw
  `mieco convert`'s error worded through a pointer to a frame that had
  returned (fixed); Windows with R 3.6 warned of `%llu` in moxi's BIOM
  code, which is the `PRI` macros in moxi now (pushed to moxi's `main`,
  e2a99cb, and vendored again). The build tier with both programs, 71,600
  results; Python as below.
- 2026-12-26: **fits that were not determined, made so** ([maaslin3.md](maaslin3.md),
  [edger.md](edger.md)):
  - `maaslin3()` with a random effect reported features that have no
    finite estimate as if they had one (separated by the covariates in
    the prevalence part; a random intercept the data cannot tell from
    the rest in the abundance part): they are `NaN` with a flag now; the
    criterion's every root is a candidate and the lowest is the
    estimate. Moves under a last bit of `exp()`: from 2.8e-3 to 1e-11.
    `glmer()` is never lower than mieco's criterion by more than 2.5e-10
    in 721 fits, and higher in 102.
  - `edger()`'s common dispersion, `edger_exact()`'s, and limma's prior
    degrees of freedom with unequal df ended where a search stopped;
    fits with a numeric covariate stopped up to 0.1 from the maximum for
    outlying counts. All end at the maximum now: dispersions move by up
    to 1e-4, p-values by 2.5e-4, log fold changes by 0.003; `limma()`,
    `metagenomeseq()` and `combat_seq()` by the same causes. **The
    comparisons with edgeR and limma keep their tolerances by a
    test-only switch that makes mieco's searches stop where theirs do
    (`eb_as_reference()`): for the owner to see.**
  - `test_core` is at 1e-9 on every platform again and Python's `LOOSE`
    is gone. (Shown by perturbations and cross builds: GitHub's macOS and
    Windows are the last word.)
  - `log_ratio()`, `balance()`, `log_ratio_features()`,
    `variation_array()`, `zero_pattern()` are native: **286**.
  - Seen: `spiec_easi_glasso(clust = "pcoa")` moves visibly under one
    perturbation (not looked into).
  The build tier with both programs, 71,820 results (42 minutes on a
  machine with three workers); Python as below.
- 2026-12-26: **the owner's answers.**
  - Tarball: CRAN's limit is 10 MB, so the roxygen comments stay in
    (`data-raw/cran_tarball.sh --strip-roxygen` takes them out) and the
    held move of two vignettes and of NEWS is dropped.
  - `eb_as_reference()`, the test-only switch, stays. `maaslin3()`'s
    features without a fit stay `NaN` with a flag.
  - Yes to: VALENCIA's centroids in Python and the C program; exported
    R functions that read and write result files;
    `principal_response_curves()` with an ordered treatment and
    `conqur_tune()`'s input error; one word starting with `~` is a
    formula on the command line where the argument takes one.
  - Plots: Arimo; **old drawing code goes as each family lands**; a bad
    `log` or `type` is an input error; a figure's layout is fixed at the
    size it was made for; Python's `plot()` returns a `mieco.Figure`.
    Not taken: R's meanings of colour names in the other bindings. The
    C program gets `plot_*` commands as families land.
  - moxi's three nits are fixed upstream; `spiec_easi_glasso(clust =
    "pcoa")` is investigated; `test-feast.r`'s limit is set from the
    data if both methods are within their references; the next free
    worker takes more plot families.
- 2026-12-26: **the Python package made complete, and the recipes the
  field installs from** ([packaging.md](packaging.md), with the steps to
  publish each and the open decisions). Nothing is published.
  - `data-raw/bindings/` reads the schema, the help pages and the
    references, and writes: Python's 286 functions with types, help and
    an example each (`python/mieco/_functions/`); 187 Galaxy tools
    (`galaxy/`); nf-core modules (`permanova` worked, 184 by the
    generator); the examples are one call per function on a made-up
    study, which are every wrapper's tests. **After a merge that changes
    the schema, `man/*.Rd` or `src/cli/schema_data.c`:
    `python3 data-raw/bindings/python_functions.py`, `galaxy_tools.py`,
    `nfcore_modules.py`** (each takes `--check`; a test fails if stale).
  - The wheel carries the C program as `mieco`. `Result.to_frame(part=)`
    gives every table R's `as.data.frame()` gives.
  - `conda/`: one recipe, two packages (`mieco`, `python-mieco`), built
    here and by `conda.yaml` on Linux and macOS. `q2/`: a QIIME 2 plugin
    that makes its actions from the installed schema.
  - Proven on Linux x86-64 only: conda-build, bioconda's linter, planemo
    (190 tests in Galaxy 26.0), nf-test (13 modules), QIIME 2 2026.10
    (138 tests). The new workflows had not run.
  - The nf-core module's `authors` is `@cmmr` until the owner names a
    GitHub handle.
  The build tier with both programs, 71,833 results; Python 2,385 passed.
- 2026-12-26: **the owner's answers on packaging.**
  - **Names** (the owner's last word, replacing `py-mieco`): **`mieco`
    on conda and on PyPI installs the command-line program and the
    Python package together**; the R package is `mieco` on CRAN and
    `r-mieco` on conda; the plugin is `q2-mieco`. The program is always
    called `mieco`. One conda package, not two.
  - **Galaxy:** published from this repository first; IUC later, with a
    chosen set, once the tools have settled.
  - nf-core's `authors` is `@dansmith01`. All 185 nf-core modules are
    generated into the repository. QIIME 2: every action that has types,
    with a type of mieco's own for differential abundance (all columns
    kept). The schema's `q` for `renyi`, `tsallis`, `hill_phylo`, and the
    message for a column a study's metadata lacks, are fixed. `rchk`,
    `pkgdown` and `deseq2_filter()` are fixed here.
- 2026-12-26: **plot families 2 to 4 in the core, and R's old drawing
  code of families 1 to 4 removed** ([core_plots.md](core_plots.md)):
  the other scatters (volcano, MA, rank, occupancy, decay, ...), curves
  (rarefaction, accumulation, ROC, paths, correlograms, ...) and boxes
  (with points, brackets, letters). `R/` is 5,891 lines shorter;
  `options(mieco.old_plots)` is gone. Of 4,000 random figures, 3,999
  had the same marks in old and new code within 0.01 points (one had a
  tick label fewer); twenty visible differences, each a fault of the old
  code or a tie, are listed in the plan. The evidence is stored
  (`tests/full/expected/plot_marks.rds`, 931 calls and 290 mistakes).
  A `type` or `log` that does not apply is an input error. Colour
  names: R's in R; CSS's in the core (four differ: gray, green, maroon,
  purple). 42 ways a result with lost columns could crash the core's
  plots, closed. `src/core` +117 kB compressed. Seen in the validation
  tier, not looked into: `rbiom_input` (2), `mieco_schema` (1), `cli_c`
  (1), `capscale` records no results. The build tier with both programs,
  72,824 results; Python 2,409 passed.
- 2026-12-26: from GitHub's first runs of the new workflows: the wheel's
  check for the program reads the wheel with Python (Windows);
  `channel-priority` belongs to conda's setup, not `conda create`.
- 2026-12-26: **family B11: the last functions, and numbers that size
  memory** ([core_call.md](core_call.md), "Family B11, as built").
  - Native: `rpca()`, `rpca_phylo()`, `rpca_joint()`, `ctf()` (every
    method of `count_ord()` now), `feature_volatility()`, and
    `predict()` of the six learning functions as the core's `.predict`
    (Python: `result.predict()`; the command `mieco predict`, 2026-12-30). `valencia()` has its
    centroids in Python and the C program. Not native, and staying so:
    `alpha_gam()`, `ord_surface()` (mgcv).
  - **Every argument that sizes memory has an upper bound**
    (`COUNT_LIMITS` in `R/validate.r`; the schema's `max`), checked
    first in R and the core. Of 713 unbounded arguments given 2^31 - 1,
    22 had asked for memory Linux refused and 14 ran on. Refused memory
    is an error of mieco's everywhere: five functions could return wrong
    numbers silently when a thread got none (`hill_standardize()`,
    `hill_extrapolation()`, `dmm()`, `dirmult_lm()`, `pacmap()`).
    `max_iters = 1e12` is refused now.
  - `test-feast.r` had failed since it was written: SourceTracker2
    itself gives `sourcetracker()`'s answer and `feast()` is within 0.021
    of the truth; the methods differ by up to 0.24 over 100 mixtures.
    Its limits are from those.
  - New exports `write_result()`, `read_result()`.
    `principal_response_curves()` takes an ordered treatment;
    `conqur_tune()`'s input error; one word starting with `~` is a
    formula on the command line.
  The build tier with both programs, 75,092 results; Python 2,475
  passed. The tarball: 5,748,735 bytes (the roxygen comments in).
- 2026-12-26: **atima's contract (the owner).** `mieco_schema()`,
  `mieco_check()` and `mieco_resolve()` stay: the schema's file can't
  answer what depends on a user's data, and isn't in the CRAN tarball.
  With them moving into the core (A5: one implementation for R, Python
  and the C program, whose `src/cli/rules.c` then goes): a
  `schema_version` that changes only with the schema's shape; a
  **contract test** in mieco's CI, of the calls atima makes and the
  shapes it expects back; and `mieco_check()`'s findings as data (which
  argument, why), the same as the command line's JSON messages.
- 2026-12-27: **moxi repaired; networks determined** ([core_moxi.md](core_moxi.md),
  [spiec_easi.md](spiec_easi.md)).
  - moxi (pushed to its `main`, 7eba9a7; its three workflows green,
    macOS, MSVC and s390x among them): `snprintf()` throughout the BIOM
    code, the same bytes in 74 of 74 exports; no uninitialised warning;
    the zstd switches are moxi's own now (there was no memory error:
    mieco's hidden visibility hid zstd's declaration of the sanitizer's
    function). mieco's workarounds are gone.
  - `spiec_easi_glasso(clust = "pcoa")`: all distances were 1, so the
    first axis was any of n - 1, and an edge of 5.6e-17 sat at the
    largest lambda. Ties keep input order now; the path's ends are
    exact. The same in `spiec_easi_*()`, `assoc_network()` (r within
    1e-12 of 1 is 1) and `secom_*()`. Perturbed calls that moved: from
    up to 253 of 720 to 0, or a few by 1e-6. The references hold at
    their tolerances.
  - **For the owner:** the linkage methods keep `hclust()`'s tree, so
    rounding decides near ties (7 of 17,280); `coda_lasso()` has the
    same fault (51 to 102 of 240).
  - From GitHub: `random_forest()` leaked its trees when memory was
    refused after growing them (the leak sanitizer, on the new starved
    calls): kept in sight until copied.
  The build tier with both programs as below.
- 2026-12-27: **packaging as the owner decided; old failures**
  ([packaging.md](packaging.md)).
  - `conda/mieco/`: one package, the program and the Python package
    (built and tested here; bioconda's linter clean). 192 Galaxy tools,
    `.shed.yml` with `owner: dansmith01` (the Tool Shed's user name is
    part of every tool's id). All 190 nf-core modules committed; every
    one passed nf-test here after three faults of the generator.
    QIIME 2: `FeatureData[MiecoDifferential]` keeps every column, with a
    transformer to `FeatureData[Differential]`.
  - `q` applies to `hill`, `renyi`, `tsallis`, `hill_phylo`; a column a
    study's metadata lacks is named.
  - **rchk** clean (two unprotected arguments in `mieco_condition()`).
    **pkgdown** builds (three stale articles). **`deseq2_filter()`**:
    the core took the strictest threshold silently; the rule is now
    DESeq2's, from its outputs on 3,081 sets; `p_adjusted` can change
    in rare cases.
  - Validation tier: every file run ended with 0 failed (not as one
    pass: one shard was killed for memory, and `test-mieco_schema.r` no
    longer runs functions at their upper bounds). A real difference of
    the two programs found and fixed: distances as `--counts` with
    `--split`.
  Here on the merged tree: CTest, the cran tier, twelve affected test
  files (3,730 results), Python 2,476 passed; the worker's build tier,
  75,208 results.
- 2026-12-27: **R's functions are calls of the native ones**
  ([core_call.md](core_call.md), "R functions as calls of the native
  ones"): all 291 that the core has by name; each body is
  `native_fn('<name>')`. `R/` from 129,722 lines to 93,678; the
  installed package 37.3 to 35.1 MB; the tarball 5,750,818 to 5,370,823
  bytes. 137,492 random calls gave the same bits in the old code and the
  new; 137,934 stored outcomes (as digests, +0.57 MB of tests) hold them.
  12,026 lines that only tests need moved to `tests/full/kernels/`.
  A user may notice: wrong choices are `mieco_input_error`s in mieco's
  words; `mantel_regression()` takes at most 36 terms (any number since
  2026-12-30); the option
  `mieco.titan_store` is gone. Found: a data frame with unnamed columns
  crashed R in `alpha_lm()` and `backward_select()`. Slower by the call:
  `pca()` (62 to 95 ms on 2,000 x 5,000), `rda()`, `assoc_spearman()`,
  sparse `normalize()` and `decontam()` (these two also use more
  memory). Left in R: `beta_partition*()`, `composition_power()`,
  `geo_dist()`, `dbmem()`, `moran_i()`, `da_sensitivity()`,
  `subject_summary()` (their kernels are in the core), the gam
  functions, `split_run()`. (Pushed with a plans commit before this
  tree's own tier had ended; it then passed.)
- 2026-12-27: **the owner: no new workers, and no more work for those
  running, until said otherwise.** Waiting: an audit of kernels that
  hold their own memory across a `mi_alloc()` (two leaks found by
  GitHub's sanitizer so far).
- 2026-12-27: **A5: the schema, the check and the resolving, in the
  core** ([core_schema.md](core_schema.md)): one implementation for R,
  Python (`mieco.schema()`, `check()`, `resolve()`) and the C program,
  whose `src/cli/rules.c` is gone. All 391 entries identical to the old
  R code's; of 14,000 random calls about 60 answers differ, each listed
  (odd values now refused, or R's own errors now answered). The first
  `mieco_schema()` of a session: 11.6 s to under 0.1; `mieco_resolve()`
  of `beta_div()`: 57 to 2.4 ms. `schema_version` 1, held by a stored
  shape. Findings carry `code` (32 of them), `columns`, `levels`,
  `features`, in R, Python and the command line's JSON alike.
  **atima's contract** (`test-atima_contract.r`, read from atima
  569498f7: 79 steps, 85 functions): nothing in atima must change; its
  schema hash changes once. atima never calls `mieco_check()`.
  `inst/schema/conditions.json` is in the built package now (the owner:
  a build-tier test holds it to the core's evaluator), for atima's
  browser test. The build tier with both programs, 69,845 results;
  Python 2,956 passed. Not run: the QIIME 2 plugin's tests after its
  reader changed.
- 2026-12-27: **GitHub on the thin functions: two faults of mieco's, and
  a stopgap.** `test-native_stored.r` failed on every platform, and
  `test-varpart.r` on R 4.6.
  - `native_dots()` set an attribute on whatever was in `...`: on a
    builtin function R 4.6 refuses it, and before that it marked `sum`
    itself, for the session. Mended.
  - **To mend in the core (not done; the owner has workers on hold):**
    (1) a table with both `NA` and `NaN`: whether a distance between such
    samples is `NA` or `NaN` is left to the machine's arithmetic (the
    stored `NA` became `NaN` on GitHub's Linux for `cao`, on Windows for
    `jensen`, `jsd`, `lorentzian`, `minkowski`, `topsoe`); the rule should
    be that a sample with an `NA` gives `NA`. (2) Fits that differ by
    more than 1e-9 on GitHub's Windows from what was stored here:
    `corncob()` (5 cases), `coda_lasso()` (5), `da_test()` (4),
    `neutral_model()` (2), `conqur_tune()` (2), `dmm()`, `da_wilcoxon()`
    (1 each): like `maaslin3()` and edgeR before them, to be found and
    made determined.
  - The stopgap, in `native_stored_differ()`: without
    `MIECO_SAME_BITS=1` the stored outcomes hold to 1e-6, and cases
    whose distances are not finite are not compared.
  - At 1e-6 GitHub's Windows and macOS still differed in 8 to 12
    families' files, so there what differs is printed and does not fail
    (the second stopgap). What it showed: (3) **calls whose input has no
    proper answer give numbers that depend on the machine**: `edger()`
    and `da_test(test = "edger")` with aliased columns (`~ two:three`:
    a log fold change of 1.5 million, NaN tests), `edger_lrt()`,
    `aitchison()` with a pseudocount of 1e-290, `coda_lasso()` (all
    coefficients 0 here), `conqur_tune()`, `neutral_model()`, `dmm()`,
    `da_wilcoxon(norm = "log", zeros = "mult")`; on R 3.6 for Windows
    also `shannon`, `rarefaction_curve()`, `beta_div_rarefied()`. Each is
    to be looked at: an error or `NA` where there is no answer, a
    determined one where there is.
- 2026-12-27: **every plot family is the core's** ([core_plots.md](core_plots.md),
  with each family's table of visible differences): bars and
  histograms, dot charts and forests, heat maps, trees, networks, circos
  and set diagrams, ternary plots and the balances' dendrogram. **No
  plot is drawn by R code any more**; `R/` a further 8,971 lines
  shorter. The C program draws every plot: 43 `plot_*` commands on a
  result file (237 kinds of figure), as SVG; not PDF or PNG, nor
  `plot_tree` of other than `lefse()`, nor the four that take a table.
  Stored marks are compared on every platform again (digests to 1e-7: 0
  of 1,899 differ on R 3.6.3, 4.3.3, 4.6.2). No refused plot leaves an
  empty page. For the owner: R's program now refuses a file that a
  plot can't use, as the C program does; it ignored it before. The
  worker's validation tier was not one clean run. Here on the merged
  tree: CTest, the build tier with both programs, 71,220 results;
  Python 2,987 passed. **No workers are running** (the owner's hold).
- 2026-12-28: **the same bits on every platform is not a goal (the
  owner).** What mieco promises: the same result from R, Python and the
  command line on one machine; and agreement across platforms to a
  stated tolerance, because a result is determined by its inputs. Not:
  identity to the last bit, which no comparable software promises, which
  changes no conclusion, and for which a pinned environment serves those
  who need it. So no library of the core's own for `pow()`, `lgamma()`
  and the rest. A worker surveyed all 291 functions under moved last
  bits of the mathematics before this was decided (paused part-way:
  `plans/perturbation.md`, `data-raw/perturb/`, on the work branch
  `claude/admiring-hopper-7empxt`, not merged): 199 clean, 8 steady to
  1e-9, 90 move, of which 37 only in NA against NaN and 15 only under
  absurd inputs; on ordinary data `conqur()`, `conqur_tune()` and
  `coda_lasso()` move often. It is finishing an inventory of the
  mathematics the core calls and a check of `fixed_math.h`'s accuracy,
  and no more. **To mend, as faults of their own (not started):** the
  rule for NA against NaN; those three functions; an error or `NA` for
  input that has no answer. The hourly check-in is off (the owner).
- **2026-12-29: the first validation-tier run on GitHub, its failures;
  memory lost when a later call fails.** The survey and its plans are in
  main (`568e2ff6`). The weekly validation tier ran on GitHub for the
  first time and failed on every platform; a worker found each cause
  ([validation_ci.md](validation_ci.md)): `sourcetracker()` was not at
  fault (the test drew its own mixture, and `rmultinom()` draws once
  more or less by the BLAS; the mixture is now a fixture); a hull's
  first vertex and its points along a side were chosen by rounding
  (`ov_hull()` now gives the corners only, from the leftmost and lowest;
  two stored figures made again); the rest were tests asking more than
  the method gives, or faults of R 3.6 and MinGW's library. The Windows
  rows are inferred from logs, and no Mac ran: run the validation tier
  by hand after this. Every raw allocation in `src/core` was read: six
  places lost memory when a later call failed (`halla.c`,
  `random_forest.c`, `ancombc.c`, `dataset.c`, two in `moxi_read.c`),
  all mended; a new ctest `core_exits` repeats 1,277 calls refusing each
  allocation in turn and counts live blocks itself. `fixed_math.h`'s
  comments carry the measured figures. Seen, not changed: `ell_cross()`
  in `euler.c` can take `sqrt()` of a slightly negative number.
- **2026-12-30: results determined; eight more functions native (299);
  moxi 0.3 specified.** Two workers, merged together.
  *Determined* ([perturbation.md](perturbation.md), "Mended"): NA wins
  over NaN in every family (125 violations to 0); `conqur()`,
  `conqur_tune()`, `coda_lasso()`, `coda_lasso_pairwise()`, `corncob()`,
  `edger()`, `edger_lrt()` no longer move on ordinary data; aliased
  designs are an input error in the count models (`ancombc()` and
  `ancombc2()` too, new) and still `NaN` with a warning in least squares;
  a pseudocount over 1,000 times the largest count is an error. Of 90
  functions that moved under last bits, 18 do. `native_stored_differ()`
  is a test again on every platform: 1e-9, with ten functions at 1e-8 to
  1e-4, listed there, and one `secom_dcor` case only on this machine;
  1,202 stored outcomes (0.9%) made again. Bugs mended on the way:
  `conqur`'s simplex cycling on ties, `gower`'s range by where the NA was,
  `forward_select` stopping on rounding, `ancombc` W = -4e15 for exact
  fits. **For the owner:** presence metrics give `NA` for a missing count
  (they counted it as present); `ancombc()` refuses aliased designs;
  `deseq2()` centres a date covariate, unlike DESeq2. (All three kept,
  the owner, 2026-12-30.)
  *Native* ([core_remaining.md](core_remaining.md)): `geo_dist()`,
  `dbmem()`, `moran_i()`, `beta_partition()`, `beta_partition_multi()`,
  `subject_summary()`, `composition_power()`, `da_sensitivity()`, the
  same bits as the R code but `moran_i()` (1.1e-14, the core's sums).
  Left to R: `alpha_gam()`, `ord_surface()` (mgcv), `split_run()`;
  `coda_dendrogram()` can move with the plots. *moxi:* format 0.3 (roles
  of an axis, structural keys, related tables, `samp_category`) is in
  moxi's specification and plans (`cmmr/moxi` `03cef15`), not
  implemented; [moxi_related_tables.md](moxi_related_tables.md). The
  validation tier on GitHub passes on Linux and Windows at `2d5071b8`;
  on macOS, where it had never run, five files fail (`test-cli.r` 318
  checks) and are being read.
- **2026-12-30: tied eigenvalues; first validation run off this machine.**
  The stored-outcome test failed on GitHub for 14 `dbmem()` cases
  (regular layouts tie eigenvalues, so rounding chose the axes), and every
  ordination had the fault. One rule, `lz_tied_axes()` in `lanczos.c`
  ([perturbation.md](perturbation.md), "Tied eigenvalues"): eigenvalues
  within 1e-13 of the largest (times sqrt(n/100) above 100 samples) are
  tied, and their axes are laid down by the samples in order. 36 stored
  outcomes made again. Also mended: `lanczos()` losing orthogonality with
  more than 4 axes among many ties, `dca()` iterating past convergence,
  `core_occupancy()` ordering tied features by rounding, `sqrt(NA)` on
  Windows with R 3.6 (`call_curves.c`). Four validation tests asked for
  R's long doubles, which arm64 macOS lacks; found with R built
  `--disable-long-double`. Not yet confirmed on a real Mac or Windows.
  Open: neighbours that tie but for rounding (`isomap()`, `knn.c`);
  `tsne()`, `largevis()`, `pacmap()` on symmetric data; near-ties.
- **2026-12-30: the C program draws PDF and PNG.** `fig_draw()`
  (`figure_draw.c`) places every mark once and calls a pen; SVG is one
  pen, and `src/cli/figure_pdf.c`, `figure_png.c`, `letters.c` are two
  more, written from the formats' specifications, with a subset of Arimo
  in the program (+106 kB; nothing of it in the R tarball). 705 figures:
  PDF within 0.013 pt of the SVG, PNG ticks within 0.11 px. Two SVG faults
  mended on the way (network labels over their nodes, `plot_circos()`
  arcs), and the same label fault in Python. No command added: the 25
  functions the C program lacks are those not yet native. Also today:
  the owner keeps `NA` for presence metrics, the aliased-design error and
  `deseq2()`'s centring; the validation tier passes on every platform
  that ran at `860c8b31`; moxi 0.3 is implemented in moxi (library
  0.6.0: no event axis, a flags byte, sparse matrices without a bitmap),
  and mieco's sync to it is under way.
- **2026-12-30: mieco on moxi library 0.6.0, format 0.3**
  ([core_moxi.md](core_moxi.md), section 5). A missing cell of any stored
  form reaches a function as `NA`; all 620 `.moxi` files written again. A
  file's `subject_key` and `time_key` stand for `subjects`, `states` or
  `time` where a function requires them (the volatility family, `ctf()`,
  `nmit()`, `principal_response_curves()`, `subject_summary()`), and
  `samp_category` for `neg` in `decontam()`; a given argument wins.
  `mieco convert --keys`; Python's `Dataset(keys=)`. Not given a default:
  optional `subjects` of the paired tests, where `NULL` means unpaired.
  No `write_moxi()` in R yet.
- **2026-12-30: the core writes PDF and PNG** ([core_plots.md](core_plots.md)).
  This replaces what the entry above says of `src/cli/`: the writers are
  `src/core/figure_pdf.c`, `figure_png.c`, `figure_letters.c`, and the font
  (Arimo, Apache-2.0, 42 kB gzipped) is C source, `figure_font.c`, written by
  `data-raw/figure_widths.py`; the `.ttf` files are gone. One entry,
  `.figure_file(figure, format, dpi)`. The R command line writes SVG, PDF and
  PNG by it on no device (no cairo), byte for byte as the C program does, so
  its colours take CSS's names; Python's `Figure.save()` needs no matplotlib
  for the three formats (PNG at 150 dpi); Galaxy and nf-core offer all three.
  R's `plot()` still draws on R's devices; an exported `save_plot()` is open
  decision 2 of `core_plots.md`. The R tarball grew 63,395 bytes, to
  5,861,794 with vignettes (limit 10,000,000).
- **2026-12-30: `save_plot()`, and more symbols.** R has
  `save_plot(x, file, type, width, height, dpi, format, ...)`: the core's
  PDF, PNG or SVG of a result's plot, with R's names of colours (decision 2
  of [core_plots.md](core_plots.md), the owner's). The font has some 90 more
  characters of scientific text (12 kB); what Arimo lacks stays boxes with a
  warning (proportional to, element of, union, much less/greater, tilde
  operator, dot operator, check mark, double arrows, nabla). The owner:
  keep Arimo; no system fonts and no choice of engine in Python's
  `Figure.save()`, since `fig.draw().savefig()` is matplotlib's way.
- **2026-12-30: tied neighbours** ([perturbation.md](perturbation.md),
  "Tied neighbours"). Distances within 1e-13 (`MI_TIE`) tie, the first
  sample wins: `knn_from_dist()`, so `isomap()`, `largevis()`, `pacmap()`,
  `umap()`, `diffusion_map()`. 98 stored outcomes of `native_embed.rds`
  again, each with a near-tie. `ell_cross()` in `euler.c` mended. *Left:*
  `tsne()` moves with any last bit of its distances (exact gradient below
  500 samples): rounding the distances to single precision would settle it
  and change every layout once; the owner's to decide. `phate()`, and
  `umap()` on grids, as before.
- **2026-12-30: the owner's decisions of the day, built.**
  *Key defaults* ([core_moxi.md](core_moxi.md), section 5): subject, time, batch and negative controls from what a moxi
  file says, for every argument that they fit, off unless turned on; `study_keys.c`. *Ties of linkage clustering* have a
  rule ([core_hclust.md](core_hclust.md), "Ties"). *`mantel_regression()`* takes any number of terms
  (`mi_scan_t` and the scope's added names are allocated). *`da_sensitivity()`*: `zeros` beside `pseudocount` when one of them is
  varied, in the check that the command line, `mieco_check()` and `mieco_resolve()` share. *R 4.0* is the oldest R
  (3.6 before); the workarounds for 3.6's compiler on Windows stay, as they cost nothing. Decided, with nothing to build: writing a moxi file of a study in R is left to
  the moxi package.
- **2026-12-30: the owner's decisions of the day, carried out.** R 4.0 is
  the oldest R (R 4.0.5 runs the build tier). Key defaults
  ([core_moxi.md](core_moxi.md); `src/core/study_keys.c`,
  `?mieco_key_defaults`): `subject_key`, `time_key`, `batch_key` and
  `samp_category` fill arguments only when switched on
  (`MIECO_KEY_DEFAULTS=1`, `options(mieco.key_defaults = TRUE)`,
  `mieco.options.key_defaults = True`, `--key-defaults`); each use is said
  and recorded; a given argument wins. Ties in linkage clustering
  ([core_hclust.md](core_hclust.md), "Ties"): within 1e-12 of the largest
  distance, the cluster that begins first merges first; four stored outcomes
  again. `mantel_regression()` without its 36-term limit; `da_sensitivity()`
  takes `zeros` with `pseudocount` everywhere (left: no way to say `NA`
  among varied settings on the command line). moxi: `batch_key`, an axis
  opts out of a key, no tags, no dual indexing; its design document is by
  topic now.
- **2026-12-30: `tsne()` rounds its distances to single precision** (the
  owner's decision; [perturbation.md](perturbation.md), "t-SNE's
  distances"), so a last bit of a distance no longer gives another layout.
  Every layout changed once: 115 stored outcomes of `native_embed.rds`, 5
  of `native_wrappers.rds`. *Left:* a distance within a last bit of halfway
  between two single numbers (about 4 in 1e9 per last bit); `umap()` on
  grids, `phate()`.

- **2026-12-30, `mieco predict`.** The command is in the C program and in `mieco_cli()`, over the
  core's `.predict`, for the results of `random_forest`, `coda_lasso`, `coda_lasso_pairwise`,
  `elastic_net`, `splsda` and `diablo`; its flags are the R method's arguments, and both programs
  write the same bytes. `feature_volatility()`'s forest arguments are flags, named arguments in
  Python and options of the Galaxy tool. `predict` answers `mieco_schema("predict")` by name but is
  not among `names(mieco_schema())`, which stay the exports. Found and not fixed: `predict()` pairs
  the new samples' `data` by position, not by name; the C program's `diablo` refuses moxi files as
  blocks; a covariate of another type than in the fit gives a misleading error; Galaxy's
  `max_features` takes only numbers. The same day, the example of `?mieco_key_defaults` called a
  function that is not exported and failed R CMD check everywhere: it now uses `mieco_cli()`.

- **2026-12-30, the small functions and the follow-up of `predict`.** `alpha_table()`, `da_table()`,
  `split_level()`, `methods_text()` and the 14 `list_*()` are native (317 native functions): see
  [core_remaining.md](core_remaining.md), "The small functions". `predict()` matches the covariates of
  new samples by name, as the fit does, and refuses a sample without a row (it paired by position and
  said nothing); a covariate of another type is named in the error; the C program takes moxi and BIOM
  files as the tables of `diablo`, `diablo_tune` and `rpca_joint`; Galaxy's `max_features` takes the
  words its help offers. The R 4.0 jobs of CI take their packages from a set day, since the newest
  `fs` and `rappdirs` need R 4.1. Found and not fixed: `max_features` as a mix of numbers and words
  in the C program; `predict(given = <moxi object>)` in R; "Not found in `data`" when the column is
  missing from `given`.

- **Seven loose ends (2026-12-30).** `da_sensitivity()` takes `NA` among the
  values of a setting on the command line (`--pseudocount NA 0.5 1`), and
  `mieco_check()` accepts it; `--max_features 0.3 sqrt` is taken by both
  programs; `predict(given = )` takes a dataset object, and a missing column
  or row is reported for the argument that was used; the C program writes
  the methods paragraph into its result files; figures no longer depend on
  the locale (the times sign is always drawn); no arithmetic on a null
  pointer in `distance_decay.c`. `json_string()` refuses text that is not
  UTF-8 on R 4.0 as well. Left: `figure_png.c:540` stops clang's sanitizer
  (harmless), no CI job builds with clang's sanitizer, Python's
  `random_forest(max_features=[0.3, "sqrt"])` is refused, `given = <moxi
  object>` when fitting, and Python's `Result.save()` writes no methods
  paragraph.

- **moxi's library 0.7.0: axes without roles (2026-12-30, the owner).** An
  axis has a flag for features in place of a role, the first axis is the
  samples', and the keys for subjects and batches may refer to any axis.
  `read_moxi()` gives `feature` for each axis; which axis holds the subjects
  is told by the refs (`mi_moxi_is_subjects()`). Every `.moxi` file was
  written again; files written with roles are no longer read.

- **The five that draw a table (2026-12-31).** `plot_abundance()`,
  `plot_composition()`, `plot_ternary()`, `plot_frequency()` and
  `coda_dendrogram()` are native (322 native functions): Python returns the
  figure with the table as `.table`, and both programs take `--plot`, with
  the table by `--out`. `tests/full/expected/native_drawn.rds` holds 9,229
  calls of the old R code. No Galaxy or nf-core tool for them yet (an open
  decision in `plans/core_plots.md`). Found: on Arm under QEMU the
  out-of-memory walk of `test_core` reports leaks in `.convert()` and
  `.write_result()`, also before this work.

- **The `match_*()` functions, and nine leftovers (2026-12-31).** The ten
  `match_*()` are native, with commands in both programs (the contract had
  said that they have none; the owner keeps them, 2026-12-31).
  `tests/full/expected/native_match.rds` holds 4,072 calls of the old code.
  A dataset object as `given` when fitting; `Result.save()` of Python writes
  the methods paragraph; `list_metrics(val = "list")` has logicals; Python
  takes `max_features=[0.3, "sqrt"]`; the least numpy, pandas, SciPy and
  matplotlib are stated and tested by a job; a job builds with clang's
  sanitizers. A log axis with a limit of 0 has no ticks: it was undefined
  behaviour that ended the process on macOS. Still R only: `alpha_gam()`,
  `ord_surface()` (mgcv), `split_run()`, `blas_threads()`. Left: `umap()` on
  grids and `phate()` still move. (Since done: `match_metric("Chao1")`,
  `match_norm()`'s `negative`, moxi's `mx_delete()` on Windows.)
- 2026-12-31: Static release binaries, a Nix flake and an Apptainer image: not
  now (the owner, 2026-12-31); binaries once development settles. BioContainers
  will have images once mieco is on bioconda.

- **`umap()`, `phate()` and `largevis()` are settled (2026-12-31).** Neither moved between
  runs or numbers of threads; the last bits of the distances chose the layout. `umap()`'s
  spectral and PCoA starts and `largevis()`'s PCoA start are taken in steps of 2^-12, and
  `phate()`'s potential distances in steps of 2^-30 (`plans/perturbation.md`). Every layout
  from those starts changed once. Notes above that say these two still move are of before
  this. Left: `mds()` and `nmds()` move on symmetric inputs (a cube, equal distances); what
  rounding would change for them is being measured before anything is done. Also since
  2026-12-31: QIIME 2 has the five that draw a table as visualizers; Galaxy and nf-core
  have tools for them; static binaries, a Nix flake and an Apptainer image are not for now.

- **Since 2027-01-01.** The block Lanczos solver no longer stalls on a nearly low-rank table
  (`phate()` with a given `t`, `pcoa()` of distances written with 9 or 10 digits). `mds()` and
  `nmds()` are settled by a narrow rule: `nmds()`'s tie tolerance is 1e-13, and distances
  are taken in steps of 24 bits only when the table has a symmetry; tables without one keep
  their bits. `mieco convert` keeps what a moxi file holds and copies its blocks; a step of
  mieco's records citations, inputs, environment and duration (the duration is left out when
  `SOURCE_DATE_EPOCH` is set: the owner). Files of one study from R, Python and the C
  program have the same content, not the same bytes.

- **2027-01-01, moxi 0.8.0: no structural keys, the axis `samples`, the first matrix.** The owner
  withdrew `subject_key`, `time_key` and `batch_key` from moxi ("more trouble than they're worth"),
  so mieco's key defaults are gone everywhere: `mieco_key_defaults()`, `MIECO_KEY_DEFAULTS`,
  `options(mieco.key_defaults)`, `--key-defaults`, `convert --keys`, Python's `mieco.options`,
  `Dataset(keys=)` and `save(keys=)`, and `study_keys.c`. Arguments such as `subject`, `time`,
  `batch` and `neg` are always given by the caller. Every earlier entry of this file that
  describes key defaults is history. mieco writes the sample axis as `samples` and its own
  feature axis as `features`, sets no default matrix unless asked, and reads the first matrix of
  a file that names none. A text column of a result's table links to the axis that the samples'
  column of the same name refers to. All stored .moxi files were written again by their scripts.

- **2027-01-02, moxi 0.10.0: one set of names in a file.** Axes, matrices, trees and hierarchies
  share their names now, whatever the case of the letters A to Z, and so do the fields of one owner;
  moxi's library refuses any other file, when it writes and when it opens one. 51 of the 659 stored
  files were such: every ordination, whose matrix and axis of components were both `pcoa`, and
  `example.moxi`. So:
  - The matrix of a result keeps the result's name, and an axis made for it is called `NAME_rows` or
    `NAME_cols`, as moxi's own program has it: `pcoa_cols` was `pcoa`, and `NAME_columns` is `NAME_cols`
    everywhere.
  - Every name that mieco gives goes through one function, `mi_moxi_own()` (`moxi_write.c`), which knows all
    names of the file: what is taken gets `_1`, `_2`, .... It never gives `samples` or `sample`, nor
    a name that ends with `_attached_rows` or `_attached_cols`. In a study of plain objects the matrix has the first
    choice, as its name is the caller's: `features`, `taxonomy` and `phylogeny` give way.
  - One style of suffix everywhere in a file, `_1`, `_2`, ... (the owner, 2027-01-01): objects, metadata columns,
    the columns of a result and ranks, without regard to case. The same when a file is read and two columns of
    one table would have a name. Metadata given beside a file take the place of
    a column whose name differs by case alone.
  - Of several trees or classifications of the features, none with the usual name, the first is used, with a warning that
    names it. None was. Files of moxi's program call them `tree1`, or by the name of a file.
  - `print()` of a moxi object has the form of moxi's package, which is that of `moxi info` now.

  All stored files were written again by their scripts. Details and what is left: [core_moxi.md](core_moxi.md), 9.

## Where the samples are (decided 2026-12-25, the owner)

Two conventions exist, and each keeps its place.

- **In memory, in every binding: samples in rows.** A matrix given to or
  returned by an R or a Python function is samples by features, as
  vegan, `dist()`, scikit-learn, scikit-bio, pandas and AnnData have it,
  and as one row a sample of metadata lies beside it. `margin = 2` says
  otherwise, as now. Storage is no reason to turn it: a NumPy array of
  samples by features has each sample's values together, which is what the
  core wants, and goes in without a copy; R's is turned on the way in (the
  counts node's `.margin`).
- **Files and containers follow their format.**
  - BIOM, in its three forms, is observations by samples: the text table;
    JSON's `rows` (observations) and `columns` (samples), `shape` in that
    order; HDF5's `observation/` and `sample/` groups. A reader of BIOM,
    and of a SummarizedExperiment or a phyloseq object (which records
    `taxa_are_rows`), takes the orientation from the format or the
    object and never asks.
  - **A plain table of text on the command line has features in rows and
    samples in columns by default** (what pipelines write), and a flag
    says otherwise.
  - A table written back has the orientation that the input had.
- **A check:** with metadata, the samples' names are looked for on both
  sides of the table, and a table with them on the side that wasn't said
  stops the command with a message that names the flag.

This closes [cli.md](cli.md)'s open decision 2, the other way from what
was recommended there: the R-backed program still takes samples in rows
by default, and is to be changed. Nothing changes in the R or Python
functions.

## What lies ahead (2026-12-25)

The owner's instruction: everything that can be goes into the core; up to
three workers at a time; merged and pushed as each is done; GitHub's runs
watched. A package below is one worker's task; its plan file is named
when it starts. The order within a group is the order of starting, and a
package waits only for what its line names.

**Running:** the noncentral t and F with the leftovers (A3, A4); random
numbers (A2); the C program's second stage (D1: metadata, moxi, BIOM as
JSON, the faults). B1 and B2 wait for A2 and A4, which are in their
files (rarefaction draws; `da_ttest()`'s speed).

### A. What every native function needs

1. **The frame for data**: metadata natively (`data`, columns by name,
   factors by the unified rules, `groups`, `subjects`, `strata`, `split`,
   the rule for missing values), the taxonomy and `rank`, results that are
   data frames with their attributes, and the classes of conditions for
   them. Without it only functions of a table and a tree are native. First.
2. **Random numbers**: one generator in the core with the same stream in
   every binding, for permutations, rarefaction and bootstraps; what R's
   `set.seed()` means for it is settled there. Survey first: some kernels
   have their own already.
3. **The noncentral t and F** (clean room), for `alpha_power()`.
4. **Leftovers** in one package: five kernels' own quantile
   (`linda.c`, `niche_breadth.c`, `norm_css.c`, `secom.c`, `ebayes.c`);
   the last calls of `cross_assoc.r` and `coda_dendrogram.r`; `m3_glm()`'s
   own IRLS; `cross_assoc()`'s unchecked `clust`; the nine functions that
   the switch made slower (`neutral_model()`, `coinertia()`, `da_lm()`
   first); `R/`'s own `sum()`, `mean()`, `%*%`, `dist()`, `cor()` where a
   result of a function depends on them.
5. **`mieco_schema()`, `mieco_check()`, `mieco_resolve()` natively**, from
   `schema.json`, for atima and for every binding (after A1). Built:
   [core_schema.md](core_schema.md).

### B. The functions, family by family (each after A1; parity with R's to the bit, errors and warnings too; exposed in Python as it lands)

1. Tables: rarefaction, normalizations, transforms (clr and kin), zero
   replacement, filters, roll-up by rank.
2. Tests of alpha diversity and of features: `alpha_wilcoxon()`,
   `alpha_ttest()`, `alpha_kruskal()`, `alpha_cor()`, pairwise tests and
   letters, `da_wilcoxon()`, `da_ttest()`.
3. Ordination: PCA, PCoA, NMDS, CA, RDA, CCA, db-RDA, CAP, DCA, DPCoA,
   Procrustes, co-inertia, biplots' scores and ellipses.
4. Tests of distances: PERMANOVA, ANOSIM, dispersion, Mantel and its
   kin, bioenv, distance decay, MiRKAT.
5. Linear models: `alpha_lm()`, `da_lm()`, random effects, `backward_select()`,
   `vif()`, variance partitioning, CLME.
6. Differential abundance by counts: the DESeq2, edgeR, limma,
   metagenomeSeq, corncob, ANCOM and ANCOM-BC, LinDA, MaAsLin, ALDEx-like,
   LEfSe families.
7. Associations and networks: SparCC, SPIEC-EASI, SECOM, proportionality,
   cross-association, HAllA, network roles and null models.
8. Phylogeny: PhILR, phylogenetic signal and structure, Hill numbers on
   trees, rooting and pruning, the tree's layout.
9. Community ecology: indicator species, SIMPER, neutral model, iCAMP and
   assembly processes, TITAN, nestedness, niche breadth, core and shared
   features, accumulation and rarefaction curves, coverage.
10. Embeddings and learning: t-SNE, UMAP-like (PaCMAP, LargeVis, PHATE,
    diffusion maps), random forest, elastic net, PLS-DA and sPLS-DA, LDA,
    DIABLO, community typing, source tracking.
11. Longitudinal and the rest: volatility, PRC, batch correction,
    decontam, dysbiosis scores, percentile normalization, QMP.
`alpha_gam()` and `ord_surface()` are mgcv's and stay R's, unless the
owner wants a smoother in the core.

### C. Plots

1. The display list: what a plot is (marks, scales, guides, text) as a
   node, made by the core for one plot family first (ordination scatter).
2. R's renderer of it (grid, replacing that family's R code), then
   Python's (matplotlib), then SVG and PDF written by the core for the C
   program.
3. The other plot families, a few per package.

### D. Bindings and where tools run

1. The C program's later stages: metadata and data-frame results (after
   A1), BIOM as JSON, moxi files, figures (after C2), then retiring the
   R-backed program.
2. Python: data frames in and out (pandas optional), every native function
   as it lands, a `mieco` entry point, wheels for release.
3. Bioconda recipe; Galaxy tools from the schema; an nf-core module;
   the QIIME 2 plugin.

### E. Before a release

Neutral fixtures (no `.rds` needed outside R); the tarball under CRAN's 5
MB; the guides and help for three bindings; the open decisions of
[cli.md](cli.md) and this file.

**Next to start, as workers come free:** A1, then A2 and A3+A4, then B1
and B2 with A5, and so on down B; C1 starts once A1 is in.
