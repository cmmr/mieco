# The command-line program in C

**Status:** first stage built (2026-12-25). Part of
[core_library.md](core_library.md). [cli.md](cli.md) is the contract, of
this program and of the one on R; [core_call.md](core_call.md) says how a
function runs natively.

**The owner's decision:** the program that users install is a C executable on
the core library, with no R and no Python. The program on R (`mieco_cli()`,
`exec/mieco`) stays, as the one that has every function, until the core has
them all. Both follow one contract and one set of tests.


## Layout

| What | Where |
|:--|:--|
| The program | `src/cli/`: `main.c` (a command, its errors and status), `args.c` (words to a job, call records), `run.c` (inputs, the call, outputs), `schema.c` (checks of arguments), `help.c`, `files.c`, `gzip.c`, `md5.c` |
| What it knows of the functions: flags, types, limits, choices, defaults, help | `src/cli/schema_data.c`, written by `data-raw/cli_schema.r` from `mieco_schema()` |
| Readers and writers that every binding can use | `src/core/`: `text_table.c` (tables of counts, distances, trees; results as tables), `json.c`, `result_file.c` (nodes), `text_out.c` (numbers, JSON strings, UTF-8) |
| ... by name, for the bindings: `.read_table`, `.read_tree`, `.read_json`, `.read_result`, `.write_table`, `.write_node` | `src/core/call_text.c` |
| Tests without R | `src/cli/tests/run_cases.py` and `cases.json` (written by `data-raw/cli_cases.r` from the program on R), run by CTest |
| Tests beside R's program | `tests/full/cli_c.r`, `test-cli_c.r` of both tiers, with `MIECO_CLI` naming the program |
| Tests of the readers against R's | `tests/full/core_text.r`, `test-core_text.r` of both tiers |

R never compiles `src/cli/`: its Makevars list objects by name, from `src/`
itself and `src/core/SOURCES`, and `.Rbuildignore` leaves the folder out of the
tarball.

- **A file's bytes are the binding's, its text is the core's.** Opening,
  gzip, MD5 and renaming are in `src/cli/`; the core's readers take text and
  give nodes, and its writers give text to a function that the binding passes.
- **One command is one guarded call of the core** (`MI_GUARD()`), which runs
  the function with `mi_call()` inside. `mieco_call()` has a guard of its own,
  and the core's lock is not to be taken twice. So all of the program's memory
  is `mi_alloc()`'s, and all errors take one way out.
- **Tables are turned as they are read**, so the core gets samples in rows,
  as R's functions do. (`.margin` gives the same results, but messages that
  name rows for columns.)


## Building

`cmake -B build && cmake --build build` makes `build/mieco`; `cmake --install
build` puts it in `bin/`. `-DMIECO_CLI=OFF` leaves it out, as the Python
package's build does.

| | Size (stripped) | Needs at run time |
|:--|:--|:--|
| Linux x86-64 | 0.78 MB (0.74) | `libc`, `libm` |
| Linux x86-64, `-DMIECO_CLI_STATIC=ON` | 1.9 MB (1.8) | nothing |
| Windows (MinGW-w64; always static) | 1.3 MB | `KERNEL32.dll`, `msvcrt.dll` (UCRT's with a UCRT toolchain) |
| macOS | not built here | `libSystem` |

**Static on Linux is to be asked for,** since not every machine has a static
glibc, and the sanitizers refuse one. A release's file for Linux should be
built with it.


## What the first stage covers

The parts of [cli.md](cli.md), and where they stand:

| Part of the contract | |
|:--|:--|
| `mieco <function>`, `run`, `check`, `--help`, `help <function>`, `--version` | yes, for the 93 native functions |
| Words, values, `NULL`, `file::part`, unknown flags and the nearest one | yes |
| `--out`, `--part`, `--result`, `--call`, `--cpus`, `--null`, `--messages`, `--samples`, `--tree.underscores` | yes |
| Exit status, messages as text and as JSON, with class, `arg`, `samples` | yes |
| Tables of counts (BIOM's text too), distances, trees, result files; gzipped input and output | yes |
| Call records, and a file that is gone made again from its record | yes |
| Complete or absent: a file is renamed when done, a link stays a link | yes |
| `methods` in a result file | left out (below) |
| Moxi files | no: status 3 |
| `--plot` | no: status 3; `--plot.*` without it is the contract's status 2 |
| `mieco schema` | no: status 3 |
| Metadata (`--data`, column types), values per sample, several tables | no native function takes them, so there is no reader yet |
| Newick as output | no native function returns a tree |
| The other 294 functions | status 3 |

**What it says for what it lacks:** status 3, with the class
`mieco_cli_unsupported` that the contract's program has for "can't be done
here", and a message that names the program on R:

```
mieco: error: This program, which needs no R, can't run permanova() yet: use mieco's R package, whose program runs it (`system.file("exec", "mieco", package = "mieco")`).
```


## Where the two programs differ

By design; the tests take the first two out before they compare.

1. **`methods`** is not in this program's result files. The paragraph says
   "with the R package mieco (version ...) in R 4.3.3", which is not so here,
   and its sentences are R's. (A result file written in Python has none
   either; every reader takes it as optional.)
2. **The help's last part** has no flags for figures and metadata, and
   `mieco --help` lists the functions that this program runs. The part that is
   the function's own is the same.
3. **The bytes of a `.gz` file**: the text inside is the same.
4. **Damaged gzip** is an input error. **R reads what comes before the damage
   and says nothing**: a table cut short in a transfer gives the results of its
   first rows, with status 0. R's program should refuse it too.
5. **Files compressed with bzip2 or xz** are refused; R's connections happen
   to read them. The contract has gzip alone.
6. **A result file with a data frame** where a table of counts is wanted is
   refused. No function of mieco's returns one that would be.

And where R's program has a fault, which this one doesn't share (none is fixed
here, as another worker had these files):

- `--tree.underscores` without a value does nothing: `values()` gives
  `character(0)`, not `NULL`, so the default `true` is not taken, and the
  record has `"underscores": []`. (`--tree.underscores true` works.)
- `ace --cutoff 1e10` ends R with a segmentation fault (the kernel's
  `cutoff` as an int); here it is an input error.
- A table with a `#q2:types` line and no row, or a BIOM table with no column
  but the taxonomy, stops in `matrix()` with status 1 and R's words.
- `--null tree --taxa_dm file` is refused as if `tree` were given.
- `--part matrix` of a table with a sample named `id` lacks its column
  (`id_frame()`).
- Three samples with `clust`: `--out` has a column `order`, since the order of
  three samples has as many values as they have distances. **This program does
  the same**, since the table is the contract's: to be fixed in both.


## Provenance

All of it is mieco's own: R code of this repository translated, or written
from public descriptions. Nothing is vendored, so `inst/COPYRIGHTS` and
`DESCRIPTION` don't change.

| File | From |
|:--|:--|
| `text_table.c`, `text_out.c`, `json.c`, `result_file.c`, `call_text.c` | `R/cli_files.r`, `R/cli_json.r`, `R/as_data_frame.r`, `R/read_tree.r`; well-formed UTF-8 by the table of the Unicode Standard |
| `args.c`, `run.c`, `main.c`, `help.c`, `schema.c` | `R/cli*.r`, `R/mieco_schema.r`, `R/mieco_resolve.r`, `R/norms.r`, `R/utils.r` |
| `md5.c` | the text of RFC 1321, sections 3.1 to 3.5, not its appendix's program, whose licence is RSA's |
| `gzip.c` | the text of RFC 1951 and RFC 1952; no zlib code |


## How it is held to the contract

- **`test-cli_c.r`, build tier** (242 comparisons): each of the 241 commands of `cli_cases()` through both programs, on the same files: status, standard
  output, every line of the standard error, every byte of every file. Without
  `MIECO_CLI` only the generated files are checked: they must not be stale.
- **Validation tier** (5,584): random tables and trees of 2, 9 and 60 samples,
  every function with every norm and clustering, and 600 damaged files.
- **`run_cases.py`**, by CTest on every platform of `core.yaml`: the same
  commands against what R's program gave, then what only this program says,
  gzip of other writers, and 39 bad files in four places each. Off x86-64
  Linux, numbers may differ by 1e-12.
- **`test-core_text.r`**: the readers against R's, 335 and 19,539 comparisons.
- **CI:** `core.yaml`'s jobs run CTest and list the program's libraries; the
  job `program` builds a static one and runs `test-cli_c.r` beside R.

**When a function becomes native:** run `data-raw/cli_schema.r` and
`data-raw/cli_cases.r` with the package installed (the tests say so). A
function whose arguments or result are of a kind that the program has not seen
stops the first script, with what is missing.


## What is left, in order

1. **Moxi files.** `src/moxi/moxi.c` is plain C with Zstandard, unpacked from
   the tarball as Makevars does: a reader to nodes is `moxi_r_read.c`'s work
   without R.
2. **Metadata**, once a native function takes `data`: `cli_frame()`'s column
   types are about 100 lines, on `text_table.c`, which keeps `#q2:types`.
   With it, the check of the samples' side against the metadata.
3. **Result tables of other kinds** (tests, ordinations), a kind at a time in
   `mi_out_result_table()`, with the functions that make them.
4. **`methods`**, when `methods_text()` is in the core, with words for a
   program that is not R.
5. `mieco schema`: `schema.json`, compressed in the program or beside it.
6. Figures, with the core's plots.


## Open decisions

For the owner, each with a recommendation. The code does what is recommended.

1. **A static build for Linux by default?** *No, but for releases yes* (see
   "Building").
2. **Two programs named `mieco`.** Someone with both has two on the `PATH`.
   *Keep one name, and let this program run R's for what it lacks only when
   asked:* a silent fallback would make results depend on what is installed.
3. **Should the program on R give `ace`, `shannon` and the rest to the core
   too?** *Not needed:* the comparison is the more useful while they are two.
4. **Python's own readers** (`python/mieco/_file.py`, and no `read_tree()`)
   could be the core's now, by name (`.read_result`, `.read_tree`). *Yes, for
   trees first*, which Python lacks.


## Progress

- 2026-12-25: the first stage. Compared with the program on R of main's commit
  a96a254 (`--samples`): no difference but those listed above. Run here on
  Linux x86-64 (gcc and clang, the address, undefined and thread sanitizers,
  valgrind), as an aarch64 program under QEMU and as a MinGW-w64 one (msvcrt)
  under Wine; not on macOS, nor on Windows itself, nor `core.yaml`'s new steps.
  67,000 files with random damage, under the sanitizers: two overflows of an
  int in the core's checks of a tree (now mended), and sparse tables that say
  they have 2 billion rows (now refused).
  800 samples of 3,000 features to a table of distances: half the time of the
  program on R.
