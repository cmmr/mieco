# The command-line program in C

**Status:** second stage built (2026-12-25): every native function runs, those
of sample metadata too. Part of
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
| The program | `src/cli/`: `main.c` (a command, its errors and status), `args.c` (words to a job, call records), `run.c` (inputs, the call, outputs), `schema.c` (checks of arguments), `help.c`, `files.c`, `md5.c` |
| What it knows of the functions: flags, types, limits, choices, defaults, help | `src/cli/schema_data.c`, written by `data-raw/cli_schema.r` from `mieco_schema()` |
| What `mieco schema` prints | `src/cli/schema_json.c`, by the same script: the entries as JSON, gzipped |
| Readers and writers that every binding can use | `src/core/`: `text_table.c` (tables of counts, metadata, values, distances; trees; results as tables), `moxi_read.c`, `gzip.c`, `json.c`, `result_file.c` (nodes), `text_out.c` (numbers, JSON strings, UTF-8) |
| ... by name, for the bindings: `.read_table` (`as` "matrix", "counts", "data", "values", "dist"), `.read_tree`, `.read_moxi`, `.read_json`, `.read_result`, `.write_table`, `.write_node` | `src/core/call_text.c` |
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
| Linux x86-64 | 1.65 MB (1.57) | `libc`, `libm` |
| Linux x86-64, `-DMIECO_CLI_STATIC=ON` | 2.7 MB (2.6) | nothing |
| Windows (MinGW-w64; always static) | 2.1 MB (1.6) | `KERNEL32.dll`, `msvcrt.dll` (UCRT's with a UCRT toolchain) |
| macOS | not built here | `libSystem` |

Before this stage it was 1.26 MB on Linux: moxi's reader with Zstandard's
decoder, the schema (22 kB, gzipped) and the new code are the rest.

**Static on Linux is to be asked for,** since not every machine has a static
glibc, and the sanitizers refuse one. It is for releases, whose file for Linux
is built with it, and not the default (the owner, 2026-12-25).


## What it covers

The parts of [cli.md](cli.md), and where they stand:

| Part of the contract | |
|:--|:--|
| `mieco <function>`, `run`, `check`, `schema`, `--help`, `help <function>`, `--version` | yes, for the 96 native functions |
| Words, values, `NULL`, `file::part`, `@file`, unknown flags and the nearest one | yes |
| `--out`, `--part`, `--result`, `--call`, `--cpus`, `--null`, `--messages`, `--samples`, `--tree.underscores` | yes |
| `--data` with `--data.categorical`, `.numeric`, `.levels`, `.missing`; values per sample (`@file::column`) | yes |
| Exit status, messages as text and as JSON, with class, `arg`, `samples`, `columns` | yes |
| Tables of counts (BIOM's text too), metadata, alpha diversity, distances, trees, moxi files, result files; gzipped input and output | yes |
| Call records, and a file that is gone made again from its record | yes |
| Complete or absent: a file is renamed when done, a link stays a link | yes |
| `methods` in a result file | left out (below) |
| `--plot` | no: status 3; `--plot.*` without it is the contract's status 2 |
| BIOM as JSON and as text; `mieco convert` | yes, through moxi's code ([core_moxi.md](core_moxi.md)); HDF5 is refused |
| Several tables (`diablo()`), wrappers (`da_test()`), ordinations | no native function takes them |
| Newick as output | no native function returns a tree |
| The other 291 functions | status 3 |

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
2. **The help's last part** has no flags for figures, and `mieco --help` lists
   the functions that this program runs. The part that is the function's own is
   the same.
3. **`mieco schema`** without a name gives the 96 functions, and a function that
   this program doesn't run is status 3.
4. **The bytes of a `.gz` file**: the text inside is the same.
5. **A result file with a data frame** where a table of counts is wanted is
   refused. No function of mieco's returns one that would be.
6. **A list as a column of groups** (a moxi file can hold one) is an input
   error; R's function ends with an error of `order()`'s
   ([core_call.md](core_call.md)).
7. **A moxi file with a block that decodes to more than 1 GiB** (R: 16 GiB), and
   any table of more than 2^31 - 1 cells, are refused.


## Provenance

All of it is mieco's own: R code of this repository translated, or written
from public descriptions. moxi's library and Zstandard's decoder (vendored
already, for `read_moxi()`) are now the core's, in `src/core/moxi/`.

| File | From |
|:--|:--|
| `text_table.c`, `text_out.c`, `json.c`, `result_file.c`, `call_text.c` | `R/cli_files.r`, `R/cli_json.r`, `R/as_data_frame.r`, `R/read_tree.r`; well-formed UTF-8 by the table of the Unicode Standard |
| `moxi_read.c` | `R/moxi_object.r`, `R/read_moxi.r`; the arrays' types as `src/moxi/moxi_r_read.c` (moxi, MIT) has them |
| `schema_json.c` | generated |
| `args.c`, `run.c`, `main.c`, `help.c`, `schema.c` | `R/cli*.r`, `R/mieco_schema.r`, `R/mieco_resolve.r`, `R/norms.r`, `R/utils.r` |
| `md5.c` | the text of RFC 1321, sections 3.1 to 3.5, not its appendix's program, whose licence is RSA's |
| `gzip.c` | the text of RFC 1951 and RFC 1952; no zlib code |


## How it is held to the contract

- **`test-cli_c.r`, build tier**: each of the 406 commands of `cli_cases()`
  through both programs, on the same files: status, standard output, every line
  of the standard error, every byte of every file. Without `MIECO_CLI` only the
  generated files are checked: they must not be stale.
- **Validation tier** (7,687): random tables and trees of 2, 9 and 60 samples,
  every function with every norm and clustering; 1,500 random calls of the tests
  of alpha diversity; and 1,200 damaged files (tables, trees, moxi, gzip).
- **`run_cases.py`**, by CTest on every platform of `core.yaml`: the same
  commands against what R's program gave, then what only this program says,
  gzip of other writers, and 43 bad files in seven places each. Off x86-64
  Linux, numbers may differ by 1e-12.
- **`test-core_text.r`**: the readers against R's, 487 and 25,539 comparisons.
- **CI:** `core.yaml`'s jobs run CTest and list the program's libraries; the
  job `program` builds a static one and runs `test-cli_c.r` beside R.

**When a function becomes native:** run `data-raw/cli_schema.r` and
`data-raw/cli_cases.r` with the package installed (the tests say so). A
function whose arguments or result are of a kind that the program has not seen
stops the first script, with what is missing.


## Second stage, as built

**The generators' rule is "is native".** What a function has that the program
has not seen stops `data-raw/cli_schema.r` with what is missing: a wrapper's
selector, another type or form of argument, a kind of rule, a result without a
table. No native function has a selector, so there is none to run yet.

- **Metadata** (`mi_table_text_data()`) is the node that
  [core_call.md](core_call.md) describes, with the contract's column types.
  Text stays text: only what is said to be categories and is numbers, or has
  levels given, becomes a factor.
- **The checks before a call** are `mieco_check()`'s, on the metadata of the
  samples that the input has: columns that are there, values of `--contrast`,
  the rules between arguments (now conditions in a table, not three special
  cases), and what a split can't give. Their messages are R's, word for word.
- **Tables of tests** are written from the result's data frame, and
  `mi_result_part()` finds `pairwise`, and `levels` of a split.
- **moxi**: `mi_moxi_read()` gives a matrix, its samples' metadata, and its
  features' tree and taxonomy as nodes, what `moxi_part()` takes from
  `read_moxi()`'s object. `read_moxi()` itself still makes R's lists with moxi's
  own file. The library is `src/core/moxi/`; both Makevars and CMake unpack
  Zstandard's decoder, CMake in the build folder. The Python package has it too.
- **gzip** is the core's (`src/core/gzip.c`), and R's program reads through it
  (`C_gunzip`): both refuse the same damage in the same words.

**Faults of R's program, fixed in both** with a case each in `cli_cases()`:

| Was | Now |
|:--|:--|
| a `.gz` cut short was read up to the damage, with status 0 | an input error; bzip2 and xz too, which only R read |
| `ace --cutoff 1e10` ended R | an input error, in `validate_cutoff()`; and the kernel's workspace is no larger than the largest count asks for, so 2^31 - 1 works |
| `--tree.underscores` without a value did nothing | it is `true` |
| `--null tree --taxa_dm file` was refused | `NULL` isn't given |
| `--part matrix` lacked the column of a sample `id`; a table written back that of a sample `feature` | there |
| a table of `#q2:types` alone, or of a taxonomy alone, stopped in `matrix()` | input errors that say so |
| a column `order` of three samples with `clust` | none, in `as.data.frame()` itself |
| values per sample from a file that lacks some samples: "must have exactly 2 levels" | the function's own message (`rule_holds()`: what is not known breaks no rule) |
| a tree with a tip without a name: "subscript out of bounds" | it is a tip like any other that no feature has (`validate_tree()`) |

**A last column `taxonomy`** of a plain table with samples in columns is left
out as under `#OTU ID` (the owner's decision; [cli.md](cli.md), "Count
tables"). One exception, by the contract's rule 5: where an argument takes
counts or a table of variables (`--y @file`), text makes a table metadata.


## What is left, in order

1. **Result tables of other kinds** (ordinations, tests of distances), a kind at
   a time in `mi_out_result_table()`, with the functions that make them.
2. **`methods`**, when `methods_text()` is in the core, with words for a
   program that is not R.
3. Selectors, lists of tables, formulas: with the first native function that
   has one.
4. Figures, with the core's plots.
5. **Result files as moxi files**, in place of JSON, once moxi holds them; the
   JSON readers and writers (`json.c`, `result_file.c`) go then.


## Decisions

Closed by the owner, 2026-12-25:

1. **A static build for Linux is for releases only**, not the default.
2. **Both programs are named `mieco`,** and this one never runs R's in silence:
   results would depend on what is installed.
3. **A last column `taxonomy` or `Consensus Lineage` is left out** when the
   samples are in columns.

Open, each with a recommendation. The code does what is recommended.

1. **Should the program on R give `ace`, `shannon` and the rest to the core
   too?** *Not needed:* the comparison is the more useful while they are two.
2. **Python's own readers** (`python/mieco/_file.py`, and no `read_tree()`)
   could be the core's now, by name (`.read_table`, `.read_moxi`,
   `.read_tree`). *Yes, for trees and moxi files first*, which Python lacks.
3. **`--part levels`** of a split: `as.data.frame()` has it, both programs refuse
   it, as the schema's `returns$parts` doesn't list it. *Add it to the schema*
   for functions with `split`, and both programs have it.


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
- 2026-12-25: the second stage. The two programs differ in none of the 406 shared commands,
  nor in 1,500 random tests of alpha diversity. Run here on Linux x86-64 (gcc
  and clang; the address and undefined sanitizers, also on 12,000 files with random damage:
  nothing), as an aarch64 program under QEMU and as a MinGW-w64 one (msvcrt)
  under Wine; not on macOS, nor Windows itself, nor in `core.yaml`,
  which needed no new step.
