# The command-line program in C

**Status:** third stage built (2026-12-26): every native function that has a
command runs (298 of the 299, 2026-12-30), whatever its arguments and its result, and
the figures that the core draws, as SVG, PDF and PNG ([below](#figures-as-pdf-and-png), 2026-12-30). Part of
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
| The program | `src/cli/`: `main.c` (a command, its errors and status), `args.c` (words to a job, call records), `run.c` (inputs, the call, outputs), `schema.c` (types of arguments, and the core's check of a call, [core_schema.md](core_schema.md)), `plot.c` (figures), `draw.h`, `letters.c`, `figure_pdf.c` and `figure_png.c` (PDF and PNG files), `fonts/`, `help.c`, `files.c`, `md5.c` |
| What it knows of the functions: flags, types, limits, choices, defaults, help | `src/cli/schema_data.c`, written by `data-raw/cli_schema.r` from `mieco_schema()` |
| What `mieco schema` prints, and the check of a call | the core's `src/core/schema_data.c` and `schema_*.c` ([core_schema.md](core_schema.md)) |
| Readers and writers that every binding can use | `src/core/`: `text_table.c` (tables of counts, metadata, values, distances; trees), `result_table.c` (every kind of result as tables, trees as Newick), `moxi_read.c`, `gzip.c`, `json.c`, `moxi_result.c` (result files), `moxi_write.c`, `text_out.c` (numbers, JSON strings, UTF-8) |
| ... by name, for the bindings: `.read_table` (`as` "matrix", "counts", "data", "values", "dist"), `.read_tree`, `.read_moxi`, `.read_json`, `.read_result`, `.write_result`, `.write_table`, `.write_tree`, `.result_parts`, `.read_distances` | `src/core/call_text.c` |
| Tests without R | `src/cli/tests/run_cases.py`, `figures.py` (PDF and PNG beside the SVG) and `cases.json` (written by `data-raw/cli_cases.r` from the program on R), run by CTest |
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
| Linux x86-64 | 7.0 MB (6.7) | `libc`, `libm` |
| Linux x86-64, `-DMIECO_CLI_STATIC=ON` | 8.0 MB (7.6) | nothing |
| Linux aarch64, static | 6.8 MB (6.4) | nothing |
| Windows (MinGW-w64; always static) | 7.3 MB (6.6) | `KERNEL32.dll`, `msvcrt.dll` (UCRT's with a UCRT toolchain) |
| macOS | not built here | `libSystem` |

At the second stage it was 1.65 MB on Linux. What was added is the core's: the
kernels of 180 more functions, and moxi's writer with Zstandard's compressor
(0.85 MB). The program itself is 0.8 MB, 0.55 of them the generated tables.

**Static on Linux is to be asked for,** since not every machine has a static
glibc, and the sanitizers refuse one. It is for releases, whose file for Linux
is built with it, and not the default (the owner, 2026-12-25).


## What it covers

The parts of [cli.md](cli.md), and where they stand:

| Part of the contract | |
|:--|:--|
| `mieco <function>`, `run`, `check`, `schema`, `--help`, `help <function>`, `--version`, `convert` | yes, for the 298 native functions (all but `read_tree()`, which has no command) |
| Words, values, `NULL`, `file::part`, `@file`, unknown flags and the nearest one | yes |
| Lists, sets of columns (`name=~formula`), several tables, a wrapper's method and its arguments | yes |
| `--out`, `--part`, `--result`, `--call`, `--cpus`, `--null`, `--messages`, `--samples`, `--tree.underscores` | yes |
| `--data` with `--data.categorical`, `.numeric`, `.levels`, `.missing`; values per sample (`@file::column`) | yes |
| Exit status, messages as text and as JSON, with class, `arg`, `samples`, `columns` | yes |
| Tables of counts (BIOM's text and JSON too), metadata, alpha diversity, distances, taxonomy, trees, moxi files, results of other functions; gzipped input and output | yes |
| Every kind of result as tables, with its parts and `levels` of a split; a tree as Newick | yes |
| Call records, and a file that is gone made again from its record | yes |
| Complete or absent: a file is renamed when done, a link stays a link | yes |
| `--plot x.svg`, with `--plot.*` | every plot of every kind of result (`CLI_FIGURES`: 237), as `.svg`, `.pdf` or `.png`, with `--plot.format` and `--plot.dpi` |
| `plot_*` on a result file (`mieco plot_scatter --x ord.moxi --plot fig.svg --groups site --data meta.tsv`), with `--out`, `--result`, `--call`, `check`, `--help` and `schema` | 43 commands: those of `plot_*` that draw a result. `plot_tree` of `lefse()`'s alone |
| `methods` in a result file | left out (below) |
| HDF5 | refused, as by the contract |
| The other functions: 25 that are not native ("What is left"), and 25 that have no command in either program | status 3 |

**What it says for what it lacks:** status 3, with the class
`mieco_cli_unsupported` that the contract's program has for "can't be done
here", and a message that names the program on R:

```
mieco: error: This program, which needs no R, can't run alpha_gam() yet: use mieco's R package, whose program runs it (`system.file("exec", "mieco", package = "mieco")`).
```


## Where the two programs differ

By design; the tests leave the first out of R's files, and take the second out before they
compare.

1. **`methods`** is not in this program's result files. The paragraph says
   "with the R package mieco (version ...) in R 4.3.3", which is not so here,
   and its sentences are R's. (A result file written in Python has none
   either; every reader takes it as optional.)
2. **`mieco --help`** lists the functions that this program runs. The help of a
   function is the same, to the byte (compared for all 341, 2026-12-30).
3. **`mieco schema`** without a name gives the functions that this program runs,
   and one that it doesn't is status 3.
4. **The bytes of a `.gz` file**: what is inside is the same.
5. **A list as a column of groups** (a moxi file can hold one) is an input
   error; R's function ends with an error of `order()`'s
   ([core_call.md](core_call.md)).
6. **A moxi file with a block that decodes to more than 1 GiB** (R: 16 GiB), and
   any table of more than 2^31 - 1 cells, are refused.
7. **`valencia()`** needs `--centroids`: VALENCIA's own are data of the R package.
   Status 3, with those words.
8. **Figures**: the plots that the core draws; anything else is
   status 3, before anything is computed. The two SVG files hold the same marks but not the
   same bytes: R's device writes letters as outlines. Text is measured by the
   core's tables, not the device's fonts, so margins differ by up to a point or
   so ([core_plots.md](core_plots.md)). In a PDF or PNG, a letter that this program's font lacks is a
   box, with a warning; and a PNG has at most 32,767 pixels on a side and 268 million in all (more is an input error).


## Provenance

All of it is mieco's own: R code of this repository translated, or written
from public descriptions. moxi's library and Zstandard's decoder (vendored
already, for `read_moxi()`) are now the core's, in `src/core/moxi/`.

| File | From |
|:--|:--|
| `result_table.c` | `R/as_data_frame.r` and the `as_data_frame_mieco_*()` beside each function, `R/split.r`, `R/cli_files.r` |
| `text_table.c`, `text_out.c`, `json.c`, `call_text.c` | `R/cli_files.r`, `R/cli_json.r`, `R/as_data_frame.r`, `R/read_tree.r`; well-formed UTF-8 by the table of the Unicode Standard |
| `moxi_read.c` | `R/moxi_object.r`, `R/read_moxi.r`; the arrays' types as `src/moxi/moxi_r_read.c` (moxi, MIT) has them |
| `moxi_result.c` | new; what is an ordination, a table or an axis of it by `R/as_data_frame.r` and moxi's specification |
| `args.c`, `run.c`, `main.c`, `help.c`, `schema.c`, `plot.c` | `R/cli*.r`, `R/mieco_schema.r`, `R/mieco_resolve.r`, `R/norms.r`, `R/utils.r` |
| `md5.c` | the text of RFC 1321, sections 3.1 to 3.5, not its appendix's program, whose licence is RSA's |
| `gzip.c` | the text of RFC 1951 and RFC 1952; no zlib code |
| `figure_pdf.c`, `figure_png.c`, `letters.c` | new, from what is generally known of PDF 1.4 (ISO 32000-1), PNG (ISO/IEC 15948), TrueType's tables and RFC 1950: no document and no other program's source was open |
| `fonts/arimo.ttf`, `fonts/arimo_bold.ttf` | Arimo 1.31 of Chromium OS's `croscorefonts-1.31.0`, Apache-2.0 by its name table: the 551 characters that `figure_widths.c` measures, without instructions (`data-raw/figure_widths.py`; `inst/COPYRIGHTS`) |


## How it is held to the contract

- **`cli_shared()`** (`tests/full/cli_c.r`) is one list of 985 commands and their 143
  files: the 465 that were written by hand, the 333 calls of the functions' probes
  (`schema_probes.r`), and 187 on small studies for each kind of input, output
  and fault. R's program runs them once (20 s), in one process.
- **`test-cli_c.r`, build tier**: each of them through both programs, on the
  same files: status, standard output, every line of the standard error, every
  byte of every file. Without `MIECO_CLI` only the generated files are checked:
  they must not be stale. `cases.json` holds the same commands, so the
  check that it is not stale and the comparison take one run of R's program.
- **Validation tier** (12,159): random tables and trees of 2, 9 and 60 samples,
  every metric with every norm and clustering; 1,500 random calls of the tests
  of alpha diversity; for every function, 10 random sets of arguments checked
  (`mieco check`: all of the problems, in order) and 3 run; 1,200 damaged
  tables, trees, moxi and gzip files, and 800 damaged metadata, taxonomy,
  distances, results; 30 figures.
- **What this adds to the build tier**: 40 s, on a machine as busy as this one was.
- **Figures**: the circles, their colours and the number of letters of both SVG
  files are the same, and the samples' places in the plot region differ by less
  than 0.02 points (measured: 0.006, the rounding of the files' digits).
- **`run_cases.py`**, by CTest on every platform of `core.yaml`: the same
  commands against what R's program gave, then what only this program says,
  gzip of other writers, and 43 bad files in seven places each: 6,852 checks,
  7 s. Off x86-64 Linux, numbers may differ by 1e-12, and by 1e-8 for the
  520 commands of functions that may fit models. Measured: none beyond 1e-12 on
  aarch64 (QEMU); 8 commands of `edger*()`, `deseq2*()` and `corncob()` on Windows' own
  `exp()` and `log()` (msvcrt, under Wine), by up to 1.4e-10.
- **`test-core_text.r`**: the readers against R's, 487 and 25,539 comparisons.
  `test-probes.r`: every probe's tables and parts by `.write_table`, against
  `as.data.frame()`.
- **CI:** `core.yaml`'s jobs run CTest and list the program's libraries; the
  job `program` builds a static one and runs `test-cli_c.r` beside R.

**When a function becomes native,** run one command, with the package
installed from the same sources (the tests say so):

```
Rscript data-raw/cli_schema.r
```

It writes `schema_data.c` and `cases.json`; the program runs the
function, and its probe is one more shared case. Nothing in `src/cli/` names a
function of mieco's. A function whose arguments or result are of a kind that the
program has not seen stops the script, with what is missing; `CLI_C_LATER`
there is for such a one, and is empty.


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


## Third stage, as built

**`CLI_C_LATER` is empty.** Each thing that a group of functions lacked was
built once, and is chosen by the schema:

| What was lacking | Now |
|:--|:--|
| arguments of several forms, lists, sets of columns, formulas with a left side, levels, `auto` | `args.c`, `schema.c`: each form of the schema in turn, as `schema_value()` |
| rules between arguments, designs of a formula, what a split needs | the core's check (`src/core/schema_rules.c`, `schema_split.c`; it was `rules.c` until 2026-12-27) |
| selectors, and a method's arguments through `...` | `CLI_METHODS`: a wrapper's method brings its own list of arguments |
| a second table, lists of tables, a result as an input (`--ord`, `--x`), distances from any result that holds them, taxonomy, values per sample or per feature | `run.c`: by the class that the schema gives the argument |
| a study in a moxi or BIOM file, whose tree, metadata and taxonomy the function finds itself | the file goes to the core as a dataset ([core_moxi.md](core_moxi.md)), as in R |
| results of every kind as tables, parts, a tree as a result | `src/core/result_table.c`, a table of kinds, for every binding |

**Functions with code of their own: none.** What is by kind and not by function:
`check_trees()` (a study without a tree where one is needed) and `cli_draws()` (a
result's kind and the plot that the core has for it).

**Faults of the command line, fixed in both programs**, each with shared cases:

| Was | Now |
|:--|:--|
| `--contrast` checked against the formula's first variable | a level of any variable of the formula, or, with `--term`, of that term's (`contrast_variables()`) |
| `deseq2 --norm iterate` refused | a choice of `deseq2()` and `deseq2_lrt()` in the schema |
| `lefse --taxonomy <file>` refused | one word for an argument that takes an object of R's is its file |
| `--sensitivity` took no pseudocounts | `true`, `false` or numbers above 0 |
| `--part levels` of a split refused; so was the only table of a split by its name | both in the schema's `returns$parts` |
| `--dm permanova.moxi::bray` refused | the distances in the file by their name |
| the core's text not marked as UTF-8 in another locale (`"\xc3\xa9"`) | marked in every error, warning and message; and mieco's own errors keep the marks of what they quote (`stop_input()`) |

Found on the way, and fixed in both: `ord_biplot`'s and `vif`'s tables had no
names of their rows; a result that holds no numbers, given as counts, was status 1
("Input must be numeric") and is 2; `batch_correct()` run natively left its
metadata out of the history. In R's `check`, a wrapper's unknown method has its
other arguments left unchecked, as in the function.


## Figures as PDF and PNG

2026-12-30. Nothing is linked for them: no zlib, libpng, FreeType or cairo.

- **One pen for each format.** `fig_draw()` (`src/core/figure_draw.c`) works out where every mark lies, in
  points, and calls a pen (`fig_pen_t`): SVG's is the core's (`figure_svg.c`), the other two are in `src/cli/`. They take from
  the program only `draw.h`, so they could be the core's (decision 4, below).
- **PDF**: one page, with the SVG's numbers, to a hundredth of a point. Text is text, and the file has the letters that the
  figure uses, as a TrueType font. No time is in it, so the same command gives the same bytes. A cell of a heat map
  reaches 0.3 points under the next one: poppler showed a pale line where two only touched.
- **PNG**: 150 pixels to the inch, or `--plot.dpi`; smooth edges (16 lines a row, exact along each); a list of colours when there are
  at most 256. The resolution and the figure's title are in it.
- **The font**: Latin, Greek, Cyrillic and signs, plain and bold. Italics are the plain letters slanted by 12 degrees. A letter that is
  lacking (East Asian writing, pictures) is an empty box as wide as the layout has it, and a warning names it. In an SVG it is
  shown by a font of the reader's machine.

**Measured** on 705 figures, every plot of every kind of result (`src/cli/tests/figures.py`; the validation tier has all of them, CTest
those of the cases and one of every function whose result has a plot):

| | Allowed | Worst |
|:--|--:|--:|
| PDF: each shape and line beside the SVG's, in order, with its colours and width | 0.011 points | 0 (the same digits) |
| PDF: each line of text: its place; and its letters, face, size, angle | 0.02 points | 0.013 |
| PNG, 1050 x 1050: the middle of 4,386 ticks and points that touch nothing else, and the points' colours | 0.12 pixels | 0.11 |
| PNG beside what poppler makes of the PDF: pixels that differ by more than half of the scale | 0.5% | 0.03% |

`pngcheck` and `qpdf --check` accept all of them; Ghostscript and MuPDF drew the one tried. *Not tried:* Acrobat, Preview, Illustrator.
Bytes, on average: SVG 13,700, PDF 12,900, PNG 49,400. Time of the whole command, 48 of the figures: at most 5, 13 and 122 ms.

**Cost:** the program grows by 106 kB (8.85 to 8.96 MB, stripped), 69 of them the font; the R package's tarball by some 2.8 kB, all of it
`src/core/`'s, as `src/cli/` isn't in it.

**Two faults of the SVG** came to light, and are mended: names in networks lay over their nodes (text beside a place by part of its width
began, ended or had its middle there), and the thick arcs of `plot_circos()` stuck out at both ends. 50 of the 1,902 stored figures
changed, all with these; the others are the same bytes.


## What is left, in order

**One of the 299 native functions has no command: `read_tree()`,** in both programs by the contract, as every function reads its tree
itself.

1. **`methods`**, when `methods_text()` is in the core, with words for a
   program that is not R.
2. **The 25 functions that only the program on R runs.** None is native; a command comes with the function, once it is:

   | Functions | What they wait for |
   |:--|:--|
   | `alpha_table()`, `da_table()`, `split_level()` | to be ported: they rearrange a result. *First*: one table for every method of `da_test()` is of use to a workflow |
   | `list_*` (14) | the registries' tables. `mieco schema` has the names and choices |
   | `plot_abundance()`, `plot_composition()`, `plot_ternary()`, `plot_frequency()`, `coda_dendrogram()` | what they draw is worked out in R, from a table; the drawing is the core's |
   | `methods_text()` | as 1 |
   | `alpha_gam()`, `ord_surface()` | mgcv's fits ([core_remaining.md](core_remaining.md)) |
3. **For the owner to decide:** a command `predict` (the core has it for five kinds of model, by names with a dot), and whether
   `da_sensitivity()` takes `--zeros` beside `--pseudocount` ([core_remaining.md](core_remaining.md)).
4. **The Galaxy tools and nf-core modules** ask for SVG alone, and could offer the other two.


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
3. **A command that asks for a figure that this program lacks, along with
   tables:** status 3 and nothing is written, as now, or the tables and a warning?
   *As now*: a workflow that declares the figure as an output would fail later
   and less clearly.

4. **Should PDF and PNG be the core's**, by name as `.svg` is, so that Python's `Figure.save()` needs no matplotlib for them? It would
   put the code and the font in the R package's tarball, which has devices of its own. *Not now.*

Closed by later stages: `--part levels` is in the schema; `plot_*` are commands of this
program too (2026-12-27). A plot is a row of `CLI_FIGURES` for each kind of result that it is
of, made from the core's own list (`.plots`): a plot that the core gains is in the program once
`data-raw/cli_schema.r` has run. The core's entries keep the names `.plot`, `.svg` and `.plots`:
a name without the dot would be a function in every binding, where each has a method or commands
of its own for figures.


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
- 2026-12-26: the third stage. The two programs differ in none of the 985 shared
  commands, nor in the validation tier. Run here on Linux x86-64
  (gcc; the address and undefined sanitizers, also on 16,000 commands of a damaged
  file of any kind: nothing), as an aarch64 program under QEMU and as a MinGW-w64
  one (msvcrt) under Wine; not on macOS, nor on Windows itself, nor in `core.yaml`.
  The learning functions, `da_test()` and the embeddings became native while this was
  under way: one run of `data-raw/cli_schema.r` had all 33 of them in the program. What
  the comparison found in them: `diablo_tune()` returned names in memory that it had
  released (mended), which R's binding did not show.
- 2026-12-30: figures as PDF and PNG. `run_cases.py` (9,209 checks) passes on Linux x86-64 with gcc, clang, and gcc's
  address and undefined sanitizers, as an aarch64 program under QEMU and as a MinGW-w64 one (msvcrt) under Wine; the
  sanitizers also on 705 figures in the three formats, and the validation tier's `test-cli_c.r` (13,815 results). Not run: macOS, Windows itself, `core.yaml`.
