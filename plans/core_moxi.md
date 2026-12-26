# moxi in the core: BIOM, a study as a dataset, and results as files

**Status:** stages 1 and 2 built (2026-12-26); 3 and 4 designed below. Part of
[core_library.md](core_library.md); [cli.md](cli.md) is the contract of the
command line, and moxi's own `spec/moxi-format.md` (section 15.6, "Results") and
`docs/design.md` (sections 18 to 23) are what this builds on.

**The owner's decisions:** atima will use moxi files as its preferred type, so
mieco drops JSON for files of data and of results (the function schema and the
record of a call stay JSON); mieco reads and writes BIOM files, tabular and JSON,
through the vendored moxi code, not HDF5; moxi's data model is the core's model of a
study in memory, without making any function slower that is called with plain
objects.


## 1. The library, as vendored

| File | |
|:--|:--|
| `src/core/moxi/moxi.c`, `moxi.h` | moxi 0.5.0 (MIT), reader and writer |
| `src/core/moxi/moxi_biom.c`, `moxi_biom.h` | its BIOM code |
| `src/core/moxi/zstd.tar.gz` | Zstandard 1.6.0 (BSD-3-Clause), compressor and all, without comments |
| `src/moxi/moxi_r_read.c` | moxi's file that makes R lists of a moxi file (`read_moxi()`) |
| `src/core/moxi_lib.c`, `moxi_biom_lib.c`, `moxi_zstd.c`, `moxi_hidden.h` | compile them; no symbol of theirs is visible |

- `data-raw/sync_moxi.r` copies them, and `--check` says when they differ. moxi's
  reader has `# nocov` marks line by line, as before; its writer is marked as one
  part and `moxi_biom.c` is in `.covrignore`: moxi's own tests cover them.
- `moxi_biom.c` calls `sprintf()`, which `R CMD check` reports and macOS warns
  of. `moxi_biom_lib.c` gives it `mi_vsnprintf()` by that name. (For moxi: use
  `snprintf()`.)
- Memory: what a call opens or writes is `malloc()`ed and kept in a list, which
  `mi_call_reset()` frees when the call ends, however it does
  (`mi_moxi_memory()`, `mi_moxi_keep()`). Before, it was `safe_malloc()`'s, of a
  fixed number of blocks.


## 2. BIOM

`mi_moxi_biom()` (`moxi_read.c`) makes a dataset in memory of a table's text, and
`mi_moxi_parts()` takes the counts, the metadata, the taxonomy and the tree of any
`moxi_file`, whether a file, that, or a study made of nodes
(`mi_moxi_add_study()`, `moxi_write.c`). `mi_biom_write()` writes a dataset's
matrix.

| | |
|:--|:--|
| R | `read_biom(file, sparse)`, which returns what `read_moxi()` returns, and `write_biom(counts, file, data, taxonomy, format = c("json", "table"), margin)` |
| Python | `mieco.read_biom(path)`, a `Dataset` as `mieco.read_moxi(path)` gives; `mieco.write_biom(...)`; `Dataset.save(path)` |
| Both programs | a BIOM table wherever a moxi file is taken; `mieco convert --counts <file> [--data <file>] [--tree <file>] --out <file> [--to moxi\|biom\|table]` |
| By name | `.read_biom`, `.convert` |

**What is one:** the first character that is not blank is `{`, or the first field of
the header is `#OTU ID` or `#OTUID`. HDF5 is refused, with moxi's hint (`biom
convert --to-json`).

**What users will notice,** each decided here, tested and in NEWS:

1. **The taxonomy is kept**, as the study's: `Kingdom` to `Species`, or what the
   prefixes say. It was left out. (A last column `taxonomy` of a *plain* table with
   samples in columns is still dropped: the owner, 2026-12-25.)
2. **`NaN` in a table is a missing value**, as an empty cell and `NA` are.
3. **Two samples of one name**: `the BIOM table "x" has two samples with the name
   "a"`. moxi says "identifiers of axis 0", so mieco looks first.
4. **A table without rows is a table**, of samples without features. The functions
   refuse it in their own words.
5. **Other errors are moxi's**, after `the file "x" can't be read as a BIOM table:`.
   They name the line, as before.
6. Fields in double quotes keep them: BIOM's tables have none. A header that begins
   with `"#OTU ID"`, in quotes, is a plain table's.
7. A BIOM table is no metadata table and no table of distances any more; it was
   read as one when an argument wanted that.
8. A result's record of its call says `samples: "columns"` for a BIOM table of text,
   as before, and nothing for one in JSON.

`--samples rows` with a BIOM table of text is still an error. The check of where the
samples are now also looks at the names in moxi files and BIOM tables, and the
metadata that an argument is checked against is that of the samples in them.

**Dates.** A file says when it was written. The programs, R and Python take the time
from the environment variable `SOURCE_DATE_EPOCH` where it is set
(reproducible-builds.org), so that the same command gives the same bytes; the tests
set it.
