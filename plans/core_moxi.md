# moxi in the core: BIOM, a study as a dataset, and results as files

**Status:** built (2026-12-26). Part of
[core_library.md](core_library.md); [cli.md](cli.md) is the contract of the
command line, and moxi's own specification (`spec/standard-usage.md`, U6, "Results") and
`docs/design.md` (sections 7.1 to 7.4, 8, 2.12 and 9) are what this builds on.

**The owner's decisions:** atima will use moxi files as its preferred type, so
mieco drops JSON for files of data and of results (the function schema and the
record of a call stay JSON); mieco reads and writes BIOM files, tabular and JSON,
through the vendored moxi code, not HDF5; moxi's data model is the core's model of a
study in memory, without making any function slower that is called with plain
objects.


## 1. The library, as vendored

| File | |
|:--|:--|
| `src/core/moxi/moxi.c`, `moxi.h` | moxi 0.8.0 (MIT), reader and writer, of version 0.3 of the format |
| `src/core/moxi/moxi_biom.c`, `moxi_biom.h` | its BIOM code |
| `src/core/moxi/zstd.tar.gz` | Zstandard 1.6.0 (BSD-3-Clause), compressor and all, without comments |
| `src/moxi/moxi_r_read.c` | moxi's file that makes R lists of a moxi file (`read_moxi()`) |
| `src/core/moxi_lib.c`, `moxi_biom_lib.c`, `moxi_zstd.c`, `moxi_hidden.h` | compile them; no symbol of theirs is visible |

- `data-raw/sync_moxi.r` copies them, and `--check` says when they differ. moxi's
  reader has `# nocov` marks line by line, as before; its writer is marked as one
  part and `moxi_biom.c` is in `.covrignore`: moxi's own tests cover them.
- `moxi_biom.c` writes numbers and dates with `snprintf()`. `moxi_biom_lib.c` gives
  it `mi_vsnprintf()` by that name, for exponents alike on every platform.
- **Repaired in moxi, 2026-12-26** (`cmmr/moxi`, `e7c97f9` to `7eba9a7`), so that mieco
  works around nothing: the 18 `sprintf()` calls, which `R CMD check` reported and macOS
  warned of; two "may be used uninitialized" of MinGW's GCC at `-O3`, on a path that doesn't
  exist; and Zstandard under the address and memory sanitizers. It marks the free parts of
  the compressor's workspace by `__asan_poison_memory_region()`, which it declares itself,
  and after `moxi_hidden.h`'s pragma that declaration is hidden: the library couldn't be
  linked. No memory was read wrongly. moxi's bundled `zstd.c` turns the marks off now.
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
set it. The duration of a step is then left out (section 7).


## 3. A study as a dataset: the design

**What it is.** `mi_dataset_t` (`src/core/dataset.h`): a loaded `moxi_file *` and,
beside it, the parts that mieco's functions take, as nodes: the counts of one
matrix, the metadata of its samples, the taxonomy and the tree of its features. It is
made once, never changes, and any number of calls and threads read it.

| | |
|:--|:--|
| Opened with | `mi_moxi_open()` (a file), `mi_moxi_biom()` (a table's text), or `mi_moxi_add_study()` (objects in memory); then `moxi_add_dataset()` with `load = 1`, so that nothing stays in a file |
| Owned by | the binding that asked for it, until `mieco_dataset_free()`. `moxi_file`s are counted (`moxi_retain()`, `moxi_close()`), so a dataset that is made from another shares its arrays |
| Its memory | `malloc()`'s, not a call's (`mi_moxi_lasting()`) |
| The counts | where moxi has them, not copied, when `moxi_read_matrix_array()` gives a pointer (dense, float64 or int32, none missing); else from `moxi_read_matrix_dense()`; a sparse matrix as compressed columns, from `_sparse()`. moxi's rows are samples, one after another, so the node is features by samples with `.margin = 2`, which is what the kernels read fastest |
| In a call | a node of the type `MI_T_DATASET`. `mi_call()` looks for one among the arguments and puts the part in its place that the argument takes: `counts` and other tables get the counts (with the tree, where the function has `tree` and was given none), `data` the metadata, `tree` the tree. Metadata that isn't given is taken from the counts' dataset when another argument names a column of it, as in R (`data_from_counts()`) |

**What the loose pieces cost: nothing changes for them.** The first idea was one way
in: wrap what the caller has in a dataset, and have every function read that. It can't
be free. R's matrix has a sample's values far apart, and moxi's rows are samples, so
the wrap would be a copy, turned, of every table; counts held as doubles are searched
for missing values to be recorded in a bitmap; names become arrays of text with
offsets; and what the kernels want of all this is what the caller had. So **the
direct path stays**, a dataset is a second kind of argument, and a call without one
pays for a look at the types of its arguments. (Measured below.)

**Each binding:**

- **R:** the list of class `"moxi"` that `read_moxi()` returns, as today. Its parts are
  R's own vectors, which a user can look at and change, so there is nothing for a
  handle to save: the first use of a file is its reading, and every call after it is
  one with plain objects. An external pointer would not survive `saveRDS()`. R lends
  no memory to a dataset that outlives a call, so the release of R's objects on
  another thread does not arise.
- **Python:** `mieco.Dataset`, which holds the core's (in a capsule). `read_moxi()` and
  `read_biom()` return one, and `Dataset(counts, data=, taxonomy=, tree=)` makes one of
  objects; `.counts`, `.data`, `.taxonomy`, `.tree`, `.samples`, `.features` are its
  parts, and `.save(path)` writes a moxi file or a BIOM table.
- **Both programs** use a file once, so they take its parts and keep it open for the
  result file; no dataset is loaded.

### Measured (2026-12-26)

200 samples by 2,000 features, 60% zeros, one thread, the least of 60 runs, ms. "Before"
is main at 8adf863. The first two columns are the same C program with plain matrices
(R's order), built against each library; from R, by `native_call()`, `permanova()` (99
permutations) takes 0.91 and 0.94 and `pcoa()` 10.8 and 10.4.

| | before | plain matrix | loaded dataset |
|:--|--:|--:|--:|
| `shannon()` | 2.68 | 2.62 | 2.27 |
| `chao1()` | 2.75 | 2.65 | 2.38 |
| `alpha_div("simpson")` | 2.26 | 2.20 | 1.85 |
| `bray()` | 136 | 129 | 129 to 164 |
| `beta_div("jaccard")` | 127 | 131 | 132 |
| `aitchison()` | 165 | 159 | 160 to 181 |
| `normalize("percent")` | 3.4 | 3.3 | 3.2 |
| `rarefy()` | 73 | 73 | 70 to 78 |
| `da_lm(~ g)` | 12.5 | 12.6 | 12 to 17 |
| a call with 3 numbers | 0.0040 | 0.0042 | |

- **No function is slower with plain objects**: the differences go both ways, within the
  noise of a machine that others use (3 to 5%). A look at the arguments' types is all
  that is new.
- **A dataset costs once**: 10 ms to make of these objects, 9 ms to load from a moxi
  file, 18 ms to write. After that a call is as fast as with a plain matrix, or a
  little faster (its samples lie together), and gives the same bits.
- **From a file each time** (the command line): the whole of `mieco shannon` takes 19 ms
  with the moxi file, and 37 with the same table as text.
- With `sparse = TRUE` the per-sample functions take a quarter of the time (`shannon()`
  0.98 ms), but tables that come back are sparse too: so it is asked for, as in
  `read_moxi()`.


## 4. Results as moxi files: the design

**A result file is a moxi file that any reader of the format can use, and from which
mieco makes the same object again.** It has four layers:

1. **The study** that the call was given: the counts, the metadata, the tree, or all of
   the file that was given (moxi, BIOM, or a result file with the study in it, whose
   results stay in it too: `bray` in the file of its `pcoa`).
2. **The result by the format's conventions** (U6), where it has a place:

   | A result of | is |
   |:--|:--|
   | distances (class `dist`) | a symmetric matrix over the samples, `value_type` `distance`, `method` the metric. Of features, over theirs |
   | an ordination (kind `ord`), `pcoa` say | an axis without the feature flag, `pcoa_cols`, `feature_type` `component`, with the fields `eigenvalue` and `variance_explained`; a matrix `pcoa` of samples by it, `value_type` `coordinate`; its loadings, a matrix `pcoa_loadings` of features by it |
   | a table of tests, or any data frame | an axis without the feature flag, with an entry per row and a field per column: `p_value`, `p_adjusted`, `statistic` are mieco's own names for them. A column of samples or features is a `ref` to their axis |
   | a table of the input's kind (`table`, `batch`) | a matrix of samples by features, with `value_type`, `normalization` and `transform` by the steps of its record |
   | alpha diversity (`alpha`) | a field of the samples |
   | a list (`permanova()`, `icamp()`, ...) | its data frames, matrices and distances, each as above, called `<name>_<element>` |

   Each has the function's `title` as `description`, its `method`, and `computed_from`:
   the names of the matrices that the call used. An object is called by its method
   (`bray`), or by the function; `_2` when that is taken (section 9). A matrix whose rows or
   columns are on no axis of the file gets one, `<name>_rows` or `<name>_cols`.
3. **One row of the history** for the call: `time`, `tool` "mieco", `version`, `action` the
   function, `parameters` its arguments as the record of the call has them. The rows of
   the file that was given come before it.
4. **The namespace `mieco:`**, attributes of the file: `result` (the version of this
   layout, 2), `version`, `fn`, `kind`, `title`, `plots`, `norm`, `object` (the name of
   the matrix or axis of the main result), `call` (the record, JSON), `methods`,
   `references` and `reference_keys` (R only), and the nodes.

**The nodes** are the whole of the R object, as columns: `node_type`, `node_length`,
`node_attributes`, `node_name`, one element per node, a node before its elements and
these before its attributes, in R's order; and the values of all of them one after
another in `numbers`, `integers` and `texts`. **Values that are in layers 1 and 2 are
not written twice:** `node_from` then says where they are (`distances<TAB>bray`,
`rows<TAB>pcoa`, `field<TAB>permanova_table<TAB>r2`). No JSON, no base64: every number
is the file's own float64, its sign and a NaN's bits among them.

**Exact by construction.** After a dataset is made, the core reads the result back from
it and compares. Where the file's own objects can't give the values to the bit (a
negative zero in a table that is stored as sparse), the file is made with all of the
values in the namespace. A NaN's sign means nothing in moxi, nor in R.

**Trees** (`root_midpoint()`, `prune_tree()`, `read_tree()`) are a `phylo` list in the
namespace. moxi's tree has no order of siblings, so it can't stand for one; where a
file has a study with features, the tree is also written as one over them. No native
function returns a dendrogram: `clust = ` orders the samples.

**One writer.** `mi_result_dataset()` and `mi_moxi_save()` make every result file: of the
C program, of R's (`.write_result` by name) and of Python's `Result.save()`. So both
programs write the same content for the same call, but for the sentence of `methods` that names
what ran it, and the step's `time`, `environment` and `duration` (section 7).

**Read by:** `mi_result_take()`, wherever a JSON result file was read. A file is a moxi
file either way, so an argument takes **the result when it is of a kind that the
argument takes, and the study in it otherwise**: `--dm` takes the distances of
`bray.moxi`, and `--data bray.moxi`, or `--counts bray.moxi`, the metadata, or the counts,
that they were made from. `file::name` is always a matrix of the study.

**What went:** `result_file.c`, the nodes as JSON of `R/cli_json.r`, `python/mieco/_file.py`.
`json.c` stays, for the record of a call and `mieco schema`.

**A damaged or edited file** ends in an input error that says what is gone: another program
may delete the matrix that `node_from` names, or change its size. What it changes in
place, a cell say, is what the result then has.

**Tests' files.** `Rscript python/tests/make_data.r` writes the result files of the Python
tests, and `Rscript data-raw/cli_cases.r` those of the C program's: a family that was
merged with JSON files needs only these two run again.

### Built (2026-12-26)

- **Every kind of result comes back identical**: the results of all 349 probes of the
  functions that a file can hold (`match_*()` and `ord_surface()`'s model have functions in
  them), and the 491 files of the Python tests. moxi's own program finds all of them valid,
  and none needed its values written twice.
- **Size and time:** 1,999,000 distances are 12.6 MB (JSON: 21.3), written in 0.4 s and
  read in 0.25. The 491 small files are 2.8 MB (3.5 as JSON).
- **The CRAN tarball** is 217 kB larger with all four stages: 4,819,732 bytes, from
  4,602,912 of main.

### Not built

- **An argument can't name an earlier result in a file.** `permanova.moxi` still has the
  `bray` that it was computed from, for other programs, but `--dm permanova.moxi::bray` is an
  error: `::name` is a count table. `mieco` reads the one result that made the file.
- **R has no function** that reads or writes a result file outside the command line
  (`cli_result_read()` is internal). Python has `read_result()` and `Result.save()`.


## 5. moxi library 0.6.0, format 0.3 (2026-12-30)

moxi at `21629a9`. What it changed is in its `plans/format-0.3.md` and `docs/design.md`,
sections 2.1 to 2.4, 2.6, 7.5, 7.6 and 12.

**Three ways to store a matrix.** Dense; sparse, where a cell that isn't stored is zero, and a
stored zero is a missing cell; and sparse where a cell that isn't stored is missing. moxi's
library chooses by size, and every matrix that mieco writes goes through `moxi_write_matrix()`, so
that needed nothing. Where mieco reads:

| | |
|:--|:--|
| `moxi_read_matrix_dense()` (the parts of a file, dense datasets, tables of a result) | gives NA for a missing cell of any form: no change |
| `mi_dataset_new(sparse = 1)` | stays sparse only when what is left out is zero; else a dense table with NA. (Matrix's and SciPy's classes have no other meaning for a cell that isn't there, and the kernels neither.) |
| distances of a result file | `moxi_read_matrix_sparse()`, which lists what is known: the others are filled with NA first |
| `moxi_read_array()` | never of a chunk's values |
| R, `read_moxi(sparse = TRUE)` | as for a dataset. Here it isn't what `moxi_read(sparse = TRUE)` returns, which gives a sparse matrix with a mark: with the mark overlooked, every unknown cell is a zero. `moxi_known()` reads that mark on what the moxi package made (`moxi_counts()`, `native_counts()`, `validate_counts()`) |

A negative zero is kept in a sparse matrix now, so fewer results need their values twice.

**Keys and key defaults: withdrawn (the owner, 2027-01-01).** They were more trouble than they are worth. From 2026-12-30 a file
could say which columns hold the subject, the time and the batch (`subject_key`, `time_key`, `batch_key`), and with a switch
(`mieco.key_defaults`, `MIECO_KEY_DEFAULTS`, `--key-defaults`) functions took these, and the negative controls of `samp_category`,
for arguments that weren't given. All of it is gone, with `mieco convert --keys` and Python's `keys=`: arguments such as `subjects`, `states`, `time`,
`batch`, `plots` and `neg` are always given by the caller. moxi 0.8.0 has no such keys either; an attribute of that name is a user's own.

**Result files.** A text column of a result's table refers to an axis of the study when all of its values are entries there: the axis that
the samples' column of the same name refers to (the subjects, say), that of the samples, or one of features (`as_refs()`, `moxi_result.c`).

**`samp_category`** (U3.3): `negative control` is TRUE, `sample` FALSE, and what is neither (a positive control,
a PCR standard, `Other`) NA, which both tests leave out: a mock community is no true sample. `neg_cont_type` and
`pos_cont_type` say what a control is made of, and nothing in mieco asks that.

**Beside the moxi R package:** `read_moxi()`'s class is `c("moxi", "mieco")` and theirs `"moxi"`. With both loaded,
theirs prints (the first class), in the same words; no exported name is in both; each package's
functions take the other's objects, both ways through a file (`test-moxi_objects.r`, where moxi is installed).

**Left:**

- R has no function that writes a moxi file of a study: `mieco convert`, or the moxi package. (Decided by the owner, 2026-12-30: that is left to moxi.)


## 6. Attributes of any name; the specification in three documents (2026-12-31)

moxi at `7361d11`; its library is still 0.7.0 and the format 0.3, and no file's bytes changed.

- **An attribute's key is any text that isn't empty and has no control characters** (D13). A key that the format
  registers keeps its meaning and type; any other is the user's own. The option `allow_unregistered_keys` of moxi's writer,
  which `mi_moxi_save()` set, is gone with the rule. Nothing in mieco itself asked for a namespace or for lower case.
- **mieco's own attributes keep the namespace `mieco:`**: they are a program's state and not a user's (U2.1). What a
  file says of the result that it holds itself is dropped by that prefix when another result is added.
- **What goes along:** everything, its attributes with it: section 7.
- **Reads by exact name.** `$` on a list takes the start of a name too: a user's `default_x` would have been the
  default matrix. No code in `R/` read attributes that way (`[[`, which is exact, everywhere);
  `test-read_moxi.r` has such names now, and those that differ from the format's own by case.
- **The specification** is `spec/file-format.md` (F), `spec/development.md` (D) and `spec/standard-usage.md` (U), with the letter in
  each citation. The messages of moxi's library cite the rules by the new numbers; `test-read_moxi_format.r` has them.
- **Tests:** `tests/full/expected/read_moxi_keys.moxi`, which the moxi package wrote (`data-raw/expected/read_moxi.r`), has such
  attributes on everything that can have them. R, the program in C (`src/cli/tests/cases.json` too, so also where there
  is no R) and Python (`test_files.py`, where R reads what Python writes) read it and write it again.


## 7. A file made from others keeps what they hold (2026-12-31)

moxi at `f52092c` (library 0.7.0, format 0.3): registered attributes and columns of the history have their types or the
file is invalid (D13.1, D14), and four more columns are registered. The owner: "Yes, queue the mieco convert fix".
(Since 2027-01-01 at `c6e27fb`: `moxi_link_field()` is new, and `moxi_add_file()` puts the older file among a step's `inputs`. mieco uses neither.)

**The rule.** What is made from a moxi file keeps all of it: attributes of every owner, every matrix, every axis and field
(tables that index no matrix among them), trees, classifications, the history. Only what the call gives takes the
place of its part. `src/core/moxi_derive.c` has it once, on `moxi_add_dataset()` with a list of what to leave out, for `mieco convert`, `Dataset.save()`
and result files; nothing makes a file of parts any more when there is a file.

| Given | Takes the place of |
|:--|:--|
| `--data` of `mieco convert` | all fields of the samples, and of a field of the matrix's own that is shown by the same name |
| `--data` of a function with `--result` | the fields of the same names, as before: the study is what the call was given, and more |
| `--tree` | the tree of the features of the matrix that is used: the one that `mi_moxi_parts()` takes. Called `phylogeny` |
| `file::matrix`, or a result file whose result is a table of counts | the attribute `default`, unless the file uses that matrix anyway: as `read_moxi(matrix = )` |

- **A column that says what the file's does stays** (`says_same()`), with its type, its reasons and its references: metadata written to
  text and edited in one column changes that column. What the file says of a column holds for a new one of its name: its attributes,
  and the axis it refers to when all of its values are entries there.
- **Of the new file:** keys that begin with `file_`; `derived_from`, the hashes of all moxi files that were read; and the steps
  of their histories, those of the first file first, each once, then mieco's own. Another file's own columns of
  the history can't be joined (`moxi_add_step()` has the registered ones), which a note says.
- **Notes** (`mi_note()`) say what can't be kept: rows of `--data` for other samples (of `mieco convert` alone: functions take the rows that they need), tips that are no features (the
  inner nodes stay, so distances are as they were), a classification of the samples whose columns went, a result
  whose values were a column that went, and all that a BIOM table has no place for (`mi_biom_leaves()`).
- **Entries that nothing refers to** stay: subjects of no sample, sites, medications. No command drops samples from a study: a
  result with fewer (`rarefy()`, `filter_features()`) is a matrix over some of the file's samples and features, and all of the file is beside it.
- **Not kept:** a file without a table of counts is refused as `--counts`, as before, rather than written in part.

**A step of mieco's** has `time`, `tool`, `version`, `action` (the function, or `convert`), `parameters` (the arguments; of a conversion, what was
replaced: `{"default":"16s","data":["age"],"tree":true}`), `citations` (the references of
`methods_text()`, in full; none, of a conversion) and `inputs`: the hashes of the moxi files read; empty when there were none, missing when
that isn't known (`write_result()` in R, `Result.save()` without `study`).

**`environment` and `duration`** (the owner, 2027-01-01: "Record them"; `src/core/step_ran.c`). `environment` is a JSON object whose members
always have this order, here of R:

```
{"os":"Linux","arch":"x86_64","mieco":"0.1.0","core":"0.1.0","binding":{"name":"R","version":"4.3.3"},"packages":{"moxi-c":"0.8.0"}}
```

- `os` and `arch` are what the core was compiled for; no name of a machine or a user. `binding` is `R`, `Python` or `C program`. `packages` has moxi's library;
  in Python NumPy; in R mgcv, for `alpha_gam()` and `ord_surface()`. It is that of the program that writes the file, as `version` and `time` are.
- `duration` is in seconds, by a clock that isn't set back. Of a function: its call, without the reading and writing of files. Of a conversion: from its start
  (reading the files, in `mieco convert`) until the history is complete; the writing of the file itself can't be in it.
- Where it comes from: the C program and `mieco_cli()` time the call. Python's `Result` has it (`_took`), not its node. An R object can't say it, since the same call must give
  the same object: the package keeps the records (`.mieco`) of the last 64 results, and knows one by its address (`src/r_took.c`). Any other result has no duration.
- **For tests, and output that repeats:** with `SOURCE_DATE_EPOCH` no duration is written, as that variable promises the same bytes on every run.
  `MIECO_STEP_ENVIRONMENT` and `MIECO_STEP_DURATION` are written in place of what the core finds, whatever the binding. They are for the tests, and in no help page.

**One study, one content, not one file** (the owner, 2027-01-01: "Copy blocks for speed"). When the source is a moxi file, the blocks that are kept are copied, not compressed
again. Python's dataset is in memory, decoded, so `save()` compresses anew. Two files of one study then differ in bytes and hash, when another writer made the source, and in the step's members
above; they have the same attributes, axes, matrices, values and steps in the same order, but that `file_written` may stand elsewhere. `.moxi_text(file, plain = TRUE)` (`src/core/moxi_text.c`) is that content as text, which the tests compare.
Timings, 3,000 samples by 20,000 features: 12 million draws into the cells, 10.7 MB as moxi's R package writes it, `mieco convert` of the C program, 6 runs each in turn
on a machine with other work: 3.4 to 3.8 s and 213 MB with every block compressed anew, 1.1 to 1.4 s and 112 MB now. (Before the file was kept whole, 2.1 to 2.4 s on another such table: that made a dense copy
of the counts.) Python's `save()` of it: 1.7 to 2.2 s.

**Tests:** `tests/full/expected/convert_study.moxi` (`data-raw/expected/convert_study.r`), `test-moxi_convert.r` (with `MOXI_TESTDATA`, all of moxi's own valid
files too), `full.moxi` of `cli_c.r` in both programs, and `test_files.py`, which holds the
content of Python's files to that of the command line's (`content` in `cases.json`, the MD5 of `.moxi_text()`).


## 8. moxi 0.8.0: the axis `samples`, and the first matrix (2027-01-01)

moxi at `1a61a38` (library 0.8.0, format still 0.3, a draft): no structural keys (above), axis 0 is called `samples` and no other axis may
have that name or `sample`, and a file without `default` means its first matrix.

- mieco writes `samples` and, where it names that axis itself, `features` (`moxi_write.c`, `moxi_result.c`, `moxi_derive.c`). R and Python show the names
  that a file has.
- mieco writes `default` only for a matrix that the caller named, or a result that is converted as a table of counts, and only
  when the file doesn't use that matrix anyway. A result file had it for the study's table, since a file of two matrices without one was refused;
  the study's come first, so it isn't needed.
- All stored files were written again by their scripts. No reader takes the older ones.


## 9. moxi 0.10.0: one set of names (2027-01-02)

moxi at `a128161` (library 0.10.0, format still 0.3, a draft): axes, matrices, trees and hierarchies share one set of names,
in which the case of the letters A to Z tells no two apart (`moxi_same_name()`); the fields of one owner likewise. `samples` and `sample`
mean axis 0, and `MATRIX_attached_rows` and `MATRIX_attached_cols` the fields of a matrix. Writing and opening a file check it. The
library has functions for Newick text now; mieco keeps its own reader (`src/core/read_tree.c`).

| What | Was | Is |
|:--|:--|:--|
| the components of an ordination `pcoa` (an axis) | `pcoa` | `pcoa_cols` |
| new columns of a matrix (an axis) | `NAME_columns` | `NAME_cols` |
| new rows of a matrix, entries of distances (axes) | `NAME_rows`, `NAME_items` | the same |
| `features`, `taxonomy`, `phylogeny`, `distances`, or a result's name, where the file has it for anything | the same name twice, or `_2` within one kind | `_2`, `_3`, ... |
| a name ending with `_attached_rows` or `_attached_cols`, or that means the samples | as it is | with `_2` |
| columns `Age`, `age` of metadata | as they are | `Age`, `age.1` |
| columns `P`, `p` of a result's table | as they are | `P`, `p_2` |
| ranks `Genus`, `genus`; a rank without a name | as they are; `Rank2` | `Genus`, `genus_1`; `Rank2` |

- `mi_moxi_names()`, `mi_moxi_own()`, `mi_moxi_own_field()`, `mi_moxi_columns()` and `mi_moxi_ranks()` (`moxi_write.h`) are the only places that make names.
  The result itself has the names that it had: the nodes of `mieco:` keep them.
- **Reading.** `mi_moxi_pick()` and R's `moxi_pick()`: the tree `phylogeny`, or the classification `taxonomy`, in any letter case, else the first of the
  features, with a warning when there are several. A column of a matrix's own is shown as `MATRIX.NAME` when a column of the samples has its name, now in
  any letter case.
- **BIOM tables in JSON.** moxi's reader calls a column of metadata whose name differs from one before it, or from a rank, by letter case alone
  `NAME_1`, and tells mieco (`renamed` of `moxi_biom_options`), which warns once per table and command (`say_renamed()`, `moxi_read.c`; `again` where R reads a text
  a second time). Metadata called `taxon` whose values are numbers are a column like any other.
- **Left.** A tree given for features that have several, in a file where something else is called `phylogeny` (the tree of another table's features,
  say), is stored as `phylogeny_2`; the first of the others is then the one that is read, which a note says. To prefer `phylogeny_2` would be
  a rule that no other program has.
- All stored files were written again by their scripts. No reader takes the older ordinations.
