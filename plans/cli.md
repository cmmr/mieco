# The `mieco` command-line program: its contract

What a user, a workflow and a file can rely on, whatever runs the program.
It runs on R now ([core_library.md](core_library.md), "What changes in the
design"); a function moves to native code behind the same flags and files
once all of it is in the core. A native program must keep to this page, to
the byte where it says so.

Nothing here is written per function. The flags, their types, choices,
limits and help come from `mieco_schema()`
([fn_schema.md](fn_schema.md)), so a new function is on the command line
once it is in the schema.

The code: `R/cli.r` (words to a job, call records), `R/cli_run.r` (running
one), `R/cli_files.r` (every file but JSON's text), `R/cli_json.r`
(JSON), `R/cli_help.r`, and the launcher `exec/mieco` (`exec/mieco.cmd` on
Windows). The tests: `test-cli.r` of both tiers, with
`tests/full/cli_probes.r`.


## Commands

```
mieco <function> [--argument value ...]
mieco <function> --help
mieco run <call.json> [--argument value ...]
mieco check <function> [--argument value ...]
mieco check <call.json> [--argument value ...]
mieco schema [<function> ...]
mieco predict --model <file> --counts <file> [--argument value ...]
mieco convert --counts <file> [--data <file>] [--tree <file>] --out <file> [--to moxi|biom|table]
mieco --help
mieco --version
```

- `<function>` is an exported function's name. `-` may stand for `_`, here
  and in flags.
- `mieco --version` prints `mieco 0.1.0`.
- `mieco help <function>` is `mieco <function> --help`. A wrapper's help
  lists a method's own arguments too when the method is given:
  `mieco da_test --test linda --help`.
- `mieco` alone prints the help, with status 2.
- Nothing is interactive, and nothing is read from the standard input.


## Flags

### Words

- A flag is a word that starts with `--`. It takes the words up to the next
  one that starts with `--`.
- `--name=value` gives one value, which may start with `--` or be empty.
  Words after it are more values.
- **Values are never split.** Several values are several words, `--groups
  site day`, because names of columns and taxa hold commas, semicolons and
  spaces. An argument given twice takes the values of both.
- A word that starts with one `-` is a value (`-1`, `-viridis`). There are no
  short flags.
- Names are exact: no prefixes. An unknown flag is an error that names the
  nearest one.

### Arguments, by the schema's type

A flag has the name of the function's argument. Its words are read as the
first of the argument's `type` and then its `forms` that all of them are;
what none fits is passed on as text, for `mieco_check()` to refuse with its
own message.

| Type | Words | Example |
|:-----|:------|:--------|
| `logical` | none (`TRUE`), `true` or `false`, in any case | `--pairwise`, `--hull false` |
| `integer`, `number` | numbers as C reads them, `Inf`, `NaN`; `auto` where the argument has it | `--permutations 999`, `--perplexity auto` |
| `choice` | the choice, matched as in R: any case, a prefix, a registry's aliases | `--test Mann-Whitney` |
| `string` | the text | `--main "Gut sites"` |
| `rank` | a rank of the taxonomy that a moxi file holds; or `@file`, one value per feature | `--feature_groups @taxa.tsv::Phylum` |
| `samples` | a column of `--data`; or `@file`, one value per sample | `--groups site`, `--conc @dna.tsv::ng` |
| `columns`, `features`, `levels` | names. Not numbers of columns or features: an OTU can be named `12` | `--contrast case control` |
| `model`, `formula` | the formula, as text. Names that aren't R's need backticks | ``--formula "~ `Body Site` + (1 | subject)"`` |
| `column_sets` | `name=column`, repeated for more columns; or `name=~formula` | `--sets env=ph env=temp space="~ x + y"` |
| `string` or `features` with `list` among the forms (colours, the parts of `plot_ternary()`) | the values; or, when every word is one, `name=value`, always as text. A colour has one name; a part's name can be repeated, for features that are summed | `--col Other=black Blautia=#ff0000`, `--parts a=Blautia a=Roseburia b=Bacteroides c=Prevotella` |
| `list` (of values) | `name=value`; values of no declared type are numbers, true or false, or text. Without names, one vector | `--n_features taxa=5 taxa=5 genes=20` |
| `counts`, `metadata`, `dist`, `tree`, `result`, `ordination`, `alpha`, `table`, `object` | a file (one word, where the argument takes other values too: `lefse --taxonomy tax.tsv`) | `--dm bray.moxi` |
| `list` (of tables), or several files for one argument | `name=file` | `--counts taxa=t.tsv genes=g.tsv` |

- **`NULL`** is `--null <argument ...>`, a flag of its own, because any word
  could be the name of a column. It matters where the default isn't `NULL`,
  and to undo a value in `mieco run`.
- **`NA`** is a word for one kind of argument alone: among several values of a
  setting that `da_sensitivity()` varies (`vary` in what `.schema_takes` gives,
  `varied` in `src/cli/schema.h`), where it is the base run's value, `null` in the
  record. Anywhere else, and alone, it is text.
- **`@file`** gives a file where the argument also takes other values
  (`--groups @groups.tsv`, `--permutations @perms.tsv`, `--space
  @coords.tsv`). A value that starts with `@` is written `@@`. For an
  argument that is always a file, `@` may be left out.
- **`file::part`** is one matrix of a moxi file, or one column of a table. For an
  argument that takes distances it is the distances of that name, also those that
  another result was made from (`--dm permanova.moxi::bray`).
  It is taken apart only when no file has the whole name.
- `...` has no flag of its own. A wrapper's holds the chosen method's
  arguments, which are flags. A figure's takes `--main`, `--sub`,
  `--caption`, `--xlab`, `--ylab` and `--cex`.

### The program's own flags

No argument of any function has one of these names, or a name that starts
with `plot.`, `data.` or `tree.`; a test keeps it so. The one exception is
`samples` of `plot_curve()`, which takes no table of counts: there
`--samples` is the function's (which curves to draw).

| Flag | |
|:-----|:-|
| `--out <file>` | the result's table |
| `--part <name> <file>` | another of its tables; can be repeated |
| `--result <file>` | the whole result (see "Result files") |
| `--plot <file>` | a figure (see "Figures") |
| `--call <file>` | the call record |
| `--samples rows\|columns` | where the samples are in a table of counts written as text. Default: `columns` (see "Where the samples are") |
| `--cpus <n>` | threads. Every function accepts it, those that have none too. Default: `n_cpus()` |
| `--null <argument ...>` | these arguments are `NULL` |
| `--messages text\|json` | see "Messages" |
| `--data.categorical`, `--data.numeric`, `--data.levels`, `--data.missing` | see "Column types" |
| `--tree.underscores [true\|false]` | `read_tree(underscores = )`: keep the `_` of unquoted names. Default: false, as Newick says and `read_tree()` does |

- **What is written is what the flags say.** Without any of the first five,
  the table goes to the standard output, and with one of them, nothing does.
  `-` as a file is the standard output (not for a figure).
- A file is complete or absent: it is written under another name in the same
  folder and renamed. An existing file is replaced.
- A name that ends in `.gz` is written compressed. Input may be compressed
  whatever its name.

### Exit status

| Status | When |
|:-------|:-----|
| 0 | It did what it was asked, perhaps with warnings. `check`: the call is valid |
| 1 | The computation failed on input that was valid (`mieco_error`, or any error that isn't mieco's) |
| 2 | The command, or a file or value it names, is wrong (`mieco_input_error`). `check`: the call is not valid |
| 3 | It can't be done here: a function without a command, a result that a file can't hold, a package or a device that is missing |

None of these is a status that nf-core retries (130 to 145, 104).

### Messages

- On the standard error, as they happen: `mieco: error: ...`,
  `mieco: warning: ...`, `mieco: note: ...`. A note is what a function says
  without cause for concern, such as what "auto" chose. The lines of a long
  message after the first are indented.
- They name an argument as its flag: `--groups: the metadata has no column
  "sex"`.
- With `--messages json`, each is an object on one line:

  ```
  {"level":"error","class":["mieco_match_error","mieco_input_error",...],"message":"...","arg":"groups","samples":["S7"],"columns":["site"]}
  ```

  `class` is R's (`?mieco_conditions`); `arg`, `samples` and `columns` are
  there when known, `samples` and `columns` always as arrays. An error of the
  check before a run has, from 2026-12-27, the `code` of its problem and the
  `levels` or `features` concerned (arrays) as well, as in `mieco check`.
- The wording of messages is not part of the contract. `level`, `arg` and
  the exit status are.


## Input files

**What a file is comes from its first bytes,** never its name: Galaxy calls
every file `.dat`. The moxi signature: moxi. `{`, or a header that begins with
`#OTU ID` or `#OTUID`: a BIOM table. `(` or
`[`: Newick. Anything else: a table. A gzipped file is opened first.

### Tables of text

UTF-8, with or without a byte order mark; lines end in LF or CRLF; fields
are separated by one tab. No CSV.

1. Empty lines are skipped, and so are lines before the header that start
   with `#` and have no tab.
2. The first line left is the header. When it has one field fewer than the
   rows, the first column has no name (as `write.table()` writes it).
   Otherwise every line has as many fields as the header, or it is an error
   that gives the line.
3. The first column holds the rows' names; its own name says nothing, but for
   `item1` and `#q2:types` below. Names must be there and be
   unique, for rows and columns. They are taken as they are: no trimming,
   no changes to make them "valid".
4. A field wholly in double quotes loses them, and `""` in it is `"`. A tab
   always separates, in quotes too.
5. A number is `[-+]?(digits[.digits]|.digits)([eE][-+]?digits)?`, `Inf`,
   `-Inf` or `NaN`, read as C's `strtod()` reads it: the nearest double.
   Anything else, `0x1F` and `1,000` among it, is not a number.

**Count tables** (and other tables of numbers): every cell is a number, or
missing: empty or `NA`. Integers when every cell is written as one, and fits
in 32 bits; else doubles.

- **A last column named `taxonomy` or `Consensus Lineage`, in any case, is
  left out** of a table whose samples are in columns (the owner,
  2026-12-25): it is no sample, though its values may be numbers. With
  `--samples rows` nothing is left out, as a feature could have that name; text
  in the column is then an input error that names the column and the ways out:
  to take it out, or to leave out `--samples rows`.

#### Where the samples are

**In a file, samples are in columns and features in rows, unless `--samples
rows` says otherwise.** That is what pipelines write. In memory, samples are
in rows, for every function and in every binding (core_library.md, "Where the
samples are"). The program stands between the two:

1. **Which tables.** Those given to an argument that takes counts (type
   `counts`, or `counts` among its forms: `--counts`, `--pool`,
   `--bias_counts`, `--x` of `varpart()`, `--y` of `halla()`, ...), each
   table of a list (`diablo()`), and `--tips` of `prune_tree()`. Their
   numbers need not be counts.
2. **`--samples rows|columns`** holds for all of these tables of the call.
   `rows` or `columns` is where the samples are in the file: nothing else is
   to be worked out. It is an input error with a function, or a call, that
   has no such argument, and with any other word.
3. **Files that know it themselves**: a moxi file, a result file (its
   matrices have samples in rows), and a BIOM table as text (columns).
   `--samples columns` with them changes nothing, so a wrapper can always
   give it. `--samples rows` with a BIOM table contradicts its header, and
   is an input error: when such a table was turned, its first header field
   has to be renamed.
4. **`--margin` is not a flag**, nor `margin` an argument of a call record.
   Both are an input error that names `--samples`. The program hands every
   function its tables with samples in rows, so `margin` is 1 in all of them,
   its default. So one rule serves tables of both kinds in one call, a table
   beside a moxi file, and the functions that have no `margin`
   (`coinertia()`, `assoc_network_compare()`). A native program may
   leave the table as it is and tell the core (`.margin` of the counts node):
   the results are the same.
5. **What is not turned**: metadata, values per sample (`@file`), distances,
   trees, taxonomies, alpha diversity, ordinations, and the other tables that
   have a layout of their own (`--pi`, `--centroids`, `--design`). Where an
   argument takes counts or a table of variables (`--y @file`), a table with
   text in it is metadata, samples in rows; a table of numbers alone is as 2
   says. Variables beside a count table are best given as columns of `--data`.
6. **An argument that takes counts or an ordination** (`coinertia()`'s `--x`
   and `--y`) can't tell them apart in text. When the first header field is
   `sample`, as `--out` writes ordinations, `--samples` has to be given. A
   result file needs no flag.

**A table written back** (`--out` of a function that returns a table of the
input's kind: rarefied, normalized, filtered, summed, log-ratio or
batch-corrected values) has its samples where the input had them. When the
input was no table of text but a moxi or a result file, they are where
`--samples` says, in columns by default: what one command writes, the next
one reads, with the same flags. The first header field is `feature` when
samples are in columns, and `sample` when they are in rows. Tables of results
per sample (alpha diversity, scores of an ordination) have a row per sample
whatever the flag.

**The check.** The samples are known from the metadata; without it, from the
other files that name them (values per sample, alpha diversity, an
ordination). When none of them is on the side that was said, by the flag or by
default, and one is on the other side, the command stops with an input error
that names the flag to give: `--counts: the samples of the metadata are in the
rows of the table, not in its columns: give --samples rows.` A tree is looked
at likewise, whose tips must not be where the samples were said to be. When
two tables of the call have their samples on different sides, no flag is right
for both, and the message says to turn one; a call record can say it for each.
Without metadata, names or a tree, nothing can tell.

**Moxi files** hold counts, metadata, a taxonomy and a tree, read with
`read_moxi()`: as `--counts` with all of them, and as `--data` or `--tree`.
`--counts study.moxi::16s` names a matrix; without, the file's default, or else its first.

**BIOM tables**, JSON (BIOM 1.0) or text (`biom convert --to-tsv`), are read as moxi
files are, with moxi's code ([core_moxi.md](core_moxi.md)): as `--counts` with all
that they hold, their taxonomy among it, and as `--data`. JSON says where the
samples are, and text has them in columns. HDF5 (BIOM 2) is a library that neither the
core nor the R package can depend on: such a file is refused, with the command that
converts it.

**A gzipped file is whole, or an input error**: never the rows before the
damage. Files compressed by other programs are refused.

**Metadata** (`--data`, and other tables whose columns differ):

### Column types

1. The missing values are the empty field and `NA`. `--data.missing "not
   collected" ND` replaces `NA` with these; the empty field is always
   missing.
2. `--data.levels <column> <level> ...`: categories in that order. A value
   that isn't listed is an error. Can be repeated, for other columns.
3. `--data.categorical <column ...>`: categories. When all the values are
   numbers, in the order of the numbers; else as text (6).
4. `--data.numeric <column ...>`: numbers. Any other value is an error,
   which points to `--data.missing`.
5. A second line that starts with `#q2:types`, as in QIIME 2's metadata,
   says `categorical` or `numeric` by column, as 3 and 4 do.
6. Otherwise, from the values that aren't missing: all numbers, numeric;
   all `TRUE`/`FALSE` (also `True`, `true`, ...), logical; else, or when
   there are none, text. `T` and `F` are text: a column `sex` holds them.
   Text sorts by code point, in every locale, so the first group, a model's
   reference, is the same on every machine.

The flags hold for every table of metadata of the call, and a column that a
table doesn't have is an error.

**Values per sample** (`--groups @file`): a table with one column, or
`file::column`; the types are worked out by rules 1, 5 and 6.

**Distances**: a result file; a square table with the same names in rows and
columns (in any order), 0 on the diagonal, symmetric to 1e-8; or a row per
pair, with the header `item1`, `item2` and the value (`--out` writes these;
with several value columns, `file::column`). All pairs must be there, once.
Where an argument takes counts or distances, a table is distances when it
has one of these shapes.

**Trees**: Newick, as `read_tree()` reads it; a moxi file's tree.

**Alpha diversity and ordinations**: a result file; or a table of numbers,
samples in rows, a column per metric or axis (which `--out` writes).

**Results** (`--fit`, `--net`, `--x` of the plots): a result file only.


### `mieco predict`

What a fitted model says of new samples: R's `predict()`, Python's `Result.predict()`. `--model` is the
result file (`--result`) of `random_forest()`, `coda_lasso()`, `coda_lasso_pairwise()`, `elastic_net()`,
`splsda()` or `diablo()`, and `--counts` the new samples' table; for `diablo()` one for each block, by its
name (`--counts taxa=new.tsv genes=genes.tsv`, or a single `taxa=new.tsv`: a word `name=file` is one
unless there is a file of that name). The other flags are the arguments of the model's kind, by R's
names: `--type`, `--n_axes`, `--prediction`, `--vote`, `--data`, `--given`. One that the model's kind
doesn't take is an error that says so, once the model is read; `mieco predict --help` lists them by kind.

- **It is a command and not a function**: `mieco schema predict`, `mieco_schema("predict")` and
  `mieco.schema("predict")` describe it, by its name alone, for the names of `mieco_schema()` are the
  exports and nothing else (atima's contract). Its entry has `kinds`, as a plot's: the arguments for each
  kind of model. `mieco check predict` and `mieco run` work as for any function.
- **Samples are matched by name**, as `predict()` in R and Python does (`add_given()`, `call_predict.c`): each
  new sample's row of `data` or `given` is found by its name, wherever it is, and one without a row is
  an error. Only without names on both sides are the rows in the order of `counts`. Without `--data`, a model with covariates takes the metadata of the moxi or BIOM file of `--counts`.
- **The table** has a row per new sample: `sample`, then `predicted` (a class or a number), or a column per
  class (`--type prob`), component (`scores`), group (`dummy`) or block (`blocks`). `scores` and `dummy` of
  `diablo()` have a row per block and sample, after a column `block`.
- `--result` holds what `predict()` returns, with the new samples' study, not the model's. There is no `--plot`,
  and no `--part`.
- The core does it: `.predict_new` (`src/core/call_predict.c`), for both programs.


### `mieco convert`

Writes a count table, with what is known of its samples and features, in another
form: `--to moxi`, `--to biom` (JSON) or `--to table` (BIOM's text: counts and
taxonomy alone). Without `--to`, the name of `--out` says it: `.moxi`; `.biom`,
`.json`; `.tsv`, `.txt`, each with or without `.gz`. `--counts` is a moxi file, a
BIOM table or a table of text, and `--data` and `--tree` take the place of what it
holds of these: of all columns of its samples, and of the tree of the features. Of a moxi
file all else is kept on the way to another, and what can't be is said in a note
([core_moxi.md](core_moxi.md), 7). `file::matrix` makes that matrix the new file's default.

**The time in a file** (`file_written` of moxi, `date` of BIOM) is the current one, or
that of the environment variable `SOURCE_DATE_EPOCH`, seconds since 1970, where it is
set, so that the same command can give the same bytes. The step that is added to a moxi file's
history has the `environment` and the `duration` too ([core_moxi.md](core_moxi.md), 7); with `SOURCE_DATE_EPOCH`
the duration is left out.


## Output files

**Tables** are what `as.data.frame()` gives, with `part =` for `--part`:
tab-separated, LF, a header, no quotes and no row names. `mieco schema`
lists a function's parts (`returns.parts`), and so does its help. `levels` is a part
of a split result, and so is the name of its only table.

- Numbers as under "Numbers"; `TRUE` and `FALSE`; `NA` for a missing value.
  A tab or a line break inside text becomes a space.
- A table of the input's kind, such as rarefied counts, has its samples where
  the input had them ("Where the samples are"), after a first column `feature`
  or `sample`.
- `--part matrix <file>` writes distances as a square table, whose first
  header field is empty, as QIIME 2's are. `--out` writes a row per pair.
- A function that returns a tree writes Newick to `--out`: names of anything
  but letters, digits, `.` and `-` in quotes, so that every reader gives the
  same names back.
- A named vector is a table of `name` and `value`, and so is a list of them. A
  matrix without a table of its own has its rows' names in a first column `name`.

A table is for people and other programs. It is not lossless: what a result
has beside its tables, and the difference between `NA` and the text "NA",
are only in a result file.

### Numbers

A double is written with the fewest of 15, 16 and 17 significant digits that
`strtod()` reads back as the same double: C's `%.15g`, `%.16g`, `%.17g`.
Tables, result files and call records all use this rule, so every number
survives a file to the last bit. (R's own `as.numeric()` works in long
doubles, which macOS on Arm lacks: `R/cli_json.r` reads through
`unserialize()`, which calls C.)


## Result files

`--result` writes a [moxi](https://github.com/cmmr/moxi) file, which any reader of the
format opens, and from which mieco makes the same object again. In it are

- the study that the command was given: its counts, metadata and tree, or all of the
  file that it was given;
- the result as the format's own matrices, tables and trees, with their names, methods
  and what they were computed from;
- a row in the history: mieco, its version, the function and its arguments;
- in attributes `mieco:...`, the call record (below), what the result is (`fn`, `kind`,
  `title`, `plots`, `norm`), the methods paragraph, and what of the R object has no
  place in the format.

[core_moxi.md](core_moxi.md), section 4, has the layout.

**An argument takes the result when it is of a kind that the argument takes, and else
the study in the file.** `--dm bray.moxi` is the distances; `--data bray.moxi` the metadata
that the command had, and `--counts bray.moxi` its counts; `--counts rarefied.moxi` is the
rarefied table. `--counts rarefied.moxi::counts` names a matrix, which is always read as
one of the study's. Where a file has a result and no counts, as one that Python wrote
without its study, `--counts` takes the result, whatever it is.

- The result is written to the last bit, `NA`, `NaN`, its attributes and its `.mieco`
  record included. A formula's environment is R's own, and is not kept.
- A function, an environment, a complex or raw vector, or an S4 object other than a
  sparse table can't be kept: status 3. Of all the results of the probes, only
  `ord_surface()`'s has one, mgcv's model, and `--keep_gam false` leaves it out.
- With a name ending in `.gz` it is gzipped, though moxi compresses already. It can't
  go to the standard output: `--result -` is an error.
- The same command gives the same bytes when `SOURCE_DATE_EPOCH` is set (seconds since
  1970, for the time in the history and the file's own; the duration is then left out). Without it,
  two runs differ in these. R's program and the one in C have the same content, but for the step's `environment`
  and the sentence of the methods paragraph that names what ran the analyses: R and its version, or the program in C.

2,000 samples, 1,999,000 distances: 12.6 MB (16.0 in memory), written in 0.4 s and read
in 0.25; 13.0 MB with their counts of 300 features.

**Until 2026-12-26 these were JSON files**, with the object as a tree of nodes and long
vectors in base64: 21.3 MB for the same distances. Those files aren't read any more.


## Call records

What `--call` writes, and every result file holds as `call`:

```json
{
  "mieco_call": 1,
  "mieco_version": "0.1.0",
  "fn": "permanova",
  "inputs": {
    "dm": {
      "file": "bray.moxi",
      "md5": "183857d5c93d142550b2ee1c41e71a71",
      "call": {
        "mieco_call": 1, "mieco_version": "0.1.0", "fn": "bray",
        "inputs": {"counts": {"file": "otus.tsv", "samples": "columns", "md5": "..."}},
        "args": {}
      }
    },
    "data": {"file": "meta.tsv", "categorical": ["year"], "levels": {"dose": ["low", "high"]}, "missing": ["ND"], "md5": "..."}
  },
  "args": {"formula": "~ year + dose", "permutations": 999}
}
```

- `inputs` are the arguments given as files, by name: `file` as it was
  given, `part` (what followed `::`), how it was read (`samples`,
  `categorical`, `numeric`, `levels`, `missing`, `underscores`), its `md5`,
  and for a result file, the `call` that made it. A list of tables is
  `{"tables": {"taxa": {...}, "genes": {...}}}`.
- **`samples`** is `"rows"` or `"columns"`: where the samples were in a table
  of counts written as text. It is always written for such a table, the
  default and BIOM's too, and for no other file. In a record that lacks it, it
  is `columns`. Each table of a list has its own, which `--samples` on the
  command line replaces for all.
- `args` are the other arguments given, as `mieco_check()` reads them: a
  method's id for its alias, a whole number for `2.0`. A formula is as it was
  written. Defaults are not listed, `NULL` is `null`, and named values are an
  object. Values that a command line can't give (below) can be written here.
- Both are in the order of the function's arguments. `--cpus`, the output
  files and `--plot`'s flags aren't recorded: they don't change the result.
- It is written with two spaces of indentation and arrays of values on one
  line; inside a result file, as text without white space.

**`mieco run <file>`** takes a record, or a result file for the record in
it. Flags replace what it says: `mieco run call.json --counts other.tsv`. A
file whose MD5 differs is used, with a warning. **Where an input is gone and
has a `call`, that call is run first**, so a result file alone and the
original tables are enough to make a whole analysis again. File names are
relative to the folder that the program runs in. A file that a flag names is
read by the flags alone, not as the record says of the file it replaces: give
`--samples` or `--data.levels` again.

The record is of files, and R's own history (`.mieco$history`) of values;
a result file has both.


## Figures

- `--plot <file>` draws the result with `plot()`'s default plot for it, or
  with `--plot.type`. The format is the name's ending, `.svg`, `.pdf` or
  `.png`, or `--plot.format`, for a program whose files have other names.
  `--plot.width` and `--plot.height` are in inches (7 by 7), `--plot.dpi` is
  for PNG (150).
- `--plot.<argument>` is an argument of the plot, as the schema gives it for
  the kind of result: `--plot.groups site --plot.ellipses conf`. Its
  columns are the call's `--data`, unless `--plot.data` gives another file.
- A result file is drawn later, any number of times, by the `plot_*`
  functions: `mieco plot_scatter --x ord.moxi --groups site --data meta.tsv
  --plot fig.svg`. There the figure's arguments are flags of their own.
- A figure's bytes are not part of the contract; its content is that of R's
  plot.


## `mieco check` and `mieco schema`

- `mieco check` reads the inputs, checks the arguments with the evaluator of
  `mieco_check()` and `mieco_resolve()`, and prints, with status 0 or 2:

  ```
  {"ok": true,  "problems": [], "call": {...}}
  {"ok": false, "problems": [{"arg": "groups", "message": "...", "type": "invalid", "code": "unknown_column", "columns": ["sex"]}]}
  ```

  All problems, not the first, with the fields of `mieco_resolve()`'s. `type` is
  `invalid`, `missing` or `data`. `code` says what is wrong, for a program
  (`?mieco_resolve`, "Codes"; `input` is an input file that can't be read), and
  `columns`, `levels` and `features`, arrays, name what it is about, where there are any.
  The codes are part of the contract, as `arg` is; the wording is not.
- `mieco schema pcoa` prints one entry of `mieco_schema()`; with several
  names, or none (every function, 2 MB, 0.1 s), an object of them. A field
  of one value is a value, not an array, as `?mieco_schema` says of
  `auto_unbox`; `NA` is `null`, and `Inf` is `"Inf"`.
- Before a command runs, the same check is made, with the metadata of the
  samples that the input has.


## What Galaxy and nf-core need

They run the program in C, not this one: bioconda's package `mieco` holds it, with the Python package, and no R
([packaging.md](packaging.md), which has the recipe, the Galaxy tools and the nf-core modules, all made from the schema). What they
ask of a program, both programs do:

| They need | Here |
|:----------|:-----|
| a version command | `mieco --version` |
| a non-zero status and the message on stderr | "Exit status", "Messages" |
| no outputs but those declared | "The program's own flags" |
| threads from the job | `--cpus "$GALAXY_SLOTS"`, `--cpus $task.cpus`, for any function |
| files named `.dat` | input by its first bytes; `--plot.format`; `--result` takes any name |
| tabular data | tab-separated text in and out; a first line without `#` |
| a list of values from a form | one word each (`#for`), never joined by commas |
| extra arguments as text (`task.ext.args`) | flags in any order |
| re-running | the call record |


**Settings that a function passes to another** are its own flags, for all that R has them in `...`:
`mieco feature_volatility --max_depth 3 --n_folds 5` (the schema names them: `via` and `choices` of the
`...`, and as `default` what is another there than in `random_forest()`).


## What runs, and what can't be said

Measured from the schema on 2026-12-24. **366 of 389 functions run** (and
since 2026-12-31 the 10 `match_*`, as the `list_*` always did). Of
each, one call (the probe of `schema_probes.r`) was run as a command, and
its result file held what the call returns in R, value for value; the 42
`plot_*` functions drew every plot of every kind of result that the probes
give.

**The 13 that have no command** (status 3; `CLI_REASONS` in `R/cli.r`):

| | Functions |
|:--|:--|
| they describe mieco to a program, which `mieco schema` and `mieco check` do | `mieco_schema`, `mieco_check`, `mieco_resolve`, `mieco_data` |
| they are about a session of R | `is_mieco`, `result_parts`, `n_cpus`, `blas_threads`, `mieco_cli` |
| they read a file that every function reads itself, or write one that `mieco convert` writes | `read_biom`, `read_moxi`, `read_tree`, `write_biom` |

**Arguments.** The 366 functions have 2,899 (without `...`): 570 are files,
337 can be a file, 3 are lists of files, and 1,989 are plain values. The
`margin` of 236 functions is among these, and has no flag: `--samples` stands
for it. These can't be given in full:

| Argument | What is missing | In a call record |
|:---------|:----------------|:-----------------|
| `patterns` of `ancombc_trend()` (a list of matrices); of `alpha_clme()`, the choices can be given, matrices not | all of it | no |
| `pairs`, of 65 functions | an R function; indices can be given | no |
| `features`, `numerator`, `denominator`, `parts` (9 arguments) | features by number; names can be given | yes, as numbers |
| `parts` of `plot_ternary()` as sets of features | the sets | yes |
| `...` of `mantel_regression()`: distance matrices as terms | all of it; `--formula` can be given | no |
| `...` of the figures: R's graphical parameters | all but the six under "Flags" | no |
| colours named by group (`col`) | the names; colours in order can be given | no |


## Not yet built

- **The arguments in the table above.** For `mantel_regression()`, flags
  named by term are the plan: `--term geo=@geo.tsv`.
- **Sparse input.** Tables of text and moxi files are read as dense tables.
- **Speed of tables.** Writing a number takes R about 6 µs: 2,000 samples' square
  table takes half a minute, the same result as a moxi file less than a second.
- **Several results from one read** (every metric of `alpha_div()` as the
  columns of one table).
- **A test on Windows** of `exec/mieco.cmd`.


## Open decisions

For the owner, each with a recommendation. The code does what is recommended.

1. **The metadata's flag: `--data` or `--metadata`?** core_library.md's
   example has `--metadata`. *`--data`*: it is the argument's name in every
   function, and one exception would be the first of many.
2. **Closed (2026-12-25, the owner): a table of text has its samples in
   columns by default, and the flag is `--samples rows|columns`.** See "Where
   the samples are".
3. **Closed (2026-12-25, the owner): BIOM in the program?** Yes, JSON and text, through
   the vendored moxi code; not HDF5.
4. **Where does the table go when no file is named?** *To the standard
   output*, as other tools do. The alternative is silence, or an error.
5. **Unquoted `_` in trees.** Newick makes it a space, and so does
   `read_tree()`; ape and QIIME keep it. A tree from FastTree with `OTU_1`
   then has no tip `OTU_1`. *Keep `read_tree()`'s default and the flag*, but
   consider changing both: users will meet this one often.
6. **`exec/` or `inst/bin/` for the launcher?** *`exec/`*: "Writing R
   Extensions" has it for scripts, and R sets their mode on installing.
7. **MD5 for the inputs of a record?** It says that a file is the same, not
   that nobody forged it. *MD5*: base R has SHA-256 only since 4.5.
8. **Closed (2026-12-26): the threshold of base64.** Result files are moxi files.
9. **Is mieco's part of a result file frozen with the first release?** (It is version 2;
   version 1 was JSON.) *Yes*: new attributes may be added under the same version, and
   a reader ignores those it doesn't know; any other change is version 3.
