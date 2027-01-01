# The mieco Command-Line Program

Runs one command of the `mieco` program: any mieco function on files,
for a shell, a workflow (Galaxy, Nextflow) or another language. The
program itself is a small script that comes with the package and calls
`mieco_cli()`.

## Usage

``` r
mieco_cli(args = commandArgs(trailingOnly = TRUE))
```

## Arguments

- args:

  The words of the command after `mieco`, as a character vector, such as
  `c("shannon", "--counts", "counts.tsv")`. Default: those that
  `Rscript` was given.

## Value

The exit status, invisibly: `0` when the command did what it was asked,
`1` when a computation failed on valid input, `2` when the command or
its input is wrong, and `3` when it asks for what this program or this
installation can't do. Errors don't stop R: they are written to the
standard error, as warnings and notes are.

## Installing the program

The script is `system.file("exec", "mieco", package = "mieco")`. Link it
into a folder of your `PATH`:

    ln -s "$(Rscript -e 'cat(system.file("exec", "mieco", package = "mieco"))')" ~/.local/bin/mieco

On Windows, add its folder to the `PATH`: `mieco.cmd` there runs it.

## Commands

- `mieco <function> [--argument value ...]` runs a function.

- `mieco --help` lists the functions, and `mieco <function> --help` a
  function's flags.

- `mieco run <call.json>` runs a recorded call: one that `--call` wrote,
  or the one inside a result file.

- `mieco check <function> [--argument value ...]` says, as JSON, whether
  the call is valid, without running it.

- `mieco schema [<function> ...]` writes
  [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md)
  as JSON.

- `mieco predict --model <file> --counts <file>` says what a fitted
  model, the result file of
  [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md),
  [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md),
  [`coda_lasso_pairwise()`](https://cmmr.github.io/mieco/reference/coda_lasso.md),
  [`elastic_net()`](https://cmmr.github.io/mieco/reference/elastic_net.md),
  [`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md) or
  [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md),
  predicts for new samples: see
  [`predict.mieco()`](https://cmmr.github.io/mieco/reference/predict.mieco.md),
  and `mieco predict --help`.

- `mieco convert --counts <file> --out <file>` writes a count table,
  with what is known of its samples and features, as a moxi file or as a
  BIOM table. A moxi file made from a moxi file keeps all that it holds,
  but for what `--data`, `--tree` and `--keys` replace:
  `mieco convert --help`.

- `mieco --version` writes mieco's version.

## Flags

Every argument of the function is a flag of the same name:
`--permutations 999`. A flag takes the words up to the next one that
starts with `--`, so several values follow one another
(`--groups site day`); `--name=value` gives one value that may start
with `--`. `TRUE` is the flag alone or `true`, `FALSE` is `false`, and
`--null norm` gives `norm` as `NULL`. Among several values of a setting
that
[`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
varies, `NA` is the base run's (`--pseudocount NA 0.5 1`). Text is never
split or evaluated. A formula is text:
`--formula "~ site + (1 | subject)"`.

An argument that is an R object takes a file: a count table, metadata or
distances as tab-separated text, a moxi file
([`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md);
`file::matrix` names one of its matrices), a BIOM table
([`read_biom()`](https://cmmr.github.io/mieco/reference/read_biom.md)),
a tree in Newick format, or a result file that an earlier command wrote.
Any of them may be gzipped. Where an argument also takes column names or
other values, a file is written `@file`, and `@file::column` is one of
its columns. The first column of a table holds the names of its rows.

A count table written as text has its features in rows and its samples
in columns, as sequencing pipelines and BIOM write them;
`--samples rows` says that its samples are in rows. A last column named
`taxonomy` or `Consensus Lineage` is left out when the samples are in
columns. (A matrix given to the R functions has them in rows. The
program turns the table, and has no `--margin`.) A table that is written
back, such as rarefied counts, has its samples where the input had them.
Metadata has a row per sample, as have tables of alpha diversity and
ordinations.

What the command writes:

- `--out <file>`: the result's table, as
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) gives
  it, tab-separated. Without any of these flags it goes to the standard
  output.

- `--part <name> <file>`: another of its tables
  ([`result_parts()`](https://cmmr.github.io/mieco/reference/as.data.frame.mieco.md));
  `matrix` for distances as a square table.

- `--result <file>`: the whole result, for the next command, for R or
  Python, or for any program that reads moxi files
  (<https://github.com/cmmr/moxi>): the study that the command was given
  and, beside it, the result as matrices and tables of the format. Of a
  moxi file that was given, all goes along, its history too, to which
  the command is added; columns of `--data` take the place of those of
  the same names, and `--tree` that of the file's tree. Where an
  argument takes such a file, it takes the result when that is of its
  kind (`--dm bray.moxi`), else the study (`--data bray.moxi`).

- `--plot <file>`: a figure, `.svg`, `.pdf` or `.png`. `--plot.type`
  chooses which, and `--plot.<argument>` gives the plot's own arguments
  (`--plot.groups site`). `--plot.dpi` is of a `.png`: pixels to the
  inch, 150 by default. No graphics device is needed. Colours have CSS's
  names (`green` is `#008000`), as in Python.

- `--call <file>`: the call, for `mieco run`.

`--cpus` sets the number of threads. `--messages json` writes errors and
warnings as JSON, one per line. The columns of a metadata table are
numeric when all of their values are numbers; `--data.categorical year`,
`--data.numeric dose`, `--data.levels size small medium large` and
`--data.missing "not collected"` say otherwise.

## See also

[`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md),
from which the flags are made.

## Examples

``` r
    # The files that a shell would name.
    dir    <- tempfile()
    dir.create(dir)
    counts <- file.path(dir, 'counts.tsv')
    dm     <- file.path(dir, 'bray.moxi')
    write.table(t(ex_counts), counts, sep = '\t', quote = FALSE, col.names = NA)

    # mieco shannon --counts counts.tsv
    mieco_cli(c('shannon', '--counts', counts))
#> sample   shannon
#> Saliva   0.7411991015849714
#> Gums 0.36684449177453604
#> Nose 1.1422289927469582
#> Stool    0.048249516499453214

    # mieco bray --counts counts.tsv --result bray.moxi
    # mieco pcoa --dm bray.moxi --n_axes 2
    mieco_cli(c('bray', '--counts', counts, '--result', dm))
    mieco_cli(c('pcoa', '--dm', dm, '--n_axes', '2'))
#> sample   PCoA1   PCoA2
#> Saliva   -0.3891250302365657 -0.037217130564080506
#> Gums -0.39510993301317293    -0.05550726994417558
#> Nose 0.3179676448337845  0.5370743334646234
#> Stool    0.4662673184159539  -0.44434993295636716

    # What went wrong is on the standard error, and in the status.
    print(mieco_cli(c('pcoa', '--dm', dm, '--n_axes', 'two')))
#> [1] 2
```
