# Read and Write BIOM Tables

BIOM is the format in which QIIME, `biom-format` and other tools keep
count tables. `read_biom()` reads both of its forms that are text: JSON
(BIOM 1.0), and the classic table, which begins with `#OTU ID` and which
`biom convert --to-tsv` writes. `write_biom()` writes them.

## Usage

``` r
read_biom(file, sparse = FALSE)

write_biom(
  counts,
  file,
  data = NULL,
  taxonomy = NULL,
  format = c("json", "table"),
  margin = 1L
)
```

## Arguments

- file:

  The name of a file. `read_biom()` takes a gzipped one too, and
  `write_biom()` writes one when the name ends in `.gz`.

- sparse:

  Return the counts as a sparse matrix? See
  [`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md).
  Default: `FALSE`.

- counts:

  A count table: a matrix with a row per sample, or an rbiom, phyloseq,
  SummarizedExperiment or moxi object, whose sample metadata and
  taxonomy are written with it.

- data:

  Sample metadata: a data frame with the names of the samples as row
  names, or in their order. Only written as JSON. Default: `NULL`, what
  `counts` holds.

- taxonomy:

  The taxonomy of the features: a matrix or data frame with a column per
  rank, or a vector of `";"`-separated lineages. Default: `NULL`, what
  `counts` holds.

- format:

  `"json"` or `"table"`, the classic table. Default: `"json"`.

- margin:

  The margin of `counts` that has the samples: `1` for rows, `2` for
  columns. Ignored for an object that says it itself. Default: `1`.

## Value

`read_biom()` returns an object of class `"moxi"`, as
[`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md)
does, which mieco's functions take as `counts` and as `data`. Its matrix
is called `"counts"`, with the samples in rows; metadata of the samples
and of the features are the `fields` of the axes `"samples"` and
`"features"`; and the taxonomy is the hierarchy `"taxonomy"`.
`write_biom()` returns `file`, invisibly.

## What is read

- **Counts.** Numbers written without a decimal point or an exponent are
  integers, as is a JSON table of the type `"int"`; `5.0` is a double.
  An empty cell, `NA`, `NaN` and JSON's `null` are missing values.

- **Taxonomy.** The metadata of the features called `taxonomy` (or
  `taxon`, `lineage`, `ConsensusLineage`, `classification`), and in a
  classic table the last column when it has such a name, are taken apart
  into ranks: `k__Bacteria; p__Firmicutes` gives a `Kingdom` and a
  `Phylum`. Placeholders such as `g__`, `Unassigned` and `unclassified`
  are missing values. `taxonomy = TRUE`, and `feature_groups` with the
  name of a rank, then work as with any other object that holds a
  taxonomy. In JSON, such metadata whose values are numbers are no
  taxonomy, but a column like any other.

- Two samples, or two features, of one name are an error. Two columns of
  metadata whose names differ in letter case alone, `Site` and `site`,
  become `Site` and `site_1`, with a warning: letter case tells no two
  apart in a moxi object.

## BIOM 2

BIOM 2.0 and 2.1 are HDF5 files, which mieco neither reads nor writes:
that needs a library that is larger than mieco.
`biom convert -i table.biom -o table.json --to-json` makes a file that
`read_biom()` reads.

## What is written

What the format has no place for is left out: a tree, and metadata that
are dates or factors as such (their text is written). Of a moxi object,
a message lists what was: its other matrices and tables, attributes, the
history. A moxi file keeps all of it: `mieco convert`
([`mieco_cli()`](https://cmmr.github.io/mieco/reference/mieco_cli.md))
writes one. A missing count is `null` in JSON, which other programs may
refuse, and `NA` in a classic table. The time in a JSON file is the
current one, or that of the environment variable `SOURCE_DATE_EPOCH`
where output has to be the same on every run.

## See also

[`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md),
for a format that holds more;
[`read_tree()`](https://cmmr.github.io/mieco/reference/read_tree.md).

## Examples

``` r
    file <- tempfile(fileext = '.biom')
    tax  <- c(Kingdom = 'Bacteria', Phylum = 'Bacteroidetes')
    tax  <- matrix(tax, ncol(ex_counts), 2, byrow = TRUE,
                   dimnames = list(colnames(ex_counts), names(tax)))
    write_biom(ex_counts, file, taxonomy = tax)

    x <- read_biom(file)
    x
#> <moxi>
#> 
#> axes
#> ├── samples <n = 4, 0 fields>
#> └── features <n = 6, 2 fields>
#>     └── taxonomy <hierarchy: Kingdom, Phylum>
#> 
#> matrices
#> └── counts <float64: 4 samples × 6 features>
    shannon(x)
#>     Saliva       Gums       Nose      Stool 
#> 0.74119910 0.36684449 1.14222899 0.04824952 
    count_rollup(x, 'Phylum')
#>        Bacteroidetes
#> Saliva           345
#> Gums             886
#> Nose            1011
#> Stool            615

    # The classic table.
    write_biom(x, file, format = 'table')
    readLines(file)
#> [1] "# Constructed from biom file"                                  
#> [2] "#OTU ID\tSaliva\tGums\tNose\tStool\ttaxonomy"                  
#> [3] "Streptococcus\t162\t793\t22\t1\tk__Bacteria; p__Bacteroidetes" 
#> [4] "Bacteroides\t2\t4\t2\t611\tk__Bacteria; p__Bacteroidetes"      
#> [5] "Corynebacterium\t0\t0\t498\t1\tk__Bacteria; p__Bacteroidetes"  
#> [6] "Haemophilus\t180\t87\t2\t1\tk__Bacteria; p__Bacteroidetes"     
#> [7] "Propionibacterium\t1\t1\t251\t0\tk__Bacteria; p__Bacteroidetes"
#> [8] "Staphylococcus\t0\t1\t236\t1\tk__Bacteria; p__Bacteroidetes"   
```
