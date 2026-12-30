# Read a moxi file

A moxi file (<https://github.com/cmmr/moxi>) holds a whole dataset: any
number of matrices over one set of samples, the metadata of the samples
and features, taxonomies and phylogenetic trees. `read_moxi()` reads it
into an object of class `"moxi"`, which mieco's functions take as they
take an rbiom or phyloseq object: as `counts`, with its tree and
taxonomy, and as `data`.

## Usage

``` r
read_moxi(file, matrix = NULL, sparse = FALSE, verify = TRUE)
```

## Arguments

- file:

  The name of a moxi file.

- matrix:

  The name of the matrix that mieco's functions are to use, such as
  `"16s"`. All matrices are read in any case: this sets the object's
  `attributes$default`. With `NULL`, that stays as the file has it.
  Default: `NULL`.

- sparse:

  Return the matrices that the file stores as sparse as sparse matrices
  (`dgCMatrix`, or `lgCMatrix` for `TRUE` and `FALSE`)? They take less
  memory when most of the values are zero, and mieco's functions read
  them as they are. One that is mostly missing, which the file stores
  without its missing cells, is an ordinary matrix in any case: in a
  sparse one the cells that it leaves out are zeros. Needs the Matrix
  package, which comes with R. Default: `FALSE`, ordinary matrices.

- verify:

  Check the file first: every rule of the format, and the hash that
  covers all of its bytes, so that any damage is found. `FALSE` saves
  the time this takes, for a file that was checked before. Default:
  `TRUE`.

## Value

An object of class `"moxi"`, with the contents that `moxi_read()` of the
moxi R package (<https://github.com/cmmr/moxi>) returns, so it can be
used with either package. It is a list, whose parts can be read and
changed like those of any list:

- `version` : The version of the file format.

- `sha256` : The hash that identifies the file, as 64 hexadecimal
  digits. It is the one stored in the file, not the one that `sha256sum`
  gives.

- `attributes` : A named list of what the file says about the dataset,
  such as `title`, `data_citation` and `data_license`. `default` is the
  name of the matrix to use when none is named; `subject_key` and
  `time_key` are the names of columns (see below).

- `axes` : A named list of the samples, of each kind of feature, and of
  any other table, such as that of the subjects. An axis has a `role`
  (`"sample"`, `"feature"`, `"subject"` or `"other"`) and `fields`, a
  data frame of metadata with the names of the samples or features as
  row names.

- `matrices` : A named list. A matrix has `values`, with row and column
  names; `row_axis` and `col_axis`, the names of its axes; `row_fields`
  and `col_fields`, metadata that belong to this matrix only, such as
  its sequencing run; and its `attributes`, such as `value_type`. Whole
  numbers that the file keeps as integers are integers in R, too. They
  are doubles in a sparse matrix, and where one is beyond 2^31 - 1;
  `type` is then `"integer"`.

- `trees` : A named list. A tree is kept as the file has it, with the
  number of each node's `parent`; it is not a `phylo` object.

- `hierarchies` : A named list of the taxonomies and other
  classifications. `levels` are names of columns of the axis's `fields`.

- `history`, `history_info` : The steps that made the data.

The documentation of the moxi package describes every part. The object
also has the class `"mieco"`, after `"moxi"`, so that it prints as a
summary of what it holds whether or not that package is loaded.

## Versions of the format

This function reads version 0.3 of the format, which is still a draft.
Files of earlier versions are refused: write them again from their
sources, with the current moxi package or program.

## What mieco takes from the object

Give the object as `counts` or `data` to any function that takes an
rbiom or phyloseq object (see **Input Types** in
[`bray()`](https://cmmr.github.io/mieco/reference/bray.md)):

- **Counts:** the matrix named by `attributes$default`, or else the only
  one. With several matrices and no default, it is an error that lists
  their names: give one of them as `matrix`. The samples may be in its
  rows or its columns. A matrix of samples by samples (a distance
  matrix), or without samples, is an error.

- **Sample metadata** (`data`): the `fields` of the samples of that
  matrix, then the metadata that belong to the matrix only; a column
  whose name is already taken is named `<matrix>.<name>`.

- **Taxonomy** (`taxonomy = TRUE`, and `feature_groups` naming a rank):
  the classification of the matrix's features named `"taxonomy"`, or
  else the only one.

- **Tree** (`tree`, when it isn't given): the tree of the matrix's
  features named `"phylogeny"`, or else the only one, as a `phylo`
  object with its nodes numbered as
  [`read_tree()`](https://cmmr.github.io/mieco/reference/read_tree.md)
  numbers them. A branch without a length gets 0. Unlike with
  [`read_tree()`](https://cmmr.github.io/mieco/reference/read_tree.md),
  the length of the root is kept, as `root.edge`. A tree given as `tree`
  is used instead, such as the same one with another root
  ([`root_midpoint()`](https://cmmr.github.io/mieco/reference/root_midpoint.md)).

- **The subject and the time of the samples** (`subjects`, and `states`
  or `time`, when a function needs them and they aren't given): the
  columns that the object's `subject_key` and `time_key` name, the
  samples' own `attributes` before the file's. See **Keys**.

- **Negative controls** (`neg` of
  [`decontam()`](https://cmmr.github.io/mieco/reference/decontam.md) and
  [`decontam_not()`](https://cmmr.github.io/mieco/reference/decontam.md),
  when it isn't given): a column `samp_category` in MIxS's words, when
  it says `"negative control"` of a sample.

With several classifications or trees and none of the usual name, none
is used, with a warning. Features that the file leaves out of its tree
have no tip, and the functions that need a tree need one for every
feature.

## Keys

A file can say which columns hold whom each sample is of (`subject_key`)
and when it was taken (`time_key`), whatever they are called. The
functions that need these,
[`ctf()`](https://cmmr.github.io/mieco/reference/ctf.md),
[`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md),
[`first_differences()`](https://cmmr.github.io/mieco/reference/first_differences.md),
[`first_distances()`](https://cmmr.github.io/mieco/reference/first_distances.md),
[`nmit()`](https://cmmr.github.io/mieco/reference/nmit.md),
[`principal_response_curves()`](https://cmmr.github.io/mieco/reference/principal_response_curves.md)
(`time`),
[`subject_summary()`](https://cmmr.github.io/mieco/reference/subject_summary.md)
(`states` only for a `measure` over time) and
[`volatility()`](https://cmmr.github.io/mieco/reference/volatility.md),
then take them from the object given as `data`, or else as `counts`:
`nmit(x)` is `nmit(x, subjects = 'patient')`, and its history says the
same. An argument that is given is used in any case, `NULL` too.
Functions that can do without subjects never take them so, as they would
run another test:
[`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
say, is paired only when `subjects` is given.

`mieco convert --keys subject=patient time=day`
([`mieco_cli()`](https://cmmr.github.io/mieco/reference/mieco_cli.md))
writes such a file, and so does the moxi package. The column of the
subjects comes back as text.

## Missing values

A cell that is missing in the file is `NA`, however the file stores its
matrix, which is not the same as zero. Sequence counts normally have
none. Many of mieco's functions refuse a table with `NA`, and the
results of others are `NA` for the samples that have one: first replace
them, or leave out their features, as suits the data. Missing metadata
are `NA` too; see
[mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md)
for how they are handled.

## Writing files

mieco only reads studies from moxi files; its own results it writes and
reads too
([`write_result()`](https://cmmr.github.io/mieco/reference/write_result.md)).
The moxi R package also writes studies, makes such objects from matrices
and data frames, and turns their trees into `phylo` objects; mieco
doesn't need it.

## See also

[`read_tree()`](https://cmmr.github.io/mieco/reference/read_tree.md),
for a tree in a file of its own;
[`count_rollup()`](https://cmmr.github.io/mieco/reference/count_rollup.md).

## Examples

``` r
    # `ex_counts` and `ex_tree`, with made-up sample metadata.
    file <- system.file('extdata', 'example.moxi', package = 'mieco')
    x    <- read_moxi(file)
    x
#> <moxi>, format version 0.3
#> description: The example dataset of the mieco R package. The sample metadata ...
#> file_writer: mieco data-raw/example_moxi.r
#> file_written: 2026-12-22 00:00:00 UTC
#> title: Genera on four human body sites
#> axes:
#>   sample  sample   4 entries, 3 fields
#>   16s     feature  6 entries, 5 fields
#> matrices:
#>   16s  4 x 6  (sample x 16s), integer
#> trees:
#>   phylogeny  on 16s, 5 internal nodes
#> hierarchies:
#>   taxonomy  on 16s: Phylum > Class > Order > Family

    x$matrices[['16s']]$values
#>        Streptococcus Bacteroides Corynebacterium Haemophilus Propionibacterium
#> Saliva           162           2               0         180                 1
#> Gums             793           4               0          87                 1
#> Nose              22           2             498           2               251
#> Stool              1         611               1           1                 0
#>        Staphylococcus
#> Saliva              0
#> Gums                1
#> Nose              236
#> Stool               1
    x$axes$sample$fields
#>        habitat age  collected
#> Saliva    oral  34 2024-03-04
#> Gums      oral  41 2024-03-04
#> Nose     nasal  29 2024-03-05
#> Stool      gut  38       <NA>

    # The object goes straight into mieco's functions.
    faith(x)
#> Saliva   Gums   Nose  Stool 
#>    180    191    215    202 
    count_rollup(x, 'Phylum')
#>        Actinobacteriota Bacteroidota Firmicutes Proteobacteria
#> Saliva                1            2        162            180
#> Gums                  1            4        794             87
#> Nose                749            2        258              2
#> Stool                 1          611          2              1
    permanova(bray(x), ~ age, data = x)
#> Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity
#> 
#> F = 0.954, p = 0.65, z = -0.2904
#> Permutations: 999 (free)
#> 
#> Model R2 = 0.323. Model tested as a whole:
#> 
#>          Df SumOfSqs    R2     F Pr(>F)
#> Model     1   0.4168 0.323 0.954   0.65
#> Residual  2   0.8738 0.677             
#> Total     3   1.2907 1.000             

    # And wherever a tree is wanted, it stands for its tree.
    root_midpoint(x)
#> $edge
#>       [,1] [,2]
#>  [1,]    7    5
#>  [2,]    7    8
#>  [3,]    8    6
#>  [4,]    8    9
#>  [5,]    9   10
#>  [6,]   10    1
#>  [7,]   10    2
#>  [8,]    9   11
#>  [9,]   11    3
#> [10,]   11    4
#> 
#> $edge.length
#>  [1] 58.5  9.5 44.0 13.0 12.0 18.0 11.0 12.0 24.0 13.0
#> 
#> $Nnode
#> [1] 5
#> 
#> $tip.label
#> [1] "Streptococcus"     "Staphylococcus"    "Corynebacterium"  
#> [4] "Propionibacterium" "Bacteroides"       "Haemophilus"      
#> 
#> attr(,"class")
#> [1] "phylo"
#> attr(,"order")
#> [1] "cladewise"
```
