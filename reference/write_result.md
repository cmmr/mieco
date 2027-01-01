# Write and Read Results

`write_result()` writes a result of any of mieco's functions to a file,
and `read_result()` reads it back: the same object, to the last bit,
with its attributes and the history that
[`methods_text()`](https://cmmr.github.io/mieco/reference/methods_text.md)
tells. Unlike [`saveRDS()`](https://rdrr.io/r/base/readRDS.html)'s, the
file can be read without R: by mieco's Python package
(`mieco.read_result()`), by its command-line program
([`mieco_cli()`](https://cmmr.github.io/mieco/reference/mieco_cli.md),
whose `--result` files these are), and by any program that reads moxi
files.

## Usage

``` r
write_result(x, file)

read_result(file)
```

## Arguments

- x:

  A result: what any of mieco's functions returned, such as distances,
  an ordination, a table of tests, a normalized table of counts, or a
  tree.

- file:

  The name of a file. `write_result()` replaces the file if there is
  one, and gzips it when the name ends in `.gz`; `read_result()` takes a
  gzipped one too. The usual ending is `.moxi`.

## Value

`write_result()` returns `file`, invisibly. `read_result()` returns the
result.

## What is in the file

A result file is a moxi file (<https://github.com/cmmr/moxi>). Beside
the result itself, it has the result's numbers as the format's own
matrices and tables where they have a place there: distances and
coordinates are matrices, and alpha diversities are columns of the
samples' metadata, for
[`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md) and
other programs. It also has the sentences and references of
[`methods_text()`](https://cmmr.github.io/mieco/reference/methods_text.md).

Its history has a step for the function: the arguments, what to cite,
and

- `time`: when the file was written.

- `environment`: what it was written with, as JSON: the operating system
  and the architecture, the versions of mieco, of its core and of R, and
  those of the packages that take part.

- `duration`: the seconds that the function's call took. It is known for
  the results of the last 64 calls of a session, and missing for any
  other, such as one that
  [`readRDS()`](https://rdrr.io/r/base/readRDS.html) gave.

So two files of one result have the same content, but not the same
bytes. Where output has to be the same on every run, set the environment
variable `SOURCE_DATE_EPOCH`, seconds since 1970: the time is then that,
and no duration is written.

The table of counts that a result was made from isn't in it, unless the
command-line program wrote it.

## What a file can't hold

Functions, environments, and R objects of other packages' own types,
such as the model that `ord_surface(keep_gam = TRUE)` keeps: they are an
error. A formula comes back without the environment that it was written
in, so that its variables are looked for in `data` alone.

## See also

[`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md) and
[`read_biom()`](https://cmmr.github.io/mieco/reference/read_biom.md),
for tables of counts;
[`result_parts()`](https://cmmr.github.io/mieco/reference/as.data.frame.mieco.md).

## Examples

``` r
    file <- tempfile(fileext = '.moxi')
    ord  <- pcoa(bray(ex_counts))
    write_result(ord, file)

    back <- read_result(file)
    identical(back, ord)
#> [1] TRUE
    cat(methods_text(back))
#> Dissimilarities between samples were measured by Bray-Curtis Dissimilarity (bray(); Bray & Curtis 1957). Samples were ordinated by Principal Coordinates Analysis (pcoa(); Gower 1966). Analyses were run with the R package mieco (version 0.1.0) in R 4.6.2. Bray, J. R., & Curtis, J. T. (1957). An ordination of the upland forest communities of southern Wisconsin. Ecological Monographs, 27(4), 325-349. https://doi.org/10.2307/1942268 Gower, J. C. (1966). Some distance properties of latent root and vector methods used in multivariate analysis. Biometrika, 53(3-4), 325-338. https://doi.org/10.1093/biomet/53.3-4.325
```
