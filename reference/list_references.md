# The References mieco Cites

Every reference cited in mieco's help pages and in the `citation` column
of its method registries
([`list_methods()`](https://cmmr.github.io/mieco/reference/wrappers.md)),
once, with the key that cites it. A program can show a method's
references from its registry row; the help pages print theirs from the
same table.

## Usage

``` r
list_references(keys = NULL)
```

## Arguments

- keys:

  Keys to look up, such as `"bray1957"`. `NULL` (the default) for all.

## Value

A data frame with a row per reference, in the order of `keys` (or sorted
by key):

- `key`: the key: the first author's surname and the year, with a letter
  when that is not enough (`"chao2014a"`), or a name for software
  (`"vegan"`).

- `authors`, `year`, `title`, `source`: read from the text: the authors
  as written, the year (`NA` for undated software), the title, and the
  journal or publisher (`NA` where the text has none).

- `doi`: the DOI, or `NA`.

- `text`: the whole reference, as the help pages print it, in markdown
  with Rd's `\doi{}` and `\url{}`.

## Examples

``` r
    list_references(c('bray1957', 'zhou2022b'))[, c('key', 'year', 'source', 'doi')]
#>         key year                source                        doi
#> 1  bray1957 1957 Ecological Monographs            10.2307/1942268
#> 2 zhou2022b 2022        Genome Biology 10.1186/s13059-022-02655-5

    # The references of a method, from its registry row.
    m <- list_methods('da_test')
    list_references(strsplit(m$citation[m$id == 'linda'], ' ')[[1]])$text
#> [1] "Zhou, H., He, K., Chen, J., & Zhang, X. (2022). LinDA: linear models for differential abundance analysis of microbiome compositional data. *Genome Biology*, 23, 95. \\doi{10.1186/s13059-022-02655-5}"
```
