# A Methods Paragraph for a Result

Describes how a result was made, as text for the methods section of a
manuscript: one sentence per mieco function in the result's history (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)), each with the
method's name, the call with the arguments that were given a value other
than the default, and the method's references, followed by those
references in full.

## Usage

``` r
methods_text(x, format = c("text", "markdown"))
```

## Arguments

- x:

  A mieco result (or a count table that mieco transformed).

- format:

  `"text"` (the default) for plain text, or `"markdown"`, which marks
  code with backticks, sets journal names in italics and writes DOIs as
  links.

## Value

A character vector of class `mieco` (kind `methods_text`). Its first
value, named `text`, is the paragraph. The others are the references it
cites, in full, sorted and named by their keys in
[`list_references()`](https://cmmr.github.io/mieco/reference/list_references.md).
[`print()`](https://rdrr.io/r/base/print.html) wraps it to the width of
the console; [`writeLines()`](https://rdrr.io/r/base/writeLines.html)
writes one value per line.

## Details

The text is a draft to edit, not a finished paragraph. It can only say
what the history holds:

- Count tables, metadata, trees and other large arguments are not in the
  history, so the text does not say what they were.

- For a function of several tables
  ([`rpca_joint()`](https://cmmr.github.io/mieco/reference/rpca_joint.md),
  [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md)), the
  text names them, in quotes, and says which table each step before it
  prepared.

- The sentence of
  [`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md)
  gives the levels in the order tested.

- What was done to the data outside mieco, or before a result passed
  through another package, is not in it either.

- Arguments left at their defaults are not shown, apart from the number
  of permutations and each method's key settings (such as the orders `q`
  of
  [`hill_extrapolation()`](https://cmmr.github.io/mieco/reference/hill_extrapolation.md)),
  which are shown whether given or not.

- Methods that
  [`list_methods()`](https://cmmr.github.io/mieco/reference/wrappers.md)
  lists are named and cited from their registry rows. Every other
  function that returns a result has a sentence of its own, citing the
  method's main references from its help page (that page may cite more).

## See also

[mieco](https://cmmr.github.io/mieco/reference/mieco.md) for the
history,
[`list_references()`](https://cmmr.github.io/mieco/reference/list_references.md).

## Examples

``` r
    counts <- rarefy(ex_counts, seed = 1)
#> depth = 345: the smallest that keeps 10% of the observations.
    dm     <- bray(counts)
    meta   <- data.frame(
      row.names = rownames(ex_counts),
      depth     = rowSums(ex_counts) )

    methods_text(pcoa(dm))
#> Counts were rarefied to an even sampling depth (rarefy(seed = 1, depth = 345)).
#> Dissimilarities between samples were measured by Bray-Curtis Dissimilarity
#> (bray(); Bray & Curtis 1957). Samples were ordinated by Principal Coordinates
#> Analysis (pcoa(); Gower 1966). Analyses were run with the R package mieco
#> (version 0.1.0) in R 4.6.2.
#> 
#> References
#> 
#> Bray, J. R., & Curtis, J. T. (1957). An ordination of the upland forest
#>     communities of southern Wisconsin. Ecological Monographs, 27(4), 325-349.
#>     https://doi.org/10.2307/1942268
#> Gower, J. C. (1966). Some distance properties of latent root and vector methods
#>     used in multivariate analysis. Biometrika, 53(3-4), 325-338.
#>     https://doi.org/10.1093/biomet/53.3-4.325

    test <- permanova(dm ~ depth, meta, permutations = 199, seed = 1)
    txt  <- methods_text(test, format = 'markdown')
    txt[['text']]
#> [1] "Counts were rarefied to an even sampling depth (`rarefy(seed = 1, depth = 345)`). Dissimilarities between samples were measured by Bray-Curtis Dissimilarity (`bray()`; Bray & Curtis 1957). Dissimilarities were tested by Permutational Multivariate Analysis of Variance (`permanova(dm = dm ~ depth, permutations = 199, seed = 1)`; Anderson 2001; McArdle & Anderson 2001), with 199 permutations. Analyses were run with the R package mieco (version 0.1.0) in R 4.6.2."
    names(txt)
#> [1] "text"         "anderson2001" "bray1957"     "mcardle2001" 
```
