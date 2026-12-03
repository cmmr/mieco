# Print mieco's Results

A mieco result prints as what it is. Tables, ordinations and distance
matrices print a preview, in the manner of the tibble package, rather
than every value: a header saying what the object is (a data frame,
matrix or `dist`) and how big, and its title; the first rows, with each
column's type under its name; as many columns as fit the console; and a
footer counting the rows and columns left out and naming the object's
other attributes. Tests and models print a summary, and vectors and
other matrices print as themselves. The `.mieco` attribute (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)) is never
shown. The object itself is unchanged: `as.data.frame(x)`,
`as.matrix(x)` or `unclass(x)` print it in full.

## Usage

``` r
# S3 method for class 'mieco'
print(x, ...)
```

## Arguments

- x:

  A mieco result.

- ...:

  Arguments for the result's printout. For the previews:

  - `n`: the number of rows to print (samples, for a distance matrix).
    `NULL`, the default, prints every row of up to 20, and the first 10
    of more; `Inf` prints them all.

  - `width`: the width of the output, in characters: columns that don't
    fit are left out and named in the footer. Default
    `getOption("width")`.

  - `digits`: the significant digits of each number. Default `3`.

  For a test, `digits`. A community-types result (see
  [mieco_types](https://cmmr.github.io/mieco/reference/mieco_types.md))
  prints its types and how their number was chosen before its first
  samples.

## Value

`x`, invisibly.

## Examples

``` r
    # An ordination: the first rows of its coordinates.
    ord <- pcoa(bray(iris[, 1:4]))
    ord
#> # A matrix: 150 samples × 3 axes
#> # Principal Coordinates Analysis of Bray-Curtis Dissimilarity
#> # % of variance: 89.0, 9.3, 2.9
#>    PCoA1   PCoA2    PCoA3
#>  1 0.169 -0.0259 -0.00505
#>  2 0.171  0.0235  0.0308
#>  3 0.187 -0.0032  0.0322
#>  4 0.18   0.0113  0.0372
#>  5 0.176 -0.03   -0.00613
#>  6 0.136 -0.0398 -0.0431
#>  7 0.186 -0.0182  0.0156
#>  8 0.167 -0.0165  0.00287
#>  9 0.194  0.0406  0.0413
#> 10 0.171  0.011   0.0286
#> # … 140 more samples
#> # Use print(x, n = ...) to see more samples
#> # Attributes: method, eig, prop, trace, correction, constant
    print(ord, n = 3, digits = 2)
#> # A matrix: 150 samples × 3 axes
#> # Principal Coordinates Analysis of Bray-Curtis Dissimilarity
#> # % of variance: 89.0, 9.3, 2.9
#>   PCoA1   PCoA2   PCoA3
#> 1  0.17 -0.026  -0.0051
#> 2  0.17  0.023   0.031
#> 3  0.19 -0.0032  0.032
#> # … 147 more samples
#> # Use print(x, n = ...) to see more samples
#> # Attributes: method, eig, prop, trace, correction, constant

    # A distance matrix: the top-left corner of its lower triangle.
    bray(iris[, 1:4])
#> # A dist: 150 samples (lower triangle)
#> # Bray-Curtis Dissimilarity
#>         1      2      3      4      5      6      7      8      9     10
#> 2  0.0355
#> 3  0.0408 0.0265
#> 4  0.051  0.0265 0.0213
#> 5  0.0098 0.0355 0.0408 0.051
#> 6  0.0556 0.0909 0.0962 0.0962 0.0556
#> 7  0.0352 0.0417 0.0262 0.0262 0.0352 0.0806
#> 8  0.0148 0.0306 0.0359 0.0359 0.0148 0.0605 0.0303
#> 9  0.0681 0.0326 0.0383 0.0273 0.0681 0.123  0.043  0.0632
#> 10 0.0404 0.0157 0.0316 0.0211 0.0404 0.0857 0.0466 0.0254 0.0486
#> 11 0.0286 0.064  0.0693 0.0693 0.0286 0.027  0.0634 0.0335 0.0964 0.0588
#> # … 139 more samples
#> # Use print(x, n = ...) to see more samples
#> # Attributes: method

    # A test: a summary.
    permanova(bray(iris[, 1:4]), ~ Species, iris, permutations = 99)
#> Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity
#> 
#> F = 532.7, p = 0.01, z = 550.9
#> Permutations: 99 (free)
#> 
#> Model R2 = 0.8788. Model tested as a whole:
#> 
#>           Df SumOfSqs     R2     F Pr(>F)   
#> Model      2   2.3173 0.8788 532.7   0.01 **
#> Residual 147   0.3197 0.1212                
#> Total    149   2.6370 1.0000                
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

    # The values as a plain matrix.
    head(unclass(ord))
#>          PCoA1       PCoA2        PCoA3
#> [1,] 0.1692812 -0.02591990 -0.005053611
#> [2,] 0.1706354  0.02346821  0.030848760
#> [3,] 0.1870090 -0.00320247  0.032221661
#> [4,] 0.1801593  0.01132449  0.037211653
#> [5,] 0.1763516 -0.02998591 -0.006128668
#> [6,] 0.1363264 -0.03979963 -0.043074846
```
