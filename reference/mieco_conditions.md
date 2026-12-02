# Errors and Warnings mieco Raises

Every error that mieco's R code raises is a condition of class
`mieco_error`, and most are of the subclass `mieco_input_error`. Other
packages and scripts can catch them by class with
[`tryCatch()`](https://rdrr.io/r/base/conditions.html) or
[`withCallingHandlers()`](https://rdrr.io/r/base/conditions.html), tell
a problem with the input apart from a failure of the computation, and
re-word a message in their own terms.

## Details

**Errors**

|  |  |  |
|----|----|----|
| Class | Raised when | Fields |
| `mieco_error` | Any error from mieco's R code: the parent of the classes below. Alone, the computation failed on input that was valid (a model that didn't converge, memory that couldn't be allocated). | `message` |
| `mieco_input_error` | An argument is invalid, or the data can't support the method (too few samples, a single group). | `arg`, `samples`, `columns` |
| `mieco_match_error` | The samples of the input and of the metadata (`data`, or a per-sample vector) can't be matched: missing, extra or duplicate names, or different numbers. A `mieco_input_error`. | `arg`, `samples` |
| `mieco_na_error` | A missing value (`NA`) where the method can't leave a sample out (see [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md)). A `mieco_input_error`. | `arg`, `samples`, `columns` |

The class vector of an input error is, for example,
`c("mieco_na_error", "mieco_input_error", "mieco_error", "error", "condition")`,
so `inherits(e, "mieco_input_error")` is `TRUE` for each subclass.

Fields, which are `NULL` when they don't apply:

- `arg` : The name of the argument at fault, such as `"groups"` or
  `"permutations"`, without backticks.

- `samples` : The names (or, for unnamed samples, the positions) of the
  samples at fault.

- `columns` : The columns of `data` at fault.

Messages name the argument in backticks, say what is wrong, and, where
it isn't plain, what to do. `arg` is set wherever one argument is at
fault; it is `NULL` for errors about the data as a whole (too few
samples for a method, a design that can't be fitted). Errors from
mieco's C code, and from checks of internal arguments that only the
tests use, are plain errors, as R's own are.

**Warnings**

|  |  |  |
|----|----|----|
| Class | Raised when | Fields |
| `mieco_warning` | The parent of mieco's classed warnings. | `message` |
| `mieco_na_dropped` | Samples with a missing value in a variable the call uses were left out (see [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md)). A `mieco_warning`. | `samples`, `columns`, `n_dropped`, `n_used` |

`samples` are the samples left out, `columns` the variables (columns of
`data`, or argument names) whose missing values left them out, and
`n_dropped` and `n_used` the numbers left out and analysed. Other
warnings are plain.

## See also

[mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md)
for the rule on missing values.

## Examples

``` r

    dm   <- bray(ex_counts)
    meta <- data.frame(
      row.names = rownames(ex_counts),
      site      = c('gut', 'gut', 'skin', 'skin'),
      ph        = c(6.1, NA, 7.2, 6.8) )

    # An input error: its class, the argument at fault, and the message.
    e <- tryCatch(
      permanova(dm, 'site', meta, permutations = -1),
      mieco_input_error = function (e) e )
    class(e)
#> [1] "mieco_input_error" "mieco_error"       "error"            
#> [4] "condition"        
    e$arg
#> [1] "permutations"
    conditionMessage(e)
#> [1] "`permutations` must be a whole number of at least 0, or a matrix with one permutation per row."

    # Re-word an error in your own argument names.
    try(tryCatch(
      permanova(dm, 'habitat', meta),
      mieco_input_error = function (e) {
        if (identical(e$arg, 'groups'))
          stop('`habitat` is not a column of the sample table.', call. = FALSE)
        stop(e) }))
#> Error : `habitat` is not a column of the sample table.

    # Samples that have no row in `data`.
    tryCatch(
      permanova(dm, 'site', meta[-1, ]),
      mieco_match_error = function (e) e$samples )
#> [1] "Saliva"

    # The samples left out for a missing value, and a quiet run.
    withCallingHandlers(
      mantel(dm, 'ph', meta, permutations = 100, seed = 1),
      mieco_na_dropped = function (w) {
        message('Left out: ', paste(w$samples, collapse = ', '))
        invokeRestart('muffleWarning') })
#> Left out: Gums
#> Mantel test (Pearson) of Bray-Curtis Dissimilarity
#> 
#> r = -0.9149, p = 1, z = -1.369
#> Permutations: 100 (free)
#> 
#> Correlation: Pearson's product-moment correlation
#> Alternative: greater (r is more positive than by chance)
#> Samples: 3
```
