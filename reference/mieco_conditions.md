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
| `mieco_dependency_error` | A function needs a package that is not installed: one of R's recommended packages that mieco suggests, such as mgcv for [`ord_surface()`](https://cmmr.github.io/mieco/reference/ord_surface.md). Not an input error. | `package` |

The class vector of an input error is, for example,
`c("mieco_na_error", "mieco_input_error", "mieco_error", "error", "condition")`,
so `inherits(e, "mieco_input_error")` is `TRUE` for each subclass.

Fields, which are `NULL` when they don't apply:

- `arg` : The name of the argument at fault, such as `"groups"` or
  `"permutations"`, without backticks.

- `samples` : The names (or, for unnamed samples, the positions) of the
  samples at fault.

- `columns` : The columns of `data` at fault.

Those of
[`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
have `code`, `levels`, `features` and `problems` too, for a program that
calls it.

Messages name the argument in backticks, say what is wrong, and, where
it isn't plain, what to do. `arg` is set wherever one argument is at
fault; it is `NULL` for errors about the data as a whole (too few
samples for a method, a design that can't be fitted). The C code's
errors about the data or the arguments (a normalization undefined for
the data, such as `norm = 'rle'` with no feature in every sample, or
values a method can't take) are input errors too, with their `arg` (and
`samples`, where one sample is at fault). Errors from checks of internal
arguments that only the tests use, and from failed computations, are
plain errors, as R's own are.

**Warnings**

|  |  |  |
|----|----|----|
| Class | Raised when | Fields |
| `mieco_warning` | The parent of mieco's classed warnings. | `message` |
| `mieco_na_dropped` | Samples with a missing value in a variable the call uses were left out (see [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md)). A `mieco_warning`. | `samples`, `columns`, `n_dropped`, `n_used` |
| `mieco_sinks_dropped` | Sinks with fewer reads than [`sourcetracker()`](https://cmmr.github.io/mieco/reference/sourcetracker.md)'s `sink_depth` or [`feast()`](https://cmmr.github.io/mieco/reference/feast.md)'s `depth` (or with no reads) were left out. A `mieco_warning`. | `samples` |
| `mieco_invalid_distances` | Distances computed by a metric (see [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md)) are not finite (NaN or infinite), or are negative for a metric that can't be: the metric isn't defined for some of the values, as an abundance metric isn't for negative ones. A `mieco_warning`. | `samples` |

`samples` are the samples left out, `columns` the variables (columns of
`data`, or argument names) whose missing values left them out, and
`n_dropped` and `n_used` the numbers left out and analysed. Other
warnings are plain.

**Messages**

|  |  |  |
|----|----|----|
| Class | Signalled when | Fields |
| `mieco_auto` | An argument given as `"auto"` (its default, where it has one) was chosen from the data, such as [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md)'s `n_folds`, or the `pseudocount` of a table with zeros; or the default candidates of [`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md) and [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md) left columns out. Of class `c("mieco_auto", "message", "condition")`. | `fn`, `arg`, `value`, `columns` |
| `mieco_keys` | Arguments that weren't given were taken from what a moxi file says of its samples (only when that is on: see [mieco_key_defaults](https://cmmr.github.io/mieco/reference/mieco_key_defaults.md)): `value` has the columns, named by argument, and `arg` the first of these. Of class `c("mieco_keys", "message", "condition")`. | `fn`, `arg`, `value` |

Saying what `"auto"` chose is what it is for, not a sign of trouble: the
`message` is one short line, such as
`"n_folds = 2: the smallest class has 2 samples."`, which mieco prints
to the standard output (not, as
[`message()`](https://rdrr.io/r/base/message.html) does, to the standard
error). `fn` is the function whose argument it is (the outermost one
running that takes the argument, so a wrapper's name rather than its
method's), `arg` the argument, `value` the value chosen, ready to show
(one value, or a few; a number that isn't round, such as
[`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md)'s
`perplexity`, to 3 or 4 digits, which the history keeps whole), and
`columns` the columns of `data` left out (`NULL` otherwise). Each
argument is said once per call, however many fits the call makes.
Nothing is said where the choice changes nothing (no pseudocount for a
table without zeros). As for any message,
[`suppressMessages()`](https://rdrr.io/r/base/message.html) silences it,
and a calling handler for `"mieco_auto"` (or `"message"`) can take it
and muffle it with
[`invokeRestart()`](https://rdrr.io/r/base/conditions.html)`("muffleMessage")`.
The result records the value chosen, not `"auto"`, in its history (see
[`methods_text()`](https://cmmr.github.io/mieco/reference/methods_text.md)).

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
      mantel(dm, 'ph', meta, permutations = 99, seed = 1),
      mieco_na_dropped = function (w) {
        message('Left out: ', paste(w$samples, collapse = ', '))
        invokeRestart('muffleWarning') })
#> Left out: Gums
#> Mantel test (Pearson) of Bray-Curtis Dissimilarity
#> 
#> r = -0.9149, p = 1, z = -1.312
#> Permutations: 99 (free)
#> 
#> Correlation: Pearson's product-moment correlation
#> Alternative: greater (r is more positive than by chance)
#> Samples: 3
```
