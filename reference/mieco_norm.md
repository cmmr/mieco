# Record of Normalizations

A count table that a mieco function transformed remembers what was done
to it, in `attr(x, ".mieco")$norm`: a character vector of the steps, in
order, such as `c("rarefy", "clr")`. mieco reads it to refuse a second
transformation that would silently distort the data, such as taking the
centered log ratio of values that are already log ratios, or the
Hellinger transformation of a Hellinger-transformed table.

## What is recorded

|  |  |
|----|----|
| Step | Recorded by |
| `"rarefy"` | [`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md), and [`qmp_rarefy()`](https://cmmr.github.io/mieco/reference/qmp.md) (before `"qmp"`) |
| a `norm` id, such as `"percent"`, `"hellinger"` or `"clr"` | [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md) (nothing for `"none"`); results of functions with a `norm` argument record the one they applied |
| `"zeros"` | [`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md), [`replace_zeros_mult()`](https://cmmr.github.io/mieco/reference/replace_zeros_mult.md), [`replace_zeros_gbm()`](https://cmmr.github.io/mieco/reference/replace_zeros_cmult.md), [`replace_zeros_sq()`](https://cmmr.github.io/mieco/reference/replace_zeros_cmult.md), [`replace_zeros_bl()`](https://cmmr.github.io/mieco/reference/replace_zeros_cmult.md), [`replace_zeros_czm()`](https://cmmr.github.io/mieco/reference/replace_zeros_cmult.md) |
| `"qmp"` | [`qmp_scale()`](https://cmmr.github.io/mieco/reference/qmp.md), [`qmp_rarefy()`](https://cmmr.github.io/mieco/reference/qmp.md) |
| `"alr"`, `"ilr"`, `"philr"` | [`alr()`](https://cmmr.github.io/mieco/reference/alr.md), [`ilr()`](https://cmmr.github.io/mieco/reference/ilr.md), [`philr()`](https://cmmr.github.io/mieco/reference/philr.md); [`philr_distance()`](https://cmmr.github.io/mieco/reference/philr_distance.md) records `"philr"` on its distances |
| `"batch"` | [`batch_correct()`](https://cmmr.github.io/mieco/reference/batch_correct.md), [`mmuphin()`](https://cmmr.github.io/mieco/reference/mmuphin.md), [`combat()`](https://cmmr.github.io/mieco/reference/combat.md), [`combat_seq()`](https://cmmr.github.io/mieco/reference/combat_seq.md), [`conqur()`](https://cmmr.github.io/mieco/reference/conqur.md), [`percentile_norm()`](https://cmmr.github.io/mieco/reference/percentile_norm.md) ([`combat()`](https://cmmr.github.io/mieco/reference/combat.md) records its own `norm` first) |

A transformed base `matrix` has the class
`c("mieco", "matrix", "array")`, and prints as a plain matrix. A Matrix
or slam table keeps its class, and only gets the attribute. The record
follows the table into what is made from it: the distance matrix of a
rarefied table, and the ordination of those distances, record `"rarefy"`
too (see [mieco](https://cmmr.github.io/mieco/reference/mieco.md)).

The record is only kept while mieco makes the table: subsetting it with
`[`, or any other function, gives a plain table without a record. That
is the safe direction: mieco then knows nothing about the values, and
refuses nothing.

## The gate

Before transforming a table, mieco reads its record, works out what its
values now are, and refuses a step that would distort them. Rarefying,
size factors (`"css"`, `"tmm"`, `"rle"`, `"rle_poscounts"`, `"gmpr"`)
and most zero replacements need counts; logs of logs, and square roots
of square roots, are not what anyone meant. Steps that only rescale each
sample (`"percent"`, `"chord"`, the size factors, `"qmp"`, and zero
replacement, which returns proportions) leave values that every
transformation that ignores each sample's scale can take as they are.

|  |  |
|----|----|
| The table's values, after | May be followed by |
| nothing, `"rarefy"` (counts) | anything |
| `"percent"`, `"chord"`, `"css"`, `"tmm"`, `"rle"`, `"rle_poscounts"`, `"gmpr"`, `"qmp"`, `"zeros"` (each sample rescaled) | anything except rarefying and size factors |
| `"hellinger"` | `"chord"` (which changes nothing) and `"binary"` |
| `"chisq"` | `"binary"` |
| `"binary"` | `"binary"` (which changes nothing) |
| `"clr"`, `"rclr"`, `"log"`, `"alr"`, `"ilr"`, `"philr"` (logs) | nothing |

Batch correction may follow anything, and changes nothing about what the
values are (the methods that need counts check for them).
[`count_rollup()`](https://cmmr.github.io/mieco/reference/count_rollup.md)
records nothing either; it sums counts or rescaled values, and refuses
square roots, chi-square values, presences and logs, whose sums don't
stand for the groups. `norm = "none"` is never refused.
[`log_ratio()`](https://cmmr.github.io/mieco/reference/log_ratio.md),
[`balance()`](https://cmmr.github.io/mieco/reference/balance.md),
[`variation_array()`](https://cmmr.github.io/mieco/reference/variation_array.md)
and
[`coda_dendrogram()`](https://cmmr.github.io/mieco/reference/coda_dendrogram.md),
which take log ratios of the table, are refused where a log-ratio
transform would be.

A refusal is an error of class `mieco_norm_error` (see
[mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md)).
The functions that need counts also refuse values that aren't whole
numbers, record or not.

## Overriding

If you know better, drop the record, and mieco refuses nothing:
`attr(x, ".mieco") <- NULL`. Or start from the untransformed table, or
give `norm = "none"` to a function that would otherwise transform the
table again.

## See also

[`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md),
[`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md),
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)

## Examples

``` r
    x <- rarefy(ex_counts)
#> depth = 345: the smallest that keeps 10% of the observations.
    attr(x, '.mieco')$norm
#> [1] "rarefy"

    # The record follows the table to its distances and ordination.
    attr(pcoa(bray(x)), '.mieco')$norm
#> [1] "rarefy"

    y <- normalize(x, 'clr', pseudocount = 1)
    attr(y, '.mieco')$norm
#> [1] "rarefy" "clr"   

    # The centered log ratio of log ratios: refused.
    try(normalize(y, 'clr'))
#> Error : `counts` was already transformed by mieco ('rarefy', 'clr'), so its values are logs or log ratios: `norm = 'clr'` would distort them. Start from the untransformed table. If you are sure, remove the record first: `attr(counts, '.mieco') <- NULL` (see ?mieco_norm).

    # Relative abundances of relative abundances change nothing: allowed.
    p <- normalize(normalize(ex_counts, 'percent'), 'percent')
    attr(p, '.mieco')$norm
#> [1] "percent" "percent"

    # Overriding the gate.
    h <- normalize(ex_counts, 'hellinger')
    try(normalize(h, 'chisq'))
#> Error : `counts` was already transformed by mieco ('hellinger'), so its values are square roots of proportions: `norm = 'chisq'` would distort them. Start from the untransformed table. If you are sure, remove the record first: `attr(counts, '.mieco') <- NULL` (see ?mieco_norm).
    attr(h, '.mieco') <- NULL
    attr(normalize(h, 'chisq'), '.mieco')$norm
#> [1] "chisq"
```
