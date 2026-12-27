# Missing Values in Sample Metadata

One rule for every function that takes sample metadata (`groups`,
`data`, `given`, `formula`, `strata`, `y`, `folds`, `treatment`, `time`,
`plots`, `subgroups`, `load`, ...): samples with a missing value (`NA`)
in any variable the call uses are left out, with one warning.

## Details

**The rule**

- A variable is *used* when the call names it: a column of `data` given
  as `groups`, `given`, `strata` and the like, every variable of
  `formula` that is a column of `data` (random effects such as
  `(1 | subject)` included, and with a `.`, which stands for all the
  other columns, every column), or values given directly, such as
  `groups = meta$site`. Other columns of `data` don't matter, and
  neither do rows of `data` for samples that aren't in the input.
  Functions that take the columns of `data` without a `formula` use
  every column they take:
  [`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md)
  and [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md)
  every column,
  [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md) and
  [`phylo_signal()`](https://cmmr.github.io/mieco/reference/phylo_signal.md)
  every numeric one; but not a column that can't say anything about the
  samples (see "Columns taken by default"), which they leave out first,
  with a message.

- Those samples are left out of everything: the count table or distance
  matrix is subset to the samples kept, as are `data` and every other
  per-sample argument (a distance matrix given as `y` or `given` too).

- One warning says how many samples were left out, which, and the
  columns or arguments whose missing values left them out. It has class
  `mieco_na_dropped` (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md)),
  with the samples and columns as fields, so code can catch it, or
  muffle it with
  [`withCallingHandlers()`](https://rdrr.io/r/base/conditions.html) and
  [`invokeRestart()`](https://rdrr.io/r/base/conditions.html)`("muffleWarning")`.

- The result reports how many samples it used: the `n_samples` field of
  a test (and the `n_samples` column of its
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html)); the
  `n_samples` attribute of a differential abundance result and of an
  alpha diversity test (whose per-metric `n` stays); the rows of an
  ordination; and the samples counted as left out (`n_left_out`) by
  [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md)
  and the other functions that record it.

- A factor's `NA` level (from
  [`addNA()`](https://rdrr.io/r/base/factor.html)) is a value like any
  other, not a missing one.

- When every sample has a missing value, or `permutations` is a matrix
  (whose permutations are of every sample), it is an error of class
  `mieco_na_error`.

**Columns taken by default**

Without a `formula`,
[`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md),
[`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md),
[`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md) and
[`phylo_signal()`](https://cmmr.github.io/mieco/reference/phylo_signal.md)
take the columns of `data` (the last two, the numeric ones), but not
those that can't say anything about the samples of the input:

- a column with no values among them, or only one;

- categories (a factor or text) with fewer than two samples each, on
  average: a sample's or a subject's name, whose every group is its own.
  It is the same limit as for a `split`
  ([mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md)).

One message says which were left out, and why (of class `mieco_auto`,
see
[mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md));
so does the result's attribute `left_out`, the reasons, named by column,
when there are any. A column named in `formula` is always used. Numbers
are never taken for names: leave a column of sample numbers out of
`data`, or name the others in `formula`.

Missing values in the *data* (a count table, distances, alpha diversity
values) are another matter: each function's own documentation says what
it does with them.

**Exceptions**

Where leaving a sample out would be wrong, a missing value is an error
of class `mieco_na_error`, which names the samples. Remove them, or fill
in the values, first.

|  |  |
|----|----|
| Functions | Why |
| [`first_differences()`](https://cmmr.github.io/mieco/reference/first_differences.md), [`first_distances()`](https://cmmr.github.io/mieco/reference/first_distances.md), [`nmit()`](https://cmmr.github.io/mieco/reference/nmit.md) | Longitudinal: each sample is paired with its subject's other samples, so leaving one out would unbalance the pairs. |
| [`batch_correct()`](https://cmmr.github.io/mieco/reference/batch_correct.md) and its methods ([`combat()`](https://cmmr.github.io/mieco/reference/combat.md), [`combat_seq()`](https://cmmr.github.io/mieco/reference/combat_seq.md), [`conqur()`](https://cmmr.github.io/mieco/reference/conqur.md), [`conqur_tune()`](https://cmmr.github.io/mieco/reference/conqur_tune.md), [`mmuphin()`](https://cmmr.github.io/mieco/reference/mmuphin.md), [`percentile_norm()`](https://cmmr.github.io/mieco/reference/percentile_norm.md)) | A corrected table has every sample of the input. |
| [`qmp_scale()`](https://cmmr.github.io/mieco/reference/qmp.md), [`qmp_rarefy()`](https://cmmr.github.io/mieco/reference/qmp.md) | Absolute abundances are returned for every sample of the input. |
| [`procrustes_test()`](https://cmmr.github.io/mieco/reference/procrustes_test.md) | It compares two ordinations of the same samples, which were computed with every sample. |
| [`moran_i()`](https://cmmr.github.io/mieco/reference/moran_i.md), [`dbmem()`](https://cmmr.github.io/mieco/reference/dbmem.md) | Spatial: leaving out a site changes its neighbours' weights. |
| [`decontam()`](https://cmmr.github.io/mieco/reference/decontam.md), [`decontam_not()`](https://cmmr.github.io/mieco/reference/decontam.md) | As the decontam package: `conc` and `batch` must be given for every sample. A sample whose `neg` is `NA` is left out of the tests, as documented there. |

And three that are not errors:

- [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md) has its
  own `na.rm`, as vegan's: with `na.rm = TRUE` (the default) samples
  with a missing value in `ord`, `data` or `strata` are left out, with
  the same warning; with `na.rm = FALSE`, a missing value is an error of
  class `mieco_na_error`.

- In
  [`sourcetracker()`](https://cmmr.github.io/mieco/reference/sourcetracker.md)
  and [`feast()`](https://cmmr.github.io/mieco/reference/feast.md), `NA`
  in `sources` isn't missing: it marks a sink.

- Functions that only draw
  ([`plot_composition()`](https://cmmr.github.io/mieco/reference/plot_composition.md),
  [`plot_abundance()`](https://cmmr.github.io/mieco/reference/plot_abundance.md),
  [`plot_ternary()`](https://cmmr.github.io/mieco/reference/plot_ternary.md),
  [`coda_dendrogram()`](https://cmmr.github.io/mieco/reference/coda_dendrogram.md),
  and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of
  ordinations and distances) draw the samples with a missing group as a
  group of their own, labelled `NA`.

## See also

[mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md)
for the classes of the warning and errors.

## Examples

``` r

    dm   <- bray(ex_counts)
    meta <- data.frame(
      row.names = rownames(ex_counts),
      ph        = c(6.1, NA, 7.2, 6.8) )

    # Warns that the second sample was left out; the test uses 3.
    res <- mantel(dm, 'ph', meta, permutations = 99, seed = 1)
#> Warning: 1 sample with a missing value (NA) in `data` column 'ph' was left out: 'Gums'. 3 samples remain.
    res$n_samples
#> [1] 3
```
