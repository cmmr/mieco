# Percentile Normalization of Cases Against Controls

Removes batch effects from case-control studies without a model (Gibbons
et al. 2018): within each batch (study, sequencing run), every feature's
relative abundance in every sample is replaced by its **percentile among
the batch's control samples**. The controls become uniform on 0 to 100
in every batch, and the cases show how far they sit from their own
batch's controls, so that studies can be pooled and the cases compared
with the controls by a non-parametric test.

## Usage

``` r
percentile_norm(
  counts,
  batch = NULL,
  groups,
  control,
  data = NULL,
  min_prevalence = 0.3,
  min_controls = 10L,
  margin = 1L,
  seed = 0L,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A table of non-negative abundances (samples \\\times\\ features):
  counts, proportions or other non-negative values, or any of the
  objects listed under **Input Types**. Only each sample's relative
  abundances matter.

- batch:

  The batch of each sample: one value per sample (matched to the samples
  by name when both are named), or the name of a column of `data`. Each
  batch needs at least `min_controls` controls. Default `NULL`: all the
  samples are one batch. With
  [mieco_key_defaults](https://cmmr.github.io/mieco/reference/mieco_key_defaults.md)
  on, a moxi file's `batch_key` when not given.

- groups:

  Each sample's group, of which one is the controls (`control`) and
  every other the cases: one value per sample, or the name of a column
  of `data`, as `batch`. Values are treated as categories, even if they
  are numbers; a logical vector (`TRUE` for the controls) works too,
  with `control = TRUE`.

- control:

  The value of `groups` that marks the control samples, such as
  `"healthy"`. Required.

- data:

  A data.frame of sample metadata, with the columns that `batch` and
  `groups` name. Rows are matched to the samples by name, or else by
  position. A missing value (`NA`) in a variable the call uses is an
  error, not left out: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- min_prevalence:

  A feature is normalized in a batch when it is non-zero in at least
  this share of the batch's controls, or of its cases (q2-perc-norm's
  `otu_thresh`); in other batches its values are `NA`, and a feature
  kept in no batch is left out. Default `0.3`, below which the method's
  authors advise against going: the percentiles of a feature that is
  mostly zeros are mostly noise. `0` keeps every feature.

- min_controls:

  The fewest controls a batch may have (q2-perc-norm's
  `n_control_thresh`); a batch with fewer is an error. Default `10`. The
  method's authors discourage it below 30, as a percentile of few
  controls is coarse.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- seed:

  Random seed (an integer) for the noise that replaces the zeros.
  Results are the same for any `cpus`. Default `0`.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

The normalized table: a dense numeric `matrix` of percentiles (0 to
100), a mieco result of kind `batch` (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)), in the
orientation of `counts` (an object's: samples in rows), with every
sample and the features kept in at least one batch, in their input
order, and their names. A feature's values are `NA` in the batches that
didn't keep it. Attributes:

- `method`:

  `"percentile_norm"`.

- `adjusted`:

  A logical per feature of the result: `TRUE`.

- `control`:

  As given.

- `groups`, `batch`:

  Each sample's group and batch, named by sample.

- `kept`:

  A logical matrix, every feature of `counts` \\\times\\ batch: whether
  the batch kept the feature.

- `batch_means`:

  Feature \\\times\\ batch: the batch's mean percentile of the feature
  against the controls of every batch pooled (percentile normalization
  without batches), for
  [`plot_means()`](https://cmmr.github.io/mieco/reference/mieco_plots.md).

- `batch_means_adjusted`:

  The batch's mean percentile against its own controls.

- `overall_means`:

  Each feature's mean percentile against the pooled controls, over the
  batches that kept it.

See [`mmuphin()`](https://cmmr.github.io/mieco/reference/mmuphin.md) for
how the class behaves.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws
[`plot_means()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
percentile normalization estimates no batch effects.

## Details

**The method** (per batch). Each sample's values become relative
abundances. A feature is kept when it is non-zero in at least
`min_prevalence` of the batch's controls or of its cases. Zeros are
replaced by noise, uniform between 0 and a tenth of the smallest
non-zero relative abundance of the batch's kept features, so that the
zeros are below every non-zero value, in a random order among
themselves. Each value \\v\\ of a feature then becomes its percentile
among the batch's \\n_c\\ control values \\c\\ of the feature,
\$\$\frac{100}{n_c} \cdot \frac{\\\\c \< v\\ + \\\\c \le v\\}{2},\$\$
SciPy's `percentileofscore(kind = "mean")`. The controls are sorted once
per feature and batch: \\O(n \log n)\\ per feature.

**Cases and controls.** The controls are the samples whose group is
`control`; every other sample is a case. A batch needs at least
`min_controls` controls, and may have no cases (its controls are then
normalized alone, with the features kept by its controls).

**What next.** The percentiles of the pooled batches are compared
between cases and controls with a rank test, such as
[`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
with `norm = "none"`, best blocked by batch (`strata`). Those tests
refuse missing values, so give them the features kept in every batch
(the columns without `NA`), as the examples do. The percentiles are not
abundances: distances, ordinations and log ratios of them have no
compositional meaning.

## Differences from q2-perc-norm

`percentile_norm()` ports q2-perc-norm's `percentile_normalize()`
(Claire Duvallet; BSD-3), the QIIME 2 plugin of the method's authors.
Given the same noise in place of the zeros it gives the same
percentiles, except:

- The noise comes from mieco's random number generator (`seed`), one
  stream per feature and batch, not NumPy's global generator, so the
  zeros' percentiles agree with q2-perc-norm's in distribution only. Its
  scale is the batch's smallest non-zero value (q2-perc-norm's is the
  whole table's), which changes no percentile.

- `groups` and `control` name the controls, and every other sample is a
  case; q2-perc-norm takes a column of `"case"` and `"control"` and
  drops the other samples.

- Samples keep their input order (q2-perc-norm returns each batch's
  controls, then its cases), and features theirs.

- A batch without cases is normalized (q2-perc-norm stops); one with too
  few controls is an error, as there.

- A missing batch or group is an error (q2-perc-norm drops the sample).

- `counts` may be counts or any of mieco's table types, either way round
  (`margin`); q2-perc-norm takes relative frequencies.

**Same names in other packages:** none.

## Input Types

The `counts` parameter is designed to accept a simple numeric matrix,
but seamlessly supports objects from the following biological data
packages:

- `phyloseq`

- `rbiom`

- `SummarizedExperiment`

- `TreeSummarizedExperiment`

- `moxi`, as
  [`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md)
  returns

From such an object mieco takes its count table (the samples are its
columns in rbiom and SummarizedExperiment objects; phyloseq's
`taxa_are_rows` and a moxi object's axes say;
[`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md)
tells which matrix of a moxi object it is), its tree where a function
takes `tree` and it is not given, and its taxonomy where a function
reads one (`feature_groups` naming a rank, such as `"Phylum"`;
`taxonomy = TRUE`). Its sample metadata is `data` when `data` is not
given and another argument names a column of it, such as
`random_forest(biom, y = "Body Site")` or a formula's variables; the
call records no `data`, since the object carries it. Not for
[`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md),
[`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md)
and [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md),
whose defaults read "every column of `data`": give `data` to them. A
result made from the object (a distance matrix, an ordination) doesn't
carry the metadata: to plot it by a column, give `data` too, which can
be the object itself (`data = biom`) or rbiom's `biom$metadata`, whose
samples are its column `.sample` rather than row names; either is
matched to the samples by name, so it serves a result of some of the
samples too.

A table that a function returns from such an object
([`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md),
[`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md),
[`count_rollup()`](https://cmmr.github.io/mieco/reference/count_rollup.md),
the log-ratio transforms, zero replacements, QMP and batch corrections)
has the samples in rows, mieco's default orientation, however the object
stores them; a table given as such keeps its orientation (`margin`).

For large datasets, standard matrix operations may be slow. See
[`vignette('performance')`](https://cmmr.github.io/mieco/articles/performance.md)
for details on using optimized formats (e.g. sparse matrices) and
parallel processing.

## References

Gibbons, S. M., Duvallet, C., & Alm, E. J. (2018). Correcting for batch
effects in case-control microbiome studies. *PLoS Computational
Biology*, 14(4), e1006102.
[doi:10.1371/journal.pcbi.1006102](https://doi.org/10.1371/journal.pcbi.1006102)

## See also

[`batch_correct()`](https://cmmr.github.io/mieco/reference/batch_correct.md);
[`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
for the test that follows;
[`mmuphin()`](https://cmmr.github.io/mieco/reference/mmuphin.md),
[`conqur()`](https://cmmr.github.io/mieco/reference/conqur.md) for
model-based corrections;
[batch_plots](https://cmmr.github.io/mieco/reference/batch_plots.md)
(only
[`plot_means()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)).

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers.

## Examples

``` r
    # Two studies of 40 samples, half controls; study s2 reads features
    # 1 to 5 four times higher, and the cases have more of feature 6.
    set.seed(1)
    meta <- data.frame(
      study     = rep(c('s1', 's2'), each = 40),
      diagnosis = rep(c('healthy', 'disease'), 40) )
    rownames(meta) <- paste0('S', 1:80)
    counts <- matrix(rnbinom(80 * 20, mu = 30, size = 1), 80, 20,
                     dimnames = list(rownames(meta), paste0('F', 1:20)))
    counts[41:80, 1:5] <- counts[41:80, 1:5] * 4
    sick <- meta$diagnosis == 'disease'
    counts[sick, 6] <- counts[sick, 6] * 3

    pn <- percentile_norm(counts, 'study', 'diagnosis', 'healthy', meta)
    pn
#> # A matrix: 80 samples × 20 features
#> # Batch-corrected (Percentile Normalization)
#> # 20 of 20 features adjusted
#>        F1   F2   F3   F4   F5   F6   F7   F8    F9  F10  F11  F12  F13  F14
#> S1   37.5 72.5 82.5 57.5 52.5  2.5 42.5 57.5  72.5 17.5 37.5 92.5 67.5 52.5
#> S2   10   60   20   15   15   40   55   90    55   95   60   75   25   95
#> S3   52.5 87.5 67.5 22.5 37.5 47.5 47.5 52.5  52.5 87.5 22.5 67.5 82.5 47.5
#> S4   45   60   45   35   85   10    5   25   100   90   25   20   25   85
#> S5   97.5 22.5 87.5 17.5 42.5 92.5  7.5 87.5  27.5 42.5 32.5 52.5 87.5  7.5
#> S6   15    0   75   95   70   55   10   50    75   90   20   70   90   65
#> S7   47.5 27.5 62.5 27.5 22.5 57.5 82.5  7.5  97.5 12.5 72.5 77.5 97.5 77.5
#> S8   35   70    0   60   75   85    5   95     0   90   55    0   35   70
#> S9    7.5 92.5 22.5 32.5 82.5 42.5 22.5 62.5  92.5 92.5  2.5 62.5  2.5 42.5
#> S10 100   35   75    0   30   40   35   90    75   95   85   20   10   45
#> # … 70 more samples
#> # … 6 more columns: F15, F16, F17, F18, F19, F20
#> # Use print(x, n = ...) to see more samples
#> # Attributes: method, adjusted, control, groups, batch, kept, batch_means,
#> #   batch_means_adjusted, overall_means
    plot(pn)


    # The cases against the controls, blocked by study, on the features
    # kept in both studies.
    both <- pn[, colSums(is.na(pn)) == 0]
    da <- da_wilcoxon(both, 'diagnosis', meta, strata = 'study', norm = 'none')
    head(da[order(da$p_value), ])
#> # A data.frame: 6 × 10
#> # Wilcoxon Rank-Sum Test
#>    feature     w      z   auc median_diff    gfc  mean  p_value p_adjusted
#>    <chr>   <dbl>  <dbl> <dbl>       <dbl>  <dbl> <dbl>    <dbl>      <dbl>
#> 6  F6       1150  3.39  0.718        30    23.6   60.9 0.000689     0.0138
#> 7  F7        622 -1.7   0.389       -10   -11.7   44.4 0.0884       0.873
#> 18 F18       644 -1.49  0.402       -20   -11.3   45.1 0.135        0.873
#> 20 F20       660 -1.34  0.412       -12.5 -10.2   45.6 0.18         0.873
#> 11 F11       916  1.12  0.572        10     7.96  53.6 0.264        0.873
#> 14 F14       904  0.997 0.565        12.5   7.62  53.2 0.319        0.873
#> # … 1 more column: reject <lgl>
#> # Attributes: method, contrast, n, strata_method, norm, pseudocount,
#> #   gfc_probs, alpha, p_adjust, log_base, n_samples

    # The same through the wrapper.
    x <- batch_correct(counts, 'percentile_norm', 'study',
                       groups = 'diagnosis', control = 'healthy', data = meta)
    all.equal(x, pn)
#> [1] TRUE
```
