# Sensitivity of a Differential Abundance Analysis

Reruns a differential-abundance (DA) method of
[`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md) over
the settings that have no right value (the pseudocount, the treatment of
zeros, the normalization, the assumed variation in total load) and
reports, feature by feature, whether its decision holds in every run.

## Usage

``` r
da_sensitivity(counts, test, ..., crossed = FALSE)
```

## Arguments

- counts:

  A numeric matrix of non-negative abundances (samples \\\times\\
  features), or any of the objects listed under **Input Types**.

- test:

  The name of a DA method, as for
  [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md), that
  has settings to vary (see **Settings**): any but
  [`indicator_species()`](https://cmmr.github.io/mieco/reference/indicator_species.md)
  and
  [`metagenomeseq_zig()`](https://cmmr.github.io/mieco/reference/metagenomeseq.md).
  Flexible matching is supported.

- ...:

  The base run: everything
  [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md) takes
  after `test` (`groups`, `data`, `given`, `formula`) and the method's
  own arguments (`alpha`, `p_adjust`, `seed`, `cpus`, ...). A setting of
  the method (see **Settings**) given several values, or `TRUE`, is
  varied instead: `pseudocount = c(0.1, 0.5, 1)`,
  `norm = c("tmm", "css")`, `zeros = TRUE`. `NA` among the values stands
  for the base run's value. Given one value, a setting is part of the
  base run. Not `split`: give one level's samples instead. With no
  setting varied, the method's default settings are (see **Settings**).

- crossed:

  `FALSE` (the default) to vary one setting at a time around the base
  run; `TRUE` for every combination of the settings. The pseudocounts
  and the zero replacements are alternative treatments of the zeros, so
  they are not crossed with each other: each of them is crossed with the
  other settings.

## Value

A mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)): a data frame
of kind `"da_sensitivity"` (see
[mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md);
its plots are described in
[da_sensitivity_plots](https://cmmr.github.io/mieco/reference/da_sensitivity_plots.md)),
one row per feature (and covariate, for the model methods) and run, with
columns:

- `feature`: the feature's name, as in the method's result.

- `covariate`: for the model methods, the column of the design (for
  [`fastancom()`](https://cmmr.github.io/mieco/reference/fastancom.md),
  the comparison); every covariate but the intercept is kept. `NA` for
  the group methods.

- `run`: the run's number, `0` for the base run.

- `parameter`: what the run changed: `'base'`, the setting's name
  (`'pseudocount'`, `'zeros'`, `'norm'`, ...), or, with
  `crossed = TRUE`, `'crossed'` for runs that change more than one.

- `setting`: the run's setting in words, e.g. `"pseudocount = 0.5"`,
  `"zeros = mult"`, `"pseudocount = 0.5, scale_sd = 1"`, or `"base"`.

- `effect`: the method's effect size, the column of its result named by
  `effect` in
  [`list_da_tests()`](https://cmmr.github.io/mieco/reference/da_tests.md)
  (`log_fc`, `log2_fc`, `median_diff`, `diff`, `estimate`, ...); `NA`
  for [`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md),
  which has none.

- `p_adjusted`: the method's adjusted p-value (`NA` for
  [`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md)).

- `reject`: the method's own decision, its `reject` column (for
  ANCOM-BC, not `reject_robust`).

Attributes:

- `method`: the method's id, e.g. `'ancombc2'`.

- `effect_name`: the name of the method's effect column (`NA` for
  ANCOM).

- `alpha`: the base run's significance level.

- `log_base`: the base of the effects' logs (`exp(1)`, `2`, or `NA` when
  the effects are not logs).

- `covariate`: for the model methods, the covariate of the term of
  interest (the first column of `groups`'s term, else the first
  covariate that isn't the intercept), which
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows by
  default; `NULL` for the group methods.

- `runs`: a data frame of the runs, with columns `run`, `parameter`, a
  column for each setting varied (`NA` where the run keeps the base
  run's) and `setting`.

- `settings`: a list by setting varied of `values` (the values tried, in
  the order given, `NA` for the base run's) and `base` (the base run's
  value: the one given, else the method's default; `NULL` when the
  method works it out from the data, as for `pseudocount = "auto"`).

- `skipped`: a data frame of the runs skipped because they failed (see
  **The runs**), with the columns of `runs` but `run`, and `reason`, the
  error's message; no rows when none was.

- `fits`: the method's result of every run, a list in run order (the
  base run first). This can take much memory: one full result per run.

- `summary`: a data frame with a row per feature (and covariate):
  `feature`, `covariate`, `n_runs` (the runs with a result for it),
  `n_reject` (those that reject it), `prop_reject` (their proportion),
  `passed` (`TRUE` when every run makes the same decision, rejected or
  not; `NA` when none tested it, as
  [`rademu()`](https://cmmr.github.io/mieco/reference/rademu.md)'s
  `score_tests` can say), `robust` (`passed` and rejected in the base
  run: the decisions to report), and `sign_stable` (`TRUE` when the
  effect has the same sign in every run where it is finite; `NA` without
  effects).

## Details

**Why.** A DA result can hinge on a setting with no right value. The
ANCOM-BC2 authors strongly recommend their pseudocount sensitivity
analysis (Lin & Peddada 2024), and benchmarks find ANCOM-BC2's results
among the least replicable without it (Pelto et al. 2025). Assumptions
about the samples' total microbial load (the "scale") can break the
control of false discoveries in common tools (McGovern et al. 2023; Dos
Santos et al. 2026), and Nixon et al. (2025) recommend testing over a
range of scale uncertainties; a normalization is such an assumption. A
finding that holds over these settings is firmer than one that holds at
a single setting.

**Settings.** Each method's settings are arguments of its own, listed
with the values tried for `TRUE` (bold: varied when the call varies
none;
[`list_da_tests()`](https://cmmr.github.io/mieco/reference/da_tests.md)
lists them in `settings`, `default_settings` and `setting_values`):

|  |  |
|----|----|
| Method | Settings |
| [`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md), [`fastancom()`](https://cmmr.github.io/mieco/reference/fastancom.md) | **`pseudocount`** (0.1, 0.5, 1), **`zeros`** (every method of [`list_zero_replacements()`](https://cmmr.github.io/mieco/reference/zero_replacements.md)) |
| [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md), [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md) | **`pseudocount`** (0.1, 0.5, 1), `zeros` |
| [`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md), [`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md), [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md) | **`pseudocount`**, **`zeros`**, `norm` (`"clr"`, `"rclr"`, `"log"`) |
| [`limma()`](https://cmmr.github.io/mieco/reference/limma_voom.md) | **`pseudocount`**, **`zeros`**, `norm` (`"log"`, `"clr"`, `"rclr"`) |
| [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md) | **`scale_sd`** (0, 0.25, 0.5, 1), `pseudocount` (the prior) |
| [`dirmult_lm()`](https://cmmr.github.io/mieco/reference/dirmult_lm.md) | **`scale_sd`**, `pseudocount`, `scale_model` (`"clr"`, `"tss"`) |
| [`linda()`](https://cmmr.github.io/mieco/reference/linda.md) | **`zero_handling`** (`"pseudocount"`, `"imputation"`), **`zeros`**, `pseudocount` |
| [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md) | **`zeros`** |
| [`maaslin2()`](https://cmmr.github.io/mieco/reference/maaslin2.md) | **`norm`** (`"percent"`, `"css"`, `"tmm"`), **`zeros`**, `transform` (`"log"`, `"logit"`, `"ast"`) |
| [`maaslin3()`](https://cmmr.github.io/mieco/reference/maaslin3.md) | **`norm`** (`"percent"`, `"none"`) |
| [`deseq2()`](https://cmmr.github.io/mieco/reference/deseq2.md), [`deseq2_lrt()`](https://cmmr.github.io/mieco/reference/deseq2.md) | **`norm`** (`"rle_poscounts"`, `"tmm"`, `"css"`, `"gmpr"`), `fit_type` (`"parametric"`, `"local"`, `"mean"`) |
| [`edger()`](https://cmmr.github.io/mieco/reference/edger.md), [`edger_lrt()`](https://cmmr.github.io/mieco/reference/edger_lrt.md), [`edger_exact()`](https://cmmr.github.io/mieco/reference/edger_lrt.md), [`limma_voom()`](https://cmmr.github.io/mieco/reference/limma_voom.md) | **`norm`** (`"tmm"`, `"rle_poscounts"`, `"css"`, `"gmpr"`, `"none"`) |
| [`metagenomeseq()`](https://cmmr.github.io/mieco/reference/metagenomeseq.md) | **`norm`** (`"css"`, `"tmm"`, `"rle_poscounts"`, `"gmpr"`, `"percent"`) |
| [`corncob()`](https://cmmr.github.io/mieco/reference/corncob.md) | **`phi_formula`** (`"~1"`) |
| [`rademu()`](https://cmmr.github.io/mieco/reference/rademu.md) | **`constraint_param`** (0.01, 0.1, 1) |

Any of a setting's values can be given, not just these. The defaults
leave out a pseudocount that would change nothing: with a `norm` that
takes no logs. `da_sensitivity(counts, 'deseq2', 'status', meta)` reruns
DESeq2 with each of its size factors.

**The runs.** The base run is `da_test(counts, test, ...)`, without the
settings varied. Each other run is the same call with one setting
changed (or, with `crossed = TRUE`, one combination of settings). A
value equal to the base run's (the one given, else the method's default)
is the base run, not run again. Every run uses the base run's `seed`, so
that the runs differ by their settings and not by random draws, and its
`cpus`; the results are identical for any `cpus`. A run that sets the
pseudocount drops the base run's `zeros`, and one that sets `zeros`
drops its `pseudocount`. Runs other than the base run of
[`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md) and
[`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md) are
made with `sensitivity = FALSE`. Warnings from the runs are given once
each, and not when the base run already gave them.

A run with a value that `da_sensitivity()` chose (those of a default
setting, or of a setting given `TRUE`) that fails on the data is
skipped, with a warning, and listed in `attr(x, "skipped")`: the `gbm`
zero replacement fails when a feature is found in only one sample, and
`gmpr` size factors when a sample shares too few features with the
others. A run that fails with only values the call gave is an error, as
is a call where only the base run could be made.

**What each setting means.**

- `pseudocount`: what it means differs by method. For
  [`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md),
  [`fastancom()`](https://cmmr.github.io/mieco/reference/fastancom.md),
  [`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  [`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md) and
  [`limma()`](https://cmmr.github.io/mieco/reference/limma_voom.md) it
  is added to every value before the logs, to patch the zeros (for the
  last four, only with `norm = 'clr'` or `'log'`, the norms that take
  logs). For
  [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md) and
  [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md) it
  is added to every value, as in ANCOMBC's own sensitivity analysis. For
  [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md)
  and
  [`dirmult_lm()`](https://cmmr.github.io/mieco/reference/dirmult_lm.md)
  it is the Dirichlet prior, added to the counts before the posterior
  draws. For
  [`linda()`](https://cmmr.github.io/mieco/reference/linda.md) it is
  added to every count when the zeros get a pseudocount
  (`zero_handling = 'pseudocount'`, or `'adaptive'` choosing it); when
  they are imputed, every run is the same. The default values (0.1,
  0.5, 1) are on the scale of counts: a warning says so for other
  values.

- `zeros`: replaces the zeros with
  [`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md)
  instead of a pseudocount, for the methods that take any table of
  positive values.

- `scale_sd`:
  [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md)'s
  and
  [`dirmult_lm()`](https://cmmr.github.io/mieco/reference/dirmult_lm.md)'s
  scale model, the standard deviation of the samples' log total load
  (ALDEx2's and ALDEx3's gamma): `0` assumes the loads are as the
  method's assumption puts them, larger values allow more variation and
  give wider intervals (and, for
  [`dirmult_lm()`](https://cmmr.github.io/mieco/reference/dirmult_lm.md),
  larger p-values). Not with
  [`dirmult_lm()`](https://cmmr.github.io/mieco/reference/dirmult_lm.md)'s
  `load`, whose error is `load_sd`.

- `norm`: the normalization, an assumption about each sample's total
  load (its scale): size factors for the count models, the log-ratio
  transform for the others.

- `phi_formula`:
  [`corncob()`](https://cmmr.github.io/mieco/reference/corncob.md)'s
  model of each feature's variability: the base run's (by default the
  abundance model, so that the variability may differ with the same
  covariates) against `"~1"`, the same variability in every sample,
  which is what the other count models assume. Any formulas of the
  variables in `data` can be given as strings.

- `constraint_param`: what
  [`rademu()`](https://cmmr.github.io/mieco/reference/rademu.md)'s
  estimates are relative to: the median of the features' log fold
  differences, smoothed over this distance. Each run repeats every score
  test, so start with a `score_tests` that names what you want to know.

- `zero_handling`, `transform`, `scale_model`, `fit_type`: as in
  [`linda()`](https://cmmr.github.io/mieco/reference/linda.md),
  [`maaslin2()`](https://cmmr.github.io/mieco/reference/maaslin2.md),
  [`dirmult_lm()`](https://cmmr.github.io/mieco/reference/dirmult_lm.md)
  and [`deseq2()`](https://cmmr.github.io/mieco/reference/deseq2.md).

**Relation to ANCOMBC's `passed_ss`.** `summary$passed` is ANCOMBC's
`passed_ss` generalised to any method and setting: with
`test = 'ancombc2'` and its default settings (or `pseudocount = TRUE`),
it is exactly
[`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md)'s
`passed_ss` (and `robust` its `reject_robust`). These pseudocount runs
are the fits behind `passed_ss`: when the base run already made them
(`sensitivity = TRUE`,
[`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md)'s
default), they are taken from it rather than fitted again. The ANCOMBC2
vignette's "sensitivity score" (the proportion of the pseudocount runs
whose adjusted p-value is above `alpha`) is `1 - prop_reject` over those
runs.

**Plots.** `plot(x)` draws one of two displays (see
[da_sensitivity_plots](https://cmmr.github.io/mieco/reference/da_sensitivity_plots.md)):
[`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(the default) shows each feature's decision (rows) in every run
(columns), coloured by the sign of the effect where the run rejects it,
with the features whose decision never changes in bold;
[`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
shows each feature's effect against one setting's values, with filled
points where the run rejects it (for `scale_sd`, the display of ALDEx2's
`plotGamma()`).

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

Lin, H., & Peddada, S. D. (2024). Multigroup analysis of compositions of
microbiomes with covariate adjustments and repeated measures. *Nature
Methods*, 21, 83-91.
[doi:10.1038/s41592-023-02092-7](https://doi.org/10.1038/s41592-023-02092-7)

Nixon, M. P., Gloor, G. B., & Silverman, J. D. (2025). Incorporating
scale uncertainty in microbiome and gene expression analysis as an
extension of normalization. *Genome Biology*, 26, 139.
[doi:10.1186/s13059-025-03609-3](https://doi.org/10.1186/s13059-025-03609-3)

Dos Santos, S. J., Murariu, A. C., Silverman, J. D., & Gloor, G. B.
(2026). Not every gene is special: modelling scale controls the false
discovery rate when analysing high-throughput sequencing data. *PLOS
Computational Biology*, 22(9), e1014728.
[doi:10.1371/journal.pcbi.1014728](https://doi.org/10.1371/journal.pcbi.1014728)

McGovern, K. C., Nixon, M. P., & Silverman, J. D. (2023). Addressing
erroneous scale assumptions in microbe and gene set enrichment analysis.
*PLoS Computational Biology*, 19(11), e1011659.
[doi:10.1371/journal.pcbi.1011659](https://doi.org/10.1371/journal.pcbi.1011659)

Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary
methods provide more replicable results in microbial differential
abundance analysis. *Briefings in Bioinformatics*, 26, bbaf130.
[doi:10.1093/bib/bbaf130](https://doi.org/10.1093/bib/bbaf130)

## See also

[`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md),
[`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md),
[da_sensitivity_plots](https://cmmr.github.io/mieco/reference/da_sensitivity_plots.md);
[`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md)'s
`sensitivity`.

## Examples

``` r
    x <- rbind(
      c( 20, 110, 100, 101, 100, 103, 104),
      c( 33, 110, 120, 100, 101, 100, 102),
      c( 12, 110, 100, 110, 100,  50,  90),
      c(202, 201,   9,  10,  10,  11,  11),
      c(200, 202,  10,  10,  13,  10,  10),
      c(203, 201,  14,  10,  10,  13,  12) )
    colnames(x) <- paste0('b', 1:7)
    grp <- rep(c('treatment', 'placebo'), each = 3)

    # Does the t-test's answer depend on the treatment of the zeros?
    # (Its default settings: the pseudocount and the zero replacement.)
    res <- da_sensitivity(x, 'da_ttest', grp, cpus = 1)
    res
#> # A data.frame: 63 × 8
#> # Sensitivity of Welch t-test
#>    feature covariate   run parameter   setting           effect p_adjusted
#>    <chr>   <chr>     <int> <chr>       <chr>              <dbl>      <dbl>
#>  1 b1      NA            0 base        base               3.47    0.00462
#>  2 b2      NA            0 base        base               1.76    0.00235
#>  3 b3      NA            0 base        base              -1.13    0.00402
#>  4 b4      NA            0 base        base              -1.18    0.00664
#>  5 b5      NA            0 base        base              -1.06    0.00332
#>  6 b6      NA            0 base        base              -0.808   0.0284
#>  7 b7      NA            0 base        base              -1.04    0.000508
#>  8 b1      NA            1 pseudocount pseudocount = 0.1  3.46    0.0046
#>  9 b2      NA            1 pseudocount pseudocount = 0.1  1.75    0.00238
#> 10 b3      NA            1 pseudocount pseudocount = 0.1 -1.13    0.00391
#> # … 53 more rows
#> # … 1 more column: reject <lgl>
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, effect_name, alpha, log_base, runs, settings, skipped,
#> #   fits, summary
    attr(res, 'summary')
#>   feature covariate n_runs n_reject prop_reject passed robust sign_stable
#> 1      b1      <NA>      9        9           1   TRUE   TRUE        TRUE
#> 2      b2      <NA>      9        9           1   TRUE   TRUE        TRUE
#> 3      b3      <NA>      9        9           1   TRUE   TRUE        TRUE
#> 4      b4      <NA>      9        9           1   TRUE   TRUE        TRUE
#> 5      b5      <NA>      9        9           1   TRUE   TRUE        TRUE
#> 6      b6      <NA>      9        9           1   TRUE   TRUE        TRUE
#> 7      b7      <NA>      9        9           1   TRUE   TRUE        TRUE
    plot(res)
#> Plotting with plot_heatmap(). Also available for this object: plot_curve().


    # The Dirichlet-multinomial t-test over scale uncertainties (gamma).
    res <- da_sensitivity(
      x, 'dirmult_ttest', grp, scale_sd = c(0, 0.5, 1, 2), n_draws = 32, cpus = 1 )
    plot(res, 'curve')

```
