# Defaults from What a moxi File Says of Its Samples

A moxi file can say which columns of its metadata hold the subject, the
time and the processing batch of each sample, and which samples are
negative controls. mieco's functions can take these in place of
arguments that aren't given. **They do so only when it is turned on.**
Off, the default, a call does what its arguments say, whatever kind of
object the data is.

## Details

**Turning it on**

|  |  |
|----|----|
| Where | How |
| R | `options(mieco.key_defaults = TRUE)` |
| Python | `mieco.options.key_defaults = True` |
| The command line | `--key-defaults` (`--key-defaults false`: off) |
| All of them | the environment variable `MIECO_KEY_DEFAULTS`: `1` or `true`; `0`, `false`, empty or unset is off |

The environment variable counts where the setting of R, of Python or of
the command isn't there; `options(mieco.key_defaults = FALSE)` is off in
any case.

**What stands for what**

The file, or the samples' axis, names the columns by its attributes
`subject_key`, `time_key` and `batch_key` (the samples' own go first,
and `NA` there says that the samples have none), whatever they are
called. A column `samp_category` in MIxS's words says which samples are
negative controls, when it says `"negative control"` of one. The object
is the one given as `data`, or else as `counts`.

|  |  |  |
|----|----|----|
| Argument | Is the file's | Of |
| `subjects` | `subject_key` | [`ctf()`](https://cmmr.github.io/mieco/reference/ctf.md), [`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md), [`first_differences()`](https://cmmr.github.io/mieco/reference/first_differences.md), [`first_distances()`](https://cmmr.github.io/mieco/reference/first_distances.md), [`nmit()`](https://cmmr.github.io/mieco/reference/nmit.md), [`subject_summary()`](https://cmmr.github.io/mieco/reference/subject_summary.md), [`volatility()`](https://cmmr.github.io/mieco/reference/volatility.md); [`alpha_ttest()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md), [`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md), [`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md) and [`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md), which are then paired tests; [`dysbiosis_score()`](https://cmmr.github.io/mieco/reference/dysbiosis_score.md) and [`rademu()`](https://cmmr.github.io/mieco/reference/rademu.md) |
| `plots` | `subject_key` | [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md) and [`principal_response_curves()`](https://cmmr.github.io/mieco/reference/principal_response_curves.md), which then permute whole subjects |
| `states`, `time` | `time_key` | [`ctf()`](https://cmmr.github.io/mieco/reference/ctf.md), [`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md), [`first_differences()`](https://cmmr.github.io/mieco/reference/first_differences.md), [`first_distances()`](https://cmmr.github.io/mieco/reference/first_distances.md), [`principal_response_curves()`](https://cmmr.github.io/mieco/reference/principal_response_curves.md), [`volatility()`](https://cmmr.github.io/mieco/reference/volatility.md), and [`subject_summary()`](https://cmmr.github.io/mieco/reference/subject_summary.md) for a `measure` over time |
| `batch` | `batch_key` | [`batch_correct()`](https://cmmr.github.io/mieco/reference/batch_correct.md), [`combat()`](https://cmmr.github.io/mieco/reference/combat.md), [`combat_seq()`](https://cmmr.github.io/mieco/reference/combat_seq.md), [`conqur()`](https://cmmr.github.io/mieco/reference/conqur.md), [`conqur_tune()`](https://cmmr.github.io/mieco/reference/conqur_tune.md), [`mmuphin()`](https://cmmr.github.io/mieco/reference/mmuphin.md) and [`percentile_norm()`](https://cmmr.github.io/mieco/reference/percentile_norm.md); and [`decontam()`](https://cmmr.github.io/mieco/reference/decontam.md), which then tests each batch on its own |
| `neg` | `samp_category` | [`decontam()`](https://cmmr.github.io/mieco/reference/decontam.md), [`decontam_not()`](https://cmmr.github.io/mieco/reference/decontam.md), [`plot_frequency()`](https://cmmr.github.io/mieco/reference/plot_frequency.md) |

[`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md),
[`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md),
[`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md) and
[`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
do so for the methods that they run, and
[`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
and
[`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)
as the functions do.

**What is said of it**

- Every such call says in one line what it took, a message of class
  `mieco_keys` (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md)):
  `subjects: column 'patient' (the file's subject_key), so the test is paired: give NULL for an unpaired one.`

- The result's history has the columns as if they had been named, and in
  the step's `keys` the key that each came from (see
  [mieco](https://cmmr.github.io/mieco/reference/mieco.md)); the result
  says it when it is printed, and
  [`methods_text()`](https://cmmr.github.io/mieco/reference/methods_text.md)
  names the columns.

- Off, only the error of an argument that a function can't do without
  mentions the key that would have answered it.

**An argument that is given is used in any case, `NULL` too**:
`da_wilcoxon(x, 'arm', subjects = NULL)` is unpaired. On the command
line that is `--null subjects`.

**What is never taken from a file**

- `subjects` and `plots` when `strata`, or a matrix of `permutations`,
  is given: the caller has said how the samples belong together.

- `strata`, the blocks to permute or to compare within. Whether subjects
  are the right ones depends on what is tested: for what is the same in
  all of a subject's samples they leave nothing to permute.

- The terms of a formula, such as `(1 | patient)`.

- `trend` of
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md) and
  `gradient` of
  [`titan()`](https://cmmr.github.io/mieco/reference/titan.md): they ask
  a question about a variable, which need not be time.

`mieco convert --keys subject=patient time=day batch=run`
([`mieco_cli()`](https://cmmr.github.io/mieco/reference/mieco_cli.md))
writes a file that says so, as does the moxi package.

## See also

[`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md)

## Examples

``` r
    # A file that says whose each sample is, in its column `patient`.
    counts <- matrix(c(12, 3, 0, 7, 5, 9, 2, 1, 4, 14, 6, 8), 6)
    dimnames(counts) <- list(paste0('S', 1:6), c('A', 'B'))
    meta   <- data.frame(patient = rep(c('p1', 'p2', 'p3'), 2), arm = rep(c('x', 'y'), each = 3))
    rownames(meta) <- rownames(counts)
    dir    <- tempfile()
    dir.create(dir)
    table  <- file.path(dir, 'counts.tsv')
    data   <- file.path(dir, 'samples.tsv')
    file   <- file.path(dir, 'study.moxi')
    write.table(t(counts), table, sep = '\t', quote = FALSE, col.names = NA)
    write.table(meta,   data,  sep = '\t', quote = FALSE, col.names = NA)

    # mieco convert --counts counts.tsv --data samples.tsv --keys subject=patient \
    #   --out study.moxi
    mieco_cli(c('convert', '--counts', table, '--data', data,
                '--keys', 'subject=patient', '--out', file))
    x <- read_moxi(file)

    # Off: an unpaired test. On: a paired one, which it says.
    da_ttest(x, 'arm')
#> pseudocount = 0.5: half the smallest value above zero.
#> # A data.frame: 2 × 11
#> # Welch t-test
#>   feature   diff ci_lower ci_upper      t   dof pooled_sd   mean p_value
#>   <chr>    <dbl>    <dbl>    <dbl>  <dbl> <dbl>     <dbl>  <dbl>   <dbl>
#> 1 A        0.162    -2.22     2.55  0.274  2.15     0.725 -0.038   0.808
#> 2 B       -0.162    -2.55     2.22 -0.274  2.15     0.725  0.038   0.808
#> # … 2 more columns: p_adjusted <dbl>, reject <lgl>
#> # Attributes: method, contrast, n, norm, pseudocount, var_equal, conf_level,
#> #   alpha, p_adjust, log_base, n_samples
    old <- options(mieco.key_defaults = TRUE)
    da_ttest(x, 'arm')
#> subjects: column 'patient' (the file's subject_key), so the test is paired: give NULL for an unpaired one.
#> pseudocount = 0.5: half the smallest value above zero.
#> # A data.frame: 2 × 11
#> # Welch t-test
#>   feature   diff ci_lower ci_upper      t   dof sd_diff   mean p_value
#>   <chr>    <dbl>    <dbl>    <dbl>  <dbl> <dbl>   <dbl>  <dbl>   <dbl>
#> 1 A        0.162    -2.78     3.1   0.238     2    1.18 -0.038   0.834
#> 2 B       -0.162    -3.1      2.78 -0.238     2    1.18  0.038   0.834
#> # … 2 more columns: p_adjusted <dbl>, reject <lgl>
#> # Attributes: method, contrast, n, paired, norm, pseudocount, conf_level,
#> #   alpha, p_adjust, log_base, n_samples
#> # From the file's keys: subjects = 'patient' (subject_key)
    da_ttest(x, 'arm', subjects = NULL)
#> pseudocount = 0.5: half the smallest value above zero.
#> # A data.frame: 2 × 11
#> # Welch t-test
#>   feature   diff ci_lower ci_upper      t   dof pooled_sd   mean p_value
#>   <chr>    <dbl>    <dbl>    <dbl>  <dbl> <dbl>     <dbl>  <dbl>   <dbl>
#> 1 A        0.162    -2.22     2.55  0.274  2.15     0.725 -0.038   0.808
#> 2 B       -0.162    -2.55     2.22 -0.274  2.15     0.725  0.038   0.808
#> # … 2 more columns: p_adjusted <dbl>, reject <lgl>
#> # Attributes: method, contrast, n, norm, pseudocount, var_equal, conf_level,
#> #   alpha, p_adjust, log_base, n_samples
    options(old)
    unlink(dir, recursive = TRUE)
```
