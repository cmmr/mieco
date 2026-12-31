# Dysbiosis Score: Distance to the Controls

How far each sample's community is from those of healthy controls: the
median dissimilarity of the sample to the control samples, leaving out
the controls of its own subject (Lloyd-Price et al. 2019, the iHMP study
of inflammatory bowel disease). A sample is *dysbiotic* when its score
is above the 90th percentile of the controls' own scores.

## Usage

``` r
dysbiosis_score(
  dm,
  groups,
  control,
  data = NULL,
  subjects = NULL,
  quantile = 0.9,
  average = "median",
  split = NULL
)
```

## Arguments

- dm:

  A distance matrix over samples: a `dist` object, such as from
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md) or
  [`bray()`](https://cmmr.github.io/mieco/reference/bray.md)
  (Bray-Curtis, as in the paper), or a symmetric numeric matrix. Its
  sample names are matched to `data`'s row names and to the names of
  `groups` and `subjects`.

- groups:

  Each sample's group, of which one is the controls (`control`): a
  vector or factor with one value per sample, matched to the samples in
  `dm` by name when both are named, else in the same order as `dm`. Or,
  when `data` is given, the name of one of its columns (or a vector with
  one value per row of `data`). Values are treated as categories, even
  if they are numbers; a logical vector (`TRUE` for the controls) works
  too, with `control = TRUE`.

- control:

  The value of `groups` that marks the control samples, such as
  `"nonIBD"` or `"healthy"`. Required.

- data:

  Optional sample metadata: a data frame with one row per sample,
  holding the columns named in `groups` and `subjects`. Rows are matched
  to the samples in `dm` by row name, and rows for other samples are
  ignored; without row names, they must be in the same order as `dm`.
  Default: `NULL`.

- subjects:

  Optional: the subject (individual) of each sample, given as `groups`
  is. With subjects, a sample's score leaves out every control of its
  own subject, for controls and other samples alike, as Lloyd-Price et
  al. did: a subject's repeated samples are more alike than samples of
  different people, and would pull its score down. `NULL` (the default):
  a control's score leaves out only the control itself. With
  [mieco_key_defaults](https://cmmr.github.io/mieco/reference/mieco_key_defaults.md)
  on, a moxi file's `subject_key` when not given.

- quantile:

  The quantile of the controls' scores that a sample's score must be
  above to be called dysbiotic: a number from 0 to 1. Default: `0.9`,
  the 90th percentile, as in the paper.

- average:

  How a sample's dissimilarities to the controls are combined:
  `"median"` (the default, as in the paper) or `"mean"`.

- split:

  To score the samples separately within each level of a column of
  `data` (each body site, say), on that level's samples alone: its name,
  or one value per sample. Each sample is then compared with the
  controls of its own level, and the cut-off is a quantile of their
  scores: another quantity than the score against the controls of all
  levels (see "Controls of each level"). See "Splitting other analyses"
  below, and
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md).
  `NULL` (the default) for one analysis of all the samples.

## Value

A named numeric vector, the score of each sample of `dm`: a mieco result
(see [mieco](https://cmmr.github.io/mieco/reference/mieco.md)) of kinds
`dysbiosis_score` and `alpha` (sample values, see
[mieco_alpha](https://cmmr.github.io/mieco/reference/mieco_alpha.md)),
so that
[`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md)
and its tests,
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
among them, take it as they take alpha diversity values. A sample with
no control to compare it with (every control is of its own subject, or
it is the only control) has the score `NA`. Its title (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)) is "Dysbiosis
Score of" and the title of `dm`. Attributes:

- `method`: `"dysbiosis_score"`.

- `cutoff`: The `quantile` quantile of the controls' scores (`NA` when
  no control has a score).

- `quantile`, `average`, `control`: As given.

- `groups`: The group of each sample, named by sample.

- `dysbiotic`: Whether each sample's score is above `cutoff` (strictly),
  named by sample; `NA` where the score or the cut-off is.

[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) gives a
row per sample: `sample`, `group`, `control` (whether the sample is a
control), `dysbiosis_score` and `dysbiotic`. Arithmetic and subsetting
give a plain vector, as for alpha diversity values.

## Details

The score of sample \\i\\ is the median (or mean) of the dissimilarities
\\d(i, j)\\ over the control samples \\j \ne i\\ that are not of \\i\\'s
subject. It is computed for every sample, the controls included, from
the distance matrix's packed triangle, in \\O(n \cdot n_c)\\ time for
\\n\\ samples and \\n_c\\ controls, without forming the full matrix. The
cut-off is the `quantile` quantile of the controls' scores (R's
[`stats::quantile()`](https://rdrr.io/r/stats/quantile.html), its
default type 7), and a sample is dysbiotic when its score is strictly
above it, so that about a tenth of the controls are dysbiotic too.

Samples with a missing value (`NA`) in `groups` or `subjects` are left
out, with a warning (see
[mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md)).
When no control has a score (a single control, or the controls of a
single subject), the cut-off is `NA`, with a warning.

Lloyd-Price et al. used Bray-Curtis dissimilarities of species
abundances, and as the reference set the non-IBD participants' samples
after their 20th week in the study (some had symptoms when they
enrolled). To use such a reference set, give a `groups` column that is
`TRUE` for exactly those samples, and `control = TRUE`. The cut-off is
then the quantile of the reference samples' scores; the paper took it
over every non-IBD sample's score, which is
`quantile(ds[non_ibd], 0.9, na.rm = TRUE)` for a logical `non_ibd`.
Later studies use other dissimilarities
([`aitchison()`](https://cmmr.github.io/mieco/reference/aitchison.md),
[`weighted_unifrac()`](https://cmmr.github.io/mieco/reference/weighted_unifrac.md))
and other control groups.

**The microbial dysbiosis index** (MD-index; Gevers et al. 2014), the
other widely used dysbiosis score, is the log of the total abundance of
the taxa that increase in the disease over that of the taxa that
decrease:
[`log_ratio()`](https://cmmr.github.io/mieco/reference/log_ratio.md)
computes it, `log_ratio(counts, numerator = up, denominator = down)`, in
natural logs (divide by `log(10)` for Gevers' \\\log\_{10}\\).

## Plots

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a result
draws
[`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md): a
box of the scores of each group, the controls first, each sample as a
point, and a dashed line at the cut-off. The subtitle gives the number
of dysbiotic samples; samples whose score is `NA` are left out. Given to
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
[`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
after `x`:

- `...`: graphical parameters, such as `main`, `sub`, `caption`, `ylab`
  or `col`.

## Controls of each level

With `split = "Body Site"`, a sample's score is its dissimilarity to the
controls **of its own site**, and the cut-off is a quantile of the
scores of that site's controls: how unusual it is among samples of its
kind. Without `split`, the controls of every site are pooled: where the
sites differ more than health does, every score is then large and says
more of the site than of the sample. (Each score of the first kind is
that of a call on the site's samples alone.) A level without controls
has no scores, and the `reason`.

The result is a table with a row per sample, not a vector: to test the
scores, give its columns to a test, such as `x <- as.data.frame(scores)`
and
`alpha_wilcoxon(x$dysbiosis_score, x$group, split = x[["Body Site"]])`.

## Splitting other analyses

`split = "Body Site"` runs the function within each level of that
column, as if it were called on each level's samples alone, and combines
what it returns.

- **The result** is a table of every level's rows, with the split column
  first, a factor in the order of the levels (a factor's own, else
  sorted), and a column `reason` last. `as.data.frame(x, part = )` gives
  its other tables in the same way
  ([`result_parts()`](https://cmmr.github.io/mieco/reference/as.data.frame.mieco.md)
  lists them), and `part = "levels"` the levels with their numbers of
  samples. A result that is a list or a matrix without `split` is a
  table with it.

- **[`split_level()`](https://cmmr.github.io/mieco/reference/mieco_split.md)**
  gives one level's ordinary result: exactly that of the same call on
  its samples. What the function chooses from the data (`"auto"`, the
  depths of a curve, the detection limits) or draws from it (a null
  model's pool) is each level's own.

- **A level that can't be analysed** (too few samples, one group) is a
  row of `NA`s, with the `reason`.

- **Samples with a missing value** in the split column are left out,
  with a warning.

- **Plots** draw a panel per level, on shared axes, or one figure with
  the levels inside it. A plot that can do neither is an error that
  names those that can (see
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md)).

`split` or `groups`? `groups` are compared within one analysis and one
plot (a curve for each); `split` makes an analysis, and a panel, for
each level. Both can be given, for different columns.

## References

Lloyd-Price, J., Arze, C., Ananthakrishnan, A. N., et al. (2019).
Multi-omics of the gut microbial ecosystem in inflammatory bowel
diseases. *Nature*, 569, 655-662.
[doi:10.1038/s41586-019-1237-9](https://doi.org/10.1038/s41586-019-1237-9)

Gevers, D., Kugathasan, S., Denson, L. A., et al. (2014). The
treatment-naive microbiome in new-onset Crohn's disease. *Cell Host &
Microbe*, 15(3), 382-392.
[doi:10.1016/j.chom.2014.02.005](https://doi.org/10.1016/j.chom.2014.02.005)

## See also

[`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md)
and
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
to test the scores;
[`first_distances()`](https://cmmr.github.io/mieco/reference/first_distances.md)
for each subject's distances between time points.

Other longitudinal:
[`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md),
[`first_differences()`](https://cmmr.github.io/mieco/reference/first_differences.md),
[`first_distances()`](https://cmmr.github.io/mieco/reference/first_distances.md),
[`nmit()`](https://cmmr.github.io/mieco/reference/nmit.md),
[`subject_summary()`](https://cmmr.github.io/mieco/reference/subject_summary.md),
[`volatility()`](https://cmmr.github.io/mieco/reference/volatility.md)

## Examples

``` r
    # Twelve people, four samples each: six controls and six patients,
    # whose communities drift away from the controls'.
    set.seed(1)
    meta <- data.frame(
      subject   = rep(sprintf('p%02d', 1:12), each = 4),
      diagnosis = rep(c('control', 'IBD'), each = 24),
      week      = rep(c(0, 4, 8, 12), 12) )
    rownames(meta) <- paste(meta$subject, meta$week, sep = '_')
    counts <- matrix(rpois(48 * 6, rep(c(40, 30, 20, 10, 5, 5), each = 48)), 48)
    ibd    <- meta$diagnosis == 'IBD'
    counts[ibd, 6] <- rpois(sum(ibd), 5 * (1 + meta$week[ibd] / 4)^2)
    dimnames(counts) <- list(rownames(meta), paste0('taxon', 1:6))

    ds <- dysbiosis_score(bray(counts), 'diagnosis', 'control', meta,
                          subjects = 'subject')
    ds
#>      p01_0      p01_4      p01_8     p01_12      p02_0      p02_4      p02_8 
#> 0.12644334 0.12112937 0.09409375 0.09774332 0.12387667 0.11264956 0.10045872 
#>     p02_12      p03_0      p03_4      p03_8     p03_12      p04_0      p04_4 
#> 0.09947832 0.12588028 0.09607170 0.10106580 0.09468339 0.10482148 0.09618388 
#>      p04_8     p04_12      p05_0      p05_4      p05_8     p05_12      p06_0 
#> 0.09180509 0.12117002 0.09205665 0.10864818 0.11071429 0.09169036 0.08964059 
#>      p06_4      p06_8     p06_12      p07_0      p07_4      p07_8     p07_12 
#> 0.15276867 0.10574534 0.11483516 0.11160648 0.13334259 0.24806394 0.33337907 
#>      p08_0      p08_4      p08_8     p08_12      p09_0      p09_4      p09_8 
#> 0.09304137 0.17527983 0.25195715 0.37306718 0.11300709 0.12195928 0.24145633 
#>     p09_12      p10_0      p10_4      p10_8     p10_12      p11_0      p11_4 
#> 0.31448551 0.08572147 0.16424569 0.17917448 0.32722258 0.17706778 0.14233263 
#>      p11_8     p11_12      p12_0      p12_4      p12_8     p12_12 
#> 0.22840343 0.33442982 0.09262269 0.18609903 0.26653797 0.35405093 
#> Cut-off 0.1253: the 0.9 quantile of the 24 controls' scores. Dysbiotic: 18 of 24 other samples, 3 of the controls.
    head(as.data.frame(ds))
#>   sample   group control dysbiosis_score dysbiotic
#> 1  p01_0 control    TRUE      0.12644334      TRUE
#> 2  p01_4 control    TRUE      0.12112937     FALSE
#> 3  p01_8 control    TRUE      0.09409375     FALSE
#> 4 p01_12 control    TRUE      0.09774332     FALSE
#> 5  p02_0 control    TRUE      0.12387667     FALSE
#> 6  p02_4 control    TRUE      0.11264956     FALSE
    plot(ds)


    # The scores of the patients over time, with a random intercept per
    # person.
    alpha_lm(ds, ~ diagnosis * week + (1 | subject), data = meta)
#> # A data.frame: 1 × 8
#> # Linear Mixed Model: F-tests of each term (marginal)
#>   metric          term              df sum_sq mean_sq     f den_df p_value
#>   <chr>           <chr>          <int>  <dbl>   <dbl> <dbl>  <dbl>   <dbl>
#> 1 dysbiosis_score diagnosis:week     1 0.0958  0.0958   159     44 3.3e-16
#> # Attributes: method, n_samples, formula, by, conf_level, random, random_sd,
#> #   resid_sd, reml, log_lik, n_params, aic, bic, values

    # Gevers' MD-index: taxon 6 increases, taxa 1 and 2 decrease.
    log_ratio(counts, 'taxon6', c('taxon1', 'taxon2')) / log(10)
#>       p01_0       p01_4       p01_8      p01_12       p02_0       p02_4 
#> -1.03571555 -1.09691001 -1.20951501 -0.94816836 -1.10037055 -1.86332286 
#>       p02_8      p02_12       p03_0       p03_4       p03_8      p03_12 
#> -1.06069784 -1.03476211 -1.40369234 -1.11947584 -1.22010809 -1.23044892 
#>       p04_0       p04_4       p04_8      p04_12       p05_0       p05_4 
#> -1.02802872 -0.97444590 -1.07918125 -1.30642503 -1.39794001 -1.25527251 
#>       p05_8      p05_12       p06_0       p06_4       p06_8      p06_12 
#> -0.94200805 -1.00000000 -1.10266234 -0.83108733 -0.80986566 -1.16435286 
#>       p07_0       p07_4       p07_8      p07_12       p08_0       p08_4 
#> -1.21748394 -0.70513031 -0.11197376  0.01258913 -0.96023287 -0.47712125 
#>       p08_8      p08_12       p09_0       p09_4       p09_8      p09_12 
#> -0.11323198  0.12646526 -1.27300127 -0.66717817 -0.17286229  0.04764163 
#>       p10_0       p10_4       p10_8      p10_12       p11_0       p11_4 
#> -1.26126287 -0.46073084 -0.32735893  0.04792355 -0.94612462 -0.61804810 
#>       p11_8      p11_12       p12_0       p12_4       p12_8      p12_12 
#> -0.15836249  0.04685558 -1.17026172 -0.59630766 -0.13469857  0.07085586 
```
