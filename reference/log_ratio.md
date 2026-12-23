# Log Ratio of Summed Abundances

One value per sample: the log of the summed abundance of the `numerator`
features over that of the `denominator` features, as Qurro plots it.

## Usage

``` r
log_ratio(counts, numerator, denominator, margin = 1L, pseudocount = "auto")
```

## Arguments

- counts:

  A numeric matrix of non-negative abundances (samples \\\times\\
  features), or any of the objects listed under **Input Types**. Counts,
  proportions, and the output of a zero replacement are all accepted:
  each sample's scale cancels out of the ratio.

- numerator, denominator:

  The features on the top and the bottom of the ratio, each given as
  feature names, (1-based) feature indices, or a logical vector with one
  value per feature. Both are required, each must select at least one
  feature, and they must not share any. The two may use different forms
  (names for one, indices for the other).

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- pseudocount:

  Added to every selected value before summing, so \\r c\\ is added to a
  numerator of \\r\\ features. `"auto"` (the default; `NULL` is the
  same) adds nothing when every sample's numerator and denominator sum
  to more than 0 (a sum is positive unless all of its features are zero,
  so zeros in single features need no pseudocount here, unlike in
  [`balance()`](https://cmmr.github.io/mieco/reference/balance.md)'s
  geometric means); otherwise it adds, to every sample, the other
  log-ratio functions' pseudocount: half the smallest value above zero
  of the whole table, to two significant digits (0.5 for counts), and
  says so (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md)).
  `0` adds nothing, leaving those samples `NA`. See **Zeros**.

## Value

A numeric vector with one value per sample, in the order of `counts` and
named after the samples (unnamed if they have no names), whatever the
`margin`. Larger values mean relatively more of the numerator.
Attributes:

- `method`: `'log_ratio'`.

- `numerator`, `denominator`: the selected features' names (their
  indices when the features have no names), in the order of `counts`.

- `pseudocount`: the pseudocount used (`0` for none).

It is a mieco result of kind `log_ratio` (class `"mieco"`; see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)), which gives
it a short [`print()`](https://rdrr.io/r/base/print.html) (a header
naming the features, then the values) and a
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) by group or
against a numeric variable
([log_ratio_plots](https://cmmr.github.io/mieco/reference/log_ratio_plots.md)).
Everything else treats it as a plain numeric vector
([`is.numeric()`](https://rdrr.io/r/base/numeric.html) is `TRUE`);
subsetting (`x[1:5]`), [`sort()`](https://rdrr.io/r/base/sort.html), and
arithmetic or maths (`-x`, `x - mean(x)`, `abs(x)`) return a plain named
vector without the attributes, which no longer describe the values.

The vector drops straight into metadata (`data$ratio <- log_ratio(...)`)
and into any test or fit that takes a per-sample variable, such as
[`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md) or
[`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md).

## Details

For a sample \\x\\, numerator features \\N\\ and denominator features
\\D\\, the log ratio is \$\$\log\frac{\sum\_{i \in N} (x_i +
c)}{\sum\_{j \in D} (x_j + c)}\$\$ with \\c\\ the pseudocount (natural
logs). With one feature on each side, this is the log ratio of two
features, and equals the matching
[`balance()`](https://cmmr.github.io/mieco/reference/balance.md) divided
by \\\sqrt{1/2}\\.

Ratios between features can be interpreted without knowing each sample's
total load: if the ratio of A to B goes up, it went up whatever happened
to the total (the "reference frames" of Morton et al. 2019). Qurro
(Fedarko et al. 2020) is a tool for choosing the numerator and
denominator interactively from feature rankings; this function computes
the same log ratio (`log(Num_Sum / Denom_Sum)` in Qurro's `qarcoal`) for
use in R.

**Log ratio or balance?** Sums are robust to zeros in single features
and easy to explain ("the log of the ratio of total Firmicutes to total
Bacteroidetes"), but a sum is dominated by its most abundant features.
[`balance()`](https://cmmr.github.io/mieco/reference/balance.md) uses
geometric means instead: every feature counts equally, it is a
coordinate of the isometric log-ratio geometry the CoDa theory is built
on, and its scale makes balances of different sizes comparable; but a
zero in any one of its features needs replacing first.

## Zeros

Zeros in single features are harmless as long as each sum is positive,
so `pseudocount = "auto"` (the default) uses none when every sample's
sums are: the result is that of `pseudocount = 0`, with no message. (The
other log-ratio functions' `"auto"` adds a pseudocount whenever the
table has a zero, which geometric means need.) A sample whose numerator
or denominator sums to 0 has no defined ratio; then `"auto"` adds half
the smallest value above zero of the whole table (every sample's value
of `counts`, as given; the stored values of a sparse table) to every
selected value of every sample, as a given `pseudocount` would be, and
says how many samples needed it. A selection whose features are zero in
every sample then has a value for every sample too, from the pseudocount
alone. The pseudocount used is the result's `pseudocount` attribute, and
the methods text gives it.

With `pseudocount = 0`, those samples' values are `NA`, with one warning
naming them. (Qurro drops those samples; mieco keeps their place, so the
result lines up with `counts`.)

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

Morton, J. T., Marotz, C., Washburne, A., et al. (2019). Establishing
microbial composition measurement standards with reference frames.
*Nature Communications*, 10, 2719.
[doi:10.1038/s41467-019-10656-5](https://doi.org/10.1038/s41467-019-10656-5)

Fedarko, M. W., Martino, C., Morton, J. T., et al. (2020). Visualizing
'omic feature rankings and log-ratios using Qurro. *NAR Genomics and
Bioinformatics*, 2, lqaa023.
[doi:10.1093/nargab/lqaa023](https://doi.org/10.1093/nargab/lqaa023)

## See also

[`balance()`](https://cmmr.github.io/mieco/reference/balance.md) for the
ratio of geometric means;
[`alr()`](https://cmmr.github.io/mieco/reference/alr.md) for every
feature against one;
[`vlr()`](https://cmmr.github.io/mieco/reference/vlr.md),
[`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md) and
[`phi_s()`](https://cmmr.github.io/mieco/reference/phi_s.md) for finding
features that move together.
[`log_ratio_features()`](https://cmmr.github.io/mieco/reference/log_ratio_features.md)
to take the numerator and denominator from the two ends of a ranking,
and
[log_ratio_plots](https://cmmr.github.io/mieco/reference/log_ratio_plots.md)
to plot the result.

## Examples

``` r
    # Oral streptococci and Haemophilus against skin taxa
    r <- log_ratio(
      ex_counts,
      numerator   = c('Streptococcus', 'Haemophilus'),
      denominator = c('Propionibacterium', 'Staphylococcus', 'Corynebacterium') )
    r
#> Log ratio of 2 over 3 features; pseudocount 0
#> Numerator:   'Streptococcus', 'Haemophilus'
#> Denominator: 'Corynebacterium', 'Propionibacterium', 'Staphylococcus'
#>    Saliva      Gums      Nose     Stool 
#>  5.834811  6.086775 -3.714588  0.000000 

    # The same, by index
    log_ratio(ex_counts, c(1, 4), c(3, 5, 6))
#> Log ratio of 2 over 3 features; pseudocount 0
#> Numerator:   'Streptococcus', 'Haemophilus'
#> Denominator: 'Corynebacterium', 'Propionibacterium', 'Staphylococcus'
#>    Saliva      Gums      Nose     Stool 
#>  5.834811  6.086775 -3.714588  0.000000 

    # Zero sums: a pseudocount for every sample ("auto"), or NA (0)
    log_ratio(ex_counts, 2, 6)
#> pseudocount = 0.5: half the smallest value above zero; 1 of 4 samples has a zero sum.
#> Log ratio of 1 over 1 feature; pseudocount 0.5
#> Numerator:   'Bacteroides'
#> Denominator: 'Staphylococcus'
#>    Saliva      Gums      Nose     Stool 
#>  1.609438  1.098612 -4.549657  6.010450 
    suppressWarnings(log_ratio(ex_counts, 2, 6, pseudocount = 0))
#> Log ratio of 1 over 1 feature; pseudocount 0
#> Numerator:   'Bacteroides'
#> Denominator: 'Staphylococcus'
#> 1 sample is NA (a zero sum)
#>    Saliva      Gums      Nose     Stool 
#>        NA  1.386294 -4.770685  6.415097 
```
