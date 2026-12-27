# Microbial source tracking (FEAST)

Estimates what share of each **sink** sample's community came from each
**source**, and from an **unknown** source, by FEAST's
expectation-maximization (Shenhav et al. 2019): a maximum-likelihood fit
of the sink as a mixture of the sources, re-estimating the sources'
distributions together with the mixing proportions.

## Usage

``` r
feast(
  counts,
  sources,
  data = NULL,
  margin = 1L,
  environments = FALSE,
  depth = NULL,
  max_iters = 1000L,
  tol = 1e-06,
  seed = 0L,
  split = NULL,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of whole-number counts (samples \\\times\\ features),
  sources and sinks together, or any table type listed under "Input
  Types".

- sources:

  Each sample's source environment: a vector with one value per sample
  (matched by name when both are named), or the name of a column of
  `data`. **`NA` marks a sink.** Every other sample is a source; with
  `environments = TRUE`, samples with the same label are pooled into one
  source. To leave a sample out altogether, remove it from `counts`.

- data:

  Optional sample metadata: a data frame with one row per sample
  (matched to the samples by row name when both have names), for
  `sources` to name a column of.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- environments:

  Pool the source samples of each environment (the values of `sources`)
  into one source, by summing their counts. Default: `FALSE`: each
  source sample is a source of its own, as in FEAST.

- depth:

  Rarefy every sample (sources and sinks) to this many reads first, or
  `NULL` (the default) not to rarefy. A source sample with fewer reads
  is an error; sinks with fewer are left out, with a warning.

- max_iters:

  The most EM iterations for each sink. Default: `1000`, as FEAST's
  `EM_iterations`.

- tol:

  The EM stops when the log-likelihood rises by less than this per
  iteration (checked every 10 iterations). Default: `1e-6`, FEAST's
  convergence threshold.

- seed:

  Random seed for the rarefaction (used only with `depth`): any integer.
  Default: `0`.

- split:

  To track the sources separately within each level of a column of
  `data` (each body site, say), on that level's samples alone: its name,
  or one value per sample. Each level's sinks are then traced to the
  sources of the same level (as with FEAST's `different_sources_flag`),
  which must have both; sources without a level are left out. The plot
  has a panel per level. See "Splitting other analyses" below, and
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md).
  `NULL` (the default) for one analysis of all the samples.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A numeric matrix, a mieco result of kind `source` (class
`c("mieco", "matrix", "array")`; see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)), as
[`sourcetracker()`](https://cmmr.github.io/mieco/reference/sourcetracker.md)'s:
one row per sink, and one column per source, then `"Unknown"`. Each row
holds the sink's estimated mixing proportions, and sums to 1. The
sources are the source samples, in the order of `counts`, named by
sample; with `environments = TRUE`, the environments (in the order of
`levels(sources)` for a factor, otherwise sorted by name in the C
locale).

Attributes:

- `n_iters`:

  The EM iterations run for each sink.

- `converged`:

  For each sink, whether the EM stopped by `tol` (`FALSE`: it reached
  `max_iters`).

- `log_lik`:

  Each sink's log-likelihood at the estimates: of the sink and the
  sources together, multinomial coefficients included.

- `method`:

  `"feast"`.

It is still a matrix: `x[, "Unknown"]`, `rowSums(x)` and `barplot(t(x))`
work as for any other.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the usual
stacked bar chart, with
[`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(see
[source_plots](https://cmmr.github.io/mieco/reference/source_plots.md));
`as.data.frame(x, part = "fit")` gives the attributes as a table.

## Details

**The model** (Shenhav et al. 2019). A sink \\x\\ (counts \\x_j\\ of
features \\j\\, \\C\\ reads) is a draw from a mixture of \\K\\ known
sources and one unknown source: \\x \sim \mathrm{Multinomial}(C,
\beta)\\, \\\beta_j = \sum_i \alpha_i \gamma\_{ij}\\, with mixing
proportions \\\alpha\\ (summing to 1) and each source's true
distribution \\\gamma_i\\. Each known source was itself observed as a
sample, \\y_i \sim \mathrm{Multinomial}(C_i, \gamma_i)\\, so its
distribution is estimated from both its own reads and the sink's. The EM
alternates \$\$p(i \mid j) = \alpha_i\gamma\_{ij} / \textstyle\sum_k
\alpha_k\gamma\_{kj},\$\$ \$\$\alpha_i \leftarrow \textstyle\sum_j
x_j\\p(i \mid j) / C, \quad \gamma\_{ij} \leftarrow (x_j\\p(i \mid j) +
y\_{ij}) / \textstyle\sum_j (x_j\\p(i \mid j) + y\_{ij}),\$\$ the
unknown source having no \\y\\ term. It stops when the log-likelihood
rises by less than `tol` per iteration (the paper's threshold doesn't
say of what), or after `max_iters` iterations. The likelihood, whose
logarithms cost far more than the EM's steps, is checked every 10
iterations (and at `max_iters`), so `n_iters` is a multiple of 10 unless
it reached `max_iters`. Each sink is fitted on its own.

**The start.** The paper doesn't give one. mieco starts from equal
proportions (\\1/(K+1)\\ each) and the sources' observed distributions
\\y_i/C_i\\. The unknown source starts as the sink's reads that the
known sources can't account for: the mixture of the sources' observed
distributions that best fits the sink (with the distributions held
fixed) gives each feature an expected count, and the unknown source
starts as the reads above that by more than three standard deviations
(of the sink's sampling and of the sources' estimates), normalised;
every read of a feature no source has counts. Without such reads the
unknown source starts, and stays, at 0 (and the known sources at \\1/K\\
each). EM keeps a distribution at 0 wherever it starts at 0, so the
unknown source can only take the features where it starts. (The model's
likelihood is highest with everything from the unknown source, whose
distribution is free; the start keeps it to what the sources can't
explain. In simulated mixtures this start recovered the known
proportions far better than an unknown source started from the sink's
excess over an equal mixture of the sources, which credits the unknown
source with sampling noise.)

**The unknown source is a lower bound where it resembles the known
ones.** Reads that the known sources could have given are credited to
them. In simulated mixtures the unknown source's share was recovered to
about 0.02 when it was distinct, and was underestimated by about 0.09 to
0.14 on average when it shared 30% to 60% of its composition with the
known sources.

**Sinks, sources and the unknown source.** A *sink* is a community whose
origins are in question; the *sources* are samples of where it may have
come from. The model assumes that a sink is a mixture of its sources
(and the unknown); it is not when communities change after they arrive,
which Shenhav et al. discuss. In their simulations, FEAST estimated the
unknown source better than SourceTracker, which tended to underestimate
it.

**Sources as samples or as environments.** As in FEAST, each source
sample is a source of its own: a source's proportion is that sample's
share, and the share of an environment is the sum over its samples
(`rowsum(t(x), env)`). With `environments = TRUE` the samples of each
environment are pooled first, which treats them as draws from one
distribution.

**Rarefaction.** FEAST rarefies each sink and its sources to the
smallest depth among them by default (its `COVERAGE`); mieco doesn't
rarefy unless `depth` is given, so that results are deterministic. With
`depth`, each sample is rarefied as
[`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md) would
rarefy it (`rarefy(counts, depth, seed = seed)`), and the result is the
same for any `cpus`.

**The stacked bar chart.** `plot(x)` draws one bar per sink, divided by
source, with the unknown in grey.

## Differences from FEAST

- One `sources` vector, with `NA` for sinks, replaces FEAST's `Env`,
  `SourceSink` and `id` metadata columns. Every sink is tracked against
  the same sources; FEAST's `different_sources_flag` (each sink with its
  own sources) is `split`: a column with one value for the sinks and the
  sources that belong together.

- No rarefaction unless `depth` is given (FEAST rarefies to the smallest
  depth by default), and the result is deterministic.

- The EM stops at `tol` as well as at `max_iters` (FEAST's
  `EM_iterations`).

- mieco's own start (above). Results therefore differ from FEAST's,
  which also vary from run to run; in simulated mixtures both recovered
  the true proportions about equally well.

- Counts must be whole numbers.

## Same names in other packages

FEAST's package (cozygene/FEAST on GitHub, not on CRAN) exports
`FEAST()`, the same method. See
[`sourcetracker()`](https://cmmr.github.io/mieco/reference/sourcetracker.md)
for SourceTracker.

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

Shenhav, L., Thompson, M., Joseph, T. A., Briscoe, L., Furman, O.,
Bogumil, D., Mizrahi, I., Pe'er, I., & Halperin, E. (2019). FEAST: fast
expectation-maximization for microbial source tracking. *Nature
Methods*, 16, 627-632.
[doi:10.1038/s41592-019-0431-x](https://doi.org/10.1038/s41592-019-0431-x)

## See also

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers.

## Examples

``` r
    # Two source environments, three samples of each, and three sinks:
    # a mix of soil and water, mostly soil, and mostly something else.
    soil  <- c(300, 200, 100, 50, 0, 0, 0, 0)
    water <- c(0, 0, 50, 100, 200, 300, 0, 0)
    other <- c(0, 0, 0, 0, 0, 0, 300, 350)
    counts <- rbind(
      soil1  = soil + c(10, 0, 5, 0, 0, 0, 0, 0),
      soil2  = soil + c(0, 20, 0, 5, 0, 0, 0, 0),
      soil3  = soil,
      water1 = water + c(0, 0, 0, 0, 10, 0, 0, 0),
      water2 = water + c(0, 0, 0, 10, 0, 20, 0, 0),
      water3 = water,
      mix    = soil + water,
      soily  = 3 * soil + water,
      novel  = soil + 5 * other )
    sources <- c(rep('soil', 3), rep('water', 3), NA, NA, NA)

    # Each source sample a source of its own, as in FEAST.
    fe <- feast(counts, sources)
    fe
#> # A matrix: 3 sinks × 7 sources
#> # Source contributions (FEAST)
#>        soil1  soil2  soil3 water1 water2 water3 Unknown
#> mix   0.195  0.131  0.175  0.177  0.152  0.17     0
#> soily 0.279  0.212  0.259  0.0877 0.0774 0.0847   0
#> novel 0.0638 0.0446 0.0582 0      0      0        0.833
#> # Attributes: n_iters, converged, log_lik, method

    # The share of each environment: the sums over its samples.
    rowsum(t(fe), c(sources[1:6], 'Unknown'))
#>               mix     soily     novel
#> Unknown 0.0000000 0.0000000 0.8333333
#> soil    0.5005125 0.7502387 0.1666667
#> water   0.4994875 0.2497613 0.0000000

    # Or the environments pooled first.
    fe <- feast(counts, sources, environments = TRUE)
    plot(fe)
```
