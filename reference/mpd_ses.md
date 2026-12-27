# Net Relatedness and Nearest Taxon Indices (SES of MPD and MNTD)

Tests whether the taxa in each sample are more closely related
(phylogenetic clustering) or more distantly related (overdispersion)
than in random communities: the standardized effect sizes of
[`mpd()`](https://cmmr.github.io/mieco/reference/mpd.md) and
[`mntd()`](https://cmmr.github.io/mieco/reference/mpd.md) against a null
model. Their negatives are Webb's Net Relatedness Index (**NRI**, from
MPD) and Nearest Taxon Index (**NTI**, from MNTD), so positive values
mean clustering. This is picante's `ses.mpd()` and `ses.mntd()`, and
phylocom's `comstruct`.

## Usage

``` r
mpd_ses(
  counts,
  tree = NULL,
  taxa_dm = NULL,
  weighted = FALSE,
  null_model = "taxa_labels",
  n_draws = 999L,
  n_swaps = 1000L,
  margin = 1L,
  seed = 0L,
  cpus = n_cpus()
)

mntd_ses(
  counts,
  tree = NULL,
  taxa_dm = NULL,
  weighted = FALSE,
  null_model = "taxa_labels",
  n_draws = 999L,
  n_swaps = 1000L,
  margin = 1L,
  seed = 0L,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of non-negative abundances (samples \\\times\\ taxa,
  see `margin`), or any of the other objects listed in "Input Types".
  Values need not be integers:
  [`mpd()`](https://cmmr.github.io/mieco/reference/mpd.md) and
  [`mntd()`](https://cmmr.github.io/mieco/reference/mpd.md) use only
  presence, and the weighted forms only relative abundances. The taxa
  must have names, to match them to the tips of `tree` or the labels of
  `taxa_dm`.

- tree:

  A `phylo` object with branch lengths (none negative or missing), whose
  tips include every taxon of `counts` (see
  [`read_tree()`](https://cmmr.github.io/mieco/reference/read_tree.md)).
  Tips that aren't taxa of `counts` are ignored. Can be omitted if a
  tree is embedded with the `counts` object or as
  `attr(counts, 'tree')`. Distances are path lengths along the tree
  (patristic distances), as from `ape::cophenetic.phylo()`. The tree may
  be unrooted, or have polytomies or nodes with one child: none of these
  change path lengths.

- taxa_dm:

  Instead of `tree`: the dissimilarities among the taxa, as a `dist`
  object or symmetric matrix (picante's `dis`, which may be
  functional-trait distances, for instance). Labels are matched to the
  taxa of `counts`; without labels, rows are taken in the order of
  `counts`' taxa. An embedded tree is ignored when `taxa_dm` is given.

- weighted:

  Weight each taxon by its abundance:
  [`weighted_mpd()`](https://cmmr.github.io/mieco/reference/mpd.md) and
  [`weighted_mntd()`](https://cmmr.github.io/mieco/reference/mpd.md)
  (picante's `abundance.weighted`, phylocom's `-a`). Default: `FALSE`

- null_model:

  How the random communities are made. One of `"taxa_labels"` (the
  default), `"richness"`, `"frequency"`, `"sample_pool"`,
  `"phylogeny_pool"`, `"independent_swap"`, `"trial_swap"`, or (for
  `mpd_ses()` only) `"exact"`; see "Null models". picante's spellings
  (`"taxa.labels"`, `"independentswap"`, ...) are accepted too.

- n_draws:

  The number of random communities per sample (picante's `runs`).
  Default: `999`

- n_swaps:

  For the two swap models: the number of swaps that make each random
  table from the observed one (picante's `iterations`). Ignored
  otherwise. Default: `1000`

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- seed:

  An integer seed for the random communities. The same `seed` gives
  identical results, for any number of `cpus`. Default: `0`

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A data frame with one row per sample, a mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)) of kind
`mpd_ses` (`mntd_ses`) that
[`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
draws (see "Plots" below), with columns:

- `sample`: The sample's name.

- `n_taxa`: Its number of taxa (non-zero values).

- `obs`: Its MPD (MNTD).

- `null_mean`, `null_sd`: The mean and standard deviation (divisor \\n -
  1\\) of MPD (MNTD) over the random communities.

- `z`: The standardized effect size, `(obs - null_mean) / null_sd`
  (picante's `mpd.obs.z`).

- `nri` (`nti`): `-z`.

- `rank`: The rank of `obs` among itself and the random values, ties
  averaged.

- `p_value`: `rank / (n_draws + 1)`: the lower tail, so a small
  `p_value` means clustering, and one near 1 overdispersion (picante's
  `mpd.obs.p`).

- `n_draws`: The random communities used: those where MPD (MNTD) is
  defined (with `"frequency"`, a random sample can have fewer than two
  taxa).

With `null_model = "exact"`, `null_mean` and `null_sd` are exact, and
`rank`, `p_value` and `n_draws` are `NA`.

Attributes: `method` (`"mpd_ses"` or `"mntd_ses"`), `null_model`,
`n_draws` (as given), `n_swaps` (the swap models only) and `weighted`.

## Details

**Null models**

|  |  |  |
|----|----|----|
| `null_model` | Each random community | Keeps |
| `"taxa_labels"` | the tips' labels shuffled: the table's taxa are moved to tips drawn at random from **every** tip of `tree` (or label of `taxa_dm`) | the table |
| `"richness"` | each sample's values moved to taxa drawn at random from all the table's taxa | each sample's richness and values |
| `"frequency"` | each taxon's values moved to samples drawn at random | each taxon's frequency and values |
| `"sample_pool"` | as `"richness"`, from the taxa present in at least one sample | richness |
| `"phylogeny_pool"` | as `"richness"`, from every tip of `tree` (or label of `taxa_dm`) | richness |
| `"independent_swap"` | `n_swaps` swaps of 2 \\\times\\ 2 checkerboards (Gotelli 2000) | each sample's richness and each taxon's frequency |
| `"trial_swap"` | `n_swaps` attempted swaps (Miklós & Podani 2004) | as above |
| `"exact"` | (no draws) the exact mean and standard deviation of MPD over random sets of tips, as `"phylogeny_pool"` | richness |

A sample's abundances go with its taxa: under the pool models and
`"richness"` they are given in random order to the drawn taxa, and in
the swaps each taxon keeps its values (as in picante and phylocom). They
matter only with `weighted = TRUE`.

Which null model answers which question is discussed by Kembel (2009)
and Hardy (2008): `"taxa_labels"` and `"phylogeny_pool"` ask whether the
sample is a random draw from the tree, `"richness"` and `"sample_pool"`
whether it is a random draw from the taxa observed, and the swaps also
hold how common each taxon is. Because `"taxa_labels"` and
`"phylogeny_pool"` draw from **every tip**, a tree with many taxa that
could never occur in the study makes every sample look clustered: prune
the tree to the study's species pool first (picante gives the same
advice).

**Exact moments** (`null_model = "exact"`, `mpd_ses()` only). For \\S\\
tips drawn at random from all \\T\\ without replacement (the
`"phylogeny_pool"` model; per sample, also `"taxa_labels"`), with the
sample's abundances given to them at random, MPD is a sum over pairs of
positions. Its mean is the mean distance \\\mu\\ between two distinct
tips, and its variance follows from three sums over the tips: of the
squared deviations \\(d\_{ab} - \mu)^2\\, and of the squares of each
tip's total deviation \\\sum_b (d\_{ab} - \mu)\\, weighted by how many
pairs of sample positions share two, one or no positions. With a tree,
all three take one pass over its branches, so no draws are needed (as in
Tsirogiannis, Sandel & Cheliotis 2012, for the unweighted MPD). Then `z`
is exact, but has no rank or p-value; `pnorm(z)` is a normal
approximation to the lower-tail p-value. No exact form is implemented
for MNTD.

**Speed and memory**

Each random community's MPD (MNTD) is computed from the tree as in
[`mpd()`](https://cmmr.github.io/mieco/reference/mpd.md), in time
proportional to \\S \log S\\, with no taxa \\\times\\ taxa matrix. Draws
run in parallel, each from its own random-number stream, and are summed
in a fixed order, so results are identical for any number of `cpus`. The
swap models keep one samples \\\times\\ taxa map per thread (4 bytes per
cell), and use fewer threads when the maps would take more than 1 GB.

**Differences from picante**

picante 1.8.4's `ses.mpd()` and `ses.mntd()` draw with R's random
numbers, mieco with its own (PCG), so the null values differ draw by
draw; given the same random communities, the results agree to about
\\10^{-12}\\. Other differences:

- picante's `"sample.pool"` makes the same communities as its
  `"richness"`, drawing from every column of the table, including taxa
  absent from every sample; mieco's `"sample_pool"` draws only from taxa
  present in some sample. They agree when no taxon is absent from every
  sample.

- picante's shuffles for `"richness"` and `"frequency"` are not quite
  uniform (each position's chance of holding a value varies by a few
  percent); mieco's are.

- With `"frequency"`, a random sample can have fewer than two taxa.
  picante leaves those draws out of the mean and standard deviation but
  still divides the rank by `runs + 1`; mieco divides by the number of
  draws used plus one.

- When a sample has fewer than two taxa, picante gives `NaN` for
  `mpd.rand.mean` (all draws `NA`) and an arbitrary rank and p-value if
  it isn't `NA`; mieco gives `NA`.

- Random values within \\10^{-12}\\ (relative) of `obs` count as ties.

- Each swap-model draw is a chain of its own from the observed table, as
  in picante (phylocom instead continues one chain). When no swap is
  possible (every pair of samples nested), picante's independent swap
  never ends; mieco warns and uses the observed table.

**Same names in other packages**

picante calls these `ses.mpd()` and `ses.mntd()`; there are no functions
named `nri()` or `nti()`.

## Plots

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a result
draws
[`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
a dot chart of each sample's NRI (NTI), sorted, with dashed lines at
\\\pm 1.96\\; samples with a `p_value` below 0.05 or above 0.95 are
filled and highlighted. The title is the result's (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)); the caption
names the null model. Given to
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
[`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
after `x`:

- `groups`: optional groups of the samples (one value per row of `x`),
  which split and colour the dot chart.

- `...`: graphical parameters for
  [`graphics::dotchart()`](https://rdrr.io/r/graphics/dotchart.html),
  such as `main`, `xlab` or `cex`.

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

Webb, C. O., Ackerly, D. D., McPeek, M. A., & Donoghue, M. J. (2002).
Phylogenies and community ecology. *Annual Review of Ecology and
Systematics*, 33, 475-505.
[doi:10.1146/annurev.ecolsys.33.010802.150448](https://doi.org/10.1146/annurev.ecolsys.33.010802.150448)

Webb, C. O., Ackerly, D. D., & Kembel, S. W. (2008). Phylocom: software
for the analysis of phylogenetic community structure and trait
evolution. *Bioinformatics*, 24(18), 2098-2100.
[doi:10.1093/bioinformatics/btn358](https://doi.org/10.1093/bioinformatics/btn358)

Kembel, S. W. (2009). Disentangling niche and neutral influences on
community assembly: assessing the performance of community phylogenetic
structure tests. *Ecology Letters*, 12(9), 949-960.
[doi:10.1111/j.1461-0248.2009.01354.x](https://doi.org/10.1111/j.1461-0248.2009.01354.x)

Hardy, O. J. (2008). Testing the spatial phylogenetic structure of local
communities: statistical performances of different null models and test
statistics on a locally neutral community. *Journal of Ecology*, 96(5),
914-926.
[doi:10.1111/j.1365-2745.2008.01421.x](https://doi.org/10.1111/j.1365-2745.2008.01421.x)

Gotelli, N. J. (2000). Null model analysis of species co-occurrence
patterns. *Ecology*, 81(9), 2606-2621.
[doi:10.1890/0012-9658(2000)081\[2606:NMAOSC\]2.0.CO;2](https://doi.org/10.1890/0012-9658%282000%29081%5B2606%3ANMAOSC%5D2.0.CO%3B2)

Miklós, I., & Podani, J. (2004). Randomization of presence-absence
matrices: comments and new algorithms. *Ecology*, 85(1), 86-92.
[doi:10.1890/03-0101](https://doi.org/10.1890/03-0101)

Tsirogiannis, C., Sandel, B., & Cheliotis, D. (2012). Efficient
computation of popular phylogenetic tree measures. *Algorithms in
Bioinformatics* (WABI 2012), LNCS 7534, 30-43.
[doi:10.1007/978-3-642-33122-0_3](https://doi.org/10.1007/978-3-642-33122-0_3)

## See also

[`mpd()`](https://cmmr.github.io/mieco/reference/mpd.md),
[`mntd()`](https://cmmr.github.io/mieco/reference/mpd.md);
[`faith()`](https://cmmr.github.io/mieco/reference/faith.md);
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md).

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers.

Other Phylogenetic metrics:
[`beta_mpd()`](https://cmmr.github.io/mieco/reference/beta_mpd.md),
[`bwpd()`](https://cmmr.github.io/mieco/reference/bwpd.md),
[`faith()`](https://cmmr.github.io/mieco/reference/faith.md),
[`generalized_unifrac()`](https://cmmr.github.io/mieco/reference/generalized_unifrac.md),
[`hill_phylo()`](https://cmmr.github.io/mieco/reference/hill_phylo.md),
[`mpd()`](https://cmmr.github.io/mieco/reference/mpd.md),
[`normalized_unifrac()`](https://cmmr.github.io/mieco/reference/normalized_unifrac.md),
[`philr_distance()`](https://cmmr.github.io/mieco/reference/philr_distance.md),
[`shannon_phylo()`](https://cmmr.github.io/mieco/reference/shannon_phylo.md),
[`unweighted_unifrac()`](https://cmmr.github.io/mieco/reference/unweighted_unifrac.md),
[`variance_adjusted_unifrac()`](https://cmmr.github.io/mieco/reference/variance_adjusted_unifrac.md),
[`weighted_unifrac()`](https://cmmr.github.io/mieco/reference/weighted_unifrac.md)

## Examples

``` r
    # Net Relatedness Index, against shuffled tip labels.
    res <- mpd_ses(ex_counts, ex_tree, n_draws = 99)
    res
#> # A data.frame: 4 × 10
#> # Net Relatedness Index (NRI)
#>   sample n_taxa   obs null_mean null_sd       z     nri  rank p_value n_draws
#>   <chr>   <int> <dbl>     <dbl>   <dbl>   <dbl>   <dbl> <dbl>   <dbl>   <int>
#> 1 Saliva      4  92.2      78.1   13.4    1.05   -1.05   84     0.84       99
#> 2 Gums        5  81.4      79      8.61   0.273  -0.273  40.5   0.405      99
#> 3 Nose        6  79.1      79.1    0    NaN     NaN      50.5   0.505      99
#> 4 Stool       5  85.8      79.7    7.65   0.802  -0.802  75     0.75       99
#> # Attributes: method, null_model, n_draws, weighted
    plot(res)


    # Nearest Taxon Index, abundance-weighted, holding richness.
    mntd_ses(ex_counts, ex_tree, weighted = TRUE,
             null_model = 'richness', n_draws = 99)
#> # A data.frame: 4 × 10
#> # Nearest Taxon Index (NTI)
#>   sample n_taxa   obs null_mean null_sd      z    nti  rank p_value n_draws
#>   <chr>   <int> <dbl>     <dbl>   <dbl>  <dbl>  <dbl> <dbl>   <dbl>   <int>
#> 1 Saliva      4  69.4      62.5    17.3  0.398 -0.398  67     0.67       99
#> 2 Gums        5  34.4      58.8    27   -0.908  0.908  19     0.19       99
#> 3 Nose        6  35.2      51.7    15   -1.1    1.1    22     0.22       99
#> 4 Stool       5 104        56.5    26.3  1.79  -1.79   95.5   0.955      99
#> # Attributes: method, null_model, n_draws, weighted

    # Exact null moments for MPD: no draws.
    mpd_ses(ex_counts, ex_tree, null_model = 'exact')
#> # A data.frame: 4 × 10
#> # Net Relatedness Index (NRI)
#>   sample n_taxa   obs null_mean null_sd       z     nri  rank p_value n_draws
#>   <chr>   <int> <dbl>     <dbl>   <dbl>   <dbl>   <dbl> <dbl>   <dbl>   <int>
#> 1 Saliva      4  92.2      79.1    13.1   1      -1        NA      NA      NA
#> 2 Gums        5  81.4      79.1     8.2   0.285  -0.285    NA      NA      NA
#> 3 Nose        6  79.1      79.1     0   NaN     NaN        NA      NA      NA
#> 4 Stool       5  85.8      79.1     8.2   0.821  -0.821    NA      NA      NA
#> # Attributes: method, null_model, n_draws, weighted
```
