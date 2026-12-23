# iCAMP: Community Assembly by Phylogenetic Bin

How much of the turnover between each pair of samples is due to
**selection**, **dispersal** and **drift**, as fractions that add up to
1, by Ning et al.'s (2020) iCAMP: Stegen et al.'s framework
([`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md))
applied within **phylogenetic bins**, groups of closely related taxa,
where phylogenetic turnover is a better guide to niche turnover than
over the whole community. Each bin's process in each pair is weighted by
the bin's abundance in the two samples, so a pair is not given one
label, and the bins (lineages) behind each process are known.

## Usage

``` r
icamp(
  counts,
  tree = NULL,
  taxa_dm = NULL,
  groups = NULL,
  data = NULL,
  max_distance = 0.2,
  min_bin_size = 24L,
  index = "confidence",
  nti_threshold = 1.96,
  rc_threshold = 0.95,
  conf_threshold = 0.975,
  n_draws = 1000L,
  margin = 1L,
  seed = 0L,
  split = NULL,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of counts (samples \\\times\\ taxa, see `margin`), or
  any of the other objects listed in "Input Types". Whole numbers:
  individuals are drawn for the null communities, so rarefy first (see
  [`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md)), as
  Ning et al. did. The taxa must have names, to match them to the tips
  of `tree` or the labels of `taxa_dm`.

- tree:

  A phylogenetic tree (a `phylo` object, as
  [`read_tree()`](https://cmmr.github.io/mieco/reference/read_tree.md)
  returns) whose tips are the taxa of `counts`, rooted: the bins are cut
  at a depth below the root. Taken from `counts` when it is a phyloseq,
  rbiom or TreeSummarizedExperiment object that holds one. Give `tree`
  or `taxa_dm`.

- taxa_dm:

  Instead of `tree`, the dissimilarities among the taxa (a `dist`, or a
  square matrix, with the taxa's names). The bins are then cut from its
  average-linkage (UPGMA) tree; the \\\beta\\MPD values use `taxa_dm`
  itself.

- groups:

  Optional: the samples' groups (one value per sample, or the name of a
  column of `data`). Then only the pairs of samples in the same group
  are analysed, and the summaries are given for each group too. Default:
  `NULL` (all pairs, one group).

- data:

  A data frame with one row per sample, holding `groups`. Matched to the
  samples by row names when it has them. Default: `NULL` Samples with a
  missing value (`NA`) in a variable the call uses are left out, with a
  warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- max_distance:

  The phylogenetic distance within which taxa are put in one bin before
  small bins are merged (iCAMP's `ds`): the tree is cut at depth \\(D -
  \\`max_distance`\\)/2\\ below its root, \\D\\ its largest distance
  between two tips, so that the taxa of a clade below the cut are at
  most `max_distance` apart on an ultrametric tree. In the units of the
  tree's branch lengths. Default: `0.2`, as iCAMP (for trees of
  nucleotide substitutions per site).

- min_bin_size:

  The fewest taxa in a bin (iCAMP's `bin.size.limit`): smaller bins are
  merged with their nearest relatives (see "Details"). Default: `24`, as
  iCAMP; Ning et al. chose 12 for their soil data. Try 12 to 48.

- index:

  How each bin's null values are judged: `'confidence'` (iCAMP's default
  `"Confidence"`): the share of null values on the other side of the
  observed one, above `conf_threshold`; or `'ses_rc'` (iCAMP's
  `"SES.RC"`, Stegen's framework): \\\beta\\NRI against `nti_threshold`
  and RC\\\_{\textrm{bray}}\\ against `rc_threshold`. Default:
  `'confidence'`.

- nti_threshold:

  With `index = 'ses_rc'`: \\\|\beta\textrm{NRI}\|\\ above this is
  selection. Default: `1.96`, as iCAMP.

- rc_threshold:

  With `index = 'ses_rc'`: \\\|\textrm{RC}\_{\textrm{bray}}\|\\ above
  this is dispersal. Default: `0.95`

- conf_threshold:

  With `index = 'confidence'`: a share of null values above this
  (one-sided) is significant. Default: `0.975`, as iCAMP: two-sided 5%.

- n_draws:

  The number of null draws: shuffles of each bin's taxa across its tips,
  and null communities. Default: `1000`, as iCAMP.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- seed:

  An integer seed for the shuffles. The same `seed` gives identical
  results, for any number of `cpus` and whichever `pairs` are computed.
  Default: `0`

- split:

  To find the processes separately within each level of a column of
  `data` (each body site, say), on that level's samples alone: its name,
  or one value per sample. The bins, and the pool of the null models,
  are those of the level's own samples. The bar plot has a panel per
  level, or, without `groups`, a bar for each. See "Splitting other
  analyses" below, and
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md).
  `NULL` (the default) for one analysis of all the samples.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)) of kind
`icamp`: a list of data frames.

- `pairs`: One row per pair of samples analysed: `sample_1`, `sample_2`,
  their `group` (with `groups`), and the relative importance of the five
  processes in their turnover, `homogeneous_selection`,
  `heterogeneous_selection`, `homogenizing_dispersal`,
  `dispersal_limitation` and `drift`, which add up to 1 (`NA` for a pair
  with an empty sample).

- `groups`: One row for all the pairs (`group` `"all"`) and, with
  `groups`, one per group: `n_pairs` and the mean importance of each
  process over the pairs (iCAMP's `Pt`).

- `bins`: One row per bin, for all the pairs and, with `groups`, for
  each group: `group`, `bin`, `n_taxa`, `abundance` (the bin's mean
  relative abundance in the samples of the pairs), `process` (the
  process of most importance in the bin) and the relative importance of
  each process in the bin's turnovers (iCAMP's `Ptk`).

- `contributions`: Likewise, the bin's contribution to each process,
  `abundance` times its importance in the bin (iCAMP's `BPtk`): over the
  bins, they add up to the group's importance of the process.

- `taxa`: Each taxon's `bin` (`NA` for taxa absent from every sample,
  which are left out).

Attributes: `index`, `nti_threshold`, `rc_threshold`, `conf_threshold`,
`n_draws`, `max_distance`, `min_bin_size`, and `cut`, the depth below
the root at which the tree was cut.

`as.data.frame(x, part = )` gives each part;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws them (see
[icamp_plots](https://cmmr.github.io/mieco/reference/icamp_plots.md)).

## Details

**1. Phylogenetic bins.** The tree, pruned to the taxa present in
`counts`, is cut at depth \\d = (D - \\`max_distance`\\)/2\\ below its
root, \\D\\ the largest patristic distance between two of its tips
(iCAMP's default `d.cut.method = "maxpd"`). Each clade below the cut (a
node at depth \\\ge d\\ whose parent is above it) is a "strict" bin, as
is each tip above the cut. Then, from the tips to the root, at each node
above the cut: if its children hold only bins that are still too small
(fewer than `min_bin_size` taxa), they are united, and the union is a
bin if it is large enough; if a child holds a small bin and another a
large one, the small bin joins the large bin whose own node (the node it
was formed at) is nearest. A small bin left at the root is a bin. Bins
are numbered in the order of their nodes in the tree (as iCAMP numbers
them); with `taxa_dm`, in the order of their first taxon.

**2. Null model analysis in each bin.** For each pair of samples \\k,
l\\ and each bin \\b\\ either holds, with \\p\_{tk}\\ the relative
abundance of taxon \\t\\ in sample \\k\\ (of the sample's whole total):

- \\\beta\\MPD\\\_b = \sum\_{s \in b} \sum\_{t \in b} p\_{sk} p\_{tl}
  d\_{st}\\, against null values with the bin's taxa shuffled across the
  bin's tips (the "taxa shuffle" within the bin);

- Bray-Curtis \\\textrm{BC}\_b = \frac{1}{2} \sum\_{t \in b} \|p\_{tk} -
  p\_{tl}\|\\, against the same from null communities drawn from the
  whole table, as for
  [`raup_crick_bray()`](https://cmmr.github.io/mieco/reference/raup_crick_bray.md).

With `index = 'confidence'`, each statistic's index is \\C = n\_\< / n\\
when \\n\_\< \ge n\_\>\\, else \\-n\_\> / n\\, with \\n\_\<\\ and
\\n\_\>\\ the numbers of the \\n\\ null values below and above the
observed one. With `index = 'ses_rc'`, \\\beta\\NRI \\=
(\beta\textrm{MPD} - \overline{\textrm{null}}) /
\textrm{sd}(\textrm{null})\\ (0 when every null value equals the
observed one) and RC \\= 2(n\_\< + n\_=/2)/n - 1\\.

**3. Classes.** A bin's turnover in a pair is heterogeneous selection
when \\\beta\\MPD's index is above `conf_threshold` (or
`nti_threshold`), homogeneous selection when below minus it; otherwise
dispersal limitation when BC's index is above `conf_threshold` (or
`rc_threshold`), homogenizing dispersal when below minus it; otherwise
drift. Inequalities are strict, as in iCAMP.

**4. Weights.** Each bin's class counts for the pair with weight \\w_b =
(f\_{bk} + f\_{bl})/2\\, \\f\_{bk}\\ the bin's share of sample \\k\\; a
process's importance for the pair is the sum of the weights of the bins
in its class (Ning et al. 2020, eq. 12). Over a group's \\m\\ pairs: the
process's importance is the mean over the pairs (eq. 13); its importance
in bin \\b\\ is \\\sum w_b W_b / \sum w_b\\, \\W_b\\ 1 when bin \\b\\ is
in the process's class (eq. 11); and the bin's contribution to it \\\sum
w_b W_b / m\\ (eq. 14).

**Assumptions.** Within each bin, closely related taxa should have
similar niches (phylogenetic signal); check it with
[`phylo_signal()`](https://cmmr.github.io/mieco/reference/phylo_signal.md)
on a bin's taxa (the `taxa` part). Ning et al. used counts rarefied to
one depth.

**Speed and memory.** Each draw shuffles each bin's taxa (one shuffle
per bin, for every pair) and draws one null community per sample, then
computes both statistics for every pair and bin either sample holds. For
\\\beta\\MPD, two passes over the bin's subtree give, for one sample,
every tip's abundance-weighted distance to the sample's taxa in the bin,
so each pair costs one lookup per taxon (with `taxa_dm`, every pair of
the two samples' taxa in the bin is read instead). A draw costs about as
much as one draw of
[`raup_crick_bray()`](https://cmmr.github.io/mieco/reference/raup_crick_bray.md)
and one of
[`beta_nti()`](https://cmmr.github.io/mieco/reference/beta_nti.md)
together, and no taxa \\\times\\ taxa matrix is formed. Draws are taken
one after another, the samples, bins and pairs of each draw in parallel;
results are identical for any number of `cpus`, and a pair's values
don't depend on which other pairs are analysed. Memory grows with the
number of pairs times the bins they hold (about 50 bytes each; pairs are
processed in batches of about 512 MB, the draws repeated for each
batch); `groups` limits the pairs.

**Differences from iCAMP**

Given the same bins and null values, the indices, classes, weights and
importances are iCAMP 1.9.1's `icamp.big()` and `icamp.bins()`, and the
bins are those of its `taxa.binphy.big()` (checked on its outputs); the
null draws differ (mieco's random numbers), so results differ by Monte
Carlo error. Other differences:

- iCAMP's default `correct.special = TRUE` reassigns some bins of pairs
  in which one sample lacks the bin's taxa to selection, by a test of
  the other sample's MPD; mieco does not (its results are those of
  `correct.special = FALSE`). Such a bin's \\\beta\\MPD is 0 in every
  draw, so it is never selection here.

- For a bin of six taxa or fewer, iCAMP takes its shuffles from the
  complete set of permutations (as permute's `shuffleSet()` does), which
  may leave out the observed arrangement; mieco draws them at random
  from all permutations. The null distributions of very small bins
  differ slightly.

- `groups` restricts the analysis to pairs within groups; iCAMP analyses
  every pair and summarizes within groups (`icamp.bins(treat =)`), and
  can also summarize between groups. Its bootstrap comparison of groups
  (`icamp.boot()`), `phylo.metric = "bMNTD"`, the within-bin taxonomic
  null model, other dissimilarities than Bray-Curtis and `omit.option`
  are not offered.

- iCAMP roots an unrooted tree itself; mieco warns, and
  [`root_midpoint()`](https://cmmr.github.io/mieco/reference/root_midpoint.md)
  roots it.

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

Ning, D., Yuan, M., Wu, L., Zhang, Y., Guo, X., Zhou, X., Yang, Y.,
Arkin, A. P., Firestone, M. K., & Zhou, J. (2020). A quantitative
framework reveals ecological drivers of grassland microbial community
assembly in response to warming. *Nature Communications*, 11, 4717.
[doi:10.1038/s41467-020-18560-z](https://doi.org/10.1038/s41467-020-18560-z)

Stegen, J. C., Lin, X., Fredrickson, J. K., Chen, X., Kennedy, D. W.,
Murray, C. J., Rockhold, M. L., & Konopka, A. (2013). Quantifying
community assembly processes and identifying features that impose them.
*ISME Journal*, 7(11), 2069-2079.
[doi:10.1038/ismej.2013.93](https://doi.org/10.1038/ismej.2013.93)

Stegen, J. C., Lin, X., Fredrickson, J. K., & Konopka, A. E. (2015).
Estimating and mapping ecological processes influencing microbial
community assembly. *Frontiers in Microbiology*, 6, 370.
[doi:10.3389/fmicb.2015.00370](https://doi.org/10.3389/fmicb.2015.00370)

Webb, C. O., Ackerly, D. D., McPeek, M. A., & Donoghue, M. J. (2002).
Phylogenies and community ecology. *Annual Review of Ecology and
Systematics*, 33, 475-505.
[doi:10.1146/annurev.ecolsys.33.010802.150448](https://doi.org/10.1146/annurev.ecolsys.33.010802.150448)

Kembel, S. W. (2009). Disentangling niche and neutral influences on
community assembly: assessing the performance of community phylogenetic
structure tests. *Ecology Letters*, 12(9), 949-960.
[doi:10.1111/j.1461-0248.2009.01354.x](https://doi.org/10.1111/j.1461-0248.2009.01354.x)

## See also

[`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md)
for the whole-community framework;
[`phylo_signal()`](https://cmmr.github.io/mieco/reference/phylo_signal.md);
[icamp_plots](https://cmmr.github.io/mieco/reference/icamp_plots.md).

Other Community assembly:
[`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md),
[`beta_nti()`](https://cmmr.github.io/mieco/reference/beta_nti.md),
[`raup_crick_bray()`](https://cmmr.github.io/mieco/reference/raup_crick_bray.md),
[`stochasticity_ratio()`](https://cmmr.github.io/mieco/reference/stochasticity_ratio.md)

## Examples

``` r
    res <- icamp(ex_counts, ex_tree, min_bin_size = 2, n_draws = 99)
    res
#> Community Assembly by Phylogenetic Bin (iCAMP)
#> 3 bins (max_distance 0.2, at least 2 taxa); confidence above 0.975; 99 draws
#> Relative importance of each process, the mean over pairs:
#> # A data.frame: 1 × 7
#>   group n_pairs homogeneous_selection heterogeneous_selection
#>   <chr>   <int>                 <dbl>                   <dbl>
#> 1 all         6                     0                       0
#> # … 3 more columns: homogenizing_dispersal <dbl>, dispersal_limitation <dbl>,
#> #   drift <dbl>
#> Pairs ($pairs): 6; also $bins, $contributions, $taxa
    res$bins
#>   group bin n_taxa abundance              process homogeneous_selection
#> 1   all   1      2 0.4073309 dispersal_limitation                     0
#> 2   all   2      2 0.4060432 dispersal_limitation                     0
#> 3   all   3      2 0.1866260 dispersal_limitation                     0
#>   heterogeneous_selection homogenizing_dispersal dispersal_limitation
#> 1                       0            0.000000000            0.8492400
#> 2                       0            0.000000000            0.5696291
#> 3                       0            0.003818594            0.9949514
#>         drift
#> 1 0.150759980
#> 2 0.430370892
#> 3 0.001230038
    plot(res)
#> Plotting with plot_bar(). Also available for this object: plot_heatmap().

```
