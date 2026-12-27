# Network robustness

How well an association network withstands the loss of its features:
features are removed at random (or the most connected ones first), and
after each removal the share of features that survive, the share in the
largest connected component, and the natural connectivity are measured,
as Yuan et al. (2021) and the MENAP, iNAP and ggClusterNet pipelines do.

## Usage

``` r
assoc_network_robustness(
  net,
  counts = NULL,
  removal = "random",
  fractions = seq(0.05, 1, by = 0.05),
  n_draws = 100L,
  weighted = TRUE,
  margin = 1L,
  natural_connectivity = TRUE,
  seed = 0L,
  cpus = n_cpus()
)
```

## Arguments

- net:

  An association network from
  [`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md).

- counts:

  The count table the network was estimated from, with the features'
  names. Each feature's **mean relative abundance** (its share of each
  sample's total, averaged over the samples) weights its associations.
  Needed when `weighted = TRUE`.

- removal:

  Which features go first: `'random'` (the default), in random order; or
  targeted, in a fixed order: `'degree'` or `'betweenness'` (the highest
  centrality in `net$nodes` first, ties in the network's order), or
  `'keystone'` (the keystone features, those whose Zi-Pi `role` in
  `net$nodes` is not peripheral, by decreasing within-module degree;
  then the others by decreasing degree).

- fractions:

  The shares of the features removed: numbers from 0 to

  1.  Default `seq(0.05, 1, by = 0.05)`.

- n_draws:

  How many random orders. Default `100`, as Yuan et al. (2021). Ignored
  for targeted removal, which has one order.

- weighted:

  If `TRUE` (the default), a feature's associations are weighted by its
  partners' mean relative abundances (Yuan et al.'s
  `abundance.weighted = TRUE`); if `FALSE`, unweighted, and `counts`
  isn't needed.

- margin:

  If your samples are in the matrix's rows, set to `1L` (the default).
  If they are in columns, set to `2L`. Ignored when `counts` has a
  non-matrix class (phyloseq, rbiom, ...).

- natural_connectivity:

  Whether to compute the natural connectivity, the costly measure (see
  **Size**). Default `TRUE`; with `FALSE`, its columns are `NA`.

- seed:

  An integer seed for the random orders. Default `0L`.

- cpus:

  How many threads to use. Results are the same for any number.

## Value

A data frame, a mieco result of kind `network_robustness` (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)), one row per
value of `fractions` (in increasing order), with `fraction`,
`n_removed`, and the mean and standard deviation over the draws of each
measure: `surviving`, `surviving_sd`, `lcc_fraction`, `lcc_fraction_sd`,
`natural_connectivity` and `natural_connectivity_sd` (standard
deviations are `NA` for targeted removal).

Attributes: `method` (`"assoc_network_robustness"`), `removal`,
`weighted` and `n_draws` (1 for targeted removal); `robustness` (the
area under the surviving fraction's curve, see **Details**);
`robustness_half` (the surviving fraction with half the features
removed, Yuan et al.'s robustness, when `fractions` has 0.5); `draws` (a
matrix of each draw's surviving fraction: one row per fraction, one
column per draw). Its title is "Robustness of" the network's title.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the three
curves
([`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md);
see
[network_robustness_plots](https://cmmr.github.io/mieco/reference/network_robustness_plots.md)).

## Details

Only the features with at least one edge are taken as the network, as in
the networks of Yuan et al. (2021) and MENAP, which hold only linked
features. Of those \\N\\ nodes, \\k = \\ `round(f * N)` (R's rounding,
as the references') are removed for each fraction \\f\\.

- **Surviving fraction** (Montesinos-Navarro et al. 2017; Yuan et al.
  2021): after the removal, a remaining node \\i\\ goes extinct when
  \\\sum_j b_j r\_{ij} \le 0\\, the sum over the remaining nodes \\j\\
  linked to \\i\\, with \\r\_{ij}\\ the edge's association and \\b_j\\
  the mean relative abundance of \\j\\ (or 1 when `weighted = FALSE`).
  So a node goes extinct when it has lost all its edges, or when its
  negative associations outweigh its positive ones. Extinctions don't
  cascade. The surviving fraction is the number of remaining nodes that
  don't go extinct, over \\N\\.

- **Largest component fraction**: the size of the largest connected
  component of the remaining nodes, over \\N\\.

- **Natural connectivity** (Wu et al. 2010) of the remaining nodes:
  \\\ln(\frac{1}{M} \sum_i e^{\lambda_i})\\, where \\\lambda_i\\ are the
  \\M\\ eigenvalues of their binary adjacency matrix (as ggClusterNet's
  attack curves; unlike `natural_connectivity` in
  [`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md)'s
  `global`, it is neither weighted nor normalised). `NA` when no nodes
  remain.

**Random removal.** Each draw takes one random order of the \\N\\ nodes,
from its own random stream, and each fraction removes the first \\k\\
nodes of it. So one draw's curves are monotone, and results are the same
for any `cpus`.

**Robustness index**: the area under the mean surviving fraction against
the fraction removed, by the trapezoidal rule over \\\[0, 1\]\\: from no
node removed to all removed (both computed, whether or not they are in
`fractions`).

**Size.** Each draw takes \\O(F (N + E))\\ time for \\F\\ fractions and
\\E\\ edges, and draws are split over `cpus` threads. Natural
connectivity adds the eigenvalues of each remaining component, dense,
\\O(k^3)\\ for \\k\\ nodes, for every fraction and draw: with the
defaults, a network of 1,000 nodes and 5,000 edges takes about a minute
on 4 threads (a second without natural connectivity), and one of 300
nodes a few seconds.

**Differences from Yuan et al.'s scripts and ggClusterNet**
(`rand.remov.once()`, whose outputs were compared on given removals):

- They draw each fraction's removals independently, rather than as the
  beginnings of one order per draw; each fraction's mean is the same in
  expectation.

- Given the whole matrix of associations, they count features without
  edges among the \\N\\ nodes, where they are always extinct; here they
  are left out.

- Targeted removal follows `net$nodes` (degrees and betweenness are not
  recomputed as nodes are removed).

## References

Montesinos-Navarro, A., Hiraldo, F., Tella, J. L., & Blanco, G. (2017).
Network structure embracing mutualism–antagonism continuums increases
community robustness. *Nature Ecology & Evolution*, 1, 1661–1669.

Wu, J., Barahona, M., Tan, Y.-J., & Deng, H.-Z. (2010). Natural
connectivity of complex networks. *Chinese Physics Letters*, 27, 078902.

Yuan, M. M., Guo, X., Wu, L., Zhang, Y., Xiao, N., Ning, D., et al.
(2021). Climate warming enhances microbial network complexity and
stability. *Nature Climate Change*, 11, 343–348.

## See also

[`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md),
[`assoc_network_vulnerability()`](https://cmmr.github.io/mieco/reference/assoc_network_vulnerability.md).

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers.

## Examples

``` r
    set.seed(1)
    basis <- matrix(rnorm(60 * 20), 60, 20)
    basis[, 2:6]   <- basis[, 2:6]   + basis[, 1]
    basis[, 12:15] <- basis[, 12:15] - basis[, 11]
    counts <- matrix(
      rpois(1200, exp(basis + 4)), 60, 20,
      dimnames = list(NULL, paste0('OTU', 1:20)) )
    net <- assoc_network(sparcc(counts, n_draws = 10), threshold = 0.2)

    rob <- assoc_network_robustness(net, counts, n_draws = 20)
    rob
#> # A data.frame: 20 × 8
#> # Robustness of Association Network of SparCC Correlation
#> # Random removal (20 draws); robustness index 0.339, surviving at half removed 0.276
#>    fraction n_removed surviving surviving_sd lcc_fraction lcc_fraction_sd
#>       <dbl>     <int>     <dbl>        <dbl>        <dbl>           <dbl>
#>  1     0.05         1    0.776        0.0336       0.853           0.0216
#>  2     0.1          2    0.726        0.0404       0.808           0.0258
#>  3     0.15         3    0.666        0.0622       0.766           0.0318
#>  4     0.2          4    0.613        0.0461       0.711           0.0526
#>  5     0.25         5    0.558        0.0551       0.647           0.0594
#>  6     0.3          6    0.497        0.0603       0.587           0.0689
#>  7     0.35         7    0.445        0.0773       0.545           0.0645
#>  8     0.4          8    0.387        0.0824       0.468           0.105
#>  9     0.45         9    0.332        0.0838       0.368           0.104
#> 10     0.5         10    0.276        0.0799       0.321           0.0979
#> 11     0.55        10    0.276        0.0799       0.321           0.0979
#> 12     0.6         11    0.229        0.0806       0.274           0.0775
#> 13     0.65        12    0.174        0.0784       0.232           0.0732
#> 14     0.7         13    0.145        0.078        0.187           0.0603
#> 15     0.75        14    0.108        0.0693       0.145           0.0479
#> 16     0.8         15    0.0842       0.0551       0.124           0.0309
#> 17     0.85        16    0.0553       0.0578       0.0974          0.0353
#> 18     0.9         17    0.0105       0.0324       0.0632          0.0216
#> 19     0.95        18    0            0            0.0526          0
#> 20     1           19    0            0            0               0
#> # … 2 more columns: natural_connectivity <dbl>, natural_connectivity_sd <dbl>
#> # Attributes: method, removal, weighted, n_draws, robustness, robustness_half,
#> #   draws
    plot(rob)

```
