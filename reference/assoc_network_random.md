# Network Properties Against Random Networks

Compares an association network's modularity, clustering and path length
with those of random networks of the same size: networks rewired with
every feature's number of edges kept (Maslov & Sneppen 2002), as the
MENA pipeline does (Deng et al. 2012), or Erdős-Rényi networks with the
same numbers of features and edges. Each property is reported as
observed against the random networks' mean and standard deviation, with
a z-score, as papers report them ("modularity 0.75 against 0.41 ± 0.01
in random networks"), with the small-world coefficient \\\sigma\\
(Humphries & Gurney 2008).

## Usage

``` r
assoc_network_random(
  net,
  n_random = 100L,
  model = "rewire",
  n_swaps = 10L,
  connected = FALSE,
  seed = 0L,
  cpus = n_cpus()
)
```

## Arguments

- net:

  An association network from
  [`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md).

- n_random:

  How many random networks. Default `100`, as MENA.

- model:

  How the random networks are made: `'rewire'` (the default), by
  swapping the ends of pairs of edges, which keeps every feature's
  degree (NetworkX's `random_reference()`); or `'gnm'`, Erdős-Rényi
  networks with the same numbers of features and edges (NetworkX's
  `gnm_random_graph()`, igraph's `sample_gnm()`).

- n_swaps:

  For `'rewire'`: how many times each edge is rewired, on average
  (NetworkX's `niter`). Default `10`.

- connected:

  For `'rewire'`: if `TRUE`, a swap that would cut the network apart is
  undone, so the random networks have the observed network's components
  or fewer (NetworkX's `connectivity`). Default `FALSE`. Slower: each
  swap is checked by a search.

- seed:

  An integer seed for the random networks. Default `0L`.

- cpus:

  How many threads to use (one random network each). Results are the
  same for any number.

## Value

A data frame, a mieco result of kind `network_random` (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)), one row per
property: `property`, `observed` (of the network, unweighted),
`random_mean` and `random_sd` (over the random networks), `z`
(\\(observed - mean) / sd\\) and `p_value`. The properties:

- `modularity`: Newman's modularity of the clusters found by the greedy
  algorithm of
  [`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md)
  (`clusters = 'greedy'`), with every edge weighing 1.

- `clustering_coefficient`: the mean of the nodes' local clustering
  coefficients (the share of a node's pairs of neighbours that are
  neighbours), over the nodes with two neighbours or more.

- `transitivity`: three times the triangles over the connected triples
  (the global clustering coefficient).

- `average_path_length`: the mean number of edges on the shortest path
  between two features, over the pairs joined by a path.

Attributes: `method` (`"assoc_network_random"`), `model`, `n_random`,
`n_swaps` and `connected` (for `'rewire'`), `n_nodes` and `n_edges` (of
the network compared), `sigma` (the small-world coefficient, see
**Details**), and `random` (a matrix of each random network's
properties: one row per network, one column per property). Its title is
"Random Networks of" the network's title.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
random networks' values with the observed ones
([`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md);
see
[network_random_plots](https://cmmr.github.io/mieco/reference/network_random_plots.md)).

## Details

**The network compared** is the network's features with at least one
edge, as in MENA's networks, and its edges, unweighted: each edge counts
1, whatever its association. So `observed` can differ from the weighted
`clustering_coefficient`, `average_path_length` and `modularity` of
`net$global`, which use the edges' weights and lengths (and count every
feature).

**Rewiring** (NetworkX's `random_reference()`): each of `n_swaps`
\\\times\\ the number of edges iterations draws two edges \\(a, b)\\ and
\\(c, d)\\ at random (each edge as one of its two ends, so every end
equally likely) and replaces them with \\(a, d)\\ and \\(c, b)\\, unless
the four nodes are not all different or either new edge already exists;
it gives up after \\\lfloor 2m / (n - 1) \rfloor\\ such tries (for \\n\\
features and \\m\\ edges), as NetworkX does, or after 100 times as many
draws (a network in which no swap is possible, such as a star, would
otherwise draw for ever). Needs 4 features and 2 edges or more.
**Erdős-Rényi** (`gnm_random_graph()`): pairs of features drawn
uniformly until \\m\\ distinct ones are edges.

**Tests.** `p_value` is two-sided: the share of the random networks,
with the observed one, whose value is at least as far from the random
mean as the observed value, \\(b + 1) / (n\_{random} + 1)\\. `z` is `NA`
when the random values don't vary (as when no swap is possible).

**Small-world coefficient** (Humphries & Gurney 2008, as NetworkX's
[`sigma()`](https://rdrr.io/r/stats/sigma.html)): \\\sigma = (C / C_r) /
(L / L_r)\\, with \\C\\ the transitivity, \\L\\ the average path length,
and \\C_r\\, \\L_r\\ their means over the random networks. A network
with \\\sigma \> 1\\ is commonly called small-world. `NA` when \\C_r\\
is 0.

**Random streams.** Random network \\b\\ is drawn from its own random
stream, so results are the same for any `cpus`; they differ from
NetworkX's and igraph's, whose random numbers differ, but have the same
distribution (tested over 1,000 networks).

**Size.** Each random network takes about \\O(n (n + m))\\ time for its
paths and \\O(n m)\\ for its clusters, and they are split over `cpus`
threads: 100 random networks of 500 features and 2,000 edges take about
3 seconds on 4 threads, and of 1,000 features and 4,000 edges about 9.
`connected = TRUE` adds a search per swap: about 5 times as long.

**Differences from NetworkX** (3.7): `random_reference()` draws its
second edge end from a list of neighbours in the order edges were added;
here, from the edge ends directly (the same distribution). Its
iterations have no cap on draws.
[`sigma()`](https://rdrr.io/r/stats/sigma.html) raises an error for a
network that is not connected; here the path length is over the pairs
joined by a path.

## References

Maslov, S., & Sneppen, K. (2002). Specificity and stability in topology
of protein networks. *Science*, 296, 910-913.
[doi:10.1126/science.1065103](https://doi.org/10.1126/science.1065103)

Erdős, P., & Rényi, A. (1959). On random graphs I. *Publicationes
Mathematicae Debrecen*, 6, 290-297.

Humphries, M. D., & Gurney, K. (2008). Network 'small-world-ness': a
quantitative method for determining canonical network equivalence. *PLoS
ONE*, 3(4), e0002002.
[doi:10.1371/journal.pone.0002002](https://doi.org/10.1371/journal.pone.0002002)

Hagberg, A. A., Schult, D. A., & Swart, P. J. (2008). Exploring network
structure, dynamics, and function using NetworkX. In *Proceedings of the
7th Python in Science Conference (SciPy 2008)* (pp. 11-15).

Newman, M. E. J. (2006). Modularity and community structure in networks.
*PNAS*, 103, 8577–8582.

Clauset, A., Newman, M. E. J., & Moore, C. (2004). Finding community
structure in very large networks. *Physical Review E*, 70, 066111.

Deng, Y., Jiang, Y.-H., Yang, Y., He, Z., Luo, F., & Zhou, J. (2012).
Molecular ecological network analyses. *BMC Bioinformatics*, 13, 113.

## See also

[`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md),
[`assoc_rmt()`](https://cmmr.github.io/mieco/reference/assoc_rmt.md),
[`assoc_network_robustness()`](https://cmmr.github.io/mieco/reference/assoc_network_robustness.md).

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers.

## Examples

``` r
    set.seed(1)
    basis <- matrix(rnorm(60 * 30), 60, 30)
    for (g in 0:2) basis[, g * 8 + 1:8] <- basis[, g * 8 + 1:8] + rnorm(60)
    counts <- matrix(
      rpois(1800, exp(basis + 3)), 60, 30,
      dimnames = list(NULL, paste0('OTU', 1:30)) )
    net <- assoc_network(assoc_pearson(counts, norm = 'log'), threshold = 0.4)
#> pseudocount = 0.5: half the smallest value above zero.

    rn <- assoc_network_random(net, n_random = 50)
    rn
#> # A data.frame: 4 × 6
#> # Random Networks of Association Network of Pearson Correlation
#> # 23 features, 51 edges against 50 rewired networks (10 swaps per edge); small-world sigma 3.39
#>   property               observed random_mean random_sd     z p_value
#>   <chr>                     <dbl>       <dbl>     <dbl> <dbl>   <dbl>
#> 1 modularity                0.591       0.288    0.0242 12.5   0.0196
#> 2 clustering_coefficient    0.627       0.208    0.0488  8.59  0.0196
#> 3 transitivity              0.726       0.204    0.0392 13.3   0.0196
#> 4 average_path_length       2.3         2.18     0.0454  2.51  0.0392
#> # Attributes: method, model, n_random, n_swaps, connected, n_nodes, n_edges,
#> #   sigma, random
    attr(rn, 'sigma')
#> [1] 3.389409
    plot(rn)


    # Erdos-Renyi networks with as many features and edges.
    assoc_network_random(net, n_random = 50, model = 'gnm')
#> # A data.frame: 4 × 6
#> # Random Networks of Association Network of Pearson Correlation
#> # 23 features, 51 edges against 50 Erdos-Renyi networks; small-world sigma 3.51
#>   property               observed random_mean random_sd     z p_value
#>   <chr>                     <dbl>       <dbl>     <dbl> <dbl>   <dbl>
#> 1 modularity                0.591       0.296    0.0259 11.4   0.0196
#> 2 clustering_coefficient    0.627       0.197    0.0558  7.71  0.0196
#> 3 transitivity              0.726       0.194    0.0419 12.7   0.0196
#> 4 average_path_length       2.3         2.15     0.0591  2.43  0.0392
#> # Attributes: method, model, n_random, n_nodes, n_edges, sigma, random
```
