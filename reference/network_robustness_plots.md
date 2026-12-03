# Plots of Network Robustness and Vulnerability

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of an
[`assoc_network_robustness()`](https://cmmr.github.io/mieco/reference/assoc_network_robustness.md)
result draws
[`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
what survives as features are removed.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of an
[`assoc_network_vulnerability()`](https://cmmr.github.io/mieco/reference/assoc_network_vulnerability.md)
result draws
[`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
the most vulnerable features, when any feature has a vulnerability (a
network without edges has none, and no plot).

## Value

`x`, invisibly.

## Details

**Robustness**: each measure's mean over the draws against the fraction
of features removed, with a band of \\\pm 1\\ standard deviation (for
random removal). The subtitle gives the robustness index.

**Vulnerability**: the features' vulnerabilities, largest first, as a
dot chart. The subtitle gives the network's global efficiency.

Titles are the results' (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)).

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `which`: for robustness, which curves to draw, one or more of
  `'surviving'`, `'lcc_fraction'` and `'natural_connectivity'` (default
  all three, side by side).

- `n_features`: for vulnerability, how many of the most vulnerable
  features to draw. Default `30`.

- `...`: passed on to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html) or
  [`graphics::dotchart()`](https://rdrr.io/r/graphics/dotchart.html),
  such as `main` or `col`.

## See also

[`assoc_network_robustness()`](https://cmmr.github.io/mieco/reference/assoc_network_robustness.md),
[`assoc_network_vulnerability()`](https://cmmr.github.io/mieco/reference/assoc_network_vulnerability.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    set.seed(1)
    basis <- matrix(rnorm(60 * 20), 60, 20)
    basis[, 2:6] <- basis[, 2:6] + basis[, 1]
    counts <- matrix(rpois(1200, exp(basis + 4)), 60, 20,
                     dimnames = list(NULL, paste0('OTU', 1:20)))
    net <- assoc_network(sparcc(counts, n_draws = 10), threshold = 0.2)
    plot(assoc_network_robustness(net, counts, n_draws = 20))

    plot(assoc_network_vulnerability(net))

```
