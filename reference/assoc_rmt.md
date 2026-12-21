# Random-Matrix-Theory Threshold

Chooses the cutoff of an association network from the data, as the
molecular ecological network approach (MENA; Zhou et al. 2010, Deng et
al. 2012) does with random matrix theory (RMT; Luo et al. 2007): the
associations are cut at each of a series of cutoffs, and the spacings
between the eigenvalues of what is left are compared with the two limits
of random matrix theory. While noise dominates, they follow the Gaussian
orthogonal ensemble (GOE); once only the network's structure is left, a
Poisson distribution. The cutoff is where they first follow the Poisson
distribution. `assoc_network(x, threshold = 'rmt')` builds the network
at that cutoff.

## Usage

``` r
assoc_rmt(
  x,
  thresholds = seq(0.3, 0.99, by = 0.01),
  unfold = "spline",
  alpha = 0.01,
  cpus = n_cpus()
)
```

## Arguments

- x:

  Associations between features, as
  [`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md)
  takes them: a result of
  [`assoc_pearson()`](https://cmmr.github.io/mieco/reference/assoc_spearman.md),
  [`assoc_spearman()`](https://cmmr.github.io/mieco/reference/assoc_spearman.md),
  [`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md) or
  another similarity of
  [`feature_assoc()`](https://cmmr.github.io/mieco/reference/feature_assoc.md),
  or a symmetric matrix of correlations with 1 on the diagonal. MENA
  uses Pearson correlations of log-transformed abundances:
  `assoc_pearson(counts, norm = 'log')`.

- thresholds:

  The cutoffs to try, in increasing order: numbers from 0 to 1. Default
  `seq(0.3, 0.99, by = 0.01)`, MENA's range and step.

- unfold:

  How the eigenvalues are unfolded (see **Details**): `'spline'` (the
  default), a cubic spline fitted to their cumulative count, or
  `'gaussian'`, a Gaussian kernel density.

- alpha:

  The level of the chi-square tests: the cutoff chosen is the first,
  once the spacings' fit to the GOE is rejected at this level, at which
  their fit to the Poisson distribution is not. Default `0.01`, MENA's
  (Deng et al. 2012; Luo et al. 2007 used 0.001).

- cpus:

  How many threads to use (one cutoff each). Results are the same for
  any number.

## Value

A data frame, a mieco result of kind `assoc_rmt` (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)), one row per
cutoff (in increasing order), with `threshold`, `n_nodes` (the features
with at least one association at or above it), `n_edges` (the pairs at
or above it), `n_outliers` (the eigenvalues left out as outliers, see
**Details**), the chi-square statistics and p-values of the spacings'
fit to the Poisson distribution (`chisq_poisson`, `p_poisson`) and to
the GOE (`chisq_goe`, `p_goe`), and their degrees of freedom `df`. The
tests (and `n_outliers`) are `NA` at a cutoff that leaves fewer than 11
features, or 11 eigenvalues once the outliers are left out (10
spacings).

Attributes: `threshold` (the cutoff chosen: the first at or above
`threshold_goe` at which `p_poisson >= alpha`, Luo et al.'s \\r_h\\;
`NA`, with a warning, when there is none), `threshold_goe` (the first
cutoff at which `p_goe < alpha`: where the spacings start to depart from
the GOE, Luo et al.'s \\r_l\\; the two bound the transition), `alpha`,
`unfold`, `method` (`"rmt"`), and `spacings` (the unfolded spacings at
the chosen cutoff, or with none at the cutoff with the largest
`p_poisson`) with `spacings_threshold` (that cutoff). Its title is "RMT
Threshold of" the title of `x`.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
p-values against the cutoff
([`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)),
or the spacings at the chosen cutoff with the two limits
([`plot_histogram()`](https://cmmr.github.io/mieco/reference/mieco_plots.md));
see
[assoc_rmt_plots](https://cmmr.github.io/mieco/reference/assoc_rmt_plots.md).

## Details

**The matrix.** As in MENA (Deng et al. 2012), the similarity of two
features is the absolute value \\\|r\_{ij}\|\\ of their association. At
cutoff \\t\\, the similarities below \\t\\ are set to 0, and the
features left without any (other than their own 1 on the diagonal) are
dropped: each would only add an eigenvalue of exactly 1. Missing
associations count as 0. The eigenvalues of the \\k \times k\\ matrix
that is left are computed densely.

**Outliers.** A matrix of similarities has a few large eigenvalues apart
from the rest (one for the matrix's mean, one for each large module),
which random matrix theory does not describe and which would distort the
unfolding. Eigenvalues beyond Tukey's fences (more than 1.5
interquartile ranges below the first quartile or above the third, the
quartiles of
[`stats::quantile()`](https://rdrr.io/r/stats/quantile.html)'s type 7)
are left out, as RMThreshold's `discard.outliers` leaves out the same
ones; the bulk of the spectrum is tested.

**Unfolding.** Random matrix theory describes the spacings of
eigenvalues whose average density is constant, so the eigenvalues
\\\lambda_1 \le \dots \le \lambda_k\\ left are first mapped through a
smooth estimate \\N\_{av}\\ of their cumulative count, \\e_i =
N\_{av}(\lambda_i)\\ (Deng et al. 2012, step f):

- `'spline'`: a cubic spline through \\(\lambda\_{(j)}, j)\\ at \\m =
  \max(4, \lceil k / 20 \rceil + 1)\\ ranks \\j\\ evenly spread from 1
  to \\k\\ (one point every 20 eigenvalues or so), monotone (Fritsch &
  Carlson 1980, as
  [`stats::splinefun()`](https://rdrr.io/r/stats/splinefun.html)'s
  `"monoH.FC"`). Eigenvalues equal at two of those ranks make one point,
  at their mean rank.

- `'gaussian'`: \\N\_{av}(\lambda) = \sum_j \Phi((\lambda - \lambda_j) /
  h)\\, the cumulative count of a Gaussian kernel density with bandwidth
  \\h\\ = [`stats::bw.nrd0()`](https://rdrr.io/r/stats/bandwidth.html)
  of the eigenvalues (as RMThreshold's default unfolding).

The spacings \\s_i = e\_{i+1} - e_i\\ are rescaled to a mean of 1.

**Tests.** The spacings are compared with the Poisson distribution,
\\P(s) = e^{-s}\\, and the Wigner surmise of the GOE, \\P(s) = \frac{\pi
s}{2} e^{-\pi s^2 / 4}\\, by Pearson's chi-square test (Deng et al.
2012, step h): the \\n\\ spacings fall in \\K\\ bins that each
distribution makes equally likely, with \\K = \max(2, \min(\lceil 2
n^{2/5} \rceil, \lfloor n / 5 \rfloor))\\ (Moore 1986's number of bins,
with at least 5 spacings expected in each), and \\K - 1\\ degrees of
freedom.

**The cutoff** is the end of the transition from the GOE to the Poisson
distribution (Luo et al. 2007): the first cutoff at which the Poisson
fit is not rejected, among those at or above the first at which the GOE
fit is. With few features both fits can pass at once (the tests have
little power), and a cutoff before the spacings depart from the GOE is
not taken. MENA (Deng et al. 2012) tests the Poisson fit only, raising
the cutoff from 0.3 in steps of 0.1 until it is not rejected, then
searching the last step in steps of 0.01; with data whose spacings start
as the GOE's and change once, the two choose the same cutoff. A matrix
of noise alone can have such a cutoff too, as sparse random graphs have
Poisson spacings: check the `n_nodes` of the cutoff chosen, and the
curve of the scan.

**Size.** Each cutoff takes \\O(k^3)\\ time for its \\k\\ features, and
cutoffs are split over `cpus` threads. With few samples, whose
correlations are large by chance, most features remain at most cutoffs:
with the default 70 cutoffs, 500 features take about 4 seconds on 4
threads and 1,000 about 30 (15 samples). With more samples fewer remain
and it is faster (1,000 features of 100 samples: 2 seconds).

**Differences from MENAP and RMThreshold.** MENAP's unfolding and the
binning of its chi-square test are not published; those above are this
function's own, tested to give the GOE's and the Poisson distribution's
spacings for matrices of either kind. RMThreshold (1.1) cuts the matrix
as given (signed), reports distances (log-likelihoods or
Kullback-Leibler divergences) to the two distributions rather than
tests, and leaves the choice of cutoff to the user. Given the same
matrix of absolute values, its eigenvalues are these (scaled to a
largest of 1), it leaves out the same outliers, and its Gaussian
unfolding gives these spacings to about \\10^{-3}\\ (it estimates the
density on a grid). Luo et al. (2007) cut the signed correlations, which
have other eigenvalues than their absolute values.

## References

Luo, F., Zhong, J., Yang, Y., Scheuermann, R. H., & Zhou, J. (2006).
Application of random matrix theory to biological networks. *Physics
Letters A*, 357, 420-423.
[doi:10.1016/j.physleta.2006.04.076](https://doi.org/10.1016/j.physleta.2006.04.076)

Luo, F., Yang, Y., Zhong, J., Gao, H., Khan, L., Thompson, D. K., &
Zhou, J. (2007). Constructing gene co-expression networks and predicting
functions of unknown genes by random matrix theory. *BMC
Bioinformatics*, 8, 299.
[doi:10.1186/1471-2105-8-299](https://doi.org/10.1186/1471-2105-8-299)

Zhou, J., Deng, Y., Luo, F., He, Z., Tu, Q., & Zhi, X. (2010).
Functional molecular ecological networks. *mBio*, 1(4), e00169-10.
[doi:10.1128/mBio.00169-10](https://doi.org/10.1128/mBio.00169-10)

Deng, Y., Jiang, Y.-H., Yang, Y., He, Z., Luo, F., & Zhou, J. (2012).
Molecular ecological network analyses. *BMC Bioinformatics*, 13, 113.

Fritsch, F. N., & Carlson, R. E. (1980). Monotone piecewise cubic
interpolation. *SIAM Journal on Numerical Analysis*, 17, 238-246.
[doi:10.1137/0717021](https://doi.org/10.1137/0717021)

Moore, D. S. (1986). Tests of chi-squared type. In R. B. D'Agostino & M.
A. Stephens (Eds.), *Goodness-of-Fit Techniques* (pp. 63-95). Marcel
Dekker.

## See also

[`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md),
[`assoc_network_random()`](https://cmmr.github.io/mieco/reference/assoc_network_random.md),
[`assoc_pearson()`](https://cmmr.github.io/mieco/reference/assoc_spearman.md).

## Examples

``` r
    # 60 samples of 60 taxa: four groups of 8 correlated taxa, and noise
    set.seed(1)
    basis <- matrix(rnorm(60 * 60), 60, 60)
    for (g in 0:3) {
      cols <- g * 8 + 1:8
      basis[, cols] <- basis[, cols] + 1.5 * rnorm(60)
    }
    counts <- matrix(
      rpois(3600, exp(basis + 3)), 60, 60,
      dimnames = list(NULL, paste0('OTU', 1:60)) )
    r <- assoc_pearson(counts, norm = 'log')
#> pseudocount = 0.5: half the smallest value above zero.

    rmt <- assoc_rmt(r)
    attr(rmt, 'threshold')
#> [1] 0.33
    plot(rmt)
#> Plotting with plot_curve(). Also available for this object: plot_histogram().

    plot_histogram(rmt)


    net <- assoc_network(r, threshold = 'rmt')
    net
#> Association Network of Pearson Correlation
#> 60 features, 285 edges (89% positive) with |r| >= 0.33
#> 1 components; the largest has 60 features
#> 5 clusters, modularity 0.569
#> Hubs (eigenvector): OTU35, OTU43, OTU49
#> Zi-Pi roles: 60 peripheral, 0 connector, 0 module hub, 0 network hub
```
