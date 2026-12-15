# Find and Browse Available Metrics

Programmatic access to the lists of available metrics, and their
associated functions.

## Usage

``` r
list_metrics(
  div = c(NA, "alpha", "beta"),
  val = c("data.frame", "list", "func", "id", "name", "div", "phylo", "weighted",
    "int_only", "true_metric"),
  nm = c(NA, "id", "name"),
  phylo = NULL,
  weighted = NULL,
  int_only = NULL,
  true_metric = NULL
)

match_metric(
  metric,
  div = NULL,
  phylo = NULL,
  weighted = NULL,
  int_only = NULL,
  true_metric = NULL
)
```

## Arguments

- div:

  Filter by diversity type. One of `"alpha"` or `"beta"`. Default: `NA`
  (no filtering).

- val:

  Sets the return value for this function call. See "Value" section
  below. Default: `"data.frame"`

- nm:

  What value to use for the names of the returned object. Default is
  `"id"` when `val` is `"list"` or `"func"`, otherwise the default is
  `NA` (no name).

- phylo:

  Filter by whether a phylogenetic tree is required. `TRUE` returns only
  phylogenetic metrics. `FALSE` returns only non-phylogenetic metrics.
  Default: `NULL` (no filtering).

- weighted:

  Filter by whether relative abundance is used. `TRUE` returns
  quantitative metrics. `FALSE` returns qualitative (presence/absence)
  metrics. Default: `NULL` (no filtering).

- int_only:

  Filter by whether integer counts are required. `TRUE` returns metrics
  requiring integers (e.g. richness estimators). `FALSE` returns metrics
  that accept proportions. Default: `NULL` (no filtering).

- true_metric:

  Filter by whether the metric satisfies the triangle inequality. `TRUE`
  returns proper distance metrics. `FALSE` returns dissimilarities.
  Default: `NULL` (no filtering).

- metric:

  The name of an alpha/beta diversity metric to search for. Supports
  partial matching. All non-alpha characters are ignored.

## Value

**`match_metric()`**

A `list` with the following elements.

- `name` : Metric name, e.g. `"Faith's Phylogenetic Diversity"`

- `id` : Metric ID - also the name of the function, e.g. `"faith"`

- `div` : Either `"alpha"` or `"beta"`.

- `phylo` : `TRUE` if metric requires a phylogenetic tree; `FALSE`
  otherwise.

- `weighted` : `TRUE` if metric takes relative abundance into account;
  `FALSE` if it only uses presence/absence.

- `int_only` : `TRUE` if metric requires integer counts; `FALSE`
  otherwise.

- `true_metric` : `TRUE` if metric is a true metric and satisfies the
  triangle inequality; `FALSE` if it is a non-metric dissimilarity; `NA`
  for alpha diversity metrics.

- `values` : The values the metric is defined for: `"counts"` (whole
  numbers), `"presence"` (it reads only which features are present),
  `"nonneg"` (abundances, none below 0, as its sums, ratios, square
  roots or logs need) or `"any"` (any real values: Euclidean, Manhattan,
  Chebyshev, Minkowski, Gower, Lorentzian, chord and Mahalanobis
  distances). A `"nonneg"` metric refuses a `norm` that gives negative
  values (`'clr'`, `'rclr'`, `'log'`; see
  [`list_norms()`](https://cmmr.github.io/mieco/reference/norms.md)),
  and a table with negative values: for log ratios, use Euclidean
  distance (the Aitchison distance, on CLR values), or
  `metric = "aitchison"` or `"robust_aitchison"`.

- `func` : The function for this metric, e.g.
  [`mieco::faith`](https://cmmr.github.io/mieco/reference/faith.md)

- `params` : Formal args for `func`, e.g.
  `c("counts", "norm", "tree", "cpus")`

**`list_metrics()`**

The returned object's type and values are controlled with the `val` and
`nm` arguments.

- `val = "data.frame"` : The data.frame from which the below options are
  sourced.

- `val = "list"` : A list of objects as returned by `match_metric()`
  (above).

- `val = "func"` : A list of functions.

- `val = "id"` : A character vector of metric IDs.

- `val = "name"` : A character vector of metric names.

- `val = "div"` : A character vector `"alpha"` and/or `"beta"`.

- `val = "phylo"` : A logical vector indicating which metrics require a
  tree.

- `val = "weighted"` : A logical vector indicating which metrics take
  relative abundance into account (as opposed to just presence/absence).

- `val = "int_only"` : A logical vector indicating which metrics require
  integer counts.

- `val = "true_metric"` : A logical vector indicating which metrics are
  true metrics and satisfy the triangle inequality, which work better
  for ordinations such as PCoA.

If `nm` is set, then the names of the vector or list will be the metric
ID (`nm="id"`) or name (`nm="name"`). When `val="data.frame"`, the names
will be applied to the
[`rownames()`](https://rdrr.io/r/base/colnames.html) property of the
`data.table`.

## Examples

``` r

    # A data.frame of all available metrics.
    list_metrics()
#>                                                   name
#> 1             Abundance-based Coverage Estimator (ACE)
#> 2  Abundance-Weighted Beta Mean Nearest Taxon Distance
#> 3       Abundance-Weighted Beta Mean Pairwise Distance
#> 4       Abundance-Weighted Mean Nearest Taxon Distance
#> 5            Abundance-Weighted Mean Pairwise Distance
#> 6                                   Aitchison Distance
#> 7                           Alternative Gower Distance
#> 8          Beta Mean Nearest Taxon Distance (betaMNTD)
#> 9                Beta Mean Pairwise Distance (betaMPD)
#> 10      Balance-Weighted Phylogenetic Diversity (BWPD)
#> 11                                 Berger-Parker Index
#> 12                              Bhattacharyya Distance
#> 13                     Binomial Deviance Dissimilarity
#> 14                      Bray-Curtis Abundance Gradient
#> 15                      Bray-Curtis Balanced Variation
#> 16                           Bray-Curtis Dissimilarity
#> 17                                     Brillouin Index
#> 18                                   Canberra Distance
#> 19                             Cao Dissimilarity (CYd)
#> 20                                               Chao1
#> 21                          Chao-Jaccard Dissimilarity
#> 22                                  Chebyshev Distance
#> 23                                 Chi-Square Distance
#> 24                                      Chord Distance
#> 25                         Clark's Divergence Distance
#> 26                         Dice-Sorensen Dissimilarity
#> 27                                          Divergence
#> 28                                  Euclidean Distance
#> 29                      Faith's Phylogenetic Diversity
#> 30                                      Fisher's Alpha
#> 31                      Generalized UniFrac (GUniFrac)
#> 32                                          Gini Index
#> 33                                  Gini-Simpson Index
#> 34                                     Good's Coverage
#> 35                                      Gower Distance
#> 36                                    Hamming Distance
#> 37                                     Heip's Evenness
#> 38                                  Hellinger Distance
#> 39                                         Hill Number
#> 40                         Horn-Morisita Dissimilarity
#> 41                               Inverse Simpson Index
#> 42                                    Jaccard Distance
#> 43                                  Jaccard Nestedness
#> 44                                    Jaccard Turnover
#> 45                             Jensen-Shannon Distance
#> 46                     Jensen-Shannon Divergence (JSD)
#> 47                            Kulczynski Dissimilarity
#> 48                                 Lorentzian Distance
#> 49                                Mahalanobis Distance
#> 50                                  Manhattan Distance
#> 51                           Margalef's Richness Index
#> 52                                   Matusita Distance
#> 53                                      McIntosh Index
#> 54                                 McIntosh's Evenness
#> 55                  Mean Nearest Taxon Distance (MNTD)
#> 56                        Mean Pairwise Distance (MPD)
#> 57                          Menhinick's Richness Index
#> 58                                  Minkowski Distance
#> 59                              Morisita Dissimilarity
#> 60                                Motyka Dissimilarity
#> 61                             Mountford Dissimilarity
#> 62                         Normalized Weighted UniFrac
#> 63                                   Observed Features
#> 64                         Otsuka-Ochiai Dissimilarity
#> 65                                      PhILR Distance
#> 66                        Phylogenetic Entropy (Allen)
#> 67                            Phylogenetic Hill Number
#> 68                                   Pielou's Evenness
#> 69        Probabilistic Symmetric Chi-Squared Distance
#> 70                            Raup-Crick Dissimilarity
#> 71                           Robust Aitchison Distance
#> 72                                       Renyi Entropy
#> 73                          Ruzicka Abundance Gradient
#> 74                          Ruzicka Balanced Variation
#> 75                             Shannon Diversity Index
#> 76           Simpson Dissimilarity (Sorensen Turnover)
#> 77                           Simpson's Dominance Index
#> 78                                  Simpson's Evenness
#> 79                                    Soergel Distance
#> 80                                 Sorensen Nestedness
#> 81                        Squared Chi-Squared Distance
#> 82                              Squared Chord Distance
#> 83                          Squared Euclidean Distance
#> 84                          Squares Richness Estimator
#> 85                            Strong's Dominance Index
#> 86                                     Topsoe Distance
#> 87                                     Tsallis Entropy
#> 88                                  Unweighted UniFrac
#> 89                  Variance-Adjusted Weighted UniFrac
#> 90                                Wave Hedges Distance
#> 91                                    Weighted UniFrac
#>                           id phylo weighted int_only true_metric   div   values
#> 1                        ace FALSE     TRUE     TRUE          NA alpha   counts
#> 2         weighted_beta_mntd  TRUE     TRUE    FALSE       FALSE  beta   nonneg
#> 3          weighted_beta_mpd  TRUE     TRUE    FALSE       FALSE  beta   nonneg
#> 4              weighted_mntd  TRUE     TRUE    FALSE          NA alpha   nonneg
#> 5               weighted_mpd  TRUE     TRUE    FALSE          NA alpha   nonneg
#> 6                  aitchison FALSE     TRUE    FALSE        TRUE  beta   nonneg
#> 7                  alt_gower FALSE     TRUE    FALSE       FALSE  beta      any
#> 8                  beta_mntd  TRUE    FALSE    FALSE       FALSE  beta presence
#> 9                   beta_mpd  TRUE    FALSE    FALSE       FALSE  beta presence
#> 10                      bwpd  TRUE     TRUE    FALSE          NA alpha   nonneg
#> 11                    berger FALSE     TRUE    FALSE          NA alpha   nonneg
#> 12             bhattacharyya FALSE     TRUE    FALSE        TRUE  beta   nonneg
#> 13         binomial_deviance FALSE     TRUE    FALSE       FALSE  beta   nonneg
#> 14             bray_gradient FALSE     TRUE    FALSE       FALSE  beta   nonneg
#> 15             bray_balanced FALSE     TRUE    FALSE       FALSE  beta   nonneg
#> 16                      bray FALSE     TRUE    FALSE       FALSE  beta   nonneg
#> 17                 brillouin FALSE     TRUE     TRUE          NA alpha   counts
#> 18                  canberra FALSE     TRUE    FALSE        TRUE  beta   nonneg
#> 19                       cao FALSE     TRUE    FALSE       FALSE  beta   nonneg
#> 20                     chao1 FALSE     TRUE     TRUE          NA alpha   counts
#> 21              chao_jaccard FALSE     TRUE     TRUE       FALSE  beta   counts
#> 22                 chebyshev FALSE     TRUE    FALSE        TRUE  beta      any
#> 23            chisq_distance FALSE     TRUE    FALSE        TRUE  beta   nonneg
#> 24                     chord FALSE     TRUE    FALSE        TRUE  beta      any
#> 25                     clark FALSE     TRUE    FALSE        TRUE  beta   nonneg
#> 26                  sorensen FALSE    FALSE    FALSE       FALSE  beta presence
#> 27                divergence FALSE     TRUE    FALSE        TRUE  beta   nonneg
#> 28                 euclidean FALSE     TRUE    FALSE        TRUE  beta      any
#> 29                     faith  TRUE    FALSE    FALSE          NA alpha presence
#> 30                    fisher FALSE     TRUE     TRUE          NA alpha   counts
#> 31       generalized_unifrac  TRUE     TRUE    FALSE        TRUE  beta   nonneg
#> 32                      gini FALSE     TRUE    FALSE          NA alpha   nonneg
#> 33                   simpson FALSE     TRUE    FALSE          NA alpha   nonneg
#> 34            goods_coverage FALSE     TRUE     TRUE          NA alpha   counts
#> 35                     gower FALSE     TRUE    FALSE        TRUE  beta      any
#> 36                   hamming FALSE    FALSE    FALSE        TRUE  beta presence
#> 37                      heip FALSE     TRUE    FALSE          NA alpha   nonneg
#> 38                 hellinger FALSE     TRUE    FALSE        TRUE  beta   nonneg
#> 39                      hill FALSE     TRUE    FALSE          NA alpha   nonneg
#> 40                      horn FALSE     TRUE    FALSE       FALSE  beta   nonneg
#> 41               inv_simpson FALSE     TRUE    FALSE          NA alpha   nonneg
#> 42                   jaccard FALSE    FALSE    FALSE        TRUE  beta presence
#> 43        jaccard_nestedness FALSE    FALSE    FALSE       FALSE  beta presence
#> 44          jaccard_turnover FALSE    FALSE    FALSE       FALSE  beta presence
#> 45                    jensen FALSE     TRUE    FALSE        TRUE  beta   nonneg
#> 46                       jsd FALSE     TRUE    FALSE        TRUE  beta   nonneg
#> 47                kulczynski FALSE     TRUE    FALSE       FALSE  beta   nonneg
#> 48                lorentzian FALSE     TRUE    FALSE       FALSE  beta      any
#> 49      mahalanobis_distance FALSE     TRUE    FALSE        TRUE  beta      any
#> 50                 manhattan FALSE     TRUE    FALSE        TRUE  beta      any
#> 51                  margalef FALSE     TRUE     TRUE          NA alpha   counts
#> 52                  matusita FALSE     TRUE    FALSE        TRUE  beta   nonneg
#> 53                  mcintosh FALSE     TRUE     TRUE          NA alpha   counts
#> 54         mcintosh_evenness FALSE     TRUE     TRUE          NA alpha   counts
#> 55                      mntd  TRUE    FALSE    FALSE          NA alpha presence
#> 56                       mpd  TRUE    FALSE    FALSE          NA alpha presence
#> 57                 menhinick FALSE     TRUE     TRUE          NA alpha   counts
#> 58                 minkowski FALSE     TRUE    FALSE        TRUE  beta      any
#> 59                  morisita FALSE     TRUE     TRUE       FALSE  beta   counts
#> 60                    motyka FALSE     TRUE    FALSE       FALSE  beta   nonneg
#> 61                 mountford FALSE    FALSE    FALSE       FALSE  beta presence
#> 62        normalized_unifrac  TRUE     TRUE    FALSE        TRUE  beta   nonneg
#> 63                  observed FALSE    FALSE    FALSE          NA alpha presence
#> 64                    ochiai FALSE    FALSE    FALSE       FALSE  beta presence
#> 65            philr_distance  TRUE     TRUE    FALSE        TRUE  beta   nonneg
#> 66             shannon_phylo  TRUE     TRUE    FALSE          NA alpha   nonneg
#> 67                hill_phylo  TRUE     TRUE    FALSE          NA alpha   nonneg
#> 68                    pielou FALSE     TRUE    FALSE          NA alpha   nonneg
#> 69                psym_chisq FALSE     TRUE    FALSE       FALSE  beta   nonneg
#> 70                raup_crick FALSE    FALSE    FALSE       FALSE  beta presence
#> 71          robust_aitchison FALSE     TRUE    FALSE       FALSE  beta   nonneg
#> 72                     renyi FALSE     TRUE    FALSE          NA alpha   nonneg
#> 73          soergel_gradient FALSE     TRUE    FALSE       FALSE  beta   nonneg
#> 74          soergel_balanced FALSE     TRUE    FALSE       FALSE  beta   nonneg
#> 75                   shannon FALSE     TRUE    FALSE          NA alpha   nonneg
#> 76         sorensen_turnover FALSE    FALSE    FALSE       FALSE  beta presence
#> 77                 dominance FALSE     TRUE    FALSE          NA alpha   nonneg
#> 78          simpson_evenness FALSE     TRUE    FALSE          NA alpha   nonneg
#> 79                   soergel FALSE     TRUE    FALSE        TRUE  beta   nonneg
#> 80       sorensen_nestedness FALSE    FALSE    FALSE       FALSE  beta presence
#> 81             squared_chisq FALSE     TRUE    FALSE       FALSE  beta   nonneg
#> 82             squared_chord FALSE     TRUE    FALSE       FALSE  beta   nonneg
#> 83         squared_euclidean FALSE     TRUE    FALSE       FALSE  beta      any
#> 84                   squares FALSE     TRUE     TRUE          NA alpha   counts
#> 85                    strong FALSE     TRUE    FALSE          NA alpha   nonneg
#> 86                    topsoe FALSE     TRUE    FALSE        TRUE  beta   nonneg
#> 87                   tsallis FALSE     TRUE    FALSE          NA alpha   nonneg
#> 88        unweighted_unifrac  TRUE    FALSE    FALSE        TRUE  beta presence
#> 89 variance_adjusted_unifrac  TRUE     TRUE    FALSE        TRUE  beta   nonneg
#> 90               wave_hedges FALSE     TRUE    FALSE       FALSE  beta   nonneg
#> 91          weighted_unifrac  TRUE     TRUE    FALSE        TRUE  beta   nonneg
#>          input continuous covariates blocked random  cost draws cpus
#> 1       counts      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 2  proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 3  proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 4  proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 5  proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 6  proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 7   abundances      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 8  proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 9  proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 10 proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 11 proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 12 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 13  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 14  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 15  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 16  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 17      counts      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 18  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 19  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 20      counts      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 21      counts      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 22  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 23  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 24 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 25  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 26 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 27 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 28  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 29 proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 30      counts      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 31 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 32 proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 33 proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 34      counts      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 35  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 36 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 37 proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 38 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 39 proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 40 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 41 proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 42 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 43 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 44 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 45 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 46 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 47  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 48  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 49  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 50  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 51      counts      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 52 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 53      counts      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 54      counts      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 55 proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 56 proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 57      counts      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 58  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 59      counts      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 60  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 61 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 62 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 63 proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 64 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 65  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 66 proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 67 proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 68 proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 69 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 70 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 71 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 72 proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 73  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 74  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 75 proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 76 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 77 proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 78 proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 79  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 80 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 81 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 82 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 83  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 84      counts      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 85 proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 86 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 87 proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 88 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 89  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 90  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#> 91 proportions      FALSE      FALSE   FALSE   none n^2 p FALSE TRUE
#>                   citation        tier
#> 1                 chao1992    standard
#> 2      webb2008 stegen2012  specialist
#> 3                 webb2008  specialist
#> 4                 webb2002  specialist
#> 5         webb2002 rao1982    standard
#> 6            aitchison1986 recommended
#> 7            anderson2006b  specialist
#> 8      webb2008 stegen2012  specialist
#> 9                 webb2008  specialist
#> 10               mccoy2013  specialist
#> 11              berger1970    standard
#> 12       bhattacharyya1943  specialist
#> 13            anderson2004  specialist
#> 14             baselga2013  specialist
#> 15             baselga2013  specialist
#> 16                bray1957 recommended
#> 17           brillouin1956  specialist
#> 18               lance1966    standard
#> 19                 cao1997  specialist
#> 20                chao1984    standard
#> 21                chao2005  specialist
#> 22            cantrell2000  specialist
#> 23            legendre2001    standard
#> 24              orloci1967    standard
#> 25               clark1952  specialist
#> 26   sorensen1948 dice1945    standard
#> 27                 cha2007  specialist
#> 28            legendre2012    standard
#> 29               faith1992 recommended
#> 30              fisher1943  specialist
#> 31                chen2012    standard
#> 32 gini1912 wittebolle2009  specialist
#> 33             simpson1949 recommended
#> 34                good1953    standard
#> 35               gower1971    standard
#> 36             hamming1950  specialist
#> 37               heip1974a  specialist
#> 38                 rao1995    standard
#> 39                hill1973 recommended
#> 40                horn1966    standard
#> 41             simpson1949    standard
#> 42             jaccard1912 recommended
#> 43            baselga2012a  specialist
#> 44            baselga2012a  specialist
#> 45              endres2003    standard
#> 46                 lin1991    standard
#> 47          kulczynski1927    standard
#> 48                 cha2007  specialist
#> 49         mahalanobis1936  specialist
#> 50              krause1987    standard
#> 51            margalef1958  specialist
#> 52            matusita1955  specialist
#> 53            mcintosh1967  specialist
#> 54               heip1974b  specialist
#> 55                webb2002    standard
#> 56                webb2002    standard
#> 57           menhinick1964  specialist
#> 58           minkowski1896  specialist
#> 59            morisita1959  specialist
#> 60              motyka1947  specialist
#> 61           mountford1962  specialist
#> 62            lozupone2007    standard
#> 63                         recommended
#> 64              ochiai1957    standard
#> 65           silverman2017  specialist
#> 66               allen2009  specialist
#> 67                chao2010    standard
#> 68              pielou1966    standard
#> 69                 cha2007  specialist
#> 70      raup1979 chase2011  specialist
#> 71            martino2019a    standard
#> 72               renyi1961  specialist
#> 73             baselga2013  specialist
#> 74             baselga2013  specialist
#> 75             shannon1948 recommended
#> 76             baselga2010  specialist
#> 77             simpson1949    standard
#> 78               smith1996    standard
#> 79                 cha2007    standard
#> 80             baselga2010  specialist
#> 81                 cha2007  specialist
#> 82            legendre2012  specialist
#> 83            legendre2012  specialist
#> 84               alroy2018  specialist
#> 85              strong2002  specialist
#> 86              topsoe2000  specialist
#> 87             tsallis1988  specialist
#> 88            lozupone2005 recommended
#> 89               chang2011  specialist
#> 90                 cha2007  specialist
#> 91            lozupone2007 recommended
#>                                                                                                                   use_when
#> 1                                              Estimate total richness from the rare features, as an alternative to Chao1.
#> 2                                                             Compute abundance-weighted beta MNTD, the input to beta NTI.
#> 3                                     Compare samples by abundance-weighted phylogenetic distances between their features.
#> 4                                  Measure abundance-weighted nearest-relative distances, for community assembly analyses.
#> 5                                          Measure phylogenetic diversity weighted by abundance (Rao's quadratic entropy).
#> 6                             Compare compositions by their log ratios, so that sequencing depth and closure don't matter.
#> 7                                                    Use Anderson's modified Gower distance on log-transformed abundances.
#> 8                                    Compare samples by nearest-relative phylogenetic distances, as in Stegen's framework.
#> 9                      Compare samples by the average phylogenetic distance between their features, for assembly analyses.
#> 10                                   Measure phylogenetic diversity weighted by how balanced each branch's abundances are.
#> 11                                                            Measure dominance as the share of the most abundant feature.
#> 12                                     Compare samples' profiles as probability distributions by Bhattacharyya's distance.
#> 13                                           Compare samples with a binomial deviance, suited to counts of unequal totals.
#> 14                                           Separate the part of Bray-Curtis due to one sample having more of everything.
#> 15                         Separate the part of Bray-Curtis due to features that rise in one sample and fall in the other.
#> 16                                Compare samples' compositions by abundance, the most common choice in microbial ecology.
#> 17                                   Measure diversity of a fully censused collection, where every individual was counted.
#> 18                                                     Compare samples giving rare features as much weight as common ones.
#> 19                                              Compare samples with Cao's index, designed for strongly uneven abundances.
#> 20          Estimate total richness including unseen features, when singletons are counted reliably (not after denoising).
#> 21                                        Compare samples by shared features, correcting for shared features not yet seen.
#> 22                                                          Measure the largest single-feature difference between samples.
#> 23                                                 Measure the chi-square distance that correspondence analysis preserves.
#> 24                                                                   Compare samples' profiles regardless of their totals.
#> 25                                                                 Compare samples with Clark's coefficient of divergence.
#> 26                                         Compare samples by shared features, counting shared ones twice (Dice-Sorensen).
#> 27                                                       Use the divergence distance of the information-theory literature.
#> 28                          Measure straight-line distances on a table already transformed (for example clr or Hellinger).
#> 29                               Measure richness as the total branch length of a phylogeny that a sample's features span.
#> 30                                      Estimate diversity with Fisher's log-series model, as in older ecological surveys.
#> 31                       Balance between unweighted and weighted UniFrac, giving moderately abundant lineages more weight.
#> 32                                             Measure inequality of abundances, with the Gini index known from economics.
#> 33 Measure diversity as the chance that two reads drawn at random belong to different features, weighting the common ones.
#> 34                                              Check how completely each sample was sequenced before comparing diversity.
#> 35                                                                Compare samples with each feature rescaled to its range.
#> 36                                                             Count the features present in one sample but not the other.
#> 37                                  Measure evenness by Heip's index, which stays sensitive when few features are present.
#> 38                             Compare compositions after a square-root transform, which damps the most abundant features.
#> 39         Compare samples on one scale of effective numbers, from richness (q = 0) to the dominant features only (q = 2).
#> 40                                   Compare compositions with the Morisita-Horn index, little affected by sampling depth.
#> 41                                            Express Simpson diversity as an effective number of equally common features.
#> 42                                                       Compare samples by which features they share, ignoring abundance.
#> 43                     Separate how much of the difference comes from one sample holding a subset of the other's features.
#> 44                              Separate how much of the difference between samples is replacement of features (turnover).
#> 45                                                    Use the square root of the Jensen-Shannon divergence, a true metric.
#> 46                                              Compare samples' relative abundance profiles as probability distributions.
#> 47                               Compare compositions with Kulczynski's quantitative index, which works well on gradients.
#> 48                                      Compare samples with the Lorentzian distance from the distance-measure literature.
#> 49                                Measure distances that account for correlated features, with more samples than features.
#> 50                                                                   Sum the absolute differences between samples' values.
#> 51                                     Compare richness corrected for sample size by a logarithm, as in classical ecology.
#> 52                                                      Compare profiles with Matusita's distance, related to Hellinger's.
#> 53                            Measure diversity by McIntosh's Euclidean index, for comparison with studies that report it.
#> 54                                       Measure evenness by McIntosh's index, for comparison with studies that report it.
#> 55                                      Measure how closely related each feature is to its nearest relative in the sample.
#> 56                                      Measure how distantly related a sample's features are, on average, on a phylogeny.
#> 57                                   Compare richness corrected for sample size by a square root, as in classical ecology.
#> 58                                       Use a Minkowski distance of a chosen power, generalising Manhattan and Euclidean.
#> 59                                                            Compare samples with Morisita's overlap index on raw counts.
#> 60                                                    Compare samples with Motyka's index, half the quantitative Sorensen.
#> 61                                  Compare presence and absence with Mountford's index, robust to differing sample sizes.
#> 62                                                                     Use weighted UniFrac scaled to lie between 0 and 1.
#> 63                                              Count how many features each sample has, the simplest measure of richness.
#> 64                                                      Compare samples by shared features with the Ochiai (cosine) index.
#> 65                                 Compare compositions in phylogenetic balances (PhILR), a tree-aware log-ratio distance.
#> 66                                              Measure phylogenetic entropy, Shannon's index over the branches of a tree.
#> 67                                       Compare phylogenetic diversity as effective numbers of lineages, across orders q.
#> 68                          Measure how evenly reads are spread over the observed features, apart from how many there are.
#> 69                                                   Compare samples with the probabilistic symmetric chi-square distance.
#> 70                                            Ask whether two samples share more or fewer features than chance would give.
#> 71                                      Compare compositions by log ratios of the non-zero values only, for sparse tables.
#> 72                              Report diversity as Renyi entropy of a chosen order, when a study needs the entropy scale.
#> 73                                                      Separate the abundance-gradient part of the Ruzicka dissimilarity.
#> 74                                                      Separate the balanced-variation part of the Ruzicka dissimilarity.
#> 75                             Measure diversity counting both how many features there are and how evenly they are spread.
#> 76                              Separate how much of the difference between samples is replacement of features (turnover).
#> 77                              Measure dominance as the chance that two reads drawn at random belong to the same feature.
#> 78                                                      Measure evenness as inverse Simpson diversity divided by richness.
#> 79                                                  Compare compositions with the Ruzicka index, the quantitative Jaccard.
#> 80                     Separate how much of the difference comes from one sample holding a subset of the other's features.
#> 81                                                                   Compare samples with the squared chi-square distance.
#> 82                                                                   Use the squared chord distance, common in palynology.
#> 83                                                                Use squared Euclidean distances, as some methods expect.
#> 84                 Estimate total richness with Alroy's squares estimator, which handles uneven samples better than Chao1.
#> 85                                     Measure dominance as the largest gap between the observed and an even distribution.
#> 86                                                                    Compare profiles with Topsoe's symmetric divergence.
#> 87                                           Report diversity as Tsallis entropy of a chosen order, when a study needs it.
#> 88                                            Compare samples by the phylogenetic branches they share, ignoring abundance.
#> 89                                                Use weighted UniFrac with each branch weighted by its sampling variance.
#> 90                                     Compare samples with the Wave Hedges distance from the distance-measure literature.
#> 91                                                         Compare samples by phylogenetic branches weighted by abundance.
    
    # All alpha diversity function names.
    list_metrics('alpha', val = 'id')
#>  [1] "ace"               "weighted_mntd"     "weighted_mpd"     
#>  [4] "bwpd"              "berger"            "brillouin"        
#>  [7] "chao1"             "faith"             "fisher"           
#> [10] "gini"              "simpson"           "goods_coverage"   
#> [13] "heip"              "hill"              "inv_simpson"      
#> [16] "margalef"          "mcintosh"          "mcintosh_evenness"
#> [19] "mntd"              "mpd"               "menhinick"        
#> [22] "observed"          "shannon_phylo"     "hill_phylo"       
#> [25] "pielou"            "renyi"             "shannon"          
#> [28] "dominance"         "simpson_evenness"  "squares"          
#> [31] "strong"            "tsallis"          
    
    # Try to find a metric named 'otus'.
    m <- match_metric('otus')
    
    # The result is a list that includes the function.
    str(m)
#> List of 10
#>  $ name       : chr "Observed Features"
#>  $ id         : chr "observed"
#>  $ phylo      : logi FALSE
#>  $ weighted   : logi FALSE
#>  $ int_only   : logi FALSE
#>  $ true_metric: logi NA
#>  $ div        : chr "alpha"
#>  $ values     : chr "presence"
#>  $ func       :function (counts, margin = 1L, cpus = n_cpus())  
#>  $ params     : chr [1:3] "counts" "margin" "cpus"
```
