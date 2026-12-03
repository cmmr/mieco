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
#>                           id phylo weighted int_only true_metric   div
#> 1                        ace FALSE     TRUE     TRUE          NA alpha
#> 2         weighted_beta_mntd  TRUE     TRUE    FALSE       FALSE  beta
#> 3          weighted_beta_mpd  TRUE     TRUE    FALSE       FALSE  beta
#> 4              weighted_mntd  TRUE     TRUE    FALSE          NA alpha
#> 5               weighted_mpd  TRUE     TRUE    FALSE          NA alpha
#> 6                  aitchison FALSE     TRUE    FALSE        TRUE  beta
#> 7                  alt_gower FALSE     TRUE    FALSE       FALSE  beta
#> 8                  beta_mntd  TRUE    FALSE    FALSE       FALSE  beta
#> 9                   beta_mpd  TRUE    FALSE    FALSE       FALSE  beta
#> 10                      bwpd  TRUE     TRUE    FALSE          NA alpha
#> 11                    berger FALSE     TRUE    FALSE          NA alpha
#> 12             bhattacharyya FALSE     TRUE    FALSE        TRUE  beta
#> 13         binomial_deviance FALSE     TRUE    FALSE       FALSE  beta
#> 14             bray_gradient FALSE     TRUE    FALSE       FALSE  beta
#> 15             bray_balanced FALSE     TRUE    FALSE       FALSE  beta
#> 16                      bray FALSE     TRUE    FALSE       FALSE  beta
#> 17                 brillouin FALSE     TRUE     TRUE          NA alpha
#> 18                  canberra FALSE     TRUE    FALSE        TRUE  beta
#> 19                       cao FALSE     TRUE    FALSE       FALSE  beta
#> 20                     chao1 FALSE     TRUE     TRUE          NA alpha
#> 21              chao_jaccard FALSE     TRUE     TRUE       FALSE  beta
#> 22                 chebyshev FALSE     TRUE    FALSE        TRUE  beta
#> 23            chisq_distance FALSE     TRUE    FALSE        TRUE  beta
#> 24                     chord FALSE     TRUE    FALSE        TRUE  beta
#> 25                     clark FALSE     TRUE    FALSE        TRUE  beta
#> 26                  sorensen FALSE    FALSE    FALSE       FALSE  beta
#> 27                divergence FALSE     TRUE    FALSE        TRUE  beta
#> 28                 euclidean FALSE     TRUE    FALSE        TRUE  beta
#> 29                     faith  TRUE    FALSE    FALSE          NA alpha
#> 30                    fisher FALSE     TRUE     TRUE          NA alpha
#> 31       generalized_unifrac  TRUE     TRUE    FALSE        TRUE  beta
#> 32                      gini FALSE     TRUE    FALSE          NA alpha
#> 33                   simpson FALSE     TRUE    FALSE          NA alpha
#> 34            goods_coverage FALSE     TRUE     TRUE          NA alpha
#> 35                     gower FALSE     TRUE    FALSE        TRUE  beta
#> 36                   hamming FALSE    FALSE    FALSE        TRUE  beta
#> 37                      heip FALSE     TRUE    FALSE          NA alpha
#> 38                 hellinger FALSE     TRUE    FALSE        TRUE  beta
#> 39                      hill FALSE     TRUE    FALSE          NA alpha
#> 40                      horn FALSE     TRUE    FALSE       FALSE  beta
#> 41               inv_simpson FALSE     TRUE    FALSE          NA alpha
#> 42                   jaccard FALSE    FALSE    FALSE        TRUE  beta
#> 43        jaccard_nestedness FALSE    FALSE    FALSE       FALSE  beta
#> 44          jaccard_turnover FALSE    FALSE    FALSE       FALSE  beta
#> 45                    jensen FALSE     TRUE    FALSE        TRUE  beta
#> 46                       jsd FALSE     TRUE    FALSE        TRUE  beta
#> 47                kulczynski FALSE     TRUE    FALSE       FALSE  beta
#> 48                lorentzian FALSE     TRUE    FALSE       FALSE  beta
#> 49      mahalanobis_distance FALSE     TRUE    FALSE        TRUE  beta
#> 50                 manhattan FALSE     TRUE    FALSE        TRUE  beta
#> 51                  margalef FALSE     TRUE     TRUE          NA alpha
#> 52                  matusita FALSE     TRUE    FALSE        TRUE  beta
#> 53                  mcintosh FALSE     TRUE     TRUE          NA alpha
#> 54         mcintosh_evenness FALSE     TRUE     TRUE          NA alpha
#> 55                      mntd  TRUE    FALSE    FALSE          NA alpha
#> 56                       mpd  TRUE    FALSE    FALSE          NA alpha
#> 57                 menhinick FALSE     TRUE     TRUE          NA alpha
#> 58                 minkowski FALSE     TRUE    FALSE        TRUE  beta
#> 59                  morisita FALSE     TRUE     TRUE       FALSE  beta
#> 60                    motyka FALSE     TRUE    FALSE       FALSE  beta
#> 61                 mountford FALSE    FALSE    FALSE       FALSE  beta
#> 62        normalized_unifrac  TRUE     TRUE    FALSE        TRUE  beta
#> 63                  observed FALSE    FALSE    FALSE          NA alpha
#> 64                    ochiai FALSE    FALSE    FALSE       FALSE  beta
#> 65            philr_distance  TRUE     TRUE    FALSE        TRUE  beta
#> 66             shannon_phylo  TRUE     TRUE    FALSE          NA alpha
#> 67                hill_phylo  TRUE     TRUE    FALSE          NA alpha
#> 68                    pielou FALSE     TRUE    FALSE          NA alpha
#> 69                psym_chisq FALSE     TRUE    FALSE       FALSE  beta
#> 70                raup_crick FALSE    FALSE    FALSE       FALSE  beta
#> 71          robust_aitchison FALSE     TRUE    FALSE       FALSE  beta
#> 72                     renyi FALSE     TRUE    FALSE          NA alpha
#> 73          soergel_gradient FALSE     TRUE    FALSE       FALSE  beta
#> 74          soergel_balanced FALSE     TRUE    FALSE       FALSE  beta
#> 75                   shannon FALSE     TRUE    FALSE          NA alpha
#> 76         sorensen_turnover FALSE    FALSE    FALSE       FALSE  beta
#> 77                 dominance FALSE     TRUE    FALSE          NA alpha
#> 78          simpson_evenness FALSE     TRUE    FALSE          NA alpha
#> 79                   soergel FALSE     TRUE    FALSE        TRUE  beta
#> 80       sorensen_nestedness FALSE    FALSE    FALSE       FALSE  beta
#> 81             squared_chisq FALSE     TRUE    FALSE       FALSE  beta
#> 82             squared_chord FALSE     TRUE    FALSE       FALSE  beta
#> 83         squared_euclidean FALSE     TRUE    FALSE       FALSE  beta
#> 84                   squares FALSE     TRUE     TRUE          NA alpha
#> 85                    strong FALSE     TRUE    FALSE          NA alpha
#> 86                    topsoe FALSE     TRUE    FALSE        TRUE  beta
#> 87                   tsallis FALSE     TRUE    FALSE          NA alpha
#> 88        unweighted_unifrac  TRUE    FALSE    FALSE        TRUE  beta
#> 89 variance_adjusted_unifrac  TRUE     TRUE    FALSE        TRUE  beta
#> 90               wave_hedges FALSE     TRUE    FALSE       FALSE  beta
#> 91          weighted_unifrac  TRUE     TRUE    FALSE        TRUE  beta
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
#>                   citation
#> 1                 chao1992
#> 2      webb2008 stegen2012
#> 3                 webb2008
#> 4                 webb2002
#> 5         webb2002 rao1982
#> 6            aitchison1986
#> 7            anderson2006b
#> 8      webb2008 stegen2012
#> 9                 webb2008
#> 10               mccoy2013
#> 11              berger1970
#> 12       bhattacharyya1943
#> 13            anderson2004
#> 14             baselga2013
#> 15             baselga2013
#> 16                bray1957
#> 17           brillouin1956
#> 18               lance1966
#> 19                 cao1997
#> 20                chao1984
#> 21                chao2005
#> 22            cantrell2000
#> 23            legendre2001
#> 24              orloci1967
#> 25               clark1952
#> 26   sorensen1948 dice1945
#> 27                 cha2007
#> 28            legendre2012
#> 29               faith1992
#> 30              fisher1943
#> 31                chen2012
#> 32 gini1912 wittebolle2009
#> 33             simpson1949
#> 34                good1953
#> 35               gower1971
#> 36             hamming1950
#> 37               heip1974a
#> 38                 rao1995
#> 39                hill1973
#> 40                horn1966
#> 41             simpson1949
#> 42             jaccard1912
#> 43            baselga2012a
#> 44            baselga2012a
#> 45              endres2003
#> 46                 lin1991
#> 47          kulczynski1927
#> 48                 cha2007
#> 49         mahalanobis1936
#> 50              krause1987
#> 51            margalef1958
#> 52            matusita1955
#> 53            mcintosh1967
#> 54               heip1974b
#> 55                webb2002
#> 56                webb2002
#> 57           menhinick1964
#> 58           minkowski1896
#> 59            morisita1959
#> 60              motyka1947
#> 61           mountford1962
#> 62            lozupone2007
#> 63                        
#> 64              ochiai1957
#> 65           silverman2017
#> 66               allen2009
#> 67                chao2010
#> 68              pielou1966
#> 69                 cha2007
#> 70      raup1979 chase2011
#> 71            martino2019a
#> 72               renyi1961
#> 73             baselga2013
#> 74             baselga2013
#> 75             shannon1948
#> 76             baselga2010
#> 77             simpson1949
#> 78               smith1996
#> 79                 cha2007
#> 80             baselga2010
#> 81                 cha2007
#> 82            legendre2012
#> 83            legendre2012
#> 84               alroy2018
#> 85              strong2002
#> 86              topsoe2000
#> 87             tsallis1988
#> 88            lozupone2005
#> 89               chang2011
#> 90                 cha2007
#> 91            lozupone2007
    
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
#> List of 9
#>  $ name       : chr "Observed Features"
#>  $ id         : chr "observed"
#>  $ phylo      : logi FALSE
#>  $ weighted   : logi FALSE
#>  $ int_only   : logi FALSE
#>  $ true_metric: logi NA
#>  $ div        : chr "alpha"
#>  $ func       :function (counts, margin = 1L, cpus = n_cpus())  
#>  $ params     : chr [1:3] "counts" "margin" "cpus"
```
