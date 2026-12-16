# Case study: salt composition and lake bacterioplankton

This article repeats the community analyses of a published study of
bacterioplankton along salinity and ionic gradients with mieco, step by
step, and checks every number it can against the paper and against the
packages the authors used.

**The paper.** Szabó A, Székely AJ, Boros E, Márton Z, Csitári B,
Barteneva N, Anda D, Dobosy P, Eiler A, Bertilsson S, Felföldi T (2025).
A matter of salt: Global assessment of the effect of salt ionic
composition as a driver of aquatic bacterial diversity. *Limnology and
Oceanography Letters* 11: e70088.
[doi:10.1002/lol2.70088](https://doi.org/10.1002/lol2.70088). Open
access under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

**The data.** The authors’ GitHub repository
[attiszabo/MatterOfSalt](https://github.com/attiszabo/MatterOfSalt),
under the MIT licence, holds the OTU table, the sample metadata and the
R scripts behind every figure. This article downloads two files from it,
pinned to commit
[`d53b466`](https://github.com/attiszabo/MatterOfSalt/tree/d53b46648f191dc1abd308e41afc7d10a68be8a1):
the V4 OTU table (`V4_otutable99.shared`, mothur’s text format, 17.5 MB)
and the metadata (`V4_meta.csv`). The raw reads are in the NCBI SRA
(accessions in the paper’s Table S1).

**The study.** The authors pooled 16S rRNA gene (V4 region) amplicon
data from 375 surface water samples of 130 inland lakes on four
continents, from freshwater to hypersaline (up to 248 g/L). Saline lakes
were classed by their dominant anions as *soda* (carbonate first),
*soda-saline* (carbonate above 25 equivalent percent, but not first) or
*saline* (chloride or sulfate dominant). All reads were clustered into
99% OTUs with mothur and rarefied to the same depth. The question is
whether the kind of salt matters to the community, not only how much
salt there is.

**What is reproduced here.**

| Paper’s analysis | Reported in | mieco |
|:---|:---|:---|
| NMDS of Bray-Curtis distances (`metaMDS()`) | Fig. 2 | [`bray()`](https://cmmr.github.io/mieco/reference/bray.md), [`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md) |
| Salinity contours over the NMDS (`ordisurf()`) | Fig. 2A | [`ord_surface()`](https://cmmr.github.io/mieco/reference/ord_surface.md) |
| Environmental vectors fitted to the NMDS ([`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md)) | Fig. 2B | [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md) |
| Three-way PERMANOVA of ionic type, region and salinity (`adonis2()`) | Fig. 3A | `permanova(by = 'terms')` |
| Distance decay and Mantel test against great-circle distance | Fig. S8 | [`bray()`](https://cmmr.github.io/mieco/reference/bray.md), [`geo_dist()`](https://cmmr.github.io/mieco/reference/geo_dist.md), [`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md) |
| Collinearity check (`vif.cca()`) | Results, Fig. S4 | [`rda()`](https://cmmr.github.io/mieco/reference/rda.md), [`vif()`](https://cmmr.github.io/mieco/reference/vif.md) |
| Spatial eigenvectors (`adespatial::dbmem()`) and forward selection | Text S2 | [`dbmem()`](https://cmmr.github.io/mieco/reference/dbmem.md), [`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md) |
| Variance partitioning of Hellinger-transformed counts ([`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md)) | Fig. 3B | `varpart(norm = 'hellinger')`, [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md) |
| Indicator OTUs (`indicspecies::multipatt(func = 'r.g')`) | Fig. 4 | `indicator_species(index = 'r_g')` |

The reference values in the tables below come from
[`reference.r`](https://cmmr.github.io/mieco/articles/case_aquatic_saline_lakes/reference.r),
which runs the same analyses on the same files with vegan 2.7.8,
adespatial 0.3.30, indicspecies 1.8.0 and geosphere 1.6.8 on R 4.3.3,
following the authors’ scripts. Its output is saved in
[`reference_output.txt`](https://cmmr.github.io/mieco/articles/case_aquatic_saline_lakes/reference_output.txt).
This article itself uses only base R and mieco.

## Download the data

``` r

library(mieco)

repo <- paste0('https://raw.githubusercontent.com/attiszabo/MatterOfSalt/',
               'd53b46648f191dc1abd308e41afc7d10a68be8a1/data/')
files <- c(otu = tempfile(fileext = '.shared'), meta = tempfile(fileext = '.csv'))
download.file(paste0(repo, 'V4_otutable99.shared'), files[['otu']],  mode = 'wb', quiet = TRUE)
download.file(paste0(repo, 'V4_meta.csv'),          files[['meta']], mode = 'wb', quiet = TRUE)

# The same files as reference.r used:
md5 <- c(otu = '7a9d54506a25418b52eca0c593e1e0c2', meta = 'eccc5f7aef2331ac7ed2a5c28bea47af')
stopifnot(tools::md5sum(files) == md5[names(files)])
```

A mothur `.shared` file is a tab-separated table with one row per
sample: the clustering label, the sample name, the number of OTUs, then
one column per OTU. The metadata file is Latin-1 encoded (one lake name
has an umlaut) and marks missing values with `?`. Reading it with
`encoding = 'latin1'` rather than `fileEncoding = 'latin1'` keeps every
row even where R runs in a non-UTF-8 locale (with `fileEncoding`, R in
the C locale silently stops reading at that row).

``` r

shared <- read.table(files[['otu']], header = TRUE, sep = '\t', row.names = 2,
                     check.names = FALSE)
counts <- as.matrix(shared[, -(1:2)])          # drop `label` and `numOtus`
meta   <- read.csv(files[['meta']], na.strings = '?', row.names = 1,
                   encoding = 'latin1')
dim(counts)
#> [1]   375 23097
dim(meta)
#> [1] 375  23

# The two files list the samples in different orders.
identical(rownames(counts), rownames(meta))
#> [1] FALSE
stopifnot(setequal(rownames(counts), rownames(meta)))
counts <- counts[rownames(meta), ]

# Every sample was rarefied to the same depth.
unique(rowSums(counts))
#> [1] 2557

# Some OTUs lost all their reads to rarefaction.
sum(colSums(counts) == 0)
#> [1] 1428
counts <- filter_features(counts)   # present in at least one sample
ncol(counts)
#> [1] 21669
```

The OTUs with no reads change nothing below, but the Wisconsin
standardization used for the NMDS divides by each OTU’s maximum, which
is zero for them, so they are dropped here (and in `reference.r`).

The order of the samples matters. mieco matches metadata rows to samples
by name, but vegan’s `adonis2()`,
[`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md) and
[`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md) match
nothing: they pair rows by position. The authors’ scripts pass the OTU
table and the metadata to these functions in their file orders, which
differ for 211 of the 375 samples. The published PERMANOVA R² values and
Mantel r are reproduced below only when the rows are aligned, so the
authors must have run their analysis on aligned files; `reference.r`
aligns them before calling vegan.

## The samples

``` r

table(meta$type)
#> 
#>  freshwater      saline        soda soda-saline 
#>          37          64         246          28
table(meta$Continent)
#> 
#>  Africa America    Asia  Europe 
#>       4      25      84     262
length(unique(meta$SiteID))   # lakes
#> [1] 131
length(unique(meta$Region))   # geographic regions
#> [1] 10
```

|  | Paper | Data |
|:---|---:|---:|
| Samples | 375 | 375 |
| Lakes (sites) | 130 | 131 |
| Geographic regions | 10 | 10 |
| Freshwater / saline / soda / soda-saline | 35 / 66 / 246 / 28 | 37 / 64 / 246 / 28 |
| Africa / Asia / Europe / America | 4 / 84 / 262 / 25 | 4 / 84 / 262 / 25 |

The sample and continent counts match. The repository’s metadata has two
more freshwater and two fewer saline samples than the paper’s text, and
131 distinct site names rather than 130. The paper does not say which
samples it counted differently; the analyses below use the metadata as
published. One region appears under two spellings (`North_Kazakhstan`
and `North_Kazahstan`); it is left as it is, because the authors’
PERMANOVA used the column as it is, and correcting it changes the
published R² values.

## NMDS of the communities (Fig. 2)

The authors called `vegan::metaMDS(otu_table)` with its defaults. Those
include an automatic transformation: because the largest count exceeds
50, metaMDS takes square roots, and because the largest root still
exceeds 9, it then applies the Wisconsin double standardization (each
OTU divided by its maximum, then each sample by its total). Bray-Curtis
distances of that table are ordinated in two dimensions. Here the same
transformation is written in base R and passed to
[`bray()`](https://cmmr.github.io/mieco/reference/bray.md) and
[`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md). metaMDS
tries 20 random starts;
[`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md) is given 20
random starts as well, after its start from the PCoA solution.

``` r

wisconsin <- sqrt(counts)
wisconsin <- sweep(wisconsin, 2, apply(wisconsin, 2, max), '/')
wisconsin <- wisconsin / rowSums(wisconsin)

bc_w <- bray(wisconsin)
ord  <- nmds(bc_w, n_starts = 20, seed = 1)
attr(ord, 'stress')
#> [1] 0.1932186
attr(ord, 'converged')
#> [1] TRUE
```

| quantity                       | published | vegan_2.7.8 | mieco  |
|:-------------------------------|:----------|:------------|:-------|
| NMDS stress (Kruskal stress-1) | 0.19      | 0.1942      | 0.1932 |

NMDS starts from random configurations, so the stress is only compared
loosely: both programs land at 0.19, as the paper reports. vegan’s
metaMDS did not find the same minimum twice in its 20 tries (“not
converged”), which is common with this many samples; mieco’s best start
was its PCoA start.

The paper’s figure also rotates the NMDS so that salinity increases
along the first axis (`MDSrotate()`), and draws salinity contours fitted
by a GAM (`ordisurf()`; below, after the vectors). mieco has no
rotation. A rotation does not change any distance on the plot or any fit
below, so the plot here is drawn unrotated.

### Fitted environmental vectors (Fig. 2B)

[`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md) fits each
variable as the direction in which it increases fastest, with the
squared correlation r² and a permutation p-value. The authors fitted
columns 2 to 17 of the metadata (salinity, pH, the seven ions as
equivalent percentages, depth, sampling depth, temperature, dissolved
oxygen, chlorophyll a, TOC and DOC) with 1000 permutations and
`na.rm = TRUE`.

``` r

env_vars <- meta[, 2:17]
fit <- envfit(ord, env_vars, permutations = 1000, seed = 1)
#> Warning: 317 samples with a missing value (NA) in `data` columns 'Salinity',
#> 'pH', 'Na', 'K', 'Ca', and 11 more were left out: '01Boddi18', '02S',
#> '02Soser18', '03KolonK18', '04KolonT18', and 312 more. 58 samples remain.
```

The warning matters: with `na.rm = TRUE`, both vegan and mieco drop a
sample that lacks *any* of the 16 variables, and TOC and DOC are missing
for most samples. The published vectors therefore rest on 58 of the 375
samples. On those 58, the sampling depth is the same for every sample,
so its r² is 0; vegan reports p = 1 for it, mieco reports no p-value
(`NA`).

| variable      |     Fig. 2B | r2_vegan | p_vegan | r2_mieco | p_mieco |
|:--------------|------------:|---------:|--------:|---------:|--------:|
| Salinity      | significant |    0.381 |   0.001 |    0.384 |   0.001 |
| pH            | significant |    0.509 |   0.001 |    0.514 |   0.001 |
| Na            | significant |    0.454 |   0.001 |    0.454 |   0.001 |
| K             | significant |    0.170 |   0.007 |    0.166 |   0.009 |
| Ca            | significant |    0.167 |   0.005 |    0.164 |   0.006 |
| Mg            | significant |    0.318 |   0.002 |    0.318 |   0.001 |
| Cl            | significant |    0.178 |   0.002 |    0.182 |   0.006 |
| SO4           | significant |    0.248 |   0.001 |    0.243 |   0.001 |
| HCO3_CO3      | significant |    0.416 |   0.001 |    0.415 |   0.001 |
| Depth         | significant |    0.248 |   0.002 |    0.247 |   0.001 |
| SamplingDepth |             |    0.000 |   1.000 |    0.000 |      NA |
| Temperature   | significant |    0.187 |   0.005 |    0.186 |   0.003 |
| DO            |             |    0.035 |   0.358 |    0.036 |   0.364 |
| Chl.a         |             |    0.009 |   0.813 |    0.009 |   0.815 |
| TOC           |             |    0.286 |   0.001 |    0.268 |   0.001 |
| DOC           | significant |    0.142 |   0.011 |    0.129 |   0.015 |

The two NMDS solutions differ a little, so their r² values differ in the
second or third decimal, and the p-values differ by the permutations
drawn. Both programs call the same twelve variables significant at p \<
0.05 as the figure shows, plus TOC, and neither calls dissolved oxygen
or chlorophyll a significant.

To compare
[`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md) itself,
without the randomness of NMDS, fit the same variables to the first two
axes of a PCoA of the same distances, which is deterministic:

``` r

pc <- pcoa(bc_w, n_axes = 2)
fit_pc <- envfit(pc, env_vars, seed = 1)
#> Warning: 317 samples with a missing value (NA) in `data` columns 'Salinity',
#> 'pH', 'Na', 'K', 'Ca', and 11 more were left out: '01Boddi18', '02S',
#> '02Soser18', '03KolonK18', '04KolonT18', and 312 more. 58 samples remain.

# vegan 2.7.8: envfit(cmdscale(vegdist(wisconsin(sqrt(otu))), k = 2), na.rm = TRUE)
ref_fit_pc <- c(Salinity = 0.2349948189, pH = 0.2822583218, Na = 0.4293108953,
  K = 0.2453890165, Ca = 0.0751423817, Mg = 0.3605831701, Cl = 0.1730958019,
  SO4 = 0.3866926841, HCO3_CO3 = 0.4760013790, Depth = 0.2572696606,
  SamplingDepth = 0, Temperature = 0.3430848916, DO = 0.0218605234,
  Chl.a = 0.0540405563, TOC = 0.1391738213, DOC = 0.0329090209)
max(abs(fit_pc$r2 - ref_fit_pc))
#> [1] 4.806466e-11
```

The r² values agree with vegan to the 10 digits printed.

``` r

type_col <- c(freshwater = '#7CAE00', saline = '#00BFC4', soda = '#F8766D',
              'soda-saline' = '#C77CFF')
plot(ord, 'type', meta, col = type_col)
plot(fit, add = TRUE, p_max = 0.05)
```

![](case_aquatic_saline_lakes_files/figure-html/nmds-plot-1.png)

### Salinity contours (Fig. 2A)

The authors fitted salinity over the rotated NMDS with
`ordisurf(otu_mds_rot ~ V4_meta$Salinity)` and vegan’s defaults: a thin
plate regression spline of both axes
(`mgcv::gam(y ~ s(x1, x2, k = 10))`, by REML, with `select = TRUE`), and
drew its contours.
[`ord_surface()`](https://cmmr.github.io/mieco/reference/ord_surface.md)
fits the same model by the same call to mgcv (which must be installed;
it comes with R). The 8 samples without a salinity value are left out,
with a warning.

``` r

sal_surf <- ord_surface(ord, 'Salinity', meta)
#> Warning: 8 samples with a missing value (NA) in `data` column 'Salinity' were
#> left out: 'Kn', 'SS15', 'SS16', 'SS17', 'US15', and 3 more. 367 samples remain.
sal_surf
#> # A data.frame: 1 × 11
#> # Surface of Salinity on Non-metric Multidimensional Scaling of Bray-Curtis Dissimilarity
#>          variable     n   edf ref_df     F chisq p_value adj_r_squared
#>          <chr>    <int> <dbl>  <dbl> <dbl> <dbl>   <dbl>         <dbl>
#> Salinity Salinity   367  7.96      9  54.1    NA       0         0.571
#> # … 3 more columns: dev_explained <dbl>, score <dbl>, scale <dbl>
#> # Attributes: grid, fitted, coords, axes, gam, family, method, n_knots, bs,
#> #   isotropic, select, fx, formula, n_grid, hull
```

``` r

plot(ord, 'type', meta, col = type_col)
plot(sal_surf, add = TRUE, col = 'grey40')
```

![](case_aquatic_saline_lakes_files/figure-html/surface-plot-1.png)

| quantity                     | vegan_2.7.8 | mieco  |
|:-----------------------------|:------------|:-------|
| effective degrees of freedom | 7.959       | 7.957  |
| F                            | 54.631      | 54.090 |
| deviance explained           | 0.583       | 0.580  |

The two NMDS solutions differ (see above), so the surfaces differ a
little: both use about 8 degrees of freedom and explain 58% of the
deviance in salinity, with p \< 1e-16, and their contours rise in the
same direction, from the freshwater lakes to the saline and soda lakes.
vegan’s fit is the same, to 3 digits, with and without the authors’
rotation (the thin plate penalty does not depend on the direction;
mgcv’s reduced basis nearly so).

As for [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md), a
deterministic comparison uses the first two axes of the PCoA of the same
distances, given to `vegan::ordisurf()` as
[`cmdscale()`](https://rdrr.io/r/stats/cmdscale.html)’s coordinates
(whose axes may point the other way, which leaves a thin plate surface
the same):

``` r

sal_pc <- ord_surface(pc, 'Salinity', meta)
#> Warning: 8 samples with a missing value (NA) in `data` column 'Salinity' were
#> left out: 'Kn', 'SS15', 'SS16', 'SS17', 'US15', and 3 more. 367 samples remain.
sal_fitted <- attr(sal_pc, 'fitted')[, 'Salinity']

# vegan 2.7.8: ordisurf(cmdscale(vegdist(wisconsin(sqrt(otu))), k = 2), Salinity)
ref_surf_pc <- c(n = 367, edf = 6.6214624002, F = 25.8916668712,
  adj_r_squared = 0.3890058040, dev_explained = 0.4000595611,
  score = 1697.6768562664, scale = 578.6600465593,
  fitted_min = -7.6929724153, fitted_max = 55.1866035188)
mieco_surf_pc <- c(n = sal_pc$n, edf = sal_pc$edf, F = sal_pc$F,
  adj_r_squared = sal_pc$adj_r_squared, dev_explained = sal_pc$dev_explained,
  score = sal_pc$score, scale = sal_pc$scale,
  fitted_min = min(sal_fitted, na.rm = TRUE), fitted_max = max(sal_fitted, na.rm = TRUE))
max(abs(mieco_surf_pc / ref_surf_pc - 1))
#> [1] 6.632683e-11
```

Every number agrees with vegan’s to the 10 digits printed.

## PERMANOVA of ionic type, region and salinity (Fig. 3A)

The authors tested Bray-Curtis distances of the rarefied counts against
ionic composition type, geographic region and salinity, with all their
interactions, using `adonis2()` with sequential (type I) sums of
squares, the default of vegan 2.6-4. Samples without a salinity value
(8) are left out.

Their script names the region variable `Site`, but the metadata has no
column of that name. The column `Region` (the ten geographic regions of
the paper’s Table 1) reproduces the published R² values to the three
digits shown, so it is used here.

``` r

meta_sal <- meta[!is.na(meta$Salinity), ]
bc_sal   <- bray(counts[rownames(meta_sal), ])
pm <- permanova(bc_sal, ~ type * Region * Salinity, data = meta_sal,
                by = 'terms', seed = 1)
pm
#> Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity
#> 
#> F = 3.475, p = 0.001, z = 79.68
#> Permutations: 999 (free)
#> 
#> Model R2 = 0.293. Terms added sequentially (first to last):
#> 
#>                       Df SumOfSqs     R2     F Pr(>F)    
#> type                   3     9.18 0.0576 8.876  0.001 ***
#> Region                 9    17.34 0.1088 5.593  0.001 ***
#> Salinity               1     1.97 0.0124 5.717  0.001 ***
#> type:Region            9     5.30 0.0333 1.709  0.001 ***
#> type:Salinity          3     3.27 0.0205 3.168  0.001 ***
#> Region:Salinity        8     4.36 0.0274 1.582  0.001 ***
#> type:Region:Salinity   6     5.27 0.0331 2.549  0.001 ***
#> Residual             327   112.67 0.7070                 
#> Total                366   159.37 1.0000                 
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

| term                 | R2_published | R2_vegan | R2_mieco | F_vegan | F_mieco | p_mieco |
|:---------------------|-------------:|---------:|---------:|--------:|--------:|--------:|
| type                 |        0.058 | 0.057574 | 0.057574 |  8.8764 |  8.8764 |   0.001 |
| Region               |        0.109 | 0.108825 | 0.108825 |  5.5926 |  5.5926 |   0.001 |
| Salinity             |        0.012 | 0.012360 | 0.012360 |  5.7169 |  5.7169 |   0.001 |
| type:Region          |        0.033 | 0.033264 | 0.033264 |  1.7095 |  1.7095 |   0.001 |
| type:Salinity        |        0.021 | 0.020549 | 0.020549 |  3.1681 |  3.1681 |   0.001 |
| Region:Salinity      |        0.027 | 0.027359 | 0.027359 |  1.5818 |  1.5818 |   0.001 |
| type:Region:Salinity |        0.033 | 0.033070 | 0.033070 |  2.5492 |  2.5492 |   0.001 |
| Residual             |        0.707 | 0.706998 | 0.706998 |      NA |      NA |      NA |

``` r

max(abs(pm_tab$R2_mieco - pm_tab$R2_vegan))
#> [1] 4.058986e-11
max(abs(pm_tab$F_mieco - pm_tab$F_vegan), na.rm = TRUE)
#> [1] 4.940581e-11
```

Every R², sum of squares and F statistic agrees with vegan to about
1e-12, and all match the published values. Region explains the most
(10.9%), ionic type 5.8% and salinity, entered after both, 1.2%. All
p-values are 0.001 with 999 permutations, in both programs, as in the
paper (p \< 0.01).

## Distance decay (Fig. S8)

The authors related Bray-Curtis similarity to the great-circle distance
between sampling sites, computed with the Haversine formula of the
geosphere package, and tested the relation with a Mantel test. mieco’s
[`geo_dist()`](https://cmmr.github.io/mieco/reference/geo_dist.md) gives
the same distances, in km, from the longitude and latitude columns
(longitude first). Its default radius is the Earth’s mean radius,
6,371.0088 km; geosphere’s default is the equatorial radius, 6,378,137
m, given here so that the slope below matches the authors’ (the Mantel r
doesn’t depend on the radius).

``` r

geo_km <- geo_dist(c('Long', 'Lat'), data = meta, radius = 6378.137)
bc     <- bray(counts)
mt     <- mantel(bc, geo_km, seed = 1)
mt
#> Mantel test (Pearson) of Bray-Curtis Dissimilarity and Haversine Distance
#> 
#> r = 0.3294, p = 0.001, z = 15.84
#> Permutations: 999 (free)
#> 
#> Correlation: Pearson's product-moment correlation
#> Alternative: greater (r is more positive than by chance)
#> Samples: 375
```

| quantity                      | published | vegan_2.7.8 | mieco     |
|:------------------------------|:----------|:------------|:----------|
| Mantel r (Pearson)            | 0.33      | 0.329360    | 0.329360  |
| Mantel p                      | \< 0.01   | 0.001       | 0.001     |
| Slope, similarity per 1000 km |           | -0.009042   | -0.009042 |

``` r

mt$statistic - ref_mantel_r
#>            r 
#> -1.62399e-11
```

The Mantel r agrees with vegan to 10 digits and with the paper’s 0.33.
The correlation is weak: similarity falls by less than 0.01 per 1000 km,
and many pairs of samples thousands of kilometres apart are more alike
than repeated samples of the same lake.

``` r

plot(dist, sim, pch = 16, cex = 0.3, col = '#00000022',
     xlab = 'Distance (1000 km)', ylab = 'Bray-Curtis similarity',
     main = 'Distance decay, all samples')
abline(lm(sim ~ dist), col = 'blue', lwd = 2)
```

![](case_aquatic_saline_lakes_files/figure-html/decay-plot-1.png)

## Collinearity (Fig. S4)

Before partitioning the variance, the authors checked the explanatory
variables for collinearity with vegan’s `vif.cca()`. The variance
inflation factor of a variable is 1 / (1 - R²) of its regression on the
others, which is the diagonal of the inverse of their correlation
matrix. mieco’s [`vif()`](https://cmmr.github.io/mieco/reference/vif.md)
gives them for the constraints of a fitted RDA, CCA or db-RDA; they
depend only on the constraints, not on the community table, so any of
the three will do. Here the constraints are every measured variable, in
the 115 samples that have them all:

``` r

drop <- c('type', 'Continent', 'Region', 'SiteID', 'Lat', 'Long',
          'SamplingDepth', 'TOC', 'X16S_Region_Amplified')
env_data <- na.omit(meta[, setdiff(names(meta), drop)])
nrow(env_data)
#> [1] 115
vif_all <- vif(rda(counts[rownames(env_data), ], ~ ., data = env_data))
vif_all
#> Variance Inflation Factors of Redundancy Analysis
#> 
#>    Salinity          pH          Na           K          Ca          Mg 
#>       2.226       3.592  326787.091    1401.440   36530.688  235638.581 
#>          Cl         SO4    HCO3_CO3       Depth Temperature          DO 
#>   83035.515  141384.748  219436.377       1.739       1.580       1.416 
#>       Chl.a         DOC 
#>       1.449       1.238 
#> 
#> # Above 10: Na, K, Ca, Mg, Cl, SO4, HCO3_CO3.
```

    #> [1] 3.726552e-11

As the paper reports for these 115 samples, the environmental variables
are not collinear (all VIF below 4), while the ion percentages are
extremely collinear with one another, because the cation and anion
percentages each sum to 100. mieco’s values agree with `vif.cca()` to a
relative difference of 4^{-11}; the largest VIFs come from a nearly
singular matrix, so their last digits depend on rounding.

## Variance partitioning (Fig. 3B)

The partitioning asks how much of the community variation is explained
by three sets of variables, alone and together: the *environment*
(salinity, pH and sampling depth, the three measured in nearly every
sample), the *ionic composition* (ion equivalent percentages) and
*space* (spatial eigenvectors of the sampling sites). The response is
the Hellinger-transformed OTU table, so each fraction is an adjusted R²
from redundancy analysis (RDA).

### The explanatory sets

The authors kept the samples with all three environmental variables and
all seven ions (332 samples), dropped Mg and SO4 because of their VIFs,
transformed each variable toward normality and standardized it:

``` r

env   <- meta[, c('Salinity', 'pH', 'SamplingDepth')]
ionic <- meta[, c('Na', 'K', 'Ca', 'Mg', 'Cl', 'SO4', 'HCO3_CO3')]
keep  <- complete.cases(env) & complete.cases(ionic)
sum(keep)
#> [1] 332
env   <- env[keep, ]
ionic <- ionic[keep, ]

vif_env <- vif(rda(counts[keep, ], ~ ., data = env))
vif_env
#> Variance Inflation Factors of Redundancy Analysis
#> 
#>      Salinity            pH SamplingDepth 
#>         1.073         1.071         1.107
vif_ion7 <- vif(rda(counts[keep, ], ~ ., data = ionic))
vif_ion7
#> Variance Inflation Factors of Redundancy Analysis
#> 
#>       Na        K       Ca       Mg       Cl      SO4 HCO3_CO3 
#>  1690.83    17.88   217.40  1029.77   817.91   891.16  1698.33 
#> 
#> # Above 10: Na, K, Ca, Mg, Cl, SO4, HCO3_CO3.
ionic <- ionic[, c('Na', 'K', 'Ca', 'Cl', 'HCO3_CO3')]
vif_ion5 <- vif(rda(counts[keep, ], ~ ., data = ionic))
vif_ion5
#> Variance Inflation Factors of Redundancy Analysis
#> 
#>       Na        K       Ca       Cl HCO3_CO3 
#>    2.399    1.511    1.750    2.661    3.178

z <- function (x) (x - mean(x)) / sd(x)
env <- data.frame(
  Salinity      = z(log(env$Salinity + 1)),
  pH            = z(log(env$pH + 1)),
  SamplingDepth = z(1 / env$SamplingDepth),
  row.names     = rownames(env))
ionic <- data.frame(
  Na        = z(log(max(ionic$Na + 1) - ionic$Na + 1)),
  K         = z(log(ionic$K + 1)),
  Ca        = z(log(ionic$Ca + 1)),
  Cl        = z(sqrt(ionic$Cl)),
  HCO3_CO3  = z(log(ionic$HCO3_CO3 + 1)),
  row.names = rownames(ionic))
```

These VIFs (1.07 to 1.11 for the environment; 1691 for Na and 1698 for
carbonate among seven ions, 3.18 at most among five) are the same as
`vif.cca()` gives in `reference.r` (checked at the end).

For space, the authors computed distance-based Moran’s eigenvector maps
(dbMEM) from the longitudes and latitudes, treated as plane coordinates
(in degrees), and kept the MEMs with positive spatial autocorrelation,
the default of `adespatial::dbmem()` and of mieco’s
[`dbmem()`](https://cmmr.github.io/mieco/reference/dbmem.md):

``` r

geo <- meta[keep, c('Long', 'Lat')]
mem <- dbmem(geo)
ncol(mem)
#> [1] 3
attr(mem, 'threshold')
#> [1] 136.0405
attr(mem, 'values')
#>        MEM1        MEM2        MEM3 
#> 0.136033452 0.022160772 0.001400645
```

``` r

# adespatial 0.3.30 dbmem(geo, silent = TRUE): give.thresh() and the eigenvalues
ref_threshold <- 136.0405202328
ref_values    <- c(0.1360334520, 0.0221607721, 0.0014006453)
c(threshold = attr(mem, 'threshold') - ref_threshold,
  values = max(abs(attr(mem, 'values') - ref_values)))
#>     threshold        values 
#> -4.581580e-11  4.688656e-11
```

The truncation distance (the longest edge of the minimum spanning tree,
136 degrees here, because the samples lie on four continents) and the
three positive eigenvalues agree with adespatial to 10 digits. With so
few MEMs, the spatial set describes only the broadest, continent-scale
structure.

### Forward selection

The authors ran `ordistep()` on each set before partitioning, but then
partitioned with every variable of each set. mieco’s
[`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md)
follows vegan’s `ordiR2step()` (selection by adjusted R² with the double
stopping rule of Blanchet et al. 2008) rather than `ordistep()`
(selection by p-value alone, forward and backward), so it is compared
here with `ordiR2step()`.

``` r

sel_env <- forward_select(counts[keep, ], ~ Salinity + pH + SamplingDepth,
                          data = env, norm = 'hellinger', seed = 1)
sel_env
#> Forward selection by RDA (hellinger): 332 samples
#> Permutations: 999 (free)
#> Global model: 3 df, adj. R-squared 0.0936, F = 12.39, p = 0.001
#> 
#>        variable df r_squared r_squared_cum adj_r_squared adj_r_squared_cum
#> 1      Salinity  1    0.0472        0.0472        0.0443            0.0443
#> 2            pH  1    0.0301        0.0773        0.0274            0.0717
#> 3 SamplingDepth  1    0.0245        0.1018        0.0219            0.0936
#>        F p_value
#> 1 16.350   0.001
#> 2 10.740   0.001
#> 3  8.951   0.001
#> 
#> Stopped: no candidates left.
#> Selected: ~Salinity + pH + SamplingDepth
sel_ion <- forward_select(counts[keep, ], ~ Na + K + Ca + Cl + HCO3_CO3,
                          data = ionic, norm = 'hellinger', seed = 1)
sel_ion
#> Forward selection by RDA (hellinger): 332 samples
#> Permutations: 999 (free)
#> Global model: 5 df, adj. R-squared 0.1027, F = 8.575, p = 0.001
#> 
#>   variable df r_squared r_squared_cum adj_r_squared adj_r_squared_cum      F
#> 1       Na  1    0.0565        0.0565        0.0537            0.0537 19.770
#> 2 HCO3_CO3  1    0.0249        0.0814        0.0221            0.0758  8.900
#> 3       Cl  1    0.0171        0.0984        0.0144            0.0902  6.206
#> 4        K  1    0.0111        0.1095        0.0084            0.0986  4.066
#> 5       Ca  1    0.0067        0.1162        0.0041            0.1027  2.480
#>   p_value
#> 1   0.001
#> 2   0.001
#> 3   0.001
#> 4   0.001
#> 5   0.001
#> 
#> Stopped: no candidates left.
#> Selected: ~Na + HCO3_CO3 + Cl + K + Ca
```

| step | ordiR2step | forward_select | adj_R2_vegan | adj_R2_mieco | F_vegan | F_mieco | p_mieco |
|---:|:---|:---|---:|---:|---:|---:|---:|
| 1 | Salinity | Salinity | 0.044309 | 0.044309 | 16.3463 | 16.3463 | 0.001 |
| 2 | pH | pH | 0.071700 | 0.071700 | 10.7371 | 10.7371 | 0.001 |
| 3 | SamplingDepth | SamplingDepth | 0.093604 | 0.093604 | 8.9505 | 8.9505 | 0.001 |
| 1 | Na | Na | 0.053669 | 0.053669 | 19.7721 | 19.7721 | 0.001 |
| 2 | HCO3_CO3 | HCO3_CO3 | 0.075795 | 0.075795 | 8.9003 | 8.9003 | 0.001 |
| 3 | Cl | Cl | 0.090192 | 0.090192 | 6.2063 | 6.2063 | 0.001 |
| 4 | K | K | 0.098618 | 0.098618 | 4.0658 | 4.0658 | 0.001 |
| 5 | Ca | Ca | 0.102678 | 0.102678 | 2.4798 | 2.4798 | 0.001 |

Both programs add the variables in the same order, with the same
adjusted R² and F to the digits vegan prints, and keep every variable of
both sets (all p = 0.001). So selection removes nothing, and
partitioning with all the variables, as the authors did, is consistent
with it.

### The partition

``` r

vp <- varpart(counts[keep, ], env = env, ions = ionic, space = mem,
              norm = 'hellinger')
vp
#> Variation partitioning by RDA (hellinger): 332 samples, 3 sets
#> Total inertia: 285.125 (sum of squares; variance 0.861406)
#> 
#>   env    env      3 df, adj. R-squared 0.0936
#>   ions   ionic    5 df, adj. R-squared 0.1027
#>   space  mem      3 df, adj. R-squared 0.0726
#>   All            11 df, adj. R-squared 0.1802
#> 
#>   +- env -----------------------+
#>   |                             |
#>   |  [a]            +-----------+--- ions ------+
#>   |   0.0286        | [d]       |  [b]          |
#>   |                 |  0.0395   |   0.0395      |
#>   |     +-----------+-----------+-------+       |
#>   |     |  [f]      | [g]       |[e]    |       |
#>   |     |   0.0141  |  0.0114   | 0.0122|       |
#>   |     |           +-----------+-------+-------+
#>   +-----+-----------------------+       |
#>         |     [c]  0.0349               |
#>         |                               |
#>         +-- space ----------------------+
#>   Residuals [h] 0.8198
#> 
#>                   sets df r_squared adj_r_squared testable
#> [a]                env  3    0.0353        0.0286     TRUE
#> [b]               ions  5    0.0512        0.0395     TRUE
#> [c]              space  3    0.0415        0.0349     TRUE
#> [d]         env & ions NA    0.0399        0.0395    FALSE
#> [e]       ions & space NA    0.0130        0.0122    FALSE
#> [f]        env & space NA    0.0145        0.0141    FALSE
#> [g] env & ions & space NA    0.0121        0.0114    FALSE
#> [h]          residuals NA    0.7925        0.8198    FALSE
```

| fraction | sets               | published | vegan_2.7.8 |    mieco | mieco - vegan |
|:---------|:-------------------|----------:|------------:|---------:|--------------:|
| \[a\]    | env                |     0.031 |    0.028592 | 0.028592 |      1.21e-11 |
| \[b\]    | ions               |     0.041 |    0.039548 | 0.039548 |      1.73e-11 |
| \[c\]    | space              |     0.031 |    0.034879 | 0.034879 |      2.26e-11 |
| \[d\]    | env & ions         |     0.040 |    0.039468 | 0.039468 |      3.84e-11 |
| \[e\]    | ions & space       |     0.011 |    0.012214 | 0.012214 |      3.79e-11 |
| \[f\]    | env & space        |     0.012 |    0.014096 | 0.014096 |     -3.17e-11 |
| \[g\]    | env & ions & space |     0.011 |    0.011449 | 0.011449 |      4.41e-11 |
| \[h\]    | residuals          |     0.824 |    0.819755 | 0.819755 |     -4.06e-11 |

Each adjusted R² agrees with vegan’s
[`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md) to
about 1e-11 (the reference values are printed to 10 digits). They do not
all agree with the paper. The paper’s ordering holds: the ionic
composition explains more on its own (4.0%; 4.1% in the paper) than the
environment (2.9%; 3.1%), and about four fifths of the variation is
unexplained. But the spatial fraction is 3.5% here and 3.1% in the
paper, and the residual 82.0% rather than 82.4%.

The cause could not be established. The same differences appear with
vegan, so they are not mieco’s. Fitting only one or two of the three
MEMs does not give the published numbers either (see
`reference_output.txt`), nor does the authors’ code run with the two
files’ rows unaligned (it gives a residual of 0.896). Since the
repository’s metadata also differ from the paper’s sample counts by two
samples, the published partition may have been computed from a slightly
different version of the metadata.

``` r

plot(vp)
```

![](case_aquatic_saline_lakes_files/figure-html/varpart-plot-1.png)

### Testing the fractions

The authors tested each set with `anova.cca()`, a permutation test of
the RDA. mieco has no [`anova()`](https://rdrr.io/r/stats/anova.html)
for [`rda()`](https://cmmr.github.io/mieco/reference/rda.md), but an RDA
of a table is a PERMANOVA of the Euclidean distances between its rows,
so [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md)
on the Euclidean distances of the Hellinger-transformed table gives the
same F statistic, and `Condition()` gives the partial test of a unique
fraction:

``` r

hel  <- euclidean(counts[keep, ], norm = 'hellinger')
sets <- cbind(env, ionic, mem)
f_env <- 'Salinity + pH + SamplingDepth'
f_ion <- 'Na + K + Ca + Cl + HCO3_CO3'
f_mem <- 'MEM1 + MEM2 + MEM3'
tests <- c(
  'environment'         = f_env,
  'ions'                = f_ion,
  'dbMEM'               = f_mem,
  'environment | ions'  = paste0(f_env, ' + Condition(', f_ion, ')'),
  'ions | dbMEM'        = paste0(f_ion, ' + Condition(', f_mem, ')'),
  'dbMEM | environment' = paste0(f_mem, ' + Condition(', f_env, ')'))
vp_tests <- t(sapply(tests, function (f) {
  pm <- permanova(hel, as.formula(paste('~', f)), data = sets, seed = 1)
  c(F = unname(pm$statistic), p = pm$p_value) }))
vp_tests
#>                             F     p
#> environment         12.394128 0.001
#> ions                 8.575110 0.001
#> dbMEM                9.642007 0.001
#> environment | ions   6.427683 0.001
#> ions | dbMEM         7.110057 0.001
#> dbMEM | environment  6.991820 0.001
```

| test                 |   F_vegan |   F_mieco | difference | p_vegan | p_mieco |
|:---------------------|----------:|----------:|-----------:|--------:|--------:|
| environment          | 12.394128 | 12.394128 |  -5.30e-12 |   0.001 |   0.001 |
| ions                 |  8.575110 |  8.575110 |  -3.80e-11 |   0.001 |   0.001 |
| dbMEM                |  9.642007 |  9.642007 |   4.78e-11 |   0.001 |   0.001 |
| environment \| ions  |  6.427683 |  6.427683 |  -3.04e-11 |   0.001 |   0.001 |
| ions \| dbMEM        |  7.110057 |  7.110057 |   4.13e-11 |   0.001 |   0.001 |
| dbMEM \| environment |  6.991820 |  6.991820 |   4.65e-11 |   0.001 |   0.001 |

The F statistics agree with `anova.cca()` to about 1e-10. Every set is
significant on its own and after another set (p = 0.001 in both
programs), as the asterisks of the paper’s Fig. 3B show.

## Indicator OTUs (Fig. 4)

The authors looked for OTUs that indicate each ionic composition type,
or a combination of types, with `indicspecies::multipatt()` and the
group-equalized point-biserial correlation (`func = 'r.g'`). They used
the OTUs with more than 25 reads (1%) in at least one sample and present
in at least three samples, and counted the OTUs with a permutation
p-value of at most 0.05, without adjustment for multiple testing (the
default of [`summary()`](https://rdrr.io/r/base/summary.html) of
multipatt).
[`filter_features()`](https://cmmr.github.io/mieco/reference/filter_features.md)
says that filter as the paper does: its abundance thresholds are strict
(“more than”) and its numbers of samples inclusive (“at least”), so
`peak = 25` is more than 25 reads in at least one sample, and
`min_samples = 3` present (above 0) in at least three. Every sample has
2,500 reads, so `peak = 0.01, norm = 'percent'`, more than 1%, keeps the
same OTUs.

``` r

abundant <- filter_features(counts, peak = 25, min_samples = 3)
ncol(abundant)
#> [1] 1275
stopifnot(
  identical(colnames(abundant),
            colnames(counts)[colSums(counts > 25) >= 1 & colSums(counts > 0) >= 3]),
  identical(colnames(abundant),
            colnames(filter_features(counts, peak = 0.01, min_samples = 3, norm = 'percent'))) )
ind <- indicator_species(abundant, meta$type, index = 'r_g',
                         p_adjust = 'none', seed = 1)
sig <- !is.na(ind$p_value) & ind$p_value <= 0.05
table(ind$combination[sig])
#> 
#>                  freshwater           freshwater+saline 
#>                         168                           2 
#>             freshwater+soda      freshwater+soda-saline 
#>                           4                           2 
#> freshwater+soda+soda-saline                      saline 
#>                           1                         113 
#>          saline+soda-saline     saline+soda+soda-saline 
#>                           3                           3 
#>                        soda                 soda-saline 
#>                          32                          74 
#>            soda+soda-saline 
#>                          73
```

| indicator_OTUs              | published | indicspecies_1.8.0 | mieco |
|:----------------------------|----------:|-------------------:|------:|
| p \<= 0.05, any combination |       470 |                481 |   475 |
| of one type                 |       385 |                392 |   387 |
| of two or more types        |        85 |                 89 |    88 |

The counts depend on permutation p-values near 0.05, so they vary a
little with the permutations drawn: a few OTUs cross the threshold one
way or the other in each run. indicspecies with the reference script’s
seed finds 481, mieco 475, the paper 470. The statistics themselves are
deterministic, and can be compared exactly:

``` r

# indicspecies 1.8.0 multipatt(func = 'r.g'): the r.g of the five most
# abundant OTUs, and the sum of the statistic over all 1275 OTUs
ref_ind_stat <- c(Otu00002 = 0.3721010450, Otu00003 = 0.3601521944,
                  Otu00001 = 0.3207562360, Otu00004 = 0.1770919861,
                  Otu00005 = 0.2345524337)
ref_ind_comb <- c(Otu00002 = 'saline+soda+soda-saline', Otu00003 = 'soda+soda-saline',
                  Otu00001 = 'freshwater', Otu00004 = 'saline+soda+soda-saline',
                  Otu00005 = 'soda+soda-saline')
ref_ind_sum <- 206.5038725122
rownames(ind) <- ind$feature
ind[names(ref_ind_stat), c('combination', 'stat', 'p_value')]
#>                      combination      stat p_value
#> Otu00002 saline+soda+soda-saline 0.3721010   0.001
#> Otu00003        soda+soda-saline 0.3601522   0.001
#> Otu00001              freshwater 0.3207562   0.001
#> Otu00004 saline+soda+soda-saline 0.1770920   0.035
#> Otu00005        soda+soda-saline 0.2345524   0.009
max(abs(ind[names(ref_ind_stat), 'stat'] - ref_ind_stat))
#> [1] 3.187403e-11
sum(ind$stat) - ref_ind_sum
#> [1] 2.683009e-11
```

The correlations and the combination each OTU is assigned to agree with
indicspecies. The most abundant OTU, which the authors’ taxonomy file
(in the same repository, not used here) assigns to LD12, the freshwater
clade of SAR11, indicates freshwater; the next four are shared by the
soda and soda-saline lakes, two of them with the saline lakes as well.

## What was not reproduced

- **The variance partition (Fig. 3B)** is close to the paper’s but not
  the same (see above): mieco agrees with vegan, and neither gives the
  published fractions from the repository’s files. The cause was not
  found.
- **The sample counts per type** in the repository’s metadata (37
  freshwater, 64 saline) differ from the paper’s text (35 and 66), and
  there are 131 site names, not 130. The PERMANOVA, which uses the
  types, still reproduces the published R² values exactly, so the
  difference may lie only in the text.
- **SIMPER (Fig. 2C)** was run by the authors in the PAST3 program, by
  hand, over all four types at once. It is not scripted, so it was not
  attempted.
- **The rotation of Fig. 2A** (`MDSrotate()`) has no mieco equivalent;
  it changes no result, and the salinity contours are drawn on the
  unrotated NMDS.
- **The Procrustes test of the V4 and V3-V4 datasets** (r = 0.989) needs
  the V3-V4 table, another 14 MB, and was not attempted, nor were the
  Mantel correlograms of Fig. S8 (the paper reports no numbers for
  them), the per-type NMDS of the supplement, and the phylogenetic tree
  of indicator OTUs (Fig. 4), which was built in mothur.

## Summary

| Result | Paper | vegan / adespatial / indicspecies | mieco |
|:---|:---|:---|:---|
| NMDS stress | 0.19 | 0.194 | 0.193 (random starts; loose) |
| envfit: variables significant at p \< 0.05 | 12 shown | the same 12, plus TOC | the same |
| envfit r² on a fixed (PCoA) ordination |  |  | equal to ~1e-11 |
| Salinity surface (ordisurf) on the NMDS: edf, deviance explained | contours drawn | 7.96, 58.3% | 7.96, 58.0% (random starts; loose) |
| Salinity surface on a fixed (PCoA) ordination |  |  | equal to 10 digits |
| PERMANOVA R² (7 terms and residual) | 0.058 … 0.707 | matches the paper | equal to vegan to ~1e-11 |
| Mantel r, Bray-Curtis vs great-circle distance | 0.33 | 0.3294 | equal to ~1e-11 |
| VIF | below 10 for the environment | `vif.cca()` | equal to ~1e-10 relative |
| dbMEM threshold and eigenvalues |  | adespatial | equal to ~1e-11 |
| Forward selection | (ordistep, not reported) | ordiR2step keeps all 8 | the same order and values |
| Variance partition | \[a\] 0.031, \[b\] 0.041, \[c\] 0.031, \[h\] 0.824 | 0.029, 0.040, 0.035, 0.820 | equal to vegan to ~1e-11; not to the paper |
| Tests of the sets (anova.cca F) | all p \< 0.01 | all p = 0.001 | F equal to ~1e-10 |
| Indicator OTUs (p \<= 0.05) | 470 (385 one type) | 481 (392) | 475 (387); statistics equal to ~1e-11 |

Everything mieco computes deterministically here matches the reference
implementations to rounding, so wherever this reproduction departs from
the paper, vegan departs from it in the same way. The paper’s central
result, that the kind of salt explains more of the bacterioplankton
composition than the amount of salt, holds in every analysis: ionic type
before salinity in the PERMANOVA (5.8% against 1.2%), and ion
percentages before the environmental variables in the partition (4.0%
against 2.9% on their own).

Along the way, mieco lacked one thing the authors used: an
[`anova()`](https://rdrr.io/r/stats/anova.html) for RDA, for which
[`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md) on
Euclidean distances of the transformed table stands in exactly.

## Checks

These assertions stop the site build if mieco’s deterministic results
drift from the reference implementations.

``` r

tol <- 1e-9

# envfit r2 on PCoA axes 1-2 (vegan::envfit)
stopifnot(all.equal(unname(fit_pc$r2), unname(ref_fit_pc), tolerance = tol))

# Salinity surface on PCoA axes 1-2 (vegan::ordisurf, printed to 10 decimals)
stopifnot(all.equal(mieco_surf_pc, ref_surf_pc, tolerance = tol))

# PERMANOVA R2 and F (vegan::adonis2, by = 'terms')
stopifnot(all.equal(pm_tab$R2_mieco, pm_tab$R2_vegan, tolerance = tol))
stopifnot(all.equal(pm_tab$F_mieco[1:7], pm_tab$F_vegan[1:7], tolerance = tol))

# Mantel r (vegan::mantel with geosphere::distHaversine)
stopifnot(all.equal(unname(mt$statistic), ref_mantel_r, tolerance = tol))
stopifnot(all.equal(slope, ref_slope, tolerance = 1e-8))

# VIF (vegan::vif.cca); the largest come from a nearly singular matrix.
# The 332-sample values are printed to 7 digits in reference_output.txt.
plain <- function (v) v + 0  # arithmetic drops the mieco class
stopifnot(all.equal(plain(vif_all), ref_vif, tolerance = 1e-8))
stopifnot(all.equal(plain(vif_env), c(Salinity = 1.072772, pH = 1.071194,
  SamplingDepth = 1.107141), tolerance = 1e-6))
stopifnot(all.equal(plain(vif_ion7), c(Na = 1690.83130, K = 17.87556, Ca = 217.40352,
  Mg = 1029.76870, Cl = 817.91136, SO4 = 891.15534, HCO3_CO3 = 1698.32576), tolerance = 1e-6))
stopifnot(all.equal(plain(vif_ion5), c(Na = 2.399250, K = 1.511402, Ca = 1.749671,
  Cl = 2.660759, HCO3_CO3 = 3.178127), tolerance = 1e-6))

# dbMEM (adespatial::dbmem)
stopifnot(all.equal(attr(mem, 'threshold'), ref_threshold, tolerance = tol))
stopifnot(all.equal(unname(attr(mem, 'values')), ref_values, tolerance = tol))

# Forward selection (vegan::ordiR2step, printed to 6 and 4 decimals)
stopifnot(identical(sel$variable, ref_sel$variable))
stopifnot(all(abs(sel$adj_r_squared_cum - ref_sel$adj_r2_cum) < 1e-6))
stopifnot(all(abs(sel$F - ref_sel$F) < 1e-4))

# Variance partition (vegan::varpart) and tests of the sets (vegan::anova.cca)
stopifnot(all.equal(vp$adj_r_squared, ref_vp, tolerance = tol))
stopifnot(all.equal(unname(vp_tests[, 'F']), ref_vp_F, tolerance = tol))

# Indicator statistics (indicspecies::multipatt, func = 'r.g')
stopifnot(all.equal(ind[names(ref_ind_stat), 'stat'], unname(ref_ind_stat), tolerance = tol))
stopifnot(identical(ind[names(ref_ind_comb), 'combination'], unname(ref_ind_comb)))
stopifnot(all.equal(sum(ind$stat), ref_ind_sum, tolerance = tol))
```
