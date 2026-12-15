# Case Study: Sexual Behavior, HIV-1 and the Gut Microbiome in Men Who Have Sex with Men

This article repeats the microbiome analyses of a published cohort study
with mieco, step by step, and checks the numbers against the paper and
against the R packages the authors used.

**The paper.** Lin H, Chen Y, Abror-Lacks G, Price M, Morris A, Sun J,
Palella F, Chew KW, Brown TT, Rinaldo CR, Peddada SD (2024). Sexual
behavior is linked to changes in gut microbiome and systemic
inflammation that lead to HIV-1 infection in men who have sex with men.
*Communications Biology* 7, 1145.
[doi:10.1038/s42003-024-06816-z](https://doi.org/10.1038/s42003-024-06816-z).
Open access under [CC BY
4.0](https://creativecommons.org/licenses/by/4.0/).

The authors used stool samples that the Multicenter AIDS Cohort Study
(MACS) collected in 1984 and 1985 from men who have sex with men. Of the
243 men here, 87 became infected with HIV-1 (coded `sc`, for
seroconverter) and 156 were uninfected controls (`nc`). The men were put
into four ordered groups by the number of partners with whom they had
receptive anal intercourse in the previous two years: none (G1), one
(G2), two to five (G3), and six or more (G4). The V4 region of the 16S
rRNA gene was sequenced. The question was whether the gut microbiome
changes across the sexual exposure groups, and whether the same taxa
differ between men who did and did not become infected.

**The data.** The ASV count table, the taxonomy, the sample metadata and
the authors’ R Markdown files are in the authors’ GitHub repository
[FrederickHuangLin/Gut-Microbiome-and-Sexual-Behavior](https://github.com/FrederickHuangLin/Gut-Microbiome-and-Sexual-Behavior),
under the MIT licence. This article reads them at commit `4c3c634`, so
the numbers don’t change if the repository does. The files used here
total about 6 MB.

**How the numbers are checked.** Each result is shown in a table with
three columns:

- *published*: the value printed in the paper or its supplementary
  figures, or, where the paper prints none, in the result files the
  authors saved in their repository;
- *reference*: the value from the packages the authors used (phyloseq
  1.46.0, microbiome 1.24.0, vegan 2.7.8, RVAideMemoire 0.9-83-12, CLME
  2.0-13, ANCOMBC 2.4.0 and mia 1.10.0 from Bioconductor 3.18, on R
  4.3.3), from the script
  [`case_human_macs_hiv/reference.r`](https://github.com/cmmr/mieco/blob/main/vignettes/articles/case_human_macs_hiv/reference.r),
  which runs the authors’ code. Its output is saved in
  [`reference_output.txt`](https://github.com/cmmr/mieco/blob/main/vignettes/articles/case_human_macs_hiv/reference_output.txt),
  and the values are copied from there;
- *mieco*: computed live, in this page, with base R and mieco only.

The diversity analyses start from a random subsample of each sample’s
reads (rarefaction). mieco and phyloseq draw different subsamples, so
the statistics that follow from them agree only roughly. To check the
calculations themselves, the reference script also gives mieco’s
subsample to vegan and [`lm()`](https://rdrr.io/r/stats/lm.html); those
numbers must agree to rounding. Permutation p-values depend on the
random permutations, so they agree only roughly in any case.

| Analysis | Paper | Reproduced? |
|:---|:---|:---|
| [Samples and reads](#data) | 243 samples, 13,073,544 reads | yes, exactly |
| [Alpha diversity](#alpha) | linear models of richness and Shannon index | yes, to the rarefaction draw; exactly on the same draw |
| [Beta diversity](#beta) | PCoA and pairwise PERMANOVA, Bray-Curtis | yes, to the rarefaction draw; exactly on the same draw |
| [ANCOM-BC2, HIV-1 status](#status) | taxa that differ between men who did and did not become infected | the same as ANCOMBC 2.4.0 on the same table; the published numbers estimate the bias from the ASVs, which mieco can do but can’t then apply to the species (explained below) |
| [ANCOM-BC2 trend test](#trend) | taxa that rise or fall from G1 to G4 | the same as ANCOMBC on the same table; partly the published result, for the same reason |
| Trend tests of alpha diversity | constrained linear models (CLME) | not in mieco; the reference values are listed |
| Cytokines, mediation, SECOM networks |  | not attempted |

## Download and read the data

``` r

library(mieco)

repo <- paste0('https://raw.githubusercontent.com/FrederickHuangLin/',
               'Gut-Microbiome-and-Sexual-Behavior/',
               '4c3c6343c9e8cd2850a0e3e175204805590f6210/data/')
fetch <- function (file) {
  f <- tempfile()
  download.file(paste0(repo, file), f, mode = 'wb', quiet = TRUE)
  f
}

otu   <- as.matrix(read.delim(fetch('otu-table.tsv'), row.names = 1, check.names = FALSE))
tax   <- read.delim(fetch('taxonomy.tsv'), row.names = 1)
meta  <- read.csv(fetch('df_v1.csv'))
reads <- read.csv(fetch('per-sample-fastq-counts.csv'), check.names = FALSE)
dim(otu)
#> [1] 6111  383
```

The ASV table holds 383 samples: the 243 first visits of the study and
later visits of some of the men. `df_v1.csv` describes the first visits,
one row per man. mieco takes samples as rows, so the table is transposed
while the first visits are picked out.

``` r

rownames(meta) <- meta$sampleid
counts <- t(otu[, meta$sampleid])
dim(counts)
#> [1]  243 6111

table(meta$group1)
#> 
#>      g1      g2      g3      g4 missing 
#>      63      57      86      35       2
table(meta$status)
#> 
#>  nc  sc 
#> 156  87
```

Two men have no sexual exposure group (`missing`); the authors leave
them out of every comparison of groups. The paper’s read counts are
those of the raw sequence files:

``` r

n_reads <- reads[match(meta$sampleid, reads[['Sample ID']]), 'Sequence count']
data_check <- data.frame(
  quantity  = c('samples', 'G1', 'G2', 'G3', 'G4', 'seroconverters', 'reads, total',
                'reads, median', 'reads, smallest', 'reads, largest'),
  published = c(243, 63, 57, 86, 35, 87, 13073544, 51125, 67, 126903),
  mieco     = c(nrow(counts), as.vector(table(meta$group1)[c('g1', 'g2', 'g3', 'g4')]),
                sum(meta$status == 'sc'), sum(n_reads), median(n_reads), range(n_reads)) )
data_check
#>           quantity published    mieco
#> 1          samples       243      243
#> 2               G1        63       63
#> 3               G2        57       57
#> 4               G3        86       86
#> 5               G4        35       35
#> 6   seroconverters        87       87
#> 7     reads, total  13073544 13073544
#> 8    reads, median     51125    51125
#> 9  reads, smallest        67       67
#> 10  reads, largest    126903   126903
```

All agree.

### Taxonomy

The taxonomy is Greengenes 13_8 (`k__Bacteria; p__Firmicutes; ...`),
with empty or missing ranks where the classifier stopped. The authors
name a species by its genus initial and epithet (`B.uniformis`), and
only when the genus is known.

``` r

ranks <- c('Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species')
lineage <- t(vapply(strsplit(tax[colnames(counts), 'Taxon'], ';', fixed = TRUE),
  function (p) {
    p <- c(p, rep(NA, 7))[1:7]
    v <- ifelse(grepl('__', p, fixed = TRUE), sub('^[^_]*__', '', p), NA)
    v[!is.na(v) & v == ''] <- NA
    v
  }, character(7)))
dimnames(lineage) <- list(colnames(counts), ranks)

initial <- substr(sub('^\\[', '', lineage[, 'Genus']), 1, 1)
lineage[, 'Species'] <- ifelse(!is.na(lineage[, 'Species']) & !is.na(lineage[, 'Genus']),
                               paste(initial, lineage[, 'Species'], sep = '.'), NA)
head(lineage[!is.na(lineage[, 'Species']), 5:7], 4)
#>                                  Family               Genus            
#> 0011d81f43ec49d21f2ab956ab12de2f "Ruminococcaceae"    "Clostridium"    
#> 00267addc0bff6a614feb5a54bf35e36 "Porphyromonadaceae" "Parabacteroides"
#> 0050fcde8ff04005628e9cc1ab38e9e6 "Lachnospiraceae"    "Roseburia"      
#> 00830e9b20e5d9cd0eae44fb29cc4d84 "Prevotellaceae"     "Prevotella"     
#>                                  Species           
#> 0011d81f43ec49d21f2ab956ab12de2f "C.methylpentosum"
#> 00267addc0bff6a614feb5a54bf35e36 "P.distasonis"    
#> 0050fcde8ff04005628e9cc1ab38e9e6 "R.inulinivorans" 
#> 00830e9b20e5d9cd0eae44fb29cc4d84 "P.stercorea"
```

## Alpha diversity

For diversity, the authors summed the ASVs into species with
`microbiome::aggregate_taxa()`, which puts all ASVs without a species
name into one taxon, `Unknown`.
[`count_rollup()`](https://cmmr.github.io/mieco/reference/count_rollup.md)
does the same.

``` r

species <- ifelse(is.na(lineage[, 'Species']), 'Unknown', lineage[, 'Species'])
sp <- count_rollup(counts, species)
dim(sp)
#> [1] 243 128
```

``` r

ref_sp <- c(species = 128, total = 7931164, unknown = 4615454,
            sum_sq = 24174296540094)    # reference: microbiome::aggregate_taxa()
mieco_sp <- c(species = ncol(sp), total = sum(sp), unknown = sum(sp[, 'Unknown']),
              sum_sq = sum(colSums(sp)^2))
rbind(reference = ref_sp, mieco = mieco_sp)
#>           species   total unknown      sum_sq
#> reference     128 7931164 4615454 2.41743e+13
#> mieco         128 7931164 4615454 2.41743e+13
```

The tables agree (`sum_sq`, the sum of the squared species totals, is a
fingerprint of the whole table). Most reads are `Unknown`: few
Greengenes sequences are named to species.

The authors rarefied every sample to the 10% quantile of the samples’
read counts, 12,158.2 (12,158 reads), and dropped the samples with fewer
reads.

``` r

depth <- quantile(rowSums(sp), 0.1)
depth
#>     10% 
#> 12158.2
sum(rowSums(sp) == floor(depth))   # none on the boundary: same samples kept
#> [1] 0
rar <- rarefy(sp, depth = floor(depth), seed = 1)
dim(rar)
#> [1] 218 128
```

[`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md) drops the
samples below the depth, as phyloseq did: 218 remain, 216 of them with a
sexual exposure group. The paper’s models are
`lm(value ~ group + abx_use)`, where `abx_use` is the reported use of
antibacterial antibiotics.

``` r

adiv <- data.frame(Observed = observed(rar), Shannon = shannon(rar),
                   group = toupper(meta[rownames(rar), 'group1']),
                   abx_use = meta[rownames(rar), 'abx_use'])
adiv <- adiv[adiv$group != 'MISSING', ]
nrow(adiv)
#> [1] 216

alm <- alpha_lm(adiv[, c('Observed', 'Shannon')], ~ group + abx_use, adiv,
                term = 'group', by = 'onedf')
alm
#> # A data.frame: 10 × 9
#> # Linear Model: coefficients
#>    metric   covariate   estimate     se      t   dof ci_lower ci_upper  p_value
#>    <chr>    <chr>          <dbl>  <dbl>  <dbl> <dbl>    <dbl>    <dbl>    <dbl>
#>  1 Observed (Intercept)  22.3    0.621  35.9     211  21.1     23.5    8.88e-92
#>  2 Observed groupG2       0.354  0.833   0.425   211  -1.29     2         0.671
#>  3 Observed groupG3      -0.0782 0.769  -0.102   211  -1.59     1.44      0.919
#>  4 Observed groupG4      -0.917  0.965  -0.951   211  -2.82     0.985     0.343
#>  5 Observed abx_useyes   -0.999  0.606  -1.65    211  -2.19     0.195     0.101
#>  6 Shannon  (Intercept)   1.22   0.0321 37.9     211   1.15     1.28   3.36e-96
#>  7 Shannon  groupG2       0.0236 0.0431  0.549   211  -0.0612   0.109     0.584
#>  8 Shannon  groupG3      -0.0204 0.0398 -0.513   211  -0.0988   0.058     0.608
#>  9 Shannon  groupG4      -0.0298 0.0499 -0.598   211  -0.128    0.0685    0.551
#> 10 Shannon  abx_useyes    0.0217 0.0313  0.693   211  -0.04     0.0834    0.489
#> # Attributes: method, n_samples, formula, groups, by, conf_level, r_squared,
#> #   adj_r_squared, values
```

``` r

par(mfrow = c(1, 2))
plot(alm, metric = 'Observed')
plot(alm, metric = 'Shannon')
```

![](case_human_macs_hiv_files/figure-html/alpha-plot-1.png)

The paper’s Supplementary Figure 2 gives the coefficients with standard
errors and p-values. The reference column is the authors’ pipeline rerun
(phyloseq’s subsample with seed 1), which reproduces the published
values when it is run in an English locale (phyloseq’s draw follows the
order of the taxa, which follows the locale’s collation; in the C locale
it draws a different subsample). mieco’s subsample is a different one
again.

``` r

alpha_ref <- read.table(header = TRUE, text = '
metric   covariate  pub_est pub_se pub_p  ref_est  ref_se  ref_p
Observed groupG2       0.26   0.82  0.75   0.2569  0.8167  0.7534
Observed groupG3      -0.20   0.75  0.80  -0.1951  0.7543  0.7961
Observed groupG4      -1.08   0.95  0.26  -1.0766  0.9463  0.2565
Observed abx_useyes   -1.20   0.59  0.04  -1.2044  0.5940  0.0439
Shannon  groupG2       0.03   0.04  0.48   0.0307  0.0433  0.4792
Shannon  groupG3      -0.02   0.04  0.65  -0.0183  0.0400  0.6475
Shannon  groupG4      -0.03   0.05  0.58  -0.0277  0.0502  0.5814
Shannon  abx_useyes    0.02   0.03  0.52   0.0203  0.0315  0.5206
')
k <- match(paste(alpha_ref$metric, alpha_ref$covariate), paste(alm$metric, alm$covariate))
alpha_cmp <- cbind(alpha_ref[, 1:2],
  published = sprintf('%.2f (%.2f), p = %.2f', alpha_ref$pub_est, alpha_ref$pub_se, alpha_ref$pub_p),
  reference = sprintf('%.3f (%.3f), p = %.3f', alpha_ref$ref_est, alpha_ref$ref_se, alpha_ref$ref_p),
  mieco     = sprintf('%.3f (%.3f), p = %.3f', alm$estimate[k], alm$se[k], alm$p_value[k]) )
alpha_cmp
#>     metric  covariate              published                 reference
#> 1 Observed    groupG2  0.26 (0.82), p = 0.75  0.257 (0.817), p = 0.753
#> 2 Observed    groupG3 -0.20 (0.75), p = 0.80 -0.195 (0.754), p = 0.796
#> 3 Observed    groupG4 -1.08 (0.95), p = 0.26 -1.077 (0.946), p = 0.257
#> 4 Observed abx_useyes -1.20 (0.59), p = 0.04 -1.204 (0.594), p = 0.044
#> 5  Shannon    groupG2  0.03 (0.04), p = 0.48  0.031 (0.043), p = 0.479
#> 6  Shannon    groupG3 -0.02 (0.04), p = 0.65 -0.018 (0.040), p = 0.647
#> 7  Shannon    groupG4 -0.03 (0.05), p = 0.58 -0.028 (0.050), p = 0.581
#> 8  Shannon abx_useyes  0.02 (0.03), p = 0.52  0.020 (0.032), p = 0.521
#>                       mieco
#> 1  0.354 (0.833), p = 0.671
#> 2 -0.078 (0.769), p = 0.919
#> 3 -0.917 (0.965), p = 0.343
#> 4 -0.999 (0.606), p = 0.101
#> 5  0.024 (0.043), p = 0.584
#> 6 -0.020 (0.040), p = 0.608
#> 7 -0.030 (0.050), p = 0.551
#> 8  0.022 (0.031), p = 0.489
```

Every published conclusion holds with mieco’s subsample: no difference
between the sexual exposure groups in richness or Shannon index. The
published p-value of antibiotic use for richness, 0.04, is near the
line; in mieco’s subsample it is 0.1, so that one “finding” depends on
which reads the rarefaction happens to draw.

**The same subsample.** The reference script also rarefied the table
with mieco’s `rarefy(seed = 1)` and gave the result to vegan and
[`lm()`](https://rdrr.io/r/stats/lm.html):

``` r

ref_exact <- read.table(header = TRUE, text = '
metric   covariate   estimate      se
Observed (Intercept) 22.28021980   0.6209054
Observed groupG2      0.35393933   0.8328704
Observed groupG3     -0.07815832   0.7692001
Observed groupG4     -0.91741590   0.9650087
Observed abx_useyes  -0.99875129   0.6058024
Shannon  (Intercept)  1.21783076   0.03209978
Shannon  groupG2      0.02362975   0.04305801
Shannon  groupG3     -0.02041121   0.03976637
Shannon  groupG4     -0.02982273   0.04988934
Shannon  abx_useyes   0.02170464   0.03131898
')
ref_sums <- c(Observed = 4694, Shannon = 263.977781589905)   # vegan: specnumber(), diversity()
cbind(reference = ref_sums, mieco = colSums(adiv[, 1:2]))
#>          reference     mieco
#> Observed 4694.0000 4694.0000
#> Shannon   263.9778  263.9778
k <- match(paste(ref_exact$metric, ref_exact$covariate), paste(alm$metric, alm$covariate))
max(abs(alm$estimate[k] - ref_exact$estimate) / abs(ref_exact$estimate))
#> [1] 2.180228e-07
max(abs(alm$se[k] - ref_exact$se) / ref_exact$se)
#> [1] 1.174616e-07
```

Agreement to the printed digits.

The paper also tests for a monotone trend across G1 to G4 with
constrained linear models (CLME). mieco has no CLME. The reference
script reproduces the published trend p-values (increasing: richness
0.793, Shannon 0.806 against the published 0.804; decreasing: 0.121 and
0.300), none of them significant.

## Beta diversity

Bray-Curtis dissimilarities of the 216 rarefied samples with a group,
their principal coordinates, and PERMANOVA of each pair of groups (999
permutations, no adjustment), as in the paper’s Supplementary Figure 3.

``` r

rar_g <- rar[rownames(adiv), ]
bc <- bray(rar_g)
ord <- pcoa(bc)
ord
#> # A matrix: 216 samples × 3 axes
#> # Principal Coordinates Analysis of Bray-Curtis Dissimilarity
#> # % of variance: 68.1, 8.0, 5.6
#>         PCoA1     PCoA2    PCoA3
#> F-1   0.337   -0.0332    0.0619
#> F-2   0.204    0.000351  0.00188
#> F-3   0.265    0.0479    0.0513
#> F-4   0.253   -0.0508   -0.0121
#> F-5   0.044    0.0748   -0.0655
#> F-6  -0.239    0.0448    0.0974
#> F-7  -0.236    0.0974    0.0537
#> F-8   0.00683 -0.0214    0.00316
#> F-9   0.383   -0.0745    0.0888
#> F-10 -0.0136   0.0152   -0.0188
#> # … 206 more samples
#> # Use print(x, n = ...) to see more samples
#> # Attributes: method, eig, prop, trace, correction, constant

pm <- permanova(bc, groups = adiv$group, pairwise = TRUE, p_adjust = 'none', seed = 1)
pm
#> Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity
#> 
#> F = 1.629, p = 0.129, z = 1.145
#> Permutations: 999 (free)
#> 
#> Model R2 = 0.02253. Model tested as a whole:
#> 
#>           Df SumOfSqs     R2     F Pr(>F)
#> Model      3    0.352 0.0225 1.629  0.129
#> Residual 212   15.286 0.9775             
#> Total    215   15.639 1.0000             
#> 
#> Pairwise comparisons (p-values not adjusted):
#>            F       R2       z   n n_perm p_value p_adjusted
#> G1-G2 0.5168 0.004807 -0.5481 109    999   0.671      0.671
#> G1-G3 2.6274 0.019961  1.5113 131    999   0.070      0.070
#> G1-G4 2.4670 0.027270  1.3253  90    999   0.094      0.094
#> G2-G3 1.8688 0.014847  0.9803 126    999   0.127      0.127
#> G2-G4 2.0573 0.024187  0.9845  85    999   0.122      0.122
#> G3-G4 0.2199 0.002090 -0.7303 107    999   0.925      0.925
```

``` r

plot(ord, 'group', adiv)
```

![](case_human_macs_hiv_files/figure-html/pcoa-plot-1.png)

The groups overlap. The first axis is mostly the share of *Prevotella
copri*, the most common named species (the sign of an axis is
arbitrary):

``` r

cor(ord[, 1], rar_g[, 'P.copri'])
#> [1] 0.9830771
```

The paper prints the variance of the first two axes and the p-values of
G2, G3 and G4 against G1.

``` r

pw <- pm$pairwise
beta_cmp <- data.frame(
  quantity  = c('PCoA axis 1 (%)', 'PCoA axis 2 (%)',
                'p, G1 vs G2', 'p, G1 vs G3', 'p, G1 vs G4'),
  published = c(68.1, 8.1, 0.66, 0.07, 0.09),
  reference = c(68.11, 8.13, 0.657, 0.068, 0.088),   # phyloseq, RVAideMemoire
  mieco     = c(round(100 * attr(ord, 'prop')[1:2], 2),
                pw[c('G1-G2', 'G1-G3', 'G1-G4'), 'p_value']) )
beta_cmp
#>          quantity published reference  mieco
#> 1 PCoA axis 1 (%)     68.10    68.110 68.140
#> 2 PCoA axis 2 (%)      8.10     8.130  8.040
#> 3     p, G1 vs G2      0.66     0.657  0.671
#> 4     p, G1 vs G3      0.07     0.068  0.070
#> 5     p, G1 vs G4      0.09     0.088  0.094
```

As in the paper, no pair of groups differs at the 5% level; G3 and G4
are close to it against G1 in every draw.

**The same subsample.** vegan’s `vegdist()`, `ape::pcoa()` and
`adonis2()` on mieco’s subsample:

``` r

ref_beta <- read.table(header = TRUE, text = '
test     F             R2
overall  1.6286110319  0.0225272118
G1-G2    0.5168011908  0.0048067017
G1-G3    2.6273587647  0.0199605826
G1-G4    2.4669956122  0.0272695649
')
ref_prop <- c(68.1441865413, 8.0350968233, 5.6450581792)   # ape::pcoa, %
mieco_beta <- rbind(overall = pm$table['Model', c('F', 'R2')],
                    pw[c('G1-G2', 'G1-G3', 'G1-G4'), c('F', 'R2')])
cbind(ref_beta, mieco_F = mieco_beta$F, mieco_R2 = mieco_beta$R2)
#>      test         F          R2   mieco_F    mieco_R2
#> 1 overall 1.6286110 0.022527212 1.6286110 0.022527212
#> 2   G1-G2 0.5168012 0.004806702 0.5168012 0.004806702
#> 3   G1-G3 2.6273588 0.019960583 2.6273588 0.019960583
#> 4   G1-G4 2.4669956 0.027269565 2.4669956 0.027269565
rbind(reference = ref_prop, mieco = 100 * attr(ord, 'prop')[1:3])
#>               [,1]     [,2]     [,3]
#> reference 68.14419 8.035097 5.645058
#> mieco     68.14419 8.035097 5.645058
```

The reference script’s permutation p-values on this subsample were 0.115
overall and 0.632, 0.076 and 0.068 for the three pairs; mieco’s, with
its own permutations, are 0.129 and 0.671, 0.07, 0.094.

## ANCOM-BC2: HIV-1 status

For differential abundance the authors used ANCOM-BC2 (ANCOMBC 2.4.0,
written by the paper’s first and last authors) at the species level. Its
`tax_level = 'Species'` sums the ASVs by their whole lineage, so an ASV
named only to family is summed with the other ASVs of that family that
are named no further, and the taxon is called by its lowest named rank
(`Family:Ruminococcaceae`, `Genus:Bacteroides`, `Species:B.uniformis`).
The same table with
[`count_rollup()`](https://cmmr.github.io/mieco/reference/count_rollup.md),
for the 241 men with a group:

``` r

keep   <- meta$group1 != 'missing'
asv    <- counts[keep, ]
full   <- apply(lineage, 1, paste, collapse = ';')
lowest <- apply(lineage, 1, function (v) {
  k <- max(which(!is.na(v)))
  paste0(ranks[k], ':', v[k])
})
taxa  <- unique(full)
label <- setNames(make.unique(lowest[match(taxa, full)], sep = '_'), taxa)

sp2 <- count_rollup(asv, full)
colnames(sp2) <- label[colnames(sp2)]
dim(sp2)
#> [1] 241 322
```

(Three lineages end in a genus *Clostridium*; mia names them
`Genus:Clostridium`, `Genus:Clostridium_1` and `Genus:Clostridium_2` in
the order they first appear, as
[`make.unique()`](https://rdrr.io/r/base/make.unique.html) does here.)

ANCOMBC filters the data before the fit; mieco leaves that to the user.
The authors’ `prv_cut = 0.10` keeps the taxa present in at least 10% of
the samples, and `lib_cut = 1000` keeps the samples with at least 1,000
reads in those taxa:

``` r

x_sp <- sp2[, colMeans(sp2 > 0) >= 0.1]
dim(x_sp)
#> [1] 241 119
```

The model is `~ status + abx_use`, with Benjamini-Yekutieli adjustment.
Zeros are missing values (ANCOM-BC2’s default).

### Against ANCOMBC on the same table

mieco’s
[`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md)
follows scikit-bio’s port of ANCOM-BC2, which follows ANCOMBC. The
reference script ran ANCOMBC 2.4.0 with the authors’ settings on this
species table, already aggregated (`tax_level = NULL`), which is what
mieco is given. ANCOMBC then applies `lib_cut` to the species table,
which leaves 237 samples:

``` r

m_sp <- meta[rownames(x_sp)[rowSums(x_sp) >= 1000], ]
m_sp$status <- factor(m_sp$status, levels = c('nc', 'sc'))
nrow(m_sp)
#> [1] 237

fit_same <- ancombc2(x_sp[rownames(m_sp), ], ~ status + abx_use, m_sp, p_adjust = 'BY')
same <- fit_same[fit_same$covariate == 'statussc', ]
head(same[order(same$p_value), ], 8)
#> # A data.frame: 8 × 10
#> # ANCOM-BC2
#>     feature                  covariate log_fc    se     w  p_value p_adjusted
#>     <chr>                    <chr>      <dbl> <dbl> <dbl>    <dbl>      <dbl>
#> 311 Family:Victivallaceae    statussc   1.33  0.137  9.7  3.62e-13   2.31e-10
#> 350 Order:ML615J-28          statussc  -0.834 0.108 -7.74 1.57e-08      5e-06
#> 353 Family:[Cerasicoccaceae] statussc   0.748 0.123  6.09 9.47e-07   0.000152
#> 209 Family:Peptococcaceae    statussc  -0.692 0.106 -6.51 9.83e-07   0.000152
#> 5   Genus:Methanosphaera     statussc  -0.764 0.12  -6.35 1.19e-06   0.000152
#> 275 Species:E.cylindroides   statussc  -0.689 0.13  -5.29 4.12e-06   0.000438
#> 152 Genus:Anaerostipes       statussc  -0.552 0.127 -4.36 3.56e-05    0.00325
#> 293 Species:C.spiroforme     statussc   0.534 0.12   4.46 6.58e-05    0.00524
#> # … 3 more columns: reject <lgl>, passed_ss <lgl>, reject_robust <lgl>
#> # Attributes: method, formula, alpha, p_adjust, log_base, max_iters, tol,
#> #   var_quantile, pseudocount, coef, var, vcov, dof, design, bias, n_iters,
#> #   resid_sd, mean, sample_fractions, n_samples, sensitivity
```

ANCOMBC’s estimates for the HIV-1 status coefficient, all 119 taxa:

``` r

ref_status <- read.table(col.names = c('taxon', 'lfc', 'se', 'p'), text = '
Family:Christensenellaceae    0.381070 0.220087   0.0850754
Family:Clostridiaceae         0.007003 0.163601    0.965929
Family:Coriobacteriaceae      0.056948 0.212224    0.788736
Family:Desulfovibrionaceae   -0.036511 0.128288    0.776626
Family:Enterobacteriaceae    -0.502356 0.245181   0.0424823
Family:Erysipelotrichaceae   -0.580341 0.186002   0.0022381
Family:Fusobacteriaceae      -0.180049 0.143079    0.216822
Family:Lachnospiraceae       -0.045347 0.129730    0.726993
Family:Peptococcaceae        -0.691527 0.106207 9.83182e-07
Family:Peptostreptococcaceae -0.152693 0.193876    0.431945
Family:Prevotellaceae         0.051961 0.120732    0.668968
Family:Rikenellaceae         -0.623968 0.169400 0.000319355
Family:Ruminococcaceae        0.169865 0.165662    0.306254
Family:S24-7                 -0.029033 0.171285    0.865662
Family:Victivallaceae         1.326364 0.136760 3.62474e-13
Family:[Barnesiellaceae]     -0.338777 0.166708   0.0446869
Family:[Cerasicoccaceae]      0.748207 0.122836 9.47089e-07
Family:[Mogibacteriaceae]     0.224460 0.161610    0.166401
Family:[Paraprevotellaceae]  -0.183408 0.149133    0.221209
Genus:02d06                  -0.036396 0.135877    0.789494
Genus:Acidaminococcus        -0.074332 0.147005    0.614846
Genus:Actinomyces            -0.150970 0.122269    0.220786
Genus:Alistipes              -0.440427 0.120800 0.000966803
Genus:Anaerostipes           -0.551962 0.126541 3.56427e-05
Genus:Anaerotruncus           0.161121 0.103698    0.133899
Genus:Anaerovibrio           -0.372659 0.127879  0.00724189
Genus:Bacteroides            -0.893508 0.235100 0.000186305
Genus:Bifidobacterium        -0.115594 0.193896    0.552374
Genus:Bilophila              -0.579233 0.156115 0.000331629
Genus:Blautia                -0.007708 0.152643    0.959772
Genus:Bulleidia              -0.188658 0.113140    0.101005
Genus:Butyricimonas          -0.580130 0.156320  0.00028596
Genus:Butyrivibrio            0.233375 0.113810   0.0494435
Genus:Catenibacterium        -0.070696 0.176977    0.690068
Genus:Christensenella         0.217814 0.111411   0.0633996
Genus:Clostridium             0.165271 0.143916    0.252968
Genus:Coprococcus             0.011759 0.153117    0.938851
Genus:Dehalobacterium         0.349211 0.113470  0.00318415
Genus:Desulfovibrio           0.017748 0.196046    0.927993
Genus:Dialister              -0.255054 0.250615    0.310332
Genus:Dorea                   0.033060 0.146525    0.821704
Genus:Holdemania              0.138958 0.113375    0.224687
Genus:Lachnobacterium         0.010015 0.136706    0.941833
Genus:Lachnospira            -0.455516 0.181199   0.0127624
Genus:Megasphaera            -0.220199 0.178922    0.221351
Genus:Methanobrevibacter      0.514403 0.200680   0.0119044
Genus:Methanosphaera         -0.763890 0.120235 1.19207e-06
Genus:Mitsuokella            -0.069586 0.163704    0.671681
Genus:Mogibacterium           0.130977 0.158790    0.410881
Genus:Odoribacter            -0.488790 0.155758  0.00206004
Genus:Oribacterium           -0.174275 0.139755    0.216275
Genus:Oscillospira           -0.046737 0.186988    0.802851
Genus:Oxalobacter            -0.040277 0.103798    0.700102
Genus:Parabacteroides        -0.120946 0.179673    0.501633
Genus:Paraprevotella         -0.433873 0.162571  0.00862174
Genus:Peptococcus             0.026067 0.145719    0.858301
Genus:Phascolarctobacterium   0.337583 0.203523   0.0987132
Genus:Prevotella              0.185025 0.222140    0.406087
Genus:RFN20                  -0.165147 0.143872    0.260735
Genus:Roseburia              -0.054677 0.183310    0.765809
Genus:Ruminococcus           -0.080267 0.178313    0.653058
Genus:SMB53                   0.197982 0.125545    0.120433
Genus:Slackia                 0.033319 0.141798    0.814666
Genus:Streptococcus          -0.298587 0.161266    0.066594
Genus:Succinivibrio          -0.047282 0.254380    0.852937
Genus:Sutterella              0.130576 0.224193    0.560929
Genus:Turicibacter            0.167695 0.137266    0.224949
Genus:[Prevotella]            0.006855 0.211977    0.974246
Genus:[Ruminococcus]          0.042429 0.151702    0.779983
Genus:p-75-a5                -0.255593 0.122770   0.0424907
Kingdom:Bacteria             -0.005745 0.125762    0.963678
Order:Bacteroidales           0.440987 0.203357   0.0316045
Order:Clostridiales           0.138829 0.182497    0.447615
Order:ML615J-28              -0.834016 0.107806 1.56858e-08
Order:RF32                    0.004656 0.131689    0.972049
Order:RF39                    0.325774 0.199471    0.104795
Order:YS2                    -0.242989 0.166680    0.149782
Species:A.indistinctus       -0.202646 0.147149    0.171094
Species:A.massiliensis       -0.040608 0.129564    0.755876
Species:A.muciniphila        -0.124450 0.190040    0.514903
Species:A.onderdonkii        -0.227607 0.126254   0.0782771
Species:A.putredinis         -0.102375 0.159464    0.522527
Species:B.adolescentis       -0.029012 0.177657    0.870702
Species:B.caccae             -0.444639 0.132048  0.00124459
Species:B.crossotus           0.036236 0.151844    0.812184
Species:B.eggerthii          -0.421355 0.124354  0.00183484
Species:B.fragilis           -0.439335 0.134360  0.00177163
Species:B.obeum              -0.155948 0.150326    0.300768
Species:B.ovatus             -0.435916 0.175268   0.0139801
Species:B.p-1630-c5          -0.048499 0.129234    0.708461
Species:B.producta           -0.119796 0.141777    0.400479
Species:B.pullicaecorum       0.097160 0.114288    0.398746
Species:B.uniformis          -0.639743 0.205134   0.0021266
Species:C.aerofaciens        -0.208274 0.190570    0.275957
Species:C.catus               0.000058 0.117659    0.999605
Species:C.celatum             0.076849 0.164037    0.640348
Species:C.citroniae          -0.119867 0.110430    0.285355
Species:C.eutactus           -0.415759 0.163956   0.0124615
Species:C.ramosum            -0.382114 0.107832  0.00158234
Species:C.spiroforme          0.534242 0.119891 6.57516e-05
Species:D.D168               -0.022830 0.113119    0.841291
Species:D.formicigenerans     0.106888 0.142014    0.452526
Species:E.biforme             0.212613 0.161789     0.19032
Species:E.cylindroides       -0.688637 0.130148 4.11712e-06
Species:E.dolichum           -0.337123 0.125768   0.0108108
Species:F.prausnitzii         0.054892 0.162449    0.735744
Species:G.formicilis         -0.019232 0.145163    0.894721
Species:H.parainfluenzae      0.179041 0.138939     0.20346
Species:P.copri               0.295056 0.328705    0.370529
Species:P.distasonis         -0.062142 0.119868     0.60604
Species:P.stercorea          -0.004701 0.202051     0.98147
Species:R.bromii             -0.186739 0.165958     0.26238
Species:R.callidus           -0.419843 0.131144  0.00176127
Species:R.faecis             -0.196211 0.146399    0.181587
Species:R.flavefaciens        0.121140 0.114403    0.297835
Species:R.gnavus              0.055323 0.145999    0.705105
Species:R.torques             0.249202 0.117260   0.0376282
Species:V.dispar              0.195628 0.110342   0.0884282
Species:V.parvula            -0.296107 0.107048   0.0105112
')
k <- match(ref_status$taxon, same$feature)
status_diff <- c(
  lfc = max(abs(same$log_fc[k] - ref_status$lfc)),
  se  = max(abs(same$se[k] - ref_status$se) / ref_status$se),
  p   = max(abs(same$p_value[k] - ref_status$p) / ref_status$p) )
status_diff
#>          lfc           se            p 
#> 4.850003e-07 4.780724e-06 4.125688e-06
table(mieco = same$p_value[k] < 0.05, ANCOMBC = ref_status$p < 0.05)
#>        ANCOMBC
#> mieco   FALSE TRUE
#>   FALSE    83    0
#>   TRUE      0   36
```

The fold changes agree to 5e-07, the standard errors and p-values to a
relative 5e-06, and the same taxa have p \< 0.05. The EM that estimates
the bias stops at its limit of 100 iterations for every covariate here,
which is where mieco’s own tests find differences of this size between
ANCOMBC and mieco (their Nelder-Mead minimisers differ slightly):

``` r

attr(fit_same, 'n_iters')
#> (Intercept)    statussc  abx_useyes 
#>         100         100         100
```

The sensitivity analysis (`passed_ss`) is not compared: ANCOMBC 2.4.0
scored it differently (p-values over pseudocounts 0.01 to 0.5), and
mieco follows ANCOMBC 2.10.1 and later (the whole fit at pseudocounts
0.1, 0.5 and 1). The paper did not filter on it.

### Against the published result

The authors’ own call, `tax_level = 'Species'`, gives other numbers (the
reference script reproduces the authors’ saved result to 1e-9). With
`tax_level`, ANCOMBC 2.4.0 does something that aggregating first
doesn’t: it estimates each sample’s sampling fraction (the bias that
ANCOM-BC corrects) from the **ASV** table, after the same prevalence
filter, and chooses the samples by `lib_cut` on that table; then it fits
the **species** table with those sampling fractions. mieco’s
[`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md) takes
one table, and estimates the sampling fractions from the taxa it tests.

With the authors’ 236 samples:

``` r

asv_core <- asv[, colMeans(asv > 0) >= 0.1]
dim(asv_core)
#> [1] 241 370
samples <- rownames(asv_core)[rowSums(asv_core) >= 1000]
m <- meta[samples, ]
m$status <- factor(m$status, levels = c('nc', 'sc'))

fit_status <- ancombc2(x_sp[samples, ], ~ status + abx_use, m, p_adjust = 'BY')
st <- fit_status[fit_status$covariate == 'statussc', ]
```

``` r

plot(fit_status, 'statussc')
#> Plotting with plot_volcano(). Also available for this object: plot_effect(), plot_ma(), plot_forest(), plot_rank().
```

![](case_human_macs_hiv_files/figure-html/ancombc-volcano-1.png)

The volcano plot’s subtitle counts the taxa robust to the pseudocount:
none of the 15. mieco’s sensitivity analysis refits the whole model with
0.1, 0.5 and 1 added to every count, which turns the many zeros of these
taxa from missing values into small counts; each of the decisions
changes in at least one of the refits. The paper did not use the
sensitivity filter, so the comparisons below don’t either.

The paper names nine species and genera that differ by HIV-1 status and
also follow the sexual exposure groups. Their p-values in the paper, and
the coefficients and p-values in the authors’ result file, against
mieco:

``` r

status_pub <- read.table(header = TRUE, text = '
taxon                    paper_p  lfc        p
Species:A.muciniphila    0.043   -0.3718620  4.335843e-02
Species:B.caccae         0.043   -0.5026284  1.368037e-04
Species:B.fragilis       0.001   -0.3243738  1.443271e-02
Species:B.uniformis      0.006   -0.5487902  6.035026e-03
Genus:Bacteroides        0.001   -0.7753632  8.628422e-04
Genus:Butyricimonas      0.001   -0.4876095  1.430456e-03
Genus:Dehalobacterium    0.001    0.4817867  3.399664e-05
Genus:Methanobrevibacter 0.006    0.5473868  6.260506e-03
Genus:Odoribacter        0.013   -0.3812116  1.341219e-02
')
pub_by <- c('Family:Victivallaceae', 'Order:ML615J-28', 'Family:[Cerasicoccaceae]',
            'Genus:Methanosphaera', 'Species:B.eggerthii', 'Species:C.spiroforme',
            'Family:Peptococcaceae', 'Genus:Dehalobacterium', 'Species:E.cylindroides',
            'Species:B.caccae')   # BY-adjusted p <= 0.05 in the authors' result file
k <- match(status_pub$taxon, st$feature)
data.frame(taxon = status_pub$taxon, paper_p = status_pub$paper_p,
           published_lfc = status_pub$lfc, mieco_lfc = round(st$log_fc[k], 4),
           published_p = signif(status_pub$p, 2), mieco_p = signif(st$p_value[k], 2),
           published_BY = status_pub$taxon %in% pub_by, mieco_BY = st$reject[k])
#>                      taxon paper_p published_lfc mieco_lfc published_p mieco_p
#> 1    Species:A.muciniphila   0.043    -0.3718620   -0.3526     4.3e-02 0.06500
#> 2         Species:B.caccae   0.043    -0.5026284   -0.4522     1.4e-04 0.00110
#> 3       Species:B.fragilis   0.001    -0.3243738   -0.4456     1.4e-02 0.00160
#> 4      Species:B.uniformis   0.006    -0.5487902   -0.6698     6.0e-03 0.00140
#> 5        Genus:Bacteroides   0.001    -0.7753632   -0.8992     8.6e-04 0.00019
#> 6      Genus:Butyricimonas   0.001    -0.4876095   -0.5861     1.4e-03 0.00028
#> 7    Genus:Dehalobacterium   0.001     0.4817867    0.3423     3.4e-05 0.00400
#> 8 Genus:Methanobrevibacter   0.006     0.5473868    0.4615     6.3e-03 0.02400
#> 9        Genus:Odoribacter   0.013    -0.3812116   -0.4946     1.3e-02 0.00200
#>   published_BY mieco_BY
#> 1        FALSE    FALSE
#> 2         TRUE     TRUE
#> 3        FALSE    FALSE
#> 4        FALSE    FALSE
#> 5        FALSE     TRUE
#> 6        FALSE     TRUE
#> 7         TRUE    FALSE
#> 8        FALSE    FALSE
#> 9        FALSE    FALSE
```

(The paper prints `p < 0.001`, entered as 0.001 here, for four taxa. Its
0.043 for *B. caccae* and `< 0.001` for *B. fragilis* don’t match the
authors’ result file, 1.4e-4 and 0.014; they look like slips in the
text.)

For most of these taxa mieco’s fold change is about 0.11 lower. That is
the difference between the two estimates of the status coefficient’s
bias (`delta_em`), which is subtracted from every taxon’s coefficient:
ANCOMBC estimated it from the ASVs, mieco from the species. The sampling
fractions differ too, which moves each taxon a little more. Given the
same ASV table, mieco’s estimates are ANCOMBC’s:

``` r

fit_asv <- ancombc2(asv_core[samples, ], ~ status + abx_use, m,
                    p_adjust = 'BY', sensitivity = FALSE)
ref_bias <- cbind(        # reference: ANCOMBC 2.4.0, tax_level = 'Species'
  delta_em  = c(0.05512679313, -0.15359211342, 0.04677279622),
  delta_wls = c(0.05254580475, -0.09357455937, 0.07554969988) )
bias_cmp <- cbind(ref_bias, attr(fit_asv, 'bias')[, c('delta_em', 'delta_wls')])
colnames(bias_cmp) <- c('ANCOMBC_em', 'ANCOMBC_wls', 'mieco_em', 'mieco_wls')
bias_cmp
#>              ANCOMBC_em ANCOMBC_wls   mieco_em   mieco_wls
#> (Intercept)  0.05512679  0.05254580  0.0551268  0.05254580
#> statussc    -0.15359211 -0.09357456 -0.1535921 -0.09357458
#> abx_useyes   0.04677280  0.07554970  0.0467728  0.07554969
attr(fit_status, 'bias')[, 'delta_em']   # mieco, from the species table
#>  (Intercept)     statussc   abx_useyes 
#>  0.007424022 -0.039465570  0.066258479
```

mieco has no option to use those sampling fractions for the species
table. The last step of ANCOM-BC2 is a least-squares fit, though, which
base R can do: each sample’s log counts, centred per taxon over the
nonzero values, minus mieco’s ASV-based sampling fraction, regressed on
the design. This gives the authors’ fold changes:

``` r

y <- log(x_sp[samples, ])
y[is.infinite(y)] <- NA
y <- sweep(y, 2, colMeans(y, na.rm = TRUE))
y <- y - attr(fit_asv, 'sample_fractions')[rownames(y)]
X <- model.matrix(~ status + abx_use, m)
refit <- apply(y, 2, function (v) {
  ok <- !is.na(v)
  qr.coef(qr(X[ok, ]), v[ok])[['statussc']]
})
cbind(published = status_pub$lfc, refit = refit[status_pub$taxon])
#>                           published      refit
#> Species:A.muciniphila    -0.3718620 -0.3718620
#> Species:B.caccae         -0.5026284 -0.5026284
#> Species:B.fragilis       -0.3243738 -0.3243737
#> Species:B.uniformis      -0.5487902 -0.5487902
#> Genus:Bacteroides        -0.7753632 -0.7753632
#> Genus:Butyricimonas      -0.4876095 -0.4876094
#> Genus:Dehalobacterium     0.4817867  0.4817867
#> Genus:Methanobrevibacter  0.5473868  0.5473869
#> Genus:Odoribacter        -0.3812116 -0.3812115
max(abs(refit[status_pub$taxon] - status_pub$lfc))
#> [1] 6.604439e-08
```

So mieco computes what ANCOMBC computes, and the published result
differs from mieco’s only in where the sampling fractions come from.
Neither choice is wrong, but they are different analyses: one estimates
the bias from 370 ASVs, the other from 119 species and higher taxa. Here
the choice matters for the conclusions:

``` r

gs <- grepl('^(Species|Genus):', st$feature)
rbind(published = c(p_genus_species = 30, p_all = 38, BY = 10),
      mieco     = c(sum(gs & st$p_value < 0.05), sum(st$p_value < 0.05), sum(st$reject)))
#>           p_genus_species p_all BY
#> published              30    38 10
#> mieco                  26    35 15
table(published_BY = st$feature %in% pub_by, mieco_BY = st$reject)
#>             mieco_BY
#> published_BY FALSE TRUE
#>        FALSE   103    6
#>        TRUE      1    9
by_cmp <- st[st$feature %in% pub_by | st$reject, c('feature', 'log_fc', 'p_adjusted', 'reject')]
by_cmp$published_BY <- by_cmp$feature %in% pub_by
by_cmp[order(by_cmp$p_adjusted), ]
#>                      feature     log_fc   p_adjusted reject published_BY
#> 311    Family:Victivallaceae  1.3206985 3.659087e-10   TRUE         TRUE
#> 350          Order:ML615J-28 -0.8401817 4.948511e-06   TRUE         TRUE
#> 5       Genus:Methanosphaera -0.7704759 1.598155e-04   TRUE         TRUE
#> 209    Family:Peptococcaceae -0.6980405 1.598155e-04   TRUE         TRUE
#> 353 Family:[Cerasicoccaceae]  0.7422984 1.598155e-04   TRUE         TRUE
#> 47       Species:B.eggerthii -0.7033400 1.875188e-04   TRUE         TRUE
#> 275   Species:E.cylindroides -0.6938622 3.741825e-04   TRUE         TRUE
#> 152       Genus:Anaerostipes -0.5583395 2.683031e-03   TRUE        FALSE
#> 293     Species:C.spiroforme  0.5269187 6.235645e-03   TRUE         TRUE
#> 59         Genus:Bacteroides -0.8992038 1.239528e-02   TRUE        FALSE
#> 29       Genus:Butyricimonas -0.5860795 1.555114e-02   TRUE        FALSE
#> 98      Family:Rikenellaceae -0.6300340 1.555114e-02   TRUE        FALSE
#> 326          Genus:Bilophila -0.5859311 1.555114e-02   TRUE        FALSE
#> 95           Genus:Alistipes -0.4474016 4.057242e-02   TRUE        FALSE
#> 44          Species:B.caccae -0.4521526 4.767370e-02   TRUE         TRUE
#> 140    Genus:Dehalobacterium  0.3422861 1.163718e-01  FALSE         TRUE
```

(The paper’s Figure 4b shows the 30 genus- and species-level taxa with
an unadjusted p \< 0.05.) Of the authors’ ten taxa that pass the BY
adjustment, mieco finds 9, and 6 more. The strongest signals
(*Victivallaceae*, ML615J-28, *Methanosphaera*) don’t depend on where
the bias is estimated; the taxa near the thresholds, such as *A.
muciniphila* and *Dehalobacterium*, do.

## ANCOM-BC2 trend test across the exposure groups

The paper’s main differential abundance result (its Figure 4a) is a
trend test: which taxa rise, or fall, steadily from G1 to G4, adjusting
for antibiotic use. First, ANCOMBC’s `struc_zero = TRUE, neg_lb = TRUE`
leaves out the taxa that look absent from a group (no reads there, or a
prevalence whose 95% lower bound is at or below zero).
[`structural_zeros()`](https://cmmr.github.io/mieco/reference/structural_zeros.md)
computes the same, on all 241 samples:

``` r

sz <- structural_zeros(sp2, meta$group1[keep], neg_lb = TRUE)
absent <- rownames(sz)[apply(sz, 1, any)]
intersect(absent, colnames(x_sp))
#>  [1] "Genus:Methanosphaera"  "Species:B.eggerthii"   "Genus:Alistipes"      
#>  [4] "Genus:Christensenella" "Family:Peptococcaceae" "Species:V.dispar"     
#>  [7] "Species:E.dolichum"    "Species:C.ramosum"     "Species:C.spiroforme" 
#> [10] "Order:RF32"
```

These ten taxa are the ones missing from the authors’ result, which has
109. (For HIV-1 status, no taxon that passes the prevalence filter is a
structural zero.) ANCOMBC drops them after it has estimated the bias:
the bias comes from all 119 taxa, and the 109 others are fitted with it.
mieco fits the table it is given, so the same is done here by fitting
all 119 and leaving the ten out of the result. (Dropping them first,
which
[`structural_zeros()`](https://cmmr.github.io/mieco/reference/structural_zeros.md)’s
help suggests, gives other estimates of the bias, as shown below.)

The authors tested two patterns, increasing and decreasing, each with G4
as the node; this is
[`ancombc_trend()`](https://cmmr.github.io/mieco/reference/ancombc_global.md)’s
default. They used 1,000 bootstrap draws for the null distribution.

### Against ANCOMBC on the same table

As for HIV-1 status, the reference script first ran ANCOMBC on the
aggregated table, so that both programs see the same data (237 samples):

``` r

m_sp$group1 <- factor(m_sp$group1)
fit_group_same <- ancombc2(x_sp[rownames(m_sp), ], ~ group1 + abx_use, m_sp,
                           term = 'group1', p_adjust = 'BY')
trend_same <- ancombc_trend(fit_group_same, n_bootstraps = 1000, seed = 123)
trend_same <- trend_same[!trend_same$feature %in% absent, ]
nrow(trend_same)
#> [1] 109
```

The biases, against those of ANCOMBC’s run, and those mieco estimates
when the ten taxa are dropped first:

``` r

ref_same_bias <- c(   # reference: ANCOMBC 2.4.0, tax_level = NULL, delta_em
  0.13210738100, 0.03041704564, -0.17023822562, -0.26798465627, 0.05182623715)
fit_dropped <- ancombc2(x_sp[rownames(m_sp), setdiff(colnames(x_sp), absent)],
                        ~ group1 + abx_use, m_sp, term = 'group1', sensitivity = FALSE)
cbind(ANCOMBC = ref_same_bias,
      mieco_119 = attr(fit_group_same, 'bias')[, 'delta_em'],
      mieco_109 = attr(fit_dropped, 'bias')[, 'delta_em'])
#>                 ANCOMBC   mieco_119   mieco_109
#> (Intercept)  0.13210738  0.13210739  0.13595639
#> group1g2     0.03041705  0.03041705  0.02135507
#> group1g3    -0.17023823 -0.17023823 -0.17024113
#> group1g4    -0.26798466 -0.26798466 -0.25077039
#> abx_useyes   0.05182624  0.05182623  0.06993591
```

mieco’s fit of the 119 taxa has ANCOMBC’s biases; the fit of the 109
alone differs by up to 0.018, enough to move W by a few hundredths
(below).

ANCOMBC’s trend statistic W and p-values, for all 109 taxa (with 100
null draws, not 1,000, to keep the reference run to 20 minutes on 4
cores; W doesn’t depend on the number of draws):

``` r

ref_trend <- read.table(col.names = c('taxon', 'W', 'p'), text = '
Family:Christensenellaceae   1.243046 0.000
Family:Clostridiaceae        0.653457 0.180
Family:Coriobacteriaceae     0.145751 0.920
Family:Desulfovibrionaceae   0.950433 0.010
Family:Enterobacteriaceae    0.572521 0.200
Family:Erysipelotrichaceae   0.646478 0.110
Family:Fusobacteriaceae      1.539148 0.000
Family:Lachnospiraceae       0.031501 1.000
Family:Peptostreptococcaceae 0.249221 0.620
Family:Prevotellaceae        0.418234 0.270
Family:Rikenellaceae         0.633293 0.070
Family:Ruminococcaceae       0.680901 0.050
Family:S24-7                 0.126459 0.930
Family:Victivallaceae        0.641387 0.080
Family:[Barnesiellaceae]     0.570372 0.120
Family:[Cerasicoccaceae]     0.861916 0.000
Family:[Mogibacteriaceae]    0.487929 0.110
Family:[Paraprevotellaceae]  0.213993 0.740
Genus:02d06                  0.246822 0.710
Genus:Acidaminococcus        0.423892 0.430
Genus:Actinomyces            0.394436 0.340
Genus:Anaerostipes           0.375282 0.350
Genus:Anaerotruncus          0.534225 0.150
Genus:Anaerovibrio           0.931166 0.010
Genus:Bacteroides            1.236802 0.000
Genus:Bifidobacterium        1.051980 0.010
Genus:Bilophila              0.289624 0.560
Genus:Blautia                0.069700 0.990
Genus:Bulleidia              0.547915 0.080
Genus:Butyricimonas          0.557092 0.120
Genus:Butyrivibrio           0.470696 0.230
Genus:Catenibacterium        0.166142 0.830
Genus:Clostridium            0.611042 0.060
Genus:Coprococcus            0.094340 0.950
Genus:Dehalobacterium        0.997350 0.000
Genus:Desulfovibrio          0.437480 0.300
Genus:Dialister              0.956255 0.040
Genus:Dorea                  0.228308 0.570
Genus:Holdemania             0.206471 0.700
Genus:Lachnobacterium        0.554995 0.100
Genus:Lachnospira            0.699470 0.050
Genus:Megasphaera            0.972510 0.030
Genus:Methanobrevibacter     0.997150 0.010
Genus:Mitsuokella            0.253495 0.610
Genus:Mogibacterium          0.407582 0.300
Genus:Odoribacter            0.641613 0.030
Genus:Oribacterium           0.577355 0.150
Genus:Oscillospira           0.500694 0.190
Genus:Oxalobacter            0.284537 0.530
Genus:Parabacteroides        0.318968 0.430
Genus:Paraprevotella         0.616624 0.120
Genus:Peptococcus            0.312912 0.510
Genus:Phascolarctobacterium  0.423213 0.370
Genus:Prevotella             0.605168 0.210
Genus:RFN20                  1.049147 0.000
Genus:Roseburia              0.280069 0.520
Genus:Ruminococcus           0.133616 0.900
Genus:SMB53                  0.213025 0.690
Genus:Slackia                0.214736 0.640
Genus:Streptococcus          0.310683 0.550
Genus:Succinivibrio          1.057104 0.040
Genus:Sutterella             0.502300 0.340
Genus:Turicibacter           0.660970 0.050
Genus:[Prevotella]           0.261604 0.600
Genus:[Ruminococcus]         0.112231 0.940
Genus:p-75-a5                0.267608 0.670
Kingdom:Bacteria             0.141237 0.890
Order:Bacteroidales          0.810995 0.040
Order:Clostridiales          0.605431 0.080
Order:ML615J-28              0.644869 0.110
Order:RF39                   0.502972 0.270
Order:YS2                    0.975962 0.010
Species:A.indistinctus       0.293282 0.430
Species:A.massiliensis       0.742469 0.040
Species:A.muciniphila        0.984639 0.030
Species:A.onderdonkii        0.720048 0.050
Species:A.putredinis         0.661969 0.050
Species:B.adolescentis       0.636570 0.100
Species:B.caccae             0.563454 0.170
Species:B.crossotus          0.511326 0.220
Species:B.fragilis           0.863281 0.040
Species:B.obeum              0.068987 0.990
Species:B.ovatus             0.368304 0.370
Species:B.p-1630-c5          0.233014 0.590
Species:B.producta           0.106437 0.960
Species:B.pullicaecorum      0.402712 0.310
Species:B.uniformis          0.904458 0.000
Species:C.aerofaciens        0.108539 0.940
Species:C.catus              0.034763 1.000
Species:C.celatum            0.998907 0.000
Species:C.citroniae          0.322066 0.500
Species:C.eutactus           0.183815 0.760
Species:D.D168               0.371548 0.340
Species:D.formicigenerans    0.286970 0.330
Species:E.biforme            0.194690 0.700
Species:E.cylindroides       0.419729 0.320
Species:F.prausnitzii        0.255636 0.480
Species:G.formicilis         0.117174 0.910
Species:H.parainfluenzae     0.232393 0.690
Species:P.copri              1.066722 0.080
Species:P.distasonis         0.505352 0.170
Species:P.stercorea          0.249406 0.770
Species:R.bromii             0.313378 0.360
Species:R.callidus           0.316899 0.480
Species:R.faecis             0.102724 0.900
Species:R.flavefaciens       0.308110 0.520
Species:R.gnavus             0.134393 0.770
Species:R.torques            0.165519 0.840
Species:V.parvula            0.537393 0.180
')
k <- match(ref_trend$taxon, trend_same$feature)
trend_w_diff <- max(abs(trend_same$w[k] - ref_trend$W))
trend_w_diff
#> [1] 0.0007273985
table(mieco = trend_same$p_value[k] < 0.05, ANCOMBC = ref_trend$p < 0.05)
#>        ANCOMBC
#> mieco   FALSE TRUE
#>   FALSE    86    2
#>   TRUE      2   19
```

``` r

plot(ref_trend$p, trend_same$p_value[k], xlab = 'ANCOMBC 2.4.0 (100 null draws)',
     ylab = 'mieco (1,000 bootstrap draws)', main = 'Trend test p-values, same table',
     pch = 16, col = '#00000080')
abline(0, 1, col = 'grey')
```

![](case_human_macs_hiv_files/figure-html/trend-p-plot-1.png)

W agrees to 7e-04. What is left comes from `var_quantile`: the small
variance added to every taxon’s is the 5% quantile over the taxa fitted,
119 in mieco’s fit and 109 in ANCOMBC’s. (ANCOMBC finds the constrained
estimates with the CVXR solver, mieco solves the small quadratic
programs exactly.) The p-values come from different random null draws,
100 of them in the reference, and agree as well as that allows. The
BY-adjusted p-values are not compared, as mieco’s are adjusted over 119
taxa.

### Against the published result

With the authors’ 236 samples:

``` r

m$group1 <- factor(m$group1)
fit_group <- ancombc2(x_sp[samples, ], ~ group1 + abx_use, m,
                      term = 'group1', p_adjust = 'BY')
trend <- ancombc_trend(fit_group, n_bootstraps = 1000, seed = 123)
trend <- trend[!trend$feature %in% absent, ]
trend$p_adjusted <- p.adjust(trend$p_value, 'BY')   # over the 109, as ANCOMBC
trend$reject <- trend$p_adjusted <= 0.05
trend[order(trend$p_value), ][1:10, ]
#> # A data.frame: 10 × 8
#> # ANCOM-BC2 trend test
#>     feature                    pattern        w p_value p_adjusted reject
#>     <chr>                      <chr>      <dbl>   <dbl>      <dbl>  <lgl>
#> 20  Genus:Bacteroides          decreasing 1.24    0          0       TRUE
#> 103 Family:Fusobacteriaceae    decreasing 1.54    0          0       TRUE
#> 41  Family:Christensenellaceae increasing 1.24    0.002      0.383  FALSE
#> 5   Genus:Bifidobacterium      decreasing 1.04    0.003      0.431  FALSE
#> 47  Genus:Dehalobacterium      increasing 0.998   0.006      0.575  FALSE
#> 43  Species:C.celatum          increasing 1       0.007      0.575  FALSE
#> 112 Family:Desulfovibrionaceae increasing 0.951   0.007      0.575  FALSE
#> 102 Genus:RFN20                increasing 1.05    0.012      0.862  FALSE
#> 84  Genus:Anaerovibrio         decreasing 0.933   0.015      0.862  FALSE
#> 35  Order:YS2                  increasing 0.984   0.016      0.862  FALSE
#> # … 2 more columns: passed_ss <lgl>, reject_robust <lgl>
#> # Attributes: method, groups, alpha, p_adjust, n_bootstraps, seed,
#> #   sensitivity, patterns, nodes, coef
```

The paper reports the genus- and species-level taxa with an unadjusted
p-value below 0.05 (20 of them), and highlights the three that remain
significant after Benjamini-Yekutieli adjustment (*B. uniformis*,
*Bacteroides* and *Bifidobacterium*). The p-values are in the paper’s
text; W, the test statistic, is from the authors’ result file. (The
reference script reran the authors’ call and reproduced their saved
estimates to 2e-9, but without the trend test: ANCOMBC 2.4.0 solves a
small CVXR problem for every taxon, pattern and null draw, which with
1,000 draws would take about ten hours.)

``` r

trend_pub <- read.table(header = TRUE, text = '
taxon                    pattern     W          p
Species:A.muciniphila    decreasing  1.2617245  0.001
Species:A.onderdonkii    decreasing  0.9358203  0.007
Genus:Anaerovibrio       decreasing  0.9040192  0.009
Species:B.adolescentis   decreasing  0.8990999  0.021
Species:B.caccae         decreasing  0.7862926  0.030
Species:B.fragilis       decreasing  0.8491864  0.026
Species:B.uniformis      decreasing  1.0535069  0.000
Genus:Bacteroides        decreasing  1.3972676  0.000
Genus:Bifidobacterium    decreasing  1.2768939  0.000
Genus:Butyricimonas      decreasing  0.7543569  0.034
Species:C.celatum        increasing  0.8429956  0.018
Genus:Dehalobacterium    increasing  0.8330418  0.013
Genus:Lachnobacterium    decreasing  0.7695167  0.029
Genus:Lachnospira        decreasing  0.8945345  0.006
Genus:Megasphaera        decreasing  1.0990921  0.006
Genus:Methanobrevibacter increasing  0.9574910  0.016
Genus:Odoribacter        decreasing  0.8143802  0.015
Genus:Paraprevotella     decreasing  0.8435218  0.020
Genus:RFN20              increasing  0.8915581  0.021
Genus:Succinivibrio      decreasing  1.0281661  0.024
')
pub_trend_by <- c('Species:B.uniformis', 'Genus:Bacteroides', 'Genus:Bifidobacterium')
k <- match(trend_pub$taxon, trend$feature)
data.frame(taxon = trend_pub$taxon, published_pattern = trend_pub$pattern,
           mieco_pattern = trend$pattern[k],
           published_W = round(trend_pub$W, 3), mieco_W = round(trend$w[k], 3),
           published_p = trend_pub$p, mieco_p = trend$p_value[k])
#>                       taxon published_pattern mieco_pattern published_W mieco_W
#> 1     Species:A.muciniphila        decreasing    decreasing       1.262   0.948
#> 2     Species:A.onderdonkii        decreasing    decreasing       0.936   0.713
#> 3        Genus:Anaerovibrio        decreasing    decreasing       0.904   0.933
#> 4    Species:B.adolescentis        decreasing    decreasing       0.899   0.630
#> 5          Species:B.caccae        decreasing    decreasing       0.786   0.555
#> 6        Species:B.fragilis        decreasing    decreasing       0.849   0.862
#> 7       Species:B.uniformis        decreasing    decreasing       1.054   0.905
#> 8         Genus:Bacteroides        decreasing    decreasing       1.397   1.237
#> 9     Genus:Bifidobacterium        decreasing    decreasing       1.277   1.044
#> 10      Genus:Butyricimonas        decreasing    decreasing       0.754   0.557
#> 11        Species:C.celatum        increasing    increasing       0.843   1.000
#> 12    Genus:Dehalobacterium        increasing    increasing       0.833   0.998
#> 13    Genus:Lachnobacterium        decreasing    decreasing       0.770   0.553
#> 14        Genus:Lachnospira        decreasing    decreasing       0.895   0.699
#> 15        Genus:Megasphaera        decreasing    decreasing       1.099   0.970
#> 16 Genus:Methanobrevibacter        increasing    increasing       0.957   0.972
#> 17        Genus:Odoribacter        decreasing    decreasing       0.814   0.641
#> 18     Genus:Paraprevotella        decreasing    decreasing       0.844   0.612
#> 19              Genus:RFN20        increasing    increasing       0.892   1.049
#> 20      Genus:Succinivibrio        decreasing    decreasing       1.028   1.058
#>    published_p mieco_p
#> 1        0.001   0.027
#> 2        0.007   0.061
#> 3        0.009   0.015
#> 4        0.021   0.130
#> 5        0.030   0.140
#> 6        0.026   0.025
#> 7        0.000   0.020
#> 8        0.000   0.000
#> 9        0.000   0.003
#> 10       0.034   0.115
#> 11       0.018   0.007
#> 12       0.013   0.006
#> 13       0.029   0.142
#> 14       0.006   0.049
#> 15       0.006   0.023
#> 16       0.016   0.019
#> 17       0.015   0.071
#> 18       0.020   0.118
#> 19       0.021   0.012
#> 20       0.024   0.020
```

``` r

gs <- grepl('^(Species|Genus):', trend$feature)
rbind(published = c(p_genus_species = 20, BY = 3),
      mieco     = c(sum(gs & trend$p_value < 0.05), sum(gs & trend$reject)))
#>           p_genus_species BY
#> published              20  3
#> mieco                  15  1
table(published = trend$feature[gs] %in% trend_pub$taxon,
      mieco = trend$p_value[gs] < 0.05)
#>          mieco
#> published FALSE TRUE
#>     FALSE    63    2
#>     TRUE      7   13
trend[gs & trend$reject, c('feature', 'pattern', 'w', 'p_adjusted')]
#>              feature    pattern       w p_adjusted
#> 20 Genus:Bacteroides decreasing 1.23651          0
```

Every one of the 20 published taxa has the same direction in mieco, and
13 of them have p \< 0.05, as do 2 other genera or species. Of the three
that pass the BY adjustment in the paper, mieco keeps *Bacteroides*. The
pattern of the differences is the one seen for HIV-1 status: most
falling taxa have a smaller W in mieco, and the rising ones a larger W,
because each group’s coefficients are shifted by a different estimated
bias, from the species here and from the ASVs in the paper:

``` r

ref_primary_bias <- c(   # reference: ANCOMBC 2.4.0, tax_level = 'Species', delta_em
  0.03896768404, -0.05047246968, -0.19981628847, -0.08692648667, 0.07435819486)
cbind(ANCOMBC_asv = ref_primary_bias, mieco_species = attr(fit_group, 'bias')[, 'delta_em'])
#>             ANCOMBC_asv mieco_species
#> (Intercept)  0.03896768    0.12830532
#> group1g2    -0.05047247    0.05749534
#> group1g3    -0.19981629   -0.17022378
#> group1g4    -0.08692649   -0.26721907
#> abx_useyes   0.07435819    0.04854337
```

The bias is subtracted from every taxon’s coefficient, so mieco’s bias
for G4, more negative by 0.18, makes every G4 coefficient larger by as
much. G4 is the end of both patterns, so this weakens the falling trends
and strengthens the rising ones.

## Summary

| Analysis | Published | mieco |
|:---|:---|:---|
| Samples, groups, reads | 243 samples, 13,073,544 reads | identical |
| Species table for diversity | 128 species | identical to `microbiome::aggregate_taxa()` |
| Alpha diversity | no group differences; antibiotics p = 0.04 for richness | same conclusions from mieco’s own rarefaction (antibiotics p = 0.1); identical to vegan and [`lm()`](https://rdrr.io/r/stats/lm.html) on the same subsample |
| Beta diversity | PCoA 68.1% and 8.1%; G1 vs G2, G3, G4: p = 0.66, 0.07, 0.09 | 68.1% and 8.0%; p = 0.671, 0.07, 0.094; F and R² identical to vegan on the same subsample |
| ANCOM-BC2, HIV-1 status | 10 taxa after BY adjustment | identical to ANCOMBC 2.4.0 on the same table; the published estimates use sampling fractions from the ASVs, which mieco reproduces (bias to 1e-7) but can’t apply to the species table; 15 taxa after BY adjustment, 9 of them the authors’ |
| ANCOM-BC2 trend test | 20 genera and species with p \< 0.05, 3 after BY | W within 7e-04 of ANCOMBC 2.4.0 on the same table; with the species-based sampling fractions, 13 of the 20, all in the same direction, 1 after BY |
| CLME trend tests | not significant | not in mieco |

**What mieco can’t do here.** ANCOMBC’s `tax_level` estimates the
sampling fractions from one table (the ASVs) and tests another (the
species). mieco’s
[`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md)
estimates them from the table it tests, and its documentation suggests
aggregating first in place of `tax_level`. For these data the two give
fold changes about 0.1 apart and different lists of significant taxa, so
aggregating first does not reproduce an analysis made with `tax_level`.
A way to fit one table with the sampling fractions of another, as the
base R refit above does, would close the gap.

In the same way, ANCOMBC estimates the bias before it drops the
structural zeros, from all the taxa that pass `prv_cut`. With mieco the
user drops them, and if that is done before the fit, as
[`structural_zeros()`](https://cmmr.github.io/mieco/reference/structural_zeros.md)’s
help suggests, the bias is estimated from fewer taxa than ANCOMBC uses.
Fitting all the taxa and dropping the structural zeros from the result,
as above, matches ANCOMBC, apart from the `var_quantile` term and the
multiple-testing adjustment, which then run over the larger set.

The paper’s other analyses (cytokines, mediation analysis, SECOM
correlation networks) were not attempted.

## Checks

The deterministic agreements above, as assertions (the page fails to
build if any of them breaks):

``` r

stopifnot(
  all.equal(data_check$published, data_check$mieco),
  all.equal(mieco_sp, ref_sp),
  all.equal(unname(colSums(adiv[, 1:2])), unname(ref_sums), tolerance = 1e-12),
  all.equal(alm$estimate[match(paste(ref_exact$metric, ref_exact$covariate),
                               paste(alm$metric, alm$covariate))],
            ref_exact$estimate, tolerance = 1e-6),
  all.equal(alm$se[match(paste(ref_exact$metric, ref_exact$covariate),
                         paste(alm$metric, alm$covariate))],
            ref_exact$se, tolerance = 1e-6),
  all.equal(mieco_beta$F, ref_beta$F, tolerance = 1e-7),
  all.equal(mieco_beta$R2, ref_beta$R2, tolerance = 1e-7),
  all.equal(unname(100 * attr(ord, 'prop')[1:3]), ref_prop, tolerance = 1e-9),
  status_diff[['lfc']] < 1e-5,
  status_diff[['se']] < 1e-4,
  status_diff[['p']] < 1e-4,
  all.equal(unname(bias_cmp[, 'mieco_em']), unname(bias_cmp[, 'ANCOMBC_em']), tolerance = 1e-6),
  all.equal(unname(bias_cmp[, 'mieco_wls']), unname(bias_cmp[, 'ANCOMBC_wls']), tolerance = 1e-6),
  max(abs(refit[status_pub$taxon] - status_pub$lfc)) < 1e-6,
  trend_w_diff < 2e-3,
  all.equal(unname(attr(fit_group_same, 'bias')[, 'delta_em']), ref_same_bias, tolerance = 1e-6)
)
```
