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
| [ANCOM-BC2, HIV-1 status](#status) | taxa that differ between men who did and did not become infected | yes: the authors’ result, with the bias estimated from the ASVs (`bias_counts`), and ANCOMBC 2.4.0’s on the species table alone |
| [ANCOM-BC2 trend test](#trend) | taxa that rise or fall from G1 to G4 | yes, to the bootstrap draws behind the p-values |
| [Trend tests of alpha diversity](#clme) | constrained linear models (CLME) | yes, to the rarefaction draw and the bootstrap draws; estimates and statistics exactly on the same draw |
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
#> # Attributes: method, n_samples, formula, term, by, conf_level, r_squared,
#> #   adj_r_squared, log_lik, n_params, aic, bic, values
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

### Trend tests across the exposure groups

The paper also asks whether richness or Shannon diversity rises, or
falls, from G1 to G4, with constrained linear models (CLME): the groups’
means are estimated under the constraint that they are in order, and a
residual bootstrap gives the p-value.
[`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md)
runs the same test. The groups’ order is that of the factor’s levels;
the paper tested the two directions separately, with CLME’s default
statistic, of likelihood-ratio type (`statistic = 'lrt'`).

``` r

adiv$group <- factor(adiv$group, levels = c('G1', 'G2', 'G3', 'G4'))
clme_test <- function (pattern, statistic = 'lrt')
  alpha_clme(adiv[, c('Observed', 'Shannon')], ~ group + abx_use, adiv, term = 'group',
             patterns = pattern, statistic = statistic, n_bootstraps = 10000)
up   <- clme_test('increasing')
down <- clme_test('decreasing')

ind <- function (res) tapply(sprintf('%.3f', attr(res, 'constraints')$p_value),
                             attr(res, 'constraints')$metric, paste, collapse = ', ')
clme_cmp <- data.frame(
  metric    = rep(c('Observed', 'Shannon'), 2),
  pattern   = rep(c('increasing', 'decreasing'), each = 2),
  published = c('0.793', '0.804', '0.121 (1, 0.189, 0.098)', '0.3 (1, 0.096, 0.326)'),
  mieco     = c(sprintf('%.3f', up$p_value), sprintf('%.3f (%s)', down$p_value, ind(down))) )
clme_cmp
#>     metric    pattern               published                       mieco
#> 1 Observed increasing                   0.793                       1.000
#> 2  Shannon increasing                   0.804                       1.000
#> 3 Observed decreasing 0.121 (1, 0.189, 0.098) 0.153 (1.000, 0.219, 0.120)
#> 4  Shannon decreasing   0.3 (1, 0.096, 0.326) 0.299 (1.000, 0.088, 0.333)

par(mfrow = c(1, 2))
plot(down, metric = 'Observed')
plot(down, metric = 'Shannon')
```

![](case_human_macs_hiv_files/figure-html/clme-1.png)

(In brackets, the tests of each step: G1 to G2, G2 to G3, G3 to G4.) No
trend is significant, as in the paper. The decreasing tests agree to the
rarefaction draw and the bootstrap draws. The increasing ones differ for
a reason: in both metrics the group means contradict an increase
everywhere, so the constrained estimate is a single mean for all four
groups, the statistic is 0, and the p-value is 1. CLME gets a statistic
of about 1e-29 there, from rounding, and its 0.79 to 0.81 is the share
of bootstrap samples whose rounding error is larger still. The
conclusion is the same.

**The same subsample.** CLME 2.0-13 on mieco’s rarefied table, its
iteration run until it no longer changes
(`em.eps = -1e10, em.iter = 2000`):

``` r

clme_ref <- data.frame(
  metric = c('Observed', 'Shannon'),
  G1  = c(22.450521176724, 1.22920044923), G2 = c(22.450521176724, 1.22920044923),
  G3  = c(22.204040446273, 1.19755167680), G4 = c(21.365373083359, 1.18817955787),
  lrt = c(0.960362020156, 3.26553764458e-06) )
clme_est  <- matrix(attr(down, 'means')$estimate, 2, byrow = TRUE)
clme_diff <- c(means     = max(abs(clme_est / as.matrix(clme_ref[, 2:5]) - 1)),
               statistic = max(abs(down$lrt / clme_ref$lrt - 1)))
clme_diff
#>        means    statistic 
#> 2.547518e-12 7.418510e-13
```

With its default settings CLME stops a little earlier (richness 22.449,
22.449, 22.202 and 21.363): its stopping rule counts the change of a
negative coefficient, here that of antibiotic use, as negative.

A remark on the statistic: CLME’s default does not hold its false
positive rate in small samples. Williams’ statistic does, so it is
[`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md)’s
default (see
[`?alpha_clme`](https://cmmr.github.io/mieco/reference/alpha_clme.md));
it changes nothing here:

``` r

clme_test('decreasing', 'williams')[, 1:4]
#>     metric    pattern         w p_value
#> 1 Observed decreasing 1.1372545  0.1973
#> 2  Shannon decreasing 0.8313296  0.3247
```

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
#> G1-G2 0.5168 0.004807 -0.4999 109    999   0.648      0.648
#> G1-G3 2.6274 0.019961  1.5796 131    999   0.070      0.070
#> G1-G4 2.4670 0.027270  1.4270  90    999   0.083      0.083
#> G2-G3 1.8688 0.014847  0.8682 126    999   0.129      0.129
#> G2-G4 2.0573 0.024187  1.0609  85    999   0.106      0.106
#> G3-G4 0.2199 0.002090 -0.7438 107    999   0.910      0.910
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
#> 3     p, G1 vs G2      0.66     0.657  0.648
#> 4     p, G1 vs G3      0.07     0.068  0.070
#> 5     p, G1 vs G4      0.09     0.088  0.083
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
its own permutations, are 0.129 and 0.648, 0.07, 0.083.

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

ANCOMBC filters the data before the fit; in mieco that is a step of its
own. The authors’ `prv_cut = 0.10` keeps the taxa present in at least
10% of the samples, `filter_features(prevalence = 0.1)`, and
`lib_cut = 1000` keeps the samples with at least 1,000 reads in those
taxa:

``` r

x_sp <- filter_features(sp2, prevalence = 0.1)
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
`tax_level`, ANCOMBC does something that aggregating first doesn’t: it
estimates the bias and each sample’s sampling fraction from the **ASV**
table, after the same prevalence filter, and chooses the samples by
`lib_cut` on that table; then it fits the **species** table with those
sampling fractions.
[`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md) does
the same when it is given the ASV table as `bias_counts`. With the
authors’ 236 samples:

``` r

asv_core <- filter_features(asv, prevalence = 0.1)
dim(asv_core)
#> [1] 241 370
samples <- rownames(asv_core)[rowSums(asv_core) >= 1000]
m <- meta[samples, ]
m$status <- factor(m$status, levels = c('nc', 'sc'))

fit_status <- ancombc2(x_sp[samples, ], ~ status + abx_use, m, p_adjust = 'BY',
                       bias_counts = asv_core[samples, ])
st <- fit_status[fit_status$covariate == 'statussc', ]
```

``` r

plot(fit_status, 'statussc')
#> Plotting with plot_volcano(). Also available for this object: plot_effect(), plot_ma(), plot_forest(), plot_rank().
```

![](case_human_macs_hiv_files/figure-html/ancombc-volcano-1.png)

The volcano plot’s subtitle counts the taxa robust to the pseudocount:
none of the 10. mieco’s sensitivity analysis refits the whole model with
0.1, 0.5 and 1 added to every count, of both tables, which turns the
many zeros of these taxa from missing values into small counts; each of
the decisions changes in at least one of the refits. The paper did not
use the sensitivity filter, so the comparisons below don’t either.
(ANCOMBC 2.4.0’s own filter, the `passed_ss` column of the authors’
result file, replaced the zeros of the species table with pseudocounts
from 0.01 to 0.5 and kept the sampling fractions; ANCOMBC 2.10.1 and
later, and mieco, refit as described.)

The biases, against those of the authors’ call:

``` r

ref_bias <- cbind(        # reference: ANCOMBC 2.4.0, tax_level = 'Species'
  delta_em  = c(0.05512679313, -0.15359211342, 0.04677279622),
  delta_wls = c(0.05254580475, -0.09357455937, 0.07554969988) )
bias_cmp <- cbind(ref_bias, attr(fit_status, 'bias')[, c('delta_em', 'delta_wls')])
colnames(bias_cmp) <- c('ANCOMBC_em', 'ANCOMBC_wls', 'mieco_em', 'mieco_wls')
bias_cmp
#>              ANCOMBC_em ANCOMBC_wls   mieco_em   mieco_wls
#> (Intercept)  0.05512679  0.05254580  0.0551268  0.05254580
#> statussc    -0.15359211 -0.09357456 -0.1535921 -0.09357458
#> abx_useyes   0.04677280  0.07554970  0.0467728  0.07554969
```

And the HIV-1 status coefficient of all 119 taxa, against the result
file the authors saved (`status_ancombc2_species.rds`; `q` is the
BY-adjusted p-value):

``` r

saved <- read.table(col.names = c('taxon', 'lfc', 'se', 'p', 'q'), text = '
Family:Christensenellaceae     0.490278  0.221236   0.0279323    0.556816
Family:Clostridiaceae          0.139686  0.161723    0.389548           1
Family:Coriobacteriaceae       0.158380  0.216226    0.464804           1
Family:Desulfovibrionaceae     0.066586  0.123257    0.590422           1
Family:Enterobacteriaceae     -0.419874  0.240488   0.0832051           1
Family:Erysipelotrichaceae    -0.465328  0.179134   0.0104947    0.278941
Family:Fusobacteriaceae       -0.040103  0.136697    0.771023           1
Family:Lachnospiraceae         0.074861  0.126988    0.556095           1
Family:Peptococcaceae         -0.539921  0.099333 1.38583e-05  0.00126289
Family:Peptostreptococcaceae  -0.071908  0.188819    0.703768           1
Family:Prevotellaceae          0.189993  0.117623    0.113243           1
Family:Rikenellaceae          -0.508770  0.166550  0.00266055   0.0998338
Family:Ruminococcaceae         0.309614  0.170136   0.0700841     0.99258
Family:S24-7                   0.100698  0.168146    0.550291           1
Family:Victivallaceae          1.430423  0.131739 7.23413e-15 4.61468e-12
Family:[Barnesiellaceae]      -0.271310  0.163989    0.101082           1
Family:[Cerasicoccaceae]       0.816076  0.116303 7.06813e-08 1.50293e-05
Family:[Mogibacteriaceae]      0.314874  0.161657   0.0528327    0.842554
Family:[Paraprevotellaceae]   -0.053590  0.147322    0.716689           1
Genus:02d06                    0.071290  0.130961    0.587706           1
Genus:Acidaminococcus          0.015013  0.139789    0.914811           1
Genus:Actinomyces             -0.004839  0.117487    0.967254           1
Genus:Alistipes               -0.394859  0.115525  0.00178407   0.0758708
Genus:Anaerostipes            -0.394498  0.121130  0.00161331   0.0735096
Genus:Anaerotruncus            0.311100  0.097487  0.00406312    0.143993
Genus:Anaerovibrio            -0.228319  0.121546   0.0715762     0.99258
Genus:Bacteroides             -0.775363  0.229563 0.000862842   0.0500373
Genus:Bifidobacterium         -0.071118  0.187755    0.705632           1
Genus:Bilophila               -0.499071  0.147076 0.000972104   0.0516757
Genus:Blautia                  0.125938  0.147112    0.392851           1
Genus:Bulleidia               -0.099320  0.108616    0.364419           1
Genus:Butyricimonas           -0.487609  0.150216  0.00143046   0.0701918
Genus:Butyrivibrio             0.228787  0.108496   0.0437251    0.753848
Genus:Catenibacterium          0.047604  0.174186     0.78497           1
Genus:Christensenella          0.379268  0.107689   0.0019205   0.0765684
Genus:Clostridium              0.198397  0.138258    0.153772           1
Genus:Coprococcus              0.131055  0.152425     0.39079           1
Genus:Dehalobacterium          0.481787  0.107220 3.39966e-05  0.00271082
Genus:Desulfovibrio            0.115080  0.192417    0.550727           1
Genus:Dialister               -0.141420  0.248822     0.57058           1
Genus:Dorea                    0.145485  0.143011    0.310149           1
Genus:Holdemania               0.221310  0.105157   0.0391408    0.713373
Genus:Lachnobacterium          0.091471  0.132313    0.491946           1
Genus:Lachnospira             -0.330953  0.175769   0.0612283    0.929947
Genus:Megasphaera             -0.105667  0.174891    0.547099           1
Genus:Methanobrevibacter       0.547387  0.195817  0.00626051    0.190171
Genus:Methanosphaera          -0.686517  0.112390 2.19728e-06 0.000350412
Genus:Mitsuokella              0.032816  0.157976    0.835854           1
Genus:Mogibacterium            0.235786  0.156812    0.134963           1
Genus:Odoribacter             -0.381212  0.152283   0.0134122    0.316877
Genus:Oribacterium            -0.024977  0.136842    0.855665           1
Genus:Oscillospira             0.090600  0.189068    0.632254           1
Genus:Oxalobacter              0.028777  0.098165    0.770964           1
Genus:Parabacteroides          0.006486  0.177769     0.97093           1
Genus:Paraprevotella          -0.303430  0.157135   0.0557452    0.867319
Genus:Peptococcus              0.131566  0.142802    0.358554           1
Genus:Phascolarctobacterium    0.479536  0.199080   0.0169003    0.371751
Genus:Prevotella               0.314957  0.220872    0.155755           1
Genus:RFN20                   -0.052248  0.140358    0.712508           1
Genus:Roseburia                0.073159  0.178394    0.682182           1
Genus:Ruminococcus             0.033968  0.179290    0.849914           1
Genus:SMB53                    0.273298  0.120554   0.0272699    0.556816
Genus:Slackia                  0.145014  0.136402    0.290047           1
Genus:Streptococcus           -0.197000  0.155019    0.206294           1
Genus:Succinivibrio            0.088957  0.254248    0.727193           1
Genus:Sutterella               0.244688  0.218510    0.264128           1
Genus:Turicibacter             0.246794  0.133423   0.0675653    0.979549
Genus:[Prevotella]             0.138752  0.207869    0.505487           1
Genus:[Ruminococcus]           0.156678  0.148492    0.292548           1
Genus:p-75-a5                 -0.188228  0.117300    0.114865           1
Kingdom:Bacteria               0.086696  0.120347    0.473441           1
Order:Bacteroidales            0.535776  0.204242  0.00955747    0.265076
Order:Clostridiales            0.257182  0.187736    0.172073           1
Order:ML615J-28               -0.740585  0.101405 4.81514e-08 1.50293e-05
Order:RF32                     0.091687  0.125721    0.471884           1
Order:RF39                     0.400243  0.202394   0.0500631    0.818857
Order:YS2                     -0.174601  0.162954     0.28798           1
Species:A.indistinctus        -0.145619  0.145817     0.32003           1
Species:A.massiliensis         0.126254  0.125166    0.320249           1
Species:A.muciniphila         -0.371862  0.180359   0.0433584    0.753848
Species:A.onderdonkii         -0.224474  0.118513   0.0647976     0.96127
Species:A.putredinis          -0.043869  0.154004    0.776416           1
Species:B.adolescentis         0.017250  0.171328     0.92006           1
Species:B.caccae              -0.502628  0.124416 0.000136804  0.00872676
Species:B.crossotus            0.117378  0.148689    0.432925           1
Species:B.eggerthii           -0.636283  0.113062 3.19727e-06  0.00040791
Species:B.fragilis            -0.324374  0.128808   0.0144327     0.32881
Species:B.obeum               -0.049565  0.145488    0.733692           1
Species:B.ovatus              -0.354759  0.169585   0.0381422    0.713373
Species:B.p-1630-c5            0.076684  0.126553     0.54629           1
Species:B.producta            -0.027581  0.136864     0.84077           1
Species:B.pullicaecorum        0.179210  0.107959    0.102316           1
Species:B.uniformis           -0.548790  0.197396  0.00603503    0.190171
Species:C.aerofaciens         -0.102138  0.193276    0.597859           1
Species:C.catus                0.085568  0.111178    0.443114           1
Species:C.celatum              0.158988  0.163219    0.332117           1
Species:C.citroniae            0.042868  0.102149    0.677371           1
Species:C.eutactus            -0.286927  0.160826   0.0768554           1
Species:C.ramosum             -0.288961  0.100640   0.0082088    0.238019
Species:C.spiroforme           0.578648  0.113413  8.5464e-06  0.00090863
Species:D.D168                 0.022826  0.106680    0.831892           1
Species:D.formicigenerans      0.200451  0.136069    0.142258           1
Species:E.biforme              0.358260  0.160347   0.0265885    0.556816
Species:E.cylindroides        -0.558723  0.125475 6.15298e-05  0.00436112
Species:E.dolichum            -0.260641  0.117486   0.0325707    0.629606
Species:F.prausnitzii          0.200134  0.159720    0.211478           1
Species:G.formicilis           0.087670  0.142177    0.538135           1
Species:H.parainfluenzae       0.392349  0.132730   0.0047452    0.159315
Species:P.copri                0.464500  0.325332    0.155024           1
Species:P.distasonis           0.083560  0.112263    0.459537           1
Species:P.stercorea            0.125293  0.197275    0.526332           1
Species:R.bromii              -0.048191  0.163927    0.769201           1
Species:R.callidus            -0.327780  0.126911   0.0110446    0.281817
Species:R.faecis              -0.072374  0.143789    0.615246           1
Species:R.flavefaciens         0.177144  0.107791    0.110407           1
Species:R.gnavus               0.173708  0.143126    0.226169           1
Species:R.torques              0.282792  0.110797   0.0132198    0.316877
Species:V.dispar               0.216749  0.103901   0.0473302    0.794529
Species:V.parvula             -0.122233  0.100011    0.233034           1
')
k <- match(saved$taxon, st$feature)
saved_diff <- c(
  lfc = max(abs(st$log_fc[k] - saved$lfc)),
  se  = max(abs(st$se[k] - saved$se) / saved$se),
  p   = max(abs(st$p_value[k] - saved$p) / saved$p) )
saved_diff
#>          lfc           se            p 
#> 5.180666e-07 4.721324e-06 4.385931e-06
table(mieco = st$reject[k], published = saved$q <= 0.05)
#>        published
#> mieco   FALSE TRUE
#>   FALSE   109    0
#>   TRUE      0   10
```

The fold changes agree to 5e-07 (the file’s values are rounded to six
decimals), the standard errors and p-values to a relative 5e-06, and the
same ten taxa pass the BY adjustment. The sampling fractions agree too:

``` r

ref_sf <- c(`F-163` = -0.28981080677, `F-165` = -0.41710139729, `F-167` = -0.02076529345,
            `F-169` = -0.42426814012, `F-171` =  0.17476499991, `F-173` =  0.16817748384)
attr(fit_status, 'sample_fractions')[names(ref_sf)] - ref_sf
#>        F-163        F-165        F-167        F-169        F-171        F-173 
#> 5.984895e-09 5.977263e-09 2.248640e-09 2.249325e-09 5.980590e-09 2.258494e-09
```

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
           published_lfc = status_pub$lfc, mieco_lfc = round(st$log_fc[k], 7),
           published_p = signif(status_pub$p, 2), mieco_p = signif(st$p_value[k], 2),
           published_BY = status_pub$taxon %in% pub_by, mieco_BY = st$reject[k])
#>                      taxon paper_p published_lfc  mieco_lfc published_p mieco_p
#> 1    Species:A.muciniphila   0.043    -0.3718620 -0.3718620     4.3e-02 4.3e-02
#> 2         Species:B.caccae   0.043    -0.5026284 -0.5026284     1.4e-04 1.4e-04
#> 3       Species:B.fragilis   0.001    -0.3243738 -0.3243737     1.4e-02 1.4e-02
#> 4      Species:B.uniformis   0.006    -0.5487902 -0.5487902     6.0e-03 6.0e-03
#> 5        Genus:Bacteroides   0.001    -0.7753632 -0.7753632     8.6e-04 8.6e-04
#> 6      Genus:Butyricimonas   0.001    -0.4876095 -0.4876094     1.4e-03 1.4e-03
#> 7    Genus:Dehalobacterium   0.001     0.4817867  0.4817867     3.4e-05 3.4e-05
#> 8 Genus:Methanobrevibacter   0.006     0.5473868  0.5473869     6.3e-03 6.3e-03
#> 9        Genus:Odoribacter   0.013    -0.3812116 -0.3812115     1.3e-02 1.3e-02
#>   published_BY mieco_BY
#> 1        FALSE    FALSE
#> 2         TRUE     TRUE
#> 3        FALSE    FALSE
#> 4        FALSE    FALSE
#> 5        FALSE    FALSE
#> 6        FALSE    FALSE
#> 7         TRUE     TRUE
#> 8        FALSE    FALSE
#> 9        FALSE    FALSE
```

(The paper prints `p < 0.001`, entered as 0.001 here, for four taxa. Its
0.043 for *B. caccae* and `< 0.001` for *B. fragilis* don’t match the
authors’ result file, 1.4e-4 and 0.014; they look like slips in the
text.)

The paper’s counts of significant taxa:

``` r

gs_st <- grepl('^(Species|Genus):', st$feature)
rbind(published = c(p_genus_species = 30, p_all = 38, BY = 10),
      mieco     = c(sum(gs_st & st$p_value < 0.05), sum(st$p_value < 0.05), sum(st$reject)))
#>           p_genus_species p_all BY
#> published              30    38 10
#> mieco                  30    38 10
table(published_BY = st$feature %in% pub_by, mieco_BY = st$reject)
#>             mieco_BY
#> published_BY FALSE TRUE
#>        FALSE   109    0
#>        TRUE      0   10
```

(The paper’s Figure 4b shows the 30 genus- and species-level taxa with
an unadjusted p \< 0.05.)

Where the bias is estimated matters here. Aggregating first, and fitting
the species table on its own, estimates the bias from the 119 species
and higher taxa rather than the 370 ASVs:

``` r

fit_agg <- ancombc2(x_sp[samples, ], ~ status + abx_use, m, p_adjust = 'BY',
                    sensitivity = FALSE)
st_agg <- fit_agg[fit_agg$covariate == 'statussc', ]
cbind(ASVs = attr(fit_status, 'bias')[, 'delta_em'], species = attr(fit_agg, 'bias')[, 'delta_em'])
#>                   ASVs      species
#> (Intercept)  0.0551268  0.007424022
#> statussc    -0.1535921 -0.039465570
#> abx_useyes   0.0467728  0.066258479
c(median_lfc_shift = median(st_agg$log_fc - st$log_fc),
  BY = sum(st_agg$reject), BY_published = sum(st_agg$reject & st_agg$feature %in% pub_by))
#> median_lfc_shift               BY     BY_published 
#>       -0.1133972       15.0000000        9.0000000
```

The status bias differs by about 0.1, which moves every taxon’s fold
change by as much, and 15 taxa pass the BY adjustment, 9 of them the
authors’. Neither choice is wrong, but they are different analyses; the
paper’s is the one with `bias_counts`.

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
the bias comes from the table it estimates it from (the ASVs, or with
`tax_level = NULL` all 119 taxa), and the 109 others are fitted with it.
`bias_counts` does the same: the 109 taxa are `counts`, and the table
the bias comes from is `bias_counts`. (Dropping them and fitting the 109
alone gives other estimates of the bias, as shown below.)

The authors tested two patterns, increasing and decreasing, each with G4
as the node; this is
[`ancombc_trend()`](https://cmmr.github.io/mieco/reference/ancombc_global.md)’s
default. They used 1,000 bootstrap draws for the null distribution.

### Against ANCOMBC on the same table

As for HIV-1 status, the reference script first ran ANCOMBC on the
aggregated table, so that both programs see the same data (237 samples):

``` r

m_sp$group1 <- factor(m_sp$group1)
x_109 <- x_sp[, setdiff(colnames(x_sp), absent)]
fit_group_same <- ancombc2(x_109[rownames(m_sp), ], ~ group1 + abx_use, m_sp,
                           term = 'group1', p_adjust = 'BY',
                           bias_counts = x_sp[rownames(m_sp), ])
trend_same <- ancombc_trend(fit_group_same, n_bootstraps = 1000, seed = 123)
nrow(trend_same)
#> [1] 109
```

The biases, against those of ANCOMBC’s run, and those mieco estimates
from the 109 taxa alone:

``` r

ref_same_bias <- c(   # reference: ANCOMBC 2.4.0, tax_level = NULL, delta_em
  0.13210738100, 0.03041704564, -0.17023822562, -0.26798465627, 0.05182623715)
fit_dropped <- ancombc2(x_109[rownames(m_sp), ], ~ group1 + abx_use, m_sp,
                        term = 'group1', sensitivity = FALSE)
cbind(ANCOMBC = ref_same_bias,
      mieco_bias_119 = attr(fit_group_same, 'bias')[, 'delta_em'],
      mieco_109 = attr(fit_dropped, 'bias')[, 'delta_em'])
#>                 ANCOMBC mieco_bias_119   mieco_109
#> (Intercept)  0.13210738     0.13210739  0.13595639
#> group1g2     0.03041705     0.03041705  0.02135507
#> group1g3    -0.17023823    -0.17023823 -0.17024113
#> group1g4    -0.26798466    -0.26798466 -0.25077039
#> abx_useyes   0.05182624     0.05182623  0.06993591
```

With the 119 taxa as `bias_counts`, mieco has ANCOMBC’s biases; the fit
of the 109 alone differs by up to 0.018.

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
#> [1] 9.202936e-05
table(mieco = trend_same$p_value[k] < 0.05, ANCOMBC = ref_trend$p < 0.05)
#>        ANCOMBC
#> mieco   FALSE TRUE
#>   FALSE    86    1
#>   TRUE      2   20
```

``` r

plot(ref_trend$p, trend_same$p_value[k], xlab = 'ANCOMBC 2.4.0 (100 null draws)',
     ylab = 'mieco (1,000 bootstrap draws)', main = 'Trend test p-values, same table',
     pch = 16, col = '#00000080')
abline(0, 1, col = 'grey')
```

![](case_human_macs_hiv_files/figure-html/trend-p-plot-1.png)

W agrees to 9e-05. That is about the precision of ANCOMBC’s constrained
estimates, which it finds with a numerical solver (CVXR’s ECOS), where
mieco solves the small quadratic programs exactly: the largest
differences are those of taxa whose estimates sit on a constraint (equal
fold changes in neighbouring groups). The p-values come from different
random null draws, 100 of them in the reference, and agree as well as
that allows.

### Against the published result

With the authors’ 236 samples:

``` r

m$group1 <- factor(m$group1)
fit_group <- ancombc2(x_109[samples, ], ~ group1 + abx_use, m, term = 'group1',
                      p_adjust = 'BY', bias_counts = asv_core[samples, ])
trend <- ancombc_trend(fit_group, n_bootstraps = 1000, seed = 123)
trend[order(trend$p_value), ][1:10, ]
#> # A data.frame: 10 × 8
#> # ANCOM-BC2 trend test
#>     feature                    pattern        w p_value p_adjusted reject
#>     <chr>                      <chr>      <dbl>   <dbl>      <dbl>  <lgl>
#> 4   Genus:Bifidobacterium      decreasing 1.28    0          0       TRUE
#> 18  Genus:Bacteroides          decreasing 1.4     0          0       TRUE
#> 94  Family:Fusobacteriaceae    decreasing 1.45    0          0       TRUE
#> 109 Species:A.muciniphila      decreasing 1.26    0.001      0.144  FALSE
#> 17  Species:B.uniformis        decreasing 1.05    0.002      0.23   FALSE
#> 60  Genus:Lachnospira          decreasing 0.895   0.005      0.479  FALSE
#> 37  Family:Christensenellaceae increasing 1.07    0.006      0.493  FALSE
#> 81  Genus:Megasphaera          decreasing 1.1     0.008      0.575  FALSE
#> 10  Genus:Odoribacter          decreasing 0.814   0.009      0.575  FALSE
#> 32  Order:YS2                  increasing 0.915   0.014      0.661  FALSE
#> # … 2 more columns: passed_ss <lgl>, reject_robust <lgl>
#> # Attributes: method, term, alpha, p_adjust, n_bootstraps, seed, sensitivity,
#> #   p_value_bound, patterns, nodes, coef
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
           published_W = trend_pub$W, mieco_W = round(trend$w[k], 7),
           published_p = trend_pub$p, mieco_p = trend$p_value[k])
#>                       taxon published_pattern mieco_pattern published_W
#> 1     Species:A.muciniphila        decreasing    decreasing   1.2617245
#> 2     Species:A.onderdonkii        decreasing    decreasing   0.9358203
#> 3        Genus:Anaerovibrio        decreasing    decreasing   0.9040192
#> 4    Species:B.adolescentis        decreasing    decreasing   0.8990999
#> 5          Species:B.caccae        decreasing    decreasing   0.7862926
#> 6        Species:B.fragilis        decreasing    decreasing   0.8491864
#> 7       Species:B.uniformis        decreasing    decreasing   1.0535069
#> 8         Genus:Bacteroides        decreasing    decreasing   1.3972676
#> 9     Genus:Bifidobacterium        decreasing    decreasing   1.2768939
#> 10      Genus:Butyricimonas        decreasing    decreasing   0.7543569
#> 11        Species:C.celatum        increasing    increasing   0.8429956
#> 12    Genus:Dehalobacterium        increasing    increasing   0.8330418
#> 13    Genus:Lachnobacterium        decreasing    decreasing   0.7695167
#> 14        Genus:Lachnospira        decreasing    decreasing   0.8945345
#> 15        Genus:Megasphaera        decreasing    decreasing   1.0990921
#> 16 Genus:Methanobrevibacter        increasing    increasing   0.9574910
#> 17        Genus:Odoribacter        decreasing    decreasing   0.8143802
#> 18     Genus:Paraprevotella        decreasing    decreasing   0.8435218
#> 19              Genus:RFN20        increasing    increasing   0.8915581
#> 20      Genus:Succinivibrio        decreasing    decreasing   1.0281661
#>      mieco_W published_p mieco_p
#> 1  1.2617257       0.001   0.001
#> 2  0.9358046       0.007   0.020
#> 3  0.9040153       0.009   0.017
#> 4  0.8990944       0.021   0.019
#> 5  0.7862843       0.030   0.031
#> 6  0.8491824       0.026   0.029
#> 7  1.0535065       0.000   0.002
#> 8  1.3972681       0.000   0.000
#> 9  1.2768940       0.000   0.000
#> 10 0.7543524       0.034   0.026
#> 11 0.8429960       0.018   0.018
#> 12 0.8330419       0.013   0.015
#> 13 0.7695176       0.029   0.039
#> 14 0.8945358       0.006   0.005
#> 15 1.0990896       0.006   0.008
#> 16 0.9575138       0.016   0.019
#> 17 0.8143817       0.015   0.009
#> 18 0.8435416       0.020   0.021
#> 19 0.8915584       0.021   0.023
#> 20 1.0282102       0.024   0.022
pub_w_diff <- max(abs(trend$w[k] - trend_pub$W))
pub_w_diff
#> [1] 4.408107e-05
```

``` r

gs <- grepl('^(Species|Genus):', trend$feature)
rbind(published = c(p_genus_species = 20, BY = 3),
      mieco     = c(sum(gs & trend$p_value < 0.05), sum(gs & trend$reject)))
#>           p_genus_species BY
#> published              20  3
#> mieco                  20  2
table(published = trend$feature[gs] %in% trend_pub$taxon,
      mieco = trend$p_value[gs] < 0.05)
#>          mieco
#> published FALSE TRUE
#>     FALSE    65    0
#>     TRUE      0   20
trend[gs & trend$reject, c('feature', 'pattern', 'w', 'p_adjusted')]
#>                  feature    pattern        w p_adjusted
#> 4  Genus:Bifidobacterium decreasing 1.276894          0
#> 18     Genus:Bacteroides decreasing 1.397268          0
```

The biases are those of the authors’ call:

``` r

ref_primary_bias <- c(   # reference: ANCOMBC 2.4.0, tax_level = 'Species', delta_em
  0.03896768404, -0.05047246968, -0.19981628847, -0.08692648667, 0.07435819486)
cbind(ANCOMBC = ref_primary_bias, mieco = attr(fit_group, 'bias')[, 'delta_em'])
#>                 ANCOMBC       mieco
#> (Intercept)  0.03896768  0.03896769
#> group1g2    -0.05047247 -0.05047246
#> group1g3    -0.19981629 -0.19981631
#> group1g4    -0.08692649 -0.08692648
#> abx_useyes   0.07435819  0.07435820
```

Every one of the 20 published taxa has the same direction in mieco and W
within 4e-05 of the published value (the solver’s precision, as above),
and 20 of them have p \< 0.05, as do 0 other genera or species. Of the
three that pass the BY adjustment in the paper, mieco keeps Bacteroides
and Bifidobacterium. The p-values are bootstrap estimates, from 1,000
null draws in both programs but different ones: *B. uniformis*, with a
published p of 0 (no draw as extreme), has 0.002 here, which is too
large to pass an adjustment over 109 taxa. The BY decisions of the trend
test depend on the draws for taxa this close to the edge.

## Summary

| Analysis | Published | mieco |
|:---|:---|:---|
| Samples, groups, reads | 243 samples, 13,073,544 reads | identical |
| Species table for diversity | 128 species | identical to `microbiome::aggregate_taxa()` |
| Alpha diversity | no group differences; antibiotics p = 0.04 for richness | same conclusions from mieco’s own rarefaction (antibiotics p = 0.1); identical to vegan and [`lm()`](https://rdrr.io/r/stats/lm.html) on the same subsample |
| Beta diversity | PCoA 68.1% and 8.1%; G1 vs G2, G3, G4: p = 0.66, 0.07, 0.09 | 68.1% and 8.0%; p = 0.648, 0.07, 0.083; F and R² identical to vegan on the same subsample |
| ANCOM-BC2, HIV-1 status | 38 taxa with p \< 0.05 (30 genera and species), 10 after BY adjustment | with the ASVs as `bias_counts`, the authors’ saved result to 5e-07 (fold changes); 38 with p \< 0.05 (30 genera and species), 10 after BY, 10 of them the authors’; identical to ANCOMBC 2.4.0 on the species table alone |
| ANCOM-BC2 trend test | 20 genera and species with p \< 0.05, 3 after BY | W within 4e-05 of the published values; 20 of the 20 with p \< 0.05, all in the same direction, and no others; 2 of the 3 after BY (the p-values are bootstrap estimates); W within 9e-05 of ANCOMBC 2.4.0 on the species table alone |
| CLME trend tests | not significant (decreasing: p = 0.121 and 0.3) | not significant (0.153 and 0.299); estimates and statistics identical to CLME’s on the same subsample |

**What mieco can’t do here.** ANCOMBC’s preprocessing (`prv_cut`,
`lib_cut`, `struc_zero`) is done by hand, as above, and `tax_level` is
`bias_counts` with a table aggregated by
[`count_rollup()`](https://cmmr.github.io/mieco/reference/count_rollup.md).
ANCOMBC 2.4.0’s own sensitivity filter (pseudocounts in place of the
species table’s zeros, with the sampling fractions kept) is not offered:
mieco’s follows ANCOMBC 2.10.1 and later.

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
  all(clme_diff < 1e-9),
  all.equal(mieco_beta$F, ref_beta$F, tolerance = 1e-7),
  all.equal(mieco_beta$R2, ref_beta$R2, tolerance = 1e-7),
  all.equal(unname(100 * attr(ord, 'prop')[1:3]), ref_prop, tolerance = 1e-9),
  status_diff[['lfc']] < 1e-5,
  status_diff[['se']] < 1e-4,
  status_diff[['p']] < 1e-4,
  all.equal(unname(bias_cmp[, 'mieco_em']), unname(bias_cmp[, 'ANCOMBC_em']), tolerance = 1e-6),
  all.equal(unname(bias_cmp[, 'mieco_wls']), unname(bias_cmp[, 'ANCOMBC_wls']), tolerance = 1e-6),
  saved_diff[['lfc']] < 1e-5,
  saved_diff[['se']] < 1e-4,
  saved_diff[['p']] < 1e-4,
  identical(st$reject[match(saved$taxon, st$feature)], saved$q <= 0.05),
  max(abs(attr(fit_status, 'sample_fractions')[names(ref_sf)] - ref_sf)) < 1e-7,
  trend_w_diff < 2e-4,
  all.equal(unname(attr(fit_group_same, 'bias')[, 'delta_em']), ref_same_bias, tolerance = 1e-6),
  all.equal(unname(attr(fit_group, 'bias')[, 'delta_em']), ref_primary_bias, tolerance = 1e-6),
  pub_w_diff < 1e-4,
  identical(trend$pattern[match(trend_pub$taxon, trend$feature)], trend_pub$pattern)
)
```
