# Case Study: Elephant Gut Microbiomes in North American Zoos

This article repeats the analyses of a published 16S rRNA gene study
with mieco, step by step, and checks every number against the paper and
against the R packages the authors used.

**The paper.** Keady MM, Prado N, Lim HC, Brown J, Paris S, Muletz-Wolz
CR (2021). Clinical health issues, reproductive hormones, and metabolic
hormones associated with gut microbiome structure in African and Asian
elephants. *Animal Microbiome* 3, 85.
[doi:10.1186/s42523-021-00146-9](https://doi.org/10.1186/s42523-021-00146-9).
Open access under [CC BY
4.0](https://creativecommons.org/licenses/by/4.0/).

The authors sequenced fecal samples of 69 African (*Loxodonta africana*)
and 48 Asian (*Elephas maximus*) elephants, all adult females, from 50
North American zoos. They asked how the gut microbiome differs between
the two host species and among zoos, whether zoos that are close
together have similar microbiomes, and whether the microbiome is linked
to health records and hormone levels.

**The data.** The ASV count table, taxonomy, phylogenetic tree (Newick),
sample metadata and the authors’ R Markdown file are in the figshare
collection
[doi:10.6084/m9.figshare.c.5433837.v3](https://doi.org/10.6084/m9.figshare.c.5433837.v3),
under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The
four data files total about 2.7 MB.

**How the numbers are checked.** Each result is shown in a table with
three columns:

- *published*: the value printed in the paper;
- *reference*: the value from the package the authors used (vegan 2.7.8,
  phyloseq 1.46.0, picante 1.8.4, geodist 0.1.1, on R 4.3.3), from the
  script
  [`case_animal_elephants/reference.r`](https://github.com/cmmr/mieco/blob/main/vignettes/articles/case_animal_elephants/reference.r),
  which follows the authors’ code. Its output is saved in
  [`reference_output.txt`](https://github.com/cmmr/mieco/blob/main/vignettes/articles/case_animal_elephants/reference_output.txt),
  and the values are copied from there;
- *mieco*: computed live, in this page, with base R and mieco only.

Statistics that don’t depend on random numbers (diversity values, R²,
pseudo-F, Mantel r) should agree with the reference to rounding.
Permutation p-values depend on the random permutations, so they agree
only roughly.

| Analysis | Paper | Reproduced? |
|:---|:---|:---|
| [Filtering](#data) | 6781 ASVs, 2,875,591 reads | yes, exactly |
| [Core microbiome](#core) | 7 African, 32 Asian, 3 shared ASVs | yes, exactly |
| [Alpha diversity](#alpha) | ANOVA of richness and Faith’s PD | richness yes; the paper’s PD values can’t be recomputed from the published files |
| [Beta diversity](#beta) | PERMANOVA and PERMDISP, Bray-Curtis, Jaccard, UniFrac | Bray-Curtis and Jaccard yes; UniFrac no, because of a phyloseq problem (explained below) |
| [Zoo distance](#mantel) | Mantel test | Bray-Curtis and Jaccard yes, with the same geodesic distances; UniFrac no, same reason |
| [Co-housed zoos](#cohoused) | PERMANOVA with interaction | no: the published files hold 12 of the 15 elephants |
| [Health and hormones](#hormones) | Tables 3 and 4 | yes: R² and pseudo-F of all 81 terms |
| [TITAN](#titan) | threshold indicator taxa along prolactin (Fig. 5) | yes, within the run-to-run variation of TITAN2 itself |
| [Mixed models](#lmm) | richness and PD on health and hormones, zoo random (Tables S5, S6) | yes: the likelihood ratio tests of zoo and the backward selections of both species, by maximum likelihood, to 6 or more digits |
| [Per-ASV mixed models](#asv) | Additional files 4 and 5 | yes: the paper’s 78 African and 285 Asian ASV-variable pairs, with `car::Anova()`’s Wald tests; 17 more Asian pairs where lme4’s fit of one ASV stopped short of the maximum likelihood |

## Download and read the data

``` r

library(mieco)

figshare <- 'https://ndownloader.figshare.com/files/'
fetch <- function (id) {
  f <- tempfile()
  download.file(paste0(figshare, id), f, mode = 'wb', quiet = TRUE)
  f
}
f_counts <- fetch(28081704)  # Ele_featuretable_Jan2020.csv
f_taxa   <- fetch(28081734)  # Ele_taxonomy_Jan2020.csv
f_tree   <- fetch(28081770)  # tree.nwk
f_meta   <- fetch(28119000)  # meta_final.csv
```

The count table has one row per ASV and one column per sample; mieco
wants samples in rows, so it is transposed. The metadata has a few extra
rows (extraction controls and standards) that are dropped by matching to
the samples. The total thyroxine column has a micro sign in its name,
which [`read.csv()`](https://rdrr.io/r/utils/read.table.html) turns into
different names in different locales, so it gets a plain one.

``` r

counts_all <- t(as.matrix(read.csv(f_counts, row.names = 1, check.names = FALSE)))
taxa <- read.csv(f_taxa, row.names = 1)
meta <- read.csv(f_meta, row.names = 1, encoding = 'UTF-8')
names(meta)[grep('^tot\\.T4', names(meta))] <- 'tot.T4.ug.dl'
meta <- meta[rownames(counts_all), ]
tree_all <- read_tree(f_tree)

dim(counts_all)
#> [1]  117 6927
table(meta$Species)
#> 
#> African   Asian 
#>      69      48
length(unique(meta$ZooNo))
#> [1] 50
```

As in the paper, keep only ASVs classified as Bacteria and not as
Cyanobacteria/Chloroplast. The authors used phyloseq’s `subset_taxa()`,
whose `Phylum != "Cyanobacteria/Chloroplast"` also drops the ASVs with
no phylum, because `NA != "x"` is `NA`. The same rule here:

``` r

bacteria <- taxa$Kingdom %in% 'Bacteria' &
            !is.na(taxa$Phylum) & taxa$Phylum != 'Cyanobacteria/Chloroplast'
counts <- counts_all[, rownames(taxa)[bacteria]]

depth <- rowSums(counts)
overview <- data.frame(
  row.names = c('ASVs', 'reads', 'fewest reads', 'most reads', 'mean reads'),
  published = c(6781, 2875591, 13966, 67234, 24478),
  reference = c(6781, 2875591, 13966, 67234, 24577.7),
  mieco     = c(ncol(counts), sum(counts), min(depth), max(depth), round(mean(depth), 1)) )
overview
#>              published reference     mieco
#> ASVs              6781    6781.0    6781.0
#> reads          2875591 2875591.0 2875591.0
#> fewest reads     13966   13966.0   13966.0
#> most reads       67234   67234.0   67234.0
#> mean reads       24478   24577.7   24577.7
```

Everything matches but the mean: 2,875,591 reads over 117 samples is
24,577.7, so the paper’s 24,478 looks like a typo.

### The tree has to be pruned to the ASVs that are analysed

The published tree has a tip for all 6927 ASVs, and it is rooted.
phyloseq prunes the tree whenever taxa are removed (with
`ape::drop.tip()`), and pruning moves the root down to the most recent
common ancestor of the ASVs that are left. Faith’s PD and unweighted
UniFrac both depend on where the root is, so this matters. mieco uses
the tree it is given, with its root where it is, and treats ASVs that
are in the tree but not in the table as absent. To get phyloseq’s
results, prune the tree first.

[`prune_tree()`](https://cmmr.github.io/mieco/reference/prune_tree.md)
does what `ape::keep.tip()` does: it removes the tips that aren’t
features of the table, removes internal nodes left with no tips, merges
each node left with a single child into its child’s branch, and roots
the tree at the most recent common ancestor of the tips that are left
(its default, `root = "mrca"`; `root = "keep"` would keep the published
root, and give the same results as the unpruned tree).

``` r

tree <- prune_tree(tree_all, counts)
c(tips = length(tree$tip.label), internal_nodes = tree$Nnode)
#>           tips internal_nodes 
#>           6781           6712
```

Several analyses below use subsets of the elephants, and phyloseq prunes
the tree again to the ASVs seen in each subset, so this helper does the
same for UniFrac:

``` r

unifrac <- function (x) {
  x <- filter_features(x)   # the ASVs present in at least one sample
  unweighted_unifrac(x, prune_tree(tree_all, x))
}
```

## Core microbiome

The authors called an ASV core to a host species when it had more than
one read in more than 80% of that species’ samples. In
[`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md),
as in
[`filter_features()`](https://cmmr.github.io/mieco/reference/filter_features.md),
both thresholds are inclusive, and 1 or more is a count, so
`detection = 2` is “more than one read” (at least two). 80% of 69 or 48
samples isn’t a whole number, so “more than 80%” and “at least 80%” need
the same number of samples (56 and 39).

``` r

core <- core_features(counts, groups = meta$Species, detection = 2, prevalence = 0.8)
core_sets <- with(core[core$core, ], split(as.character(feature), group))

data.frame(
  row.names = c('African', 'Asian', 'shared'),
  published = c(7, 32, 3),
  reference = c(7, 32, 3),
  mieco     = c(lengths(core_sets), length(Reduce(intersect, core_sets))) )
#>         published reference mieco
#> African         7         7     7
#> Asian          32        32    32
#> shared          3         3     3
Reduce(intersect, core_sets)   # the paper: ASV1, ASV2 and ASV64
#> [1] "ASV1"  "ASV2"  "ASV64"
plot_groups(core)
```

![Prevalence of the core ASVs in African and Asian
elephants.](case_animal_elephants_files/figure-html/core-1.png)

## Alpha diversity

The paper tested ASV richness (square-root transformed) and Faith’s
phylogenetic diversity with a two-way ANOVA, species then zoo
(sequential sums of squares). The authors computed both beforehand and
stored them in the metadata, in columns `SR` and `PD`.

``` r

richness <- observed(counts_all)
faith_pd <- faith(counts, tree)

# The SR column is the richness of the unfiltered table (all 6927 ASVs):
all.equal(as.vector(richness), meta$SR)
#> [1] TRUE

# Faith's PD, on the pruned tree, against picante::pd() on the tree that
# phyloseq pruned (the reference):
ref_pd <- c(e00D7 = 24.10739151, e023A = 26.19043306, e062B = 21.47565208,
            e087E = 26.67251376, e0BA7 = 24.10762507)
faith_pd[names(ref_pd)] - ref_pd
#>         e00D7         e023A         e062B         e087E         e0BA7 
#> -2.999663e-09  2.000366e-09 -2.999784e-09  3.000348e-09  3.000299e-09

# The PD column is different:
rbind(PD_column = meta[names(ref_pd), 'PD'], mieco = faith_pd[names(ref_pd)])
#>              e00D7    e023A    e062B    e087E    e0BA7
#> PD_column 31.44803 57.62315 26.28466 34.78765 43.71843
#> mieco     24.10739 26.19043 21.47565 26.67251 24.10763

# On the full, unpruned tree, every sample's PD is larger by the same amount:
range(faith(counts, tree_all) - faith_pd)
#> [1] 5.573539 5.573539

# ... which is the stem that root = "keep" keeps above the pruned tree:
all.equal(faith(counts, prune_tree(tree_all, counts, root = 'keep')), faith(counts, tree_all))
#> [1] TRUE
```

mieco’s Faith’s PD agrees with picante’s to rounding. But neither
matches the `PD` column, on the pruned tree or on the full one (where
every value is larger by the length of the branches between the two
roots). The column must come from an earlier version of the data: the
authors’ code mentions an earlier table of 10,237 ASVs and 126 samples,
which isn’t published. So the paper’s PD results can be repeated from
the `PD` column, but not recomputed from the count table and tree.

[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
fits the ANOVA, with sequential F-tests (`by = 'terms'`, as the authors’
`summary(aov())`; zoo is nested in species, so the default, an F-test of
each term given the others, has no test of species). First with the
authors’ own values:

``` r

sr_fit  <- alpha_lm(setNames(sqrt(meta$SR), rownames(meta)),
                    ~ Species + ZooNo, data = meta, by = 'terms')
pd_fit  <- alpha_lm(setNames(meta$PD, rownames(meta)),
                    ~ Species + ZooNo, data = meta, by = 'terms')
pd_fit2 <- alpha_lm(faith_pd, ~ Species + ZooNo, data = meta, by = 'terms')
sr_fit
#> # A data.frame: 3 × 8
#> # Linear Model: sequential F-tests (type I)
#>   metric term         df sum_sq mean_sq      f den_df  p_value
#>   <chr>  <chr>     <int>  <dbl>   <dbl>  <dbl>  <dbl>    <dbl>
#> 1 x      Species       1    176  176     48.9      66 1.67e-09
#> 2 x      ZooNo        49    455    9.28   2.58     66 0.000178
#> 3 x      Residuals    66    237    3.59 NaN       NaN      NaN
#> # Attributes: method, n_samples, formula, by, conf_level, r_squared,
#> #   adj_r_squared, log_lik, n_params, aic, bic, values

alpha_tab <- data.frame(
  row.names = c('sqrt(SR column): species', 'sqrt(SR column): zoo',
                'PD column: species', 'PD column: zoo',
                'Faith PD recomputed: species', 'Faith PD recomputed: zoo'),
  published = c(48.49, 2.58, 35.51, 2.81, NA, NA),
  reference = c(48.8935, 2.5809, 35.51340, 2.80661, 12.15642, 3.05461),
  mieco     = c(sr_fit$f[1:2], pd_fit$f[1:2], pd_fit2$f[1:2]) )
alpha_tab$difference <- signif(alpha_tab$mieco - alpha_tab$reference, 2)
alpha_tab
#>                              published reference     mieco difference
#> sqrt(SR column): species         48.49  48.89350 48.893521    2.1e-05
#> sqrt(SR column): zoo              2.58   2.58090  2.580896   -3.6e-06
#> PD column: species               35.51  35.51340 35.513400   -4.8e-07
#> PD column: zoo                    2.81   2.80661  2.806613    3.0e-06
#> Faith PD recomputed: species        NA  12.15642 12.156423    3.0e-06
#> Faith PD recomputed: zoo            NA   3.05461  3.054608   -1.7e-06
```

The reference here is `summary(aov())` from base R’s stats package, as
in the authors’ code, so agreement is no surprise; differences are at
the precision the reference was printed with. The paper’s species F for
richness is 48.49, where the same model gives 48.89: perhaps a typo, as
the other three values agree. With Faith’s PD recomputed from the
published tree and table, Asian elephants still have the higher PD, but
the species effect is much weaker (F = 12.2 rather than 35.5).

``` r

par(mfrow = c(1, 2), mar = c(4, 4, 1, 1))
boxplot(richness ~ meta$Species, xlab = '', ylab = 'ASV richness',
        col = c('#003f5c', '#ffa600'))
boxplot(faith_pd ~ meta$Species, xlab = '', ylab = "Faith's PD",
        col = c('#003f5c', '#ffa600'))
```

![Box plots of ASV richness and Faith's PD for African and Asian
elephants. Asian elephants have higher values of
both.](case_animal_elephants_files/figure-html/alpha-plot-1.png)

## Beta diversity: species and zoo

The paper used three distances:

- Bray-Curtis, on proportions (each sample divided by its total);
- Jaccard, on presence and absence;
- unweighted UniFrac.

``` r

d_bray <- bray(normalize(counts, 'percent'))
d_jacc <- jaccard(counts)
d_unif <- unifrac(counts)

ref_d <- rbind(
  bray    = c(0.900691472185, 0.980648049963, 0.694269361545),
  jaccard = c(0.912631578947, 0.975084937712, 0.825848849945),
  unifrac = c(0.556417155032, 0.643065872772, 0.446914372935) )
mieco_d <- rbind(
  bray    = as.vector(d_bray)[1:3],
  jaccard = as.vector(d_jacc)[1:3],
  unifrac = as.vector(d_unif)[1:3] )
mieco_d - ref_d   # the first three distances, against phyloseq's
#>                  [,1]          [,2]         [,3]
#> bray    -3.527179e-13  2.519096e-13 3.156364e-13
#> jaccard  3.684830e-13  3.442802e-13 2.354783e-13
#> unifrac  5.595524e-14 -1.135758e-13 1.145195e-13
```

[`bray()`](https://cmmr.github.io/mieco/reference/bray.md) doesn’t
normalize the counts itself: on raw counts it gives Bray-Curtis of the
counts, which here would differ by about 0.5%, because the samples were
sequenced to different depths.

PERMANOVA with species, then zoo, as `adonis()` in the paper (sequential
sums of squares, `by = 'terms'`):

``` r

perm <- lapply(list(bray = d_bray, jaccard = d_jacc, unifrac = d_unif),
  function (dm) permanova(dm, ~ Species + ZooNo, data = meta,
                          by = 'terms', seed = 1) )
perm$bray
#> Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity
#> 
#> F = 4.038, p = 0.001, z = 86.11
#> Permutations: 999 (free)
#> 
#> Model R2 = 0.7537. Terms added sequentially (first to last):
#> 
#>           Df SumOfSqs     R2      F Pr(>F)    
#> Species    1     4.57 0.1021 27.360  0.001 ***
#> ZooNo     49    29.16 0.6515  3.562  0.001 ***
#> Residual  66    11.03 0.2463                  
#> Total    116    44.76 1.0000                  
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r

rows <- function (res) res$table[c('Species', 'ZooNo'), ]
perm_tab <- data.frame(
  test         = rep(c('Bray-Curtis', 'Jaccard', 'UniFrac'), each = 2),
  term         = rep(c('species', 'zoo'), 3),
  published_R2 = c(0.1021, 0.6515, 0.0777, 0.6050, 0.0952, 0.6115),
  reference_R2 = c(0.1021202, 0.6515346, 0.0776861, 0.6050175, 0.1377924, 0.6113721),
  mieco_R2     = unlist(lapply(perm, function (r) rows(r)$R2)),
  published_F  = c(27.36, 3.56, 16.16, 2.57, 21.42, 2.81),
  reference_F  = c(27.35971, 3.56239, 16.15928, 2.56833, 36.25605, 3.28295),
  mieco_F      = unlist(lapply(perm, function (r) rows(r)$F)),
  mieco_p      = unlist(lapply(perm, function (r) rows(r)$`Pr(>F)`)) )
perm_tab$difference_F <- signif(perm_tab$mieco_F - perm_tab$reference_F, 2)
rownames(perm_tab) <- NULL
perm_tab
#>          test    term published_R2 reference_R2   mieco_R2 published_F
#> 1 Bray-Curtis species       0.1021    0.1021202 0.10212018       27.36
#> 2 Bray-Curtis     zoo       0.6515    0.6515346 0.65153465        3.56
#> 3     Jaccard species       0.0777    0.0776861 0.07768607       16.16
#> 4     Jaccard     zoo       0.6050    0.6050175 0.60501753        2.57
#> 5     UniFrac species       0.0952    0.1377924 0.13779244       21.42
#> 6     UniFrac     zoo       0.6115    0.6113721 0.61137212        2.81
#>   reference_F   mieco_F mieco_p difference_F
#> 1    27.35971 27.359709   0.001     -7.6e-07
#> 2     3.56239  3.562389   0.001     -1.1e-06
#> 3    16.15928 16.159279   0.001     -1.0e-06
#> 4     2.56833  2.568329   0.001     -8.3e-07
#> 5    36.25605 36.256046   0.001     -4.1e-06
#> 6     3.28295  3.282952   0.001      2.4e-06
```

For Bray-Curtis and Jaccard, all three agree. All p-values are 0.001,
the smallest possible with 999 permutations, as in the paper.

### Why UniFrac doesn’t match the paper

mieco’s UniFrac PERMANOVA agrees with phyloseq’s to rounding, but
neither gives the paper’s F = 21.42 for species. The reason is in the
authors’ code. The published tree has polytomies (nodes with more than
two children), and phyloseq’s `UniFrac()` gives wrong distances on such
trees, with a warning (“data length is not a sub-multiple or multiple of
the number of rows”). The authors added `ape::multi2di()`, which splits
polytomies with zero-length branches and changes no distance, to fix
that (“added to correct error with unifrac”, their comment). The
reference script runs phyloseq on both trees: with the tree as
published, without `multi2di()`, it gives exactly the paper’s numbers
(R² = 0.0952 and 0.6115, F = 21.42 and 2.81, PERMDISP F = 60.29, Mantel
r = 0.218). So the paper’s species, zoo and zoo-distance UniFrac results
come from the wrong distances, while its Tables 3 and 4, rerun after the
fix, use the right ones (see [below](#hormones)).

mieco doesn’t need the fix: its pruned tree above still has the
polytomies (6712 internal nodes for 6781 tips, where a binary tree has
one fewer node than tips), and it gives phyloseq’s corrected values.
With the correct distances the conclusion holds, and is stronger:
species explains 13.8% of the UniFrac variation, not 9.5%.

### Dispersion

The paper tested whether the two species differ in dispersion with
`betadisper()`, whose default centre is the spatial median. In
[`permdisp()`](https://cmmr.github.io/mieco/reference/permdisp.md) that
is `type = 'median'`:

``` r

disp <- lapply(list(bray = d_bray, jaccard = d_jacc, unifrac = d_unif),
  function (dm) permdisp(dm, 'Species', data = meta, type = 'median', seed = 1) )
disp$bray
#> Homogeneity of multivariate dispersions (PERMDISP) of Bray-Curtis Dissimilarity
#> 
#> F = 71, p = 0.001, z = 51.86
#> Permutations: 999 (free)
#> 
#> Distances to group spatial medians:
#> African   Asian 
#>  0.6155  0.5355 
#> 
#>            Df Sum Sq Mean Sq  F N.Perm Pr(>F)    
#> Groups      1 0.1813 0.18133 71    999  0.001 ***
#> Residuals 115 0.2937 0.00255                     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

disp_tab <- data.frame(
  row.names   = c('Bray-Curtis', 'Jaccard', 'UniFrac'),
  published   = c(70.99, 80.89, 60.29),
  betadisper  = c(70.997797, 80.893374, 118.834849),
  exact       = c(71.00067433, 80.91271242, 118.83640370),
  mieco       = sapply(disp, function (r) unname(r$statistic)) )
disp_tab$relative_difference_betadisper <- signif(disp_tab$mieco / disp_tab$betadisper - 1, 2)
disp_tab$relative_difference_exact      <- signif(disp_tab$mieco / disp_tab$exact - 1, 2)
disp_tab
#>             published betadisper     exact     mieco
#> Bray-Curtis     70.99   70.99780  71.00067  71.00067
#> Jaccard         80.89   80.89337  80.91271  80.91271
#> UniFrac         60.29  118.83485 118.83640 118.83640
#>             relative_difference_betadisper relative_difference_exact
#> Bray-Curtis                        4.1e-05                   6.3e-11
#> Jaccard                            2.4e-04                  -5.9e-11
#> UniFrac                            1.3e-05                  -4.9e-12
```

Here the agreement with `betadisper()` is only to about 4 significant
digits. `betadisper()` finds each spatial median with
[`optim()`](https://rdrr.io/r/stats/optim.html), which stops before it
converges; mieco solves for the median exactly. To show that the
difference is `betadisper()`’s, the reference script also builds
`betadisper()`’s distances with medians found by Weiszfeld’s algorithm
run to convergence (the column *exact*), and mieco matches that to
rounding. African elephants are more dispersed than Asian elephants with
all three distances (`disp$bray$dispersions`), and the paper’s UniFrac F
(60.29) again comes from the tree with polytomies.

### Ordination

Figure 2C of the paper is a PCoA of Bray-Curtis with 95% ellipses drawn
by `ggplot2::stat_ellipse()`, whose default is a robust *data* ellipse
(`ellipses = 'data_t'` in mieco’s plots):

``` r

ord <- pcoa(d_bray, n_axes = 2)
ord_tab <- data.frame(
  row.names = c('axis 1', 'axis 2'),
  reference_eig  = c(5.497079542, 2.400208902),
  mieco_eig      = attr(ord, 'eig')[1:2],
  reference_prop = c(0.12282432243, 0.05362920981),
  mieco_prop     = attr(ord, 'prop')[1:2] )
ord_tab
#>        reference_eig mieco_eig reference_prop mieco_prop
#> axis 1      5.497080  5.497080     0.12282432 0.12282432
#> axis 2      2.400209  2.400209     0.05362921 0.05362921

plot(ord, groups = meta$Species, ellipses = 'data_t',
     col = c('#003f5c', '#ffa600'))
```

![PCoA of Bray-Curtis dissimilarities. African and Asian elephants form
two overlapping clouds, with a 95% data ellipse around
each.](case_animal_elephants_files/figure-html/pcoa-1.png)

The eigenvalues and proportions agree with `ape::pcoa()` (through
phyloseq’s `ordinate()`).

## Zoos close together have more similar microbiomes

For each host species, the authors summed the counts of all elephants at
each zoo (phyloseq’s `merge_samples()`), computed the three distances
between zoos, and correlated them with the geographic distances between
the zoos (Mantel test, Spearman, 10,000 permutations).
[`rowsum()`](https://rdrr.io/r/base/rowsum.html) sums the counts by zoo.

The geographic distances were computed by the geodist package’s geodesic
formula, the shortest path on the WGS84 ellipsoid (Karney’s algorithm).
mieco’s
[`geo_dist()`](https://cmmr.github.io/mieco/reference/geo_dist.md)
computes it with `method = 'geodesic'` (GeographicLib’s code, as
geodist’s), and, by default, the distance along a great circle of a
sphere (the haversine formula). The two differ by less than 0.5%, which
can swap the ranks of a few pairs of zoos and so change a Spearman
correlation a little. The reference script computes both with geodist,
so mieco is checked against each. (The longitudes in the metadata are
positive, but these zoos are in North America, west of Greenwich.
Changing the sign of every longitude mirrors the map and leaves all
distances unchanged.)

``` r

zoo_mantel <- function (species) {
  s  <- meta$Species == species
  zc <- rowsum(counts[s, ], meta$ZooNo[s])                 # one row per zoo
  zc <- filter_features(zc)
  ll <- meta[s, ][match(rownames(zc), meta$ZooNo[s]), c('Longitude', 'Latitude')]
  rownames(ll) <- rownames(zc)
  geo      <- geo_dist(ll, radius = 6378.137)              # km, geodist's radius
  geodesic <- geo_dist(ll, method = 'geodesic')
  dists <- list(
    bray    = bray(normalize(zc, 'percent')),
    jaccard = jaccard(zc),
    unifrac = unifrac(zc) )
  res <- lapply(dists, mantel, y = geo, method = 'spearman',
                permutations = 10000, seed = 1)
  res_geodesic <- lapply(dists, mantel, y = geodesic, method = 'spearman',
                         permutations = 10000, seed = 1)
  list(n = nrow(zc), geo = geo, dists = dists, res = res, res_geodesic = res_geodesic)
}
afr_m <- zoo_mantel('African')
asi_m <- zoo_mantel('Asian')
c(African_zoos = afr_m$n, Asian_zoos = asi_m$n)
#> African_zoos   Asian_zoos 
#>           30           25
afr_m$res$unifrac
#> Mantel test (Spearman) of Unweighted UniFrac and Haversine Distance
#> 
#> r = 0.154, p = 0.0441, z = 1.859
#> Permutations: 10000 (free)
#> 
#> Correlation: Spearman's rank correlation rho
#> Alternative: greater (r is more positive than by chance)
#> Samples: 30

mantel_tab <- data.frame(
  test          = rep(c('Bray-Curtis', 'Jaccard', 'UniFrac'), 2),
  species       = rep(c('African', 'Asian'), each = 3),
  published_r   = c(NA, NA, 0.218, NA, NA, NA),
  geodesic_r    = c(0.1451773268, 0.1743133972, 0.1543404132,
                    -0.0441311570, -0.0039596000, -0.1040918232),
  haversine_r   = c(0.1448463926, 0.1739792557, 0.1540336795,
                    -0.0439524884, -0.0038622656, -0.1040593784),
  mieco_geodesic_r = c(sapply(afr_m$res_geodesic, function (r) unname(r$statistic)),
                       sapply(asi_m$res_geodesic, function (r) unname(r$statistic))),
  mieco_r       = c(sapply(afr_m$res, function (r) unname(r$statistic)),
                    sapply(asi_m$res, function (r) unname(r$statistic))),
  published_p   = c(NA, NA, 0.0157, NA, NA, 0.65),
  haversine_p   = c(0.06419, 0.03550, 0.04660, 0.59844, 0.46815, 0.79592),
  mieco_p       = c(sapply(afr_m$res, `[[`, 'p_value'),
                    sapply(asi_m$res, `[[`, 'p_value')) )
mantel_tab$difference_r <- signif(mantel_tab$mieco_r - mantel_tab$haversine_r, 2)
mantel_tab
#>          test species published_r  geodesic_r  haversine_r mieco_geodesic_r
#> 1 Bray-Curtis African          NA  0.14517733  0.144846393       0.14517733
#> 2     Jaccard African          NA  0.17431340  0.173979256       0.17431340
#> 3     UniFrac African       0.218  0.15434041  0.154033679       0.15434041
#> 4 Bray-Curtis   Asian          NA -0.04413116 -0.043952488      -0.04413116
#> 5     Jaccard   Asian          NA -0.00395960 -0.003862266      -0.00395960
#> 6     UniFrac   Asian          NA -0.10409182 -0.104059378      -0.10409182
#>        mieco_r published_p haversine_p    mieco_p difference_r
#> 1  0.144846393          NA     0.06419 0.05729427     -1.3e-12
#> 2  0.173979256          NA     0.03550 0.03539646     -2.6e-11
#> 3  0.154033679      0.0157     0.04660 0.04409559     -2.2e-11
#> 4 -0.043952488          NA     0.59844 0.60853915      3.9e-11
#> 5 -0.003862266          NA     0.46815 0.47575242      3.5e-11
#> 6 -0.104059378      0.6500     0.79592 0.80371963     -3.8e-11
```

The *geodesic* and *haversine* columns are vegan’s
[`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md) with
geodist’s two formulas; mieco agrees with the geodesic one
(*mieco_geodesic_r*) and with the haversine one to rounding. The
authors’ code records the Bray-Curtis (r = 0.145, p = 0.064) and Jaccard
(r = 0.174, p = 0.035) results that the paper doesn’t print, and both
geodesic columns reproduce them. The paper’s UniFrac result (r = 0.218,
p = 0.0157) is again phyloseq on the tree with polytomies: the reference
script reproduces it exactly that way (r = 0.2176, p = 0.0157, and 0.65
for the Asian elephants). With correct UniFrac distances the correlation
in African elephants is weaker (r = 0.154), but still significant at the
5% level in both implementations, as it is for Jaccard (r = 0.174). For
Asian elephants no distance shows a correlation.

``` r

km <- as.vector(afr_m$geo)
uf <- as.vector(afr_m$dists$unifrac)
plot(km, uf, xlab = 'Distance between zoos (km)',
     ylab = 'Unweighted UniFrac', main = 'African elephants, by zoo')
abline(lm(uf ~ km), col = 'red')
```

![Scatter plot of UniFrac distance between zoos against the distance
between them in kilometres, for African elephants, with a least-squares
line.](case_animal_elephants_files/figure-html/mantel-plot-1.png)

## Co-housed zoos

To separate host species from zoo, the paper tested the elephants at
zoos that kept both species, with species, zoo and their interaction. It
describes 15 elephants (6 African, 9 Asian) at four or five zoos, with
interaction pseudo-F statistics on 4 and 5 degrees of freedom. The
metadata marks co-housing zoos in column `MixedZoo`, and holds only 12
such elephants at four zoos:

``` r

mixed <- startsWith(meta$MixedZoo, 'MIXED')
table(meta$MixedZoo[mixed], meta$Species[mixed])
#>           
#>            African Asian
#>   MIXED_Z1       1     1
#>   MIXED_Z2       1     3
#>   MIXED_Z3       1     1
#>   MIXED_Z4       2     2

mc  <- counts[mixed, ]
mm  <- meta[mixed, ]
mix <- lapply(
  list(bray = bray(normalize(mc, 'percent')), jaccard = jaccard(mc), unifrac = unifrac(mc)),
  function (dm) permanova(dm, ~ Species * ZooNo, data = mm, by = 'terms', seed = 1) )
mix$bray
#> Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity
#> 
#> F = 2.382, p = 0.001, z = 6.421
#> Permutations: 999 (free)
#> 
#> Model R2 = 0.8065. Terms added sequentially (first to last):
#> 
#>               Df SumOfSqs     R2     F Pr(>F)    
#> Species        1    0.545 0.1428 2.952  0.002 ** 
#> ZooNo          3    1.634 0.4278 2.948  0.001 ***
#> Species:ZooNo  3    0.901 0.2360 1.627  0.024 *  
#> Residual       4    0.739 0.1935                 
#> Total         11    3.820 1.0000                 
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

mix_tab <- data.frame(
  row.names    = c('Bray-Curtis', 'Jaccard', 'UniFrac'),
  published_R2 = c(0.237, 0.254, 0.26),
  reference_R2 = c(0.2359968, 0.2375091, 0.2264468),
  mieco_R2     = sapply(mix, function (r) r$table['Species:ZooNo', 'R2']),
  published_F  = c(1.55, 1.35, 1.56),
  reference_F  = c(1.62654, 1.31910, 1.61989),
  mieco_F      = sapply(mix, function (r) r$table['Species:ZooNo', 'F']) )
mix_tab
#>             published_R2 reference_R2  mieco_R2 published_F reference_F
#> Bray-Curtis        0.237    0.2359968 0.2359968        1.55     1.62654
#> Jaccard            0.254    0.2375091 0.2375091        1.35     1.31910
#> UniFrac            0.260    0.2264468 0.2264468        1.56     1.61989
#>              mieco_F
#> Bray-Curtis 1.626537
#> Jaccard     1.319103
#> UniFrac     1.619894
```

mieco and vegan agree, but with 12 elephants the residual has 4 degrees
of freedom where the paper’s has 5, and the numbers differ from the
paper’s. This analysis isn’t in the authors’ published code either, so
the three missing elephants can’t be identified. It is not reproduced.

## Health and hormones: Tables 3 and 4

The authors then analysed each species separately, keeping only zoos
with at least two elephants (`Block == 'Y'`: 61 African and 38 Asian
elephants), and modelled each distance on 13 or 14 health and hormone
variables, entered sequentially, with permutations restricted to within
zoos (`setBlocks()` in permute; `strata` in mieco). For the Asian
elephants, body condition scores 1 and 2 were merged, and so were
antibiotic and NSAID treatment.

Two details from the authors’ code matter for reproducing these tables:

- Body condition score (`BCS`) is a factor, not a number.
- The “Jaccard” distance here is `phyloseq::distance(x, 'jaccard')`
  without `binary = TRUE`, which is vegan’s *quantitative* Jaccard of
  the raw counts, not the presence-absence Jaccard of the species
  analysis. mieco’s
  [`jaccard()`](https://cmmr.github.io/mieco/reference/jaccard.md) is
  presence-absence. vegan’s quantitative Jaccard is J = 2B / (1 + B),
  with B the Bray-Curtis dissimilarity, which works out to the Ružička
  distance, the sum of \|x - y\| over the sum of the larger of x and y.
  mieco has it as
  [`soergel()`](https://cmmr.github.io/mieco/reference/soergel.md).

``` r

meta$BCS <- factor(meta$BCS)
af <- meta$Species == 'African' & meta$Block == 'Y'
as <- meta$Species == 'Asian'   & meta$Block == 'Y'
meta$BCS_new    <- ifelse(meta$BCS %in% c(1, 2), 'less than 3', as.character(meta$BCS))
meta$NSAID_Anti <- ifelse(meta$AntibioSampPd == 'Y' | meta$NSAIDSampPd == 'Y', 'Y', 'N')

health <- c('P4.ng.ml', 'PRL.ng.ml', 'LH.ng.ml', 'FSH.ng.ml',
            'Fecal.Cort.day.ng.g', 'tot.T4.ug.dl', 'tot.t3.ng.dl',
            'free.t4.ng.dl', 'TSH.ng.ml')
f_af <- reformulate(c(health, 'BCS', 'GI_6wks', 'LameStiff_6wks', 'Age.July.2012'))
f_as <- reformulate(c(health, 'BCS_new', 'GI_6wks', 'LameStiff_6wks',
                      'Age.July.2012', 'NSAID_Anti'))

b <- bray(counts[af, ])
all.equal(as.vector(soergel(counts[af, ])), as.vector(2 * b / (1 + b)))
#> [1] TRUE

hormone_models <- function (keep, formula) {
  x <- filter_features(counts[keep, ])
  dists <- list(
    bray    = bray(normalize(x, 'percent')),
    jaccard = soergel(x),   # vegan's quantitative Jaccard
    unifrac = unifrac(x) )
  lapply(dists, permanova, formula = formula, data = meta[keep, ],
         by = 'terms', strata = 'ZooNo', seed = 1)
}
t3 <- hormone_models(af, f_af)
t4 <- hormone_models(as, f_as)
t3$unifrac
#> Permutational multivariate analysis of variance (PERMANOVA) of Unweighted UniFrac
#> 
#> F = 1.421, p = 0.333, z = 0.3983
#> Permutations: 999 (within strata)
#> 
#> Model R2 = 0.3019. Terms added sequentially (first to last):
#> 
#>                     Df SumOfSqs     R2     F Pr(>F)  
#> P4.ng.ml             1    0.185 0.0201 1.325  0.624  
#> PRL.ng.ml            1    0.252 0.0275 1.809  0.521  
#> LH.ng.ml             1    0.183 0.0199 1.313  0.212  
#> FSH.ng.ml            1    0.170 0.0185 1.222  0.551  
#> Fecal.Cort.day.ng.g  1    0.171 0.0187 1.229  0.013 *
#> tot.T4.ug.dl         1    0.176 0.0192 1.262  0.586  
#> tot.t3.ng.dl         1    0.242 0.0263 1.736  0.955  
#> free.t4.ng.dl        1    0.319 0.0347 2.287  0.425  
#> TSH.ng.ml            1    0.189 0.0206 1.357  0.593  
#> BCS                  2    0.375 0.0408 1.345  0.190  
#> GI_6wks              1    0.175 0.0190 1.253  0.489  
#> LameStiff_6wks       1    0.164 0.0178 1.173  0.049 *
#> Age.July.2012        1    0.172 0.0187 1.234  0.430  
#> Residual            46    6.414 0.6981               
#> Total               60    9.188 1.0000               
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

The reference values for all six models, and the paper’s Tables 3 and 4
(R², pseudo-F, p):

``` r

ref_t3 <- read.table(header = TRUE, text = '
term                 bray_R2   bray_F  jacc_R2  jacc_F  unif_R2  unif_F   pub_bray_R2 pub_bray_F pub_bray_p pub_jacc_R2 pub_jacc_F pub_jacc_p pub_unif_R2 pub_unif_F pub_unif_p
P4.ng.ml            0.0228319 1.49343 0.0204921 1.30692 0.0201038 1.32464 0.023 1.493 0.756 0.020 1.307 0.859 0.020 1.325 0.625
PRL.ng.ml           0.0262684 1.71820 0.0217652 1.38811 0.0274607 1.80938 0.026 1.718 0.401 0.022 1.388 0.383 0.027 1.809 0.516
LH.ng.ml            0.0200336 1.31039 0.0199175 1.27027 0.0199318 1.31330 0.020 1.310 0.488 0.020 1.270 0.114 0.020 1.313 0.207
FSH.ng.ml           0.0192155 1.25688 0.0193573 1.23454 0.0185455 1.22196 0.019 1.257 0.676 0.019 1.235 0.579 0.019 1.222 0.564
Fecal.Cort.day.ng.g 0.0190722 1.24751 0.0184955 1.17958 0.0186546 1.22915 0.019 1.248 0.138 0.018 1.180 0.188 0.019 1.229 0.013
tot.T4.ug.dl        0.0199062 1.30206 0.0201418 1.28457 0.0191514 1.26188 0.020 1.302 0.962 0.020 1.285 0.922 0.019 1.262 0.584
tot.t3.ng.dl        0.0274801 1.79746 0.0246367 1.57125 0.0263499 1.73619 0.027 1.797 0.994 0.025 1.571 0.989 0.026 1.736 0.946
free.t4.ng.dl       0.0301556 1.97247 0.0258777 1.65039 0.0347031 2.28658 0.030 1.972 0.334 0.026 1.650 0.265 0.035 2.287 0.407
TSH.ng.ml           0.0198676 1.29953 0.0190856 1.21722 0.0205914 1.35676 0.020 1.300 0.974 0.019 1.217 0.972 0.021 1.357 0.608
BCS                 0.0406319 1.32886 0.0375379 1.19702 0.0408286 1.34510 0.041 1.329 0.101 0.038 1.197 0.157 0.041 1.345 0.160
GI_6wks             0.0186337 1.21882 0.0182053 1.16108 0.0190093 1.25252 0.019 1.219 0.423 0.018 1.161 0.541 0.019 1.253 0.487
LameStiff_6wks      0.0159024 1.04017 0.0158136 1.00854 0.0178086 1.17341 0.016 1.040 0.383 0.016 1.009 0.585 0.018 1.173 0.055
Age.July.2012       0.0167403 1.09497 0.0174067 1.11014 0.0187271 1.23392 0.017 1.095 0.644 0.017 1.110 0.389 0.019 1.234 0.440
')
ref_t4 <- read.table(header = TRUE, text = '
term                 bray_R2   bray_F  jacc_R2  jacc_F  unif_R2  unif_F   pub_bray_R2 pub_bray_F pub_bray_p pub_jacc_R2 pub_jacc_F pub_jacc_p pub_unif_R2 pub_unif_F pub_unif_p
P4.ng.ml            0.0245152 1.02692 0.0270638 1.08749 0.0260979 1.04978 0.025 1.027 0.689 0.027 1.087 0.351 0.026 1.050 0.597
PRL.ng.ml           0.0285824 1.19729 0.0278467 1.11895 0.0288975 1.16239 0.029 1.197 0.176 0.028 1.119 0.180 0.029 1.162 0.107
LH.ng.ml            0.0476847 1.99746 0.0402639 1.61790 0.0423339 1.70286 0.048 1.997 0.646 0.040 1.618 0.545 0.042 1.703 0.717
FSH.ng.ml           0.0299267 1.25360 0.0287504 1.15526 0.0284277 1.14349 0.030 1.254 0.833 0.029 1.155 0.830 0.028 1.143 0.768
Fecal.Cort.day.ng.g 0.0430374 1.80280 0.0360578 1.44889 0.0341090 1.37202 0.043 1.803 0.664 0.036 1.449 0.716 0.034 1.372 0.902
tot.T4.ug.dl        0.0272597 1.14188 0.0269432 1.08265 0.0287742 1.15743 0.027 1.142 0.362 0.027 1.083 0.421 0.029 1.157 0.663
tot.t3.ng.dl        0.0442776 1.85474 0.0400575 1.60961 0.0462578 1.86070 0.044 1.855 0.004 0.040 1.610 0.001 0.046 1.861 0.006
free.t4.ng.dl       0.0325892 1.36513 0.0304270 1.22263 0.0309263 1.24400 0.033 1.365 0.006 0.030 1.223 0.008 0.031 1.244 0.830
TSH.ng.ml           0.0219891 0.92110 0.0236036 0.94845 0.0237518 0.95540 0.022 0.921 0.545 0.024 0.948 0.499 0.024 0.955 0.553
BCS_new             0.0826996 1.15473 0.0825786 1.10607 0.0788718 1.05753 0.083 1.155 0.364 0.083 1.106 0.388 0.079 1.058 0.956
GI_6wks             0.0296843 1.24345 0.0293831 1.18069 0.0262128 1.05440 0.030 1.243 0.082 0.029 1.181 0.053 0.026 1.054 0.363
LameStiff_6wks      0.0316883 1.32739 0.0305069 1.22584 0.0321156 1.29184 0.032 1.327 0.382 0.031 1.226 0.214 0.032 1.292 0.163
Age.July.2012       0.0238740 1.00006 0.0247996 0.99651 0.0216678 0.87158 0.024 1.000 0.797 0.025 0.997 0.687 0.022 0.872 0.891
NSAID_Anti          0.0308666 1.29297 0.0291019 1.16939 0.0294871 1.18611 0.031 1.293 0.468 0.029 1.169 0.589 0.029 1.186 0.661
')
```

The headline results: in African elephants, fecal glucocorticoid
metabolites (FGM) and UniFrac; in Asian elephants, total T3 and free T4
and Bray-Curtis. These are the paper’s own rows of Tables 3 and 4:

``` r

term_row <- function (res, term) res$table[term, ]
headline <- data.frame(
  table     = c('3 (African)', '3 (African)', '4 (Asian)', '4 (Asian)'),
  distance  = c('UniFrac', 'UniFrac', 'Bray-Curtis', 'Bray-Curtis'),
  term      = c('Fecal.Cort.day.ng.g', 'LameStiff_6wks', 'tot.t3.ng.dl', 'free.t4.ng.dl'),
  published_R2 = c(0.019, 0.018, 0.044, 0.033),
  reference_R2 = c(0.0186546, 0.0178086, 0.0442776, 0.0325892),
  published_F  = c(1.229, 1.173, 1.855, 1.365),
  reference_F  = c(1.22915, 1.17341, 1.85474, 1.36513),
  published_p  = c(0.013, 0.055, 0.004, 0.006) )
picks <- list(t3$unifrac, t3$unifrac, t4$bray, t4$bray)
headline$mieco_R2 <- mapply(function (r, t) r$table[t, 'R2'], picks, headline$term)
headline$mieco_F  <- mapply(function (r, t) r$table[t, 'F'],  picks, headline$term)
headline$mieco_p  <- mapply(function (r, t) r$table[t, 'Pr(>F)'], picks, headline$term)
headline
#>         table    distance                term published_R2 reference_R2
#> 1 3 (African)     UniFrac Fecal.Cort.day.ng.g        0.019    0.0186546
#> 2 3 (African)     UniFrac      LameStiff_6wks        0.018    0.0178086
#> 3   4 (Asian) Bray-Curtis        tot.t3.ng.dl        0.044    0.0442776
#> 4   4 (Asian) Bray-Curtis       free.t4.ng.dl        0.033    0.0325892
#>   published_F reference_F published_p   mieco_R2  mieco_F mieco_p
#> 1       1.229     1.22915       0.013 0.01865459 1.229149   0.013
#> 2       1.173     1.17341       0.055 0.01780864 1.173409   0.049
#> 3       1.855     1.85474       0.004 0.04427763 1.854745   0.002
#> 4       1.365     1.36513       0.006 0.03258922 1.365129   0.010
```

And a summary of the R² and pseudo-F of all 81 terms, for each table and
distance: the largest difference between mieco and the reference, and
between mieco and the paper (which prints three decimals), and which
terms have p \< 0.05 in the paper and in mieco:

``` r

summarise <- function (res, ref, table) {
  do.call(rbind, Map(function (r, d, name) {
    tab <- r$table[ref$term, ]
    data.frame(
      table = table, distance = name,
      max_diff_R2_reference = signif(max(abs(tab$R2 - ref[[paste0(d, '_R2')]])), 2),
      max_diff_F_reference  = signif(max(abs(tab$F  - ref[[paste0(d, '_F')]])), 2),
      max_diff_R2_paper     = signif(max(abs(tab$R2 - ref[[paste0('pub_', d, '_R2')]])), 2),
      max_diff_F_paper      = signif(max(abs(tab$F  - ref[[paste0('pub_', d, '_F')]])), 2),
      p_below_0.05_paper    = paste(ref$term[ref[[paste0('pub_', d, '_p')]] < 0.05], collapse = ', '),
      p_below_0.05_mieco    = paste(ref$term[tab$`Pr(>F)` < 0.05], collapse = ', ') )
  }, res, c('bray', 'jacc', 'unif'), c('Bray-Curtis', 'Jaccard', 'UniFrac')))
}
hormone_summary <- rbind(summarise(t3, ref_t3, '3 (African)'),
                         summarise(t4, ref_t4, '4 (Asian)'))
rownames(hormone_summary) <- NULL
hormone_summary
#>         table    distance max_diff_R2_reference max_diff_F_reference
#> 1 3 (African) Bray-Curtis               4.9e-08              4.2e-06
#> 2 3 (African)     Jaccard               4.4e-08              4.9e-06
#> 3 3 (African)     UniFrac               4.1e-08              5.0e-06
#> 4   4 (Asian) Bray-Curtis               4.9e-08              5.0e-06
#> 5   4 (Asian)     Jaccard               4.8e-08              4.4e-06
#> 6   4 (Asian)     UniFrac               4.3e-08              4.6e-06
#>   max_diff_R2_paper max_diff_F_paper          p_below_0.05_paper
#> 1           0.00048          0.00049                            
#> 2           0.00050          0.00046                            
#> 3           0.00046          0.00048         Fecal.Cort.day.ng.g
#> 4           0.00048          0.00046 tot.t3.ng.dl, free.t4.ng.dl
#> 5           0.00049          0.00049 tot.t3.ng.dl, free.t4.ng.dl
#> 6           0.00049          0.00049                tot.t3.ng.dl
#>                    p_below_0.05_mieco
#> 1                                    
#> 2                                    
#> 3 Fecal.Cort.day.ng.g, LameStiff_6wks
#> 4         tot.t3.ng.dl, free.t4.ng.dl
#> 5         tot.t3.ng.dl, free.t4.ng.dl
#> 6                        tot.t3.ng.dl
```

Every R² and pseudo-F agrees with vegan to the precision it was printed
with, and with the paper to its three decimals. These tables were rerun
by the authors after they fixed the UniFrac tree problem, so the UniFrac
columns match too.

The p-values are within-zoo permutation p-values, which mieco and vegan
draw differently, so they agree only roughly: lameness and stiffness
with UniFrac in African elephants has p = 0.055 in the paper and p =
0.049 here, either side of 0.05. With only a few elephants per zoo the
within-zoo permutations are few and coarse; with this many terms, read
such borderline values as “no clear evidence” either way.

The paper also shows total T3 and free T4 fitted onto an unconstrained
ordination of Bray-Curtis (Figure 4D;
[`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md) with
no constraints, which is a PCoA, then
[`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md)). The
paper reports no numbers for it; the reference values are from vegan:

``` r

xa  <- counts[as, ]
xa  <- filter_features(xa)
ord_as <- pcoa(bray(normalize(xa, 'percent')), n_axes = 2)
fit <- envfit(ord_as, meta[as, c('tot.t3.ng.dl', 'free.t4.ng.dl')], seed = 1)

data.frame(
  row.names    = c('total T3', 'free T4'),
  reference_r2 = c(0.2377, 0.0045),
  mieco_r2     = fit$r2,
  reference_p  = c(0.008, 0.919),
  mieco_p      = fit$p_value )
#>          reference_r2    mieco_r2 reference_p mieco_p
#> total T3       0.2377 0.237665025       0.008   0.012
#> free T4        0.0045 0.004499579       0.919   0.934

plot(ord_as)
plot(fit, add = TRUE)
```

![PCoA of Bray-Curtis dissimilarities of Asian elephants, with arrows
for total T3 and free T4. The total T3 arrow is much
longer.](case_animal_elephants_files/figure-html/envfit-1.png)

vegan prints r² to four decimals, and mieco agrees to that precision.
Total T3 lines up with the first axis (r² = 0.24); free T4, though
significant in the PERMANOVA, explains almost none of the variation on
these two axes.

## Health and hormones: mixed models of richness and PD

The paper also modelled the alpha diversity of the same elephants (zoos
with at least two elephants: 61 African, 38 Asian) on the same 13 or 14
variables, with zoo as a random intercept, using `lmer()` from the
lmerTest package. The models are in the authors’ code (chunks “African
Full Models” and “Asian Full models”) and their results in Additional
file 2, Tables S5 and S6:

- The response is the log of richness for African elephants (`log(SR)`;
  the square root “not passing” a Shapiro-Wilk test), richness itself
  for Asian elephants, and the `PD` column for both.
- Zoo is a random intercept, `(1 | ZooID)` (`(1 | ZooNo)` in one model:
  the same zoos under another name).
- The models are fitted by maximum likelihood (`REML = FALSE`), not by
  `lmer()`’s default, REML.
- Each model is reduced by `lmerTest::step()`. First the random
  intercept is dropped if a likelihood ratio test (`ranova()`) gives p
  \> 0.1. Then the fixed term with the largest p-value is dropped, one
  at a time, while any p-value is above 0.05. The tests are lmerTest’s
  F-tests with Satterthwaite’s degrees of freedom while zoo is in the
  model, and `drop1(test = 'F')` once the model is an ordinary linear
  model.

The reference is lme4 2.1.0 and lmerTest 3.2.1, run the authors’ way by
[`reference_lmm.r`](https://github.com/cmmr/mieco/blob/main/vignettes/articles/case_animal_elephants/reference_lmm.r)
(output in
[`reference_lmm_output.txt`](https://github.com/cmmr/mieco/blob/main/vignettes/articles/case_animal_elephants/reference_lmm_output.txt)).
It reproduces every F statistic, degrees of freedom and p-value of
Tables S5 and S6 to the three decimals printed.

mieco’s
[`backward_select()`](https://cmmr.github.io/mieco/reference/backward_select.md)
repeats [`step()`](https://rdrr.io/r/stats/step.html): it tests the
random intercept first, by the likelihood ratio test of `ranova()`
(`alpha_lm(by = 'random')`), and removes it if p \> 0.1
(`alpha_random`); then it drops the fixed term with the largest p-value,
one at a time, while that p-value is above 0.05 (`alpha`), by the
F-tests [`step()`](https://rdrr.io/r/stats/step.html) uses
(`alpha_lm(by = 'margin')`): lmerTest’s
[`drop1()`](https://rdrr.io/r/stats/add1.html) with Satterthwaite’s
degrees of freedom while zoo is in the model, and `drop1(test = 'F')`
once the model is an ordinary linear model. `reml = FALSE`, its default,
fits by maximum likelihood, as `lmer(REML = FALSE)`. Given a matrix, it
selects each column separately: both African models in one call.

``` r

african <- meta[af, ]
asian   <- meta[as, ]
african$SRlog <- log(african$SR)
african_terms <- c(health, 'BCS', 'GI_6wks', 'LameStiff_6wks', 'Age.July.2012')
asian_terms   <- c(health, 'BCS_new', 'GI_6wks', 'LameStiff_6wks',
                   'Age.July.2012', 'NSAID_Anti')

af_y <- cbind(logSR = african$SRlog, PD = african$PD)
rownames(af_y) <- rownames(african)
af_sel <- backward_select(af_y, reformulate(c(african_terms, '(1 | ZooID)')), african,
                          reml = FALSE)
as_sr_sel <- backward_select(setNames(asian$SR, rownames(asian)),
                             reformulate(c(asian_terms, '(1 | ZooID)')), asian, reml = FALSE)
as_pd_sel <- backward_select(setNames(asian$PD, rownames(asian)),
                             reformulate(c(asian_terms, '(1 | ZooNo)')), asian, reml = FALSE)
af_sel
#> Backward elimination of model terms: F-tests, dropped while p > 0.05
#> Random term: likelihood ratio test (ML), removed while p > 0.1
#> 
#> logSR (61 samples)
#>    step                term df       f den_df   lrt   p_value dropped
#> 1     1         (1 | ZooID)  1                19.58 9.646e-06   FALSE
#> 2     2            P4.ng.ml  1 0.02799   50.1          0.8678    TRUE
#> 3     3       Age.July.2012  1  0.1881  47.18          0.6665    TRUE
#> 4     4       free.t4.ng.dl  1  0.3369  60.98          0.5638    TRUE
#> 5     5                 BCS  2  0.6859   41.8          0.5092    TRUE
#> 6     6           FSH.ng.ml  1  0.4787  46.82          0.4924    TRUE
#> 7     7           TSH.ng.ml  1  0.7383  51.35          0.3942    TRUE
#> 8     8      LameStiff_6wks  1  0.6897   47.9          0.4104    TRUE
#> 9     9 Fecal.Cort.day.ng.g  1  0.8783  48.13          0.3533    TRUE
#> 10   10        tot.T4.ug.dl  1   1.034  54.54          0.3136    TRUE
#> 11   11        tot.t3.ng.dl  1   1.742  60.72          0.1919    TRUE
#> 12   12            LH.ng.ml  1   1.639  56.67          0.2057    TRUE
#> 13   13           PRL.ng.ml  1   1.884  52.76          0.1756    TRUE
#> 14   14             GI_6wks  1   4.336  54.81         0.04199   FALSE
#> Final model: ~GI_6wks + (1 | ZooID)
#> 
#> PD (61 samples)
#>    step                term df         f den_df   lrt   p_value dropped
#> 1     1         (1 | ZooID)  1                  20.03 7.628e-06   FALSE
#> 2     2       free.t4.ng.dl  1 0.0006686  55.08          0.9795    TRUE
#> 3     3            LH.ng.ml  1  0.006517  60.86          0.9359    TRUE
#> 4     4           TSH.ng.ml  1  0.004655  54.92          0.9459    TRUE
#> 5     5        tot.T4.ug.dl  1   0.01256  54.63          0.9112    TRUE
#> 6     6 Fecal.Cort.day.ng.g  1    0.0223  50.05          0.8819    TRUE
#> 7     7            P4.ng.ml  1    0.1012  47.55          0.7518    TRUE
#> 8     8      LameStiff_6wks  1    0.2381  49.42          0.6277    TRUE
#> 9     9           PRL.ng.ml  1    0.6865  51.57          0.4112    TRUE
#> 10   10        tot.t3.ng.dl  1    0.6702  60.22          0.4162    TRUE
#> 11   11             GI_6wks  1      1.16  48.54          0.2869    TRUE
#> 12   12                 BCS  2     1.233  42.48          0.3017    TRUE
#> 13   13       Age.July.2012  1     2.252  46.76          0.1401    TRUE
#> 14   14           FSH.ng.ml  1     3.213  52.21         0.07884    TRUE
#> Final model: ~1 + (1 | ZooID)
#> 
#> The final models' p-values ignore the selection: they are not valid tests (see ?backward_select).
attr(af_sel, 'final_formula')
#> $logSR
#> ~GI_6wks + (1 | ZooID)
#> 
#> $PD
#> ~1 + (1 | ZooID)

# Each selection's random and fixed parts, as step() tabulates them.
step_parts <- function (res, metric = res$metric[[1]]) {
  r   <- res[res$metric == metric, ]
  rnd <- grepl('|', r$term, fixed = TRUE)
  list(random   = r[rnd, ],
       zoo_kept = !r$dropped[rnd],
       fixed    = data.frame(term = r$term[!rnd], df = r$df[!rnd], den_df = r$den_df[!rnd],
                             F = r$f[!rnd], p = r$p_value[!rnd], dropped = r$dropped[!rnd])) }
af_sr <- step_parts(af_sel, 'logSR')
af_pd <- step_parts(af_sel, 'PD')
as_sr <- step_parts(as_sr_sel)
as_pd <- step_parts(as_pd_sel)
```

Backward elimination is used here to reproduce the paper. Its final
models’ p-values ignore the selection, so they are smaller than they
should be (see
[`?backward_select`](https://cmmr.github.io/mieco/reference/backward_select.md)):
read the selected terms as the paper’s exploratory findings, not as
tested hypotheses.

### The zoo random intercepts: likelihood ratio tests

The first step of each selection, `ranova()` of the full model fitted by
maximum likelihood: twice the difference in log-likelihood between the
model with and without `(1 | ZooID)`, against a chi-square with one
degree of freedom. The log-likelihood of the model without zoo is in
`alpha_lm(by = 'random')`’s table:

``` r

random_tab <- function (y, terms, random, data)
  alpha_lm(setNames(y, rownames(data)), reformulate(c(terms, random)), data = data,
           by = 'random', statistic = 'f', reml = FALSE)
logLik0 <- c(
  random_tab(african$SRlog, african_terms, '(1 | ZooID)', african)$log_lik[2],
  random_tab(african$PD,    african_terms, '(1 | ZooID)', african)$log_lik[2],
  random_tab(asian$SR,      asian_terms,   '(1 | ZooID)', asian)$log_lik[2],
  random_tab(asian$PD,      asian_terms,   '(1 | ZooNo)', asian)$log_lik[2] )

ranova_tab <- data.frame(
  row.names    = c('African log(SR)', 'African PD', 'Asian SR', 'Asian PD'),
  reference_logLik0 = c(10.88356375, -226.5875670, -222.4086040, -125.0299324),
  mieco_logLik0     = logLik0,
  reference_LRT = c(19.58029809, 20.02896419, 0.4843723874, 0),
  mieco_LRT     = sapply(list(af_sr, af_pd, as_sr, as_pd), function (s) s$random$lrt),
  reference_p   = c(9.645878692e-06, 7.627800093e-06, 0.4864484515, 1),
  mieco_p       = sapply(list(af_sr, af_pd, as_sr, as_pd), function (s) s$random$p_value),
  zoo_kept      = sapply(list(af_sr, af_pd, as_sr, as_pd), function (s) s$zoo_kept) )
ranova_tab
#>                 reference_logLik0 mieco_logLik0 reference_LRT  mieco_LRT
#> African log(SR)          10.88356      10.88356    19.5802981 19.5802981
#> African PD             -226.58757    -226.58757    20.0289642 20.0289642
#> Asian SR               -222.40860    -222.40860     0.4843724  0.4843724
#> Asian PD               -125.02993    -125.02993     0.0000000  0.0000000
#>                  reference_p      mieco_p zoo_kept
#> African log(SR) 9.645879e-06 9.645879e-06     TRUE
#> African PD      7.627800e-06 7.627800e-06     TRUE
#> Asian SR        4.864485e-01 4.864485e-01    FALSE
#> Asian PD        1.000000e+00 1.000000e+00    FALSE
```

These are the authors’ decisions: zoo stays in both African models (p \<
0.0001) and is dropped from both Asian models (p = 0.486 for richness;
for PD the zoo variance is estimated as zero, a singular fit, so the two
likelihoods are the same and p = 1). The log-likelihoods agree with
lme4’s to the 10 digits printed in the reference output.

### African elephants: Table S5

Zoo stays, so each step is an F-test of the maximum likelihood fit, with
Satterthwaite’s degrees of freedom. The reference is
[`step()`](https://rdrr.io/r/stats/step.html)’s table of the fixed part,
in its order: the terms dropped, then the term kept.

``` r

ref_s5 <- read.table(header = TRUE, text = '
model  term                df ref_den_df  ref_F           ref_p
logSR  P4.ng.ml             1 50.09549592 0.02799475864   0.86779474024
logSR  Age.July.2012        1 47.17528049 0.18807675381   0.66649896558
logSR  free.t4.ng.dl        1 60.98337920 0.33685726291   0.56378747970
logSR  BCS                  2 41.80085967 0.68589835874   0.50921549805
logSR  FSH.ng.ml            1 46.81673138 0.47869577951   0.49243089777
logSR  TSH.ng.ml            1 51.35025771 0.73829083725   0.39420244879
logSR  LameStiff_6wks       1 47.90044303 0.68969284002   0.41038915727
logSR  Fecal.Cort.day.ng.g  1 48.13404807 0.87831383312   0.35334266016
logSR  tot.T4.ug.dl         1 54.54233466 1.03445217516   0.31360579829
logSR  tot.t3.ng.dl         1 60.72316814 1.74189219491   0.19185343384
logSR  LH.ng.ml             1 56.67005028 1.63881887089   0.20570308870
logSR  PRL.ng.ml            1 52.76276495 1.88448201218   0.17563251270
logSR  GI_6wks              1 54.80945509 4.33608367778   0.04199379397
PD     free.t4.ng.dl        1 55.08400183 0.0006686416633 0.97946396682
PD     LH.ng.ml             1 60.85906741 0.0065165472147 0.93592543139
PD     TSH.ng.ml            1 54.92420459 0.0046546277271 0.94585443043
PD     tot.T4.ug.dl         1 54.63473167 0.0125638570664 0.91116395652
PD     Fecal.Cort.day.ng.g  1 50.05345498 0.0222952921063 0.88190423603
PD     P4.ng.ml             1 47.55158001 0.1012252771674 0.75175730473
PD     LameStiff_6wks       1 49.41919467 0.2381128292616 0.62773051106
PD     PRL.ng.ml            1 51.57124132 0.6865116398788 0.41117176788
PD     tot.t3.ng.dl         1 60.21598589 0.6701924968012 0.41621259737
PD     GI_6wks              1 48.54186502 1.1596386946287 0.28686335290
PD     BCS                  2 42.47765777 1.2326436148381 0.30173673261
PD     Age.July.2012        1 46.76192405 2.2524353751293 0.14012679435
PD     FSH.ng.ml            1 52.20668973 3.2132587314613 0.07883873209
')
mieco_s5 <- rbind(cbind(model = 'logSR', af_sr$fixed), cbind(model = 'PD', af_pd$fixed))
s5 <- cbind(ref_s5[, c('model', 'term', 'df')],
            ref_den_df = ref_s5$ref_den_df, mieco_den_df = mieco_s5$den_df,
            ref_F = ref_s5$ref_F, mieco_F = mieco_s5$F,
            ref_p = ref_s5$ref_p, mieco_p = mieco_s5$p,
            mieco_dropped = mieco_s5$dropped)
s5$same_term <- mieco_s5$term == ref_s5$term & mieco_s5$df == ref_s5$df
s5$relative_difference_F <- signif(s5$mieco_F / s5$ref_F - 1, 2)
s5
#>    model                term df ref_den_df mieco_den_df        ref_F
#> 1  logSR            P4.ng.ml  1   50.09550     50.09550 0.0279947586
#> 2  logSR       Age.July.2012  1   47.17528     47.17528 0.1880767538
#> 3  logSR       free.t4.ng.dl  1   60.98338     60.98338 0.3368572629
#> 4  logSR                 BCS  2   41.80086     41.80086 0.6858983587
#> 5  logSR           FSH.ng.ml  1   46.81673     46.81673 0.4786957795
#> 6  logSR           TSH.ng.ml  1   51.35026     51.35026 0.7382908372
#> 7  logSR      LameStiff_6wks  1   47.90044     47.90044 0.6896928400
#> 8  logSR Fecal.Cort.day.ng.g  1   48.13405     48.13405 0.8783138331
#> 9  logSR        tot.T4.ug.dl  1   54.54233     54.54233 1.0344521752
#> 10 logSR        tot.t3.ng.dl  1   60.72317     60.72317 1.7418921949
#> 11 logSR            LH.ng.ml  1   56.67005     56.67005 1.6388188709
#> 12 logSR           PRL.ng.ml  1   52.76276     52.76276 1.8844820122
#> 13 logSR             GI_6wks  1   54.80946     54.80946 4.3360836778
#> 14    PD       free.t4.ng.dl  1   55.08400     55.08400 0.0006686417
#> 15    PD            LH.ng.ml  1   60.85907     60.85907 0.0065165472
#> 16    PD           TSH.ng.ml  1   54.92420     54.92420 0.0046546277
#> 17    PD        tot.T4.ug.dl  1   54.63473     54.63473 0.0125638571
#> 18    PD Fecal.Cort.day.ng.g  1   50.05345     50.05345 0.0222952921
#> 19    PD            P4.ng.ml  1   47.55158     47.55158 0.1012252772
#> 20    PD      LameStiff_6wks  1   49.41919     49.41919 0.2381128293
#> 21    PD           PRL.ng.ml  1   51.57124     51.57124 0.6865116399
#> 22    PD        tot.t3.ng.dl  1   60.21599     60.21599 0.6701924968
#> 23    PD             GI_6wks  1   48.54187     48.54187 1.1596386946
#> 24    PD                 BCS  2   42.47766     42.47766 1.2326436148
#> 25    PD       Age.July.2012  1   46.76192     46.76192 2.2524353751
#> 26    PD           FSH.ng.ml  1   52.20669     52.20669 3.2132587315
#>         mieco_F      ref_p    mieco_p mieco_dropped same_term
#> 1  0.0279947571 0.86779474 0.86779474          TRUE      TRUE
#> 2  0.1880767539 0.66649897 0.66649897          TRUE      TRUE
#> 3  0.3368572691 0.56378748 0.56378748          TRUE      TRUE
#> 4  0.6858983359 0.50921550 0.50921551          TRUE      TRUE
#> 5  0.4786957656 0.49243090 0.49243090          TRUE      TRUE
#> 6  0.7382908260 0.39420245 0.39420245          TRUE      TRUE
#> 7  0.6896928198 0.41038916 0.41038916          TRUE      TRUE
#> 8  0.8783138302 0.35334266 0.35334266          TRUE      TRUE
#> 9  1.0344521747 0.31360580 0.31360580          TRUE      TRUE
#> 10 1.7418921813 0.19185343 0.19185344          TRUE      TRUE
#> 11 1.6388188182 0.20570309 0.20570310          TRUE      TRUE
#> 12 1.8844819864 0.17563251 0.17563252          TRUE      TRUE
#> 13 4.3360836736 0.04199379 0.04199379         FALSE      TRUE
#> 14 0.0006686415 0.97946397 0.97946397          TRUE      TRUE
#> 15 0.0065165476 0.93592543 0.93592543          TRUE      TRUE
#> 16 0.0046546290 0.94585443 0.94585442          TRUE      TRUE
#> 17 0.0125638572 0.91116396 0.91116396          TRUE      TRUE
#> 18 0.0222952918 0.88190424 0.88190424          TRUE      TRUE
#> 19 0.1012252769 0.75175730 0.75175731          TRUE      TRUE
#> 20 0.2381128320 0.62773051 0.62773051          TRUE      TRUE
#> 21 0.6865116395 0.41117177 0.41117177          TRUE      TRUE
#> 22 0.6701924974 0.41621260 0.41621260          TRUE      TRUE
#> 23 1.1596386934 0.28686335 0.28686335          TRUE      TRUE
#> 24 1.2326436062 0.30173673 0.30173674          TRUE      TRUE
#> 25 2.2524353617 0.14012679 0.14012680          TRUE      TRUE
#> 26 3.2132586436 0.07883873 0.07883874          TRUE      TRUE
#>    relative_difference_F
#> 1               -5.5e-08
#> 2                5.3e-10
#> 3                1.8e-08
#> 4               -3.3e-08
#> 5               -2.9e-08
#> 6               -1.5e-08
#> 7               -2.9e-08
#> 8               -3.3e-09
#> 9               -4.4e-10
#> 10              -7.8e-09
#> 11              -3.2e-08
#> 12              -1.4e-08
#> 13              -9.7e-10
#> 14              -2.8e-07
#> 15               6.6e-08
#> 16               2.8e-07
#> 17               8.6e-09
#> 18              -1.5e-08
#> 19              -2.8e-09
#> 20               1.2e-08
#> 21              -5.3e-10
#> 22               8.4e-10
#> 23              -1.1e-09
#> 24              -7.0e-09
#> 25              -5.9e-09
#> 26              -2.7e-08
```

mieco drops the same terms in the same order: for richness every term
but the GI issues (F(1, 54.81) = 4.34, p = 0.042, the paper’s values),
and for PD all of them, FSH last (F(1, 52.21) = 3.21, p = 0.079, the
paper’s F(1, 52.207) = 3.213). The final richness model is
`log(SR) ~ GI_6wks + (1 | ZooID)`, the paper’s Figure 4A: lower richness
after a recent GI issue, t(54.81) = -2.082, p = 0.042.

``` r

sr_log <- setNames(african$SRlog, rownames(african))
gi_fit <- alpha_lm(sr_log, ~ GI_6wks + (1 | ZooID), data = african,
                   by = 'onedf', reml = FALSE)
gi_fit
#> # A data.frame: 2 × 9
#> # Linear Mixed Model (maximum likelihood): coefficients
#>   metric covariate   estimate     se      t   dof ci_lower ci_upper  p_value
#>   <chr>  <chr>          <dbl>  <dbl>  <dbl> <dbl>    <dbl>    <dbl>    <dbl>
#> 1 sr_log (Intercept)    6.08  0.0424 143     23.4    6       6.17   6.28e-36
#> 2 sr_log GI_6wksY      -0.146 0.0703  -2.08  54.8   -0.287  -0.0055    0.042
#> # Attributes: method, n_samples, formula, by, conf_level, random, random_sd,
#> #   resid_sd, reml, log_lik, n_params, aic, bic, values
gi <- gi_fit[gi_fit$covariate == 'GI_6wksY', ]

gi_tab <- data.frame(
  row.names = c('GI issue: estimate', 'standard error', 'df', 't', 'p',
                'zoo sd', 'residual sd', 'log-likelihood'),
  published = c(NA, NA, 54.81, -2.082, 0.042, NA, NA, NA),
  reference = c(-0.1464777695, 0.07034332465, 54.80945509, -2.082326506,
                0.04199379397, 0.1716178217, 0.1406073087, 15.5506108645),
  mieco     = c(gi$estimate, gi$se, gi$dof, gi$t, gi$p_value,
                attr(gi_fit, 'random_sd'), attr(gi_fit, 'resid_sd'),
                attr(gi_fit, 'log_lik')) )
gi_tab$relative_difference <- signif(gi_tab$mieco / gi_tab$reference - 1, 2)
gi_tab
#>                    published   reference       mieco relative_difference
#> GI issue: estimate        NA -0.14647777 -0.14647777            -4.5e-10
#> standard error            NA  0.07034332  0.07034332             4.3e-10
#> df                    54.810 54.80945509 54.80945508            -1.7e-10
#> t                     -2.082 -2.08232651 -2.08232651            -4.6e-10
#> p                      0.042  0.04199379  0.04199379             2.4e-09
#> zoo sd                    NA  0.17161782  0.17161782            -1.9e-09
#> residual sd               NA  0.14060731  0.14060731             9.1e-10
#> log-likelihood            NA 15.55061086 15.55061086             1.5e-12

boxplot(african$SR ~ african$GI_6wks, names = c('no', 'yes'),
        xlab = 'GI issue in the 6 weeks before sampling',
        ylab = 'ASV richness', col = c('#003f5c', '#ffa600'))
```

![Box plots of ASV richness of 61 African elephants with and without a
GI issue in the six weeks before sampling. Richness is lower after a GI
issue.](case_animal_elephants_files/figure-html/lmm-african-final-1.png)

Every F statistic, degree of freedom and p-value agrees with lmerTest’s
to 6 or more significant digits, and the final model’s estimates to 9.
Closer agreement isn’t expected: mieco finds the exact maximum of the
likelihood, while lme4’s derivative-free optimizer (BOBYQA) stops once
the deviance changes by less than 10^-8, and lmerTest’s degrees of
freedom come from numerical derivatives. The log-likelihoods agree to
all 12 digits printed.

### Asian elephants: Table S6

Zoo was dropped (above), so every step is `drop1(test = 'F')` of a
linear model. Table S6 and the reference
([`step()`](https://rdrr.io/r/stats/step.html)’s table, in its order:
the terms dropped, then the terms kept):

``` r

ref_s6 <- read.table(header = TRUE, text = '
model term                df ref_F          ref_p         pub_F pub_p
SR    GI_6wks              1 0.01964083841  0.88988031565 0.020 0.890
SR    TSH.ng.ml            1 0.04693156017  0.83048758685 0.047 0.830
SR    LameStiff_6wks       1 0.26062239781  0.61455794383 0.261 0.615
SR    P4.ng.ml             1 0.16892402106  0.68471662735 0.169 0.685
SR    LH.ng.ml             1 0.29538533782  0.59160389065 0.295 0.592
SR    BCS_new              3 0.68648173716  0.56842688081 0.686 0.568
SR    Fecal.Cort.day.ng.g  1 0.60713171498  0.44218229303 0.607 0.442
SR    NSAID_Anti           1 0.92339261828  0.34426733237 0.923 0.344
SR    tot.T4.ug.dl         1 1.42526433825  0.24159484114 1.425 0.242
SR    Age.July.2012        1 1.03887948009  0.31572672168 1.039 0.316
SR    free.t4.ng.dl        1 1.29681977589  0.26299458361 1.297 0.263
SR    PRL.ng.ml            1 1.97066044985  0.16944620303 1.971 0.169
SR    FSH.ng.ml            1 3.61560094470  0.06549774979 3.616 0.065
SR    tot.t3.ng.dl         1 4.35070667091  0.04414159236 4.351 0.044
PD    LameStiff_6wks       1 0.007582697237 0.93143395926 0.008 0.931
PD    LH.ng.ml             1 0.044112320694 0.83557771061 0.044 0.836
PD    TSH.ng.ml            1 0.082763917738 0.77616248463 0.083 0.776
PD    tot.T4.ug.dl         1 0.461688330827 0.50333727295 0.462 0.503
PD    free.t4.ng.dl        1 0.194710301803 0.66281767120 0.195 0.663
PD    PRL.ng.ml            1 0.419445118112 0.52289222499 0.419 0.523
PD    Fecal.Cort.day.ng.g  1 0.358819780179 0.55415567725 0.359 0.554
PD    BCS_new              3 1.081591153928 0.37295018280 1.082 0.373
PD    NSAID_Anti           1 0.615957084276 0.43851054766 0.616 0.439
PD    GI_6wks              1 0.111124735772 0.74104171948 0.111 0.741
PD    FSH.ng.ml            1 0.809861845761 0.37468157326 0.810 0.375
PD    P4.ng.ml             1 3.093601852771 0.08759888902 3.094 0.088
PD    Age.July.2012        1 2.515848585220 0.12170166675 2.516 0.122
PD    tot.t3.ng.dl         1 3.862755471357 0.05712060116 3.863 0.057
')
mieco_s6 <- rbind(cbind(model = 'SR', as_sr$fixed), cbind(model = 'PD', as_pd$fixed))
s6 <- cbind(ref_s6[, c('model', 'term', 'df', 'pub_F', 'ref_F')],
            mieco_F = mieco_s6$F,
            ref_s6[, c('pub_p', 'ref_p')],
            mieco_p = mieco_s6$p,
            mieco_dropped = mieco_s6$dropped)
s6$same_term <- mieco_s6$term == ref_s6$term & mieco_s6$df == ref_s6$df
s6$difference_F <- signif(s6$mieco_F - s6$ref_F, 2)
s6
#>    model                term df pub_F       ref_F     mieco_F pub_p      ref_p
#> 1     SR             GI_6wks  1 0.020 0.019640838 0.019640838 0.890 0.88988032
#> 2     SR           TSH.ng.ml  1 0.047 0.046931560 0.046931560 0.830 0.83048759
#> 3     SR      LameStiff_6wks  1 0.261 0.260622398 0.260622398 0.615 0.61455794
#> 4     SR            P4.ng.ml  1 0.169 0.168924021 0.168924021 0.685 0.68471663
#> 5     SR            LH.ng.ml  1 0.295 0.295385338 0.295385338 0.592 0.59160389
#> 6     SR             BCS_new  3 0.686 0.686481737 0.686481737 0.568 0.56842688
#> 7     SR Fecal.Cort.day.ng.g  1 0.607 0.607131715 0.607131715 0.442 0.44218229
#> 8     SR          NSAID_Anti  1 0.923 0.923392618 0.923392618 0.344 0.34426733
#> 9     SR        tot.T4.ug.dl  1 1.425 1.425264338 1.425264338 0.242 0.24159484
#> 10    SR       Age.July.2012  1 1.039 1.038879480 1.038879480 0.316 0.31572672
#> 11    SR       free.t4.ng.dl  1 1.297 1.296819776 1.296819776 0.263 0.26299458
#> 12    SR           PRL.ng.ml  1 1.971 1.970660450 1.970660450 0.169 0.16944620
#> 13    SR           FSH.ng.ml  1 3.616 3.615600945 3.615600945 0.065 0.06549775
#> 14    SR        tot.t3.ng.dl  1 4.351 4.350706671 4.350706671 0.044 0.04414159
#> 15    PD      LameStiff_6wks  1 0.008 0.007582697 0.007582697 0.931 0.93143396
#> 16    PD            LH.ng.ml  1 0.044 0.044112321 0.044112321 0.836 0.83557771
#> 17    PD           TSH.ng.ml  1 0.083 0.082763918 0.082763918 0.776 0.77616248
#> 18    PD        tot.T4.ug.dl  1 0.462 0.461688331 0.461688331 0.503 0.50333727
#> 19    PD       free.t4.ng.dl  1 0.195 0.194710302 0.194710302 0.663 0.66281767
#> 20    PD           PRL.ng.ml  1 0.419 0.419445118 0.419445118 0.523 0.52289222
#> 21    PD Fecal.Cort.day.ng.g  1 0.359 0.358819780 0.358819780 0.554 0.55415568
#> 22    PD             BCS_new  3 1.082 1.081591154 1.081591154 0.373 0.37295018
#> 23    PD          NSAID_Anti  1 0.616 0.615957084 0.615957084 0.439 0.43851055
#> 24    PD             GI_6wks  1 0.111 0.111124736 0.111124736 0.741 0.74104172
#> 25    PD           FSH.ng.ml  1 0.810 0.809861846 0.809861846 0.375 0.37468157
#> 26    PD            P4.ng.ml  1 3.094 3.093601853 3.093601853 0.088 0.08759889
#> 27    PD       Age.July.2012  1 2.516 2.515848585 2.515848585 0.122 0.12170167
#> 28    PD        tot.t3.ng.dl  1 3.863 3.862755471 3.862755471 0.057 0.05712060
#>       mieco_p mieco_dropped same_term difference_F
#> 1  0.88988032          TRUE      TRUE      2.5e-12
#> 2  0.83048759          TRUE      TRUE     -1.1e-12
#> 3  0.61455794          TRUE      TRUE      1.6e-12
#> 4  0.68471663          TRUE      TRUE     -6.6e-14
#> 5  0.59160389          TRUE      TRUE      2.0e-12
#> 6  0.56842688          TRUE      TRUE     -4.1e-12
#> 7  0.44218229          TRUE      TRUE      1.1e-12
#> 8  0.34426733          TRUE      TRUE      1.4e-12
#> 9  0.24159484          TRUE      TRUE      4.2e-12
#> 10 0.31572672          TRUE      TRUE      3.9e-12
#> 11 0.26299458          TRUE      TRUE      2.1e-12
#> 12 0.16944620          TRUE      TRUE     -3.4e-12
#> 13 0.06549775          TRUE      TRUE     -2.1e-12
#> 14 0.04414159         FALSE      TRUE      2.6e-12
#> 15 0.93143396          TRUE      TRUE     -1.1e-13
#> 16 0.83557771          TRUE      TRUE      4.8e-13
#> 17 0.77616248          TRUE      TRUE      3.0e-13
#> 18 0.50333727          TRUE      TRUE      2.8e-13
#> 19 0.66281767          TRUE      TRUE      2.3e-13
#> 20 0.52289222          TRUE      TRUE     -5.4e-14
#> 21 0.55415568          TRUE      TRUE     -1.4e-13
#> 22 0.37295018          TRUE      TRUE      2.2e-13
#> 23 0.43851055          TRUE      TRUE     -4.6e-13
#> 24 0.74104172          TRUE      TRUE      6.5e-14
#> 25 0.37468157          TRUE      TRUE      4.7e-13
#> 26 0.08759889          TRUE      TRUE     -9.3e-15
#> 27 0.12170167          TRUE      TRUE      7.2e-14
#> 28 0.05712060          TRUE      TRUE     -3.2e-13
```

mieco drops the same terms in the same order, keeps total T3 for
richness and nothing for PD, and every F agrees with R’s
[`drop1()`](https://rdrr.io/r/stats/add1.html) to rounding. The richness
model the selection ends with is the paper’s Figure 4B,
`SR ~ tot.t3.ng.dl`, an ordinary linear model:

``` r

t3_fit <- alpha_lm(setNames(asian$SR, rownames(asian)), ~ tot.t3.ng.dl,
                   data = asian, by = 'onedf')
t3_fit
#> # A data.frame: 2 × 9
#> # Linear Model: coefficients
#>   metric covariate    estimate     se     t   dof ci_lower ci_upper  p_value
#>   <chr>  <chr>           <dbl>  <dbl> <dbl> <dbl>    <dbl>    <dbl>    <dbl>
#> 1 x      (Intercept)    411    67.9    6.05    36 273        549    5.87e-07
#> 2 x      tot.t3.ng.dl     1.39  0.667  2.09    36   0.0385     2.74   0.0441
#> # Attributes: method, n_samples, formula, by, conf_level, r_squared,
#> #   adj_r_squared, log_lik, n_params, aic, bic, values
slope <- t3_fit[t3_fit$covariate == 'tot.t3.ng.dl', ]

t3_tab <- data.frame(
  row.names = c('slope (ASVs per ng/dl)', 'standard error', 'F (t squared)', 'p', 'adjusted R2'),
  published = c(NA, NA, 4.351, 0.0441, 0.083),
  reference = c(1.3906787792, 0.6667252852, 4.350706671, 0.04414159236, 0.0830396032),
  mieco     = c(slope$estimate, slope$se, slope$t^2, slope$p_value,
                attr(t3_fit, 'adj_r_squared')) )
t3_tab$difference <- signif(t3_tab$mieco - t3_tab$reference, 2)
t3_tab
#>                        published  reference      mieco difference
#> slope (ASVs per ng/dl)        NA 1.39067878 1.39067878    1.5e-11
#> standard error                NA 0.66672529 0.66672529   -1.9e-12
#> F (t squared)             4.3510 4.35070667 4.35070667   -8.7e-11
#> p                         0.0441 0.04414159 0.04414159   -4.0e-12
#> adjusted R2               0.0830 0.08303960 0.08303960    3.0e-12

plot(asian$tot.t3.ng.dl, asian$SR, xlab = 'Total T3 (ng/dl)',
     ylab = 'ASV richness', main = 'Asian elephants')
abline(t3_fit$estimate[1], slope$estimate, col = 'red')
```

![ASV richness of 38 Asian elephants against total T3, with the
least-squares line rising from about 480 to
640.](case_animal_elephants_files/figure-html/lmm-asian-final-1.png)

These agree with [`lm()`](https://rdrr.io/r/stats/lm.html) (through
[`step()`](https://rdrr.io/r/stats/step.html)) to the 10 significant
digits the reference was printed with, and with the paper: richness
rises by about 1.4 ASVs per ng/dl of total T3 (p = 0.044, adjusted R² =
8.3%).

### By REML: a check, not the paper’s fit

`lmer()` fits by REML by default, and so does
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md).
As a check of mieco’s REML fit on these data, the full African models
(all 13 variables), by REML, against lmerTest’s
[`drop1()`](https://rdrr.io/r/stats/add1.html) of the same REML fits
(reference script, “Check, not the paper”):

``` r

ref_drop1 <- read.table(header = TRUE, text = '
term                SR_F          SR_den_df   SR_p         PD_F            PD_den_df   PD_p
P4.ng.ml            0.00386400442 37.14598601 0.9507678047 5.574393621e-02 39.92804994 0.81456084731
PRL.ng.ml           2.03481009755 32.73796071 0.1632009815 5.939614360e-01 36.17109599 0.44589641982
LH.ng.ml            2.06868154715 44.56902342 0.1573368465 2.923354265e-02 45.85001985 0.86499323704
FSH.ng.ml           0.33641981582 34.99965691 0.5656186872 3.187049449e+00 38.27866513 0.08214966533
Fecal.Cort.day.ng.g 0.65475562770 35.91843440 0.4237454408 1.947740603e-03 39.43550991 0.96502093591
tot.T4.ug.dl        0.78043754232 43.46491278 0.3818677262 1.755101222e-03 41.08682921 0.96678618574
tot.t3.ng.dl        2.16341433175 43.15239231 0.1485852989 6.390605341e-01 45.19564897 0.42823274505
free.t4.ng.dl       0.27890481135 44.43649355 0.6000475551 2.084722212e-05 42.39554097 0.99637838831
TSH.ng.ml           0.58822304001 38.76706251 0.4477528713 1.991250263e-02 42.23265840 0.88845267804
BCS                 0.40420582426 31.16214386 0.6709559473 7.333052858e-01 34.33414247 0.48768985826
GI_6wks             1.90319550734 37.22344735 0.1759528966 5.903991672e-01 40.09312264 0.44676727300
LameStiff_6wks      0.57550396039 37.08895487 0.4528742297 2.827252510e-01 40.06594058 0.59785658253
Age.July.2012       0.14080885882 36.02339401 0.7096786547 2.397519129e+00 38.85478096 0.12963539389
')
f_full <- update(f_af, ~ . + (1 | ZooID))
full_sr <- alpha_lm(sr_log, f_full, data = african, by = 'margin')
full_pd <- alpha_lm(setNames(african$PD, rownames(african)), f_full,
                    data = african, by = 'margin')
stopifnot(identical(full_sr$term, ref_drop1$term), identical(full_pd$term, ref_drop1$term))
dif <- function (a, b) signif(max(abs(a - b)), 2)
rel <- function (a, b) signif(max(abs(a / b - 1)), 2)
drop1_tab <- data.frame(
  row.names = c('log(SR)', 'PD'),
  max_difference_F   = c(dif(full_sr$f, ref_drop1$SR_F), dif(full_pd$f, ref_drop1$PD_F)),
  max_difference_p   = c(dif(full_sr$p_value, ref_drop1$SR_p), dif(full_pd$p_value, ref_drop1$PD_p)),
  max_relative_difference_den_df = c(rel(full_sr$den_df, ref_drop1$SR_den_df),
                                     rel(full_pd$den_df, ref_drop1$PD_den_df)),
  reference_logLik = c(-21.5814070031, -200.197237124),
  mieco_logLik     = c(attr(full_sr, 'log_lik'), attr(full_pd, 'log_lik')) )
drop1_tab
#>         max_difference_F max_difference_p max_relative_difference_den_df
#> log(SR)          5.7e-08          1.1e-08                        4.1e-09
#> PD               8.3e-07          2.0e-07                        5.2e-08
#>         reference_logLik mieco_logLik
#> log(SR)        -21.58141    -21.58141
#> PD            -200.19724   -200.19724

# The final richness model, by REML.
gi_reml <- alpha_lm(sr_log, ~ GI_6wks + (1 | ZooID), data = african, by = 'onedf')
gi_r    <- gi_reml[gi_reml$covariate == 'GI_6wksY', ]
gi_reml_tab <- data.frame(
  row.names = c('GI issue: estimate', 'standard error', 'df', 't', 'p', 'zoo sd', 'residual sd'),
  reference_REML = c(-0.1466164039, 0.07131971498, 53.20288925, -2.055762617,
                     0.04472697260, 0.1774152707, 0.1420381897),
  mieco_REML     = c(gi_r$estimate, gi_r$se, gi_r$dof, gi_r$t, gi_r$p_value,
                     attr(gi_reml, 'random_sd'), attr(gi_reml, 'resid_sd')) )
gi_reml_tab
#>                    reference_REML  mieco_REML
#> GI issue: estimate    -0.14661640 -0.14661640
#> standard error         0.07131971  0.07131972
#> df                    53.20288925 53.20288918
#> t                     -2.05576262 -2.05576261
#> p                      0.04472697  0.04472697
#> zoo sd                 0.17741527  0.17741527
#> residual sd            0.14203819  0.14203819
```

They agree as the maximum likelihood fits do: F statistics and p-values
to within 10^-6, degrees of freedom to 7 significant digits, and the
REML log-likelihoods (lme4’s
[`logLik()`](https://rdrr.io/r/stats/logLik.html) of a REML fit) to the
digits printed. By REML the GI effect of the final model is t(53.2) =
-2.06, p = 0.045, so the paper’s conclusion doesn’t hinge on maximum
likelihood.

## Health and hormones: per-ASV mixed models

The paper also tested each abundant ASV against the same variables
(Additional files 4 and 5). The authors’ code (chunks “African lmer rel
abund” and “Asian lmer rel abund”) takes the elephants of zoos with two
or more elephants, turns each sample into proportions, keeps the ASVs
whose proportions sum to more than 0.05 and that are in at least five
samples (257 African and 161 Asian ASVs; the TITAN section below uses
the same African table), and fits each ASV’s log(proportion + 1) with
`lme4::lmer(REML = FALSE)`, zoo (`ZooNo`) as a random intercept. Each
variable is tested with `car::Anova()`, Wald chi-square tests (type II),
the p-values adjusted with Benjamini-Hochberg over the ASVs for each
variable, rounded to four decimals, and called when below 0.05.

[`filter_features()`](https://cmmr.github.io/mieco/reference/filter_features.md)
says the filter in one call. On a table of proportions the table’s total
is the number of samples, so proportions summing to more than 0.05 are a
share of the table’s total above 0.05 / n (`total`, which like
`prevalence` is a fraction below 1 and inclusive: the authors’ “more
than” and “at least” differ only for an ASV summing to exactly 0.05, and
the check below finds none), and five samples is `prevalence = 5`.
[`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md) takes
the response as it is with `norm = 'none'`, so the transformation is one
line of base R; `statistic = 'wald'` gives `car::Anova()`’s Wald
chi-square tests (`by = 'margin'`: in a model without interactions,
every term, which is car’s type II table), and `reml = FALSE` the
maximum likelihood fits:

``` r

asv_props <- function (s) {
  x <- counts[s, ]
  p <- x / rowSums(x)
  filter_features(p, total = 0.05 / nrow(p), prevalence = 5)
}
# The authors' filter, in base R: the same ASVs.
stopifnot(all(vapply(list(af, as), function (s) {
  p <- counts[s, ] / rowSums(counts[s, ])
  identical(colnames(asv_props(s)), colnames(p)[colSums(p) > 0.05 & colSums(p > 0) >= 5])
}, logical(1))))
asv_wald <- function (s, terms) {
  da_lm(log1p(asv_props(s)), reformulate(c(terms, '(1 | ZooNo)')), data = meta[s, ],
        by = 'margin', statistic = 'wald', reml = FALSE, norm = 'none', p_adjust = 'BH')
}
af_asv <- asv_wald(af, african_terms)
as_asv <- asv_wald(as, asian_terms)
c(African = length(unique(af_asv$feature)), Asian = length(unique(as_asv$feature)))
#> African   Asian 
#>     257     161
af_asv[af_asv$feature == 'ASV216', ]
#> # A data.frame: 13 × 7
#> # Linear Model
#>      feature term                   df    chisq p_value p_adjusted reject
#>      <chr>   <chr>               <int>    <dbl>   <dbl>      <dbl>  <lgl>
#> 2198 ASV216  P4.ng.ml                1    0.283 0.595       0.961   FALSE
#> 2199 ASV216  PRL.ng.ml               1    0.696 0.404       0.829   FALSE
#> 2200 ASV216  LH.ng.ml                1   0.0205 0.886       0.956   FALSE
#> 2201 ASV216  FSH.ng.ml               1     8.11 0.0044      0.0754  FALSE
#> 2202 ASV216  Fecal.Cort.day.ng.g     1     2.88 0.0897      0.466   FALSE
#> 2203 ASV216  tot.T4.ug.dl            1     0.23 0.632       0.93    FALSE
#> 2204 ASV216  tot.t3.ng.dl            1     3.74 0.053       0.439   FALSE
#> 2205 ASV216  free.t4.ng.dl           1     1.26 0.261       0.764   FALSE
#> 2206 ASV216  TSH.ng.ml               1     8.14 0.00433     0.186   FALSE
#> 2207 ASV216  BCS                     2     3.08 0.214       0.51    FALSE
#> 2208 ASV216  GI_6wks                 1  0.00123 0.972       0.991   FALSE
#> 2209 ASV216  LameStiff_6wks          1  1.7e-05 0.997       0.997   FALSE
#> 2210 ASV216  Age.July.2012           1 0.000437 0.983       0.985   FALSE
#> # Attributes: method, formula, by, statistic, norm, pseudocount, conf_level,
#> #   alpha, p_adjust, log_base, design, mean, resid_sd, reml, random,
#> #   random_sd, log_lik, n_params, aic, bic, n_samples
```

The reference reruns the authors’ loops with lme4 2.1.0 and car 3.1.5
(`reference_lmm.r`, last sections), and then the same models with lme4’s
deviance function minimized from three more starts (“polished”). Two
checks against it: the `car::Anova()` tables of the two ASVs the authors
examined by hand, and the sum of each variable’s chi-squares over all
the ASVs (of the polished fits):

``` r

ref_one <- read.table(header = TRUE, text = '
term                ASV216_chisq      ASV209_chisq
P4.ng.ml            2.833704764e-01   0.74383131550
PRL.ng.ml           6.957998636e-01   8.05914911932
LH.ng.ml            2.054417730e-02   0.37004505809
FSH.ng.ml           8.110133451e+00   0.00374519179
Fecal.Cort.day.ng.g 2.879832861e+00   0.91645990166
tot.T4.ug.dl        2.299272027e-01   6.12790100207
tot.t3.ng.dl        3.743585537e+00   7.18717983410
free.t4.ng.dl       1.262939146e+00   2.45030003037
TSH.ng.ml           8.138590728e+00   2.60866095486
BCS                 3.081848154e+00   NA
BCS_new             NA                31.65177914383
GI_6wks             1.230536429e-03   7.99070870024
LameStiff_6wks      1.702377673e-05   0.67575308045
Age.July.2012       4.367470107e-04   2.53091656593
NSAID_Anti          NA                5.80471461349
')
one <- function (res, asv) setNames(res$chisq[res$feature == asv], res$term[res$feature == asv])
ref_one$mieco_ASV216 <- unname(one(af_asv, 'ASV216')[ref_one$term])
ref_one$mieco_ASV209 <- unname(one(as_asv, 'ASV209')[ref_one$term])
ref_one
#>                   term ASV216_chisq ASV209_chisq mieco_ASV216 mieco_ASV209
#> 1             P4.ng.ml 2.833705e-01  0.743831316 2.833705e-01  0.743831317
#> 2            PRL.ng.ml 6.957999e-01  8.059149119 6.957999e-01  8.059149116
#> 3             LH.ng.ml 2.054418e-02  0.370045058 2.054418e-02  0.370045063
#> 4            FSH.ng.ml 8.110133e+00  0.003745192 8.110133e+00  0.003745192
#> 5  Fecal.Cort.day.ng.g 2.879833e+00  0.916459902 2.879833e+00  0.916459911
#> 6         tot.T4.ug.dl 2.299272e-01  6.127901002 2.299272e-01  6.127901001
#> 7         tot.t3.ng.dl 3.743586e+00  7.187179834 3.743586e+00  7.187179816
#> 8        free.t4.ng.dl 1.262939e+00  2.450300030 1.262939e+00  2.450300023
#> 9            TSH.ng.ml 8.138591e+00  2.608660955 8.138591e+00  2.608660961
#> 10                 BCS 3.081848e+00           NA 3.081848e+00           NA
#> 11             BCS_new           NA 31.651779144           NA 31.651779080
#> 12             GI_6wks 1.230536e-03  7.990708700 1.230537e-03  7.990708720
#> 13      LameStiff_6wks 1.702378e-05  0.675753080 1.702379e-05  0.675753077
#> 14       Age.July.2012 4.367470e-04  2.530916566 4.367470e-04  2.530916560
#> 15          NSAID_Anti           NA  5.804714613           NA  5.804714618

ref_sums <- read.table(header = TRUE, text = '
term                African_sum  Asian_sum
P4.ng.ml            342.2851225  431.4204627
PRL.ng.ml           576.0674693  527.3042878
LH.ng.ml            397.9565419  587.6545031
FSH.ng.ml           538.3599820  512.5405095
Fecal.Cort.day.ng.g 421.6547349  531.9739086
tot.T4.ug.dl        315.3944672  644.8344103
tot.t3.ng.dl        371.5708433  806.2286782
free.t4.ng.dl       337.4124224  571.5988826
TSH.ng.ml           362.8415609  729.1513671
BCS                 1010.904434  NA
BCS_new             NA           1693.242297
GI_6wks             409.3671221  610.5414587
LameStiff_6wks      395.5644714  352.7343166
Age.July.2012       616.7060497  444.7535818
NSAID_Anti          NA           499.8719043
')
sums <- function (res) tapply(res$chisq, res$term, sum)
ref_sums$mieco_African <- as.vector(sums(af_asv)[ref_sums$term])
ref_sums$mieco_Asian   <- as.vector(sums(as_asv)[ref_sums$term])
ref_sums
#>                   term African_sum Asian_sum mieco_African mieco_Asian
#> 1             P4.ng.ml    342.2851  431.4205      342.2851    431.4205
#> 2            PRL.ng.ml    576.0675  527.3043      576.0675    527.3043
#> 3             LH.ng.ml    397.9565  587.6545      397.9565    587.6545
#> 4            FSH.ng.ml    538.3600  512.5405      538.3600    512.5405
#> 5  Fecal.Cort.day.ng.g    421.6547  531.9739      421.6547    531.9739
#> 6         tot.T4.ug.dl    315.3945  644.8344      315.3945    644.8344
#> 7         tot.t3.ng.dl    371.5708  806.2287      371.5708    806.2286
#> 8        free.t4.ng.dl    337.4124  571.5989      337.4124    571.5988
#> 9            TSH.ng.ml    362.8416  729.1514      362.8416    729.1514
#> 10                 BCS   1010.9044        NA     1010.9044          NA
#> 11             BCS_new          NA 1693.2423            NA   1693.2423
#> 12             GI_6wks    409.3671  610.5415      409.3671    610.5414
#> 13      LameStiff_6wks    395.5645  352.7343      395.5645    352.7343
#> 14       Age.July.2012    616.7060  444.7536      616.7060    444.7536
#> 15          NSAID_Anti          NA  499.8719            NA    499.8719
```

The chi-squares agree with lme4’s and car’s to 7 or more significant
digits. Then the paper’s result, the ASVs called for each variable,
against the published tables. The authors’ Asian loop takes the
variables by their column positions, and its labels follow another
order: in Additional file 5, the rows labelled “LH” are the tests of
FSH, those labelled “FSH” of fecal glucocorticoid metabolites (FGM), and
those labelled “FGM” of LH (the reference shows that each published set
is exactly the set of one variable’s tests, these three rotated). The
published sets, by the variable actually tested:

``` r

asv <- function (...) paste0('ASV', c(...))
paper <- list(
  African = list(
    PRL.ng.ml           = asv(127, 143, 145, 160, 169, 181, 215, 219, 268, 284, 330, 356, 401, 41, 6, 70, 90),
    LH.ng.ml            = asv(186, 546, 89),
    FSH.ng.ml           = asv(100, 126, 134, 175, 176, 25, 272, 290, 330, 34, 89),
    Fecal.Cort.day.ng.g = asv(103, 176, 546, 83),
    BCS                 = asv(126, 176, 199, 207, 241, 259, 335, 35, 396, 397, 443, 575, 583, 631, 656, 66, 74),
    LameStiff_6wks      = asv(167, 186, 22, 311, 351, 440, 491, 51),
    Age.July.2012       = asv(100, 143, 145, 149, 169, 177, 198, 26, 272, 284, 290, 330, 36, 401, 41, 440, 546, 6) ),
  Asian = list(
    P4.ng.ml            = asv(101, 128, 13, 145, 21, 239, 26, 34, 362, 45, 455, 476, 52, 63, 76, 78, 8, 88),
    PRL.ng.ml           = asv(101, 11, 114, 143, 196, 2, 209, 221, 230, 28, 280, 296, 323, 357, 385, 504, 54, 77, 80, 85, 93),
    LH.ng.ml            = asv(101, 106, 11, 13, 146, 170, 208, 21, 215, 3, 34, 355, 36, 40, 43, 54),
    FSH.ng.ml           = asv(101, 114, 136, 144, 145, 26, 28, 283, 323, 357, 495, 504, 54, 69, 9),
    Fecal.Cort.day.ng.g = asv(101, 11, 143, 144, 146, 151, 196, 2, 28, 280, 3, 309, 355, 357, 43, 504, 54, 6, 64, 77, 9),
    tot.T4.ug.dl        = asv(1, 101, 138, 143, 144, 145, 215, 265, 283, 309, 357, 36, 43, 50, 504, 54, 83, 93),
    tot.t3.ng.dl        = asv(1, 101, 116, 124, 138, 139, 143, 147, 173, 209, 236, 25, 263, 316, 323, 352, 357,
                              385, 41, 43, 5, 504, 51, 521, 54, 59, 63, 77, 83, 88, 93),
    free.t4.ng.dl       = asv(101, 139, 145, 236, 265, 28, 283, 309, 323, 33, 357, 43, 5, 50, 504, 77, 83),
    TSH.ng.ml           = asv(101, 109, 11, 2, 220, 26, 283, 357, 39, 428, 476, 504, 51, 55, 59, 63, 73, 78, 93, 94),
    BCS_new             = asv(1, 101, 109, 113, 119, 138, 139, 143, 144, 145, 15, 170, 2, 209, 215, 220, 23, 239,
                              242, 25, 251, 265, 28, 280, 29, 296, 309, 316, 323, 33, 34, 352, 355, 357, 36, 41,
                              428, 43, 45, 47, 476, 504, 51, 521, 54, 58, 59, 63, 78, 80, 93, 94),
    GI_6wks             = asv(143, 146, 150, 163, 173, 208, 209, 221, 251, 28, 280, 296, 323, 352, 355, 39, 4,
                              428, 43, 64, 80),
    LameStiff_6wks      = asv(1, 101, 139, 163, 323, 4, 51),
    Age.July.2012       = asv(101, 13, 131, 138, 146, 147, 26, 3, 309, 50, 54, 63, 71, 8, 94),
    NSAID_Anti          = asv(100, 101, 109, 150, 221, 251, 33, 355, 41, 51, 6, 80, 93) ) )

called <- function (res, term) res$feature[res$term == term & round(res$p_adjusted, 4) < 0.05]
compare_sets <- function (res, pub) {
  terms <- unique(res$term)
  data.frame(
    row.names  = terms,
    paper      = vapply(terms, function (t) length(pub[[t]]), 1L),
    mieco      = vapply(terms, function (t) length(called(res, t)), 1L),
    both       = vapply(terms, function (t) length(intersect(called(res, t), pub[[t]])), 1L),
    mieco_only = vapply(terms, function (t) paste(setdiff(called(res, t), pub[[t]]), collapse = ' '), ''),
    paper_only = vapply(terms, function (t) paste(setdiff(pub[[t]], called(res, t)), collapse = ' '), '') )
}
af_sets <- compare_sets(af_asv, paper$African)
as_sets <- compare_sets(as_asv, paper$Asian)
af_sets
#>                     paper mieco both mieco_only paper_only
#> P4.ng.ml                0     0    0                      
#> PRL.ng.ml              17    17   17                      
#> LH.ng.ml                3     3    3                      
#> FSH.ng.ml              11    11   11                      
#> Fecal.Cort.day.ng.g     4     4    4                      
#> tot.T4.ug.dl            0     0    0                      
#> tot.t3.ng.dl            0     0    0                      
#> free.t4.ng.dl           0     0    0                      
#> TSH.ng.ml               0     0    0                      
#> BCS                    17    17   17                      
#> GI_6wks                 0     0    0                      
#> LameStiff_6wks          8     8    8                      
#> Age.July.2012          18    18   18
as_sets
#>                     paper mieco both
#> P4.ng.ml               18    19   18
#> PRL.ng.ml              21    23   21
#> LH.ng.ml               16    16   16
#> FSH.ng.ml              15    15   15
#> Fecal.Cort.day.ng.g    21    21   21
#> tot.T4.ug.dl           18    19   18
#> tot.t3.ng.dl           31    32   31
#> free.t4.ng.dl          17    18   17
#> TSH.ng.ml              20    21   20
#> BCS_new                52    59   52
#> GI_6wks                21    22   21
#> LameStiff_6wks          7     7    7
#> Age.July.2012          15    17   15
#> NSAID_Anti             13    13   13
#>                                                         mieco_only paper_only
#> P4.ng.ml                                                    ASV112           
#> PRL.ng.ml                                            ASV352 ASV112           
#> LH.ng.ml                                                                     
#> FSH.ng.ml                                                                    
#> Fecal.Cort.day.ng.g                                                          
#> tot.T4.ug.dl                                                ASV112           
#> tot.t3.ng.dl                                                ASV112           
#> free.t4.ng.dl                                               ASV112           
#> TSH.ng.ml                                                   ASV112           
#> BCS_new             ASV263 ASV166 ASV112 ASV237 ASV83 ASV79 ASV100           
#> GI_6wks                                                     ASV112           
#> LameStiff_6wks                                                               
#> Age.July.2012                                        ASV455 ASV112           
#> NSAID_Anti
```

For the African elephants, mieco calls exactly the paper’s 78
ASV-variable pairs. For the Asian elephants it calls all of the paper’s
285 and 17 more. They come from one ASV: lme4’s default fit of ASV112
stops on the boundary (no zoo variance), with a log-likelihood 4.2 below
the maximum, which mieco finds. With the maximum likelihood fit,
ASV112’s tests change a great deal (its chi-squares for total T4 and TSH
are 111 and 119), it is called for nine variables, and the
Benjamini-Hochberg adjustment, which depends on every ASV’s p-value,
then calls eight other pairs as well. The reference’s polished lme4 fits
give mieco’s sets exactly (`reference_lmm_output.txt`, “Asian elephants,
polished fits”); its rerun of the authors’ code, without polishing,
gives the paper’s sets exactly. So the difference is lme4’s optimizer,
not the model or the test.

## Threshold indicator taxa: prolactin

The paper also looked for ASVs whose abundance changes sharply at some
hormone concentration, with TITAN (threshold indicator taxa analysis,
TITAN2 package): for every split of the elephants along the hormone,
each ASV’s indicator value for the two sides, standardized by
permutation into a z score; each ASV’s change point is the split of its
largest z, and the sums of z over the ASVs that decrease (z−) and
increase (z+) locate change points of the whole community. Bootstrap
resamples tell which ASVs respond reliably and in a consistent direction
(purity and reliability of at least 0.95). Its Figure 5 shows prolactin
in the African elephants of zoos with two or more elephants: “a
collective positive changepoint identified at 17.7 ng/ml”.

The authors’ code (chunk “Titan African block”) takes the 61 African
elephants, turns each sample into proportions, keeps the ASVs whose
proportions sum to more than 0.05 and that are in at least five samples
(the paper’s 257 ASVs), and runs
[`titan()`](https://cmmr.github.io/mieco/reference/titan.md) with its
defaults: 250 permutations and 500 bootstrap resamples. The same here,
with mieco’s
[`titan()`](https://cmmr.github.io/mieco/reference/titan.md), whose
defaults are TITAN2’s:

``` r

prl_x <- asv_props(af)   # filter_features(p, total = 0.05 / nrow(p), prevalence = 5)
dim(prl_x)
#> [1]  61 257

prl <- titan(prl_x, 'PRL.ng.ml', meta[af, ], seed = 1)
attr(prl, 'community')
#>        change_point       q05       q10       q50       q90       q95
#> sumz-      7.544692  5.036366  6.220469  7.544692  9.972813 11.458731
#> sumz+     18.668800 14.071560 17.412954 18.800133 33.165716 45.607692
#> fsumz-     7.544692  6.927445  7.360427  7.625385  9.943889  9.972813
#> fsumz+    20.852415 15.902500 18.138731 20.228815 22.663177 23.162429
```

The reference is TITAN2 2.4.4 run the authors’ way (its output is in
[`reference_titan_output.txt`](https://github.com/cmmr/mieco/blob/main/vignettes/articles/case_animal_elephants/reference_titan_output.txt),
from
[`reference_titan.r`](https://github.com/cmmr/mieco/blob/main/vignettes/articles/case_animal_elephants/reference_titan.r)).
The z scores come from random permutations and the diagnostics from
random resamples, so two runs of TITAN2 differ too: the comparison is of
the community change points with their bootstrap ranges, and of which
ASVs come out as pure and reliable indicators.

``` r

# TITAN2's sumz.cp and its pure and reliable ASVs (reference_titan_output.txt).
ref_cp <- read.table(header = TRUE, text = '
row     cp        q05       q50       q95
sumz-   7.544692  4.757085  7.544692  11.45873
sumz+  17.723531 14.067906 18.800133  39.69503
fsumz-  9.943889  6.987699  7.696038  10.00529
fsumz+ 22.425652  9.943889 19.215333  23.16243
')
ref_minus <- c('ASV292', 'ASV575', 'ASV92', 'ASV452', 'ASV65')
ref_plus  <- c('ASV108', 'ASV20', 'ASV300', 'ASV64', 'ASV334', 'ASV160', 'ASV177',
               'ASV135', 'ASV219', 'ASV1', 'ASV28', 'ASV228', 'ASV85', 'ASV26',
               'ASV76', 'ASV138', 'ASV61', 'ASV583', 'ASV180', 'ASV414', 'ASV44')

cm <- attr(prl, 'community')
titan_tab <- data.frame(
  row.names       = ref_cp$row,
  paper           = c(NA, 17.7, NA, NA),
  TITAN2          = ref_cp$cp,
  TITAN2_5_to_95  = sprintf('%.1f-%.1f', ref_cp$q05, ref_cp$q95),
  mieco           = cm$change_point,
  mieco_5_to_95   = sprintf('%.1f-%.1f', cm$q05, cm$q95) )
titan_tab
#>        paper    TITAN2 TITAN2_5_to_95     mieco mieco_5_to_95
#> sumz-     NA  7.544692       4.8-11.5  7.544692      5.0-11.5
#> sumz+   17.7 17.723531      14.1-39.7 18.668800     14.1-45.6
#> fsumz-    NA  9.943889       7.0-10.0  7.544692      6.9-10.0
#> fsumz+    NA 22.425652       9.9-23.2 20.852415     15.9-23.2

ind <- prl$feature[prl$indicator %in% TRUE]
grp <- as.character(prl$group[prl$indicator %in% TRUE])
indicators <- data.frame(
  row.names = c('z- (decreasing)', 'z+ (increasing)'),
  TITAN2 = c(length(ref_minus), length(ref_plus)),
  mieco  = c(sum(grp == 'z-'), sum(grp == 'z+')),
  both   = c(length(intersect(ref_minus, ind[grp == 'z-'])),
             length(intersect(ref_plus,  ind[grp == 'z+']))) )
indicators
#>                 TITAN2 mieco both
#> z- (decreasing)      5     5    4
#> z+ (increasing)     21    23   19

# The ASVs that are indicators in one run and not the other.
differ <- setdiff(union(c(ref_minus, ref_plus), ind), intersect(c(ref_minus, ref_plus), ind))
prl[prl$feature %in% differ, c('feature', 'group', 'change_point', 'purity', 'reliability')]
#>     feature group change_point purity reliability
#> 20   ASV286    z-     8.427738  0.992       0.968
#> 40   ASV334    z+    10.286488  0.972       0.936
#> 69   ASV135    z+    19.114800  0.966       0.932
#> 71    ASV92    z-     9.776852  0.988       0.944
#> 73     ASV5    z+    20.852415  0.958       0.970
#> 95   ASV297    z+    41.153034  0.982       0.964
#> 128  ASV437    z+    20.852415  0.986       0.966
#> 151   ASV88    z+    23.764377  0.994       0.954
```

The community change points agree: TITAN2 run the authors’ way puts the
increasing ASVs’ change point at 17.7 ng/ml, the paper’s value, and
mieco at the next split up, 18.7 ng/ml; the bootstrap medians are the
same split (18.8), and so is the decreasing ASVs’ change point (7.5). Of
TITAN2’s 26 pure and reliable ASVs, mieco finds 23; each ASV that only
one of the two runs calls an indicator has a purity or a reliability
within 0.02 of the 0.95 cutoff, where the run-to-run variation decides
(with 500 resamples, a reliability of 0.95 has a standard error of
0.01).

The pure and reliable ASVs’ change points with their 5% to 95% bootstrap
intervals (the paper’s Figure 5A, as TITAN2’s `plot_taxa()` draws it),
and the sums of z along prolactin:

``` r

plot(prl, xlab = 'Prolactin (ng/ml)')
#> Plotting with plot_forest(). Also available for this object: plot_curve().
```

![Change points of the pure and reliable ASVs along prolactin, with
their 5% to 95% bootstrap intervals, decreasing ASVs above and
increasing ones
below.](case_animal_elephants_files/figure-html/titan-plot-1.png)

``` r

plot_curve(prl, xlab = 'Prolactin (ng/ml)')
```

![Change points of the pure and reliable ASVs along prolactin, with
their 5% to 95% bootstrap intervals, decreasing ASVs above and
increasing ones
below.](case_animal_elephants_files/figure-html/titan-plot-2.png)

## What was not reproduced

- **The coefficients of Additional file 4** for three variables: the
  authors take each model’s coefficients by row position, and BCS has
  two rows, so the column labelled “LameStiff_6wks” holds the GI
  coefficient (ASV167: 0.00202, mieco’s `GI_6wksY` estimate of that ASV,
  by `by = 'onedf'`) and the one labelled “Age” the lameness coefficient
  (ASV100: -0.00353). Their p-values, and the ASVs called, are right
  (see [above](#asv)).
- **TITAN of the other hormones** (Additional file 2, Tables S7 and S8;
  Figs. S27 to S34): the authors’ code has only the prolactin run, so
  the inputs of the others aren’t known. The [prolactin run](#titan) is
  reproduced.
- **The paper’s PD values**, which don’t match the published tree and
  table (see [Alpha diversity](#alpha)).
- **The co-housed zoo analysis**, whose 15 elephants aren’t all in the
  published metadata.
- **The paper’s UniFrac results for species, zoo and zoo distance**,
  which come from phyloseq’s wrong UniFrac distances on a tree with
  polytomies. mieco gives the corrected values.

## Checks

These assertions stop the site build if mieco’s results ever drift from
the reference values above.

``` r

stopifnot(
  # data and filtering
  ncol(counts) == 6781, sum(counts) == 2875591,
  identical(as.vector(range(depth)), c(13966, 67234)),
  # core microbiome
  identical(unname(lengths(core_sets)), c(7L, 32L)),
  setequal(Reduce(intersect, core_sets), c('ASV1', 'ASV2', 'ASV64')),
  # alpha diversity
  all.equal(as.vector(richness), meta$SR),
  all.equal(unname(faith_pd[names(ref_pd)]), unname(ref_pd), tolerance = 1e-9),
  all.equal(alpha_tab$mieco, alpha_tab$reference, tolerance = 1e-5),
  # distances
  all.equal(mieco_d, ref_d, tolerance = 1e-11),
  # PERMANOVA, PERMDISP, PCoA
  all.equal(perm_tab$mieco_R2, perm_tab$reference_R2, tolerance = 1e-6),
  all.equal(perm_tab$mieco_F, perm_tab$reference_F, tolerance = 1e-6),
  all.equal(disp_tab$mieco, disp_tab$exact, tolerance = 1e-8),
  all.equal(disp_tab$mieco, disp_tab$betadisper, tolerance = 1e-3),
  all.equal(ord_tab$mieco_eig, ord_tab$reference_eig, tolerance = 1e-9),
  all.equal(ord_tab$mieco_prop, ord_tab$reference_prop, tolerance = 1e-9),
  # Mantel
  all.equal(mantel_tab$mieco_r, mantel_tab$haversine_r, tolerance = 1e-8),
  all.equal(mantel_tab$mieco_geodesic_r, mantel_tab$geodesic_r, tolerance = 1e-8),
  # co-housed zoos
  all.equal(unname(mix_tab$mieco_R2), mix_tab$reference_R2, tolerance = 1e-6),
  all.equal(unname(mix_tab$mieco_F), mix_tab$reference_F, tolerance = 1e-5),
  # Tables 3 and 4
  all(hormone_summary$max_diff_R2_reference < 1e-7),
  all(hormone_summary$max_diff_F_reference < 1e-5),
  all(hormone_summary$max_diff_R2_paper <= 0.0005 + 1e-9),
  all(hormone_summary$max_diff_F_paper <= 0.0005 + 1e-9),
  # envfit
  all.equal(unname(fit$r2), c(0.2377, 0.0045), tolerance = 1e-3),
  # mixed models: ranova() of zoo, both species
  all.equal(ranova_tab$mieco_logLik0, ranova_tab$reference_logLik0, tolerance = 1e-9),
  all(abs(ranova_tab$mieco_LRT - ranova_tab$reference_LRT) < 1e-6),
  all(abs(ranova_tab$mieco_p - ranova_tab$reference_p) < 1e-7),
  identical(ranova_tab$zoo_kept, c(TRUE, TRUE, FALSE, FALSE)),
  # mixed models: the African elephants' backward selection (ML fits)
  all(s5$same_term),
  identical(s5$mieco_dropped, c(rep(TRUE, 12), FALSE, rep(TRUE, 13))),
  all.equal(s5$mieco_F, s5$ref_F, tolerance = 1e-5),
  all.equal(s5$mieco_den_df, s5$ref_den_df, tolerance = 1e-5),
  all.equal(s5$mieco_p, s5$ref_p, tolerance = 1e-5),
  all.equal(gi_tab$mieco, gi_tab$reference, tolerance = 1e-7),
  # backward_select()'s final models are the ones fitted above
  identical(sapply(attr(af_sel, 'final_formula'), function (f) paste(deparse(f), collapse = '')),
            c(logSR = '~GI_6wks + (1 | ZooID)', PD = '~1 + (1 | ZooID)')),
  all.equal(attr(af_sel, 'final')$logSR$estimate, gi_fit$estimate, tolerance = 1e-12),
  abs(gi$dof - 54.81) < 0.005, abs(gi$t + 2.082) < 0.0005, abs(gi$p_value - 0.042) < 0.0005,
  # mixed models: the Asian elephants' backward selection (linear models)
  all(s6$same_term),
  identical(s6$mieco_dropped, c(rep(TRUE, 13), FALSE, rep(TRUE, 14))),
  all.equal(s6$mieco_F, s6$ref_F, tolerance = 1e-9),
  all.equal(s6$mieco_p, s6$ref_p, tolerance = 1e-9),
  all(abs(s6$mieco_F - s6$pub_F) <= 0.0005 + 1e-9),
  all(abs(s6$mieco_p - s6$pub_p) <= 0.0005 + 1e-9),
  all.equal(t3_tab$mieco, t3_tab$reference, tolerance = 1e-9),
  identical(paste(deparse(attr(as_sr_sel, 'final_formula')[[1]]), collapse = ''), '~tot.t3.ng.dl'),
  # mixed models: the African elephants' REML check (not the paper's fit)
  all.equal(gi_reml_tab$mieco_REML, gi_reml_tab$reference_REML, tolerance = 1e-6),
  all(drop1_tab$max_difference_F < 1e-5), all(drop1_tab$max_difference_p < 1e-5),
  all(drop1_tab$max_relative_difference_den_df < 1e-6),
  all.equal(drop1_tab$mieco_logLik, drop1_tab$reference_logLik, tolerance = 1e-9),
  # per-ASV mixed models: car::Anova() Wald tests of ML fits; the paper's
  # ASVs (and, for the Asian elephants, those ASV112's ML fit adds)
  identical(c(length(unique(af_asv$feature)), length(unique(as_asv$feature))), c(257L, 161L)),
  all.equal(ref_one$mieco_ASV216, ref_one$ASV216_chisq, tolerance = 1e-7),
  all.equal(ref_one$mieco_ASV209, ref_one$ASV209_chisq, tolerance = 1e-7),
  all.equal(ref_sums$mieco_African, ref_sums$African_sum, tolerance = 1e-8),
  all.equal(ref_sums$mieco_Asian, ref_sums$Asian_sum, tolerance = 1e-6),
  sum(af_sets$paper) == 78, all(af_sets$mieco == af_sets$paper & af_sets$both == af_sets$paper),
  sum(as_sets$paper) == 285, all(as_sets$both == as_sets$paper), sum(as_sets$mieco) - sum(as_sets$paper) == 17,
  all(grepl('ASV112', as_sets$mieco_only[nzchar(as_sets$mieco_only)])),
  # TITAN: the authors' 257 ASVs; community change points within TITAN2's
  # bootstrap ranges; most of its indicators found, the others borderline
  identical(dim(prl_x), c(61L, 257L)),
  all(cm$change_point >= ref_cp$q05 & cm$change_point <= ref_cp$q95),
  abs(cm['sumz+', 'change_point'] - 17.7) < 1.5,
  sum(indicators$both) >= 20,
  all(abs(prl$purity[prl$feature %in% differ] - 0.95) < 0.03 |
      abs(prl$reliability[prl$feature %in% differ] - 0.95) < 0.03) )
```

## References

- Keady, M. M., Prado, N., Lim, H. C., Brown, J., Paris, S., &
  Muletz-Wolz, C. R. (2021). Clinical health issues, reproductive
  hormones, and metabolic hormones associated with gut microbiome
  structure in African and Asian elephants. *Animal Microbiome*, 3, 85.
  [doi:10.1186/s42523-021-00146-9](https://doi.org/10.1186/s42523-021-00146-9)
- Keady, M. M., et al. (2021). Data and code for the above. figshare.
  [doi:10.6084/m9.figshare.c.5433837.v3](https://doi.org/10.6084/m9.figshare.c.5433837.v3)
- Anderson, M. J. (2001). A new method for non-parametric multivariate
  analysis of variance. *Austral Ecology*, 26, 32–46.
  [doi:10.1111/j.1442-9993.2001.01070.pp.x](https://doi.org/10.1111/j.1442-9993.2001.01070.pp.x)
- Anderson, M. J. (2006). Distance-based tests for homogeneity of
  multivariate dispersions. *Biometrics*, 62, 245–253.
  [doi:10.1111/j.1541-0420.2005.00440.x](https://doi.org/10.1111/j.1541-0420.2005.00440.x)
- Faith, D. P. (1992). Conservation evaluation and phylogenetic
  diversity. *Biological Conservation*, 61, 1–10.
  [doi:10.1016/0006-3207(92)91201-3](https://doi.org/10.1016/0006-3207(92)91201-3)
- Lozupone, C., & Knight, R. (2005). UniFrac: a new phylogenetic method
  for comparing microbial communities. *Applied and Environmental
  Microbiology*, 71, 8228–8235.
  [doi:10.1128/AEM.71.12.8228-8235.2005](https://doi.org/10.1128/AEM.71.12.8228-8235.2005)
- McMurdie, P. J., & Holmes, S. (2013). phyloseq: an R package for
  reproducible interactive analysis and graphics of microbiome census
  data. *PLoS ONE*, 8, e61217.
  [doi:10.1371/journal.pone.0061217](https://doi.org/10.1371/journal.pone.0061217)
