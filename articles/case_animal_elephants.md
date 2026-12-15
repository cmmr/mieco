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
| [Zoo distance](#mantel) | Mantel test | Bray-Curtis and Jaccard yes, to the distance formula; UniFrac no, same reason |
| [Co-housed zoos](#cohoused) | PERMANOVA with interaction | no: the published files hold 12 of the 15 elephants |
| [Health and hormones](#hormones) | Tables 3 and 4 | yes: R² and pseudo-F of all 81 terms |
| [TITAN](#titan) | threshold indicator taxa along prolactin (Fig. 5) | yes, within the run-to-run variation of TITAN2 itself |
| Mixed models | linear mixed models | not attempted: not in mieco |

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
  x <- x[, colSums(x) > 0, drop = FALSE]
  unweighted_unifrac(x, prune_tree(tree_all, x))
}
```

## Core microbiome

The authors called an ASV core to a host species when it had more than
one read in more than 80% of that species’ samples. In
[`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md),
`detection` is strict and `prevalence` inclusive, so `detection = 1`
with `norm = 'none'` is “more than one read”. 80% of 69 or 48 samples
isn’t a whole number, so “more than 80%” and “at least 80%” need the
same number of samples (56 and 39).

``` r

core <- core_features(counts, groups = meta$Species,
                      detection = 1, prevalence = 0.8, norm = 'none')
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
fits the ANOVA. First with the authors’ own values:

``` r

sr_fit  <- alpha_lm(setNames(sqrt(meta$SR), rownames(meta)),
                    ~ Species + ZooNo, data = meta)
pd_fit  <- alpha_lm(setNames(meta$PD, rownames(meta)),
                    ~ Species + ZooNo, data = meta)
pd_fit2 <- alpha_lm(faith_pd, ~ Species + ZooNo, data = meta)
sr_fit
#> # A data.frame: 3 × 8
#> # Linear Model: sequential F-tests (type I)
#>   metric term         df sum_sq mean_sq      f den_df  p_value
#>   <chr>  <chr>     <int>  <dbl>   <dbl>  <dbl>  <dbl>    <dbl>
#> 1 x      Species       1    176  176     48.9      66 1.67e-09
#> 2 x      ZooNo        49    455    9.28   2.58     66 0.000178
#> 3 x      Residuals    66    237    3.59 NaN       NaN      NaN
#> # Attributes: method, n_samples, formula, by, conf_level, r_squared,
#> #   adj_r_squared, values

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
(ellipsoidal) formula. Base R has no such function, so here the distance
is along a great circle (the haversine formula). The two differ by less
than 0.5%, which can swap the ranks of a few pairs of zoos and so change
a Spearman correlation a little. The reference script computes both, so
mieco can be checked exactly against the haversine version. (The
longitudes in the metadata are positive, but these zoos are in North
America, west of Greenwich. Changing the sign of every longitude mirrors
the map and leaves all distances unchanged.)

``` r

haversine <- function (lat, lon, radius = 6378137) {
  lat <- lat * pi / 180
  lon <- lon * pi / 180
  h <- outer(lat, lat, function (a, b) sin((b - a) / 2)^2) +
       outer(cos(lat), cos(lat)) * outer(lon, lon, function (a, b) sin((b - a) / 2)^2)
  as.dist(2 * radius * asin(sqrt(pmin(h, 1))))
}

zoo_mantel <- function (species) {
  s  <- meta$Species == species
  zc <- rowsum(counts[s, ], meta$ZooNo[s])                 # one row per zoo
  zc <- zc[, colSums(zc) > 0]
  ll <- meta[s, ][match(rownames(zc), meta$ZooNo[s]), c('Latitude', 'Longitude')]
  geo <- haversine(ll$Latitude, ll$Longitude)
  attr(geo, 'Labels') <- rownames(zc)
  dists <- list(
    bray    = bray(normalize(zc, 'percent')),
    jaccard = jaccard(zc),
    unifrac = unifrac(zc) )
  res <- lapply(dists, mantel, y = geo, method = 'spearman',
                permutations = 10000, seed = 1)
  list(n = nrow(zc), geo = geo, dists = dists, res = res)
}
afr_m <- zoo_mantel('African')
asi_m <- zoo_mantel('Asian')
c(African_zoos = afr_m$n, Asian_zoos = asi_m$n)
#> African_zoos   Asian_zoos 
#>           30           25
afr_m$res$unifrac
#> Mantel test (Spearman) of Unweighted UniFrac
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
  mieco_r       = c(sapply(afr_m$res, function (r) unname(r$statistic)),
                    sapply(asi_m$res, function (r) unname(r$statistic))),
  published_p   = c(NA, NA, 0.0157, NA, NA, 0.65),
  haversine_p   = c(0.06419, 0.03550, 0.04660, 0.59844, 0.46815, 0.79592),
  mieco_p       = c(sapply(afr_m$res, `[[`, 'p_value'),
                    sapply(asi_m$res, `[[`, 'p_value')) )
mantel_tab$difference_r <- signif(mantel_tab$mieco_r - mantel_tab$haversine_r, 2)
mantel_tab
#>          test species published_r  geodesic_r  haversine_r      mieco_r
#> 1 Bray-Curtis African          NA  0.14517733  0.144846393  0.144846393
#> 2     Jaccard African          NA  0.17431340  0.173979256  0.173979256
#> 3     UniFrac African       0.218  0.15434041  0.154033679  0.154033679
#> 4 Bray-Curtis   Asian          NA -0.04413116 -0.043952488 -0.043952488
#> 5     Jaccard   Asian          NA -0.00395960 -0.003862266 -0.003862266
#> 6     UniFrac   Asian          NA -0.10409182 -0.104059378 -0.104059378
#>   published_p haversine_p    mieco_p difference_r
#> 1          NA     0.06419 0.05729427     -1.3e-12
#> 2          NA     0.03550 0.03539646     -2.6e-11
#> 3      0.0157     0.04660 0.04409559     -2.2e-11
#> 4          NA     0.59844 0.60853915      3.9e-11
#> 5          NA     0.46815 0.47575242      3.5e-11
#> 6      0.6500     0.79592 0.80371963     -3.8e-11
```

The *geodesic* and *haversine* columns are vegan’s
[`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md) with
geodist’s two formulas, and mieco agrees with the haversine one to
rounding. The authors’ code records the Bray-Curtis (r = 0.145, p =
0.064) and Jaccard (r = 0.174, p = 0.035) results that the paper doesn’t
print, and the geodesic column reproduces them. The paper’s UniFrac
result (r = 0.218, p = 0.0157) is again phyloseq on the tree with
polytomies: the reference script reproduces it exactly that way (r =
0.2176, p = 0.0157, and 0.65 for the Asian elephants). With correct
UniFrac distances the correlation in African elephants is weaker (r =
0.154), but still significant at the 5% level in both implementations,
as it is for Jaccard (r = 0.174). For Asian elephants no distance shows
a correlation.

``` r

km <- as.vector(afr_m$geo) / 1000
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
  x <- counts[keep, ]
  x <- x[, colSums(x) > 0]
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
xa  <- xa[, colSums(xa) > 0]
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

prl_x <- counts[af, ]
prl_x <- prl_x[, colSums(prl_x) > 0]
prl_x <- prl_x / rowSums(prl_x)
prl_x <- prl_x[, colSums(prl_x) > 0.05 & colSums(prl_x > 0) >= 5]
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

- **Linear mixed models** of richness and PD on health and hormones,
  with zoo as a random effect (lmerTest), and the per-ASV mixed models.
  mieco has no mixed models.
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
