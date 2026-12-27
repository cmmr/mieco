# Case study: soil microbes across tropical forest succession

This article repeats the community analyses of a published soil
microbiome study with mieco, step by step, and checks every number it
can against the paper and against the packages the authors used.

**The paper.** Saltonstall K, van Breugel M, Navia W, Castillo H, Hall
JS (2025). Soil microbial communities in dry and moist tropical forests
exhibit distinct shifts in community composition but not diversity with
succession. *Microbiology Spectrum* 13(3): e01931-24.
[doi:10.1128/spectrum.01931-24](https://doi.org/10.1128/spectrum.01931-24).
Open access under [CC BY
4.0](https://creativecommons.org/licenses/by/4.0/).

**The data.** ASV count tables, sample metadata with soil chemistry, and
the authors’ R scripts, on Smithsonian figshare:
[doi:10.25573/data.27934533.v1](https://doi.org/10.25573/data.27934533.v1),
under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The raw
reads are in NCBI BioProject PRJNA1159263.

**The study.** Surface soil was cored in two Panamanian landscapes, a
moist forest site (Agua Salud, coded `AS`) and a dry forest site (Los
Santos, `LS`). Each site has three successional stages: active cattle
pasture, young secondary forest (YSF, 15-20 years) and old secondary
forest (OSF, more than 80 years), with four plots per stage and three
cores per plot. Bacteria (16S V4), fungi (ITS1) and arbuscular
mycorrhizal fungi (AMF, 18S) were sequenced, and ten soil properties
were measured in every core.

**What is reproduced here.**

| Paper’s analysis | Reported in | mieco |
|:---|:---|:---|
| Rarefaction to 18,000, 17,000 and 6,000 reads | Methods | [`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md) |
| Shannon diversity, Kruskal-Wallis and pairwise Wilcoxon tests | Results, Fig. 2-3 | [`shannon()`](https://cmmr.github.io/mieco/reference/shannon.md), [`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md), [`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md) |
| Compact letters of the pairwise tests | Fig. 3a | [`pairwise_letters()`](https://cmmr.github.io/mieco/reference/pairwise_letters.md) |
| PCoA of Bray-Curtis distances between Hellinger-transformed samples | Fig. 2-3 | `bray(norm = 'hellinger')`, [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md) |
| PERMANOVA of successional stage and soil chemistry | Table S4 | `permanova(by = 'terms')` |
| Pairwise PERMANOVA, PERMDISP (`betadisper` + `permutest`), ANOSIM | Results | `permanova(pairwise = TRUE)`, [`permdisp()`](https://cmmr.github.io/mieco/reference/permdisp.md), [`anosim()`](https://cmmr.github.io/mieco/reference/anosim.md) |

The reference values in the tables below come from
[`reference.r`](https://cmmr.github.io/mieco/articles/case_soil_succession/reference.r),
which runs the same analyses with phyloseq 1.46.0, microbiome 1.24.0,
vegan 2.7.8, ape 5.8.1 and R 4.3.3’s stats package. Its output is saved
in
[`reference_output.txt`](https://cmmr.github.io/mieco/articles/case_soil_succession/reference_output.txt).
This article itself uses only base R and mieco.

## Download the data

The figshare files are fetched by their file IDs, and checked against
the MD5 sums that figshare lists for them.

``` r

library(mieco)

figshare <- 'https://ndownloader.figshare.com/files/'
ids <- c(meta_16S = 50896320, tab_16S = 50896389,
         meta_ITS = 50896323, tab_ITS = 50896383,
         meta_AMF = 50896317, tab_AMF = 50896386)
md5 <- c(meta_16S = 'b5c30e1e3e09d4062ca138c4f2f5885e',
         tab_16S  = 'afe758a35fd05ef9c7db266fb17865f5',
         meta_ITS = '174fae1be7e02278b450beeb7d6a59a5',
         tab_ITS  = '08400991a9221d5af832b2a755f5ae69',
         meta_AMF = '0cd6785b947ddf2b553267e51bdd5323',
         tab_AMF  = '4c65787d412d340b67350deb8fba4f97')

files <- sapply(names(ids), function (f) {
  path <- tempfile(f)
  download.file(paste0(figshare, ids[[f]]), path, mode = 'wb', quiet = TRUE)
  path })
stopifnot(tools::md5sum(files) == md5[names(files)])
```

The count tables have one row per ASV and one column per sample; mieco
wants samples in rows. The metadata has one row per sample, with the
site, the successional stage (`Treatment`), a site-and-stage label
(`SS`), and the soil chemistry.

``` r

read_counts <- function (path) {
  t(as.matrix(read.delim(path, row.names = 1, check.names = FALSE)))
}
read_meta <- function (path) {
  m <- read.csv(path, check.names = FALSE)
  rownames(m) <- m$Sample_ID
  m
}

comm <- list(
  Bacteria = list(counts = read_counts(files[['tab_16S']]),
                  meta   = read_meta(files[['meta_16S']]), depth = 18000),
  Fungi    = list(counts = read_counts(files[['tab_ITS']]),
                  meta   = read_meta(files[['meta_ITS']]), depth = 17000),
  AMF      = list(counts = read_counts(files[['tab_AMF']]),
                  meta   = read_meta(files[['meta_AMF']]), depth = 6000) )

# Put the metadata in the same order as the samples.
for (cm in names(comm)) {
  x <- comm[[cm]]
  stopifnot(setequal(rownames(x$counts), rownames(x$meta)))
  comm[[cm]]$meta <- x$meta[rownames(x$counts), ]
}

sapply(comm, function (x) c(
  samples = nrow(x$counts), ASVs = ncol(x$counts),
  moist   = sum(x$meta$Site == 'AS'), dry = sum(x$meta$Site == 'LS')) )
```

    ##         Bacteria Fungi  AMF
    ## samples       71    69   71
    ## ASVs       26266 10644 1490
    ## moist         35    35   35
    ## dry           36    34   36

These match the methods: 26,266 bacterial, 10,644 fungal and 1,490 AMF
ASVs after removing non-target taxa, and 35 moist and 36 dry samples,
one moist pasture sample having failed. The ITS table has two fewer dry
samples.

The soil chemistry has one gap: zinc is missing for one sample in the
16S and AMF metadata.

``` r

soil <- c('pH', 'P', 'Al', 'Ca', 'Cu', 'Fe', 'K', 'Mg', 'Mn', 'Zn')
sapply(comm, function (x) colSums(is.na(x$meta[, soil]))[['Zn']])
```

    ## Bacteria    Fungi      AMF 
    ##        1        0        1

## Rarefaction

The authors rarefied each table to an even depth with phyloseq’s
`rarefy_even_depth(rngseed = 1000)` (18,000 reads for bacteria, 17,000
for fungi and 6,000 for AMF) before all the analyses below. mieco’s
[`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md) does the
same job:

``` r

rare_mieco <- lapply(comm, function (x) rarefy(x$counts, depth = x$depth, seed = 1000))
sapply(rare_mieco, dim)
```

    ##      Bacteria Fungi  AMF
    ## [1,]       71    68   71
    ## [2,]    26266 10644 1490

The one fungal sample with fewer than 17,000 reads is dropped, as in the
paper (Table S4 has 20 residual degrees of freedom for dry-site fungi).

Rarefying is random, and mieco draws with its own generator (PCG,
through `seed`), not with R’s. So `seed = 1000` gives a different table
from the authors’, and every number computed from it differs a little
from the published one. To compare like with like, the next chunk
redraws the authors’ exact tables. `rarefy_even_depth()` calls
`set.seed(rngseed)` and then, for each sample in turn, keeps `depth` of
the sample’s reads with base R’s
[`sample()`](https://rdrr.io/r/base/sample.html). `reference.r` checks
that this function gives a table identical to `rarefy_even_depth()`’s
for all three communities.

``` r

draw_like_phyloseq <- function (counts, depth, seed) {
  counts <- counts[rowSums(counts) >= depth, , drop = FALSE]
  set.seed(seed)
  out <- t(apply(counts, 1, function (x)
    tabulate(sample(rep(seq_along(x), x), depth), nbins = length(x))))
  dimnames(out) <- dimnames(counts)
  out
}
rare <- lapply(comm, function (x) draw_like_phyloseq(x$counts, x$depth, seed = 1000))
```

The methods give the number of ASVs left after rarefying, which is a
sensitive fingerprint of the draw:

``` r

data.frame(
  published            = c(Bacteria = 24267, Fungi = 9983, AMF = 1486),
  phyloseq_1.46.0      = c(24267, 9983, 1486),  # reference_output.txt
  same_draw_in_base_R  = sapply(rare, function (x) sum(colSums(x) > 0)),
  mieco_rarefy         = sapply(rare_mieco, function (x) sum(colSums(x) > 0)) )
```

    ##          published phyloseq_1.46.0 same_draw_in_base_R mieco_rarefy
    ## Bacteria     24267           24267               24267        24282
    ## Fungi         9983            9983                9983         9963
    ## AMF           1486            1486                1486         1485

The redrawn tables match the paper exactly, so the rest of this article
analyses `rare`, the authors’ own rarefied tables, and compares mieco’s
results with vegan’s on those same tables. [A later
section](#rarefaction-sensitivity) shows how much the results move with
mieco’s draw instead.

## Alpha diversity

The paper computed Shannon diversity on the rarefied tables and compared
sites, and successional stages within each site, with Kruskal-Wallis
tests, followed by pairwise Wilcoxon tests with FDR correction.

``` r

sh <- lapply(rare, shannon)

# The first three samples, against vegan::diversity() on the same tables:
ref_shannon3 <- list(   # vegan 2.7.8, reference_output.txt
  Bacteria = c(6.00869665185, 5.63024870586, 5.78986770797),
  Fungi    = c(2.89758996779, 3.50709321514, 3.24213593481),
  AMF      = c(2.72914632618, 3.11567979228, 3.2975244705) )
sapply(names(sh), function (cm) max(abs(head(sh[[cm]], 3) - ref_shannon3[[cm]])))
```

    ##     Bacteria        Fungi          AMF 
    ## 4.689582e-12 3.540279e-12 2.809752e-12

The differences are rounding in the twelfth digit of the stored
reference values. Now the tests.
[`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
gives the same H statistic and p-value as
[`kruskal.test()`](https://rdrr.io/r/stats/kruskal.test.html):

``` r

kw <- do.call(rbind, lapply(names(sh), function (cm) {
  m <- comm[[cm]]$meta[names(sh[[cm]]), ]
  moist <- m$Site == 'AS'
  dry   <- m$Site == 'LS'
  tests <- list(
    'moist vs dry'   = alpha_kruskal(sh[[cm]], m$Site),
    'stage in moist' = alpha_kruskal(sh[[cm]][moist], m$Treatment[moist]),
    'stage in dry'   = alpha_kruskal(sh[[cm]][dry],   m$Treatment[dry]) )
  data.frame(community = cm, test = names(tests),
             H = sapply(tests, `[[`, 'h'), p = sapply(tests, `[[`, 'p_value'))
}))

# Kruskal-Wallis H from stats::kruskal.test() on the same tables
# (R 4.3.3, reference_output.txt), in the same row order:
kw$H_stats <- c(2.37513227513, 6.04350649351, 0.433933933934,   # Bacteria
                9.00135516657, 2.8461038961,  2.31557284071,    # Fungi
                7.93981481481, 9.7652958153,  0.328828828829)   # AMF
kw$p_stats <- c(0.123281155333, 0.048715732745, 0.804956559022,
                0.0026977948524, 0.240977442839, 0.31418087611,
                0.00483587831764, 0.00757692444545, 0.848390363823)
kw$published <- c(
  'no difference', 'no difference', 'no difference',
  'moist higher, P < 0.05', 'no difference', 'no difference',
  'dry higher', 'OSF higher than P and YSF, P < 0.05', 'no difference')
rownames(kw) <- NULL
print(kw, digits = 4)
```

    ##   community           test      H        p H_stats  p_stats
    ## 1  Bacteria   moist vs dry 2.3751 0.123281  2.3751 0.123281
    ## 2  Bacteria stage in moist 6.0435 0.048716  6.0435 0.048716
    ## 3  Bacteria   stage in dry 0.4339 0.804957  0.4339 0.804957
    ## 4     Fungi   moist vs dry 9.0014 0.002698  9.0014 0.002698
    ## 5     Fungi stage in moist 2.8461 0.240977  2.8461 0.240977
    ## 6     Fungi   stage in dry 2.3156 0.314181  2.3156 0.314181
    ## 7       AMF   moist vs dry 7.9398 0.004836  7.9398 0.004836
    ## 8       AMF stage in moist 9.7653 0.007577  9.7653 0.007577
    ## 9       AMF   stage in dry 0.3288 0.848390  0.3288 0.848390
    ##                             published
    ## 1                       no difference
    ## 2                       no difference
    ## 3                       no difference
    ## 4              moist higher, P < 0.05
    ## 5                       no difference
    ## 6                       no difference
    ## 7                          dry higher
    ## 8 OSF higher than P and YSF, P < 0.05
    ## 9                       no difference

``` r

max(abs(kw$H - kw$H_stats))
```

    ## [1] 4.809486e-12

Eight of the nine published statements are reproduced: no difference in
bacterial diversity between sites; higher fungal diversity at the moist
site; higher AMF diversity at the dry site (mean Shannon 3.68 against
3.45); no change with succession for fungi at the moist site or for any
community at the dry site; and the AMF difference at the moist site
(below). The exception is bacteria at the moist site, where the
Kruskal-Wallis p-value is 0.049, just under 0.05, while the paper
reports no significant difference. The pairwise Wilcoxon tests that the
paper used as its post-hoc step find no pair that differs after FDR
correction, and Fig. 2a marks none:

``` r

moist_b <- comm$Bacteria$meta[names(sh$Bacteria), 'Site'] == 'AS'
alpha_wilcoxon(sh$Bacteria[moist_b], comm$Bacteria$meta$Treatment[moist_b],
               pairwise = TRUE, p_adjust = 'fdr')[, c('group1', 'group2', 'p_value', 'p_adjusted')]
```

    ##    group1  group2    p_value p_adjusted
    ## 1     OSF Pasture 0.04387913 0.06581869
    ## 2     OSF     YSF 0.88738593 0.88738593
    ## 3 Pasture     YSF 0.02680023 0.06581869

For AMF at the moist site the paper reports that old secondary forests
had higher diversity than both pastures and young forests. The same
pairwise Wilcoxon tests, drawn as in Fig. 3a:

``` r

m_amf   <- comm$AMF$meta[names(sh$AMF), ]
moist_a <- m_amf$Site == 'AS'
stage   <- factor(m_amf$Treatment[moist_a], levels = c('Pasture', 'YSF', 'OSF'))
w_amf   <- alpha_wilcoxon(sh$AMF[moist_a], stage, pairwise = TRUE, p_adjust = 'fdr')
w_amf[, c('group1', 'group2', 'p_value', 'p_adjusted')]
```

    ##    group1 group2     p_value  p_adjusted
    ## 1 Pasture    YSF 0.413411061 0.413411061
    ## 2 Pasture    OSF 0.002798655 0.008395965
    ## 3     YSF    OSF 0.020489203 0.030733804

``` r

plot_box(w_amf, col = c('#a1dab4', '#41b6c4', 'dodgerblue4'),
         main = 'AMF, moist site', ylab = 'Shannon diversity')
```

![Boxplots of AMF Shannon diversity at the moist site in pastures, young
and old secondary forests, with brackets showing the FDR-adjusted
p-values of the significant pairwise Wilcoxon
tests.](case_soil_succession_files/figure-html/wilcoxon-amf-1.png)

``` r

# stats::pairwise.wilcox.test(p.adjust.method = 'fdr') on the same values
# (reference_output.txt):
ref_wilcox_amf <- c(`OSF-Pasture` = 0.00839596532153, `OSF-YSF` = 0.030733803819,
                    `Pasture-YSF` = 0.413411060604)
pair_key <- function (a, b) paste(pmin(a, b), pmax(a, b), sep = '-')
mieco_wilcox_amf <- setNames(w_amf$p_adjusted, pair_key(w_amf$group1, w_amf$group2))
max(abs(mieco_wilcox_amf[names(ref_wilcox_amf)] - ref_wilcox_amf))
```

    ## [1] 4.918288e-13

Old forests differ from both pastures and young forests, as the text
says. The letters in Fig. 3a, `a`, `ab` and `b`, say otherwise: they put
young forests with both other stages.
[`pairwise_letters()`](https://cmmr.github.io/mieco/reference/pairwise_letters.md)
turns the same tests into letters (groups share a letter unless their
adjusted p-value is at most 0.05):

``` r

letters_amf <- pairwise_letters(w_amf)
letters_amf$paper_fig3a <- c(Pasture = 'a', YSF = 'ab', OSF = 'b')[letters_amf$group]
letters_amf
```

    ## # A data.frame: 3 × 3
    ## # Compact Letter Display
    ##   group   letters paper_fig3a
    ##   <chr>   <chr>   <chr>
    ## 1 Pasture a       a
    ## 2 YSF     a       ab
    ## 3 OSF     b       b
    ## # Attributes: alpha, column, sweep

``` r

# The same letters from stats::pairwise.wilcox.test()'s FDR p-values
# (reference_output.txt), with "a" for pastures as above:
letters_ref <- pairwise_letters(ref_wilcox_amf, order_by = c('Pasture', 'YSF', 'OSF'))
letters_ref
```

    ## # A data.frame: 3 × 2
    ## # Compact Letter Display
    ##   group   letters
    ##   <chr>   <chr>
    ## 1 OSF     b
    ## 2 Pasture a
    ## 3 YSF     a
    ## # Attributes: alpha, column, sweep

With FDR adjustment, as the methods say, the letters are `a`, `a`, `b`:
young forests go with pastures, apart from old forests. The figure’s
letters are what Bonferroni adjustment gives, which multiplies the young
against old forest p-value by 3, past 0.05 (the paper used Bonferroni
for its pairwise PERMANOVA; whether the figure used it is a guess):

``` r

p_bonf <- p.adjust(w_amf$p_value, 'bonferroni')
data.frame(group1 = w_amf$group1, group2 = w_amf$group2,
           p_fdr = w_amf$p_adjusted, p_bonferroni = p_bonf)
```

    ##    group1 group2       p_fdr p_bonferroni
    ## 1 Pasture    YSF 0.413411061  1.000000000
    ## 2 Pasture    OSF 0.008395965  0.008395965
    ## 3     YSF    OSF 0.030733804  0.061467608

``` r

letters_bonf <- pairwise_letters(data.frame(group1 = w_amf$group1, group2 = w_amf$group2,
                                            p_value = p_bonf))
letters_bonf
```

    ## # A data.frame: 3 × 2
    ## # Compact Letter Display
    ##   group   letters
    ##   <chr>   <chr>
    ## 1 Pasture a
    ## 2 YSF     ab
    ## 3 OSF     b
    ## # Attributes: alpha, column, sweep

[`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
draws the letters above the boxes in place of the brackets:

``` r

plot_box(w_amf, letters = TRUE, col = c('#a1dab4', '#41b6c4', 'dodgerblue4'),
         main = 'AMF, moist site', ylab = 'Shannon diversity')
```

![Boxplots of AMF Shannon diversity at the moist site in pastures, young
and old secondary forests, with the compact letters a, a and b above the
boxes.](case_soil_succession_files/figure-html/letters-amf-plot-1.png)

The letters of every community and site, from the same pairwise Wilcoxon
tests (FDR), one test per site. Only the moist-site AMF stages differ:

``` r

wilcoxon_by_site <- unlist(recursive = FALSE, lapply(names(sh), function (cm) {
  m <- comm[[cm]]$meta[names(sh[[cm]]), ]
  lapply(c(moist = 'AS', dry = 'LS'), function (s) {
    i <- m$Site == s
    alpha_wilcoxon(sh[[cm]][i], factor(m$Treatment[i], levels = c('Pasture', 'YSF', 'OSF')),
                   pairwise = TRUE, p_adjust = 'fdr')
  })
}))
names(wilcoxon_by_site) <- paste(rep(names(sh), each = 2), c('moist', 'dry'))
letters_all <- pairwise_letters(wilcoxon_by_site)
with(letters_all, tapply(letters, list(test = factor(test, unique(test)),
                                        stage = factor(group, c('Pasture', 'YSF', 'OSF'))), c))
```

    ##                 stage
    ## test             Pasture YSF OSF
    ##   Bacteria moist "a"     "a" "a"
    ##   Bacteria dry   "a"     "a" "a"
    ##   Fungi moist    "a"     "a" "a"
    ##   Fungi dry      "a"     "a" "a"
    ##   AMF moist      "a"     "a" "b"
    ##   AMF dry        "a"     "a" "a"

## Ordination

Fig. 2 and 3 of the paper are PCoA plots of Bray-Curtis dissimilarities
between Hellinger-transformed samples (the square root of each ASV’s
share of its sample), both sites together.
[`bray()`](https://cmmr.github.io/mieco/reference/bray.md) applies the
transformation itself with `norm = 'hellinger'`:

``` r

dms  <- lapply(rare, bray, norm = 'hellinger')
ords <- lapply(dms, pcoa)

pcoa_pct <- data.frame(
  community = rep(names(ords), each = 2), axis = rep(1:2, 3),
  published = c(22.6, 6.2, 7.7, 4.6, 15.6, 8.3),   # axis labels of Fig. 2 and 3
  ape_5.8.1 = c(22.5640241408, 6.20210851467,       # ape::pcoa()$values$Relative_eig
                7.66815051235, 4.64998595371,       # (reference_output.txt)
                15.6006195205, 8.27947874616),
  mieco     = c(sapply(ords, function (o) 100 * attr(o, 'prop')[1:2])) )
pcoa_pct
```

    ##   community axis published ape_5.8.1     mieco
    ## 1  Bacteria    1      22.6 22.564024 22.564024
    ## 2  Bacteria    2       6.2  6.202109  6.202109
    ## 3     Fungi    1       7.7  7.668151  7.668151
    ## 4     Fungi    2       4.6  4.649986  4.649986
    ## 5       AMF    1      15.6 15.600620 15.600620
    ## 6       AMF    2       8.3  8.279479  8.279479

``` r

max(abs(pcoa_pct$mieco - pcoa_pct$ape_5.8.1))
```

    ## [1] 3.772982e-11

All six percentages match the figures, and mieco matches ape to
rounding. The plots, in the paper’s colours (an axis may be mirrored
relative to the paper’s, as the sign of a principal coordinate is
arbitrary):

``` r

ss_cols <- c('Dry-OSF' = 'firebrick3', 'Dry-P' = 'lightgoldenrod1', 'Dry-YSF' = '#fd8d3c',
             'Moist-OSF' = 'dodgerblue4', 'Moist-P' = '#a1dab4', 'Moist-YSF' = '#41b6c4')
plot(ords$Bacteria, 'SS', comm$Bacteria$meta, col = ss_cols, main = 'Bacteria')
```

![PCoA of bacterial communities: pastures, young and old forests
separate along axis 2 at the dry site, and moist and dry sites separate
along axis 1.](case_soil_succession_files/figure-html/pcoa-plots-1.png)

``` r

plot(ords$Fungi,    'SS', comm$Fungi$meta,    col = ss_cols, main = 'Fungi')
```

![PCoA of fungal communities, with the same
layout.](case_soil_succession_files/figure-html/pcoa-plots-2.png)

## PERMANOVA of succession and soil chemistry

Table S4 of the paper partitions the variation in each community, within
each site, between successional stage and the ten soil variables, with
`adonis2()`. Its degrees of freedom and the order of its rows match one
model, with the terms added sequentially (type I sums of squares):

`~ Treatment + pH + P + Al + Ca + Cu + Fe + K + Mg + Mn + Zn`

In mieco that is `permanova(by = 'terms')`. The sample without a zinc
value can’t be in the model; vegan drops it with `na.action = na.omit`
and mieco with a warning, so here it is dropped first. That is why the
dry-site bacteria have 22 residual degrees of freedom rather than 23.

``` r

fmla  <- ~ Treatment + pH + P + Al + Ca + Cu + Fe + K + Mg + Mn + Zn
sites <- c(Moist = 'AS', Dry = 'LS')

s4 <- list()
for (cm in names(rare)) for (s in names(sites)) {
  m    <- comm[[cm]]$meta[rownames(rare[[cm]]), ]
  keep <- m$Site == sites[[s]] & complete.cases(m[, soil])
  dm   <- bray(rare[[cm]][keep, ], norm = 'hellinger')
  s4[[cm]][[s]] <- permanova(dm, fmla, data = m[keep, ], by = 'terms', seed = 1)
}
s4$Bacteria$Moist
```

    ## Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity
    ## 
    ## F = 2.028, p = 0.001, z = 13.04
    ## Permutations: 999 (free)
    ## 
    ## Model R2 = 0.5252. Terms added sequentially (first to last):
    ## 
    ##           Df SumOfSqs     R2     F Pr(>F)    
    ## Treatment  2    1.345 0.1438 3.331  0.001 ***
    ## pH         1    0.986 0.1054 4.883  0.001 ***
    ## P          1    0.391 0.0418 1.935  0.003 ** 
    ## Al         1    0.364 0.0389 1.801  0.011 *  
    ## Ca         1    0.299 0.0319 1.479  0.048 *  
    ## Cu         1    0.281 0.0300 1.392  0.063 .  
    ## Fe         1    0.298 0.0319 1.477  0.030 *  
    ## K          1    0.243 0.0259 1.202  0.153    
    ## Mg         1    0.268 0.0286 1.325  0.091 .  
    ## Mn         1    0.241 0.0258 1.193  0.157    
    ## Zn         1    0.200 0.0214 0.989  0.454    
    ## Residual  22    4.442 0.4748                 
    ## Total     34    9.357 1.0000                 
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

The published values, typed in from Table S4:

``` r

terms <- c('Treatment', soil)
pub <- list(
  Bacteria = list(
    Moist = list(R2 = c(.14, .11, .04, .04, .03, .03, .03, .03, .03, .03, .02),
                 F  = c(3.33, 4.88, 1.92, 1.80, 1.48, 1.39, 1.48, 1.20, 1.32, 1.19, 0.99),
                 p  = c('<0.01', '<0.01', '<0.01', '<0.05', '<0.05', '0.06', '<0.05',
                        '0.18', '0.08', '0.17', '0.45'), resid = .47),
    Dry   = list(R2 = c(.20, .05, .03, .04, .03, .03, .03, .02, .02, .03, .02),
                 F  = c(4.57, 2.13, 1.38, 1.78, 1.40, 1.39, 1.36, 0.90, 1.02, 1.27, 0.95),
                 p  = c('<0.01', '<0.01', '0.07', '<0.01', '<0.05', '0.06', '0.06',
                        '0.66', '0.41', '0.11', '0.50'), resid = .49)),
  Fungi = list(
    Moist = list(R2 = c(.13, .05, .04, .03, .03, .04, .03, .02, .03, .03, .02),
                 F  = c(2.50, 1.96, 1.63, 1.25, 1.24, 1.42, 1.18, 0.98, 1.14, 1.03, 0.96),
                 p  = c('<0.01', '<0.01', '<0.01', '0.08', '0.06', '<0.05', '0.10',
                        '0.54', '0.16', '0.39', '0.58'), resid = .55),
    Dry   = list(R2 = c(.16, .03, .03, .03, .03, .04, .03, .03, .03, .03, .03),
                 F  = c(2.95, 0.92, 1.08, 0.95, 1.03, 1.30, 1.12, 0.91, 1.00, 0.97, 0.95),
                 p  = c('<0.01', '0.71', '0.23', '0.60', '0.37', '0.04', '0.18',
                        '0.79', '0.44', '0.53', '0.65'), resid = .55)),
  AMF = list(
    Moist = list(R2 = c(.21, .06, .04, .03, .04, .03, .02, .02, .03, .03, .02),
                 F  = c(4.69, 2.68, 1.76, 1.43, 1.16, 1.63, 1.19, 0.92, 1.12, 1.58, 0.78),
                 p  = c('<0.01', '<0.01', '<0.05', '0.10', '0.22', '<0.05', '0.24',
                        '0.59', '0.29', '<0.05', '0.78'), resid = .48),
    Dry   = list(R2 = c(.27, .03, .02, .02, .02, .04, .02, .02, .03, .02, .02),
                 F  = c(6.03, 1.38, 1.01, 0.83, 0.95, 1.95, 1.03, 0.95, 1.15, 0.98, 1.12),
                 p  = c('<0.01', '0.09', '0.41', '0.72', '0.48', '<0.01', '0.37',
                        '0.54', '0.25', '0.49', '0.28'), resid = .48)) )
```

And vegan’s `adonis2()` on the same tables (from `reference_output.txt`,
printed there to ten significant digits):

``` r

# vegan 2.7.8: adonis2(dm ~ Treatment + pH + ... + Zn, by = 'terms',
#   na.action = na.omit), on the authors' rarefied tables.
ref_s4 <- list(
  Bacteria = list(
    Moist = list(
      R2 = c(0.143773374372, 0.105376095536, 0.0417670541678, 0.0388630401174, 0.0319163968991, 0.0300365614235, 0.0318793246527, 0.0259321588011, 0.0285895806297, 0.0257514035944, 0.0213527245482),
      F  = c(3.33115575352, 4.88302077433, 1.9354426841, 1.80087363535, 1.4789732748, 1.39186361646, 1.47725538472, 1.20166978579, 1.32481200252, 1.19329377389, 0.989463473925)),
    Dry = list(
      R2 = c(0.204422056075, 0.0475653799332, 0.0307770041989, 0.0397241065611, 0.0313555639306, 0.0310125974467, 0.0305095869561, 0.0200960682641, 0.022728714159, 0.0284787882767, 0.0214019555089),
      F  = c(4.57107910104, 2.12721776036, 1.37640843055, 1.77654052401, 1.40228276475, 1.38694462603, 1.36444900315, 0.898735874384, 1.01647299984, 1.27362767418, 0.957137731874))),
  Fungi = list(
    Moist = list(
      R2 = c(0.126149401387, 0.0491408234028, 0.0407113126431, 0.0311205531615, 0.0312937937523, 0.0356990960501, 0.0295291536704, 0.0249051784572, 0.0288050895082, 0.026112043927, 0.0240082808416),
      F  = c(2.51145690987, 1.95664916575, 1.62100979194, 1.23913276508, 1.24603071741, 1.42143744585, 1.17576772007, 0.991654052104, 1.14693752471, 1.03970803556, 0.955942115477)),
    Dry = list(
      R2 = c(0.164526230131, 0.0255063242296, 0.0300979789024, 0.0266054245692, 0.0279671802207, 0.0360747271423, 0.0310266160246, 0.0250552923553, 0.0272324452167, 0.0268291295746, 0.0263173516093),
      F  = c(2.9764426367, 0.922869391487, 1.08900456313, 0.962637021369, 1.0119080413, 1.30525516677, 1.12260449576, 0.906550163847, 0.985323871823, 0.97073111209, 0.952213970411))),
  AMF = list(
    Moist = list(
      R2 = c(0.205717312211, 0.0587404322395, 0.0386270756416, 0.0313224396966, 0.0253301728397, 0.035645058084, 0.0261436611111, 0.0200745939724, 0.0245293292923, 0.0347000129608, 0.0170083017561),
      F  = c(4.69321983847, 2.68019992041, 1.76247060352, 1.42917573435, 1.15576145154, 1.62640753902, 1.19287917637, 0.915960661433, 1.11922067834, 1.58328715724, 0.776052325036)),
    Dry = list(
      R2 = c(0.265626431346, 0.0304134480643, 0.022373839374, 0.0181951907081, 0.0209883325438, 0.0428407315027, 0.0227108368504, 0.0209878386162, 0.0253350386307, 0.0215124017152, 0.0246199438678),
      F  = c(6.03202946595, 1.38129939822, 1.01616136381, 0.826378052315, 0.953235261292, 1.94571416299, 1.03146690925, 0.953212828391, 1.15065130203, 0.977037114658, 1.11817356509))) )
```

Side by side, one table per community. The published values have two
decimals; vegan’s and mieco’s are rounded to three here:

``` r

s4_tab <- do.call(rbind, lapply(names(s4), function (cm) {
  do.call(rbind, lapply(names(sites), function (s) {
    tb <- s4[[cm]][[s]]$table[terms, ]
    data.frame(
      community = cm, site = s, term = terms,
      R2_pub = pub[[cm]][[s]]$R2, R2_vegan = ref_s4[[cm]][[s]]$R2, R2_mieco = tb$R2,
      F_pub  = pub[[cm]][[s]]$F,  F_vegan  = ref_s4[[cm]][[s]]$F,  F_mieco  = tb$F,
      p_pub  = pub[[cm]][[s]]$p,  p_mieco  = tb[['Pr(>F)']] )
  }))
}))
rownames(s4_tab) <- NULL

show_s4 <- function (cm) {
  x <- s4_tab[s4_tab$community == cm, -1]
  num <- c('R2_vegan', 'R2_mieco', 'F_vegan', 'F_mieco')
  x[num] <- round(x[num], 3)
  print(x, row.names = FALSE)
}
show_s4('Bacteria')
```

    ##   site      term R2_pub R2_vegan R2_mieco F_pub F_vegan F_mieco p_pub p_mieco
    ##  Moist Treatment   0.14    0.144    0.144  3.33   3.331   3.331 <0.01   0.001
    ##  Moist        pH   0.11    0.105    0.105  4.88   4.883   4.883 <0.01   0.001
    ##  Moist         P   0.04    0.042    0.042  1.92   1.935   1.935 <0.01   0.003
    ##  Moist        Al   0.04    0.039    0.039  1.80   1.801   1.801 <0.05   0.011
    ##  Moist        Ca   0.03    0.032    0.032  1.48   1.479   1.479 <0.05   0.048
    ##  Moist        Cu   0.03    0.030    0.030  1.39   1.392   1.392  0.06   0.063
    ##  Moist        Fe   0.03    0.032    0.032  1.48   1.477   1.477 <0.05   0.030
    ##  Moist         K   0.03    0.026    0.026  1.20   1.202   1.202  0.18   0.153
    ##  Moist        Mg   0.03    0.029    0.029  1.32   1.325   1.325  0.08   0.091
    ##  Moist        Mn   0.03    0.026    0.026  1.19   1.193   1.193  0.17   0.157
    ##  Moist        Zn   0.02    0.021    0.021  0.99   0.989   0.989  0.45   0.454
    ##    Dry Treatment   0.20    0.204    0.204  4.57   4.571   4.571 <0.01   0.001
    ##    Dry        pH   0.05    0.048    0.048  2.13   2.127   2.127 <0.01   0.003
    ##    Dry         P   0.03    0.031    0.031  1.38   1.376   1.376  0.07   0.071
    ##    Dry        Al   0.04    0.040    0.040  1.78   1.777   1.777 <0.01   0.007
    ##    Dry        Ca   0.03    0.031    0.031  1.40   1.402   1.402 <0.05   0.043
    ##    Dry        Cu   0.03    0.031    0.031  1.39   1.387   1.387  0.06   0.069
    ##    Dry        Fe   0.03    0.031    0.031  1.36   1.364   1.364  0.06   0.074
    ##    Dry         K   0.02    0.020    0.020  0.90   0.899   0.899  0.66   0.605
    ##    Dry        Mg   0.02    0.023    0.023  1.02   1.016   1.016  0.41   0.412
    ##    Dry        Mn   0.03    0.028    0.028  1.27   1.274   1.274  0.11   0.104
    ##    Dry        Zn   0.02    0.021    0.021  0.95   0.957   0.957  0.50   0.529

``` r

show_s4('Fungi')
```

    ##   site      term R2_pub R2_vegan R2_mieco F_pub F_vegan F_mieco p_pub p_mieco
    ##  Moist Treatment   0.13    0.126    0.126  2.50   2.511   2.511 <0.01   0.001
    ##  Moist        pH   0.05    0.049    0.049  1.96   1.957   1.957 <0.01   0.001
    ##  Moist         P   0.04    0.041    0.041  1.63   1.621   1.621 <0.01   0.003
    ##  Moist        Al   0.03    0.031    0.031  1.25   1.239   1.239  0.08   0.075
    ##  Moist        Ca   0.03    0.031    0.031  1.24   1.246   1.246  0.06   0.063
    ##  Moist        Cu   0.04    0.036    0.036  1.42   1.421   1.421 <0.05   0.014
    ##  Moist        Fe   0.03    0.030    0.030  1.18   1.176   1.176  0.10   0.115
    ##  Moist         K   0.02    0.025    0.025  0.98   0.992   0.992  0.54   0.480
    ##  Moist        Mg   0.03    0.029    0.029  1.14   1.147   1.147  0.16   0.145
    ##  Moist        Mn   0.03    0.026    0.026  1.03   1.040   1.040  0.39   0.364
    ##  Moist        Zn   0.02    0.024    0.024  0.96   0.956   0.956  0.58   0.573
    ##    Dry Treatment   0.16    0.165    0.165  2.95   2.976   2.976 <0.01   0.001
    ##    Dry        pH   0.03    0.026    0.026  0.92   0.923   0.923  0.71   0.692
    ##    Dry         P   0.03    0.030    0.030  1.08   1.089   1.089  0.23   0.222
    ##    Dry        Al   0.03    0.027    0.027  0.95   0.963   0.963  0.60   0.530
    ##    Dry        Ca   0.03    0.028    0.028  1.03   1.012   1.012  0.37   0.421
    ##    Dry        Cu   0.04    0.036    0.036  1.30   1.305   1.305  0.04   0.034
    ##    Dry        Fe   0.03    0.031    0.031  1.12   1.123   1.123  0.18   0.166
    ##    Dry         K   0.03    0.025    0.025  0.91   0.907   0.907  0.79   0.777
    ##    Dry        Mg   0.03    0.027    0.027  1.00   0.985   0.985  0.44   0.500
    ##    Dry        Mn   0.03    0.027    0.027  0.97   0.971   0.971  0.53   0.540
    ##    Dry        Zn   0.03    0.026    0.026  0.95   0.952   0.952  0.65   0.615

``` r

show_s4('AMF')
```

    ##   site      term R2_pub R2_vegan R2_mieco F_pub F_vegan F_mieco p_pub p_mieco
    ##  Moist Treatment   0.21    0.206    0.206  4.69   4.693   4.693 <0.01   0.001
    ##  Moist        pH   0.06    0.059    0.059  2.68   2.680   2.680 <0.01   0.001
    ##  Moist         P   0.04    0.039    0.039  1.76   1.762   1.762 <0.05   0.024
    ##  Moist        Al   0.03    0.031    0.031  1.43   1.429   1.429  0.10   0.067
    ##  Moist        Ca   0.04    0.025    0.025  1.16   1.156   1.156  0.22   0.236
    ##  Moist        Cu   0.03    0.036    0.036  1.63   1.626   1.626 <0.05   0.043
    ##  Moist        Fe   0.02    0.026    0.026  1.19   1.193   1.193  0.24   0.221
    ##  Moist         K   0.02    0.020    0.020  0.92   0.916   0.916  0.59   0.547
    ##  Moist        Mg   0.03    0.025    0.025  1.12   1.119   1.119  0.29   0.276
    ##  Moist        Mn   0.03    0.035    0.035  1.58   1.583   1.583 <0.05   0.043
    ##  Moist        Zn   0.02    0.017    0.017  0.78   0.776   0.776  0.78   0.794
    ##    Dry Treatment   0.27    0.266    0.266  6.03   6.032   6.032 <0.01   0.001
    ##    Dry        pH   0.03    0.030    0.030  1.38   1.381   1.381  0.09   0.108
    ##    Dry         P   0.02    0.022    0.022  1.01   1.016   1.016  0.41   0.393
    ##    Dry        Al   0.02    0.018    0.018  0.83   0.826   0.826  0.72   0.710
    ##    Dry        Ca   0.02    0.021    0.021  0.95   0.953   0.953  0.48   0.514
    ##    Dry        Cu   0.04    0.043    0.043  1.95   1.946   1.946 <0.01   0.008
    ##    Dry        Fe   0.02    0.023    0.023  1.03   1.031   1.031  0.37   0.355
    ##    Dry         K   0.02    0.021    0.021  0.95   0.953   0.953  0.54   0.564
    ##    Dry        Mg   0.03    0.025    0.025  1.15   1.151   1.151  0.25   0.215
    ##    Dry        Mn   0.02    0.022    0.022  0.98   0.977   0.977  0.49   0.473
    ##    Dry        Zn   0.02    0.025    0.025  1.12   1.118   1.118  0.28   0.253

**mieco against vegan.** On the same tables, all 132 values agree to
rounding:

``` r

c(R2 = max(abs(s4_tab$R2_mieco - s4_tab$R2_vegan)),
  F  = max(abs(s4_tab$F_mieco  - s4_tab$F_vegan)))
```

    ##           R2            F 
    ## 3.583800e-13 4.940048e-12

**mieco against the paper.** The headline numbers are reproduced: stage
explains 14% (bacteria) and 13% (fungi) of the variation at the moist
site, and 20% and 16% at the dry site, as the results text states.
Counting the values that round to the published two decimals:

``` r

s4_tab$R2_match <- abs(round(s4_tab$R2_mieco, 2) - s4_tab$R2_pub) < 1e-9
s4_tab$F_match  <- abs(round(s4_tab$F_mieco, 2)  - s4_tab$F_pub)  < 1e-9
aggregate(cbind(R2_match, F_match) ~ community + site, data = s4_tab, FUN = sum)
```

    ##   community  site R2_match F_match
    ## 1       AMF   Dry       11      10
    ## 2  Bacteria   Dry       11      10
    ## 3     Fungi   Dry       11       5
    ## 4       AMF Moist        7      11
    ## 5  Bacteria Moist       11      10
    ## 6     Fungi Moist       11       4

``` r

s4_tab[!s4_tab$R2_match | !s4_tab$F_match,
       c('community', 'site', 'term', 'R2_pub', 'R2_mieco', 'F_pub', 'F_mieco')]
```

    ##    community  site      term R2_pub   R2_mieco F_pub   F_mieco
    ## 3   Bacteria Moist         P   0.04 0.04176705  1.92 1.9354427
    ## 22  Bacteria   Dry        Zn   0.02 0.02140196  0.95 0.9571377
    ## 23     Fungi Moist Treatment   0.13 0.12614940  2.50 2.5114569
    ## 25     Fungi Moist         P   0.04 0.04071131  1.63 1.6210098
    ## 26     Fungi Moist        Al   0.03 0.03112055  1.25 1.2391328
    ## 27     Fungi Moist        Ca   0.03 0.03129379  1.24 1.2460307
    ## 30     Fungi Moist         K   0.02 0.02490518  0.98 0.9916541
    ## 31     Fungi Moist        Mg   0.03 0.02880509  1.14 1.1469375
    ## 32     Fungi Moist        Mn   0.03 0.02611204  1.03 1.0397080
    ## 34     Fungi   Dry Treatment   0.16 0.16452623  2.95 2.9764426
    ## 36     Fungi   Dry         P   0.03 0.03009798  1.08 1.0890046
    ## 37     Fungi   Dry        Al   0.03 0.02660542  0.95 0.9626370
    ## 38     Fungi   Dry        Ca   0.03 0.02796718  1.03 1.0119080
    ## 39     Fungi   Dry        Cu   0.04 0.03607473  1.30 1.3052552
    ## 42     Fungi   Dry        Mg   0.03 0.02723245  1.00 0.9853239
    ## 49       AMF Moist        Ca   0.04 0.02533017  1.16 1.1557615
    ## 50       AMF Moist        Cu   0.03 0.03564506  1.63 1.6264075
    ## 51       AMF Moist        Fe   0.02 0.02614366  1.19 1.1928792
    ## 53       AMF Moist        Mg   0.03 0.02452933  1.12 1.1192207
    ## 58       AMF   Dry         P   0.02 0.02237384  1.01 1.0161614

Out of 132 published values, 112 match. The mismatches fall into three
groups.

**Bacteria and dry-site AMF.** Three F values differ from the published
ones by 0.01 or 0.02 after rounding, while every R² matches. vegan gives
the same values as mieco here, so this is not a difference between
implementations; most likely these are rounding or transcription slips
in the table.

**Moist-site AMF.** All eleven F values match, but four R² values (Ca,
Cu, Fe, Mg) don’t, and they are inconsistent with the table’s own F
values. In a sequential PERMANOVA each term’s R² is its F times the
residual R² over the residual degrees of freedom, so the published F
values imply these R²:

``` r

a <- pub$AMF$Moist
implied <- data.frame(term = terms, R2_pub = a$R2, F_pub = a$F,
                      R2_implied_by_pub_F = round(a$F * a$resid / 22, 3),
                      R2_mieco = round(s4$AMF$Moist$table[terms, 'R2'], 3))
implied[implied$term %in% c('Ca', 'Cu', 'Fe', 'Mg'), ]
```

    ##   term R2_pub F_pub R2_implied_by_pub_F R2_mieco
    ## 5   Ca   0.04  1.16               0.025    0.025
    ## 6   Cu   0.03  1.63               0.036    0.036
    ## 7   Fe   0.02  1.19               0.026    0.026
    ## 9   Mg   0.03  1.12               0.024    0.025

The R² implied by the published F values agree with mieco’s, so the R²
column of the printed table has errors in these four rows.

**Fungi.** All 22 R² values match, but 13 of the 22 F values differ, by
up to 0.03 (2.98 against 2.95 for stage at the dry site), some higher
and some lower. The rarefied fungal table used here is the one behind
the paper’s figures, since it reproduces the ASV count and the PCoA axis
percentages of Fig. 2b exactly. We could not establish why the F values
of Table S4 differ.

**p-values.** These are permutation p-values, from different random
permutations than the authors’, so only the side of 0.05 they fall on
can be compared. The published value `'<0.01'` or `'<0.05'` counts as
significant:

``` r

pub_sig   <- grepl('^<', s4_tab$p_pub) | as.numeric(sub('^<', '', s4_tab$p_pub)) < 0.05
mieco_sig <- s4_tab$p_mieco < 0.05
table(published = ifelse(pub_sig, 'p < 0.05', 'p >= 0.05'),
      mieco     = ifelse(mieco_sig, 'p < 0.05', 'p >= 0.05'))
```

    ##            mieco
    ## published   p < 0.05 p >= 0.05
    ##   p < 0.05        23         0
    ##   p >= 0.05        0        43

``` r

s4_tab[pub_sig != mieco_sig, c('community', 'site', 'term', 'F_pub', 'p_pub', 'F_mieco', 'p_mieco')]
```

    ## [1] community site      term      F_pub     p_pub     F_mieco   p_mieco  
    ## <0 rows> (or 0-length row.names)

The one disagreement is a term whose p-value is close to 0.05 in both:
calcium for dry-site bacteria, with p = 0.048 in vegan’s run
(`reference_output.txt`) and 0.043 here. A different set of 999
permutations can move such a p-value across the line.

## Pairwise tests, dispersion and ANOSIM

The paper then asks which stages differ, with pairwise PERMANOVA
(`pairwise.adonis()`, Bonferroni-adjusted), whether the stages differ in
spread rather than location (vegan’s `betadisper(bias.adjust = TRUE)`
and `permutest(pairwise = TRUE)`), and, where spreads differ, with
ANOSIM. All three take the same distances, all samples of a site.

`betadisper()` measures distances to each group’s spatial median by
default, while
[`permdisp()`](https://cmmr.github.io/mieco/reference/permdisp.md)
defaults to the centroid, so `type = 'median'` is given here.
`bias_adjust = TRUE` is vegan’s `bias.adjust = TRUE`.

``` r

tests <- list()
for (cm in names(rare)) for (s in names(sites)) {
  m  <- comm[[cm]]$meta[rownames(rare[[cm]]), ]
  in_site <- m$Site == sites[[s]]
  dm <- bray(rare[[cm]][in_site, ], norm = 'hellinger')
  mm <- m[in_site, ]
  tests[[cm]][[s]] <- list(
    pairwise = permanova(dm, 'Treatment', mm, pairwise = TRUE,
                         p_adjust = 'bonferroni', seed = 1)$pairwise,
    permdisp = permdisp(dm, 'Treatment', mm, type = 'median', bias_adjust = TRUE,
                        pairwise = TRUE, seed = 1),
    anosim   = anosim(dm, 'Treatment', mm, seed = 1) )
}
tests$Bacteria$Dry$permdisp
```

    ## Homogeneity of multivariate dispersions (PERMDISP) of Bray-Curtis Dissimilarity
    ## 
    ## F = 2.69, p = 0.079, z = 1.511
    ## Permutations: 999 (free)
    ## 
    ## Distances to group spatial medians, adjusted for small groups:
    ##     OSF Pasture     YSF 
    ##  0.5294  0.4836  0.4673 
    ## 
    ##           Df  Sum Sq  Mean Sq    F N.Perm Pr(>F)  
    ## Groups     2 0.02484 0.012422 2.69    999  0.079 .
    ## Residuals 33 0.15236 0.004617                     
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Pairwise t tests (p-values adjusted by Holm's method):
    ##                  t Df      z  n n_perm p_value p_value_perm p_adjusted
    ## OSF-Pasture 1.4256 22 1.3676 24    999 0.16802        0.168    0.33605
    ## OSF-YSF     2.2997 22 2.2210 24    999 0.03133        0.022    0.09399
    ## Pasture-YSF 0.6967 22 0.6414 24    999 0.49327        0.496    0.49327
    ##             p_adjusted_perm
    ## OSF-Pasture           0.336
    ## OSF-YSF               0.066
    ## Pasture-YSF           0.496

Reference values from vegan, on the same tables
(`reference_output.txt`):

``` r

# pair_R2: adonis2(dm ~ Treatment) on each pair of stages; disp: betadisper()
# mean distance to the group's spatial median; disp_F: permutest() F;
# disp_F_centroid: the same F with betadisper(type = 'centroid');
# anosim_R: anosim() R.
ref_pw <- list(
  Bacteria = list(
    Moist = list(pair_R2 = c(`OSF-Pasture` = 0.15492690311, `OSF-YSF` = 0.0752950580436, `Pasture-YSF` = 0.105394083509),
                 disp = c(OSF = 0.479910751747, Pasture = 0.508078414895, YSF = 0.505321748867),
                 disp_F = 0.803482464916, disp_F_centroid = 1.12439026645, anosim_R = 0.360097514942),
    Dry   = list(pair_R2 = c(`OSF-Pasture` = 0.175921551835, `OSF-YSF` = 0.143207514805, `Pasture-YSF` = 0.171875639687),
                 disp = c(OSF = 0.529355061802, Pasture = 0.483644077259, YSF = 0.467278595788),
                 disp_F = 2.69025495322, disp_F_centroid = 3.63810382989, anosim_R = 0.621890198279)),
  Fungi = list(
    Moist = list(pair_R2 = c(`OSF-Pasture` = 0.122287498282, `OSF-YSF` = 0.0802912884196, `Pasture-YSF` = 0.0915263184206),
                 disp = c(OSF = 0.629766729582, Pasture = 0.629952481701, YSF = 0.645426648346),
                 disp_F = 0.594928290649, disp_F_centroid = 0.815102461244, anosim_R = 0.50013106847),
    Dry   = list(pair_R2 = c(`OSF-Pasture` = 0.111442906751, `OSF-YSF` = 0.160890082622, `Pasture-YSF` = 0.118286373925),
                 disp = c(OSF = 0.643517500129, Pasture = 0.663882960837, YSF = 0.58881838013),
                 disp_F = 14.5549816305, disp_F_centroid = 19.306144762, anosim_R = 0.768887705518)),
  AMF = list(
    Moist = list(pair_R2 = c(`OSF-Pasture` = 0.225712459238, `OSF-YSF` = 0.090543277775, `Pasture-YSF` = 0.170214071969),
                 disp = c(OSF = 0.489470458625, Pasture = 0.51646245338, YSF = 0.544718236863),
                 disp_F = 3.76289059608, disp_F_centroid = 4.89407255293, anosim_R = 0.566137150047),
    Dry   = list(pair_R2 = c(`OSF-Pasture` = 0.19995022719, `OSF-YSF` = 0.257725418624, `Pasture-YSF` = 0.187370342593),
                 disp = c(OSF = 0.559086767664, Pasture = 0.596508935749, YSF = 0.511991953162),
                 disp_F = 4.49583114963, disp_F_centroid = 5.64563473396, anosim_R = 0.828399738122)) )
```

**Pairwise PERMANOVA.**

``` r

pw_tab <- do.call(rbind, lapply(names(tests), function (cm) {
  do.call(rbind, lapply(names(sites), function (s) {
    pw  <- tests[[cm]][[s]]$pairwise
    key <- sapply(strsplit(rownames(pw), '-'), function (p) paste(sort(p), collapse = '-'))
    data.frame(community = cm, site = s, pair = key,
               R2_vegan = ref_pw[[cm]][[s]]$pair_R2[key], R2_mieco = pw$R2,
               p_bonferroni_mieco = pw$p_adjusted)
  }))
}))
rownames(pw_tab) <- NULL
print(pw_tab, digits = 4)
```

    ##    community  site        pair R2_vegan R2_mieco p_bonferroni_mieco
    ## 1   Bacteria Moist OSF-Pasture  0.15493  0.15493              0.003
    ## 2   Bacteria Moist     OSF-YSF  0.07530  0.07530              0.051
    ## 3   Bacteria Moist Pasture-YSF  0.10539  0.10539              0.003
    ## 4   Bacteria   Dry OSF-Pasture  0.17592  0.17592              0.003
    ## 5   Bacteria   Dry     OSF-YSF  0.14321  0.14321              0.003
    ## 6   Bacteria   Dry Pasture-YSF  0.17188  0.17188              0.003
    ## 7      Fungi Moist OSF-Pasture  0.12229  0.12229              0.003
    ## 8      Fungi Moist     OSF-YSF  0.08029  0.08029              0.003
    ## 9      Fungi Moist Pasture-YSF  0.09153  0.09153              0.006
    ## 10     Fungi   Dry OSF-Pasture  0.11144  0.11144              0.003
    ## 11     Fungi   Dry     OSF-YSF  0.16089  0.16089              0.003
    ## 12     Fungi   Dry Pasture-YSF  0.11829  0.11829              0.003
    ## 13       AMF Moist OSF-Pasture  0.22571  0.22571              0.003
    ## 14       AMF Moist     OSF-YSF  0.09054  0.09054              0.015
    ## 15       AMF Moist Pasture-YSF  0.17021  0.17021              0.003
    ## 16       AMF   Dry OSF-Pasture  0.19995  0.19995              0.003
    ## 17       AMF   Dry     OSF-YSF  0.25773  0.25773              0.003
    ## 18       AMF   Dry Pasture-YSF  0.18737  0.18737              0.003

``` r

max(abs(pw_tab$R2_mieco - pw_tab$R2_vegan))
```

    ## [1] 4.120038e-13

At the dry site every pair of stages differs, for all three communities,
as the paper reports. At the moist site:

- **Bacteria.** The paper: pastures differ from both forest stages, and
  young and old forests “had similar composition”. Pastures do differ
  from both, with the largest R². But young and old forests also differ
  (R² = 0.075, Bonferroni p = 0.051). vegan’s p-value for this pair is
  0.030 (`reference_output.txt`). The difference is about half as large
  as the pasture contrasts, but it is below 0.05.
- **Fungi.** The paper: pastures differ from old forests but not from
  young forests. Here all three pairs differ (each Bonferroni p at most
  0.006, and 0.006 or less in vegan). This may be related to the fungal
  Table S4 differences above.
- **AMF.** The paper: pastures had unique communities. They do, and
  young and old forests also differ from each other, with a smaller R².

**Dispersion.** `betadisper()` stops its search for each group’s spatial
median early, while
[`permdisp()`](https://cmmr.github.io/mieco/reference/permdisp.md)
solves for it exactly. The group mean distances still agree to about
eight digits (a mean distance changes little near its minimum), but each
sample’s distance only to about five, so the F statistics agree to about
four significant digits:

``` r

pd_tab <- do.call(rbind, lapply(names(tests), function (cm) {
  do.call(rbind, lapply(names(sites), function (s) {
    pd <- tests[[cm]][[s]]$permdisp
    r  <- ref_pw[[cm]][[s]]
    data.frame(community = cm, site = s,
               OSF = pd$dispersions[['OSF']], Pasture = pd$dispersions[['Pasture']],
               YSF = pd$dispersions[['YSF']],
               max_diff_vs_vegan = max(abs(pd$dispersions[names(r$disp)] - r$disp)),
               F_vegan = r$disp_F, F_mieco = unname(pd$statistic), p_mieco = pd$p_value)
  }))
}))
print(pd_tab, digits = 5)
```

    ##   community  site     OSF Pasture     YSF max_diff_vs_vegan  F_vegan  F_mieco
    ## 1  Bacteria Moist 0.47991 0.50808 0.50532        1.7248e-09  0.80348  0.80340
    ## 2  Bacteria   Dry 0.52936 0.48364 0.46728        2.7770e-10  2.69025  2.69036
    ## 3     Fungi Moist 0.62977 0.62995 0.64543        1.1566e-09  0.59493  0.59496
    ## 4     Fungi   Dry 0.64352 0.66388 0.58882        1.2691e-09 14.55498 14.55416
    ## 5       AMF Moist 0.48947 0.51646 0.54472        1.1383e-08  3.76289  3.76277
    ## 6       AMF   Dry 0.55909 0.59651 0.51199        8.3549e-09  4.49583  4.49551
    ##   p_mieco
    ## 1   0.470
    ## 2   0.079
    ## 3   0.544
    ## 4   0.001
    ## 5   0.033
    ## 6   0.020

With centroids instead of spatial medians (`type = 'centroid'` in both
packages) nothing is approximated, and the F statistics agree to
rounding:

``` r

F_centroid <- sapply(names(tests), function (cm) sapply(names(sites), function (s) {
  m <- comm[[cm]]$meta[rownames(rare[[cm]]), ]
  in_site <- m$Site == sites[[s]]
  pd <- permdisp(bray(rare[[cm]][in_site, ], norm = 'hellinger'), 'Treatment', m[in_site, ],
                 type = 'centroid', bias_adjust = TRUE, permutations = 0)
  unname(pd$statistic) }))
F_centroid_vegan <- sapply(names(tests), function (cm)
  sapply(names(sites), function (s) ref_pw[[cm]][[s]]$disp_F_centroid))
F_centroid
```

    ##       Bacteria      Fungi      AMF
    ## Moist 1.124390  0.8151025 4.894073
    ## Dry   3.638104 19.3061448 5.645635

``` r

max(abs(F_centroid - F_centroid_vegan))
```

    ## [1] 2.212275e-11

The results below use the spatial median, as the paper did.

The paper finds no differences in dispersion at the moist site, which
holds for bacteria and fungi. At the dry site it reports that young
forests had lower dispersion than the other stages for both bacteria and
fungi. For fungi that is clear: young forests are the least dispersed,
and the overall test is significant. For bacteria, young forests are
also the least dispersed, but the overall test is not significant (p =
0.079; vegan: 0.091), and of the pairwise tests only young against old
forests is below 0.05 before adjustment:

``` r

tests$Bacteria$Dry$permdisp$pairwise[, c('t', 'p_value_perm', 'p_adjusted_perm')]
```

    ##                     t p_value_perm p_adjusted_perm
    ## OSF-Pasture 1.4255873        0.168           0.336
    ## OSF-YSF     2.2996661        0.022           0.066
    ## Pasture-YSF 0.6967224        0.496           0.496

`permutest(pairwise = TRUE)` reports unadjusted permutation p-values;
for this pair vegan gives 0.037.

**ANOSIM.** The paper reports ANOSIM P \< 0.05 at the dry site, used
there because dispersions differ. The R statistics:

``` r

an_tab <- do.call(rbind, lapply(names(tests), function (cm) {
  do.call(rbind, lapply(names(sites), function (s) {
    an <- tests[[cm]][[s]]$anosim
    data.frame(community = cm, site = s, R_vegan = ref_pw[[cm]][[s]]$anosim_R,
               R_mieco = unname(an$statistic), p_mieco = an$p_value)
  }))
}))
print(an_tab, digits = 4)
```

    ##   community  site R_vegan R_mieco p_mieco
    ## 1  Bacteria Moist  0.3601  0.3601   0.001
    ## 2  Bacteria   Dry  0.6219  0.6219   0.001
    ## 3     Fungi Moist  0.5001  0.5001   0.001
    ## 4     Fungi   Dry  0.7689  0.7689   0.001
    ## 5       AMF Moist  0.5661  0.5661   0.001
    ## 6       AMF   Dry  0.8284  0.8284   0.001

``` r

max(abs(an_tab$R_mieco - an_tab$R_vegan))
```

    ## [1] 2.053913e-13

Every stage grouping is significant (p = 0.001, the smallest possible
with 999 permutations), with larger R at the dry site than at the moist
site, in line with the paper’s conclusion that communities at the dry
site differ more between stages.

## How much does the rarefaction draw matter?

Everything above used the authors’ own random draw. A reader starting
from the count tables would rarefy with
[`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md), which
draws a different table. On mieco’s seed-1000 table, mieco and vegan
again agree to rounding (`reference.r`, part B, runs vegan on that
table):

``` r

# vegan 2.7.8 adonis2() on the table from rarefy(seed = 1000), bacteria
# (reference_output.txt, part B):
ref_s4_mieco_draw <- list(
  Moist = list(
    R2 = c(0.143975594844, 0.105853021213, 0.0415977577516, 0.0388172166169, 0.0314579537081, 0.0300900897202, 0.0322027578257, 0.0260984893408, 0.0284478467196, 0.0257114378238, 0.0211131846651),
    F  = c(3.33673815016, 4.90644007513, 1.92811601719, 1.79923392863, 1.45812148757, 1.39471902054, 1.49264423174, 1.20970259077, 1.31859869087, 1.19176219519, 0.978626534863)),
  Dry = list(
    R2 = c(0.204650554014, 0.0474505674193, 0.0309576369643, 0.0397780838627, 0.0314445172546, 0.0310307562366, 0.0304835273914, 0.0199906579997, 0.0226147312276, 0.0283247657409, 0.0215747426072),
    F  = c(4.57831720507, 2.1230702282, 1.38513069388, 1.77978199581, 1.40691507087, 1.38840225328, 1.36391771427, 0.894437583145, 1.01184591038, 1.26732871988, 0.965313929878)) )

table_s4 <- function (rarefied, meta, site, permutations = 999) {
  m    <- meta[rownames(rarefied), ]
  keep <- m$Site == site & complete.cases(m[, soil])
  permanova(bray(rarefied[keep, ], norm = 'hellinger'), fmla, data = m[keep, ],
            by = 'terms', permutations = permutations, seed = 1)$table[terms, ]
}
s4_mieco_draw <- lapply(sites, table_s4, rarefied = rare_mieco$Bacteria,
                        meta = comm$Bacteria$meta, permutations = 0)
sapply(names(sites), function (s) c(
  R2 = max(abs(s4_mieco_draw[[s]]$R2 - ref_s4_mieco_draw[[s]]$R2)),
  F  = max(abs(s4_mieco_draw[[s]]$F  - ref_s4_mieco_draw[[s]]$F))))
```

    ##           Moist          Dry
    ## R2 4.481970e-13 4.923839e-14
    ## F  4.470868e-12 4.412692e-12

To see the spread across draws, `rarefy(times = 20)` draws 20 tables,
and the bacterial model of Table S4 is refitted on each (without
permutations, since only R² is needed):

``` r

draws <- rarefy(comm$Bacteria$counts, depth = 18000, seed = 1, times = 20)
r2 <- lapply(sites, function (s) sapply(draws, function (r)
  table_s4(r, comm$Bacteria$meta, s, permutations = 0)$R2))
spread <- do.call(cbind, lapply(names(sites), function (s) {
  x <- round(cbind(authors = s4$Bacteria[[s]]$table[terms, 'R2'],
                   min = apply(r2[[s]], 1, min), max = apply(r2[[s]], 1, max)), 3)
  colnames(x) <- paste(s, colnames(x))
  x
}))
rownames(spread) <- terms
spread
```

    ##           Moist authors Moist min Moist max Dry authors Dry min Dry max
    ## Treatment         0.144     0.144     0.145       0.204   0.204   0.205
    ## pH                0.105     0.105     0.106       0.048   0.047   0.048
    ## P                 0.042     0.041     0.042       0.031   0.031   0.031
    ## Al                0.039     0.038     0.039       0.040   0.039   0.040
    ## Ca                0.032     0.032     0.032       0.031   0.031   0.032
    ## Cu                0.030     0.030     0.030       0.031   0.031   0.031
    ## Fe                0.032     0.032     0.032       0.031   0.030   0.031
    ## K                 0.026     0.026     0.026       0.020   0.020   0.020
    ## Mg                0.029     0.028     0.029       0.023   0.022   0.023
    ## Mn                0.026     0.026     0.026       0.028   0.028   0.028
    ## Zn                0.021     0.021     0.021       0.021   0.021   0.022

``` r

# Each draw's R2 minus the R2 of the authors' draw, in thousandths
op <- par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2, 1), bg = 'white')
for (s in names(sites)) {
  dev <- 1000 * (r2[[s]] - s4$Bacteria[[s]]$table[terms, 'R2'])
  stripchart(as.data.frame(t(dev)), vertical = TRUE, method = 'jitter', jitter = 0.2,
             pch = 16, col = '#4E9FDE99', las = 2, group.names = sub('Treatment', 'stage', terms),
             ylab = 'R2 minus the authors\' R2 (x 1000)', main = paste('Bacteria,', s))
  abline(h = 0, col = 'grey50')
}
```

![Strip charts of how much the R-squared of each term of the bacterial
Table S4 model differs from the authors' draw over 20 rarefactions, at
the moist and the dry site; every difference is below
0.001.](case_soil_succession_files/figure-html/draws-1.png)

``` r

par(op)
```

Across the 20 draws no R² moves by more than 9.8^{-4}. That is enough to
change the second decimal of a value near a rounding boundary, but none
of the paper’s conclusions.

## What was not reproduced

- **Nitrogen-fixing bacteria and plant pathogenic fungi** (Fig. 3b-c and
  the corresponding columns of Table S4). These are subsets of ASVs
  chosen by genus. The shared ASV tables have no taxonomy, and the
  taxonomy that is shared (`Rel_Abundance_Tables_*.xlsx`) is relative
  abundance summed by rank and stage, not a per-ASV assignment, so the
  subsets can’t be rebuilt.
- **LEfSe** (differentially abundant taxa, Table S2 and S3
  superscripts). The authors ran it on the MicrobiomeAnalyst web server,
  with its own filters, on taxa at named ranks. mieco has
  [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md), but
  without ASV taxonomy the comparison isn’t possible.
- **Tree community analyses** (Fig. 1: tree species richness, NMDS of
  Ružička dissimilarities). These use plot inventories, not microbial
  counts.
- **Table S1** (soil chemistry means and Wilcoxon tests) was not
  checked.

## Summary

| Result | Published | vegan / ape / stats, same tables | mieco |
|:---|:---|:---|:---|
| ASVs left after rarefying | 24,267; 9,983; 1,486 | 24,267; 9,983; 1,486 (phyloseq) | same, after redrawing the authors’ table |
| Shannon, Kruskal-Wallis | 9 statements | agrees with mieco to rounding | 8 of 9 reproduced; bacteria at the moist site p = 0.049, no pair significant |
| AMF, moist: OSF vs P and YSF | P \< 0.05 | FDR p = 0.008, 0.031 | identical |
| AMF, moist: Fig. 3a letters | a, ab, b | a, a, b (FDR) | a, a, b (FDR); a, ab, b with Bonferroni |
| PCoA, % of variance, axes 1-2 | 6 values | agrees with mieco to rounding | all 6 match |
| Table S4 PERMANOVA, R² and F | 132 values | agrees with mieco to rounding | 112 match to 2 decimals; misprints in moist AMF R²; fungal values differ by up to 0.03 (cause not found) |
| Pairwise PERMANOVA | P differs from forests; moist YSF ~ OSF | agrees with mieco to rounding | moist YSF and OSF also differ (bacteria, fungi) |
| PERMDISP, dry YSF less dispersed | bacteria and fungi | F agrees to 4 digits (spatial median), to rounding (centroid) | fungi yes; bacteria only YSF vs OSF |
| ANOSIM at the dry site | P \< 0.05 | agrees with mieco to rounding | p = 0.001 for all |

## Checks

These assertions stop the site build if mieco’s results drift from the
reference implementations.

``` r

# Rarefied tables: the authors' draw is reproduced.
stopifnot(sapply(rare, function (x) sum(colSums(x) > 0)) == c(24267, 9983, 1486))

# Shannon diversity and Kruskal-Wallis H (vegan::diversity, stats::kruskal.test)
for (cm in names(sh))
  stopifnot(all.equal(unname(head(sh[[cm]], 3)), ref_shannon3[[cm]], tolerance = 1e-10))
stopifnot(all.equal(kw$H, kw$H_stats, tolerance = 1e-10))
stopifnot(all.equal(kw$p, kw$p_stats, tolerance = 1e-9))
stopifnot(all.equal(unname(mieco_wilcox_amf[names(ref_wilcox_amf)]),
                    unname(ref_wilcox_amf), tolerance = 1e-9))

# Fig. 3a letters: FDR (the methods) against Bonferroni (the figure).
stopifnot(identical(letters_amf$letters, c('a', 'a', 'b')),
          identical(letters_ref$letters[match(letters_amf$group, letters_ref$group)], c('a', 'a', 'b')),
          identical(letters_bonf$letters, unname(letters_amf$paper_fig3a)))
stopifnot(identical(unique(letters_all$test[letters_all$letters != 'a']), 'AMF moist'))

# PCoA percentages (ape::pcoa)
stopifnot(all.equal(pcoa_pct$mieco, pcoa_pct$ape_5.8.1, tolerance = 1e-10))

# Table S4 (vegan::adonis2, by = 'terms'), on both the authors' and mieco's draws
stopifnot(all.equal(s4_tab$R2_mieco, s4_tab$R2_vegan, tolerance = 1e-9))
stopifnot(all.equal(s4_tab$F_mieco,  s4_tab$F_vegan,  tolerance = 1e-9))
for (s in names(sites)) {
  stopifnot(all.equal(s4_mieco_draw[[s]]$R2, ref_s4_mieco_draw[[s]]$R2, tolerance = 1e-9))
  stopifnot(all.equal(s4_mieco_draw[[s]]$F,  ref_s4_mieco_draw[[s]]$F,  tolerance = 1e-9))
}

# Pairwise PERMANOVA R2, PERMDISP and ANOSIM (vegan)
stopifnot(all.equal(pw_tab$R2_mieco, unname(pw_tab$R2_vegan), tolerance = 1e-9))
stopifnot(all(pd_tab$max_diff_vs_vegan < 1e-6))
stopifnot(all.equal(pd_tab$F_mieco, pd_tab$F_vegan, tolerance = 1e-3))
stopifnot(all.equal(F_centroid, F_centroid_vegan, tolerance = 1e-9))
stopifnot(all.equal(an_tab$R_mieco, an_tab$R_vegan, tolerance = 1e-9))
```
