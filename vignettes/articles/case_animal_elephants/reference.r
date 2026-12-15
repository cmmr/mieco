# Reference results for vignettes/articles/case_animal_elephants.Rmd
#
# Keady MM, Prado N, Lim HC, Brown J, Paris S, Muletz-Wolz CR (2021).
# Clinical health issues, reproductive hormones, and metabolic hormones
# associated with gut microbiome structure in African and Asian elephants.
# Animal Microbiome 3:85. doi:10.1186/s42523-021-00146-9 (CC BY 4.0)
#
# Data: figshare collection doi:10.6084/m9.figshare.c.5433837.v3 (CC BY 4.0).
#
# This script reruns the paper's analyses with the packages the authors used
# (phyloseq, vegan, picante, geodist), following their R Markdown file
# (IMLS_Full Model_Submit_Updated_FINAL.Rmd, in the same collection), and
# prints the numbers that the article compares mieco with. Run it with
#
#   R_LIBS_USER=/opt/mieco-rlib Rscript reference.r > reference_output.txt
#
# with phyloseq, geodist and their dependencies installed in a separate
# library, put first on .libPaths() below.

.libPaths(c('/opt/rlib-animal_elephants', .libPaths()))

suppressPackageStartupMessages({
  library(phyloseq)
  library(vegan)
  library(picante)
  library(ape)
  library(geodist)
  library(permute)
})

cat('R', as.character(getRversion()), '\n')
for (p in c('phyloseq', 'vegan', 'picante', 'ape', 'geodist', 'permute'))
  cat(p, as.character(packageVersion(p)), '\n')


#----------------------------------------------------------------------------
# Download
#----------------------------------------------------------------------------
fs <- 'https://ndownloader.figshare.com/files/'
fetch <- function (id) {
  f <- tempfile()
  download.file(paste0(fs, id), f, mode = 'wb', quiet = TRUE)
  f
}
f_counts <- fetch(28081704)  # Ele_featuretable_Jan2020.csv
f_taxa   <- fetch(28081734)  # Ele_taxonomy_Jan2020.csv
f_tree   <- fetch(28081770)  # tree.nwk
f_meta   <- fetch(28119000)  # meta_final.csv

feature_tab <- read.csv(f_counts, header = TRUE, row.names = 1, check.names = FALSE)
taxonomy    <- as.matrix(read.csv(f_taxa, row.names = 1))
meta_data   <- read.csv(f_meta, header = TRUE, row.names = 1, encoding = 'UTF-8')
# The total T4 column's name holds a micro sign, which read.csv() mangles
# differently in different locales; give it a plain name.
names(meta_data)[grep('^tot\\.T4', names(meta_data))] <- 'tot.T4.ug.dl'
tree <- read.tree(f_tree)

cat('\n== Files\n')
cat('feature table: ', dim(feature_tab), '(ASVs x samples)\n')
cat('tree: ', Ntip(tree), 'tips; rooted =', is.rooted(tree), '\n')
cat('metadata rows: ', nrow(meta_data), '; of type Sample:', sum(meta_data$Type == 'Sample'), '\n')

# As in the authors' code. multi2di() resolves polytomies with zero-length
# branches, which changes no phylogenetic diversity or UniFrac value.
set.seed(1)
tree <- multi2di(tree)
ps <- merge_phyloseq(
  otu_table(as.matrix(feature_tab), taxa_are_rows = TRUE),
  tax_table(taxonomy), sample_data(meta_data), tree )
ps <- subset_taxa(ps, Kingdom == 'Bacteria')
ps <- subset_taxa(ps, Phylum != 'Cyanobacteria/Chloroplast')  # also drops NA phyla
ps@sam_data$BCS <- as.factor(ps@sam_data$BCS)
df.ps <- as(sample_data(ps), 'data.frame')

cat('\n== Data overview (paper: 117 samples, 69 African, 48 Asian, 6781 ASVs,\n')
cat('   2,875,591 reads, 13,966-67,234 per sample)\n')
cat('ASVs:', ntaxa(ps), ' samples:', nsamples(ps), '\n')
print(table(df.ps$Species))
cat('reads:', sum(sample_sums(ps)), ' range:', range(sample_sums(ps)),
    ' mean:', mean(sample_sums(ps)), '\n')
cat('zoos (ZooNo):', length(unique(df.ps$ZooNo)), '\n')


#----------------------------------------------------------------------------
# Subsets, as in the authors' code
#----------------------------------------------------------------------------
nz <- function (p) filter_taxa(p, function(x) sum(x) != 0, TRUE)
Afr      <- nz(subset_samples(ps, Species == 'African'))
Asian    <- nz(subset_samples(ps, Species == 'Asian'))
AfrBlock <- nz(subset_samples(Afr, Block == 'Y'))
AsianBlock <- nz(subset_samples(Asian, Block == 'Y'))
psMix    <- nz(subset_samples(ps, MixedZoo %in% c('MIXED_Z1', 'MIXED_Z2', 'MIXED_Z3', 'MIXED_Z4')))
cat('\n== Subsets (ASVs, samples)\n')
for (nm in c('Afr', 'Asian', 'AfrBlock', 'AsianBlock', 'psMix'))
  cat(sprintf('%-10s %5d %4d\n', nm, ntaxa(get(nm)), nsamples(get(nm))))


#----------------------------------------------------------------------------
# Core microbiome (paper: 7 African, 32 Asian, 3 shared)
#----------------------------------------------------------------------------
Afr.core <- filter_taxa(Afr,   function(x) sum(x > 1) > (0.8 * length(x)), TRUE)
Asi.core <- filter_taxa(Asian, function(x) sum(x > 1) > (0.8 * length(x)), TRUE)
cat('\n== Core ASVs (count > 1 in more than 80% of samples)\n')
cat('African:', ntaxa(Afr.core), ' Asian:', ntaxa(Asi.core),
    ' shared:', paste(intersect(taxa_names(Afr.core), taxa_names(Asi.core)), collapse = ' '), '\n')


#----------------------------------------------------------------------------
# Alpha diversity
#----------------------------------------------------------------------------
cat('\n== Alpha diversity\n')
# The paper's ANOVAs use the SR and PD columns of meta_final.csv.
sr_tab <- colSums(feature_tab[, rownames(df.ps)] > 0)
cat('SR column == observed ASVs of the unfiltered 6927-ASV table:',
    isTRUE(all.equal(unname(sr_tab), df.ps$SR)), '\n')
pd_ps   <- pd(t(as(otu_table(ps), 'matrix')), phy_tree(ps), include.root = TRUE)$PD
pd_full <- pd(t(as(otu_table(ps), 'matrix')), read.tree(f_tree), include.root = TRUE)$PD
cat('picante::pd(), pruned 6781-tip tree, first 5:', format(pd_ps[1:5], digits = 10), '\n')
cat('picante::pd(), full 6927-tip tree,  first 5:', format(pd_full[1:5], digits = 10), '\n')
cat('PD column,                          first 5:', format(df.ps$PD[1:5], digits = 10), '\n')
cat('pd(pruned) equals PD column:', isTRUE(all.equal(pd_ps, df.ps$PD)),
    '; pd(full) equals PD column:', isTRUE(all.equal(pd_full, df.ps$PD)), '\n')
cat('sample names, first 5:', rownames(df.ps)[1:5], '\n')
cat('mean picante PD (pruned tree):', format(mean(pd_ps), digits = 10), '\n')
cat('mean picante PD (full tree):  ', format(mean(pd_full), digits = 10), '\n')

df.ps$SRsqr <- df.ps$SR^0.5
cat('\naov(sqrt(SR) ~ Species + ZooNo), metadata SR (paper: F1,66 = 48.49; F49,66 = 2.58)\n')
print(summary(aov(SRsqr ~ Species + ZooNo, data = df.ps)), digits = 6)
cat('\naov(PD ~ Species + ZooNo), metadata PD (paper: F1,66 = 35.51; F49,66 = 2.81)\n')
print(summary(aov(PD ~ Species + ZooNo, data = df.ps)), digits = 6)
df.ps$PD_ps <- pd_ps
cat('\naov(PD ~ Species + ZooNo), picante PD on the pruned tree\n')
print(summary(aov(PD_ps ~ Species + ZooNo, data = df.ps)), digits = 6)


#----------------------------------------------------------------------------
# Beta diversity: species and zoo
#----------------------------------------------------------------------------
psProp     <- transform_sample_counts(ps, function(otu) otu / sum(otu))
brayProp   <- phyloseq::distance(psProp, 'bray')
jaccProp   <- phyloseq::distance(ps, 'jaccard', binary = TRUE)
unifracProp <- phyloseq::distance(ps, 'unifrac')

cat('\n== Distances, first 3 values\n')
cat('Bray-Curtis (proportions):', format(as.vector(brayProp)[1:3], digits = 12), '\n')
cat('Jaccard (binary):         ', format(as.vector(jaccProp)[1:3], digits = 12), '\n')
cat('unweighted UniFrac:       ', format(as.vector(unifracProp)[1:3], digits = 12), '\n')
cat('phyloseq prunes the tree to the filtered table: tips =', Ntip(phy_tree(ps)),
    '; binary =', is.binary(phy_tree(ps)), '\n')

# The same phyloseq object, but with the tree as published (with polytomies),
# i.e. without the authors' multi2di() step. phyloseq::UniFrac() warns
# ("data length ... is not a sub-multiple or multiple of the number of rows")
# and returns different values on a tree that is not binary.
ps_poly <- merge_phyloseq(
  otu_table(as.matrix(feature_tab), taxa_are_rows = TRUE),
  tax_table(taxonomy), sample_data(meta_data), read.tree(f_tree) )
ps_poly <- subset_taxa(ps_poly, Kingdom == 'Bacteria')
ps_poly <- subset_taxa(ps_poly, Phylum != 'Cyanobacteria/Chloroplast')
unifracPoly <- suppressWarnings(phyloseq::distance(ps_poly, 'unifrac'))
cat('unweighted UniFrac, tree with polytomies (no multi2di):', format(as.vector(unifracPoly)[1:3], digits = 12), '\n')
cat('max |difference| between the two UniFrac matrices:', max(abs(unifracPoly - unifracProp)), '\n')

cat('\n== PERMANOVA ~ Species + ZooNo (sequential; paper:\n')
cat('   Bray F 27.36 R2 10.21%, zoo F 3.56 R2 65.15%; Jaccard 16.16 7.77%, 2.57 60.50%;\n')
cat('   UniFrac 21.42 9.52%, 2.81 61.15%)\n')
for (nm in c('brayProp', 'jaccProp', 'unifracProp', 'unifracPoly')) {
  set.seed(311)
  cat('\n--', nm, '\n')
  print(adonis2(get(nm) ~ Species + ZooNo, data = df.ps, by = 'terms'), digits = 7)
}

cat('\n== PERMDISP by species, betadisper(type = "median") + anova()\n')
cat('   (paper: Bray F1,115 = 70.99; Jaccard 80.89; UniFrac 60.29)\n')
for (nm in c('brayProp', 'jaccProp', 'unifracProp', 'unifracPoly')) {
  bd <- betadisper(get(nm), df.ps$Species)
  a  <- anova(bd)
  cat(sprintf('%-12s F = %.6f  df = %d, %d  p = %.3g  group dispersions: %s\n', nm,
      a$`F value`[1], a$Df[1], a$Df[2], a$`Pr(>F)`[1],
      paste(names(bd$group.distances), format(bd$group.distances, digits = 8), collapse = ', ')))
}

# betadisper() finds each spatial median with optim(BFGS), which stops
# early. The same construction (PCoA, medians on the real and on the
# imaginary axes separately, as vegan's spatialMed() does), with each
# median found by Weiszfeld's iteration run to convergence:
betadisper_exact <- function (d, g) {
  n <- attr(d, 'Size'); A <- as.matrix(d)^2; J <- diag(n) - 1/n
  e <- eigen(-0.5 * J %*% A %*% J, symmetric = TRUE)
  keep <- abs(e$values) > max(abs(e$values)) * 1e-10
  vec <- e$vectors[, keep] %*% diag(sqrt(abs(e$values[keep])))
  pos <- e$values[keep] > 0
  weisz <- function (X) {
    if (!ncol(X)) return (numeric(0))
    m <- colMeans(X)
    for (it in 1:100000) {
      d <- pmax(sqrt(rowSums(sweep(X, 2, m)^2)), 1e-300)
      m2 <- colSums(X / d) / sum(1 / d)
      if (max(abs(m2 - m)) < 1e-15) break
      m <- m2 }
    m2 }
  ss <- function (X, m) if (ncol(X)) rowSums(sweep(X, 2, m)^2) else 0
  z <- numeric(n)
  for (lv in unique(g)) {
    i <- g == lv
    P <- vec[i, pos, drop = FALSE]; N <- vec[i, !pos, drop = FALSE]
    z[i] <- sqrt(pmax(ss(P, weisz(P)) - ss(N, weisz(N)), 0)) }
  list(F = anova(lm(z ~ factor(g)))$`F value`[1], distances = z)
}
cat('\n   The same, with exact spatial medians (Weiszfeld iteration to convergence):\n')
for (nm in c('brayProp', 'jaccProp', 'unifracProp')) {
  ex <- betadisper_exact(get(nm), df.ps$Species)
  bd <- betadisper(get(nm), df.ps$Species)
  cat(sprintf('%-12s F = %.8f  (max relative difference of betadisper distances from exact: %.2g)\n',
      nm, ex$F, max(abs(bd$distances - ex$distances) / ex$distances)))
}

cat('\n== PCoA of Bray-Curtis, eigenvalues of the first 2 axes (ape::pcoa via phyloseq::ordinate)\n')
ord <- ordinate(psProp, method = 'PCoA', brayProp)
print(ord$values$Eigenvalues[1:2], digits = 10)
print(ord$values$Relative_eig[1:2], digits = 10)


#----------------------------------------------------------------------------
# Mantel: zoo distance vs microbiome distance (African elephants)
#----------------------------------------------------------------------------
mantel_zoos <- function (p, label, p_poly) {
  pz <- merge_samples(p, 'ZooNo')   # sums counts per zoo; averages numeric metadata
  dz <- as(sample_data(pz), 'data.frame')
  bray <- phyloseq::distance(transform_sample_counts(pz, function(otu) otu / sum(otu)), 'bray')
  jac  <- phyloseq::distance(pz, 'jaccard', binary = TRUE)
  unif <- phyloseq::distance(pz, 'unifrac')
  unif_poly <- suppressWarnings(phyloseq::distance(merge_samples(p_poly, 'ZooNo'), 'unifrac'))
  latlon <- dz[c('Latitude', 'Longitude')]
  geo  <- as.dist(geodist(latlon, measure = 'geodesic') / 1609.34)   # miles
  hav  <- as.dist(geodist(latlon, measure = 'haversine') / 1609.34)
  cat('\n--', label, ':', nsamples(pz), 'zoos,', ntaxa(pz), 'ASVs\n')
  cat('first zoo names:', head(sample_names(pz)), '\n')
  for (nm in c('bray', 'jac', 'unif', 'unif_poly')) {
    for (g in c('geo', 'hav')) {
      set.seed(311)
      mt <- mantel(get(g), get(nm), method = 'spearman', permutations = 10000)
      cat(sprintf('%-5s vs %s (Spearman): r = %.10f  p = %.5f\n', nm, g, mt$statistic, mt$signif))
    }
  }
  invisible(list(geo = geo, hav = hav))
}
cat('\n== Mantel, zoo-merged samples, 10000 permutations\n')
cat('   (paper, African: UniFrac r = 0.218, p = 0.0157; Asian: UniFrac p = 0.65)\n')
Afr_poly   <- nz(subset_samples(ps_poly, Species == 'African'))
Asian_poly <- nz(subset_samples(ps_poly, Species == 'Asian'))
af_geo <- mantel_zoos(Afr, 'African', Afr_poly)
as_geo <- mantel_zoos(Asian, 'Asian', Asian_poly)
cat('max |geodesic - haversine| / geodesic (African zoos):',
    format(max(abs(af_geo$geo - af_geo$hav) / pmax(af_geo$geo, 1e-12)), digits = 4), '\n')


#----------------------------------------------------------------------------
# Co-housed zoos
#----------------------------------------------------------------------------
cat('\n== Co-housed zoos (paper: 15 elephants, 6 African and 9 Asian;\n')
cat('   interaction Bray F4,5 = 1.55 R2 23.7%; Jaccard 1.35 25.4%; UniFrac 1.56 26%)\n')
df.Mix <- as(sample_data(psMix), 'data.frame')
print(table(df.Mix$MixedZoo, df.Mix$Species))
mixBray <- phyloseq::distance(transform_sample_counts(psMix, function(otu) otu / sum(otu)), 'bray')
mixJacc <- phyloseq::distance(psMix, 'jaccard', binary = TRUE)
mixUnif <- phyloseq::distance(psMix, 'unifrac')
for (nm in c('mixBray', 'mixJacc', 'mixUnif')) {
  set.seed(311)
  cat('\n--', nm, '\n')
  print(adonis2(get(nm) ~ Species * ZooNo, data = df.Mix, by = 'terms'), digits = 7)
}


#----------------------------------------------------------------------------
# Tables 3 and 4: health and hormones, permutations within zoos
#----------------------------------------------------------------------------
df.AfrBlock <- as(sample_data(AfrBlock), 'data.frame')
df.AsBlock  <- as(sample_data(AsianBlock), 'data.frame')
df.AsBlock$BCS_new <- ifelse(df.AsBlock$BCS == 1, 'LESS THAN 3',
                      ifelse(df.AsBlock$BCS == 2, 'LESS THAN 3',
                      ifelse(df.AsBlock$BCS == 3, '3',
                      ifelse(df.AsBlock$BCS == 4, '4', '5'))))
df.AsBlock$NSAID_Anti <- ifelse(df.AsBlock$AntibioSampPd == 'Y', 'Y',
                         ifelse(df.AsBlock$NSAIDSampPd == 'Y', 'Y', 'N'))

af_terms <- ' ~ P4.ng.ml + PRL.ng.ml + LH.ng.ml + FSH.ng.ml + Fecal.Cort.day.ng.g + tot.T4.ug.dl + tot.t3.ng.dl + free.t4.ng.dl + TSH.ng.ml + BCS + GI_6wks + LameStiff_6wks + Age.July.2012'
as_terms <- ' ~ P4.ng.ml + PRL.ng.ml + LH.ng.ml + FSH.ng.ml + Fecal.Cort.day.ng.g + tot.T4.ug.dl + tot.t3.ng.dl + free.t4.ng.dl + TSH.ng.ml + BCS_new + GI_6wks + LameStiff_6wks + Age.July.2012 + NSAID_Anti'

brayAfProp <- phyloseq::distance(transform_sample_counts(AfrBlock, function(otu) otu / sum(otu)), 'bray')
jaccAF     <- phyloseq::distance(AfrBlock, 'jaccard')   # binary = FALSE, as in the authors' code
unifracAF  <- phyloseq::distance(AfrBlock, 'unifrac')
brayAsProp <- phyloseq::distance(transform_sample_counts(AsianBlock, function(otu) otu / sum(otu)), 'bray')
jaccAs     <- phyloseq::distance(AsianBlock, 'jaccard')
unifracAs  <- phyloseq::distance(AsianBlock, 'unifrac')

cat('\n== Jaccard in Tables 3 and 4 is vegdist(binary = FALSE) on raw counts:\n')
cat('jaccAF equals 2B/(1+B), B = Bray-Curtis of raw counts:',
    isTRUE(all.equal(as.vector(jaccAF), {b <- as.vector(vegdist(t(as(otu_table(AfrBlock), 'matrix')))); 2*b/(1+b)})), '\n')

cat('\n== Table 3, African elephants in zoos with >= 2 elephants (n =', nrow(df.AfrBlock), ')\n')
perm <- how(nperm = 1000)
setBlocks(perm) <- with(df.AfrBlock, ZooNo)
for (nm in c('brayAfProp', 'jaccAF', 'unifracAF')) {
  set.seed(311)
  cat('\n--', nm, '\n')
  print(adonis2(as.formula(paste(nm, af_terms)), data = df.AfrBlock,
                permutations = perm, by = 'terms'), digits = 7)
}

cat('\n== Table 4, Asian elephants in zoos with >= 2 elephants (n =', nrow(df.AsBlock), ')\n')
perm <- how(nperm = 1000)
setBlocks(perm) <- with(df.AsBlock, ZooNo)
for (nm in c('brayAsProp', 'jaccAs', 'unifracAs')) {
  set.seed(311)
  cat('\n--', nm, '\n')
  print(adonis2(as.formula(paste(nm, as_terms)), data = df.AsBlock,
                permutations = perm, by = 'terms'), digits = 7)
}

cat('\n== envfit of total T3 and free T4 on an unconstrained capscale() of Bray-Curtis, Asian (Fig. 4D)\n')
ord.as <- capscale(brayAsProp ~ 1, df.AsBlock)
set.seed(311)
print(envfit(ord.as ~ tot.t3.ng.dl + free.t4.ng.dl, df.AsBlock, permutations = 999))
