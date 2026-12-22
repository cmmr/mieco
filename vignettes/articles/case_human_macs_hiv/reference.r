# Reference values for vignettes/articles/case_human_macs_hiv.Rmd
#
# Lin H, Chen Y, Abror-Lacks G, et al. (2024) Sexual behavior is linked to
# changes in gut microbiome and systemic inflammation that lead to HIV-1
# infection in men who have sex with men. Communications Biology 7, 1145.
# doi:10.1038/s42003-024-06816-z
#
# This script repeats the authors' analyses with the packages they used
# (their code/03_mircobiome_diversity.Rmd and code/04_microbiome_abundance.Rmd,
# whose sessionInfo lists ANCOMBC 2.4.0, phyloseq 1.46.0, microbiome 1.24.0,
# mia 1.10.0, CLME 2.0-12, RVAideMemoire 0.9-83-3, vegan 2.6-4) and runs
# vegan and lm() on the exact table mieco rarefies, so that the article can
# compare deterministic statistics digit for digit.
#
# Packages: Bioconductor 3.18 (ANCOMBC 2.4.0, phyloseq, microbiome, mia),
# CLME and RVAideMemoire from CRAN, and gsl 2.1-8 and CVXR 1.0-15 from the
# CRAN archive (the current versions don't install on R 4.3.3), all in
# /opt/rlib-human_macs_hiv; vegan, ape and mieco from /opt/mieco-rlib.
#
# Run from the repository root, in an English locale: the authors' species
# table (microbiome::aggregate_taxa) has its taxa in the locale's collation
# order, which phyloseq::rarefy_even_depth() follows, and in the C locale its
# draw differs from the published one.
#   LC_ALL=en_US.UTF-8 R_LIBS_USER=/opt/mieco-rlib \
#     Rscript vignettes/articles/case_human_macs_hiv/reference.r \
#     > vignettes/articles/case_human_macs_hiv/reference_output.txt 2>&1

.libPaths(c('/opt/rlib-human_macs_hiv', .libPaths()))
suppressPackageStartupMessages({
  library(phyloseq)
  library(microbiome)
  library(mia)
  library(ANCOMBC)
  library(CLME)
  library(RVAideMemoire)
  library(vegan)
  library(ape)
  library(dplyr)
  library(tidyr)
  library(readr)
})   # mieco is called as mieco::rarefy(), not attached (it has its own ancombc2())
options(width = 120)

t_start <- Sys.time()
cat('R', as.character(getRversion()), ' collation:', Sys.getlocale('LC_COLLATE'), '\n')
for (p in c('ANCOMBC', 'phyloseq', 'microbiome', 'mia', 'CLME', 'RVAideMemoire',
            'vegan', 'ape', 'CVXR', 'mieco'))
  cat(sprintf('%-14s %s\n', p, as.character(packageVersion(p))))


# ---- Download (the same pinned files the article reads) ---------------------

repo <- paste0('https://raw.githubusercontent.com/FrederickHuangLin/',
               'Gut-Microbiome-and-Sexual-Behavior/',
               '4c3c6343c9e8cd2850a0e3e175204805590f6210/')
dl <- file.path(tempdir(), 'macs')
dir.create(dl, showWarnings = FALSE)
for (f in c('data/otu-table.tsv', 'data/taxonomy.tsv', 'data/df_v1.csv',
            'data/per-sample-fastq-counts.csv',
            'data/rds/status_ancombc2_species.rds',
            'data/rds/primary_ancombc2_species.rds'))
  download.file(paste0(repo, f), file.path(dl, basename(f)), mode = 'wb', quiet = TRUE)
path <- function (f) file.path(dl, f)


# ---- Sample counts and reads -------------------------------------------------

cat('\n==== Samples and reads ====\n')
meta_raw <- read.csv(path('df_v1.csv'))
reads <- read.csv(path('per-sample-fastq-counts.csv'), check.names = FALSE)
r <- reads[match(meta_raw$sampleid, reads[['Sample ID']]), 'Sequence count']
cat('samples:', nrow(meta_raw), ' reads total:', sum(r), ' median:', median(r),
    ' range:', range(r), '\n')
print(table(meta_raw$group1))
print(table(meta_raw$status))
print(table(meta_raw$abx_use))


# ---- The authors' data preparation (copied from their code) ------------------

otu_table <- read_tsv(path('otu-table.tsv'), show_col_types = FALSE)
otu_id <- otu_table$`#OTU ID`
otu_table <- data.frame(otu_table[, -1], check.names = FALSE, row.names = otu_id)

tax <- read_tsv(path('taxonomy.tsv'), show_col_types = FALSE)
otu_id <- tax$`Feature ID`
tax <- data.frame(tax[, - c(1, 3)], row.names = otu_id)
tax <- suppressWarnings(tax %>%
  separate(col = Taxon,
           into = c('Kingdom', 'Phylum', 'Class', 'Order',
                    'Family', 'Genus', 'Species'),
           sep = ';') %>%
  rowwise() %>%
  dplyr::mutate_all(function(x) strsplit(x, '__')[[1]][2]) %>%
  mutate(Species = ifelse(!is.na(Species) & !is.na(Genus),
                          paste(ifelse(strsplit(Genus, '')[[1]][1] == '[',
                                       strsplit(Genus, '')[[1]][2],
                                       strsplit(Genus, '')[[1]][1]), Species, sep = '.'),
                          NA)) %>%
  ungroup())
tax <- as.matrix(tax)
rownames(tax) <- otu_id
tax[tax == ''] <- NA

meta_data <- suppressMessages(read_csv(path('df_v1.csv'), show_col_types = FALSE))
meta_data$status <- factor(meta_data$status, levels = c('nc', 'sc'))

OTU  <- otu_table(otu_table, taxa_are_rows = TRUE)
META <- sample_data(meta_data)
sample_names(META) <- meta_data$sampleid
TAX  <- tax_table(tax)
otu_data <- phyloseq(OTU, TAX, META)
cat('\nphyloseq object:', ntaxa(otu_data), 'ASVs x', nsamples(otu_data), 'samples\n')


# ---- Alpha diversity (03_mircobiome_diversity.Rmd) ----------------------------

cat('\n==== Species table for diversity (microbiome::aggregate_taxa) ====\n')
species_data <- aggregate_taxa(otu_data, 'Species')
sp <- t(as(otu_table(species_data), 'matrix'))
cat('species:', ncol(sp), ' samples:', nrow(sp), ' total count:', sum(sp), '\n')
cat('NA species pooled as "Unknown":', 'Unknown' %in% colnames(sp),
    ' count:', sum(sp[, 'Unknown']), '\n')
cat('fingerprint sum(colSums^2):', format(sum(colSums(sp)^2), digits = 15), '\n')
th <- quantile(sample_sums(species_data), 0.1)
cat('rarefaction depth (10% quantile):', format(th, digits = 10), '\n')

species_data <- prune_samples(sample_sums(species_data) >= th, species_data)
species_rarefied <- suppressMessages(rarefy_even_depth(
  species_data, rngseed = 1, sample.size = th, replace = FALSE))
cat('samples kept:', nsamples(species_rarefied), ' species left:',
    ntaxa(species_rarefied), '\n')

d_alpha <- suppressMessages(alpha(species_rarefied, index = c('observed', 'diversity_shannon')))
df_alpha <- data.frame(group = meta(species_rarefied)$group1,
                       abx_use = meta(species_rarefied)$abx_use,
                       Observed = d_alpha$observed,
                       Shannon = d_alpha$diversity_shannon)
df_alpha <- df_alpha[df_alpha$group != 'missing', ]
df_alpha$group <- factor(toupper(df_alpha$group), c('G1', 'G2', 'G3', 'G4'))
cat('\n==== Alpha diversity, authors\' pipeline (phyloseq rarefaction, seed 1) ====\n')
cat('n =', nrow(df_alpha), '\n')
for (v in c('Observed', 'Shannon')) {
  fit <- lm(as.formula(paste(v, '~ group + abx_use')), data = df_alpha)
  s <- summary(fit)
  cat('\n', v, ':\n', sep = '')
  print(round(coef(s), 4))
  cat('F =', round(s$fstatistic[1], 3), 'on', s$fstatistic[2], 'and', s$fstatistic[3],
      'df; R2 =', round(s$r.squared, 4), '\n')
}

cat('\n==== CLME trend tests (seed 123) ====\n')
df_alpha$group <- factor(df_alpha$group, levels = c('G1', 'G2', 'G3', 'G4'), ordered = TRUE)
for (dec in c(FALSE, TRUE)) for (v in c('Observed', 'Shannon')) {
  cons <- list(order = 'simple', decreasing = dec, node = 1)
  f <- clme(as.formula(paste(v, '~ group + abx_use')), data = df_alpha,
            constraints = cons, seed = 123)
  cat(sprintf('%-10s %-8s trend p = %.3f\n', if (dec) 'decreasing' else 'increasing',
              v, summary(f)$p.value))
}

cat('\n==== Beta diversity, authors\' pipeline ====\n')
species_rarefied <- subset_samples(species_rarefied, group1 != 'missing')
dis <- phyloseq::distance(species_rarefied, method = 'bray')
mds <- ordinate(species_rarefied, 'MDS', distance = dis)
cat('Axis.1, Axis.2, Axis.3 (% of variance):',
    round(100 * mds$values$Relative_eig[1:3], 2), '\n')
groups <- meta(species_rarefied)$group1
set.seed(123)
stat_test <- pairwise.perm.manova(resp = dis, fact = groups, nperm = 999, p.method = 'none')
print(stat_test$p.value)
cat('BH q, G1 vs G2, G3, G4:',
    round(p.adjust(stat_test$p.value[, 'g1'], method = 'BH'), 3), '\n')


# ---- Same table as mieco: vegan and lm() on mieco::rarefy()'s draw -------------
#
# The article builds the species table with mieco::count_rollup(), whose
# columns are in alphabetical order (ignoring case), and rarefies it with
# mieco::rarefy(seed = 1). Here the table from microbiome::aggregate_taxa()
# is put in the same order, rarefied the same way, and given to vegan.

cat('\n==== Same rarefied table as the article (mieco::rarefy, seed 1) ====\n')
sp <- sp[meta_raw$sampleid, order(tolower(colnames(sp)), colnames(sp), method = 'radix')]
rar <- mieco::rarefy(sp, depth = floor(th), seed = 1)
rar <- as.matrix(unclass(rar))[, , drop = FALSE]
attributes(rar) <- attributes(rar)[c('dim', 'dimnames')]
cat('rarefied:', nrow(rar), 'samples\n')
g <- meta_raw$group1[match(rownames(rar), meta_raw$sampleid)]
abx <- meta_raw$abx_use[match(rownames(rar), meta_raw$sampleid)]
keep <- g != 'missing'
rar <- rar[keep, ]; g <- factor(toupper(g[keep])); abx <- abx[keep]
obs <- specnumber(rar)
sha <- diversity(rar, 'shannon')
cat('n =', nrow(rar), '\n')
cat('Observed (first 6):', obs[1:6], '\n')
cat('Shannon  (first 6):', sprintf('%.12f', sha[1:6]), '\n')
cat('sum Observed:', sum(obs), ' sum Shannon:', sprintf('%.12f', sum(sha)), '\n')
for (v in c('Observed', 'Shannon')) {
  y <- if (v == 'Observed') obs else sha
  s <- summary(lm(y ~ g + abx))
  cat('\n', v, ': estimate, std. error, p (lm)\n', sep = '')
  print(signif(coef(s)[, c(1, 2, 4)], 10))
}
# CLME, decreasing trend: at its default settings, and run until nothing
# changes (its rule never met).
for (v in c('Observed', 'Shannon')) for (eps in c(1e-4, -1e10)) {
  d <- data.frame(y = if (v == 'Observed') obs else sha, g = factor(g, ordered = TRUE), abx = abx)
  f <- clme(y ~ g + abx, data = d, em.eps = eps, em.iter = if (eps > 0) 500 else 2000,
            constraints = list(order = 'simple', decreasing = TRUE, node = 1))
  cat(v, 'CLME decreasing,', if (eps > 0) 'default' else 'converged', ': theta', format(f$theta, digits = 12),
      ' statistic', format(f$ts.glb, digits = 12), '\n')
}
bc <- vegdist(rar, 'bray')
pc <- ape::pcoa(bc)
cat('\nape::pcoa relative eigenvalues (%):', sprintf('%.10f', 100 * pc$values$Relative_eig[1:3]), '\n')
set.seed(123)
a <- adonis2(bc ~ g, permutations = 999)
cat('adonis2, all four groups: F =', sprintf('%.10f', a$F[1]), ' R2 =',
    sprintf('%.10f', a$R2[1]), ' p =', a[['Pr(>F)']][1], '\n')
for (lv in c('G2', 'G3', 'G4')) {
  k <- g %in% c('G1', lv)
  set.seed(123)
  a <- adonis2(as.dist(as.matrix(bc)[k, k]) ~ droplevels(g[k]), permutations = 999)
  cat(sprintf('adonis2 G1 vs %s: F = %.10f  R2 = %.10f  p = %.3f\n', lv,
              a$F[1], a$R2[1], a[['Pr(>F)']][1]))
}


# ---- ANCOM-BC2 (04_microbiome_abundance.Rmd) ----------------------------------

otu_data <- subset_samples(otu_data, group1 != 'missing')
tse <- mia::makeTreeSummarizedExperimentFromPhyloseq(otu_data)

# The trend test's null distribution takes 2 x B x (number of taxa)
# CVXR solves of about 0.2 s each: with the authors' B = 1000 that is about
# ten hours on one core for each fit. So the authors' call is rerun here
# without the multi-group tests (its estimates are compared with their saved
# result, which holds their trend test), and the trend test is run once, on
# the table aggregated first, with B = 100 on 4 cores. The test statistic W
# doesn't depend on B.
trend_control <- list(
  contrast = list(matrix(c(1, 0, 0, -1, 1, 0, 0, -1, 1), nrow = 3, byrow = TRUE),
                  matrix(c(-1, 0, 0, 1, -1, 0, 0, 1, -1), nrow = 3, byrow = TRUE)),
  node = list(3, 3), solver = 'ECOS', B = 100)
Sys.setenv(R_LIBS = paste(.libPaths(), collapse = ':'))   # for the worker processes

run_status <- function (data, tax_level) {
  set.seed(123)
  suppressWarnings(suppressMessages(ANCOMBC::ancombc2(
    data = data, assay_name = 'counts', tax_level = tax_level,
    fix_formula = 'status + abx_use', rand_formula = NULL,
    p_adj_method = 'BY', prv_cut = 0.10, lib_cut = 1000, s0_perc = 0.05,
    group = 'status', struc_zero = TRUE, neg_lb = TRUE,
    alpha = 0.05, n_cl = 1, verbose = FALSE,
    global = FALSE, pairwise = FALSE, dunnet = FALSE, trend = FALSE,
    iter_control = list(tol = 1e-2, max_iter = 20, verbose = FALSE),
    em_control = list(tol = 1e-5, max_iter = 100))))
}
run_primary <- function (data, tax_level, trend) {
  set.seed(123)
  suppressWarnings(suppressMessages(ANCOMBC::ancombc2(
    data = data, assay_name = 'counts', tax_level = tax_level,
    fix_formula = 'group1 + abx_use', rand_formula = NULL,
    p_adj_method = 'BY', prv_cut = 0.10, lib_cut = 1000, s0_perc = 0.05,
    group = 'group1', struc_zero = TRUE, neg_lb = TRUE,
    alpha = 0.05, n_cl = if (trend) 4 else 1, verbose = FALSE,
    global = FALSE, pairwise = FALSE, dunnet = FALSE, trend = trend,
    iter_control = list(tol = 1e-2, max_iter = 20, verbose = FALSE),
    em_control = list(tol = 1e-5, max_iter = 100),
    lme_control = lme4::lmerControl(),
    mdfdr_control = list(fwer_ctrl_method = 'holm', B = 100),
    trend_control = trend_control)))
}
cmp <- function (a, b, cols) {
  b <- b[match(a$taxon, b$taxon), ]
  vapply(cols, function (k) max(abs(a[[k]] - b[[k]]), na.rm = TRUE), 0)
}
show_bias <- function (o) print(data.frame(
  delta_em = o$delta_em, delta_wls = o$delta_wls,
  row.names = sub('^lfc_', '', grep('^lfc_', names(o$res), value = TRUE))), digits = 10)

saved_status  <- readRDS(path('status_ancombc2_species.rds'))
saved_primary <- readRDS(path('primary_ancombc2_species.rds'))

cat('\n==== ANCOM-BC2, HIV status, the authors\' call (tax_level = "Species") ====\n')
t0 <- Sys.time()
st <- run_status(tse, 'Species')
cat('time:', format(Sys.time() - t0), '\n')
cat('taxa:', nrow(st$res), ' samples:', ncol(st$feature_table), '\n')
cat('structural zeros:', if (is.null(st$zero_ind)) 0 else
      sum(!apply(st$zero_ind[, -1], 1, function (x) all(!x))), '\n')
show_bias(st)
cat('largest difference from the authors\' saved result (status_ancombc2_species.rds):\n')
print(cmp(st$res, saved_status$res, c('lfc_statussc', 'se_statussc', 'p_statussc')))

cat('\n==== ANCOM-BC2, HIV status, on the table aggregated first (tax_level = NULL) ====\n')
# The species table as ANCOMBC builds it (mia::agglomerateByRank by full
# lineage), passed in already aggregated: the sampling fractions are then
# estimated from the species, as mieco::ancombc2() does, and not from the ASVs.
tse_sp <- ANCOMBC:::.merge_features(tse, 'Species')
cat('aggregated table:', nrow(tse_sp), 'taxa\n')
t0 <- Sys.time()
st2 <- run_status(tse_sp, NULL)
cat('time:', format(Sys.time() - t0), '\n')
cat('taxa:', nrow(st2$res), ' samples:', ncol(st2$feature_table), '\n')
show_bias(st2)
cat('\nAll taxa, HIV status coefficient (tax_level = NULL run):\n')
res2 <- st2$res
res2 <- res2[order(res2$taxon, method = 'radix'), ]
print(data.frame(taxon = res2$taxon,
                 lfc = sprintf('%.6f', res2$lfc_statussc),
                 se = sprintf('%.6f', res2$se_statussc),
                 p = sprintf('%.6g', res2$p_statussc),
                 q = sprintf('%.6g', res2$q_statussc),
                 passed_ss = res2$passed_ss_statussc), row.names = FALSE)

cat('\nAll taxa, HIV status coefficient (authors\' saved result):\n')
res1 <- saved_status$res
res1 <- res1[order(res1$taxon, method = 'radix'), ]
print(data.frame(taxon = res1$taxon,
                 lfc = sprintf('%.6f', res1$lfc_statussc),
                 se = sprintf('%.6f', res1$se_statussc),
                 p = sprintf('%.6g', res1$p_statussc),
                 q = sprintf('%.6g', res1$q_statussc),
                 passed_ss = res1$passed_ss_statussc), row.names = FALSE)
cat('samp_frac (authors\' saved result), first 6:\n')
print(head(saved_status$samp_frac), digits = 10)

cat('\n==== ANCOM-BC2, sexual exposure groups, the authors\' call, without the trend test ====\n')
t0 <- Sys.time()
pr <- run_primary(tse, 'Species', trend = FALSE)
cat('time:', format(Sys.time() - t0), '\n')
cat('taxa:', nrow(pr$res), ' samples:', ncol(pr$feature_table), '\n')
show_bias(pr)
sz <- pr$zero_ind$taxon[apply(pr$zero_ind[, -1], 1, any)]
cat('taxa with a structural zero (left out of the fit):', length(sz), '\n')
cat('taxa that pass prv_cut but have a structural zero:\n')
print(setdiff(saved_status$res$taxon, pr$res$taxon))
cat('largest difference from the authors\' saved result (primary_ancombc2_species.rds):\n')
print(cmp(pr$res, saved_primary$res, c('lfc_group1g2', 'lfc_group1g3', 'lfc_group1g4',
                                       'se_group1g2', 'se_group1g3', 'se_group1g4')))

trend_table <- function (o, all = FALSE) {
  t <- o$res_trend
  if (!all) t <- t[grepl('^(Species|Genus):', t$taxon) & t$p_val < 0.05, ]
  t <- t[order(t$taxon, method = 'radix'), ]
  data.frame(taxon = t$taxon,
             lfc_g2 = sprintf('%.6f', t$lfc_group1g2),
             lfc_g3 = sprintf('%.6f', t$lfc_group1g3),
             lfc_g4 = sprintf('%.6f', t$lfc_group1g4),
             W = sprintf('%.6f', t$W), p = sprintf('%.3f', t$p_val),
             q = sprintf('%.4g', t$q_val))
}
cat('\nTrend test, genus- and species-level taxa with p < 0.05 (authors\' saved result, B = 1000):\n')
print(trend_table(saved_primary), row.names = FALSE)

cat('\n==== ANCOM-BC2 trend test on the table aggregated first (tax_level = NULL, B = 100) ====\n')
t0 <- Sys.time()
pr2 <- run_primary(tse_sp, NULL, trend = TRUE)
cat('time:', format(Sys.time() - t0), '\n')
cat('taxa:', nrow(pr2$res), ' samples:', ncol(pr2$feature_table), '\n')
show_bias(pr2)
cat('\nAll taxa:\n')
print(trend_table(pr2, all = TRUE), row.names = FALSE)

cat('\ntotal time:', format(Sys.time() - t_start), '\n')
