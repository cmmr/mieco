# Reference results for the TITAN section of
# vignettes/articles/case_animal_elephants.Rmd: the paper's threshold
# indicator taxa analysis of the African elephants' ASVs along prolactin
# (Fig. 5), rerun with TITAN2 2.4.4 as the authors ran it (their R
# Markdown file, IMLS_Full Model_Submit_Updated_FINAL.Rmd, chunks "subset"
# and "Titan African block"). Run it with
#
#   Rscript reference_titan.r > reference_titan_output.txt
#
# with phyloseq in /opt/rlib-animal_elephants and TITAN2 in
# /opt/rlib-titan. The authors set no seed; this run sets one. TITAN2 takes
# about half an hour here.

.libPaths(c('/opt/rlib-titan', '/opt/rlib-animal_elephants', .libPaths()))

suppressPackageStartupMessages({
  library(phyloseq)
  library(TITAN2)
})

cat('R', as.character(getRversion()), '\n')
for (p in c('phyloseq', 'TITAN2'))
  cat(p, as.character(packageVersion(p)), '\n')

fs <- 'https://ndownloader.figshare.com/files/'
fetch <- function (id) {
  f <- tempfile()
  download.file(paste0(fs, id), f, mode = 'wb', quiet = TRUE)
  f
}
feature_tab <- read.csv(fetch(28081704), header = TRUE, row.names = 1, check.names = FALSE)
taxonomy    <- as.matrix(read.csv(fetch(28081734), row.names = 1))
meta_data   <- read.csv(fetch(28119000), header = TRUE, row.names = 1, encoding = 'UTF-8')
names(meta_data)[grep('^tot\\.T4', names(meta_data))] <- 'tot.T4.ug.dl'

ps <- phyloseq(otu_table(as.matrix(feature_tab), taxa_are_rows = TRUE),
               tax_table(taxonomy), sample_data(meta_data))
ps <- subset_taxa(ps, Kingdom == 'Bacteria')
ps <- subset_taxa(ps, Phylum != 'Cyanobacteria/Chloroplast')

# The authors' subsets: African elephants, then zoos with at least two.
Afr      <- prune_taxa(taxa_sums(subset_samples(ps, Species == 'African')) != 0,
                       subset_samples(ps, Species == 'African'))
AfrBlock <- subset_samples(Afr, Block == 'Y')
AfrBlock <- prune_taxa(taxa_sums(AfrBlock) != 0, AfrBlock)
df.AfrBlock <- as(sample_data(AfrBlock), 'data.frame')

# Their TITAN input: proportions, ASVs whose proportions sum to more than
# 0.05 and that are in at least 5 samples (paper: 257 ASVs, 61 elephants).
AfBlockProp <- transform_sample_counts(AfrBlock, function (otu) otu / sum(otu))
AfBlockProp <- filter_taxa(AfBlockProp, function (x) sum(x) > 0.05, TRUE)
AfBlockProp <- filter_taxa(AfBlockProp, function (x) sum(x > 0) >= 5, prune = TRUE)
Afr.Block.abund <- as.data.frame(t(as(otu_table(AfBlockProp), 'matrix')))
Afr.PRL <- df.AfrBlock[c('PRL.ng.ml')]

cat('\n== TITAN input: samples x ASVs\n')
cat(dim(Afr.Block.abund), '\n')
cat('prolactin: range', range(Afr.PRL[[1]]), '; distinct values', length(unique(Afr.PRL[[1]])), '\n')
cat('ASVs:', paste(colnames(Afr.Block.abund)[1:10], collapse = ' '), '...\n')

cat('\n== titan() with its defaults (minSplt 5, numPerm 250, nBoot 500)\n')
set.seed(311)
# (titan() prints its progress to the console whatever `messaging` says.)
tm <- system.time(invisible(utils::capture.output(
  r <- suppressWarnings(titan(Afr.PRL, Afr.Block.abund, ncpus = 1, messaging = FALSE)) )))
cat('elapsed:', round(tm[[3]]), 's\n')

cat('\n== sumz.cp (the paper: z+ community change point 17.7 ng/ml)\n')
print(r$sumz.cp)
sp <- r$sppmax
cat('\n== pure and reliable taxa: z-', sum(sp[, 'filter'] == 1), ' z+', sum(sp[, 'filter'] == 2), '\n')
cat('\n== sppmax of the pure and reliable taxa\n')
print(sp[sp[, 'filter'] > 0, c('zenv.cp', 'freq', 'maxgrp', 'IndVal', 'zscore', '5%', '50%', '95%', 'purity', 'reliability', 'filter')])
cat('\n== filter, all taxa (name filter)\n')
print(sp[, 'filter'])
