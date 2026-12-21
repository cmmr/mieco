# Expected results for tests/full/{build,validation}/test-count_rollup.r, from rbiom's
# taxa_matrix() (rbiom 4.0.0), which sums the OTUs of rbiom's `hmp50`
# dataset into each rank's taxa. Run from the package root:
#
#     Rscript data-raw/expected/count_rollup.r
#
# Writes tests/full/expected/count_rollup.rds: the OTU table (OTUs x
# samples, as rbiom stores it), each OTU's taxon at three ranks, and
# rbiom's taxa x samples sums for each rank, in rbiom's order.
# `unc = 'asis'` keeps the taxa names as they are; count_rollup() never
# renames them.

library(rbiom)

b    <- hmp50
otus <- as.matrix(b$counts)
storage.mode(otus) <- 'integer'

tax <- as.data.frame(b$taxonomy)
ranks <- c('Phylum', 'Family', 'Genus')

expected <- list(
  counts = otus,
  groups = lapply(setNames(ranks, ranks), function (r)
    setNames(as.character(tax[[r]]), tax$.otu)[rownames(otus)] ),
  sums   = lapply(setNames(ranks, ranks), function (r)
    as.matrix(taxa_matrix(b, r, unc = 'asis', sparse = TRUE)) ),
  rbiom  = as.character(utils::packageVersion('rbiom')) )

saveRDS(expected, 'tests/full/expected/count_rollup.rds', version = 2)
