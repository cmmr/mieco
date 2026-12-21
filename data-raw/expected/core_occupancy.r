# Writes tests/full/expected/core_occupancy.rds: inputs and reference
# results for test-core_occupancy.r, so that the tests need no reference
# package.
#
# Run from the package root, with a clone of ShadeLab's repository:
#
#     git clone https://github.com/ShadeLab/PAPER_Shade_CurrOpinMicro
#     SHADE_DIR=/path/to/PAPER_Shade_CurrOpinMicro Rscript data-raw/expected/core_occupancy.r
#
# The reference is the script that mieco's core_occupancy() ports,
# script/Core_prioritizing_script.R (MIT, "Copyright (c) 2019 ShadeLab";
# commit 5d221ff, MD5 checked below), with dplyr 1.2.1, tidyr, tibble and
# vegan's decostand() as it uses them. Its computing steps are copied below
# as they stand (only the dataset, the grouping column, nReads, the
# divisor of the index and the last rank of the loop, 500 in the script,
# are arguments), and run on the script's own three example datasets:
#
#   switchgrass  43 samples x 706 OTUs, rarefied to 1000 reads, grouped by
#                sampling_date (the script's "time" index, divided by the
#                number of time points);
#   mimulus      39 samples x 11085 OTUs, 10000 reads, by Origin (the
#                "genotype" index, divided by twice the number of groups);
#   bean         30 samples x 24885 OTUs, 10000 reads, by site (the "site"
#                index, likewise);
#
# and, with the ranking by occupancy alone (the script's otu_occ in place
# of its Index), on switchgrass, and on ex_counts rarefied to 345 reads
# (mieco's rarefy(), seed 1) up to rank 5 of its 6 features.
#
# Only switchgrass and ex_counts are stored (with their OTUs absent from
# every sample left out: they are last in every ranking and add nothing to
# Bray-Curtis); the results stored are those of the full tables, for the
# OTUs kept. Tables are stored samples x features, as mieco takes them.
# mimulus and bean would make the file about 1 MB, so they are not stored:
# this script compares them with the installed mieco's core_occupancy()
# and prints the largest differences (results on 2026-12-21, mieco
# 0.1.0 at the commit that added core_occupancy(): identical rankings,
# occupancies, indices, elbows and last increases; mean abundances, the
# curve and its increases within 5e-16, first-order differences within 5e-15
# relative).

stopifnot(packageVersion('dplyr') == '1.2.1')
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(vegan)
})
options(dplyr.summarise.inform = FALSE)

shade <- Sys.getenv('SHADE_DIR')
md5   <- function (f) unname(tools::md5sum(file.path(shade, f)))
stopifnot(
  md5('script/Core_prioritizing_script.R') == '245dc8f3d4089ed61702487ad8d753cb',
  md5('data/switchgrassOTUtable.rds') == 'b1a73a4d6e5ede2e06ea552ecf617ee6',
  md5('data/mimulusOTUtable.rds')     == '4d71789bdb69d191ce1e4d895bb87f60',
  md5('data/beanOTUtable.rds')        == '9505a65a1fac197f3770fc572680ca64' )


# The script's steps for one dataset: `otu` is OTUs x samples, `map` the
# sample table with column `sample_col` naming the samples and `group_col`
# the grouping (NULL: rank by occupancy), `nS_mult` 1 for the time index
# and 2 for the genotype and site indices, `last` the loop's last rank.
shade_core <- function (otu, map, nReads, sample_col, group_col, nS_mult, last) {

  otu_PA <- 1*((otu>0)==1)                                               # presence-absence data
  otu_occ <- rowSums(otu_PA)/ncol(otu_PA)                                # occupancy calculation
  otu_rel <- apply(decostand(otu, method="total", MARGIN=2),1, mean)     # mean relative abundance
  occ_abun <- data.frame(otu_occ=otu_occ, otu_rel=otu_rel) %>%           # combining occupancy and abundance data frame
    rownames_to_column('otu')

  if (is.null(group_col)) {
    PresenceSum <- NULL
    otu_ranked <- occ_abun %>%
      transmute(otu=otu,
                rank=otu_occ) %>%
      arrange(desc(rank))
  }
  else {
    map$grp <- map[[group_col]]
    PresenceSum <- data.frame(otu = as.factor(row.names(otu)), otu, check.names = FALSE) %>%
      gather(sample, abun, -otu) %>%
      left_join(map, by = c(sample = sample_col)) %>%
      group_by(otu, grp) %>%
      summarise(time_freq=sum(abun>0)/length(abun),            # frequency of detection between time points
                coreTime=ifelse(time_freq == 1, 1, 0)) %>%     # 1 only if occupancy 1 with specific time, 0 if not
      group_by(otu) %>%
      summarise(sumF=sum(time_freq),
                sumG=sum(coreTime),
                nS=length(grp)*nS_mult,
                Index=(sumF+sumG)/nS)                 # calculating weighting Index based on number of time points detected and

    otu_ranked <- occ_abun %>%
      left_join(PresenceSum, by='otu') %>%
      transmute(otu=otu,                           # check what transmute function does
                rank=Index) %>%
      arrange(desc(rank))
  }

  # Calculating the contribution of ranked OTUs to the BC similarity
  BCaddition <- NULL

  # calculating BC dissimilarity based on the 1st ranked OTU
  otu_start=otu_ranked$otu[1]
  start_matrix <- as.matrix(otu[otu_start,])
  start_matrix <- t(start_matrix)
  x <- apply(combn(ncol(start_matrix), 2), 2, function(x) sum(abs(start_matrix[,x[1]]- start_matrix[,x[2]]))/(2*nReads))
  x_names <- apply(combn(ncol(start_matrix), 2), 2, function(x) paste(colnames(start_matrix)[x], collapse=' - '))
  df_s <- data.frame(x_names,x)
  names(df_s)[2] <- 1
  BCaddition <- rbind(BCaddition,df_s)
  for(i in 2:last){
    otu_add=otu_ranked$otu[i]
    add_matrix <- as.matrix(otu[otu_add,])
    add_matrix <- t(add_matrix)
    start_matrix <- rbind(start_matrix, add_matrix)
    x <- apply(combn(ncol(start_matrix), 2), 2, function(x) sum(abs(start_matrix[,x[1]]-start_matrix[,x[2]]))/(2*nReads))
    x_names <- apply(combn(ncol(start_matrix), 2), 2, function(x) paste(colnames(start_matrix)[x], collapse=' - '))
    df_a <- data.frame(x_names,x)
    names(df_a)[2] <- i
    BCaddition <- left_join(BCaddition, df_a, by=c('x_names'))
  }
  # calculating the BC dissimilarity of the whole dataset (not needed if the second loop is already including all OTUs)
  x <-  apply(combn(ncol(otu), 2), 2, function(x) sum(abs(otu[,x[1]]-otu[,x[2]]))/(2*nReads))
  x_names <- apply(combn(ncol(otu), 2), 2, function(x) paste(colnames(otu)[x], collapse=' - '))
  df_full <- data.frame(x_names,x)
  names(df_full)[2] <- length(rownames(otu))
  BCfull <- left_join(BCaddition,df_full, by='x_names')

  rownames(BCfull) <- BCfull$x_names
  temp_BC <- BCfull
  temp_BC$x_names <- NULL
  temp_BC_matrix <- as.matrix(temp_BC)

  BC_ranked <- data.frame(rank = as.factor(row.names(t(temp_BC_matrix))),t(temp_BC_matrix)) %>%
    gather(comparison, BC, -rank) %>%
    group_by(rank) %>%
    summarise(MeanBC=mean(BC)) %>%            # mean Bray-Curtis dissimilarity
    arrange(desc(-MeanBC)) %>%
    mutate(proportionBC=MeanBC/max(MeanBC))   # proportion of the dissimilarity explained by the n number of ranked OTUs
  Increase=BC_ranked$MeanBC[-1]/BC_ranked$MeanBC[-length(BC_ranked$MeanBC)]
  increaseDF <- data.frame(IncreaseBC=c(0,(Increase)), rank=factor(c(1:(length(Increase)+1))))
  BC_ranked <- suppressMessages(left_join(BC_ranked, increaseDF))
  full_bc <- BC_ranked$MeanBC[nrow(BC_ranked)]
  BC_ranked <- BC_ranked[-nrow(BC_ranked),]

  fo_difference <- function(pos){
    left <- (BC_ranked[pos, 2] - BC_ranked[1, 2]) / pos
    right <- (BC_ranked[nrow(BC_ranked), 2] - BC_ranked[pos, 2]) / (nrow(BC_ranked) - pos)
    return(left - right)
  }
  BC_ranked$fo_diffs <- sapply(1:nrow(BC_ranked), fo_difference)

  elbow <- which.max(BC_ranked$fo_diffs)

  lastCall <- last(as.numeric(as.character(BC_ranked$rank[(BC_ranked$IncreaseBC>=1.02)])))

  # What the tests compare, as plain vectors.
  stopifnot(identical(as.character(BC_ranked$rank), as.character(seq_len(last))))
  list(
    ranked      = otu_ranked$otu,
    index       = otu_ranked$rank,
    occupancy   = setNames(occ_abun$otu_occ, occ_abun$otu),
    mean_abundance = setNames(occ_abun$otu_rel, occ_abun$otu),
    mean_bc     = BC_ranked$MeanBC,
    proportion_bc = BC_ranked$proportionBC,
    increase    = BC_ranked$IncreaseBC,
    fo_diff     = unlist(BC_ranked$fo_diffs, use.names = FALSE),
    full_bc     = full_bc,
    elbow       = elbow,
    last_increase = lastCall )
}


# One dataset: the script's results, and the inputs as the tests read them.
one <- function (otu, map, nReads, sample_col, group_col, nS_mult, last) {
  stopifnot(all(colSums(otu) == nReads))
  t0  <- proc.time()[[3]]
  ref <- shade_core(otu, map, nReads, sample_col, group_col, nS_mult, last)
  cat(sprintf('%d x %d, %s: %.0f s\n', ncol(otu), nrow(otu), if (is.null(group_col)) 'occupancy' else group_col,
              proc.time()[[3]] - t0))

  keep <- rowSums(otu) > 0
  counts <- t(otu[keep, , drop = FALSE])
  storage.mode(counts) <- 'integer'
  ref$ranked <- ref$ranked[ref$ranked %in% colnames(counts)]
  ref$index  <- ref$index[seq_along(ref$ranked)]
  ref$occupancy <- ref$occupancy[colnames(counts)]
  ref$mean_abundance <- ref$mean_abundance[colnames(counts)]
  groups <- if (!is.null(group_col))
    map[[group_col]][match(rownames(counts), map[[sample_col]])]
  list(counts = counts, groups = groups, ref = ref)
}

rd <- function (nm) readRDS(file.path(shade, 'data', nm))

E <- list()

otu <- rd('switchgrassOTUtable.rds'); map <- rd('switchgrassMAPtable.rds')
stopifnot(!anyDuplicated(map$sequence_name[map$sequence_name %in% colnames(otu)]))
E$switchgrass <- one(otu, map, 1000, 'sequence_name', 'sampling_date', 1, 500)
# The time points as the script groups them (POSIXct, in time order) and
# as text for mieco, in the same order.
E$switchgrass$groups <- format(E$switchgrass$groups, '%Y-%m-%d')
E$switchgrass_occ <- one(otu, map, 1000, 'sequence_name', NULL, 1, 500)[c('ref')]

# The two larger datasets, against the installed mieco (not stored).
compare <- function (x) {
  res <- mieco::core_occupancy(x$counts, x$groups)
  ref <- x$ref
  cr  <- attr(res, 'curve')
  rel <- function (a, b) max(abs(a / b - 1), na.rm = TRUE)
  j   <- match(names(ref$occupancy), res$feature)
  print(c(
    ranked    = identical(res$feature[seq_along(ref$ranked)], ref$ranked),
    occupancy = identical(res$occupancy[j], unname(ref$occupancy)),
    index     = identical(res$index[seq_along(ref$index)], ref$index),
    elbow     = identical(attr(res, 'elbow'), unname(ref$elbow)),
    last      = identical(attr(res, 'last_increase'), as.integer(ref$last_increase)) ))
  print(c(
    mean_abundance = rel(res$mean_abundance[j], ref$mean_abundance),
    mean_bc   = rel(cr$mean_bc, ref$mean_bc),
    proportion_bc = rel(cr$proportion_bc, ref$proportion_bc),
    increase  = rel(cr$increase[-1], ref$increase[-1]),
    fo_diff   = rel(cr$fo_diff[-500], ref$fo_diff[-500]),
    total_bc  = rel(attr(res, 'total_bc'), ref$full_bc) ))
}

otu <- rd('mimulusOTUtable.rds'); map <- rd('mimulusMAPtable.rds')
stopifnot(!anyDuplicated(map$SampleID[map$SampleID %in% colnames(otu)]))
compare(one(otu, map, 10000, 'SampleID', 'Origin', 2, 500))

otu <- rd('beanOTUtable.rds'); map <- rd('beanMAPtable.rds')
stopifnot(!anyDuplicated(map$sample_ID[map$sample_ID %in% colnames(otu)]))
compare(one(otu, map, 10000, 'sample_ID', 'site', 2, 500))

# ex_counts rarefied, its features' occupancy ranking up to rank 5.
ex  <- local({
  e <- new.env()
  load(file.path('data', 'ex_counts.rda'), envir = e)
  e$ex_counts
})
exr <- mieco::rarefy(ex, depth = 345, seed = 1L)
exr <- matrix(as.integer(exr), nrow(exr), dimnames = dimnames(exr))
E$ex <- one(t(exr), NULL, 345, NULL, NULL, 1, 5)

E$versions <- list(dplyr = as.character(packageVersion('dplyr')), tidyr = as.character(packageVersion('tidyr')),
                   vegan = as.character(packageVersion('vegan')), R = R.version.string)

saveRDS(E, file.path('tests', 'full', 'expected', 'core_occupancy.rds'), version = 2, compress = 'xz')
cat('size:', file.size(file.path('tests', 'full', 'expected', 'core_occupancy.rds')), '\n')
