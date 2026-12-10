#test_that("object_parts(), keep_samples() and feature_rank() do the common wrangling", {

  cts  <- mieco::ex_counts
  meta <- data.frame(
    row.names = rownames(cts),
    site      = c('oral', 'oral', 'skin', 'gut'),
    control   = c('no', 'no', 'no', 'yes'),
    reads     = as.numeric(rowSums(cts)),
    stringsAsFactors = FALSE )
  tax <- data.frame(
    row.names = colnames(cts),
    Phylum = c('Firmicutes', 'Bacteroidota', 'Actinobacteriota', 'Proteobacteria', 'Actinobacteriota', ''),
    Genus  = colnames(cts),
    stringsAsFactors = FALSE )


  # object_parts(): a plain table, and an object as rbiom::read_biom() makes.
  p <- object_parts(cts)
  expect_identical(names(p), c('counts', 'data', 'tree', 'taxonomy'))
  expect_identical(p$counts, cts)
  expect_null(p$data)
  biom <- structure(list(
    counts   = t(cts),
    metadata = data.frame(.sample = rownames(cts), site = meta$site, stringsAsFactors = FALSE),
    taxonomy = data.frame(.otu = colnames(cts), Phylum = tax$Phylum, stringsAsFactors = FALSE),
    tree     = mieco::ex_tree ), class = 'rbiom')
  p <- object_parts(biom)
  expect_equal(unclass(p$counts), unclass(cts))
  expect_identical(rownames(p$data), rownames(cts))
  expect_identical(names(p$data), 'site')
  expect_identical(rownames(p$taxonomy), colnames(cts))
  expect_identical(p$taxonomy$Phylum, c(tax$Phylum[1:5], NA))
  expect_true(inherits(p$tree, 'phylo'))
  if (requireNamespace('Matrix', quietly = TRUE)) {
    sb <- biom
    sb$counts <- Matrix::Matrix(t(cts), sparse = TRUE)
    sp <- object_parts(sb)$counts
    expect_true(inherits(sp, 'dgCMatrix'))
    expect_identical(dim(sp), dim(cts))
  }


  # keep_samples(): by conditions on the metadata, by name or position, a
  # range, leaving out controls; features with no counts left are dropped.
  k <- keep_samples(cts, meta, keep = list(site = c('oral', 'gut')))
  expect_identical(rownames(k), c('Saliva', 'Gums', 'Stool'))
  expect_true(all(colSums(k) > 0))
  expect_identical(colnames(k), colnames(cts)[colSums(cts[rownames(k), ]) > 0])
  expect_identical(rownames(keep_samples(cts, meta, drop = list(control = 'yes'))), rownames(cts)[1:3])
  expect_identical(rownames(keep_samples(cts, meta, keep = list(site = 'oral'), drop = list(control = 'yes'))), c('Saliva', 'Gums'))
  r <- keep_samples(cts, meta, keep = list(reads = list(min = 800)))
  expect_identical(rownames(r), c('Gums', 'Nose'))
  expect_identical(rownames(keep_samples(cts, keep = c('Stool', 'Saliva'))), c('Saliva', 'Stool'))
  expect_identical(rownames(keep_samples(cts, keep = 2:3)), rownames(cts)[2:3])
  expect_identical(rownames(keep_samples(cts, keep = c(TRUE, NA, FALSE, TRUE))), rownames(cts)[c(1, 4)])
  expect_identical(ncol(keep_samples(cts, keep = 'Stool', drop_features = FALSE)), ncol(cts))
  expect_true(ncol(keep_samples(cts, keep = 'Stool')) < ncol(cts))
  # A missing value meets no condition.
  m2 <- meta
  m2$site[[2]] <- NA
  expect_identical(rownames(keep_samples(cts, m2, keep = list(site = 'oral'))), 'Saliva')
  expect_identical(rownames(keep_samples(cts, m2, drop = list(site = 'oral'))), rownames(cts)[2:4])
  # The metadata by row name, in any order, with more rows.
  big <- rbind(meta[4:1, ], data.frame(row.names = 'Extra', site = 'oral', control = 'no', reads = 1))
  expect_identical(rownames(keep_samples(cts, big, keep = list(site = 'oral'))), c('Saliva', 'Gums'))
  # Samples as columns; the step is recorded.
  expect_identical(colnames(keep_samples(t(cts), meta, keep = list(site = 'oral'), margin = 2)), c('Saliva', 'Gums'))
  h <- attr(keep_samples(cts, meta, keep = list(site = 'oral')), '.mieco')$history
  expect_identical(h[[length(h)]]$fn, 'keep_samples')
  expect_true('keep' %in% h[[length(h)]]$omitted)
  # The metadata of an object.
  expect_identical(rownames(keep_samples(biom, keep = list(site = 'oral'), margin = 2)), colnames(cts)[colSums(cts[1:2, ]) > 0])
  # Errors.
  expect_error(keep_samples(cts, meta, keep = list(nope = 'a')), 'no column', class = 'mieco_input_error')
  expect_error(keep_samples(cts, keep = list(site = 'oral')), 'needs `data`', class = 'mieco_input_error')
  expect_error(keep_samples(cts, keep = 'Nope'), 'doesn\'t have', class = 'mieco_input_error')
  expect_error(keep_samples(cts, keep = 9), 'positions', class = 'mieco_input_error')
  expect_error(keep_samples(cts, keep = c(TRUE, FALSE)), '4 samples', class = 'mieco_input_error')
  expect_error(keep_samples(cts, meta, keep = list(site = 'none')), 'No sample is kept', class = 'mieco_input_error')
  expect_error(keep_samples(cts, meta[1:2, ], keep = list(site = 'oral')), 'no row in `data`', class = 'mieco_input_error')
  expect_error(keep_samples(cts, meta, keep = list(reads = list(least = 1))), 'range', class = 'mieco_input_error')
  expect_error(keep_samples(cts, drop_features = NA), '`drop_features`', class = 'mieco_input_error')
  # A table with mieco's functions after it: the metadata need no subsetting.
  expect_true(inherits(permanova(bray(keep_samples(cts, meta, drop = list(control = 'yes'))), 'site', meta, permutations = 9), 'mieco'))


  # feature_rank(): each feature's group at a rank; empty names are missing.
  fr <- feature_rank(tax, 'phylum')
  expect_identical(names(fr), colnames(cts))
  expect_identical(unname(fr), c(tax$Phylum[1:5], NA))
  expect_identical(unname(feature_rank(tax, 'Phylum', missing = 'Unclassified'))[[6]], 'Unclassified')
  expect_identical(feature_rank(tax, 'Phylum', c('Streptococcus', 'Nope')), c(Streptococcus = 'Firmicutes', Nope = NA))
  expect_identical(feature_rank(tax, 'Phylum', c('Bacteroides', 'Haemophilus'), by = 'genus'),
                   c(Bacteroides = 'Bacteroidota', Haemophilus = 'Proteobacteria'))
  expect_identical(feature_rank(biom, 'Phylum'), fr)
  lineage <- stats::setNames(paste('Bacteria', tax$Phylum, sep = '; '), colnames(cts))
  expect_identical(unname(feature_rank(lineage, 'Rank2'))[1:5], tax$Phylum[1:5])
  rolled <- count_rollup(cts, feature_rank(tax, 'Phylum'))
  expect_identical(colnames(rolled), c('Actinobacteriota', 'Bacteroidota', 'Firmicutes', 'Proteobacteria', 'Unassigned'))
  expect_error(feature_rank(tax, 'Order'), 'must name a rank', class = 'mieco_input_error')
  expect_error(feature_rank(tax, 'Phylum', missing = 1), '`missing`', class = 'mieco_input_error')
  expect_error(feature_rank(tax, 'Phylum', by = 'Nope'), '`by`', class = 'mieco_input_error')

#})
