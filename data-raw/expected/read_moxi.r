# Writes tests/full/expected/read_moxi.moxi, a file with what a dataset can
# hold that inst/extdata/example.moxi doesn't, for test-read_moxi.r: several
# matrices and no default, matrices that cover part of the samples or
# features, features by samples, missing cells, samples by samples,
# ordination axes, a tree without all features, with support values and a root
# length, two trees and two classifications without the usual name, and
# metadata of every type. Run from the package root with the moxi R package
# (github.com/cmmr/moxi, folder r) in MOXI_LIB:
#
#     MOXI_LIB=/opt/rlib-moxi Rscript data-raw/expected/read_moxi.r

library(moxi, lib.loc = Sys.getenv('MOXI_LIB', unset = '/opt/rlib-moxi'))

samples <- data.frame(
  row.names = c('s1', 's2', 's3', 's4'),
  site      = factor(c('b', 'a', 'b', NA), levels = c('b', 'a', 'unused')),
  dose      = c(1.5, NA, 2, 0),
  treated   = c(TRUE, FALSE, NA, TRUE),
  time      = as.POSIXct(c('2024-01-01 12:00:00', NA, '2024-01-02 00:00:00', '2024-01-03 06:30:00'), tz = 'UTC'),
  'Body Site' = c('gut', 'skin', NA, intToUtf8(c(0x6E, 0xE9))),   # not ASCII
  check.names = FALSE, stringsAsFactors = FALSE )
samples$control <- structure(c(4L, 4L, NA, NA), moxi_ref = 'sample')
samples$runs    <- list(c(1L, 2L), 3L, NULL, integer(0))

asv <- data.frame(
  row.names = paste0('asv', 1:5),
  Phylum    = c('P1', 'P1', 'P2', 'P2', NA),
  Genus     = c('G1', NA, 'G2', 'G2', NA),
  conf      = c(0.9, 0.5, 1, 0.75, NA),
  sequence  = c('ACGT', 'ACGA', 'TTTT', 'TTTA', 'GGGG'),
  stringsAsFactors = FALSE )

x <- moxi_new(samples = samples, attributes = list(title = 'Edge cases', data_owner = c('A', 'B')))
x <- moxi_add_axis(x, 'asv', asv)
x <- moxi_add_axis(x, 'gene', data.frame(
  row.names = c('g1', 'g2', 'g3'), a = c('x', 'y', NA), b = c('u', 'v', 'w'), stringsAsFactors = FALSE))
x <- moxi_add_axis(x, 'component', c('PC1', 'PC2'), role = 'other')

# Three of the samples and four of the features, in another order.
m <- matrix(
  c(3, 0, 1,  0, 7, 0,  2, 0, 0,  0, 0, 9), nrow = 3,
  dimnames = list(c('s4', 's1', 's3'), c('asv4', 'asv1', 'asv5', 'asv2')) )
x <- moxi_add_matrix(
  x, 'part', m, col_axis = 'asv',
  attributes = list(value_type = 'count'),
  row_fields = data.frame(site = c('run1', 'run2', 'run2'), depth = c(5L, 7L, 10L)),
  col_fields = data.frame(blank = c(TRUE, FALSE, FALSE, TRUE)) )

# Every sample and feature, with missing cells, as numbers and as fractions.
full <- matrix(0, 4, 5, dimnames = list(rownames(samples), rownames(asv)))
full[cbind(c(1, 2, 3, 4, 2), c(1, 3, 5, 2, 4))] <- c(4, 1, NA, 2, 70000)
x <- moxi_add_matrix(x, 'missing', full, col_axis = 'asv')
x <- moxi_add_matrix(x, 'fraction', full / 8, col_axis = 'asv')
x <- moxi_add_matrix(x, 'present', !is.na(full) & full > 0, col_axis = 'asv')

# Genes in rows, samples in columns.
g <- matrix(
  c(1, 0, 2,  0, 0, 5,  7, 0, 0), nrow = 3,
  dimnames = list(c('g1', 'g2', 'g3'), c('s3', 's1', 's2')) )
x <- moxi_add_matrix(
  x, 'genes', g, row_axis = 'gene', col_axis = 'sample',
  row_fields = data.frame(length = c(100L, 200L, 300L)),
  col_fields = data.frame(lane = c('l1', 'l2', 'l1')) )

x <- moxi_add_matrix(x, 'distance', dist(replace(full, is.na(full), 0)))
x <- moxi_add_matrix(x, 'pcoa', matrix(
  c(-1, 0.5, 0.25, 0.25,  0, 1, -1, 0), nrow = 4,
  dimnames = list(rownames(samples), c('PC1', 'PC2')) ), col_axis = 'component')

x <- moxi_add_hierarchy(x, c('Phylum', 'Genus'), axis = 'asv', confidence = c(NA, 'conf'))
x <- moxi_add_hierarchy(x, 'Genus', name = 'other', axis = 'asv')
x <- moxi_add_hierarchy(x, 'a', name = 'pathway', axis = 'gene')
x <- moxi_add_hierarchy(x, 'b', name = 'role',    axis = 'gene')

# (asv5:0.5,(asv4:1,asv1:2)0.9:0.25,asv3)0.5:3; without asv2; asv3 has no length.
tree <- structure(class = 'phylo', list(
  edge         = matrix(c(5L, 5L, 6L, 6L, 5L,  1L, 6L, 2L, 3L, 4L), ncol = 2),
  Nnode        = 2L,
  tip.label    = c('asv5', 'asv4', 'asv1', 'asv3'),
  edge.length  = c(0.5, 0.25, 1, 2, NA),
  root.edge    = 3,
  node.support = c(0.5, 0.9) ))
x <- moxi_add_tree(x, tree, axis = 'asv')
x <- moxi_add_tree(x, tree, name = 'second', axis = 'asv')

two <- structure(class = 'phylo', list(
  edge = matrix(c(3L, 3L, 1L, 2L), ncol = 2), Nnode = 1L, tip.label = c('g3', 'g1')))
x <- moxi_add_tree(x, two, name = 'one', axis = 'gene')
x <- moxi_add_tree(x, two, name = 'two', axis = 'gene')

moxi_write(
  x, 'tests/full/expected/read_moxi.moxi',
  file_written = as.POSIXct('2026-12-22', tz = 'UTC'),
  file_writer  = 'mieco data-raw/expected/read_moxi.r' )
