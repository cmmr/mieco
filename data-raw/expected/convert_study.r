# Writes tests/full/expected/convert_study.moxi, a small study with everything that a file which
# is made from it is to keep: two tables of counts, one of them with columns of its own; runs
# below the samples; subjects, medications and sites, tables that no matrix covers; two trees and
# three classifications, one of them of the samples; attributes of every owner, the format's and a
# user's own; reasons for missing values; and a history with a column of the user's.
#
# Run from the package root with the moxi R package
# (github.com/cmmr/moxi, folder r) in MOXI_LIB:
#
#     MOXI_LIB=/opt/rlib-moxi Rscript data-raw/expected/convert_study.r

library(moxi, lib.loc = Sys.getenv('MOXI_LIB', unset = '/opt/rlib-moxi'))

ids  <- paste0('s', 1:6)
asv  <- paste0('asv', 1:5)
prot <- paste0('prot', 1:3)
runs <- c('s1_a', 's1_b', 's2_a', 's3_a')
when <- as.Date('2026-01-05') + c(0, 7, 0, 7, 0, NA)

x <- moxi_new(
  samples    = data.frame(
    row.names = ids,
    subject   = c('anna', 'anna', 'ben', 'ben', 'cleo', NA),
    date      = when,
    plate     = c('p1', 'p1', 'p2', 'p2', 'p1', 'p2'),
    site      = c('gut', 'skin', 'gut', 'skin', 'gut', 'gut'),
    ph        = c(6.5, 7.1, NA, 6.9, 7.4, 6.8),
    stringsAsFactors = FALSE),
  attributes = structure(
    list('Everything', 'study 7', 'CC-BY-4.0', c('A. B.', 'C. D.'), 'E. F.', 'Room 12', 6.5, I('one')),
    names = c('title', 'identifier', 'data_license', 'data_owner', 'file_author', 'Sampling Site', 'pH (water)', 'lab:list')) )
x <- moxi_add_axis(x, 'subject', data.frame(row.names = c('anna', 'ben', 'cleo', 'dora'), sex = factor(c('female', 'male', 'female', 'female')), age = c(31L, 45L, NA, 60L)), feature = FALSE)
x$axes$samples$fields$subject <- moxi_ref(x$axes$samples$fields$subject, 'subject')
x <- moxi_add_axis(x, 'asv', data.frame(
  row.names = asv, Phylum = c('P1', 'P1', 'P2', 'P2', NA), Genus = c('G1', NA, 'G2', 'G3', NA), sure = c(0.9, NA, 1, 0.75, NA), stringsAsFactors = FALSE),
  attributes = list(feature_type = 'asv', target_gene = '16S rRNA', Primers = 'V4'))
x <- moxi_add_axis(x, 'protein', data.frame(row.names = prot, family = c('f1', 'f1', 'f2'), stringsAsFactors = FALSE), attributes = list(feature_type = 'protein'))
x <- moxi_add_axis(x, 'run', data.frame(row.names = runs, sample = c('s1', 's1', 's2', 's3'), stringsAsFactors = FALSE), feature = FALSE)
x$axes$run$fields$sample <- moxi_ref(x$axes$run$fields$sample, 'samples')
x <- moxi_add_axis(x, 'site', data.frame(row.names = c('gut', 'skin', 'oral'), term = c('UBERON:1', 'UBERON:2', 'UBERON:3'), stringsAsFactors = FALSE), feature = FALSE)
x$axes$samples$fields$site <- moxi_ref(x$axes$samples$fields$site, 'site')
x <- moxi_add_axis(x, 'medication', data.frame(
  row.names = c('m1', 'm2'), subject = c('ben', 'dora'), drug = c('metformin', 'aspirin'), date = as.Date(c('2025-06-01', '2025-07-01')), stringsAsFactors = FALSE), feature = FALSE)
x$axes$medication$fields$subject <- moxi_ref(x$axes$medication$fields$subject, 'subject')
x$axes$samples$attributes <- list('Collected By' = 'A. B.')
x$axes$samples$field_info <- list(
  ph   = list(attributes = list(unit = '[pH]', description = 'pH of the sample', 'Probe No' = 3L), reason = factor(c(NA, NA, 'not_collected', NA, NA, NA))),
  site = list(attributes = list(ontology = 'UBERON')) )

m <- matrix(c(3L, 0L, 1L, 4L, 0L, 7L, 2L, 5L, 6L, 1L, 0L, 2L, 0L, 0L, 9L, 1L, 0L, 0L, 8L, 2L, 5L, 5L, 1L, 0L), 6, dimnames = list(ids, asv[c(2, 1, 3, 4)]))
x <- moxi_add_matrix(
  x, '16s', m, col_axis = 'asv', attributes = list(value_type = 'count', 'Run By' = 'C. D.'),
  row_fields = data.frame(depth = c(100L, 200L, 300L, 400L, 500L, 600L), run_date = as.Date('2026-02-01') + 0:5), row_field_info = list(depth = list(attributes = list(unit = '{reads}'))),
  col_fields = data.frame(contaminant = c(FALSE, TRUE, FALSE, FALSE)) )
p <- matrix(c(1.5, NA, 2.25, 0, 3, 1, 0.5, 8, NA, 4, 4, 2), 4, dimnames = list(ids[c(4, 2, 1, 3)], prot))
x <- moxi_add_matrix(x, 'proteome', p, col_axis = 'protein', attributes = list(value_type = 'intensity', transform = 'log2'))
x <- moxi_add_matrix(x, 'runs', matrix(as.numeric(1:12), 4, dimnames = list(runs, prot)), row_axis = 'run', col_axis = 'protein', attributes = list(value_type = 'intensity', run_date = as.Date('2026-03-01')))
x$attributes$default <- '16s'

x <- moxi_add_hierarchy(x, c('Phylum', 'Genus'), name = 'taxonomy', axis = 'asv', confidence = c(NA, 'sure'), attributes = list(source = 'SILVA', version = '138.1', 'Made With' = 'by eye'))
x <- moxi_add_hierarchy(x, 'family', name = 'families', axis = 'protein')
x <- moxi_add_hierarchy(x, 'plate', name = 'plates', axis = 'samples')
x <- moxi_add_tree(x, structure(class = 'phylo', list(
  edge = matrix(c(5L, 5L, 6L, 6L, 7L, 7L,  6L, 4L, 1L, 7L, 2L, 3L), ncol = 2), Nnode = 3L, tip.label = asv[1:4],
  edge.length = c(0.5, 2, 0.25, 1, 0.125, 0.75), node.label = c('', 'n1', 'n2') )), name = 'phylogeny', axis = 'asv', attributes = list(method = 'made up', 'Drawn By' = 'E. F.'))
x <- moxi_add_tree(x, structure(class = 'phylo', list(
  edge = matrix(c(4L, 4L, 4L, 1L, 2L, 3L), ncol = 2), Nnode = 1L, tip.label = prot, edge.length = c(1, 2, 3))), name = 'clusters', axis = 'protein')

sha <- function (d) paste(rep(d, 64), collapse = '')
x$attributes$derived_from <- c(sha('a'), sha('b'))
x$history <- data.frame(
  time = as.POSIXct(c('2026-03-01 10:00:00', NA), tz = 'UTC'), tool = c('dada2', 'moxi'), version = c('1.30', NA), action = c('dada', 'merge'), parameters = c('{"pool": true}', NA),
  environment = c('{"R": "4.3.3"}', NA), duration = c(12.5, NA), operator = c('E. F.', NA), stringsAsFactors = FALSE)
x$history$citations  <- list('10.1038/nmeth.3869', NULL)
x$history$inputs     <- list(character(), c(sha('a'), sha('b')))
x$history_info       <- list(operator = list(attributes = list('Badge No' = 7L)))

moxi_write(
  x, 'tests/full/expected/convert_study.moxi',
  file_written = as.POSIXct('2026-12-31', tz = 'UTC'),
  file_writer  = 'mieco data-raw/expected/convert_study.r' )
