# Writes four files to tests/full/expected/ for test-read_moxi.r.
#
# read_moxi.moxi has what a dataset can hold that inst/extdata/example.moxi
# doesn't: several matrices and no default, matrices that cover part of the
# samples or features, features by samples, missing cells, samples by samples,
# ordination axes, a tree without all features, with support values and a root
# length, two trees and two classifications without the usual name, and
# metadata of every type.
#
# read_moxi_types.moxi has the rest of what the format can store: every type,
# integers that R holds as doubles, lists, ordered factors, reasons why a value
# is missing, a matrix that is mostly missing and stored without those cells,
# attributes of everything, and a history.
#
# read_moxi_keys.moxi has attributes of any name, a user's own, on everything that can
# have them: with capitals, spaces, brackets and other letters than ASCII's, and without a
# namespace. The tests of the command line and of Python use it too.
#
# read_moxi.rds has the objects that moxi_read() returns for these three files
# and the example, and how they print: read_moxi() must return the same.
#
# Run from the package root with the moxi R package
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
samples$control <- structure(c(4L, 4L, NA, NA), moxi_ref = 'samples')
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
x <- moxi_add_axis(x, 'component', c('PC1', 'PC2'), feature = FALSE)

# Three of the samples and four of the features, in another order.
m <- matrix(
  c(3L, 0L, 1L,  0L, 7L, 0L,  2L, 0L, 0L,  0L, 0L, 9L), nrow = 3,
  dimnames = list(c('s4', 's1', 's3'), c('asv4', 'asv1', 'asv5', 'asv2')) )
x <- moxi_add_matrix(
  x, 'part', m, col_axis = 'asv',
  attributes = list(value_type = 'count'),
  row_fields = data.frame(site = c('run1', 'run2', 'run2'), depth = c(5L, 7L, 10L)),
  col_fields = data.frame(blank = c(TRUE, FALSE, FALSE, TRUE)) )

# Every sample and feature, with missing cells: whole numbers as integers and as
# doubles, and fractions.
full <- matrix(0, 4, 5, dimnames = list(rownames(samples), rownames(asv)))
full[cbind(c(1, 2, 3, 4, 2), c(1, 3, 5, 2, 4))] <- c(4, 1, NA, 2, 70000)
x <- moxi_add_matrix(x, 'missing', full, col_axis = 'asv', type = 'integer')
x <- moxi_add_matrix(x, 'whole', full, col_axis = 'asv')
x <- moxi_add_matrix(x, 'fraction', full / 8, col_axis = 'asv')
x <- moxi_add_matrix(x, 'present', !is.na(full) & full > 0, col_axis = 'asv')

# Genes in rows, samples in columns.
g <- matrix(
  c(1L, 0L, 2L,  0L, 0L, 5L,  7L, 0L, 0L), nrow = 3,
  dimnames = list(c('g1', 'g2', 'g3'), c('s3', 's1', 's2')) )
x <- moxi_add_matrix(
  x, 'genes', g, row_axis = 'gene', col_axis = 'samples',
  row_fields = data.frame(length = c(100L, 200L, 300L)),
  col_fields = data.frame(lane = c('l1', 'l2', 'l1')) )

x <- moxi_add_matrix(x, 'distance', dist(replace(full, is.na(full), 0)))
x <- moxi_add_matrix(x, 'pcoa', matrix(
  c(-1, 0.5, 0.25, 0.25,  0, 1, -1, 0), nrow = 4,
  dimnames = list(rownames(samples), c('PC1', 'PC2')) ), col_axis = 'component')

x <- moxi_add_hierarchy(x, c('Phylum', 'Genus'), name = 'taxonomy', axis = 'asv', confidence = c(NA, 'conf'))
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
x <- moxi_add_tree(x, tree, name = 'phylogeny', axis = 'asv')
x <- moxi_add_tree(x, tree, name = 'second', axis = 'asv')

two <- structure(class = 'phylo', list(
  edge = matrix(c(3L, 3L, 1L, 2L), ncol = 2), Nnode = 1L, tip.label = c('g3', 'g1')))
x <- moxi_add_tree(x, two, name = 'one', axis = 'gene')
x <- moxi_add_tree(x, two, name = 'two', axis = 'gene')

moxi_write(
  x, 'tests/full/expected/read_moxi.moxi',
  file_written = as.POSIXct('2026-12-22', tz = 'UTC'),
  file_writer  = 'mieco data-raw/expected/read_moxi.r' )


# Every type. ====

# moxi stores integers in the narrowest type that holds them all. moxi_type()
# says that doubles are integers, or are to be kept in 4 bytes.
n     <- 300L   # more than 256: levels numbered in two bytes
ints  <- function (...) rep_len(c(..., NA), n)
types <- data.frame(row.names = sprintf('s%03d', seq_len(n)))
types$bool    <- ints(TRUE, FALSE)
types$i8      <- ints(-128L, 127L)
types$i16     <- ints(-129L, 0L)
types$i32     <- ints(-32769L, 5L)
types$u8      <- ints(0L, 255L)
types$u16     <- ints(1L, 256L)
types$u32     <- ints(1L, 65536L)
types$empty   <- rep(NA_integer_, n)
types$f64     <- ints(0.1, NaN, Inf)
types$whole   <- ints(1, 2)
types$i8_1    <- moxi_type(ints(-1, 2),           'integer')
types$u32_1   <- moxi_type(ints(1, 2^31),         'integer')
types$i64     <- moxi_type(ints(-1, 2^40),        'integer')
types$u64     <- moxi_type(ints(1, 2^40),         'integer')
types$f32     <- moxi_type(ints(0.1, 0.2),        'float32')
types$levels1 <- factor(sprintf('level %d', seq_len(n)))
types$levels2 <- factor(ints('a', 'b'))
types$ordered <- factor(ints('low', 'high'), levels = c('low', 'high'), ordered = TRUE)
types$date    <- as.Date(ints('2024-01-01', '1969-12-31'))
types$time    <- as.POSIXct(ints('2024-01-01 12:00:00', '1969-12-31 00:00:00'), tz = 'UTC')
types$text    <- ints('', 'text')
types$ref     <- structure(ints(300L, 1L), moxi_ref = 'samples')
of <- function (...) rep_len(list(..., NULL), n)
types$l_u8    <- of(1:2, 255L)
types$l_u16   <- of(1:2, 256L)
types$l_i8    <- of(-1L, integer(0))
types$l_u64   <- moxi_type(of(c(1, 2^40), 3), 'integer')
types$l_f64   <- of(0.5, c(1, NA))
types$l_f32   <- moxi_type(of(0.5, c(1, NA)), 'float32')
types$l_text  <- of('a', c('b', NA))
types$l_bool  <- of(TRUE, c(FALSE, NA))
types$l_date  <- of(as.Date('2024-01-01'), as.Date(c('2024-01-02', NA)))
types$l_level <- of(factor('a', levels = c('a', 'b')), factor(c('b', NA), levels = c('a', 'b')))
types$l_ref   <- of(structure(1:2, moxi_ref = 'samples'), structure(3L, moxi_ref = 'samples'))
types$l_none  <- rep(list(NULL), n)
types$who     <- ints('anna', 'ben')

y <- moxi_new(attributes = list(
  title = 'Every type', data_owner = 'one', data_citation = c('one', 'two'), 'test:single' = 1L,
  'test:sequence' = I(1L), 'test:several' = 1:3, 'test:empty' = character(0), 'test:text' = I('one'),
  'test:float' = moxi_type(0.5, 'float32'), 'test:large' = moxi_type(2^40, 'integer') ))
y$axes <- list()
reason <- factor(ifelse(is.na(types$i8), 'lost', NA))
y <- moxi_add_axis(
  y, 'samples', types, feature = FALSE, attributes = list(description = 'Samples'),
  field_info = list(i8 = list(attributes = list(unit = 'cm', 'test:one' = I(TRUE)), reason = reason)) )
# So many taxa and so few counts that moxi stores them as sparse.
taxa <- paste0('t', 1:100)
y <- moxi_add_axis(
  y, 'taxon', data.frame(row.names = taxa, Genus = rep_len(c('A', 'B', NA), 100), stringsAsFactors = FALSE),
  attributes = list(feature_type = 'asv') )
cells <- matrix(0, n, 100, dimnames = list(rownames(types), taxa))
cells[cbind(c(1, 50, 299, 300), c(1, 3, 2, 1))] <- c(1, 2, NA, 3)
y <- moxi_add_matrix(
  y, 'counts', cells, col_axis = 'taxon', type = 'integer', attributes = list(value_type = 'count', depth = 10),
  row_fields = data.frame(row.names = rownames(types), run = rep(1:2, n / 2)),
  row_field_info = list(run = list(attributes = list(description = 'The run'))) )
y <- moxi_add_matrix(y, 'present', cells > 0, col_axis = 'taxon')
y <- moxi_add_matrix(y, 'float', cells / 2, col_axis = 'taxon', type = 'float32')
y <- moxi_add_matrix(y, 'large', cells * 2^40, col_axis = 'taxon', type = 'integer')
# Three cells that are known, one of them a zero: stored without the others.
few <- cells
few[] <- NA
few[cbind(c(2, 50, 299), c(5, 3, 2))] <- c(1, 0, 7)
y <- moxi_add_matrix(y, 'few', few, col_axis = 'taxon', type = 'integer')
y$attributes$default <- 'counts'
y <- moxi_add_hierarchy(y, 'Genus', name = 'taxonomy', axis = 'taxon', attributes = list(source = 'SILVA'))
y <- moxi_add_tree(y, structure(class = 'phylo', list(
  edge = matrix(c(4L, 4L, 4L, 1L, 2L, 3L), ncol = 2), Nnode = 1L, tip.label = c('t1', 't2', 't3'),
  edge.length = c(0.5, 0.25, 1) )), name = 'phylogeny', axis = 'taxon', rooted = FALSE, attributes = list(method = 'made up'))
y$history      <- data.frame(step = c('filter', 'rarefy'), depth = c(NA, 1000L), stringsAsFactors = FALSE)
y$history_info <- list(depth = list(attributes = list(unit = 'reads')))

moxi_write(
  y, 'tests/full/expected/read_moxi_types.moxi',
  file_written = as.POSIXct('2026-12-22', tz = 'UTC'),
  file_writer  = 'mieco data-raw/expected/read_moxi.r' )


# Attributes of any name. ====

# (`Default`, `default_x` and `title 2` are none of the format's own keys.)
z <- moxi_new(
  matrix(c(3L, 0L, 1L, 4L,  0L, 7L, 2L, 5L,  6L, 1L, 0L, 2L), nrow = 4, dimnames = list(paste0('s', 1:4), c('t1', 't2', 't3'))),
  samples    = data.frame(row.names = paste0('s', 1:4), who = c('anna', 'ben', 'anna', 'ben'), 'Body Site' = c('gut', 'gut', 'skin', 'skin'), check.names = FALSE, stringsAsFactors = FALSE),
  attributes = structure(
    list('Any names', 'Room 12', 'no such matrix', 'nor this', 'nor the title', 6.5, 1:3, I('one'), TRUE, 'x', as.Date('2024-01-01')),
    names = c('title', 'Sampling Site', 'Default', 'default_x', 'title 2', 'pH (water)', 'a/b=[c]\\', ' ', 'lab:X:y', '1', intToUtf8(c(0x6E29, 0x5EA6))) ))
feature <- z$matrices[[1L]]$col_axis
z$axes$samples$attributes      <- list('Collected By' = 'A. B.')
z$axes$samples$field_info      <- list('Body Site' = list(attributes = list('Term List' = c('gut', 'skin'))))
z$axes[[feature]]$fields      <- data.frame(row.names = c('t1', 't2', 't3'), Genus = c('G1', 'G2', NA), stringsAsFactors = FALSE)
z$axes[[feature]]$attributes  <- list(Primers = 'V4')
z$matrices[[1L]]$attributes   <- c(z$matrices[[1L]]$attributes, list('Run By' = 'C. D.'))
z <- moxi_add_hierarchy(z, 'Genus', name = 'taxonomy', axis = feature, attributes = list('Made With' = 'by eye'))
z <- moxi_add_tree(z, structure(class = 'phylo', list(
  edge = matrix(c(4L, 4L, 4L, 1L, 2L, 3L), ncol = 2), Nnode = 1L, tip.label = c('t1', 't2', 't3'),
  edge.length = c(0.5, 0.25, 1) )), name = 'phylogeny', axis = feature, attributes = list('Drawn By' = 'E. F.'))

moxi_write(
  z, 'tests/full/expected/read_moxi_keys.moxi',
  file_written = as.POSIXct('2026-12-31', tz = 'UTC'),
  file_writer  = 'mieco data-raw/expected/read_moxi.r' )


# What the moxi package makes of the files. ====

files <- c(
  example = 'inst/extdata/example.moxi',
  edge    = 'tests/full/expected/read_moxi.moxi',
  types   = 'tests/full/expected/read_moxi_types.moxi',
  keys    = 'tests/full/expected/read_moxi_keys.moxi' )
stopifnot(identical(moxi_info(files[['types']])$matrices$implicit, c('zero', 'zero', 'zero', 'zero', 'missing')))
saveRDS(
  lapply(files, function (f) {
    x <- moxi_read(f)
    list(object = x, sparse = moxi_read(f, sparse = TRUE), lines = format(x, width = 80), narrow = format(x, width = 30))
  }),
  'tests/full/expected/read_moxi.rds', version = 2, compress = 'xz' )
