# (Build tier.)

# read_biom() and write_biom(), and the core's `.convert` and `.read_biom` that
# they and the command line call (src/core/moxi_read.c, moxi_write.c). moxi's own
# tests hold its BIOM code to the format, with a corpus and a fuzzer; here is what
# mieco makes of it. `mieco convert` is in test-cli_c.r.

file <- tempfile(fileext = '.biom')
put  <- function (...) writeLines(enc2utf8(c(...)), file, sep = '\n', useBytes = TRUE)
bad  <- function (text, ...) { put(...); expect_error(read_biom(file), text, class = 'mieco_input_error', fixed = TRUE) }
old  <- Sys.getenv('SOURCE_DATE_EPOCH', NA)
Sys.setenv(SOURCE_DATE_EPOCH = '1700000000')

x    <- mieco::ex_counts
int  <- x
storage.mode(int) <- 'integer'
tax  <- matrix(c('Bacteria', 'Bacteria', 'Archaea', 'Bacteria', 'Bacteria', 'Bacteria', 'P1', NA, 'P2', 'P1', 'P3', 'P3', NA, NA, 'G1', 'G2', NA, 'G3'), 6, 3,
               dimnames = list(colnames(x), c('Kingdom', 'Phylum', 'Genus')))
meta <- data.frame(
  ph = c(6.5, NA, 7, 7.25), n = c(3L, NA, 1L, 2L), site = c('gut', 'skin', NA, 'gut'), ok = c(TRUE, NA, FALSE, TRUE),
  row.names = rownames(x), stringsAsFactors = FALSE )

# --- there and back, in both forms -------------------------------------------
for (counts in list(x, int)) {
  expect_identical(write_biom(counts, file, meta, tax), file)
  b <- read_biom(file)
  expect_identical(class(b), c('moxi', 'mieco'))
  expect_identical(moxi_part(b, 'counts'), counts)
  expect_identical(moxi_part(b, 'data'), meta)
  expect_identical(moxi_part(b, 'taxonomy'), tax)
  expect_null(moxi_part(b, 'tree'))
  expect_identical(b$attributes, list())
  expect_null(b$sha256)

  # (A table of text has no metadata, and says by its cells what is an integer.)
  write_biom(b, file, format = 'table')
  b <- read_biom(file)
  expect_identical(moxi_part(b, 'counts'), int)
  expect_identical(moxi_part(b, 'taxonomy'), tax)
  expect_null(moxi_part(b, 'data'))
}
expect_identical(readLines(file)[2:3], c('#OTU ID\tSaliva\tGums\tNose\tStool\ttaxonomy', 'Streptococcus\t162\t793\t22\t1\tk__Bacteria; p__P1; g__'))

# The same bytes again, dated as the environment says.
write_biom(x, file, meta, tax)
one <- readLines(file)
write_biom(t(x), file, meta, tax, margin = 2)
expect_identical(readLines(file), one)
expect_true(all(c('"date": "2023-11-14T22:13:20",', paste0('"generated_by": "mieco ', utils::packageVersion('mieco'), '",')) %in% one))

# Fractions, missing cells, and every kind of table.
y <- x / 7
y[2, 3] <- NA
for (format in c('json', 'table')) {
  write_biom(y, file, format = format)
  expect_identical(moxi_part(read_biom(file), 'counts'), y)
}
if (requireNamespace('Matrix', quietly = TRUE)) {
  write_biom(Matrix::Matrix(x, sparse = TRUE), file)
  expect_identical(moxi_part(read_biom(file), 'counts'), x + 0)
  s <- read_biom(file, sparse = TRUE)
  expect_true(inherits(s$matrices$counts$values, if (sum(x != 0) * 12 < length(x) * 8) 'dgCMatrix' else 'matrix'))
}
trip <- structure(list(i = c(1L, 2L, 1L, 1L), j = c(1L, 1L, 2L, 1L), v = c(1, 5, 2, 3), nrow = 2L, ncol = 2L, dimnames = list(c('A', 'B'), c('F', 'G'))), class = 'simple_triplet_matrix')
write_biom(trip, file)
expect_identical(moxi_part(read_biom(file), 'counts'), matrix(c(4, 5, 2, 0), 2, dimnames = trip$dimnames))

# An object's own metadata and taxonomy, and others in their place.
m <- read_moxi(system.file('extdata', 'example.moxi', package = 'mieco'))
write_biom(m, file)
b <- read_biom(file)
expect_identical(moxi_part(b, 'counts'), moxi_part(m, 'counts'))
expect_identical(moxi_part(b, 'taxonomy'), moxi_part(m, 'taxonomy'))
expect_identical(names(moxi_part(b, 'data')), names(moxi_part(m, 'data')))
expect_equal(faith(m), faith(b, tree = m), check.attributes = FALSE)
write_biom(m, file, data = data.frame(day = 1:4), taxonomy = stats::setNames(rep('a;b', ncol(moxi_part(m, 'counts'))), colnames(moxi_part(m, 'counts'))))
b <- read_biom(file)
expect_identical(moxi_part(b, 'data')$day, 1:4)
expect_identical(unique(moxi_part(b, 'taxonomy')[, 2]), 'b')
expect_equal(as.vector(count_rollup(b, 'Rank1')), as.vector(rowSums(moxi_part(m, 'counts'))))

# What mieco's functions take from one.
write_biom(x, file, meta, tax)
b <- read_biom(file)
expect_identical(as.vector(shannon(b)), as.vector(shannon(x)))
expect_identical(as.vector(count_rollup(b, 'Phylum')), as.vector(count_rollup(x, stats::setNames(tax[, 'Phylum'], rownames(tax)))))
expect_identical(suppressWarnings(permanova(bray(b), ~ site, data = b, permutations = 9))$statistic, suppressWarnings(permanova(bray(x), ~ site, data = meta, permutations = 9))$statistic)

# --- what is read ------------------------------------------------------------
# Comments, blank lines, CRLF, a byte order mark, an old header; a taxonomy by any
# of its names; numbers that are written as integers, or aren't.
put('\ufeff# a comment\r', '\r', '#OTUID\tS1\tS2\tConsensus Lineage\r', 'F1\t1\t2.0\tk__A; p__\r', '\r', 'F2\tNA\t1e3\tUnassigned\r')
b <- read_biom(file)
expect_identical(moxi_part(b, 'counts'), matrix(c(1, 2, NA, 1000), 2, dimnames = list(c('S1', 'S2'), c('F1', 'F2'))))
expect_identical(unname(moxi_part(b, 'taxonomy')[, 1]), c('A', NA))
put('#OTU ID\tS1\tS2', 'F1\t1\t2')
expect_identical(moxi_part(read_biom(file), 'counts'), matrix(1:2, 2, dimnames = list(c('S1', 'S2'), 'F1')))
put('#OTU ID\tS1\tS2', 'F1\t\tNaN')
expect_true(all(is.na(moxi_part(read_biom(file), 'counts')) & !is.nan(moxi_part(read_biom(file), 'counts'))))
json <- function (data = '[[0,1,5]]', rows = '[{"id":"F1","metadata":null}]', type = 'int', shape = '[1,2]')
  paste0('{"matrix_type":"sparse","matrix_element_type":"', type, '","shape":', shape, ',"data":', data, ',"rows":', rows, ',"columns":[{"id":"S1","metadata":null},{"id":"S\\u00e9","metadata":null}]}')
put(json())
expect_identical(moxi_part(read_biom(file), 'counts'), matrix(c(0L, 5L), 2, dimnames = list(c('S1', 'S\u00e9'), 'F1')))
put(json('[[0,1,5.5]]', type = 'float'))
expect_identical(moxi_part(read_biom(file), 'counts')[[2]], 5.5)

# Names of metadata that differ in letter case alone, or that a rank has: the later gets a number, and that is said.
case <- paste0(
  '{"matrix_type":"dense","matrix_element_type":"int","shape":[2,2],"data":[[1,2],[3,4]],',
  '"rows":[{"id":"F1","metadata":{"taxonomy":["k__A","p__B"],"phylum":1}},{"id":"F2","metadata":{"taxonomy":["k__A","p__C"],"phylum":2}}],',
  '"columns":[{"id":"S1","metadata":{"Site":"a","site":1,"SITE":3}},{"id":"S2","metadata":{"Site":"b","site":2,"SITE":4}}]}')
put(case)
expect_warning(read_biom(file), paste0(
  'columns of metadata were renamed, as letter case at most tells the name from that of another or of a rank of the taxonomy: ',
  "'phylum' is 'phylum_1', 'site' is 'site_1', 'SITE' is 'SITE_2'."), fixed = TRUE)
b <- suppressWarnings(read_biom(file))
expect_identical(sample_data(b), data.frame(row.names = c('S1', 'S2'), Site = c('a', 'b'), site_1 = 1:2, SITE_2 = 3:4, stringsAsFactors = FALSE))
expect_identical(unname(moxi_part(b, 'taxonomy')), matrix(c('A', 'A', 'B', 'C'), 2L))
expect_identical(as.vector(b$axes$features$fields$phylum_1), 1:2)
# Numbers are no taxonomy, whatever they are called.
put(json(rows = '[{"id":"F1","metadata":{"taxon":562}}]'))
expect_silent(b <- read_biom(file))
expect_null(moxi_part(b, 'taxonomy'))
expect_identical(as.vector(b$axes$features$fields$taxon), 562L)

# No features is a table; no function has a use for it.
put('#OTU ID\tS1\tS2')
expect_identical(dim(moxi_part(read_biom(file), 'counts')), c(2L, 0L))
expect_error(shannon(read_biom(file)), 'at least one sample and one feature', class = 'mieco_input_error')

# Gzipped, by its content alone.
gz <- paste0(file, '.gz')
write_biom(x, gz, taxonomy = tax)
expect_identical(readBin(gz, 'raw', 2L), as.raw(c(0x1F, 0x8B)))
file.rename(gz, file)
expect_identical(moxi_part(read_biom(file), 'taxonomy'), tax)

# --- what is refused ---------------------------------------------------------
bad('has two samples with the name "S1"', '#OTU ID\tS1\tS1', 'F1\t1\t2')
bad('has two features with the name "F1"', '#OTU ID\tS1\tS2', 'F1\t1\t2', 'F1\t1\t2')
bad('line 3: \'x\' is not a number (column \'S2\')', '# made up', '#OTU ID\tS1\tS2', 'F1\t1\tx')
bad('has no list of `rows`', '{"a":1}')
bad('can\'t be read as a BIOM table', json('[[0,7,1]]'))
bad('can\'t be read as a BIOM table', json(shape = '[4000000000,2]'))
bad('can\'t be read as a BIOM table', '{"rows":')
bad('can\'t be read as a BIOM table', '')
writeBin(as.raw(c(0x89, 0x48, 0x44, 0x46, 0x0D, 0x0A, 0x1A, 0x0A, 0, 1)), file)
expect_error(read_biom(file), 'biom convert --to-json', class = 'mieco_input_error')
writeBin(as.raw(c(0x23, 0x4F, 0, 1)), file)
expect_error(read_biom(file), 'is not a text file', class = 'mieco_input_error')
expect_error(read_biom(system.file('extdata', 'example.moxi', package = 'mieco')), 'read it with read_moxi()', class = 'mieco_input_error', fixed = TRUE)
expect_error(read_biom('no such file'), 'There is no file', class = 'mieco_input_error')
expect_error(write_biom(x, 1), '`file` must be the name of a file', class = 'mieco_input_error')
expect_error(write_biom(x, file, format = 'hdf5'), '`format` must be', class = 'mieco_input_error')
expect_error(write_biom(x, file, data = 1:4), '`data` must be a data frame', class = 'mieco_input_error')
expect_error(write_biom(x, file, data = data.frame(a = 1:3)), '`data` has no row names, and 3 rows for 4 samples', class = 'mieco_input_error')
expect_error(write_biom(`rownames<-`(x, c('a', 'b', 'a', 'c')), file), 'has two samples with the name "a"', class = 'mieco_input_error')
expect_error(write_biom(`rownames<-`(x, c('a', 'b', 'c\td', 'c')), file, format = 'table'), 'can\'t be written as a BIOM file', class = 'mieco_input_error')
expect_error(write_biom(x, file.path(file, 'no', 'folder.biom')), 'There is no folder', class = 'mieco_input_error')

# --- columns that a file has a type for, and one that it hasn't --------------
f    <- factor(c('b', 'a', NA, 'b'), levels = c('b', 'a', 'c'))
more <- data.frame(f = f, o = factor(c('lo', 'hi', 'lo', 'lo'), c('lo', 'hi'), ordered = TRUE), day = as.Date(c('2020-02-29', NA, '1969-12-31', '1970-01-01')),
                   half = as.Date(0.5 + 0:3, origin = '1970-01-01'), at = as.POSIXct(c(0.25, 1e9, NA, -5), origin = '1970-01-01', tz = 'UTC'), row.names = rownames(x))
more$tags <- list(c('a', 'b'), NULL, character(0), 'c')
more$mix  <- list(1, 'a', NULL, 2)
to   <- tempfile(fileext = '.moxi')
expect_warning(mieco:::biom_convert(list(counts = x, margin = 1L, data = more, tree = mieco::ex_tree, taxonomy = tax), 'moxi', to), '"mix" was left out')
m <- read_moxi(to)
d <- moxi_part(m, 'data')
expect_identical(names(d), c('f', 'o', 'day', 'half', 'at', 'tags'))
expect_identical(d$f, f)
expect_identical(d$o, more$o)
expect_identical(d$day, more$day)
expect_identical(as.numeric(d$half), 0.5 + 0:3)
expect_equal(as.numeric(d$at), c(0.25, 1e9, NA, -5))
expect_identical(d$tags, list(c('a', 'b'), NULL, character(0), 'c'))
expect_equal(faith(m), faith(x, tree = mieco::ex_tree), check.attributes = FALSE, tolerance = 1e-14)
expect_identical(m$attributes$file_written, as.POSIXct(1.7e9, origin = '1970-01-01', tz = 'UTC'))
expect_identical(m$attributes$file_writer, paste0('mieco ', utils::packageVersion('mieco'), ' (moxi-c 0.10.0)'))
expect_identical(m$matrices$counts$attributes$value_type, 'count')

# A tree with tips that the table lacks, inner names, a root of three branches and
# one with a length; and one that is none.
tr <- read_tree('((Streptococcus:1,Extra:2)in:0.5,Nose:1,(Bacteroides:1,Corynebacterium:2,Haemophilus:0.25,(Propionibacterium:1,Staphylococcus:1):1):2);')
mieco:::biom_convert(list(counts = x, margin = 1L, tree = tr), 'moxi', to)
m <- read_moxi(to)
expect_false(m$trees$phylogeny$rooted)
expect_identical(sort(moxi_part(m, 'tree')$tip.label), sort(tr$tip.label))
expect_identical(dim(moxi_part(m, 'counts')), dim(x))
expect_equal(as.vector(suppressWarnings(faith(m))), as.vector(suppressWarnings(faith(x, tree = tr))), tolerance = 1e-14)
broken <- tr
broken$edge[1, 2] <- broken$edge[2, 2]
expect_error(mieco:::biom_convert(list(counts = x, margin = 1L, tree = broken), 'moxi', to), 'its edges don\'t join all of its nodes', class = 'mieco_input_error')

if (is.na(old)) Sys.unsetenv('SOURCE_DATE_EPOCH') else Sys.setenv(SOURCE_DATE_EPOCH = old)
unlink(c(file, to))
