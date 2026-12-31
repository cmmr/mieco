# (Build tier. The validation tier's tests/full/validation/test-cli.r has the rest.)

# The command-line program (R/cli.r and its files; the contract is
# plans/cli.md), run in this process by mieco_cli(), and once as a program.

source('../schema_probes.r', local = TRUE)
source('../cli_probes.r', local = TRUE)

cli_dir <- tempfile('cli')
dir.create(cli_dir)
cli_old <- setwd(cli_dir)

fx   <- cli_fixtures()
# (Opened as bytes: by its name, Windows would write each '\n' as '\r\n',
# and the line that ends with a '\r' of its own would end with two.)
put  <- function (file, ...) {
  con <- file(file, 'wb')
  on.exit(close(con))
  writeLines(enc2utf8(c(...)), con, sep = '\n', useBytes = TRUE)
}
tsv  <- function (x, file) put(file, sub('\n$', '', cli_table_text(id_frame(x, 'id'))))
said <- function (r, text) expect_true(any(grepl(text, r$said, fixed = TRUE)), info = paste(c(text, r$said), collapse = ' | '))
# A command that fails, with its status and what it says.
fails <- function (status, text, ...) {
  r <- cli_try(...)
  expect_identical(r$status, status, info = paste(c(...), collapse = ' '))
  expect_identical(r$out, character(0))
  said(r, text)
}
runs <- function (...) {
  r <- cli_try(...)
  expect_identical(r$status, 0L, info = paste(c(..., r$said), collapse = ' '))
  r
}
tsv(t(fx$counts), 'counts.tsv')
tsv(fx$counts, 'rows.tsv')
tsv(fx$meta, 'meta.tsv')


#------------------------------------------------------------------------------
# JSON: numbers exactly, and nothing that RFC 8259 doesn't allow.
#------------------------------------------------------------------------------
local({
  x <- c(0.1, 1/3, pi * 1e-300, 5e-324, 1.7976931348623157e308, 1e15, 123456789, -0.3, 2^53 + 2, 100)
  expect_identical(strtod(number_text(x)), x)
  expect_identical(number_text(c(0.1, 1/3, 100, 1e15, NA, NaN, Inf, -Inf)),
                   c('0.1', '0.3333333333333333', '100', '1e+15', 'NA', 'NaN', 'Inf', '-Inf'))
  expect_identical(number_text(0.1 + 0.2), '0.30000000000000004')
  expect_identical(strtod(strrep('9', 120)), as.numeric(strrep('9', 120)))
  expect_identical(strtod(character(0)), numeric(0))

  s <- c('a"b\\c', '\n\t\r\b\f\001', paste0(intToUtf8(233), intToUtf8(128512)), NA, '')
  expect_identical(json_string(s), c('"a\\"b\\\\c"', '"\\n\\t\\r\\b\\f\\u0001"', paste0('"', s[[3]], '"'), 'null', '""'))
  expect_identical(json_parse(paste0('[', paste(json_string(s), collapse = ', '), ']')), s)
  if (l10n_info()[['UTF-8']]) expect_error(json_string('\xff'), 'not valid UTF-8')
  expect_identical(json_parse('"\\u00e9\\ud83d\\ude00\\/"'), paste0(intToUtf8(233), intToUtf8(128512), '/'))

  v <- list(a = 1, b = c(1, 2), c = I('x'), d = NULL, e = list(), f = stats::setNames(list(), character(0)),
            g = list(list(k = TRUE), 'z'), h = factor('u'), i = c(NA, Inf))
  expect_identical(json_text(v), '{"a":1,"b":[1,2],"c":["x"],"d":null,"e":[],"f":{},"g":[{"k":true},"z"],"h":"u","i":[null,"Inf"]}')
  expect_identical(json_parse(json_text(v, indent = TRUE)), json_parse(json_text(v)))
  expect_identical(json_parse(' {"a": [true, null], "b": [null], "c": [1, "NaN", null], "d": [[1], []]} '),
                   list(a = c(TRUE, NA), b = NA, c = list(1, 'NaN', NULL), d = list(1, list())))
  expect_error(json_text(quote(a)), 'no JSON form')

  bad <- c('', ' ', '{', '[1,]', '[1 2]', '[,1]', '[:]', '{"a":1,"a":2}', '{"a" 1}', '{"a":1,}', '{a:1}', '{"a":1 "b":2}', '01', '[1.]', '+1', '[01]',
           '"abc', '["a\nb"]', '[1]]', '[[1] 2]', '[[1],2', "'a'", 'nul', '"\\x"', '"\\ud83d"', '"\\u0000"', '"a" "b"', '[tru]', '[""x"]')
  for (b in bad) expect_error(json_parse(b), 'is not valid JSON', class = 'mieco_input_error', info = b)
  expect_error(json_parse('\xff'), 'not UTF-8')
  expect_error(json_parse(paste0('[', strrep('x', 50), ']')), 'x...', fixed = TRUE)
})


#------------------------------------------------------------------------------
# Nodes: an R object in a result file comes back as it was.
#------------------------------------------------------------------------------
node_trip <- function (x) {
  file <- tempfile(fileext = '.moxi')
  on.exit(unlink(file))
  cli_result_write(x, list(mieco_call = 1, fn = 'none'), file)
  r <- cli_result_read(file, 'x')
  expect_identical(r$call, list(mieco_call = 1, fn = 'none'))
  r$value
}
local({
  f <- ~ a + `b c`
  attr(f, '.Environment') <- globalenv()
  long <- c(seq(0, 1, length.out = 1501), NA, NaN, Inf, -Inf)
  whole <- as.double(1:1500)
  xs <- list(
    NULL, 1L, c(a = 1.5, b = NA), c(NaN, Inf, 1), c(Inf, NaN), c(TRUE, NA), NA_character_, character(0), list(), integer(0), numeric(0),
    matrix(1:4, 2, dimnames = list(NULL, c('x', 'y'))), matrix(1:4, 2, dimnames = list(r = c('a', 'b'), c = NULL)),
    matrix(1:4, 2, dimnames = list(r = NULL, c = NULL)),
    factor(c('b', NA, 'a'), levels = c('b', 'a')), data.frame(x = 1:3, y = c('a', 'b', NA), stringsAsFactors = FALSE),
    data.frame(x = 1:3)[2, , drop = FALSE], data.frame(row.names = 'r', x = 1), data.frame(), list(a = NULL, b = list(1, 'z')),
    structure(1:2, note = list(k = 'v')), f, quote(g(x, 'a  b')), quote(x), long, whole, long[1:1001], long[1:1002] )
  for (i in seq_along(xs)) expect_identical(node_trip(xs[[i]]), xs[[i]], info = i)
  # NA and NaN are told apart, and a zero keeps its sign.
  expect_identical(is.nan(node_trip(long)[1502:1503]), c(FALSE, TRUE))
  expect_identical(1 / node_trip(c(0, -0)), c(Inf, -Inf))
  for (x in list(sum, globalenv(), expression(a), 1i)) expect_error(node_trip(x), 'A result file can\'t hold', class = 'mieco_cli_unsupported')

  # What is no result, or is damaged.
  dir <- tempfile('nodes')
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  file <- function (name, bytes) { path <- file.path(dir, name); writeBin(bytes, path); path }
  cli_result_write(1:3, list(fn = 'none'), good <- file.path(dir, 'good.moxi'))
  bytes <- readBin(good, 'raw', file.size(good))
  expect_error(cli_result_read(file('cut.moxi', bytes[1:900]), 'x'), 'moxi file', class = 'mieco_input_error')
  expect_null(cli_result_read(system.file('extdata', 'example.moxi', package = 'mieco'), 'x'))
})


#------------------------------------------------------------------------------
# Words to flags, and flags to values.
#------------------------------------------------------------------------------
local({
  f <- cli_flags(c('--n-axes', '2', '--x=--odd=1', '--y=', '--z', 'a b', '-1', '--on'))
  expect_identical(vapply(f, `[[`, '', 'name'), c('n_axes', 'x', 'y', 'z', 'on'))
  expect_identical(lapply(f, `[[`, 'values'), list('2', '--odd=1', '', c('a b', '-1'), character(0)))
  expect_error(cli_flags(c('--', 'a')), 'not a flag')
  expect_error(cli_flags('word'), 'as `--name value`', fixed = TRUE)

  val <- function (fn, name, ..., sel = NULL) cli_value(name, cli_specs(fn, sel)[[name]], c(...))
  expect_identical(val('pcoa', 'n_axes', '3')$value, 3)
  expect_identical(val('permanova', 'pairwise')$value, TRUE)
  expect_identical(val('permanova', 'pairwise', 'False')$value, FALSE)
  expect_identical(val('permanova', 'formula', '~ a')$value, '~ a')
  expect_identical(val('permanova', 'groups', '@@home')$value, '@home')
  expect_identical(val('permanova', 'groups', '@home.tsv::x')$input, list(file = 'home.tsv', part = 'x'))
  expect_identical(val('permanova', 'dm', '@d.json')$input, list(file = 'd.json'))
  expect_identical(val('permanova', 'dm', 'a::b::c')$input, list(file = 'a::b', part = 'c'))
  expect_identical(val('permanova', 'by', 'two')$value, 'two')
  expect_identical(val('plot_scatter', 'legend', 'false')$value, FALSE)
  expect_identical(val('plot_scatter', 'legend', 'bottom')$value, 'bottom')
  expect_identical(val('tsne', 'perplexity', 'auto')$value, 'auto')
  expect_identical(val('alpha_lm', 'at', 'age=30', 'ph=6', 'ph=7')$value, list(age = 30, ph = c(6, 7)))
  expect_identical(val('varpart', 'sets', 'env=ph', 'env=temp', 'space=~ x + y')$value, list(env = I(c('ph', 'temp')), space = I('~ x + y')))
  expect_identical(val('diablo', 'n_features', 'a=5', 'b=5')$value, list(a = 5, b = 5))
  expect_identical(val('diablo', 'n_features', '5', '6')$value, c(5, 6))
  expect_identical(val('plot_abundance', 'n_features', 'F1', 'F2')$value, c('F1', 'F2'))
  expect_identical(val('plot_composition', 'col', 'Other=black', 'F1=#ff0000')$value, list(Other = 'black', F1 = '#ff0000'))
  expect_identical(val('plot_composition', 'col', 'black', 'red')$value, c('black', 'red'))
  expect_identical(val('plot_ternary', 'parts', 'a=F1', 'b=F2', 'a=12')$value, list(a = c('F1', '12'), b = 'F2'))
  expect_identical(val('diablo', 'counts', 'a=a.tsv', 'b=b.moxi::16s')$input, list(tables = list(a = list(file = 'a.tsv'), b = list(file = 'b.moxi', part = '16s'))))
  expect_identical(val('assoc_network_compare', 'network_args', 'k=true', 'm=x')$value, list(k = TRUE, m = 'x'))
  expect_identical(names(cli_specs('da_test', 'linda'))[1:3], c('counts', 'test', 'groups'))
  expect_true('corr_cut' %in% names(cli_specs('da_test', 'linda')) && !'corr_cut' %in% names(cli_specs('da_test', 'nope')))
  expect_error(val('pcoa', 'n_axes'), '--n_axes needs a value')
  expect_error(val('permanova', 'groups', '@a.tsv', 'b'), 'not both')
  expect_error(val('diablo', 'counts', 'a.tsv'), 'has no name')
  expect_error(val('diablo', 'counts', 'a=a.tsv', 'a=b.tsv'), 'names "a" twice')
  expect_error(val('permanova', 'dm', ''), 'name of a file is empty')
})


#------------------------------------------------------------------------------
# Files: the rules of plans/cli.md for tables of text.
#------------------------------------------------------------------------------
local({
  meta <- function (..., opts = list()) { put('m.tsv', ...); cli_read(c(list(file = 'm.tsv'), opts), 'metadata', 'data') }
  m <- meta('# a comment', 'id\tn\tx\tl\tc\te\tq\t"Body ""Site"""',
            'S1\t1\t1.5\tTRUE\ta\t\t"a b"\t1e3', 'S2\tNA\t.5\tFalse\tNA\t\tb\t2\r', '', 'S3\t-3\tInf\ttrue\t1\t\t"\t3')
  expect_identical(m, data.frame(
    row.names = c('S1', 'S2', 'S3'), stringsAsFactors = FALSE, check.names = FALSE,
    n = c(1L, NA, -3L), x = c(1.5, 0.5, Inf), l = c(TRUE, FALSE, TRUE), c = c('a', NA, '1'), e = NA_character_, q = c('a b', 'b', '"'),
    'Body "Site"' = c(1000, 2, 3) ))
  m <- meta('#SampleID\tyear\tdose\tph', '#q2:types\tcategorical\tnumeric\t', 'S1\t10\tND\t7', 'S2\t9\t2\t', opts = list(missing = 'ND'))
  expect_identical(m, data.frame(row.names = c('S1', 'S2'), year = factor(c('10', '9'), levels = c('9', '10')), dose = c(NA, 2L), ph = c(7L, NA)))
  # R's own header, one field short; and types that are given.
  m <- meta('a\tb\tc', 'S1\t1\t2\tx', 'S2\t3\t4\ty', opts = list(categorical = 'a', levels = list(c = c('y', 'x')), numeric = 'b'))
  expect_identical(m, data.frame(row.names = c('S1', 'S2'), a = factor(c('1', '3')), b = c(2L, 4L), c = factor(c('x', 'y'), levels = c('y', 'x'))))
  expect_identical(meta('id\ta', 'S1\t9999999999')$a, 9999999999)
  expect_error(meta('id\ta', 'S1\tx', opts = list(numeric = 'a')), 'say so with --data.missing')
  expect_error(meta('id\ta', 'S1\tx', opts = list(numeric = 'b')), 'has no column "b"')
  expect_error(meta('id\ta', 'S1\tx', opts = list(levels = list(a = 'y'))), 'not among the levels')

  bad <- function (text, ...) expect_error(meta(...), text, class = 'mieco_input_error', fixed = TRUE)
  bad('is empty', '')
  bad('has a header and no rows', 'id\ta')
  bad('is it separated by tabs?', 'id,a', 'S1,2')
  bad('has 2 fields in line 4, but 3 in line 2', 'id\ta\tb', 'S1\t1\t2', '', 'S2\t1')
  bad('has 2 fields in line 2, but 4 in its header', 'id\ta\tb\tc', 'S1\t1')
  bad('has two rows with the id "S1"', 'id\ta', 'S1\t1', 'S1\t2')
  bad('has two columns with the name "a"', 'id\ta\ta', 'S1\t1\t2')
  bad('has rows without an id', 'id\ta', '\t1')
  bad('has columns without a name', 'id\ta\t', 'S1\t1\t2')

  read <- function (wants, ..., samples = NULL) { put('t.tsv', ...); cli_read(list(file = 't.tsv', samples = samples), wants, 'x') }
  # Integers when all of the table is. A table of counts comes with its
  # samples in rows, from either side.
  sides <- function (m, side) structure(m, side = side)
  tab   <- c('id\ta\tb', 'x\t1\t0', 'y\t3\t4')
  xy    <- matrix(c(1L, 3L, 0L, 4L), 2, dimnames = list(c('x', 'y'), c('a', 'b')))
  expect_identical(read('counts', tab), sides(t(xy), 'columns'))
  expect_identical(read('counts', tab, samples = 'columns'), sides(t(xy), 'columns'))
  expect_identical(read('counts', tab, samples = 'rows'), sides(xy, 'rows'))
  expect_identical(read('matrix', tab), xy)
  expect_identical(read('counts', 'id\ta', 'x\t1.0'), sides(matrix(1, 1, dimnames = list('a', 'x')), 'columns'))
  expect_error(read('counts', 'id\ta\tb', 'S1\t1\t0', 'S2\t3\tx'), 'has "x", which is not a number, in column "b" of "S2"')
  # BIOM's text, with its taxonomy: the header says where the samples are.
  biom <- c('# Constructed from biom file', '#OTU ID\tS1\tS2\ttaxonomy', 'F1\t1\t2\tk__B; p__F')
  b    <- read('counts', biom)
  expect_identical(moxi_part(b, 'counts'), matrix(1:2, 2, dimnames = list(c('S1', 'S2'), 'F1')))
  expect_identical(moxi_part(b, 'taxonomy'), matrix(c('B', 'F'), 1, dimnames = list('F1', c('Kingdom', 'Phylum'))))
  expect_identical(attr(b, 'side'), 'columns')
  # (Not the whole of it: it carries the second at which it was made.)
  b2 <- read('counts', biom, samples = 'columns')
  for (part in c('counts', 'taxonomy')) expect_identical(moxi_part(b2, part), moxi_part(b, part))
  expect_identical(attr(b2, 'side'), attr(b, 'side'))
  expect_error(read('counts', biom, samples = 'rows'), 'leave out --samples rows', class = 'mieco_input_error')
  # Counts or an ordination, which --out writes with "sample" first.
  expect_error(read(c('counts', 'ordination'), 'sample\tPC1\tPC2', 'S1\t1\t0'), 'say where its samples are', class = 'mieco_input_error')
  expect_identical(attr(read(c('counts', 'ordination'), 'sample\tPC1\tPC2', 'S1\t1\t0', samples = 'rows'), 'side'), 'rows')
  expect_identical(attr(read(c('counts', 'ordination'), tab), 'side'), 'columns')

  # Distances: square, or a row per pair.
  d <- structure(c(0.1, 0.2, 0.3), Size = 3L, Labels = c('a', 'b', 'c'), Diag = FALSE, Upper = FALSE, class = 'dist')
  sq <- c('\tc\ta\tb', 'a\t0.2\t0\t0.1', 'b\t0.3\t0.1\t0', 'c\t0\t0.2\t0.3')
  expect_identical(read('dist', sq), d)
  expect_identical(read(c('counts', 'dist'), sq), d)
  expect_identical(read(c('counts', 'dist'), c('item1\titem2\tb', 'a\tb\t0.5')), structure(0.5, Size = 2L, Labels = c('a', 'b'), Diag = FALSE, Upper = FALSE, class = 'dist'))
  pr <- c('item1\titem2\tbray\tp', 'a\tb\t0.1\t1', 'a\tc\t0.2\t1', 'c\tb\t0.3\t1')
  put('p.tsv', pr)
  expect_identical(cli_read(list(file = 'p.tsv', part = 'bray'), 'dist', 'x'), d)
  expect_error(cli_read(list(file = 'p.tsv'), 'dist', 'x'), 'name one of them, as in "p.tsv::p"')
  expect_identical(read('dist', sub('\t[1p]$', '', pr)), d)
  expect_error(read('dist', sub('\t[1p]$', '', pr)[-2]), 'every pair of its 3 items')
  expect_error(read('dist', '\ta\tb', 'a\t0\t1', 'c\t1\t0'), 'different names')
  expect_error(read('dist', '\ta\tb', 'a\t1\t1', 'b\t1\t0'), 'its diagonal is not 0')
  expect_error(read('dist', '\ta\tb', 'a\t0\t1', 'b\t2\t0'), 'it is not symmetric')

  # Values per sample; a table of mixed columns where one will do.
  expect_identical(read('values', 'id\tv', 'S1\tx', 'S2\ty'), c(S1 = 'x', S2 = 'y'))
  expect_error(read('values', 'id\tv\tw', 'S1\tx\ty'), 'name the column to use, as in "@t.tsv::v"')
  expect_identical(cli_read(list(file = 't.tsv', part = 'w'), 'values', 'x'), c(S1 = 'y'))
  expect_error(cli_read(list(file = 't.tsv', part = 'z'), 'values', 'x'), 'has no column "z"')
  expect_identical(read(c('columns', 'table'), 'id\tv\tw', 'S1\tx\t2'), data.frame(row.names = 'S1', v = 'x', w = 2L, stringsAsFactors = FALSE))
  expect_identical(read(c('columns', 'table'), 'id\tw', 'S1\t2'), matrix(2L, 1, dimnames = list('S1', 'w')))

  # What a file is comes from what it holds, gzipped or not.
  moxi <- system.file('extdata', 'example.moxi', package = 'mieco')
  file.copy(moxi, 'x.dat')
  expect_true(inherits(cli_read(list(file = 'x.dat'), 'counts', 'counts'), 'moxi'))
  expect_error(cli_read(list(file = 'x.dat', part = 'zz'), 'counts', 'counts'), '`counts` has no matrix "zz"', fixed = TRUE)
  expect_error(cli_read(list(file = 'x.dat'), 'dist', 'dm'), 'moxi file, which this argument doesn\'t take')
  expect_error(cli_read(list(file = 'x.dat', numeric = 'a'), 'metadata', 'data'), 'its columns have their types')
  put('t.nwk', "((A_1:1,'B 2':2)n:0.5,C:3);")
  expect_identical(cli_read(list(file = 't.nwk'), 'tree', 'tree')$tip.label, c('A 1', 'B 2', 'C'))
  expect_identical(cli_read(list(file = 't.nwk', underscores = TRUE), 'tree', 'tree')$tip.label, c('A_1', 'B 2', 'C'))
  expect_error(cli_read(list(file = 't.nwk'), 'counts', 'counts'), 'looks like a Newick tree')
  put('bad.nwk', '((A:1,B:2);')
  expect_error(cli_read(list(file = 'bad.nwk'), 'tree', 'tree'), 'can\'t be read as a tree')
  expect_error(cli_read(list(file = 'm.tsv'), 'tree', 'tree'), 'is not a Newick tree')
  expect_error(cli_read(list(file = 'm.tsv'), 'result', 'x'), 'is not a result file')
  expect_error(cli_read(list(file = 'none'), 'result', 'x'), 'there is no file "none"')
  con <- gzfile('t.gz', 'wb'); writeBin(c(as.raw(c(0xEF, 0xBB, 0xBF)), charToRaw('id\ta\nS1\t5\n')), con); close(con)
  expect_identical(cli_read(list(file = 't.gz'), 'matrix', 'x'), matrix(5L, 1, dimnames = list('S1', 'a')))
  writeBin(as.raw(c(0x61, 0, 0x62)), 'zero.tsv')
  expect_error(cli_read(list(file = 'zero.tsv'), 'counts', 'x'), 'is not a text file')
  writeBin(as.raw(c(0x61, 0xff, 0x62)), 'latin.tsv')
  expect_error(cli_read(list(file = 'latin.tsv'), 'counts', 'x'), 'is not in UTF-8')
  file.create('empty')
  expect_error(cli_read(list(file = 'empty'), 'counts', 'x'), 'is empty')

  # ... and what it is not: a gzipped file is whole or it is refused, whatever
  # comes before the damage.
  gz <- readBin('t.gz', 'raw', 1000L)
  for (b in list(gz[1:20], utils::head(gz, -8L), utils::head(gz, -1L), replace(gz, length(gz) - 6L, xor(gz[[length(gz) - 6L]], as.raw(1))), c(gz, gz[1:15]))) {
    writeBin(b, 'cut.gz')
    expect_error(cli_read(list(file = 'cut.gz'), 'matrix', 'x'), 'is gzipped, and damaged or not complete', class = 'mieco_input_error')
  }
  writeBin(c(gz, as.raw(c(0, 0))), 'more.gz')
  expect_identical(cli_read(list(file = 'more.gz'), 'matrix', 'x'), matrix(5L, 1, dimnames = list('S1', 'a')))
  con <- bzfile('t.bz2', 'wb'); writeBin(charToRaw('id\ta\nS1\t5\n'), con); close(con)
  expect_error(cli_read(list(file = 't.bz2'), 'matrix', 'x'), 'by another program than gzip')
  con <- gzfile('m.gz', 'wb'); writeBin(readBin(moxi, 'raw', file.size(moxi)), con); close(con)
  expect_identical(cli_read(list(file = 'm.gz'), 'counts', 'counts'), read_moxi(moxi))
  con <- gzfile('m.gz', 'wb'); writeBin(readBin(moxi, 'raw', 1000L), con); close(con)
  expect_error(cli_read(list(file = 'm.gz'), 'counts', 'counts'), 'Can\'t read `counts` ("m.gz")', fixed = TRUE)

  # A last column that is a taxonomy, whatever the header is, is no sample. (It
  # can be a feature.)
  tax <- c('id\tS1\tTaxonomy', 'F1\t1\tk__A')
  one <- matrix(1L, 1L, dimnames = list('S1', 'F1'))
  expect_identical(read('counts', tax), sides(one, 'columns'))
  expect_identical(read('counts', tax, samples = 'columns'), sides(one, 'columns'))
  expect_identical(read('counts', 'id\tS1\tconsensus lineage', 'F1\t1\t5'), sides(one, 'columns'))
  expect_identical(read('counts', 'id\ttaxonomy\tS1', 'F1\t5\t1'), sides(matrix(c(5L, 1L), 2L, dimnames = list(c('taxonomy', 'S1'), 'F1')), 'columns'))
  expect_identical(read('counts', 'id\tF1\ttaxonomy', 'S1\t1\t5', samples = 'rows'), sides(matrix(c(1L, 5L), 1L, dimnames = list('S1', c('F1', 'taxonomy'))), 'rows'))
  expect_error(read('counts', tax, samples = 'rows'), 'has text in its last column, "Taxonomy", where --samples rows says.*"k__A" of "F1".*leave out --samples rows', class = 'mieco_input_error')
  expect_error(read('counts', 'id\ttaxonomy', 'F1\tk__A'), 'has no column but its taxonomy, "taxonomy"', class = 'mieco_input_error')
  expect_error(read('matrix', tax), 'which is not a number, in column "Taxonomy"')

  # Items that are called as the first column would be.
  d <- structure(1:3 / 4, Size = 3L, Labels = c('id', 'x', 'feature'), Diag = FALSE, Upper = FALSE, class = 'dist')
  expect_identical(names(cli_table(d, 'matrix')), c('', 'id', 'x', 'feature'))
  expect_identical(names(cli_table(new_mieco(matrix(1, 1, 2, dimnames = list('feature', c('sample', 'b'))), 'table', title = 'x'))), c('feature', 'feature'))

  # A cell of several values, in a table.
  expect_identical(cli_table_text(data.frame(a = I(list(1:2, 'x')), b = c('t\tb', NA), c = c(NA, 0.1), stringsAsFactors = FALSE)),
                   c('a\tb\tc\n', '1;2\tt b\tNA\n', 'x\tNA\t0.1\n'))

  # The metadata of the samples that the call has.
  d <- data.frame(row.names = c('a', 'b', 'c'), g = 1:3)
  m <- matrix(1, 2, 2, dimnames = list(c('c', 'a'), c('x', 'y')))
  expect_identical(cli_samples(list(data = d, x = m)), d[c('c', 'a'), , drop = FALSE])
  expect_identical(cli_samples(list(data = d, y = d, x = c(b = 1))), d['b', , drop = FALSE])
  expect_identical(cli_samples(list(data = d, x = m[0, ])), d)
  expect_null(cli_samples(list(x = m)))

  # Trees are written so that every reader gives their names back.
  tr <- read_tree("((A_1:1,'it''s':0.1)x_y:0.5,C:3);", underscores = TRUE)
  expect_identical(cli_newick(tr), "(('A_1':1,'it''s':0.1)'x_y':0.5,C:3);\n")
  for (t in list(tr, mieco::ex_tree, read_tree('(((A,B),C),D);'))) expect_identical(read_tree(sub('\n', '', cli_newick(t))), t)
})


#------------------------------------------------------------------------------
# Every function has a help, and runs or has a reason not to.
#------------------------------------------------------------------------------
local({
  fns <- schema_functions()
  ns  <- asNamespace('mieco')
  expect_true(all(names(CLI_REASONS) %in% fns))

  # No argument has the name of one of the program's own flags, or one that
  # starts as they do. No type of argument is without its place in the help.
  use_schema_source('PARAM_SPECS', 'FN_PARAMS', 'plot_kinds')
  args <- unique(unlist(lapply(c(fns, paste0('plot_mieco_', plot_kinds()), 'plot_split'), function (f) names(formals(get(f, ns))))))
  # (`samples` is plot_curve()'s too, which takes no table of counts.)
  expect_identical(sort(intersect(args, names(CLI_FLAGS))), c('cpus', 'samples'))
  own <- Filter(function (fn) 'samples' %in% names(cli_specs(fn)), setdiff(fns, names(CLI_REASONS)))
  expect_identical(own, 'plot_curve')
  expect_false(any(vapply(cli_specs('plot_curve'), cli_sided, NA)))
  expect_false(any(grepl('^(plot|data|tree)[.]', args)))
  types <- unique(unlist(lapply(c(list(PARAM_SPECS), FN_PARAMS), function (s) unlist(lapply(s, `[[`, 'type')))))
  expect_identical(setdiff(types, c(names(CLI_PLACES), 'dots', 'function')), character(0))

  # A function without arguments; and a flag of a wrapper's method without its value.
  runs('list_wrappers', '--out', '-')
  for (cmd in list(c('alpha_test', '--test', '--groups', 'g'), c('replace_zeros', '--counts', 'counts.tsv', '--method', '--frac', '0.5')))
    fails(2L, paste0(if (cmd[[1L]] == 'alpha_test') '--test' else '--method', ' needs a value.'), cmd)

  # (Every function's help is in the validation tier.)
  for (fn in c('bray', 'pcoa', 'da_test', 'diablo', 'varpart', 'plot_scatter', 'lefse', 'list_wrappers', 'alpha_div', 'tsne', 'coda_dendrogram')) {
    h <- cli_help_function(fn, list())
    expect_identical(setdiff(sprintf('  --%s', names(cli_specs(fn))), sub('^(  --[^ ]+) .*$', '\\1', h)), character(0), info = fn)
    expect_true(max(nchar(h)) < 100L, info = fn)
  }
  expect_true(any(grepl('--corr_cut', cli_try('da_test', '--test', 'linda', '--help')$out)))
  expect_true(any(grepl('Each choice of --test has arguments of its own', cli_try('help', 'da_test')$out)))
  h <- runs('--help')$out
  for (fn in setdiff(fns, names(CLI_REASONS))) expect_true(any(grepl(paste0('(^| )', fn, '( |$)'), h)), info = fn)
  expect_identical(cli_try(character(0))$status, 2L)
  expect_identical(runs('--version')$out, paste('mieco', utils::packageVersion('mieco')))
  for (fn in names(CLI_REASONS)) expect_identical(cli_try(fn)$status, 3L, info = fn)
})


#------------------------------------------------------------------------------
# Probes of the mainstream functions, as commands: the result file holds what
# R returns. (The validation tier runs every function's.)
#------------------------------------------------------------------------------
for (fn in c('shannon', 'faith', 'alpha_div', 'unweighted_unifrac', 'beta_div', 'permanova', 'mantel_partial', 'pcoa', 'count_ord', 'dbrda',
             'alpha_kruskal', 'alpha_lm', 'da_wilcoxon', 'da_test', 'corncob', 'ancombc_global', 'rarefy', 'normalize', 'assoc_network',
             'random_forest', 'varpart', 'diablo', 'da_sensitivity', 'envfit', 'structural_zeros', 'root_midpoint', 'count_rollup', 'size_factors', 'log_ratio_features', 'list_methods')) {
  cl <- if (is.null(CLI_PROBES[[fn]])) SCHEMA_PROBES[[fn]] else CLI_PROBES[[fn]]
  r  <- cli_try(cli_command(fn, cl, fx, '.'), '--result', 'probe.moxi', '--out', 'probe.tsv')
  expect_identical(r$status, 0L, info = paste(c(fn, r$said), collapse = ' '))
  expect_identical(cli_plain(cli_result_read('probe.moxi', 'x')$value), cli_plain(suppressWarnings(suppressMessages(eval(cl, fx)))), info = fn)
  expect_true(length(readLines('probe.tsv')) > 0L, info = fn)
}


#------------------------------------------------------------------------------
# From a table to a figure, and back.
#------------------------------------------------------------------------------
local({
  runs('bray', '--counts', 'counts.tsv', '--result', 'bray.moxi', '--part', 'matrix', 'bray.tsv', '--out', 'pairs.tsv')
  dm <- bray(fx$counts)
  rf <- cli_result_read('bray.moxi', 'x')
  expect_identical(rf$value, dm)  # `.mieco` too
  expect_identical(rf$call$inputs$counts$file, 'counts.tsv')
  # It is a study too: the table that the call was given.
  expect_identical(moxi_part(read_moxi('bray.moxi'), 'counts'), fx$counts + 0L)

  # Distances as a result, a square table or pairs give the same test.
  test <- permanova(dm, 'grp', fx$meta, permutations = 99)
  want <- sub('\n$', '', cli_table_text(as.data.frame(test)))
  for (f in c('bray.moxi', 'bray.tsv', 'pairs.tsv'))
    expect_identical(runs('permanova', '--dm', f, '--groups', 'grp', '--data', 'meta.tsv', '--permutations', '99')$out, want, info = f)

  # Ordination, its parts and its figure, with the call's own metadata.
  # (The core writes it, in any format: no device of R's is opened, here or below.)
  unlink('Rplots.pdf')
  devices <- grDevices::dev.list()
  runs('dbrda', '--dm', 'bray.moxi', '--groups', 'g3', '--data', 'meta.tsv', '--n_axes', '2', '--result', 'ord.moxi.gz',
       '--part', 'axes', 'axes.tsv', '--plot', 'ord.svg', '--plot.groups', 'grp', '--plot.main', 'A title', '--plot.width', '5', '--cpus', '1')
  expect_identical(readBin('ord.moxi.gz', 'raw', 2), as.raw(c(0x1f, 0x8b)))
  expect_true(startsWith(readLines('ord.svg', 1), '<svg '))
  # (Read by R, whose reading of a decimal number is off by a bit where
  # there is no long double: macOS on Arm. The file's numbers are exact.)
  expect_equal(utils::read.delim('axes.tsv')$eigenvalue, as.data.frame(dbrda(dm, 'g3', fx$meta, n_axes = 2), part = 'axes')$eigenvalue, tolerance = 1e-14)
  runs('plot_scatter', '--x', 'ord.moxi.gz', '--groups', 'grp', '--data', 'meta.tsv', '--plot', 'dat', '--plot.format', 'png', '--plot.dpi', '50')
  expect_identical(readBin('dat', 'raw', 24)[c(2:4, 17:24)], as.raw(c(0x50, 0x4e, 0x47, 0, 0, 0x01, 0x5e, 0, 0, 0x01, 0x5e)))   # (350 by 350.)
  said(runs('plot_scatter', '--x', 'ord.moxi.gz', '--main', '\u4e2d', '--plot', 'l.pdf'), 'mieco: warning: --plot: the font of this program\'s PDF and PNG files lacks some letters of the figure (')   # (The letter itself is <U+4E2D> where the locale has none.)
  runs('plot_heatmap', '--x', 'bray.moxi', '--plot', 'h.pdf.gz', '--plot.format', 'pdf')
  expect_identical(readBin('h.pdf.gz', 'raw', 2), as.raw(c(0x1f, 0x8b)))
  runs('plot_heatmap', '--x', 'bray.moxi', '--plot', 'h.pdf')
  expect_identical(readBin('h.pdf', 'raw', 4), charToRaw('%PDF'))
  runs('coda_dendrogram', '--counts', 'counts.tsv', '--plot', 'd.pdf', '--out', 'd.tsv')

  # Alpha diversity, as a table and as a result, to a test.
  runs('shannon', '--counts', 'counts.tsv', '--out', 'sh.tsv', '--result', 'sh.moxi')
  want <- sub('\n$', '', cli_table_text(as.data.frame(alpha_test(shannon(fx$counts), 'kruskal', 'g3', fx$meta))))
  expect_identical(runs('alpha_test', '--x', 'sh.moxi', '--test', 'kruskal', '--groups', 'g3', '--data', 'meta.tsv')$out, want)
  r <- runs('alpha_test', '--x', 'sh.tsv', '--test', 'kruskal', '--groups', 'g3', '--data', 'meta.tsv')
  expect_identical(r$out, want)

  # Samples in columns, by default and by BIOM's header, or in rows.
  b <- t(fx$counts)
  put('biom.tsv', '# Constructed from biom file', paste(c('#OTU ID', colnames(b)), collapse = '\t'), paste(rownames(b), apply(b, 1, paste, collapse = '\t'), sep = '\t'))
  want <- readLines('sh.tsv')
  expect_identical(want, sub('\n$', '', cli_table_text(as.data.frame(shannon(fx$counts)))))
  for (w in list(c('counts.tsv', '--samples', 'columns'), c('rows.tsv', '--samples', 'rows'), 'biom.tsv', c('biom.tsv', '--samples=columns')))
    expect_identical(runs('shannon', '--counts', w)$out, want, info = paste(w, collapse = ' '))
  fails(2L, 'leave out --samples rows', 'shannon', '--counts', 'biom.tsv', '--samples', 'rows')
  # A moxi file has all three: table, metadata and tree.
  moxi <- system.file('extdata', 'example.moxi', package = 'mieco')
  x    <- read_moxi(moxi)
  expect_identical(runs('faith', '--counts', moxi)$out, sub('\n$', '', cli_table_text(as.data.frame(faith(x)))))
  runs('shannon', '--counts', moxi, '--out', 'sh4.tsv')
  runs('alpha_cor', '--x', 'sh4.tsv', '--groups', 'age', '--data', moxi)
  runs('pca', '--counts', moxi, '--norm', 'clr', '--plot', 'm.pdf', '--plot.groups', 'habitat')
  expect_identical(sub('\t.*', '', runs('count_rollup', '--counts', paste0(moxi, '::16s'), '--feature-groups', 'Phylum')$out[[1]]), 'feature')
  expect_true(startsWith(runs('root_midpoint', '--tree', moxi)$out, '('))

  runs('faith', '--counts', moxi, '--tree', moxi)
  put('u.nwk', gsub("[' ]", '', cli_newick(mieco::ex_tree)))
  expect_identical(cli_read(list(file = 'u.nwk'), 'tree', 'tree')$tip.label, mieco::ex_tree$tip.label)
  tsv(t(mieco::ex_counts), 'ec.tsv')
  runs('faith', '--counts', 'ec.tsv', '--tree', 'u.nwk', '--tree.underscores')
  runs('plot_tree', '--tree', 'u.nwk', '--values', 'ec.tsv::Nose', '--plot', 'tr.pdf')
  runs('pcoa', '--dm', 'bray.moxi', '--out', 'pcoa.tsv')
  expect_identical(runs('envfit', '--ord', 'pcoa.tsv', '--formula', '~ x', '--data', 'meta.tsv')$out,
                   sub('\n$', '', cli_table_text(as.data.frame(envfit(pcoa(dm), formula = ~ x, data = fx$meta)))))
  runs('plot_composition', '--counts', 'counts.tsv', '--plot', 'c.pdf', '--out', 'c.tsv')

  # What a function says is on the standard error, as are its warnings.
  put('na.tsv', 'id\tg\th', paste0('S', 1:20, '\t', rep(c('a', 'b'), 10), '\t', c('NA', rep(c('u', 'v'), c(9, 10)))))
  r <- runs('permanova', '--dm', 'bray.moxi', '--groups', 'h', '--data', 'na.tsv', '--permutations', '9')
  said(r, 'mieco: warning: 1 sample')
  r <- runs('permanova', '--dm', 'bray.moxi', '--groups', 'h', '--data', 'na.tsv', '--permutations', '9', '--messages', 'json')
  w <- json_parse(r$said)
  expect_identical(w[c('level', 'samples', 'columns')], list(level = 'warning', samples = 'S1', columns = 'h'))
  expect_true('mieco_na_dropped' %in% w$class)
  said(runs('tsne', '--dm', 'bray.moxi', '--max_iters', '20'), 'mieco: note: perplexity')

  # Values per sample from a file, columns for an R object, a NULL.
  tsv(data.frame(row.names = rownames(fx$counts), v = fx$meta$grp), 'g.tsv')
  expect_identical(runs('permanova', '--dm', 'bray.moxi', '--groups', '@g.tsv', '--permutations', '99')$out,
                   runs('permanova', '--dm', 'bray.moxi', '--groups', '@g.tsv::v', '--data', 'meta.tsv', '--permutations', '99')$out)
  runs('moran_i', '--x', 'x', '--space', 'x', 'day', '--data', 'meta.tsv', '--permutations', '9')
  runs('alpha_lm', '--x', 'sh.moxi', '--formula', '~ grp * x', '--term', 'grp', '--pairwise', '--at', 'x=0.5', '--data', 'meta.tsv')
  runs('rarefy', '--counts', 'counts.tsv', '--depth', '30', '--call', 'rare.json')
  expect_identical(runs('run', 'rare.json', '--null', 'depth')$out, runs('rarefy', '--counts', 'counts.tsv')$out)
  runs('coda_dendrogram', '--counts', 'counts.tsv', '--null', 'legend', '--plot', 'd.pdf')
  expect_identical(grDevices::dev.list(), devices)
  expect_false(file.exists('Rplots.pdf'))
})


#------------------------------------------------------------------------------
# Where the samples are (plans/cli.md): --samples, tables written back, the
# check of the side, and the record.
#------------------------------------------------------------------------------
local({
  text  <- function (x) sub('\n$', '', cli_table_text(x))
  turn  <- function (x) as.matrix(utils::read.delim(text = x, row.names = 1, check.names = FALSE))
  cols  <- c('--counts', 'counts.tsv')
  rows  <- c('--counts', 'rows.tsv', '--samples', 'rows')
  biom  <- c('--counts', 'biom.tsv')

  # A table is written back as it came: the same numbers from either side.
  for (fn in c('rarefy', 'normalize', 'filter_features', 'replace_zeros', 'alr', 'ilr', 'combat')) {
    x <- suppressMessages(eval(SCHEMA_PROBES[[fn]], fx))
    m <- as.matrix(mieco_plain(x))
    for (side in CLI_SIDES) {
      r <- runs(cli_command(fn, SCHEMA_PROBES[[fn]], fx, '.', side), '--result', 'back.moxi', '--out', '-')$out
      expect_identical(r, text(if (side == 'rows') id_frame(m, 'sample') else id_frame(t(m), 'feature')), info = paste(fn, side))
      # In a result file the samples are in rows, whatever the table.
      expect_identical(cli_plain(cli_result_read('back.moxi', 'x')$value), cli_plain(x), info = paste(fn, side))
    }
  }
  expect_identical(runs('normalize', '--norm', 'percent', biom)$out, runs('normalize', '--norm', 'percent', cols)$out)

  # What one command writes, the next one reads: with the same flags, or as a
  # result, whose samples need no flag. From a moxi or a result file, a table
  # is written with samples in columns, or as the flag says.
  want <- text(as.data.frame(shannon(rarefy(fx$counts, 30))))
  runs('rarefy', '--depth', '30', cols, '--out', 'r1.tsv', '--result', 'r1.moxi')
  # `--coverage` in place of the default depth, but not beside one.
  runs('rarefy', '--coverage', '0.9', rows, '--out', 'r3.tsv')
  expect_true(file.exists('r3.tsv'))
  expect_identical(mieco_resolve('rarefy', list(coverage = 0.9, depth = 'auto'))$problems, list())
  expect_identical(mieco_resolve('rarefy', list(coverage = 0.9, depth = 30))$problems[[1L]]$arg, 'coverage')
  runs('rarefy', '--depth', '30', rows, '--out', 'r2.tsv')
  expect_identical(runs('shannon', '--counts', 'r1.tsv')$out, want)
  expect_identical(runs('shannon', '--counts', 'r2.tsv', '--samples', 'rows')$out, want)
  for (w in list(character(0), c('--samples', 'columns'), c('--samples', 'rows')))
    expect_identical(runs('shannon', '--counts', 'r1.moxi', w)$out, want)
  moxi <- system.file('extdata', 'example.moxi', package = 'mieco')
  for (f in c('r1.moxi', moxi)) {
    k <- runs('normalize', '--norm', 'percent', '--counts', f)$out
    r <- runs('normalize', '--norm', 'percent', '--counts', f, '--samples', 'rows')$out
    expect_identical(sub('\t.*', '', c(k[[1L]], r[[1L]])), c('feature', 'sample'), info = f)
    expect_equal(turn(r), t(turn(k)), info = f)
  }

  # Several tables; functions that have no `margin`; tips from a table.
  same <- function (a, b) expect_identical(runs(a)$out, runs(b)$out, info = paste(a, collapse = ' '))
  tsv(t(fx$counts[, 1:6]), 'a.tsv'); tsv(t(fx$counts[, 7:12]), 'b.tsv')
  tsv(fx$counts[, 1:6], 'ar.tsv');   tsv(fx$counts[, 7:12], 'br.tsv')
  same(c('coinertia', '--x', 'a.tsv', '--y', '@b.tsv'), c('coinertia', '--x', 'ar.tsv', '--y', '@br.tsv', '--samples', 'rows'))
  same(c('cross_assoc', '--x', 'a.tsv', '--y', '@b.tsv'), c('cross_assoc', '--x', 'ar.tsv', '--y', '@br.tsv', '--samples', 'rows'))
  dia <- c('--groups', 'grp', '--data', 'meta.tsv', '--n_axes', '1', '--call', 'dia.json', '--out', '-')
  same(c('diablo', '--counts', 'a=a.tsv', 'b=b.tsv', dia), c('diablo', '--counts', 'a=ar.tsv', 'b=br.tsv', '--samples', 'rows', dia))
  expect_identical(lapply(json_parse(cli_text('dia.json', 'x'))$inputs$counts$tables, `[[`, 'samples'), list(a = 'rows', b = 'rows'))
  tips <- mieco::ex_counts[, 1:4]
  tsv(t(tips), 'tips.tsv'); tsv(tips, 'tipsr.tsv'); put('ex.nwk', sub('\n', '', cli_newick(mieco::ex_tree)))
  same(c('prune_tree', '--tree', 'ex.nwk', '--tips', '@tips.tsv'), c('prune_tree', '--tree', 'ex.nwk', '--tips', '@tipsr.tsv', '--samples', 'rows'))
  # (An ordination as text could be counts: --samples is asked for.)
  runs('pcoa', '--dm', 'bray.moxi', '--out', 'o.tsv')
  fails(2L, 'say where its samples are', 'coinertia', '--x', 'o.tsv', '--y', '@b.tsv')
  runs('coinertia', '--x', 'o.tsv', '--y', '@br.tsv', '--samples', 'rows')

  # The check: the samples are looked for on both sides, whatever was said.
  test <- c('da_wilcoxon', '--groups', 'grp', '--data', 'meta.tsv')
  want <- runs(test, cols)$out
  expect_identical(runs(test, rows)$out, want)
  fails(2L, '--counts: the samples of the metadata are in the rows of the table, not in its columns: give --samples rows.', test, '--counts', 'rows.tsv')
  fails(2L, 'give --samples rows.', test, '--counts', 'rows.tsv', '--samples', 'columns')
  fails(2L, '--counts: the samples of the metadata are in the columns of the table, not in its rows: give --samples columns.', test, cols, '--samples', 'rows')
  put('biomr.tsv', sub('^id', '#OTU ID', readLines('rows.tsv')))
  fails(2L, 'give --samples rows.', test, '--counts', 'biomr.tsv')
  r <- cli_try(test, '--counts', 'rows.tsv', '--messages', 'json')
  expect_identical(json_parse(r$said)$arg, 'samples')
  r <- cli_try('check', test, '--counts', 'rows.tsv')
  expect_identical(json_parse(paste(r$out, collapse = '\n'))$problems[[1L]]$arg, 'samples')
  # Samples known from other files; features from a tree.
  tsv(fx$meta['grp'], 'grp.tsv')
  fails(2L, 'the samples are in the rows of the table', 'da_wilcoxon', '--groups', '@grp.tsv', '--counts', 'rows.tsv')
  tsv(mieco::ex_counts, 'ecr.tsv')
  fails(2L, 'the tips of the tree are in the columns of the table, where its samples should be: give --samples rows.', 'faith', '--counts', 'ecr.tsv', '--tree', 'ex.nwk')
  runs('faith', '--counts', 'ecr.tsv', '--tree', 'ex.nwk', '--samples', 'rows')
  # Two tables that no flag fits; a record can.
  dia <- c('diablo', '--counts', 'a=a.tsv', 'b=br.tsv', dia)
  fails(2L, '--counts b: the samples of the metadata are in the rows of the table, not in its columns, as those of --counts a are.', dia)
  rec <- json_parse(cli_text('dia.json', 'x'))
  rec$inputs$counts$tables$a <- list(file = 'a.tsv', samples = 'columns')
  put('dia2.json', json_text(rec))
  expect_identical(runs('run', 'dia2.json')$out, runs('run', 'dia.json')$out)
  # Names that are on neither side are for the function to refuse.
  tsv(`rownames<-`(fx$counts, paste0('T', 1:20)), 'other.tsv')
  r <- cli_try(test, '--counts', 'other.tsv', '--samples', 'rows')
  expect_identical(r$status, 2L)
  expect_false(any(grepl('--samples', r$said, fixed = TRUE)))

  # The record says which side it was, and --samples replaces it.
  side <- function (...) { runs('bray', ..., '--call', 'side.json'); json_parse(cli_text('side.json', 'x'))$inputs$counts }
  expect_identical(side(cols)[c('file', 'samples')], list(file = 'counts.tsv', samples = 'columns'))
  expect_identical(names(side(cols)), c('file', 'samples', 'md5'))
  expect_identical(side(biom)$samples, 'columns')
  expect_null(side('--counts', moxi, '--samples', 'rows')$samples)
  expect_identical(side(rows)$samples, 'rows')
  want <- runs('bray', cols)$out
  expect_identical(runs('run', 'side.json')$out, want)
  expect_identical(runs('run', 'side.json', cols)$out, want)
  expect_false(identical(runs('run', 'side.json', '--samples', 'columns')$out, want))
  runs('rarefy', '--depth', '30', rows, '--call', 'side.json')
  expect_identical(runs('run', 'side.json')$out, readLines('r2.tsv'))
  # A record without it has the default.
  put('side.json', '{"mieco_call":1,"fn":"bray","inputs":{"counts":{"file":"counts.tsv"}}}')
  expect_identical(runs('run', 'side.json')$out, want)
  put('side.json', '{"mieco_call":1,"fn":"bray","inputs":{"counts":{"file":"counts.tsv","samples":"left"}}}')
  fails(2L, 'must have "rows" or "columns"', 'run', 'side.json')

  # --margin is not a flag, in any of its places; --samples where it can't be.
  fails(2L, '--margin: there is no', 'bray', cols, '--margin', '2')
  fails(2L, '--samples rows or --samples columns', 'da_test', cols, '--test', 'wilcoxon', '--margin', '1')
  put('side.json', '{"mieco_call":1,"fn":"bray","inputs":{"counts":{"file":"counts.tsv"}},"args":{"margin":2}}')
  fails(2L, 'there is no', 'run', 'side.json')
  net <- cli_command('assoc_network_compare', SCHEMA_PROBES$assoc_network_compare, fx, '.')
  fails(2L, '--assoc_args: there is no', net, '--assoc_args', 'margin=2')
  fails(2L, 'has no argument --margin', 'pcoa', '--dm', 'bray.moxi', '--margin', '2')
  fails(2L, 'must be "rows" or "columns", not "cols"', 'bray', cols, '--samples', 'cols')
  fails(2L, '--samples takes 1 value', 'bray', cols, '--samples', 'rows', 'columns')
  fails(2L, 'pcoa() takes no table of counts', 'pcoa', '--dm', 'bray.moxi', '--samples', 'rows')
  fails(2L, 'needs a table of counts', 'composition_power', '--samples', 'rows')

  # The help has the one and not the other.
  h <- runs('bray', '--help')$out
  expect_true(any(grepl('--samples rows|columns', h, fixed = TRUE)))
  expect_false(any(grepl('margin', h)))
  expect_false(any(grepl('--samples', runs('pcoa', '--help')$out, fixed = TRUE)))
  expect_true(any(grepl('--samples rows|columns', runs('--help')$out, fixed = TRUE)))
})


#------------------------------------------------------------------------------
# Call records: a recorded call gives the same result, from the files or,
# where one is gone, from the call that made it.
#------------------------------------------------------------------------------
local({
  want <- runs('permanova', '--dm', 'bray.moxi', '--formula', '~ `g3` + x', '--by', 'terms', '--permutations', '99', '--data', 'meta.tsv',
               '--data.levels', 'g3', 'd', 'c', 'b', 'a', '--data.missing', 'NA', 'none', '--result', 'pm.moxi', '--call', 'call.json', '--out', '-')$out
  rec <- json_parse(cli_text('call.json', 'x'))
  expect_identical(names(rec), c('mieco_call', 'mieco_version', 'fn', 'inputs', 'args'))
  expect_identical(rec$args, list(formula = '~ `g3` + x', by = 'terms', permutations = 99))
  expect_identical(rec$inputs$data[c('file', 'levels', 'missing')], list(file = 'meta.tsv', levels = list(g3 = c('d', 'c', 'b', 'a')), missing = c('NA', 'none')))
  expect_identical(rec$inputs$dm$call$fn, 'bray')
  expect_identical(cli_result_read('pm.moxi', 'x')$call, rec)
  expect_identical(attr(cli_result_read('pm.moxi', 'x')$value$table$term, 'x'), NULL)

  expect_identical(runs('run', 'call.json')$out, want)
  runs('run', 'pm.moxi', '--result', 'pm2.moxi')
  expect_identical(cli_result_read('pm2.moxi', 'x'), cli_result_read('pm.moxi', 'x'))
  # Flags replace what the record says.
  runs('run', 'call.json', '--permutations', '9', '--call', 'call2.json')
  rec2 <- json_parse(cli_text('call2.json', 'x'))
  expect_identical(rec2$args$permutations, 9)

  file.rename('bray.moxi', 'gone.moxi')
  r <- runs('run', 'call.json')
  expect_identical(r$out, want)
  said(r, 'making it again with bray()')
  file.rename('gone.moxi', 'bray.moxi')

  file.copy('meta.tsv', 'meta0.tsv')
  cat('S99\ta\t1\ta\ts1\t0\n', file = 'meta.tsv', append = TRUE)
  r <- runs('run', 'call.json')
  expect_identical(r$out, want)
  said(r, 'is not the one that the call was made with')
  file.rename('meta0.tsv', 'meta.tsv')

  # mieco check.
  r <- runs('check', 'permanova', '--dm', 'bray.moxi', '--groups', 'grp', '--data', 'meta.tsv')
  doc <- json_parse(paste(r$out, collapse = '\n'))
  expect_true(doc$ok && identical(doc$call$args, list(groups = 'grp')))
  expect_identical(cli_try('check', 'call.json')$status, 0L)
  r <- cli_try('check', 'permanova', '--dm', 'bray.moxi', '--groups', 'nope', '--permutations', '-1', '--data', 'meta.tsv')
  doc <- json_parse(paste(r$out, collapse = '\n'))
  expect_identical(r$status, 2L)
  expect_identical(vapply(doc$problems, `[[`, '', 'arg'), c('groups', 'permutations'))
  r <- cli_try('check', 'permanova', '--dm', 'none.json', '--groups', 'grp')
  expect_identical(json_parse(paste(r$out, collapse = '\n'))$problems[[1]]$arg, 'dm')

  # mieco schema.
  doc <- json_parse(paste(runs('schema', 'pcoa')$out, collapse = '\n'))
  expect_identical(doc$params[[1]]$name, 'dm')
  expect_identical(names(json_parse(paste(runs('schema', 'pcoa', 'nmds')$out, collapse = '\n'))), c('pcoa', 'nmds'))

  # (All of the functions, made few here.)
  old <- SCHEMA_CACHE$fns
  schema_functions()
  SCHEMA_CACHE$fns <- c('nmds', 'pcoa')
  expect_identical(names(json_parse(paste(runs('schema')$out, collapse = '\n'))), c('nmds', 'pcoa'))
  SCHEMA_CACHE$fns <- old

  # Records that are not.
  bad <- function (text, json) { put('b.json', json); fails(2L, text, 'run', 'b.json') }
  bad('holds no call', '{"a":1}')
  bad('holds no call', '[1,2]')
  bad('which a later mieco wrote', '{"mieco_call":2,"fn":"bray"}')
  bad('A call has no "arg"', '{"mieco_call":1,"fn":"bray","arg":{}}')
  bad('names no function', '{"mieco_call":1}')
  bad('has no function "brey"', '{"mieco_call":1,"fn":"brey"}')
  bad('must be an object', '{"mieco_call":1,"fn":"bray","args":[1]}')
  bad('needs a `file`', '{"mieco_call":1,"fn":"bray","inputs":{"counts":{}}}')
  bad('names no file', '{"mieco_call":1,"fn":"bray","inputs":{"counts":{"file":3}}}')
  bad('has no argument "k"', '{"mieco_call":1,"fn":"bray","inputs":{"counts":{"file":"counts.tsv"}},"args":{"k":1}}')
  put('b.json', '{"mieco_call":1,"fn":"bray","inputs":{"k":{"file":"counts.tsv"}}}')
  fails(2L, 'has no argument "k"', 'run', 'b.json')
  fails(2L, 'needs a table of metadata', 'run', 'b.json', '--data.numeric', 'x')
  bad('needs --counts', '{"mieco_call":1,"fn":"bray"}')
  put('b.json', '{"mieco_call":1,"fn":"n_cpus"}')
  fails(3L, 'can\'t be run', 'run', 'b.json')
  put('r.json', '{"a":2}')
  fails(2L, 'is a BIOM table, which this argument doesn\'t take', 'pcoa', '--dm', 'r.json')
})


#------------------------------------------------------------------------------
# Errors: the status, and a message that names the flag.
#------------------------------------------------------------------------------
local({
  dm <- c('--dm', 'bray.moxi')
  fails(2L, 'has no function "pcao". Did you mean', 'pcao', dm)
  fails(2L, 'see `mieco --help`', 'frobnicate')
  fails(2L, 'The first word must be', '--dm', 'bray.moxi')
  fails(2L, 'Did you mean --n_axes?', 'pcoa', dm, '--n_axis', '2')
  fails(2L, 'see `mieco pcoa --help`', 'pcoa', dm, '--frobnicate')
  fails(2L, 'pcoa() needs --dm', 'pcoa')
  fails(2L, '--n_axes must be a number', 'pcoa', dm, '--n_axes', 'two')
  fails(2L, '--groups: the metadata has no column "z"', 'permanova', dm, '--groups', 'z', '--data', 'meta.tsv')
  fails(2L, '--out is given twice', 'pcoa', dm, '--out', 'a', '--out', 'b')
  fails(2L, '--out takes 1 value, not 2', 'pcoa', dm, '--out', 'a', 'b')
  fails(2L, '--data.levels takes at least 2 values, not 1', 'permanova', dm, '--data.levels', 'g')
  fails(2L, '--part takes 2 values, not 1', 'pcoa', dm, '--part', 'axes')
  fails(2L, 'has no part "zz". Its parts: scores, axes', 'pcoa', dm, '--part', 'zz', 'f')
  fails(2L, 'Two flags write to "a"', 'pcoa', dm, '--out', 'a', '--result', 'a')
  fails(2L, 'There is no folder "nodir"', 'pcoa', dm, '--out', 'nodir/a')
  fails(2L, 'is a folder', 'pcoa', dm, '--out', '.')
  fails(2L, '--messages must be', 'pcoa', dm, '--messages', 'xml')
  fails(2L, '--cpus must be', 'pcoa', dm, '--cpus', '0')
  fails(2L, '--null: pcoa() has no argument "zz"', 'pcoa', dm, '--null', 'zz')
  fails(2L, 'needs a table of metadata', 'pcoa', dm, '--data.numeric', 'zz')
  fails(2L, 'needs a tree', 'pcoa', dm, '--tree.underscores')
  fails(2L, 'must be true or false', 'faith', '--counts', 'counts.tsv', '--tree', 't.nwk', '--tree.underscores', 'maybe')
  fails(2L, 'end its name in .svg, .pdf or .png', 'pcoa', dm, '--plot', 'a.jpg')
  fails(2L, 'can\'t go to the standard output', 'pcoa', dm, '--plot', '-')
  fails(2L, 'a figure of 42000 by 42000 pixels is too large for a PNG file', 'pcoa', dm, '--plot', 'a.png', '--plot.dpi', '6000')
  fails(2L, '--plot.width must be a number of at least 0.1', 'pcoa', dm, '--plot', 'a.svg', '--plot.width', 'x')
  fails(2L, 'has the plots scatter, not "volcano"', 'pcoa', dm, '--plot', 'a.svg', '--plot.type', 'volcano')
  fails(2L, 'has no such argument', 'pcoa', dm, '--plot', 'a.svg', '--plot.type', 'scatter', '--plot.zz', '1')
  fails(2L, 'have no such argument', 'pcoa', dm, '--plot', 'a.svg', '--plot.zz', '1')
  fails(2L, '--plot.zz needs --plot', 'pcoa', dm, '--plot.zz', '1')
  fails(2L, 'has no plot', 'structural_zeros', '--counts', 'counts.tsv', '--plot', 'a.svg')
  fails(2L, 'say where with --plot', 'plot_scatter', '--x', 'ord.moxi.gz')
  fails(2L, 'leave out "plot."', 'plot_scatter', '--x', 'ord.moxi.gz', '--plot', 'a.svg', '--plot.groups', 'g')
  fails(2L, '--plot.groups', 'pcoa', dm, '--plot', 'a.svg', '--plot.groups', 'zz', '--plot.data', 'meta.tsv', '--out', 'o.tsv')
  fails(2L, 'cannot draw a result', 'plot_volcano', '--x', 'ord.moxi.gz', '--plot', 'a.svg')
  fails(2L, 'needs a function, or the file of a call', 'check')
  fails(2L, 'needs the file of a call', 'run')
  fails(2L, 'There is no file "zz.json"', 'run', 'zz.json')
  fails(2L, 'and no flags', 'schema', '--all')
  expect_false(file.exists('a.svg'))
  expect_identical(list.files(all.files = TRUE, pattern = '^[.]mieco-'), character(0))

  fails(2L, 'is not a result file', 'da_table', '--x', 'meta.tsv')
  fails(2L, 'at most 1 value', 'pcoa', dm, '--tree.underscores', 'true', 'false')
  expect_error(cli_plot_job(list(plot = list(type = 'zz')), bray(fx$counts)), 'this result has the plots heatmap, not "zz"')
  expect_error(cli_plot_job(list(plot = list()), rarefy(fx$counts)), 'this result has no plot')

  # Not the caller's fault: a function that a result file can't hold; a
  # plain error.
  if (requireNamespace('mgcv', quietly = TRUE))
    fails(3L, '--keep_gam false', 'ord_surface', '--ord', 'ord.moxi.gz', '--y', 'x', '--data', 'meta.tsv', '--n_knots', '4', '--result', 'os.moxi')
  expect_error(cli_table(list(sum)), 'has no table', class = 'mieco_cli_unsupported')
  expect_error(cli_table(list(a = list(b = 1), 2)), 'has no table', class = 'mieco_cli_unsupported')
  r <- cli_try('pcoa', '--dm=none.json', '--messages=json')
  expect_identical(json_parse(r$said)[c('level', 'message', 'arg')], list(level = 'error', message = '--dm: there is no file "none.json".', arg = 'dm'))
  expect_error(mieco_cli(NA_character_), class = 'mieco_input_error')
})


# Names in any script, in a session whose locale has none of them; and text
# in the order of its code points in every locale.
local({
  old <- Sys.getlocale('LC_CTYPE')
  on.exit(suppressWarnings(Sys.setlocale('LC_CTYPE', old)))
  g <- paste0('gr', intToUtf8(252), 'ppe')
  put('u.tsv', paste0('id\t', g), paste0('S', 1:20, '\t', rep(c('b', 'B'), 10)))
  suppressWarnings(Sys.setlocale('LC_CTYPE', 'C'))
  r <- cli_try('check', 'permanova', '--dm', 'bray.moxi', '--groups', g, '--data', 'u.tsv')
  expect_identical(Sys.getlocale('LC_CTYPE'), 'C')
  suppressWarnings(Sys.setlocale('LC_CTYPE', old))
  if (nzchar(suppressWarnings(Sys.setlocale('LC_CTYPE', 'C.UTF-8')))) expect_identical(r$status, 0L)
})


#------------------------------------------------------------------------------
# The program itself, in a process of its own.
#------------------------------------------------------------------------------
local({
  script  <- system.file('exec', 'mieco', package = 'mieco')
  rscript <- file.path(R.home('bin'), 'Rscript')
  expect_true(nzchar(script))
  if (!file.exists(rscript) && !file.exists(paste0(rscript, '.exe'))) return ()
  lib <- dirname(system.file(package = 'mieco'))
  old <- Sys.getenv('R_LIBS', NA)
  Sys.setenv(R_LIBS = paste(c(lib, .libPaths()), collapse = .Platform$path.sep))
  on.exit(if (is.na(old)) Sys.unsetenv('R_LIBS') else Sys.setenv(R_LIBS = old))
  sh <- function (...) {
    out <- suppressWarnings(system2(rscript, shQuote(c(script, ...)), stdout = TRUE, stderr = 'err.txt'))
    list(status = if (is.null(attr(out, 'status'))) 0L else attr(out, 'status'), out = as.vector(out), err = readLines('err.txt', warn = FALSE))
  }
  r <- sh('--version')
  expect_identical(r[c('status', 'out')], list(status = 0L, out = paste('mieco', utils::packageVersion('mieco'))))
  r <- sh('shannon', '--counts', 'counts.tsv')
  expect_identical(r, list(status = 0L, out = readLines('sh.tsv'), err = character(0)))
  r <- sh('pcoa', '--dm', 'none.json')
  expect_identical(r, list(status = 2L, out = character(0), err = 'mieco: error: --dm: there is no file "none.json".'))
  expect_identical(sh('n_cpus')$status, 3L)
})

setwd(cli_old)
unlink(cli_dir, recursive = TRUE)
