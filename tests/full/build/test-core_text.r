# (Build tier. The validation tier's test-core_text.r has random files.)

# The core's readers and writers of files against those of R's command-line
# program: the same values, bit for bit, and the same errors.

source('../core_text.r', local = TRUE)

ex_counts <- mieco::ex_counts
lines     <- function (...) paste0(paste(c(...), collapse = '\n'), '\n')


#------------------------------------------------------------------------------
# Tables of numbers.
#------------------------------------------------------------------------------
for (text in list(
  lines('id\ta\tb', 'S1\t1\t0', 'S2\t3\t4'),
  lines('a\tb', 'S1\t1\t0', 'S2\t3\t4'),                       # R's own header, one field short
  'id\ta\nS1\t1.0',                                            # no last line's end
  lines('# a comment', '#', '#id\tS1\tS2', 'F1\t1\t2'), lines('"#OTU ID"\tS1\ttax', 'F1\t1\t2'),
  lines('id\ta\tb\r', 'S1\t1\t0\r', '\r', '', 'S2\t3\t4\r'),
  lines('"id"\t"a ""x"""\t"b\tc"', 'S1\t"1"\t2\t3'), lines('id\ta', '"\t1'), lines('id\ta', '"""\t1'), lines('id\ta', '""\t1'),
  lines('id\ta\tb', 'S1\t\tNA', 'S2\t"NA"\t1'), lines('id\ta', 'S1\t'), lines('id\ta\tb', 'S1\t1e3\t+5', 'S2\t.5\t5.', 'S3\t-0\t-7'),
  lines('id\ta\tb\tc', 'S1\tInf\t-Inf\t+Inf', 'S2\tNaN\t1E+2\t1e-400'), lines('id\ta', 'S1\t2147483647', 'S2\t-2147483647'),
  lines('id\ta', 'S1\t2147483648'), lines('id\ta', 'S1\t0.1', 'S2\t123456789012345678', 'S3\t4.35', 'S4\t2.2250738585072011e-308'),
  lines('id\ta\tb', '#q2:types\tnumeric\tnumeric', 'S1\t1\t2'),
  lines('id\t\u00e9\ta', '\u4e2d\t1\t2'),
  # What is no table, or not of numbers: the first cell, column by column.
  '', '\n\n', '#x', 'id\ta\n', lines('id,a', 'S1,2'), lines('id\ta\tb', 'S1\t1\t2', '', 'S2\t1'), lines('id\ta\tb\tc', 'S1\t1'), lines('id', 'S1\t1\t2'),
  lines('id\ta', 'S1\t1', 'S1\t2'), lines('id\ta\ta', 'S1\t1\t2'), lines('id\ta', '\t1'), lines('id\ta\t', 'S1\t1\t2'),
  lines('id\ta\tb', 'S1\t1\tx', 'S2\ty\t0'), lines('id\ta', 'S1\t0x1F'), lines('id\ta', 'S1\t1,000'), lines('id\ta', 'S1\t 1'),
  lines('id\ta', 'S1\t1e'), lines('id\ta', 'S1\t.'), lines('id\ta', 'S1\t+'), lines('id\ta', 'S1\t+NaN'), lines('id\ta', 'S1\tinf'), lines('id\ta', 'S1\t1e5x') ))
  same_matrix(text)

x <- core_text('.read_table', text = lines('id\ta\tb\tc', 'S1\t1\t2\t3', 'S2\t4\t5\t6'), turn = TRUE)
expect_identical(x, matrix(1:6, 3, dimnames = list(c('a', 'b', 'c'), c('S1', 'S2'))))

same_matrix(lines('id\ta', '#q2:types\tnumeric'))

# Counts: a last column that is a taxonomy is no sample.
for (text in c(lines('id\tS1\ttaxonomy', 'F1\t1\tk__A'), lines('id\tS1\tTaxonomy', 'F1\t1\t2'), lines('id\ttaxonomy\tS1', 'F1\t1\t2'), lines('id\tConsensus Lineage', 'F1\t1'), lines('"#OTU ID"\tS1\ttaxonomy', 'F1\t1\tk__A')))
  for (side in c('rows', 'columns')) {
    text_put(text)
    r <- text_outcome(cli_read(list(file = text_file, samples = side), 'counts', 'x'))
    attr(r, 'side') <- NULL
    same_text(text_outcome(core_text('.read_table', text = text, as = 'counts', turn = side == 'columns', arg = 'x', label = '`x`', file = text_file)), r, paste(side, text))
  }

# BIOM tables: the core's parts, and those of read_biom()'s object.
for (text in list(
  lines('# a comment', '#', '#OTU ID\tS1\tS2\ttaxonomy', 'F1\t1\t2\tk__B; p__F', 'F2\t0\t\t'), lines('#OTUID\tS1\tConsensus Lineage', 'F1\t1\tx'), lines('#OTU ID\tS1\ttax', 'F1\t1\t2'),
  lines('#OTU ID\tS1\ttaxonomy', 'F1\t1.5\t'), lines('#OTU ID\ttaxonomy', 'F1\tk__A'), lines('#OTU ID\tS1\tS1', 'F1\t1\t2'), lines('#OTU ID\tS1', 'F1\tx'), '{"a":1}', '{',
  '{"matrix_type":"dense","matrix_element_type":"float","shape":[1,2],"data":[[0.1,null]],"rows":[{"id":"F1","metadata":{"taxonomy":"a;b","n":[1,2]}}],"columns":[{"id":"S1","metadata":{"x":1}},{"id":"S2","metadata":{"x":"b"}}]}' ))
  same_biom(text)

# Text that is none.
byte <- function (...) { x <- rawToChar(as.raw(c(...))); Encoding(x) <- 'bytes'; x }
for (b in list(c(0x61, 0xff, 0x62), c(0xc0, 0x80), c(0xed, 0xa0, 0x80), c(0xf4, 0x90, 0x80, 0x80), c(0xe4, 0xb8), c(0xf8, 0x88, 0x80, 0x80, 0x80))) {
  # (R before 4 takes half of a surrogate pair for text: its reader is not the measure there.)
  if (validUTF8(rawToChar(as.raw(b)))) next
  same_text(text_outcome(core_text('.read_table', text = byte(b))), text_by_r(as.raw(b), 'matrix'), paste(b, collapse = ' '))
}
same_text(core_text('.read_table', text = paste0('\ufeff', lines('id\ta', 'S1\t1'))), r_matrix(paste0('\ufeff', lines('id\ta', 'S1\t1'))), 'byte order mark')
expect_error(core_text('.read_table'), '`text` must be a string', class = 'mieco_input_error')
expect_error(core_text('.read_table', text = 1), '`text` must be a string', class = 'mieco_input_error')


#------------------------------------------------------------------------------
# Metadata: the columns' types, worked out or said.
#------------------------------------------------------------------------------
meta <- lines('id\tn\tx\tl\tc\te\tq\tk\t"Body ""Site"""', 'S1\t1\t1.5\tTRUE\ta\t\t"a b"\t10\t1e3', 'S2\tNA\t.5\tFalse\tNA\t\tb\t9\t2\r', 'S3\t-3\tInf\ttrue\t1\t\t"\t9.0\t3',
              'S4\t9\tNaN\t\tND\t\tNA\t+1\t3')
same_data(meta)
for (say in list(
  list(categorical = 'n'), list(categorical = c('n', 'x', 'k', 'c', 'e', 'l')), list(numeric = 'n'), list(numeric = c('e', 'x')), list(numeric = 'c'), list(numeric = 'c', missing = c('a', 'ND', '1')),
  list(numeric = 'none'), list(categorical = 'nope', numeric = 'none'), list(missing = 'ND'), list(missing = c('ND', 'TRUE', '9')), list(levels = list(c = c('1', 'a', 'ND', 'z'))), list(levels = list(c = 'a')),
  list(levels = list(c = c('a', 'b', 'a'))), list(levels = list(z = 'a')), list(levels = list(k = c('10', '9', '9.0', '+1'), l = c('TRUE', 'true', 'False')), categorical = 'k', numeric = 'k'),
  list(categorical = c('k', 'n'), numeric = 'n') ))
  do.call(same_data, c(list(meta), say))
q2 <- lines('id\ta\tb\tc', '#q2:types\tcategorical\tNumeric\tother', 'S1\t10\t3\t1', 'S2\t9\t4\t2')
same_data(q2)
same_data(q2, numeric = 'a', categorical = 'c')
same_data(sub('3', 'x', q2))
for (text in list(lines('id\ta', 'S1\t2147483648'), lines('id\ta', 'S1\t1.0', 'S2\t2'), lines('id\ta\ta', 'S1\t1\t2'), lines('id\ta', '#q2:types\tnumeric'), lines('id\t.sample', 'S1\tA'), '')) same_data(text)
expect_error(core_text('.read_table', text = meta, as = 'data', levels = 'a'), '`levels` must be a list', class = 'mieco_input_error')
expect_error(core_text('.read_table', text = meta, as = 'data', categorical = 1), '`categorical` must be strings', class = 'mieco_input_error')
same_values(lines('id\tv', 'S1\tx', 'S2\ty'))
same_values(meta)
same_values(meta, 'n')
same_values(meta, 'l')
same_values(meta, 'zz')
same_values(q2, 'a')


#------------------------------------------------------------------------------
# Moxi files.
#------------------------------------------------------------------------------
example <- system.file('extdata', 'example.moxi', package = 'mieco')
same_moxi(example, '16s')
edge <- file.path('..', 'expected', 'read_moxi.moxi')
for (k in c('part', 'missing', 'whole', 'fraction', 'present', 'genes')) same_moxi(edge, k)
for (k in c('counts', 'present', 'float', 'large')) same_moxi(file.path('..', 'expected', 'read_moxi_types.moxi'), k)
expect_identical(core_text('.read_moxi', file = example)$matrix, '16s')
expect_error(core_text('.read_moxi', file = edge), 'has 8 matrices and names none to use', class = 'mieco_input_error')
expect_error(core_text('.read_moxi', file = edge, matrix = 'zz'), '`file` has no matrix "zz"', class = 'mieco_input_error')
expect_error(core_text('.read_moxi', file = edge, matrix = 'distance'), 'is a table of "sample" by "sample". It must have the samples on one side', fixed = TRUE, class = 'mieco_input_error')
expect_error(core_text('.read_moxi', file = 'nofile.moxi'), 'Can\'t read `file` ("nofile.moxi")', fixed = TRUE, class = 'mieco_input_error')
expect_error(core_text('.read_moxi'), '`file` must be a string', class = 'mieco_input_error')


#------------------------------------------------------------------------------
# Distances.
#------------------------------------------------------------------------------
pairs <- c('item1\titem2\tbray\tp', 'a\tb\t0.1\t1', 'a\tc\t0.2\t1', 'c\tb\t0.3\t1')
three <- sub('\t[1p]$', '', pairs)
for (text in list(
  lines('\tc\ta\tb', 'a\t0.2\t0\t0.1', 'b\t0.3\t0.1\t0', 'c\t0\t0.2\t0.3'), lines('\ta\tb', 'a\t0\t1', 'b\t1\t0'), lines('\ta', 'a\t0'),
  lines('\ta\tb', 'a\t0\tNA', 'b\t\t0'), lines('\ta\tb', 'a\t0\t1', 'b\t1.000000001\t0'), lines('\ta\tb', 'a\t0\tInf', 'b\tInf\t0'),
  lines(three), lines(three[-2]), lines(three, 'b\ta\t1'), lines(three[1:3], 'b\tb\t1'), lines(three[1:3], 'd\te\t1'), lines(three[1:2], 'x\ty\tz'),
  lines(pairs), lines('\ta\tb', 'a\t0\t1', 'c\t1\t0'), lines('\ta\tb', 'a\t0\t1'), lines('\ta\tb', 'a\t1\t1', 'b\t1\t0'),
  lines('\ta\tb', 'a\t\t1', 'b\t1\t0'), lines('\ta\tb', 'a\t0\t1', 'b\t2\t0'), lines('\ta\tb', 'a\t0\tInf', 'b\t2\t0'), lines('\ta\tb', 'a\t0\tx', 'b\t1\t0') ))
  same_dist(text)
same_dist(lines(pairs), 'bray')
same_dist(lines(pairs), 'p')
same_dist(lines(pairs), 'item2')
same_dist(lines(pairs), 'none')


#------------------------------------------------------------------------------
# Trees, by the same parser as read_tree()'s.
#------------------------------------------------------------------------------
for (text in c("((A_1:1,'B 2':2)n:0.5,C:3);", '(A,B);', '(A:0,B:0)r;', "[c](('it''s':1,b[x]_c:1e-1)'a b':.5,:3);", '(A:1,B:2',
               '((A:1,B:2);', '(A:x,B);', "('A,B);", '(A,B),C;', '(A B,C);', '(\u00e9:1,\u4e2d:2);', '(A:1:2,B);', '(A)(B);'))
  for (under in c(FALSE, TRUE)) same_tree(text, under)
expect_error(core_text('.read_tree', text = 'A,B;'), 'can\'t be read as a tree', class = 'mieco_input_error')


#------------------------------------------------------------------------------
# JSON: read as R's program reads it, and written again.
#------------------------------------------------------------------------------
for (text in c(
  '{"a":1,"b":[1,2],"c":["x"],"d":null,"e":[],"f":{},"g":[{"k":true},"z"],"h":"u","i":[null,"Inf"]}', '[1]', '[[1]]', '[[1,2],[3]]', '[null]',
  '[true,false,null]', '[true,"a",1]', ' {"a": [true, null], "b": [null], "c": [1, "NaN", null], "d": [[1], []]} ', '"a\\u00e9\\ud83d\\ude00\\n\\t\\"\\\\\\/\\b\\f\\r\\u0001\\u001f\\u007f"',
  '1e3', '-0.1', '1e400', '0', '123456789012345678', 'null', '{"a":{"b":{"c":[{"d":[1.5,2]}]}}}',
  '', ' ', '{', '[1,]', '[1 2]', '[,1]', '[:]', '{"a":1,"a":2}', '{"a" 1}', '{"a":1,}', '{a:1}', '{"a":1 "b":2}', '01', '[1.]', '+1', '[01]', '1e', '-', '.5',
  '"abc', '["a\nb"]', '[1]]', '[[1] 2]', '[[1],2', "'a'", 'nul', 'nullx', '"\\x"', '"\\ud83d"', '"\\ud83d\\u0041"', '"\\udc00"', '"\\u0000"', '"\\u12"', '"a" "b"', '[tru]', '[""x"]', '{"a":1}}', '}'))
  same_json(text)
deep <- function (n) paste0(strrep('[', n), strrep(']', n))
expect_identical(core_text('.read_json', text = deep(500)), deep(500))
expect_error(core_text('.read_json', text = deep(1e5)), 'too deep', class = 'mieco_input_error')


#------------------------------------------------------------------------------
# The nodes of result files.
#------------------------------------------------------------------------------
long <- c(seq(0, 1, length.out = 1501), NA, NaN, Inf, -Inf)
f    <- ~ a + `b c`
environment(f) <- globalenv()
xs <- list(
  NULL, 1L, c(a = 1.5, b = NA), c(NaN, Inf, 1), c(Inf, NaN), c(TRUE, NA), NA_character_, character(0), list(), integer(0), numeric(0), c(NA, 3L),
  matrix(1:4, 2, dimnames = list(NULL, c('x', 'y'))), matrix(1:4, 2, dimnames = list(r = c('a', 'b'), c = NULL)), matrix(1:4 / 3, 2),
  factor(c('b', NA, 'a'), levels = c('b', 'a')), data.frame(x = 1:3, y = c('a', 'b', NA), stringsAsFactors = FALSE),
  data.frame(x = 1:3)[2, , drop = FALSE], data.frame(row.names = 'r', x = 1), data.frame(), list(a = NULL, b = list(1, 'z')),
  structure(1:2, note = list(k = 'v')), f, quote(g(x, 'a  b')), long, as.double(1:1500), long[1:1001], long[1:1002], long[1:1003],
  c(0.1, 1/3, pi * 1e-300, 5e-324, 1.7976931348623157e308, 1e15, 123456789, -0.3, 2^53 + 2, 100, 0.1 + 0.2, -0, 1e-5, 123456.7),
  bray(ex_counts), shannon(ex_counts), normalize(ex_counts, 'percent') )
for (i in seq_along(xs)) same_node(xs[[i]], i)

for (value in c(
  '{"values":[1]}', '1', '{"type":"tensor"}', '{"type":"double","dim":[2,2],"values":[1]}', '{"type":"double","names":["a"],"values":[1,2]}',
  '{"type":1}', '{"type":"formula"}', '{"type":"double","values":["x"]}', '{"type":"double","values":{}}', '{"type":"integer","values":[1.5]}',
  '{"type":"logical","values":[1]}', '{"type":"string","values":[1]}', '{"type":"double","base64":1}', '{"type":"double","dim":[-1],"values":[]}',
  '{"type":"double","dim":[1],"dimnames":[],"values":[1]}', '{"type":"double","dim":[1],"dimnames":[["a","b"]],"values":[1]}',
  '{"type":"double","dim":[1],"dimnames":[["a"]],"axes":[],"values":[1]}', '{"type":"double","values":[1],"attributes":1}',
  '{"type":"double","values":[1],"attributes":{"dim":{"type":"string","values":["a"]}}}', '{"type":"list","values":[{"type":"double","values":[1]}],"row_names":2}',
  '{"type":"double","values":[],"attributes":{".mieco":{"type":"null"}}}', '{"type":"double","values":[],"attributes":{".mieco":{"type":"list","names":["history"],"values":[{"type":"null"}]}}}',
  paste0('{"type":"double","values":[],"attributes":{', paste0('"a', 1:1001, '":{"type":"null"}', collapse = ','), '}}') ))
  expect_error(core_text('.read_result', text = paste0('{"mieco_result":1,"value":', value, '}')), 'The result file is damaged', class = 'mieco_input_error', info = value)
sparse <- function (dim, names) paste0('{"mieco_result":1,"value":{"type":"list","class":["dgCMatrix"],"names":["i","p","x","Dim","Dimnames"],"values":[{"type":"integer","values":[0]},',
  '{"type":"integer","values":[0,1]},{"type":"double","values":[5]},{"type":"integer","values":', dim, '},{"type":"list","values":[', names, ',{"type":"null"}]}]}}')
expect_error(core_text('.read_result', text = sparse('[2147483647,1]', '{"type":"null"}')), 'names don\'t fit its size', class = 'mieco_input_error')
if (requireNamespace('Matrix', quietly = TRUE)) expect_identical(core_text('.read_result', text = sparse('[2,1]', '{"type":"string","values":["a","b"]}'))$value@Dimnames[[1L]], c('a', 'b'))
for (b in c('', 'AAA', 'AA*A', 'AAAA'))
  expect_error(core_text('.read_result', text = paste0('{"mieco_result":1,"value":{"type":"double","base64":"', b, '"}}')), 'does not hold doubles', class = 'mieco_input_error', info = b)
expect_error(core_text('.read_result', text = '{"mieco_result":1}'), 'it has no value')
expect_error(core_text('.read_result', text = '{"a":1}'), 'not a result file', class = 'mieco_input_error')
expect_error(core_text('.read_result', text = '[1]'), 'not a result file', class = 'mieco_input_error')
expect_error(core_text('.read_result', text = '{"mieco_result":1.5,"value":1}'), 'has version 1.5', class = 'mieco_input_error')
expect_error(core_text('.read_result', text = '{"mieco_result":"1","value":1}'), 'has version ?', fixed = TRUE)
x <- core_text('.read_result', text = '{"mieco_result":1,"value":{"type":"null"},"call":{"fn":["bray"]}}')
expect_identical(x, list(value = NULL, call = '{"fn":["bray"]}'))
expect_null(core_text('.read_result', text = '{"mieco_result":1,"value":{"type":"null"},"call":3}')$call)


#------------------------------------------------------------------------------
# Results as tables.
#------------------------------------------------------------------------------
same_table <- function (x, info, square = FALSE)
  same_text(core_text('.write_table', x = x, square = square), paste(cli_table_text(cli_table(x, if (square) 'matrix')), collapse = ''), info)
m <- unname(as.matrix(ex_counts))
same_table(shannon(ex_counts), 'alpha')
same_table(shannon(m), 'alpha, no names')
same_table(observed(ex_counts), 'alpha, whole numbers')
for (square in c(FALSE, TRUE)) {
  same_table(bray(ex_counts), 'dist', square)
  same_table(bray(m), 'dist, no names', square)
  same_table(bray(ex_counts, clust = 'average'), 'dist, in another order', square)
  same_table(bray(ex_counts, pairs = 1:2), 'dist, missing values', square)
  same_table(bray(ex_counts[1:2, ]), 'dist, one pair', square)
}
odd <- bray(ex_counts[1:3, ], clust = 'average')  # (As many samples as pairs: `order` is no value of a pair.)
attr(odd, 'p') <- c(1.5, NA, 0)
attr(odd, 'Labels') <- c('a\tb', 'c\nd', NA)
same_table(odd, 'dist, more values')
expect_error(core_text('.write_table', x = pcoa(bray(ex_counts))), 'has no table', class = 'mieco_not_native')
expect_error(core_text('.write_table', x = structure(1, .mieco = list(kind = 'other'))), 'has no table')
expect_error(core_text('.write_table', x = 1), 'has no table')
expect_error(core_text('.write_table', x = structure(1, Size = 5L, .mieco = list(kind = 'dist'))), 'has no table')
expect_error(core_text('.write_table'), '`x` is missing')

# Tables of tests, each part, and the levels of a split.
g    <- c('a', 'b', 'a', 'b', 'a', 'b', 'a', 'b', 'a', 'b')
v    <- cbind(shannon = c(1, 5, 2, 6, 3, 7, 2.5, 9, 3.5, 6.5), other = c(3, 1, NA, 1, 5, 9, 2, 6, 5, 3))
part <- function (x, part) paste(cli_table_text(cli_table(x, part)), collapse = '')
k    <- suppressWarnings(alpha_kruskal(v, g, pairwise = TRUE))
s    <- suppressWarnings(alpha_kruskal(v, g, pairwise = TRUE, split = rep(1:3, c(4, 4, 2))))
for (p in c('tests', 'pairwise'))           same_text(core_text('.write_table', x = k, part = p), part(k, p), p)
for (p in c('tests', 'pairwise', 'levels')) same_text(core_text('.write_table', x = s, part = p), part(s, p), p)
same_table(k, 'alpha_kruskal()')
same_table(suppressWarnings(alpha_ttest(v, g, split = rep(as.Date('2024-01-01') + 0:1, each = 5))), 'a split by dates')
expect_error(core_text('.write_table', x = k, part = 'levels'), 'has no part "levels". Its parts: "tests", "pairwise".', fixed = TRUE, class = 'mieco_input_error')
expect_error(core_text('.write_table', x = suppressWarnings(alpha_ttest(v, g)), part = 'x'), 'has one table, so it has no part "x"', class = 'mieco_input_error')
