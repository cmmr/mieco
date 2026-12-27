# (Build tier.) The core's checks of one value (src/core/schema_values.c), each
# type's errors and other forms, limits, numeric choices, models given as
# parts or formulas, by specs that are made up; and the help text that the
# schema is made of (Rd markup, first sentences, what NULL and "auto" mean).

#test_that("each schema type checks its value", {

  bad  <- function (expr, msg) expect_error(expr, msg, fixed = TRUE, class = 'mieco_input_error')
  st   <- function (type, value, spec = list(), info = NULL) core_value(c(spec, list(type = type)), value, info)
  cols <- list(x = list(class = 'numeric'), g = list(class = 'categorical', levels = c('u', 'v')))

  # More values than the spec takes.
  bad(core_value(list(type = 'integer', max_n = 1L), c(1, 2)), 'takes at most 1 value, not 2.')

  bad(core_value(list(type = 'integer', max_n = 2L), 1:3), 'takes at most 2 values, not 3.')

  bad(st('values', list()), 'must be a vector of values.')
  bad(st('samples', c('x', 'g', 'x'), list(max_n = 2L), info = list(columns = cols)), 'names at most 2 columns.')
  bad(st('samples', c('x', 'g'), list(max_n = 1L), info = list(columns = cols)), 'names at most 1 column.')

  # Features: names, indices, or one logical per feature.
  info <- list(features = c('f1', 'f2'))
  expect_identical(st('features', c(TRUE, FALSE), info = info), c(TRUE, FALSE))
  bad(st('features', c(TRUE, NA), info = info), 'one value per feature (2).')
  bad(st('features', TRUE, info = info), 'one value per feature (2).')
  bad(st('features', list(1:2)), 'must be feature names, indices or a logical vector.')

  # A rank of the taxonomy, matched ignoring case.
  expect_identical(st('rank', 'phylum', info = list(ranks = c('Phylum', 'Genus'))), 'phylum')
  expect_identical(st('rank', 'Order'), 'Order')
  bad(st('rank', ''), 'must name a rank of the taxonomy')
  bad(st('rank', 'Order', info = list(ranks = c('Phylum', 'Genus'))), 'must be one of the ranks: Phylum, Genus.')

  bad(st('column_sets', list(a = 'x'), info = list(columns = cols)), 'must have from 2 to Inf sets, not 1.')
  bad(st('levels', NA, list(of = 'grp'), info = list(columns = cols)), 'must be values of `grp`.')

  # The other forms that a form can give, in words; not those of R alone,
  # nor for a column or level that isn't there.
  bad(core_value(list(type = 'integer', forms = c('integer', 'logical', 'matrix')), 'x'),
      '`a` must be a number. It may also be TRUE or FALSE.')
  says <- function (spec, value) tryCatch(core_value(spec, value, list(columns = cols)), error = conditionMessage)
  expect_identical(says(list(type = 'number', forms = c('number', 'choice', 'list'), choices = c('auto', 'none')), TRUE),
                   '`a` must be a number. It may also be "auto" or "none".')
  expect_identical(says(list(type = 'integer', forms = c('integer', 'matrix')), 'x'), '`a` must be a number.')
  expect_identical(says(list(type = 'columns', class = 'numeric', forms = c('columns', 'values', 'table', 'counts')), 'g'),
                   '`a` must name numeric columns: g is not.')
  expect_identical(says(list(type = 'columns', class = 'numeric', forms = c('columns', 'table')), 'zz'),
                   '`a`: the metadata has no column "zz". Its columns: x, g.')

  # The R objects that only come as another argument's forms.
  expect_identical(st('formula', y ~ x), y ~ x)
  expect_identical(st('formula', 'y ~ x'), 'y ~ x')
  bad(st('formula', 'y'), 'must be a formula.')
  expect_identical(st('list', list(1)), list(1))
  bad(st('list', 1), 'must be a list.')
  expect_identical(st('matrix', diag(2)), diag(2))
  expect_identical(st('function', sum), sum)
  bad(st('function', 'sum'), 'must be a function.')
  d <- stats::dist(1:3)
  expect_identical(st('dist', d), d)
  bad(st('dist', 1:3), 'must be distances.')
  expect_identical(st('counts', list(1:2)), list(1:2))
  expect_error(st('counts', 5), 'must be a count table')
  expect_error(st('ordination', 'x'), 'must be an ordination')
  expect_identical(st('tree', 'x'), 'x')
  expect_error(st('no_such_type', 1), 'unknown schema type "no_such_type"', fixed = TRUE)

  # Limits on one side only, exclusive or not.
  bad(st('number', 0, list(min = 0, exclusive_min = TRUE)), '`a` must be greater than 0.')
  bad(st('number', 2, list(max = 1)), '`a` must be at most 1.')
  bad(st('number', 1, list(max = 1, exclusive_max = TRUE)), '`a` must be less than 1.')
  bad(st('columns', NA), '`a` must name columns of the metadata.')

  # Numeric choices.
  expect_identical(st('choice', 2, list(choices = 1:3)), 2L)
  expect_identical(st('choice', 0.5, list(choices = c(0.5, 1))), 0.5)
  bad(st('choice', 5, list(choices = 1:3)), '`a` must be one of: 1, 2, 3, not "5".')
#})


#test_that("models given as parts or formulas are checked against what the function takes", {

  bad  <- function (expr, msg) expect_error(expr, msg, fixed = TRUE, class = 'mieco_input_error')
  cols <- list(x = list(class = 'numeric'), g = list(class = 'categorical', levels = c('u', 'v')))
  sm   <- function (value, caps = list()) core_value(list(type = 'model', model = caps), value, list(columns = cols))

  # Parts.
  bad(sm(list(terms = 'x', splines = list(list(var = 'x')))), 'takes no spline terms here.')
  bad(sm(list(terms = 'x', random = list(group = 'g')), list(random = 'none')), 'takes no random effects here.')
  bad(sm(list(interactions = list('x'))), 'each interaction joins two or more columns.')
  bad(sm(list(splines = list(list(var = 'x', df = 0.5))), list(splines = TRUE)), 'a spline\'s `df` must be a whole number')
  bad(sm(list(random = list(slope = 'x')), list(random = 'slopes')), '`random` needs a `group`.')
  bad(sm(list(terms = character(0))), 'has no terms.')
  expect_identical(sm(list(terms = 'x', random = list(group = 'g', correlated = FALSE))), '~ x + (1 || g)')
  expect_identical(sm(list(random = list(group = 'g', slope = 'x')), list(random = 'slopes')), '~ (x | g)')

  # Formulas.
  expect_identical(sm(~ x + g), '~x + g')
  expect_identical(sm(y ~ x), 'y ~ x')
  bad(sm(~ x + Condition(g)), 'takes no `Condition()` terms here.')
  bad(sm(~ splines::ns(x, 3)), 'takes no spline terms here.')
  bad(sm(~ s(x)), 'takes no smooth terms (s(), te(), ti(), t2()) here.')
  bad(sm(~ x + z), 'names columns that the metadata doesn\'t have: z.')
#})


#test_that("the schema reads the help pages' text", {

  use_schema_source('rd_section_items', 'rd_text_for', 'first_sentence', 'null_sentence', 'auto_sentence', 'schema_param', 'pseudocount_when')

  # Rd markup as plain text.
  txt <- c(
    '\\name{zz}', '\\alias{zz}', '\\title{Z}',
    '\\description{\\R, \\dots\\cr \\sQuote{a} \\dQuote{b} \\href{https://example.org}{c} % a comment',
    '}',
    '\\section{Arguments}{', '\\itemize{', '\\item No argument named here.', '\\item \\code{k}: the k.', '}}' )
  con <- textConnection(txt)
  rd  <- tools::parse_Rd(con)
  close(con)
  desc <- rd[vapply(rd, function (x) identical(attr(x, 'Rd_tag'), '\\description'), logical(1))][[1L]]
  expect_identical(trimws(gsub('\\s+', ' ', rd_text(desc))), 'R, ... \'a\' "b" c')
  expect_identical(rd_text(structure(list('x'), Rd_tag = '\\dontrun')), '')

  # A section's items name their arguments; an item that names none is
  # skipped.
  old <- SCHEMA_CACHE$rd
  SCHEMA_CACHE$rd <- c(old, list(zz = rd))
  expect_identical(rd_section_items('zz'), list(k = 'the k.'))
  SCHEMA_CACHE$rd <- old
  rm(list = 'section:zz:Arguments', envir = schema_source_env()$SCHEMA_CACHE)

  expect_null(rd_text_for(NULL, 'f', 'x'))
  expect_identical(first_sentence(NULL), '')
  expect_identical(first_sentence('Short.'), 'Short.')
  expect_null(null_sentence(NULL))
  expect_null(auto_sentence(NULL))
  expect_null(auto_sentence('Default: "auto".'))

  # A default is a literal only when it is made of constants.
  expect_false(is_literal(quote(f()(1))))
  expect_error(schema_param('pcoa', 'no_such_arg', NULL), 'no schema spec for `no_such_arg`', fixed = TRUE)
  # A selector whose choices are not a registry's: its norms alone say when
  # `pseudocount` matters.
  expect_identical(length(pseudocount_when('cross_assoc')), 1L)

  # A drawing function's argument for some of its plots only.
  fml <- formals(plot_mieco_titan)$filter
  expect_null(schema_param('plot_mieco_titan', 'filter', fml, plot = 'forest', text = 'Filter.'))
  expect_identical(schema_param('plot_mieco_titan', 'filter', fml, plot = 'curve', text = 'Filter.')$desc, 'Filter.')

  # mieco_schema() with no function: every function's entry, each the one that it gives alone.
  s <- mieco_schema()
  expect_identical(names(s), sort(getNamespaceExports('mieco'), method = 'radix'))
  one <- schema_call('.schema', fn = 'pcoa')
  expect_identical(s$pcoa, one)
  expect_identical(mieco_schema('pcoa'), one)
  expect_identical(names(schema_call('.schema', fn = c('rarefy', 'pcoa'))), c('rarefy', 'pcoa'))
  bad <- function (expr, msg) expect_error(expr, msg, fixed = TRUE, class = 'mieco_input_error')
  bad(mieco_schema('nope'), '`nope` is not a function that mieco_schema() describes')
  bad(schema_call('.schema', fn = c('pcoa', 'nope')), '`nope` is not a function')
  for (x in list(NA_character_, 5, c('pcoa', 'rarefy'), character(0))) bad(mieco_schema(x), '`fn` must be the name of a function.')
#})


#test_that("a plot function refuses a result it can't draw", {

  bad <- function (kind, msg) expect_error(mieco_check('plot_volcano', list(), kind = kind), msg, fixed = TRUE, class = 'mieco_input_error')
  bad('no_such_kind', 'kind "no_such_kind", which has no plot.')
  bad('dist', 'kind "dist", whose plots are plot_')
  bad(bray(mieco::ex_counts, cpus = 1L), 'whose plots are plot_heatmap()')
  none <- structure(list(), class = 'mieco', .mieco = list(kind = names(mieco_schema('plot_volcano')$kinds)[[1L]], plots = character(0)))
  bad(none, 'its plots are none.')
#})
