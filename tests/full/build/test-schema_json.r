# (Build tier.)

#test_that("inst/schema/schema.json is mieco_schema() as it is now", {

  # The file, made by data-raw/schema_json.r, is what programs with neither R nor
  # the core read in place of mieco_schema(). It is made again here, by the same
  # functions, and compared line by line: a line is a function, an argument, a
  # registry's row or a reference.

  use_schema_source('schema_json_data', 'schema_json_lines', 'schema_json_value', 'schema_json_number', 'schema_entry', 'schema_shape_text')

  path <- system.file('schema', 'schema.json', package = 'mieco')
  if (!nzchar(path)) path <- file.path('..', '..', '..', 'inst', 'schema', 'schema.json')
  expect_true(file.exists(path))

  data <- schema_json_data()
  now  <- schema_json_lines(data)
  file <- readLines(path, encoding = 'UTF-8', warn = FALSE)

  # A number of 17 digits (a step of a seq()) to 15, so that no platform's
  # last digit counts.
  short <- function (x) {
    at <- gregexpr('-?[0-9]+\\.[0-9]{15,}(e-?[0-9]+)?', x)
    regmatches(x, at) <- lapply(regmatches(x, at), function (v) sprintf('%.15g', as.numeric(v)))
    x
  }
  now  <- short(now)
  file <- short(file)

  # The text of `desc`, `null` and `auto` is from the installed help pages, as
  # R's Rd parser reads them. Releases from 3.6.3 to 4.5.2 give the same text;
  # a version of R still being developed may not, and there it is left out.
  if (!identical(R.version$status, '')) {
    no_text <- function (x) gsub('"(desc|null|auto)": "([^"\\\\]|\\\\.)*"', '"\\1": ""', x, perl = TRUE)
    now  <- no_text(now)
    file <- no_text(file)
  }

  # The lines that differ, by name, then their order.
  diff <- unique(sub('^ *("[^"]*"): .*$', '\\1', c(setdiff(now, file), setdiff(file, now))))
  how  <- 'inst/schema/schema.json is stale: install mieco, then run Rscript data-raw/schema_json.r.'
  expect_true(length(diff) == 0L, info = paste(how, 'Changed:', paste(utils::head(diff, 20L), collapse = ', ')))
  expect_true(identical(now, file), info = how)

  # What the core holds is made of the same (src/core/schema_data.c): mieco_schema() is
  # what the specifications, the formals and the help pages say now, field by field.
  plain <- function (x) if (!is.list(x)) x else lapply(x[!names(x) %in% if (!identical(R.version$status, '')) c('desc', 'null', 'auto')], plain)
  core  <- mieco_schema()
  fresh <- lapply(stats::setNames(nm = schema_functions()), schema_entry)
  stale <- names(fresh)[!mapply(function (a, b) identical(plain(a), plain(b)), fresh, core[names(fresh)])]
  expect_identical(stale, character(0), info = 'src/core/schema_data.c is stale: install mieco, run Rscript data-raw/schema_json.r, and install it again.')
  expect_identical(names(core), sort(getNamespaceExports('mieco'), method = 'radix'))

  # The schema's shape is that of its version (tests/full/schema/shape.r, which says what a
  # shape is, and when it needs a new version).
  shape <- readLines('../expected/schema_shape.txt')
  expect_identical(schema_shape_text(core), shape,
    info = 'The schema has a new shape: raise SCHEMA_VERSION in tests/full/schema/shape.r, say what changed in ?mieco_schema ("Version"), and run Rscript data-raw/schema_json.r.')
  expect_true(all(vapply(core, function (e) identical(e$schema_version, data$schema_version), NA)))

  # Each function's keys lead to its own arguments, in order.
  arg_names <- function (keys) vapply(keys, function (k) data$arguments[[k]]$name, '')
  same <- vapply(data$functions, function (e)
    identical(arg_names(e$params), as.character(names(formals(get(e$fn))))), logical(1))
  expect_identical(names(same)[!same], character(0))
  expect_identical(sort(names(data$functions)), sort(getNamespaceExports('mieco')))

  # What the writer does with each kind of value.
  expect_identical(
    schema_json_value(list(a = 1L, b = 0.1, c = 1e-10, d = TRUE, e = NULL, f = NA, g = Inf, h = list(), i = 'x "y" \\')),
    '{"a": 1, "b": 0.1, "c": 1e-10, "d": true, "e": null, "f": null, "g": "Inf", "h": [], "i": "x \\"y\\" \\\\"}' )
  expect_identical(schema_json_value(list(default = c(0.5, 3))), '{"default": [0.5, 3]}')
  expect_identical(as.numeric(schema_json_number(0.05 + 2 * 0.05)), 0.05 + 2 * 0.05)
  expect_error(schema_json_value(list(other = 1:2)), '`other` can hold several values')
  expect_error(schema_json_value('a\nb'), 'control character')
  expect_error(schema_json_value(quote(n_cpus())), 'no form in JSON')

  # Any JSON library reads it, and loses nothing.
  if (requireNamespace('jsonlite', quietly = TRUE)) {
    expect_identical(jsonlite::fromJSON(path, simplifyVector = FALSE)$schema_version, data$schema_version)
    read <- jsonlite::fromJSON(path, simplifyVector = FALSE)
    expect_true(identical(schema_json_lines(read), readLines(path, encoding = 'UTF-8', warn = FALSE)))
  }

#})
