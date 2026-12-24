# (Build tier.)

#test_that("inst/schema/schema.json is mieco_schema() as it is now", {

  # The file, made by data-raw/schema_json.r, is what programs with no R read
  # in place of mieco_schema(). It is made again here, by the same functions,
  # and compared line by line: a line is a function, an argument, a registry's
  # row or a reference.

  source('../schema_json.r', local = TRUE)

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
    read <- jsonlite::fromJSON(path, simplifyVector = FALSE)
    expect_true(identical(schema_json_lines(read), readLines(path, encoding = 'UTF-8', warn = FALSE)))
  }

#})
