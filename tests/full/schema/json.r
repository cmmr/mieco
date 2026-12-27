# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# inst/schema/schema.json: mieco_schema() as a file, for programs with neither R
# nor the core. Shared by data-raw/schema_json.r, which writes it, and
# tests/full/build/test-schema_json.r, which fails when it is stale. It is
# written here in base R rather than with jsonlite, so that the test can make
# the text again wherever it runs, and so that the text depends on nothing but
# mieco (plans/fn_schema.md, "schema.json (2026-12-24)").


# What the file says of itself. Its layout is described in full in
# plans/fn_schema.md, and the fields of an entry and of an argument in
# ?mieco_schema.
SCHEMA_JSON_ABOUT <- paste(
  'The arguments, results and rules of every function of the R package mieco, as mieco_schema() gives them',
  '(its help page describes every field), for programs that have no R.',
  '`functions` has an entry per function, by name. Its `params`, and the `args` in its `kinds` and `split`,',
  'are keys of `arguments`, which holds each distinct argument once: look each key up there.',
  'A key means nothing outside this version of the file; the argument\'s name is its `name`.',
  'An argument with `from` is chosen from a registry: its `choices` are keys of `registries[from]`,',
  'whose rows describe the methods, metrics or normalizations. A row\'s `citation` has keys of `references`, separated by spaces.',
  'A field that can hold several values is always an array, also when it holds one, except `default`,',
  'which is an array only when the default is several values.',
  'A `default` of null is R\'s NULL (or its NA, where null is one of the `choices`); no `default` at all: the argument is `required` (or is `...`).',
  'With `default_expr`, R code, the default is worked out by the function: do not give the argument.',
  'Elsewhere null is a missing value. "Inf" is infinity.',
  'Arguments with `r_only` take an R object or a setting of the R session.',
  '`mieco` is the version described; `schema_version` changes when a field of an entry does (?mieco_schema, "Version"), and `format` when this layout does.',
  'Made by data-raw/schema_json.r.' )


# The fields of `x` that can hold several values, as lists, which
# schema_json_value() writes as arrays however many they hold. (R has no
# difference between a value and a vector of one.)
schema_json_arrays <- function (x, fields) {
  for (f in intersect(fields, names(x))) x[[f]] <- unname(as.list(x[[f]]))
  x
}

# The same for a condition, and for a rule, whose elements are names or
# conditions.
schema_json_condition <- function (x) {
  if (!is.list(x)) return (x)
  if (!is.null(x[['any']])) x[['any']] <- lapply(x[['any']], schema_json_condition)
  schema_json_arrays(x, c('is', 'not', 'some', 'none'))
}
schema_json_rule <- function (x) {
  for (f in intersect(c('when', 'one_of', 'any_of', 'requires', 'forbids'), names(x)))
    x[[f]] <- lapply(unname(as.list(x[[f]])), schema_json_condition)
  x
}


#------------------------------------------------------------------------------
# The contents, as R lists.
#------------------------------------------------------------------------------
schema_json_data <- function () {

  # (The version is the file's, once.)
  schema <- lapply(stats::setNames(nm = schema_functions()), function (fn) { e <- schema_entry(fn); e$schema_version <- NULL; e })

  by_id <- function (rows) stats::setNames(rows, vapply(rows, `[[`, '', 'id'))
  needs <- function (x) {
    if (!is.null(x[['needs']])) x[['needs']] <- schema_json_arrays(x[['needs']], 'values')
    x
  }

  rows       <- lapply(stats::setNames(nm = names(SCHEMA_REGISTRIES)), function (from) by_id(registry_choices(from)))
  registries <- lapply(rows, lapply, function (row)
    needs(schema_json_arrays(row, c('aliases', 'settings', 'default_settings', 'colors'))))

  # Each distinct argument once, by its name and the first place it is in:
  # "cpus@ace", "n_features@plot_bar:lefse". (Numbers instead would shift
  # when an argument is added.)
  pool  <- list()
  texts <- character(0)
  key   <- function (p, place) {
    if (!is.null(p[['from']])) {
      ids <- vapply(p[['choices']], `[[`, '', 'id')
      if (!identical(by_id(p[['choices']]), rows[[p[['from']]]][ids]))
        stop('`', p[['name']], '` of ', place, ' has choices that differ from its registry\'s rows.')
      p[['choices']] <- ids
    }
    p[['when']] <- schema_json_rule(p['when'])$when
    p      <- schema_json_arrays(p, c('choices', 'forms', 'methods', 'made_by', 'choices_not'))
    text   <- schema_json_value(p)
    i      <- match(text, texts)
    if (is.na(i)) {
      i <- length(pool) + 1L
      texts[[i]] <<- text
      pool[[paste0(p[['name']], '@', place)]] <<- p
    }
    names(pool)[[i]]
  }
  keys  <- function (args, place) lapply(args, key, place = place)
  split <- function (x, place) {
    if (is.null(x)) return (NULL)
    if (!is.null(x[['args']]))       x[['args']]       <- keys(x[['args']], paste0(place, ':split'))
    if (!is.null(x[['one_figure']])) x[['one_figure']] <- lapply(x[['one_figure']], schema_json_condition)
    schema_json_arrays(x, 'shared_axes')
  }

  functions <- lapply(schema, function (e) {
    e         <- needs(e)
    e[['returns']] <- schema_json_arrays(e[['returns']], c('class', 'kind', 'plots', 'parts'))
    e[['rules']]   <- if (!is.null(e[['rules']])) lapply(e[['rules']], schema_json_rule)
    e[['params']]  <- keys(e[['params']], e[['fn']])
    e[['split']]   <- split(e[['split']], e[['fn']])
    if (!is.null(e[['kinds']])) {
      e[['kinds']] <- e[['kinds']][sort(names(e[['kinds']]), method = 'radix')]
      for (k in names(e[['kinds']])) {
        x       <- schema_json_arrays(e[['kinds']][[k]], 'plots')
        place   <- paste0(e[['fn']], ':', k)
        x[['args']]  <- keys(x[['args']], place)
        x[['rules']] <- if (!is.null(x[['rules']])) lapply(x[['rules']], schema_json_rule)
        x[['split']] <- split(x[['split']], place)
        e[['kinds']][[k]] <- x
      }
    }
    e
  })

  # The references that the registries' rows cite.
  cited <- unlist(lapply(rows, lapply, `[[`, 'citation'))
  cited <- sort(unique(unlist(strsplit(cited[!is.na(cited)], ' ', fixed = TRUE))), method = 'radix')
  refs  <- list_references(cited)
  refs  <- lapply(seq_len(nrow(refs)), function (i) as.list(refs[i, ]))

  list(
    format     = 1L,
    about      = SCHEMA_JSON_ABOUT,
    mieco      = as.character(utils::packageVersion('mieco')),
    schema_version = SCHEMA_VERSION,
    functions  = functions,
    arguments  = pool[sort(names(pool), method = 'radix')],
    registries = registries,
    references = stats::setNames(refs, cited) )
}


#------------------------------------------------------------------------------
# A value as JSON, on one line. `field` is the name it has in its object.
#------------------------------------------------------------------------------
schema_json_value <- function (x, field = '') {

  if (is.null(x)) return ('null')

  if (is.list(x)) {
    if (is.null(names(x)))
      return (paste0('[', paste(vapply(x, schema_json_value, ''), collapse = ', '), ']'))
    if (!length(x)) return ('{}')
    vals <- vapply(seq_along(x), function (i) schema_json_value(x[[i]], names(x)[[i]]), '')
    return (paste0('{', paste0(schema_json_string(names(x)), ': ', vals, collapse = ', '), '}'))
  }

  out <- if (is.character(x))    schema_json_string(x)
         else if (is.logical(x)) ifelse(x, 'true', 'false')
         else if (is.numeric(x)) schema_json_number(x)
         else stop('`', field, '`: a ', class(x)[[1L]], ' has no form in JSON.')
  out[is.na(x)] <- 'null'

  if (length(x) == 1L) return (out)
  if (field != 'default') stop('`', field, '` can hold several values: name it in schema_json_data().')
  paste0('[', paste(out, collapse = ', '), ']')
}

schema_json_string <- function (x) {
  x <- gsub('\\', '\\\\', enc2utf8(x), fixed = TRUE)
  x <- gsub('"', '\\"', x, fixed = TRUE)
  if (any(ctrl <- grepl('[\\x01-\\x1f]', x, perl = TRUE))) stop('A control character in: ', x[ctrl][[1L]])
  paste0('"', x, '"')
}

# 15 significant digits where they give the number back, as they do for one
# written in the code; else 17, which always do (0.05 + 2 * 0.05).
schema_json_number <- function (x) {
  out  <- sprintf('%.15g', x)
  long <- is.finite(x) & suppressWarnings(as.numeric(out)) != x
  out[long] <- sprintf('%.17g', x[long])
  out[is.infinite(x)] <- ifelse(x[is.infinite(x)] > 0, '"Inf"', '"-Inf"')
  out
}


#------------------------------------------------------------------------------
# The file's lines: one for each function's entry, argument, registry row and
# reference, so that a difference between versions shows what changed.
#------------------------------------------------------------------------------
schema_json_lines <- function (data = schema_json_data()) {

  comma <- function (n) c(rep(',', n - 1L), '')
  block <- function (x, indent, end = '') {
    vals <- vapply(seq_along(x), function (i) schema_json_value(x[[i]], names(x)[[i]]), '')
    c('{', paste0(indent, '  ', schema_json_string(names(x)), ': ', vals, comma(length(x))), paste0(indent, '}', end))
  }
  # `head`, then the block opened on the same line.
  named <- function (head, lines) c(paste0(head, lines[[1L]]), lines[-1L])

  regs <- data$registries
  c('{',
    paste0('  "format": ', schema_json_value(data$format), ','),
    paste0('  "about": ',  schema_json_value(data$about), ','),
    paste0('  "mieco": ',  schema_json_value(data$mieco), ','),
    paste0('  "schema_version": ', schema_json_value(data$schema_version), ','),
    named('  "functions": ', block(data$functions, '  ', ',')),
    named('  "arguments": ', block(data$arguments, '  ', ',')),
    '  "registries": {',
    unlist(lapply(seq_along(regs), function (i)
      named(paste0('    ', schema_json_string(names(regs)[[i]]), ': '), block(regs[[i]], '    ', comma(length(regs))[[i]])))),
    '  },',
    named('  "references": ', block(data$references, '  ')),
    '}')
}
