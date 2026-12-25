# Writes src/cli/schema_data.c: what the C command-line program knows of
# mieco's functions, from the schema of the R package (mieco_schema()), so
# that the two programs have the same flags, limits, choices and help.
#
#   R_LIBS=<where mieco is installed> Rscript data-raw/cli_schema.r
#
# Run it with a package installed from the same sources, after a change to
# the schema of a native function, or to which functions are native.
# tests/full/build/test-cli_c.r fails while the file is stale.

cli_schema_c <- function () {

  ns    <- asNamespace('mieco')
  said_of <- ns$MSG_LABELS
  # The functions the program runs: the native ones, but those that take
  # the samples' metadata (or split, or draw), or another function's result,
  # which it has no reader for yet (plans/cli_native.md, the second stage).
  # It refuses those as it
  # does a function that is not native, with the R program's name.
  fns   <- Filter(function (fn) {
    entry <- ns$schema_entry(fn)
    takes <- vapply(entry$params, `[[`, '', 'name')
    is.null(ns$cli_selector(fn)) && is.null(entry$split) && is.null(entry$plot) && !'data' %in% takes && 'counts' %in% takes
  }, ns$native_functions())
  str   <- function (x) if (is.null(x) || is.na(x)) 'NULL' else
    paste0('"', gsub('\n', '\\n', gsub('"', '\\"', gsub('\\', '\\\\', enc2utf8(x), fixed = TRUE), fixed = TRUE), fixed = TRUE), '"')
  num   <- function (x) if (is.null(x)) 'NONE' else ns$number_text(as.double(x))
  words <- function (x) str(paste(x, collapse = ' '))
  flag  <- function (x) as.integer(isTRUE(x))

  # The arguments, each kind of one once.
  TYPES <- c(counts = 'P_COUNTS', tree = 'P_TREE', dist = 'P_DIST', choice = 'P_CHOICE',
             integer = 'P_INTEGER', number = 'P_NUMBER', logical = 'P_LOGICAL')
  FROM  <- c(norms = 'FROM_NORMS', 'metrics:alpha' = 'FROM_ALPHA', 'metrics:beta' = 'FROM_BETA')
  param <- function (s) {
    if (!s$type %in% names(TYPES)) stop('src/cli has no type "', s$type, '", of `', s$name, '`')
    if (length(bad <- setdiff(s$forms, c('integer', 'choice', 'logical', 'function')))) stop('src/cli has no form ', bad)
    ids  <- if (is.null(s$from)) s$choices else vapply(s$choices, `[[`, '', 'id')
    dflt <- s[['default']]
    # (`margin` is for matrices in R.)
    if (ns$cli_sided(s)) s$desc <- gsub('[,;]? [(]?see `margin`[)]?', '', s$desc)
    paste0('  { ', paste(c(
      str(s$name), TYPES[[s$type]], if (is.null(s$from)) 'FROM_NONE' else FROM[[s$from]],
      if (is.null(ids)) 'NULL' else words(ids), flag(is.numeric(ids)),
      num(s[['min']]), num(s[['max']]), flag(s$exclusive_min), flag(s$exclusive_max),
      flag('logical' %in% s$forms), flag(identical(as.integer(s$max_n), 1L)), flag(s$required), flag(s$r_only),
      flag(!is.null(s$null)), flag(!is.null(s$auto)),
      if (!length(dflt)) 'NULL' else str(paste(if (is.logical(dflt)) tolower(dflt) else dflt, collapse = ' ')),
      paste0('\n    ', str(s$desc)) ), collapse = ', '), ' },')
  }

  # The rules between arguments: a message, and when it is said.
  rule <- function (r) {
    if (length(setdiff(names(r), c('when', 'forbids', 'why')))) stop('src/cli has no such rule')
    is_metric <- vapply(r$when, function (c) identical(c$param, 'metric') && setequal(names(c), c('param', 'is')), NA)
    is_tree   <- vapply(r$when, function (c) identical(c, list(param = 'tree', not_null = TRUE)), NA)
    if (!all(is_metric | is_tree) || sum(is_metric) > 1L || length(r$forbids) != 1L) stop('src/cli has no such rule')
    x <- r$forbids[[1L]]
    if (is.list(x) && !setequal(names(x), c('param', 'is'))) stop('src/cli has no such rule')
    yes  <- function (nm) TRUE
    said <- ns$rule_problems(
      list(r), given = yes, set = yes, r_only = function (nm) FALSE,
      value = function (nm) if (is.list(x) && nm == x$param) x$is[[1L]] else if (any(is_metric) && nm == 'metric') r$when[[which(is_metric)]]$is[[1L]] else 1 )
    list(
      metrics = if (any(is_metric)) r$when[[which(is_metric)]]$is, tree = any(is_tree),
      arg = if (is.list(x)) x$param else x, is = if (is.list(x)) x$is, message = said[[1L]]$message )
  }

  params <- character(0)
  rules  <- character(0)
  rows   <- character(0)
  for (fn in fns) {
    entry <- ns$schema_entry(fn)
    if (!is.null(ns$cli_selector(fn)) || !is.null(entry$split) || !is.null(entry$plot)) stop('src/cli can\'t run ', fn, '()')
    kind  <- entry$returns$kind
    if (!kind[[1L]] %in% c('alpha', 'dist') || length(entry$returns$parts)) stop('src/cli has no table for ', fn, '()')

    specs <- ns$cli_specs(fn)
    labs  <- as.list(stats::setNames(paste0('--', names(specs)), names(specs)))
    at    <- integer(0)
    for (s in specs) {
      p <- param(s)
      if (!p %in% params) params <- c(params, p)
      at <- c(at, match(p, params) - 1L)
    }
    # Rules that are the same for several functions, once.
    from <- length(rules)
    own  <- ns$with_msg_labels(labs, {
      said_of$specs <- specs
      vapply(entry$rules, function (r) {
        r <- rule(r)
        paste0('  { ', paste(c(if (is.null(r$metrics)) 'NULL' else words(r$metrics), flag(r$tree), str(r$arg),
                               if (is.null(r$is)) 'NULL' else words(r$is), paste0('\n    ', str(r$message))), collapse = ', '), ' },')
      }, '')
    })
    if (length(own)) {
      if (length(own) == 1L && own %in% rules) from <- match(own, rules) - 1L else rules <- c(rules, own)
    }
    title <- Find(function (x) identical(attr(x, 'Rd_tag'), '\\title'), ns$rd_page(fn))
    title <- trimws(gsub('\\s+', ' ', ns$rd_text(title)))
    rows  <- c(rows, paste0('  { ', paste(c(
      str(fn), if (kind[[1L]] == 'dist') 'KIND_DIST' else 'KIND_ALPHA', length(at), paste0('{ ', paste(at, collapse = ', '), ' }'),
      if (length(own)) from else 0, length(own), str(title) ), collapse = ', '), ' },'))
  }

  norms  <- ns$NORMS
  others <- setdiff(ns$schema_functions(), fns)
  reason <- vapply(others, function (fn) if (is.null(ns$cli_reason(fn))) NA_character_ else ns$cli_reason(fn), '')

  c('// Copyright (c) 2026 mieco authors',
    '// Licensed under the MIT License: https://opensource.org/license/mit',
    '//',
    '// Written by data-raw/cli_schema.r from mieco_schema(): do not edit.',
    '',
    '#include "schema.h"',
    '',
    '#define NONE NAN   // No limit.',
    '',
    '// The arguments: name, type, registry, choices and whether they are',
    '// numbers, limits and whether each is excluded, forms, one value only,',
    '// required, a file (or not recorded), NULL allowed, "auto", default,',
    '// description.',
    'const cli_param_t CLI_PARAMS[] = {', params, '};', '',
    '// Metrics, whether a tree is given, the argument refused, its values.',
    'const cli_rule_t CLI_RULES[] = {', rules, '};', '',
    'const cli_fn_t CLI_FNS[] = {', rows, '  { NULL, 0, 0, { 0 }, 0, 0, NULL }', '};', '',
    '// Those that only the program on R runs, and why some have no command.',
    'const cli_other_t CLI_OTHERS[] = {',
    paste0('  { ', vapply(others, str, ''), ', ', vapply(reason, str, ''), ' },'), '  { NULL, NULL }', '};', '',
    '// NORMS (R/norms.r): id, name, other names.',
    'const cli_name_t CLI_NORMS[] = {',
    paste0('  { ', vapply(norms$id, str, ''), ', ', vapply(norms$name, str, ''), ', ', vapply(norms$alt_ids, str, ''), ' },'),
    '  { NULL, NULL, NULL }', '};')
}

if (sys.nframe() == 0L) {
  con <- file('src/cli/schema_data.c', 'wb')
  writeLines(cli_schema_c(), con, sep = '\n', useBytes = TRUE)
  close(con)
}
