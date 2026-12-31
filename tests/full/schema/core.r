# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# src/core/schema_data.c: the entries of every function (schema_entry(),
# entries.r) as the core holds them, for mieco_schema(), mieco_check() and
# mieco_resolve() in every binding (plans/core_schema.md). Written by
# data-raw/schema_json.r; tests/full/build/test-schema_json.r fails when it is
# stale.
#
# A value is text, which src/core/schema_read.c reads back as the same value,
# type and all:
#
#   _  T  F  N        NULL, TRUE, FALSE, NA
#   5L  0.5  Inf      an integer, a double
#   'text'  Ns        a string ('' is a quote inside one), a missing one
#   (1L 2L)  (s)      a vector of several values; of none (l, i, d, s: its type)
#   [ ... ]           a list
#   {name:... }       a list with names
#   @12               argument 12, each distinct one of which is there once
#   #norms  #norms(1 5)   the rows of a registry, or those numbered so


# The value as text. `x` is of the kinds above, or the generator stops.
schema_core_value <- function (x) {
  if (inherits(x, 'schema_ref')) return (unclass(x))
  if (is.null(x)) return ('_')
  if (length(bad <- setdiff(names(attributes(x)), 'names')))
    stop('A value of the schema has the attribute `', bad[[1L]], '`: the core has no form for it.')
  if (is.list(x)) {
    v <- vapply(x, schema_core_value, '', USE.NAMES = FALSE)
    if (!length(x)) return (if (is.null(names(x))) '[]' else '{}')
    if (is.null(names(x))) return (paste0('[', paste(v, collapse = ' '), ']'))
    if (!all(grepl('^[A-Za-z0-9_.]+$', names(x)))) stop('A name in the schema is no plain word: ', paste(names(x), collapse = ', '))
    return (paste0('{', paste0(names(x), ':', v, collapse = ' '), '}'))
  }
  if (!is.null(names(x))) stop('A vector of the schema has names: the core has no form for it.')
  one <- switch(
    typeof(x),
    logical   = ifelse(is.na(x), 'N', ifelse(x, 'T', 'F')),
    integer   = paste0(x, 'L'),
    double    = schema_core_number(x),
    character = ifelse(is.na(x), 'Ns', paste0("'", gsub("'", "''", enc2utf8(x), fixed = TRUE), "'")),
    stop('A ', typeof(x), ' of the schema has no form in the core.') )
  if (anyNA(x) && is.numeric(x)) stop('A missing number of the schema has no form in the core.')
  if (length(x) == 1L) return (one)
  if (!length(x)) return (paste0('(', c(logical = 'l', integer = 'i', double = 'd', character = 's')[[typeof(x)]], ')'))
  paste0('(', paste(one, collapse = ' '), ')')
}

# (As schema_json_number(), but that a number is no string.)
schema_core_number <- function (x) gsub('"', '', schema_json_number(x), fixed = TRUE)


# A text as C strings of at most `most` bytes each, so that none is longer than
# what C99 has every compiler take (4,095 characters). In ASCII, whatever the
# text.
schema_core_strings <- function (text, most = 3000L) {
  b <- as.integer(charToRaw(enc2utf8(text)))
  vapply(split(b, (seq_along(b) - 1L) %/% most), function (v) {
    out  <- ifelse(v < 128L, rawToChar(as.raw(pmin(v, 127L)), multiple = TRUE), sprintf('\\%03o', v))
    # (No `??`, which begins a trigraph.)
    out[v %in% c(34L, 92L, 63L)] <- c('"' = '\\"', '\\' = '\\\\', '?' = '\\?')[out[v %in% c(34L, 92L, 63L)]]
    paste0('"', paste(out, collapse = ''), '"')
  }, '', USE.NAMES = FALSE)
}


# The file's lines.
schema_core_lines <- function () {

  fns  <- schema_functions()
  text <- character(0)                       # The C strings, one after another,
  put  <- function (x) {                     # and where a value begins in them.
    at   <- length(text)
    text <<- c(text, schema_core_strings(schema_core_value(x)))
    at
  }
  ref  <- function (x) structure(x, class = 'schema_ref')
  str  <- function (x) if (length(x) && !is.na(x)) paste0('"', x, '"') else 'NULL'
  all_words <- function (x) if (length(x)) str(paste(x, collapse = ' ')) else 'NULL'

  # The registries.
  regs <- names(SCHEMA_REGISTRIES)
  rows <- lapply(stats::setNames(nm = regs), registry_choices)
  ids  <- lapply(rows, vapply, `[[`, '', 'id')
  row_lines <- unlist(lapply(regs, function (from) vapply(rows[[from]], function (r)
    paste0('  { "', from, '", ', str(r$id), ', ', put(r), ' },'), '')))

  # Each distinct argument once.
  pool  <- list()
  texts <- character(0)
  args   <- function (l) lapply(l, function (p) {
    if (!is.null(p$from)) {
      at <- match(vapply(p$choices, `[[`, '', 'id'), ids[[p$from]])
      if (!identical(p$choices, rows[[p$from]][at])) stop('`', p$name, '` has choices that differ from its registry\'s rows.')
      p$choices <- ref(paste0('#', p$from, if (!identical(at, seq_along(ids[[p$from]]))) paste0('(', paste(at, collapse = ' '), ')')))
    }
    text <- schema_core_value(p)
    at   <- match(text, texts)
    if (is.na(at)) {
      at <- length(pool) + 1L
      pool[[at]]  <<- p
      texts[[at]] <<- text
    }
    ref(paste0('@', at - 1L))
  })
  in_split <- function (s) { if (!is.null(s$args)) s$args <- args(s$args); s }

  fn_line <- function (fn) {
    e <- schema_entry(fn)
    e$params <- args(e$params)
    if (!is.null(e$split)) e$split <- in_split(e$split)
    if (!is.null(e$kinds)) e$kinds <- lapply(e$kinds, function (k) {
      k$args <- args(k$args)
      if (!is.null(k$split)) k$split <- in_split(k$split)
      k
    })
    least <- if (is.na(SPLIT_LEAST[fn])) 2L else SPLIT_LEAST[[fn]]
    paste0('  { ', str(fn), ', ', put(e), ', ', all_words(e$returns$kind), ', ', least, ', ', as.integer(fn %in% SPLIT_ONE_GROUP), ', ',
           all_words(SPLIT_FNS[[fn]]$na_ok), ' },')
  }
  fn_lines  <- vapply(fns, fn_line, '', USE.NAMES = FALSE)
  cmd_lines <- vapply(SCHEMA_COMMANDS, fn_line, '', USE.NAMES = FALSE)

  arg_at     <- vapply(pool, put, 0L)
  kind_lines <- vapply(plot_kinds(), function (k) paste0('  { ', str(k), ', ', all_words(kind_plots(k)), ' },'), '', USE.NAMES = FALSE)

  c('// Copyright (c) 2026 mieco authors',
    '// Licensed under the MIT License: https://opensource.org/license/mit',
    '//',
    '// Written by data-raw/schema_json.r from the specifications in',
    '// tests/full/schema/ and the help pages: do not edit. The form of the text is',
    '// described in tests/full/schema/core.r.',
    '',
    '#include "mi_schema.h"',
    '',
    paste0('const int MI_SCHEMA_VERSION = ', SCHEMA_VERSION, ';'),
    '',
    'const char *const MI_SCHEMA_TEXT[] = {', paste0('  ', text, ','), '  0', '};',
    '',
    '// Each function: where its entry begins; the kinds of its result; the fewest',
    '// samples that a level of a split can have, whether one group in a level will',
    '// do, and the arguments whose missing values leave no sample out.',
    'const mi_schema_fn_t MI_SCHEMA_FNS[] = {', fn_lines, '  { 0, 0, 0, 0, 0, 0 }', '};',
    '',
    '// The commands that are no function of R\'s: with an entry, and in no list.',
    'const mi_schema_fn_t MI_SCHEMA_COMMANDS[] = {', cmd_lines, '  { 0, 0, 0, 0, 0, 0 }', '};',
    '',
    '// Where each distinct argument begins.',
    'const int MI_SCHEMA_ARGS[] = {', paste0('  ', vapply(split(arg_at, (seq_along(arg_at) - 1L) %/% 20L), paste, '', collapse = ', '), ','), '};',
    paste0('const int MI_SCHEMA_N_ARGS = ', length(arg_at), ';'),
    '',
    '// The rows of the registries.',
    'const mi_schema_row_t MI_SCHEMA_ROWS[] = {', row_lines, '  { 0, 0, 0 }', '};',
    '',
    '// The kinds of result that have plots, and these, the default first.',
    'const mi_schema_kind_t MI_SCHEMA_KINDS[] = {', kind_lines, '  { 0, 0 }', '};')
}
