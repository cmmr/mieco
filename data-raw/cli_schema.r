# Writes src/cli/schema_data.c, what the C command-line program knows of
# mieco's functions, from the schema of the R package (mieco_schema()), so
# that the two programs have the same flags, limits, choices and help. (What a
# call's arguments must be, and what `mieco schema` prints, it has of the core:
# src/core/schema_data.c, data-raw/schema_json.r.)
#
#   R_LIBS=<where mieco is installed> Rscript data-raw/cli_schema.r
#
# Run it with a package installed from the same sources, after a change to
# the schema of a native function, or to which functions are native: it is all
# that a new native function needs, and it writes src/cli/tests/cases.json too
# (data-raw/cli_cases.r). tests/full/build/test-cli_c.r fails while a file is stale.

# Native functions that the program in C does not run yet, each with what it
# lacks for them. (tests/full/cli_c.r reads the list from here.) None now: a
# function that becomes native is in the program once this script has run,
# unless its schema has something that the script stops at.
CLI_C_LATER <- character(0)

# The functions the program runs: the native ones, but those above, and those
# that no command runs (CLI_REASONS, R/cli.r).
cli_c_functions <- function (ns = asNamespace('mieco')) c(setdiff(ns$native_functions(), c(CLI_C_LATER, names(ns$CLI_REASONS))), names(cli_c_plots(ns)))

# The commands that are no function, but have an entry: last among the others.
CLI_C_COMMANDS <- 'predict'

# The plots that the core draws of results (.plots, core_draws() in R/plot_core.r), by the
# function that draws them in R, which is a command: the kinds of result of each. (Those that a
# function makes of a table, such as plot_abundance()'s, are native functions: NATIVE_DRAWS.)
cli_c_plots <- function (ns = asNamespace('mieco')) {
  drawn <- .Call(ns$C_mieco_call, '.plots', list(), 1L)
  fns   <- grep('^plot_', ns$schema_functions(), value = TRUE)
  out   <- lapply(stats::setNames(nm = sort(fns, method = 'radix')), function (fn) {
    entry <- ns$mieco_schema(fn)
    if (!is.null(entry$plot)) Filter(function (k) entry$plot %in% drawn[[k]], names(entry$kinds))
  })
  out[lengths(out) > 0L]
}

cli_schema_c <- function () {

  ns    <- asNamespace('mieco')
  fns   <- cli_c_functions(ns)
  str   <- function (x) if (is.null(x) || !length(x) || is.na(x)) 'NULL' else
    paste0('"', gsub('\n', '\\n', gsub('"', '\\"', gsub('\\', '\\\\', enc2utf8(x), fixed = TRUE), fixed = TRUE), fixed = TRUE), '"')
  num   <- function (x) if (is.null(x)) 'NONE' else if (is.infinite(x)) paste0(if (x < 0) '-', 'INFINITY') else ns$number_text(as.double(x))
  lower <- function (x) if (is.logical(x)) tolower(x) else x
  words <- function (x) {
    if (any(grepl(' ', x, fixed = TRUE))) stop('src/cli has no values with a space: ', x)
    if (length(x)) str(paste(lower(x), collapse = ' ')) else 'NULL'
  }
  flag  <- function (x) as.integer(isTRUE(x))
  row   <- function (...) paste0('  { ', paste(c(...), collapse = ', '), ' },')
  known <- function (x, what, of) { if (length(bad <- setdiff(x, names(what)))) stop('src/cli has no ', of, ' "', bad[[1L]], '"'); unname(what[x]) }

  #--------------------------------------------------------
  # The arguments, each kind of one once.
  #--------------------------------------------------------
  TYPES <- c('counts', 'metadata', 'dist', 'tree', 'result', 'ordination', 'alpha', 'table', 'object', 'choice', 'integer', 'number', 'logical',
             'string', 'samples', 'columns', 'features', 'levels', 'rank', 'model', 'formula', 'column_sets', 'list', 'values', 'matrix', 'function')
  TYPES <- stats::setNames(paste0('P_', toupper(TYPES)), TYPES)
  params <- character(0)
  param  <- function (s) {
    forms <- setdiff(s$forms, s$type)
    if (length(forms) > 6L) stop('src/cli: `', s$name, '` has too many forms')
    ids   <- if (is.null(s$from)) s$choices else vapply(s$choices, `[[`, '', 'id')
    # (NA, "none of them", is a default that no flag gives.)
    ids   <- ids[!is.na(ids)]
    dflt  <- if (!anyNA(s[['default']])) s[['default']]
    # (`margin` is for matrices in R.)
    if (ns$cli_sided(s)) s$desc <- gsub('[,;]? [(]?see `margin`[)]?', '', s$desc)
    x <- paste0('  { ', paste(c(
      str(s$name), known(s$type, TYPES, 'type'), if (length(forms)) paste0('{ ', paste(known(forms, TYPES, 'form'), collapse = ', '), ' }') else '{ 0 }',
      str(s$from), if (is.null(ids)) 'NULL' else words(ids), flag(is.numeric(ids)),
      num(s[['min']]), num(s[['max']]), flag(s$exclusive_min), flag(s$exclusive_max),
      if (is.null(s$max_n) || is.infinite(s$max_n)) 0 else s$max_n, flag(s$required), flag(s$r_only),
      flag(!is.null(s$auto)), flag(s$vary),
      if (length(dflt)) c(character = 'DFLT_TEXT', numeric = 'DFLT_NUMBER', integer = 'DFLT_NUMBER', logical = 'DFLT_LOGICAL')[[class(dflt)[[1L]]]]
      else if (!is.null(s$default_expr)) 'DFLT_SET' else 'DFLT_NONE',
      if (length(dflt)) str(paste(lower(dflt), collapse = ' ')) else 'NULL',
      paste0('\n    ', str(s$desc)) ), collapse = ', '), ' },')
    if (!x %in% params) params <<- c(params, x)
    match(x, params) - 1L
  }
  args <- integer(0)
  give <- function (specs) {
    at   <- length(args)
    args <<- c(args, vapply(specs, param, 0))
    c(at, length(specs))
  }

  rows    <- character(0)
  methods <- character(0)
  figures <- cli_c_plots(ns)
  # (The graphical ones have no name of their own.)
  named   <- function (specs) lapply(stats::setNames(nm = names(specs)), function (nm) c(specs[[nm]], if (is.null(specs[[nm]]$name)) list(name = nm)))
  for (fn in c(fns, CLI_C_COMMANDS)) {
    entry <- ns$mieco_schema(fn)
    # (CLI_OWN: one that draws what it makes of a table.)
    draws <- if (fn %in% names(figures)) entry$plot else if (fn %in% ns$NATIVE_DRAWS) 'own'
    sel   <- ns$cli_selector(fn)
    if (!is.null(entry$plot) && is.null(draws)) stop('src/cli can\'t run ', fn, '()')
    specs <- named(ns$cli_specs(fn, if (!is.null(sel)) ''))
    at    <- give(specs)

    # The methods of a wrapper.
    from  <- length(methods)
    if (!is.null(sel)) for (ch in specs[[sel]]$choices) {
      if (is.na(ch$fn)) next
      more <- ns$cli_specs(fn, ch$id)
      more <- more[setdiff(names(more), names(specs))]
      methods <- c(methods, row(str(ch$id), str(ch$name), give(more)))
    }

    ret   <- entry$returns
    parts <- c(ret$parts, if ('dist' %in% ret$kind) 'matrix')
    title <- Find(function (x) identical(attr(x, 'Rd_tag'), '\\title'), ns$rd_page(if (fn == 'predict') 'predict.mieco' else fn))
    title <- trimws(gsub('\\s+', ' ', ns$rd_text(title)))
    rows  <- c(rows, row(str(fn), if (length(ret$kind)) words(ret$kind) else 'NULL', at, if (length(parts)) words(parts) else 'NULL',
                         if (length(ret$plots)) words(ret$plots) else 'NULL', str(sel), from, length(methods) - from, str(title), str(draws)))
  }

  # The figures: the arguments of each plot by kind of result; the split's own and the
  # graphical ones come last.
  plots <- unlist(lapply(names(figures), function (fn) vapply(figures[[fn]], function (kind) {
    entry <- ns$mieco_schema(fn)
    specs <- named(ns$cli_specs(fn, kinds = kind))
    split <- vapply(entry$kinds[[kind]]$split$args, `[[`, '', 'name')
    more  <- names(ns$CLI_GRAPHICS)
    at    <- give(specs[c(setdiff(names(specs), c(split, more)), split, more)])
    row(str(kind), str(entry$plot), paste0('{ ', paste(c(str(fn), str(kind), at,
        'NULL, NULL, NULL, 0, 0, NULL', str(entry$plot)), collapse = ', '), ' }'), length(split), length(more))
  }, '')), use.names = FALSE)

  # `mieco predict`: the arguments of each kind of model.
  kinds  <- ns$mieco_schema('predict')$kinds
  models <- vapply(names(kinds), function (k) row(str(k), 'NULL', give(ns$cli_specs('predict', kinds = k))), '', USE.NAMES = FALSE)

  # (In the order of the bytes, whatever the locale's.)
  others <- sort(setdiff(ns$schema_functions(), fns), method = 'radix')
  reason <- vapply(others, function (fn) if (is.null(ns$cli_reason(fn))) NA_character_ else ns$cli_reason(fn), '')
  topics <- ns$TOPICS[ns$TOPICS$name %in% fns, , drop = FALSE]
  tasks  <- intersect(ns$TOPIC_TASKS$task, topics$task)

  c('// Copyright (c) 2026 mieco authors',
    '// Licensed under the MIT License: https://opensource.org/license/mit',
    '//',
    '// Written by data-raw/cli_schema.r from mieco_schema(): do not edit.',
    '',
    '#include "schema.h"',
    '',
    '#include <math.h>',
    '',
    '#define NONE NAN   // No limit.',
    '',
    '// The arguments: name, type, forms, registry, choices and whether they are',
    '// numbers, limits and whether each is excluded, most values, required, a file',
    '// (or not recorded), "auto", varied by da_sensitivity(), default, description.',
    'const cli_param_t CLI_PARAMS[] = {', params, '};', '',
    'const short CLI_ARGS[] = {', paste0('  ', vapply(split(args, (seq_along(args) - 1L) %/% 30L), paste, '', collapse = ', '), ','), '};', '',
    'const cli_method_t CLI_METHODS[] = {', methods, '};', '',
    'const cli_fn_t CLI_FNS[] = {', rows, '  { 0 }', '};', '',
    '// The figures of each kind of result: the plot, what it takes, and how many of',
    '// its arguments, the last, are a split\'s and any figure\'s.',
    'const cli_figure_t CLI_FIGURES[] = {', plots, '  { 0 }', '};', '',
    '// What `mieco predict` takes for each kind of model, the model and the table first.',
    'const cli_method_t CLI_MODELS[] = {', models, '  { 0 }', '};', '',
    '// Those that only the program on R runs, and why some have no command.',
    'const cli_other_t CLI_OTHERS[] = {',
    paste0('  { ', vapply(others, str, ''), ', ', vapply(reason, str, ''), ' },'), '  { NULL, NULL }', '};', '',
    '// By task (R/topics.r).',
    'const cli_task_t CLI_TASKS[] = {',
    vapply(tasks, function (t) row(str(t), str(paste(topics$name[topics$task == t], collapse = ' '))), ''), '  { NULL, NULL }', '};')
}

if (sys.nframe() == 0L) {
  con <- file('src/cli/schema_data.c', 'wb')
  writeLines(cli_schema_c(), con, sep = '\n', useBytes = TRUE)
  close(con)
  # ... and what the program is tested on, from the same package.
  quit(status = system2(file.path(R.home('bin'), 'Rscript'), 'data-raw/cli_cases.r'))
}
