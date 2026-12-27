# Writes src/cli/schema_data.c, what the C command-line program knows of
# mieco's functions, from the schema of the R package (mieco_schema()), so
# that the two programs have the same flags, limits, choices and help; and
# src/cli/schema_json.c, what its `mieco schema` prints, which is the schema's
# entries as the R program prints them.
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

# The plots that the core draws of results (.plots, core_draws() in R/plot_core.r), by the
# function that draws them in R, which is a command: the kinds of result of each. (Those that a
# function makes of a table, such as plot_abundance()'s, have no kind of their own in the schema.)
cli_c_plots <- function (ns = asNamespace('mieco')) {
  drawn <- .Call(ns$C_mieco_call, '.plots', list(), 1L)
  fns   <- grep('^plot_', ns$schema_functions(), value = TRUE)
  out   <- lapply(stats::setNames(nm = sort(fns, method = 'radix')), function (fn) {
    entry <- ns$schema_entry(fn)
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
  CLASS <- c(any = 'CLASS_ANY', numeric = 'CLASS_NUMERIC', categorical = 'CLASS_CATEGORICAL')
  params <- character(0)
  param  <- function (s) {
    forms <- setdiff(s$forms, s$type)
    if (length(forms) > 6L) stop('src/cli: `', s$name, '` has too many forms')
    ids   <- if (is.null(s$from)) s$choices else vapply(s$choices, `[[`, '', 'id')
    if (anyNA(ids)) stop('src/cli has no choice NA, of `', s$name, '`')
    dflt  <- s[['default']]
    # (`margin` is for matrices in R.)
    if (ns$cli_sided(s)) s$desc <- gsub('[,;]? [(]?see `margin`[)]?', '', s$desc)
    model <- unlist(lapply(names(s$model), function (k) if (is.character(s$model[[k]])) paste0(k, '=', s$model[[k]]) else if (isTRUE(s$model[[k]])) k))
    x <- paste0('  { ', paste(c(
      str(s$name), known(s$type, TYPES, 'type'), if (length(forms)) paste0('{ ', paste(known(forms, TYPES, 'form'), collapse = ', '), ' }') else '{ 0 }',
      str(s$from), if (is.null(ids)) 'NULL' else words(ids), flag(is.numeric(ids)),
      num(s[['min']]), num(s[['max']]), flag(s$exclusive_min), flag(s$exclusive_max),
      if (is.null(s$min_n)) 0 else s$min_n, if (is.null(s$max_n) || is.infinite(s$max_n)) 0 else s$max_n, flag(s$required), flag(s$r_only),
      flag(!is.null(s$null)), flag(!is.null(s$auto)), if (is.null(s$class)) 'CLASS_ANY' else known(s$class, CLASS, 'class'), str(s$of), str(if (length(model)) paste(model, collapse = ' ')),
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

  #--------------------------------------------------------
  # Conditions, and the rules made of them.
  #--------------------------------------------------------
  conds <- character(0)
  cond  <- function (x) {
    row <- function (is, words = NULL, x = 0, y = 0, strict = 0L, from = 0L, n = 0L) list(is, words, x, y, strict, from, n)
    if (!is.list(x)) return (row_of_cond(x, row('C_NAMED')))
    if (!is.null(x$any)) { at <- put(x$any); return (row_of_cond(NULL, row('C_ANY', from = at[[1L]], n = at[[2L]]))) }
    keys <- sort(setdiff(names(x), 'param'))
    one  <- if (length(keys) == 1L) keys else if (all(keys %in% c('min', 'max', 'exclusive_min', 'exclusive_max'))) 'range' else 'several'
    v    <- x[[keys[[1L]]]]
    row_of_cond(x$param, switch(
      one,
      is = row('C_IS', v), not = row('C_NOT', v), some = row('C_SOME', v), none = row('C_NONE', v),
      not_null = row('C_GIVEN'), is_null = row('C_NULL'), above = row('C_ABOVE', v), class = row('C_CLASS', v),
      n_levels = row('C_LEVELS', x = v), min_levels = row('C_MIN_LEVELS', x = v), max_levels = row('C_MAX_LEVELS', x = v),
      min_per_level = row('C_PER_LEVEL', x = v), complete = row('C_COMPLETE'), ordered = row('C_ORDERED'),
      levels_below_samples = if (is.character(v)) row('C_BELOW_SAMPLES', v) else row('C_BELOW_SAMPLES', x = v),
      constant_within = row('C_CONSTANT', v),
      min = , max = , range = row('C_RANGE', x = x[['min']], y = x[['max']], strict = flag(x$exclusive_min) + 2L * flag(x$exclusive_max)),
      stop('src/cli has no such condition: ', paste(keys, collapse = ', ')) ))
  }
  row_of_cond <- function (param, r) row(
    str(param), r[[1L]], words(r[[2L]]), flag(is.character(r[[2L]])), num(r[[3L]]), num(r[[4L]]), r[[5L]], r[[6L]], r[[7L]])
  # The conditions of a list one after another, those that they have inside
  # before them: where they are, and how many.
  put <- function (l) {
    if (!length(l)) return (c(0L, 0L))
    rows  <- vapply(as.list(l), cond, '')
    n     <- length(rows)
    if (n == 1L && rows %in% conds) return (c(match(rows, conds) - 1L, 1L))
    conds <<- c(conds, rows)
    c(length(conds) - n, n)
  }
  rules <- character(0)
  lists <- list()
  rule  <- function (r) {
    if (length(bad <- setdiff(names(r), c('when', 'one_of', 'any_of', 'requires', 'forbids', 'why')))) stop('src/cli has no such rule: ', bad)
    at <- vapply(c('when', 'one_of', 'any_of', 'requires', 'forbids'), function (k) paste0('{ ', paste(put(r[[k]]), collapse = ', '), ' }'), '')
    paste0('  { ', paste(at, collapse = ', '), if (!is.null(r$why)) ',\n    ' else ', ', str(r$why), ' },')
  }
  # Rules that are the same for several functions, once.
  rule_list <- function (l) {
    if (!length(l)) return (c(0L, 0L))
    for (k in lists) if (identical(k$rules, l)) return (c(k$at, length(l)))
    at    <- length(rules)
    rules <<- c(rules, vapply(l, rule, ''))
    lists <<- c(lists, list(list(rules = l, at = at)))
    c(at, length(l))
  }

  # What a level of a split needs (split_outlook()).
  split_of <- function (fn) {
    na_ok <- ns$SPLIT_FNS[[fn]]$na_ok
    c(if (is.na(ns$SPLIT_LEAST[fn])) 2L else ns$SPLIT_LEAST[[fn]], flag(fn %in% ns$SPLIT_ONE_GROUP), if (length(na_ok)) words(na_ok) else 'NULL')
  }
  least_of <- function (needs) if (is.null(needs$min_samples)) 0L else needs$min_samples

  rows    <- character(0)
  methods <- character(0)
  froms   <- character(0)
  figures <- cli_c_plots(ns)
  # (The graphical ones have no name of their own.)
  named   <- function (specs) lapply(stats::setNames(nm = names(specs)), function (nm) c(specs[[nm]], if (is.null(specs[[nm]]$name)) list(name = nm)))
  for (fn in fns) {
    entry <- ns$schema_entry(fn)
    draws <- if (fn %in% names(figures)) entry$plot
    sel   <- ns$cli_selector(fn)
    dots  <- Find(function (p) p$name == '...', entry$params)
    if ((!is.null(entry$plot) && is.null(draws)) || !is.null(dots$via) || isTRUE(dots$vary)) stop('src/cli can\'t run ', fn, '()')
    specs <- named(ns$cli_specs(fn, if (!is.null(sel)) ''))
    froms <- union(froms, unlist(lapply(specs, `[[`, 'from')))
    at    <- give(specs)
    own   <- rule_list(entry$rules)

    # The methods of a wrapper.
    from  <- length(methods)
    if (!is.null(sel)) for (ch in specs[[sel]]$choices) {
      if (is.na(ch$fn)) next
      more <- ns$cli_specs(fn, ch$id)
      more <- more[setdiff(names(more), names(specs))]
      froms <- union(froms, unlist(lapply(more, `[[`, 'from')))
      mr   <- ns$method_rules(fn, ch)
      methods <- c(methods, row(str(ch$id), str(ch$name), str(ch$fn), if (is.na(ns$DESIGN_WRAPPERS[fn])) c('NULL', 'NULL') else c(str(ch$design), str(ch$random)),
                                give(more), rule_list(mr), least_of(ch$needs), split_of(ch$fn)))
    }

    ret   <- entry$returns
    parts <- c(ret$parts, if ('dist' %in% ret$kind) 'matrix')
    split <- if (!is.null(entry$split) && entry$split$max_columns > 0L) split_of(fn) else c(0L, 0L, 'NULL')
    title <- Find(function (x) identical(attr(x, 'Rd_tag'), '\\title'), ns$rd_page(fn))
    title <- trimws(gsub('\\s+', ' ', ns$rd_text(title)))
    rows  <- c(rows, row(str(fn), if (length(ret$kind)) words(ret$kind) else 'NULL', at, own, if (length(parts)) words(parts) else 'NULL',
                         if (length(ret$plots)) words(ret$plots) else 'NULL', least_of(entry$needs), split, str(sel), from, length(methods) - from, str(title), str(draws)))
  }

  # The figures: the arguments of each plot by kind of result; the split's own and the
  # graphical ones come last.
  plots <- unlist(lapply(names(figures), function (fn) vapply(figures[[fn]], function (kind) {
    entry <- ns$schema_entry(fn)
    specs <- ns$cli_specs(fn, kinds = kind)
    specs <- named(specs)
    split <- vapply(entry$kinds[[kind]]$split$args, `[[`, '', 'name')
    more  <- names(ns$CLI_GRAPHICS)
    froms <<- union(froms, unlist(lapply(specs, `[[`, 'from')))
    at    <- give(specs[c(setdiff(names(specs), c(split, more)), split, more)])
    row(str(kind), str(entry$plot), paste0('{ ', paste(c(str(fn), str(kind), at, rule_list(c(entry$rules, entry$kinds[[kind]]$rules)),
        'NULL, NULL, 0, 0, 0, NULL, NULL, 0, 0, NULL', str(entry$plot)), collapse = ', '), ' }'), length(split), length(more))
  }, '')), use.names = FALSE)

  # (In the order of the bytes, whatever the locale's.)
  others <- sort(setdiff(ns$schema_functions(), fns), method = 'radix')
  reason <- vapply(others, function (fn) if (is.null(ns$cli_reason(fn))) NA_character_ else ns$cli_reason(fn), '')
  topics <- ns$TOPICS[ns$TOPICS$name %in% fns, , drop = FALSE]
  tasks  <- intersect(ns$TOPIC_TASKS$task, topics$task)
  names  <- unlist(lapply(froms, function (from) {
    df <- ns$registry_rows(from)
    all <- if (from %in% names(ns$REGISTRY_TABLES)) get(ns$REGISTRY_TABLES[[from]], envir = ns) else list(id = df$id, alt_ids = rep(NA, nrow(df)))
    c(vapply(seq_len(nrow(df)), function (i) row(str(df$id[[i]]), str(from), str(df$name[[i]]), str(all$alt_ids[match(df$id[[i]], all$id)])), ''),
      # (Names whose digits say which.)
      if (from == 'da_tests') vapply(names(ns$DA_DIGIT_ALIASES), function (nm) row(str(ns$DA_DIGIT_ALIASES[[nm]]), str('da_digits'), str(nm), 'NULL'), ''))
  }))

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
    '// numbers, limits and whether each is excluded, fewest and most values,',
    '// required, a file (or not recorded), NULL allowed, "auto", class of column,',
    '// whose levels, what a model may hold, default, description.',
    'const cli_param_t CLI_PARAMS[] = {', params, '};', '',
    'const short CLI_ARGS[] = {', paste0('  ', vapply(split(args, (seq_along(args) - 1L) %/% 30L), paste, '', collapse = ', '), ','), '};', '',
    '// The argument, the condition, its values and whether they are text, numbers,',
    '// which of these are excluded, and the conditions of which one must hold.',
    'const cli_cond_t CLI_CONDS[] = {', conds, '};', '',
    '// When it holds; then what is needed: one of these, any of these, all of these;',
    '// and what can\'t be; and why.',
    'const cli_rule_t CLI_RULES[] = {', rules, '};', '',
    'const cli_method_t CLI_METHODS[] = {', methods, '};', '',
    'const cli_fn_t CLI_FNS[] = {', rows, '  { 0 }', '};', '',
    '// The figures of each kind of result: the plot, what it takes, and how many of',
    '// its arguments, the last, are a split\'s and any figure\'s.',
    'const cli_figure_t CLI_FIGURES[] = {', plots, '  { 0 }', '};', '',
    '// Those that only the program on R runs, and why some have no command.',
    'const cli_other_t CLI_OTHERS[] = {',
    paste0('  { ', vapply(others, str, ''), ', ', vapply(reason, str, ''), ' },'), '  { NULL, NULL }', '};', '',
    '// By task (R/topics.r).',
    'const cli_task_t CLI_TASKS[] = {',
    vapply(tasks, function (t) row(str(t), str(paste(topics$name[topics$task == t], collapse = ' '))), ''), '  { NULL, NULL }', '};', '',
    '// The registries: id, whose, name, other names.',
    'const cli_name_t CLI_NAMES[] = {', names, '  { NULL, NULL, NULL, NULL }', '};')
}

# The entries of the functions that the program runs, as `mieco schema <fn>`
# prints each, in the order of CLI_FNS, with an ASCII record separator after
# each: a character that JSON's text never holds.
cli_schema_text <- function () {
  ns <- asNamespace('mieco')
  paste0(vapply(cli_c_functions(ns), function (fn) enc2utf8(ns$json_text(ns$mieco_schema(fn), indent = TRUE)), ''), '\036', collapse = '')
}

# ... gzipped, as C's array. (The bytes are zlib's, and depend on its version:
# the test compares what is in them.)
cli_schema_json_c <- function (text = cli_schema_text()) {
  tmp <- tempfile()
  on.exit(unlink(tmp))
  con <- gzfile(tmp, 'wb', compression = 9L)
  writeBin(charToRaw(text), con)
  close(con)
  b    <- as.integer(readBin(tmp, 'raw', file.size(tmp)))
  rows <- split(b, (seq_along(b) - 1L) %/% 40L)
  c('// Copyright (c) 2026 mieco authors',
    '// Licensed under the MIT License: https://opensource.org/license/mit',
    '//',
    '// Written by data-raw/cli_schema.r from mieco_schema(): do not edit.',
    '',
    '#include "schema.h"',
    '',
    '// The entries of CLI_FNS as JSON, a separator (036) after each; gzipped.',
    'const unsigned char CLI_SCHEMA[] = {', vapply(rows, function (r) paste0(paste(r, collapse = ','), ','), '', USE.NAMES = FALSE), '};',
    paste0('const size_t CLI_SCHEMA_LEN = ', length(b), ';'))
}

# The text in such a file, from its lines.
cli_schema_unpack <- function (lines) {
  b <- unlist(strsplit(lines[grepl('^[0-9,]+$', lines)], ',', fixed = TRUE))
  rawToChar(.Call(asNamespace('mieco')$C_gunzip, as.raw(as.integer(b))))
}

if (sys.nframe() == 0L) {
  con <- file('src/cli/schema_data.c', 'wb')
  writeLines(cli_schema_c(), con, sep = '\n', useBytes = TRUE)
  close(con)
  con <- file('src/cli/schema_json.c', 'wb')
  writeLines(cli_schema_json_c(), con, sep = '\n', useBytes = TRUE)
  close(con)
  # ... and what the program is tested on, from the same package.
  quit(status = system2(file.path(R.home('bin'), 'Rscript'), 'data-raw/cli_cases.r'))
}
