# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Writes src/core/frame_tables.c: the registries of the R package that the
# frame of a native call reads (plans/core_call.md, "The frame for data, as
# built"), so that a function made native needs no row of its own in them:
#
#   PARAM_SPECS    each argument's limits
#   COUNT_LIMITS   the most that those that count something may be
#   default_title  each function's name, for its results' titles
#   MIECO_PLOTS    the plots of each kind of result
#   RESULT_PARTS   the tables of each kind of result
#   SPLIT_PLOTS    what each plot draws for a split result
#   SPLIT_FNS      how each function is split
#   DA_SETTINGS    what da_sensitivity() varies
#   ALPHA_TESTS    the methods of the wrappers, by the names that a user may
#   and the like   give them
#
#   Rscript data-raw/frame_tables.r      # with the package installed
#
# Run it after a change to one of these. tests/full/build/test-native_data.r
# compares the tables with R's.

here <- sub('^--file=', '', grep('^--file=', commandArgs(), value = TRUE))
root <- normalizePath(file.path(dirname(here), '..'))
ns   <- asNamespace('mieco')
get_ <- function (nm) get(nm, envir = ns)

text <- function (s) if (is.null(s) || is.na(s)) 'NULL' else {
  stopifnot(!grepl('[^ -~]|["\\\\]', s))
  paste0('"', s, '"')
}
num  <- function (x) if (is.infinite(x)) (if (x > 0) 'INFINITY' else '-INFINITY') else format(x, digits = 15, scientific = FALSE)
# Several strings as one, for a table's cell: "a b c".
some <- function (x) if (length(x)) { stopifnot(!grepl(' ', x)); text(paste(x, collapse = ' ')) } else 'NULL'
rows <- function (...) paste0('  { ', paste(..., sep = ', '), ' },')

out <- c(
  '// Copyright (c) 2026 mieco authors',
  '// Licensed under the MIT License: https://opensource.org/license/mit',
  '//',
  '// Registries of the R package, as the frame of a call reads them',
  '// (frame_data.h). Written by data-raw/frame_tables.r: change them there, in R.',
  '',
  '#include "frame_data.h"',
  '' )
table <- function (type, name, rows, end) {
  out <<- c(out, sprintf('const %s %s[] = {', type, name), rows, sprintf('  { %s }', end), '};', '')
}

load <- new.env()
sys.source('tests/full/schema/load.r', load)
specs <- load$schema_source('tests/full/schema')$PARAM_SPECS
specs <- specs[order(names(specs), method = 'radix')]
lim   <- function (s, w, none) { v <- s[[w]]; if (is.numeric(v) && length(v) == 1L) v else none }
keep  <- vapply(specs, function (s) is.finite(lim(s, 'min', Inf)) || is.finite(lim(s, 'max', Inf)), NA)
table('mi_limit_t', 'MI_LIMITS', vapply(names(specs)[keep], function (nm)
  rows(text(nm), num(lim(specs[[nm]], 'min', -Inf)), num(lim(specs[[nm]], 'max', Inf))), ''), 'NULL, 0, 0')

fns    <- sort(getNamespaceExports('mieco'), method = 'radix')

# The most that an argument that counts something may be, of each function that has one.
most   <- unlist(lapply(fns[vapply(fns, function (fn) is.function(getExportedValue('mieco', fn)), NA)], function (fn)
  vapply(intersect(names(formals(getExportedValue('mieco', fn))), get_('COUNT_ARGS')), function (nm) {
    m <- get_('count_limit')(fn, nm)
    if (is.null(m) || startsWith(fn, 'plot_')) '' else rows(text(fn), text(nm), num(m))
  }, '')))
table('mi_count_t', 'MI_COUNT_LIMITS', unname(most[nzchar(most)]), 'NULL, NULL, 0')

titles <- lapply(stats::setNames(nm = fns), get_('default_title'))
titles <- titles[lengths(titles) == 1L]
alpha  <- intersect(get_('kind_fns')('alpha'), names(get_('RESULT_TITLES')))
table('mi_title_t', 'MI_TITLES', vapply(names(titles), function (fn)
  rows(text(fn), text(titles[[fn]]), as.integer(fn %in% alpha)), ''), 'NULL, NULL, 0')

plots <- get_('MIECO_PLOTS')
table('mi_words_t', 'MI_PLOTS', vapply(names(plots), function (k) rows(text(k), some(plots[[k]])), ''), 'NULL, NULL')

parts <- get_('RESULT_PARTS')
table('mi_words_t', 'MI_PARTS', vapply(names(parts), function (k) rows(text(k), some(parts[[k]])), ''), 'NULL, NULL')

# "box:panels forest:combined"
tiers <- get_('SPLIT_PLOTS')
table('mi_words_t', 'MI_SPLIT_PLOTS', vapply(names(tiers), function (k)
  rows(text(k), some(if (length(tiers[[k]])) paste(names(tiers[[k]]), tiers[[k]], sep = ':'))), ''), 'NULL, NULL')

# A row of SPLIT_FNS that has more than what the core's split reads names it
# in `more`: mi_split_run() (src/core/frame_split.c) has a list, MORE, of those
# it knows, and says of a function with any other that its `split` isn't native.
sfn  <- get_('SPLIT_FNS')
KNOWN <- c('input', 'vars', 'main', 'unit', 'tables', 'p_always', 'keep', 'model', 'show', 'absent', 'draws')
table('mi_split_fn_t', 'MI_SPLIT_FNS', vapply(names(sfn), function (fn) {
  s    <- sfn[[fn]]
  more <- names(Filter(function (v) !is.null(v) && !identical(v, FALSE), s[setdiff(names(s), KNOWN)]))
  tabs <- if (length(s$tables)) vapply(names(s$tables), function (p) {
    fam <- s$tables[[p]]
    if (is.function(fam)) paste0(p, ':*')   # (every column but SPLIT_PAIR_COLUMNS)
    else paste0(p, ':', paste(fam, collapse = ','))
  }, '')
  if (is.function(s$input)) { more <- c(more, 'input'); s$input <- NULL }
  # ("correlation:method": the field `method`, kept as `correlation`.)
  if (!is.null(names(s$keep))) s$keep <- ifelse(nzchar(names(s$keep)), paste0(names(s$keep), ':', s$keep), s$keep)
  rows(text(fn), text(s$input), some(s$vars), text(s$main), some(s$unit), some(tabs), some(s$keep), as.integer(s$p_always), as.integer(isTRUE(s$absent)), text(if (length(s$draws)) paste(s$draws, collapse = ' ')), some(more))
}, ''), 'NULL, NULL, NULL, NULL, NULL, NULL, NULL, 0, 0, NULL, NULL')

# The methods' names, by registry.
regs <- c('ALPHA_TESTS', 'DIST_TESTS', 'DA_TESTS', 'COUNT_ORDS', 'ORDINATIONS', 'FEATURE_ASSOCS', 'BATCH_CORRECTIONS')
table('mi_registry_t', 'MI_METHODS', unlist(lapply(regs, function (r) {
  df <- get_(r)
  vapply(seq_len(nrow(df)), function (i) rows(text(df$id[[i]]), text(r), text(df$name[[i]]), text(df$alt_ids[[i]])), '')
})), 'NULL, NULL, NULL, NULL')

# What each test of features calls its effect, and the settings that da_sensitivity()
# varies for it, with the values that it tries.
da <- get_('DA_TESTS')
table('mi_words_t', 'MI_DA_EFFECTS', vapply(which(!is.na(da$effect)), function (i) rows(text(da$id[[i]]), text(da$effect[[i]])), ''), 'NULL, NULL')
ds <- get_('DA_SETTINGS')
table('mi_da_setting_t', 'MI_DA_SETTINGS', vapply(seq_len(nrow(ds)), function (i)
  rows(text(ds$id[[i]]), text(ds$setting[[i]]), as.integer(ds$type[[i]] == 'number'), as.integer(ds$default[[i]]), text(paste(ds$values[[i]], collapse = ' '))), ''), 'NULL, NULL, 0, 0, NULL')

writeLines(out[-length(out)], file.path(root, 'src', 'core', 'frame_tables.c'))
