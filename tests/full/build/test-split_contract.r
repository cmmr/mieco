# The contract of `split` (R/split.r, ?mieco_split), for every exported
# function, those added later too. A function either takes `split`, goes
# through the levels of a split input (`follows`), reads split results
# (SPLIT_READERS), or stops with the error that names split_level(). Every
# plot of every kind of result says how it shows the levels (SPLIT_PLOTS).
# The schema says the same to a program, and the help to a person.
#
# A function that fails here is told what to do in plans/facets.md, "How to
# add `split` to a family".

op <- options(mieco.plot_note = FALSE)
grDevices::pdf(NULL)
ns    <- asNamespace('mieco')
use_schema_source('FN_RETURNS', 'SPLIT_ONE_FIGURE')
fns   <- sort(Filter(function (f) is.function(get(f, ns)), getNamespaceExports('mieco')))
takes <- Filter(function (f) 'split' %in% names(formals(get(f, ns))), fns)
specs <- ns$SPLIT_FNS
follows <- names(Filter(function (s) isTRUE(s$follows), specs))
wraps   <- c('alpha_test', 'dist_test', 'da_test', 'dist_ord', 'count_ord')


#----------------------------------------
# Who takes it, and what the registry says of them.
#----------------------------------------
expect_identical(takes, sort(c(wraps, names(ns$SPLIT_DRAWERS), setdiff(names(specs), follows))))
expect_true(all(names(specs) %in% fns))
for (fn in names(specs)) {
  s    <- specs[[fn]]
  args <- names(formals(get(fn, ns)))
  expect_true(all(s$vars %in% args), info = fn)
  if (is.character(s$input)) expect_true(all(s$input %in% args), info = fn)
  # P-values to adjust: `split_adjust` and `p_adjust`. None: neither.
  tests <- length(s$tables) > 0L || !is.null(s$own)
  expect_identical('split_adjust' %in% args, tests, info = fn)
  if (tests) expect_true('p_adjust' %in% args, info = fn)
  # mieco_check() refuses a `split` that another argument uses, as the
  # function does: all but tables and distances, which name no column.
  if ('split' %in% args) for (v in setdiff(s$vars, c('weights', 'load', 'load_sd', 'target', 'beta_nti', 'rc_bray'))) {
    r <- mieco_resolve(fn, stats::setNames(list('a', if (grepl('formula', v)) '~ a' else 'a'), c('split', v)))
    expect_true(any(vapply(r$problems, function (p) p$code == 'split_column', NA)), info = paste(fn, v))
  }
  if (is.character(s$draws)) expect_true(s$draws[[1L]] %in% args, info = fn)
  # (`$` finds a field by the start of its name.)
  known <- c('input', 'vars', 'main', 'unit', 'tables', 'p_always', 'keep', 'draws', 'model', 'columns', 'decide', 'own',
             'more', 'absent', 'repeats', 'refuse', 'follows', 'named', 'rows', 'alone', 'na_ok', 'whole', 'empty', 'makes',
             'show', 'adjusts', 'floor', 'table_x')
  expect_identical(setdiff(names(s), known), character(0), info = fn)
  for (h in Filter(is.character, s[c('refuse', 'makes', 'more', 'decide', 'adjusts')]))
    expect_true(is.function(ns[[h]]), info = paste(fn, h))
}


#----------------------------------------
# Every other function stops at a split result, whatever argument it is.
#----------------------------------------
set.seed(1)
meta   <- data.frame(row.names = paste0('S', 1:24), site = rep(c('a', 'b'), each = 12), arm = rep(c('x', 'y'), 12))
counts <- matrix(rpois(24 * 6, 9) + 1, 24, 6, dimnames = list(rownames(meta), paste0('F', 1:6)))
res    <- first_distances(bray(counts), rep(1:6, 4), rep(rep(1:2, each = 6), 2), meta, split = 'site')
expect_true(is_mieco(res, 'split'))

# What isn't about results or data: the registries and the schema, names,
# files and settings.
free <- c(
  grep('^(list|match)_', fns, value = TRUE), 'blas_threads', 'n_cpus', 'mieco_check', 'mieco_cli', 'mieco_resolve', 'mieco_schema', 'read_biom', 'read_moxi', 'read_tree', 'read_result',
  # Of any result, a split one too.
  'is_mieco', 'methods_text', 'result_parts', 'split_level', 'write_result' )
reads <- c(ns$SPLIT_READERS, 'split_level')
drawn <- paste0('plot_', attr(res, '.mieco')$plots)
for (fn in setdiff(fns, c(free, reads, drawn))) {
  f <- get(fn, ns)
  a <- setdiff(names(formals(f)), '...')[[1L]]
  more <- if (fn == 'size_factors') list(norm = 'css')  # asked for first
  e <- tryCatch(suppressWarnings(suppressMessages(do.call(f, c(stats::setNames(list(res), a), more)))), error = identity)
  expect_true(inherits(e, 'mieco_input_error') && grepl('split_level(', conditionMessage(e), fixed = TRUE), info = fn)
}
# Not only the first argument.
expect_error(procrustes(counts, res), 'split_level(target', fixed = TRUE)
expect_error(predict(res), 'split_level(object, "a")', fixed = TRUE)
expect_true(length(format(res)) > 0)

expect_error(mieco_check('feast', list(sources = 'site', split = 'site'), mieco_data(counts, meta)), 'both use "site"')

expect_true(all(follows %in% reads))
for (fn in fns) {
  s <- mieco_schema(fn)
  expect_identical(s$takes_split, if (fn %in% follows) 'follows' else if (fn %in% reads) 'reads', info = fn)
  expect_identical(!is.null(s[['split']]), fn %in% c(takes, follows), info = fn)
}


#----------------------------------------
# Every plot of every kind has a tier, and the functions it needs.
#----------------------------------------
expect_identical(names(ns$SPLIT_PLOTS), names(ns$MIECO_PLOTS))
for (k in names(ns$MIECO_PLOTS)) {
  t <- ns$SPLIT_PLOTS[[k]]
  expect_true(all(ns$MIECO_PLOTS[[k]] %in% names(t)), info = k)
  expect_true(all(t %in% c('panels', 'combined', 'none')), info = k)
  expect_true(all(names(t) %in% ns$PLOT_NAMES), info = k)
}
for (fn in setdiff(names(specs), follows)) {
  kind <- FN_RETURNS[[fn]]$kind
  s    <- mieco_schema(fn)$split
  shows <- vapply(c(ns$split_own_plots(kind), ns$plots_of(kind)), function (p) ns$split_plot_tier(kind, p), '')
  expect_identical(s$plots, as.list(shows[shows != 'none']), info = fn)
  expect_identical(s$adjust, length(specs[[fn]]$tables) > 0L, info = fn)
  for (p in names(s$plots)) {
    k <- intersect(kind, names(ns$SPLIT_PLOTS))[[1L]]
    e <- mieco_schema(paste0('plot_', p))$kinds[[k]]$split
    expect_identical(e$shows, s$plots[[p]], info = paste(fn, p))
    expect_identical(vapply(e$args, `[[`, '', 'name'), c('panels', 'max_panels', if (e$shows == 'panels') 'shared_axes'), info = paste(fn, p))
    if (e$shows == 'combined')
      expect_true(ns$core_draws(structure(list(), .mieco = list(kind = kind)), p) || is.function(ns$mieco_method('plot_combined', structure(list(), .mieco = list(kind = kind)))), info = paste(fn, p))
  }
}
# The functions that draw the levels themselves.
for (fn in names(ns$SPLIT_DRAWERS)) {
  s <- mieco_schema(fn)$split
  expect_identical(s$plots, stats::setNames(as.list(ns$SPLIT_DRAWERS[[fn]]), sub('plot_', '', fn)))
  expect_identical(vapply(s$args, `[[`, '', 'name'), c('panels', 'max_panels', if (fn == 'plot_composition') 'shared_axes'))
}


#----------------------------------------
# The help's table is made from the registries, and is up to date.
#----------------------------------------
tb <- ns$split_help_table()
expect_identical(sort(unlist(strsplit(gsub('[][()]', '', tb$functions), ', '))), sort(union(takes, follows)))
expect_true(startsWith(ns$split_help_md(), '| Functions |'))
# (An installation may have no help.)
db <- tryCatch(tools::Rd_db('mieco', lib.loc = dirname(find.package('mieco'))), error = function (e) list())
if (!is.null(rd <- db[['mieco_split.Rd']])) {
  # The table's links in the installed page, a row of the registry's at a time.
  txt <- gsub('[^a-z0-9_]+', ' ', paste(as.character(rd), collapse = ' '))
  txt <- gsub(' (link|code) ', ' ', gsub(' link | code ', ' ', txt))
  for (i in seq_len(nrow(tb))) for (col in c('functions', 'panels', 'combined', 'one_level')) {
    want <- strsplit(gsub('[^a-z0-9_, ]', '', tb[[col]][[i]]), ', ')[[1L]]
    for (w in want) expect_true(grepl(paste0(' ', w, ' '), txt, fixed = TRUE), info = w)
  }
}

options(op)
grDevices::dev.off()


# What a form asks of a split before the run: which panels are one figure
# instead (the kinds that have a function for it, by the call's arguments),
# and where `split_adjust = 'all'` is refused (SPLIT_FNS' `own`).
# (The core draws core_features()'s.)
merges <- c(sub('^split_merge_mieco_', '', ls(ns, pattern = '^split_merge_mieco_')), 'core_features')
expect_identical(sort(names(SPLIT_ONE_FIGURE)), sort(merges))
for (k in merges) for (p in names(ns$SPLIT_PLOTS[[k]])) {
  s <- mieco_schema(paste0('plot_', p))$kinds[[k]]$split
  expect_identical(s$one_figure, if (identical(ns$split_plot_tier(k, p), 'panels')) SPLIT_ONE_FIGURE[[k]], info = paste(k, p))
}
expect_null(mieco_schema('plot_volcano')$kinds$da_ttest$split$one_figure)
for (fn in names(specs)[!vapply(specs, function (s) is.null(s$own), NA)]) {
  given <- list(split = 'site', split_adjust = 'all')
  says  <- function (args) unlist(lapply(mieco_resolve(fn, args)$problems, function (p) if (identical(p$arg, 'split_adjust')) p$message))
  expect_true(grepl("`split_adjust` can't be \"all\" when `split` is given", says(given), fixed = TRUE), info = fn)
  # The default isn't it, and the choice says why it is off.
  expect_null(says(given['split']), info = fn)
  expect_true(is.character(mieco_resolve(fn, given['split'])$choices$split_adjust$all), info = fn)
  expect_null(mieco_resolve(fn, given['split'])$choices$split_adjust$level, info = fn)
}
expect_error(mieco_check('da_test', list(test = 'ancom', groups = 'arm', split = 'site', split_adjust = 'all')), 'ANCOM decides within each level')
expect_silent(mieco_check('phylo_signal', list(formula = '~ ph', split = 'site', split_adjust = 'all', progressive = FALSE)))
expect_identical(mieco_schema('plot_curve')$kinds$power$split$shared_axes, 'y')
