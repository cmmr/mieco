# The parts of which the C core's functions of sample metadata are built
# (src/core/frame_data.h; plans/core_call.md, "The frame for data, as built"),
# each against the R function that it follows, by names that begin with a dot
# (src/core/frame_test.c): factors, the rule for missing values over every kind of
# input, the taxonomy and feature groups, why a level of a split has no result,
# and the registries. test-native_stored.r has whole functions.


# The registries (data-raw/frame_tables.r) ===================================

own   <- native_call('.registries')
word  <- function (x) if (length(x)) as.character(x) else character(0)
fns   <- sort(getNamespaceExports('mieco'), method = 'radix')
title <- unlist(lapply(stats::setNames(nm = fns), default_title))
expect_identical(own$titles, title)
expect_identical(own$plots, lapply(MIECO_PLOTS, word))
expect_identical(own$parts, lapply(RESULT_PARTS, word))
expect_identical(own$split_plots, lapply(SPLIT_PLOTS, function (p) if (length(p)) paste(names(p), p, sep = ':') else character(0)))
expect_identical(names(own$split), names(SPLIT_FNS))
for (fn in names(SPLIT_FNS)) {
  s <- SPLIT_FNS[[fn]]
  o <- own$split[[fn]]
  expect_identical(o$input, if (is.function(s$input)) character(0) else s$input, info = fn)
  expect_identical(o$vars, word(s$vars), info = fn)
  expect_identical(o$main, s$main, info = fn)
  expect_identical(o$unit, word(s$unit), info = fn)
  if (is.null(names(s$keep))) expect_identical(o$keep, word(s$keep), info = fn)
  expect_identical(sub(':.*', '', o$tables), word(names(s$tables)), info = fn)
  plain <- !vapply(s$tables, is.function, NA)
  expect_identical(o$tables[!plain], word(if (!all(plain)) paste0(names(s$tables)[!plain], ':*')), info = fn)
  expect_identical(o$draws, word(if (length(s$draws)) unlist(strsplit(paste(s$draws, collapse = ' '), ' '))), info = fn)
  expect_identical(o$tables[plain], word(vapply(names(s$tables)[plain], function (p) paste0(p, ':', paste(s$tables[[p]], collapse = ',')), '')), info = fn)
}
expect_identical(unlist(own$da_effects), stats::setNames(DA_TESTS$effect, DA_TESTS$id)[!is.na(DA_TESTS$effect)])
expect_identical(own$da_settings, with(DA_SETTINGS, paste0(id, ' ', setting, ' ', type, ' ', default, ': ', vapply(values, paste, '', collapse = ' '))))
# What the core's split doesn't read of a row is named.
expect_identical(own$split$permanova$more, 'more')
expect_identical(own$split$alpha_kruskal$more, character(0))


# Factors ====================================================================

values <- list(
  text     = c('b', NA, 'a', 'B', '\u00e9', 'z', '\u4e2d', '', '10', '9', 'NA'),
  flags    = c(TRUE, NA, FALSE), true = c(TRUE, TRUE),
  ints     = c(3L, NA, -1L, 100000L, 3L), doubles = c(2.5, NA, NaN, -1, 1e5, 123456, 1e15, 1e15 + 2, 0.1 + 0.2, 0.3, 1/3, -0, 0, Inf, -Inf, 1e-5, 1e22, 1234567890123456789, 2^31),
  factor   = factor(c('u', NA, 'v'), levels = c('w', 'v', 'u')), ordered = factor(c('lo', 'hi'), levels = c('lo', 'mid', 'hi'), ordered = TRUE),
  na_level = addNA(factor(c('a', NA))), na_twice = factor(c('NA', NA, 'NA.1'), exclude = NULL), na_unused = addNA(factor(c('a', 'b')))[1:2],
  dates    = as.Date(c('2024-02-29', NA, '1969-12-31', '1600-03-01', '2100-03-01', '2000-12-31')), dates_int = structure(c(19000L, -1L), class = 'Date'),
  as_is    = I(c('b', 'a')), names = c(x = 'b', y = 'a'), named_factor = factor(c(x = 'b', y = 'a')), none = character(0), only_na = c(NA, NA) )
# (Before R 4.0 or so, alpha_factor() loses every date: sort() drops their class.)
if (anyNA(alpha_factor(as.Date('2024-01-01') + 0:1))) values <- values[!grepl('^dates', names(values))]
for (nm in names(values)) expect_identical(
  native_call('.factor', x = values[[nm]]), alpha_factor(alpha_na_level(values[[nm]])), info = nm )
# Every day of 800 years.
days <- as.Date('1600-01-01') + seq(0, 292194, by = 37)
expect_identical(levels(native_call('.factor', x = days)), format(days))
expect_inherits(tryCatch(native_call('.factor', x = as.POSIXct('2024-01-01')), error = identity), 'mieco_not_native')


# The rule for missing values ================================================

# What na_rule() leaves of its arguments in a function's environment, and what
# the core's leaves.
rule <- function (args, inputs, vars, x_margin = NULL) {
  nms <- c('x', 'dm', 'counts', 'ord', 'data', 'groups', 'formula', 'strata', 'y', 'given', 'permutations', 'margin')
  r <- call_outcome({
    env <- list2env(c(args, list(margin = 1L)[!'margin' %in% names(args)]), parent = globalenv())
    if (!is.null(env$data)) env$data <- sample_data(env$data)
    kept <- na_rule(env, inputs, vars, margin = x_margin)
    out  <- mget(nms, envir = env, ifnotfound = rep(list(NULL), length(nms)))
    c(out, list(.kept = if (!is.null(kept)) unname(kept)))
  })
  n <- call_outcome(do.call('native_call', c(list('.na_rule'), args, list(inputs = inputs, vars = vars), if (!is.null(x_margin)) list(x_margin = x_margin)), quote = TRUE))
  # (A formula comes back without its environment.)
  bare <- function (o) { for (nm in names(o$value)) if (inherits(o$value[[nm]], 'formula')) attributes(o$value[[nm]]) <- NULL; o }
  same <- identical(bare(r), bare(n))
  if (!same) {
    cat('rule:', inputs, '|', vars, '\n')
    print(utils::head(all.equal(bare(r), bare(n)), 5L))
  }
  same
}

ids  <- rownames(big_mtx)[1:12]
m    <- big_mtx[1:12, ]
meta <- data.frame(
  row.names = ids, g = replace(rep(c('a', 'b'), 6), c(2, 7), NA), h = replace(rep(1:2, each = 6), 7, NA), s = rep(c('u', 'v', 'w'), 4),
  num = replace(1:12 / 2, 4, NaN), fac = factor(replace(rep(c('x', 'y', 'z'), 4), 1, NA)), all = NA, stringsAsFactors = FALSE )
dm   <- bray(m)
inputs <- list(
  dist    = list(dm = dm), bare = list(dm = `attr<-`(dm, 'Labels', NULL)), clustered = list(dm = bray(m, clust = 'average')), clust_bare = list(dm = bray(unname(m), clust = 'average')),
  square  = list(dm = as.matrix(dm)), several = list(dm = list(dm, as.matrix(jaccard(m))[12:1, 12:1])), parallel = list(dm = structure(dm, p_value = seq_along(dm) / 100)),
  counts  = list(counts = m), turned = list(counts = t(m), margin = 2L), tables = list(counts = list(a = m, b = m[, 1:5])),
  matrix  = list(x = m), vector = list(x = shannon(m)), plain = list(x = 1:12), frame = list(x = as.data.frame(m)), numbered = list(x = data.frame(a = 1:12, b = letters[1:12])),
  ord     = list(ord = pcoa(dm)), scores = list(ord = m[, 1:2]) )
if (requireNamespace('Matrix', quietly = TRUE)) {
  dgC <- methods::as(Matrix::Matrix(m, sparse = TRUE), 'CsparseMatrix')
  inputs$dgC      <- list(counts = dgC)
  inputs$dgC_cols <- list(counts = Matrix::t(dgC), margin = 2L)
  inputs$dge      <- list(counts = Matrix::Matrix(m, sparse = FALSE))
}
if (requireNamespace('slam', quietly = TRUE)) {
  inputs$slam      <- list(counts = slam::as.simple_triplet_matrix(m))
  inputs$slam_cols <- list(counts = slam::as.simple_triplet_matrix(t(m)), margin = 2L)
}
vars <- list(
  column  = list(groups = 'g'), two = list(groups = 'g', strata = 'h'), formula = list(formula = ~ g + log(num) + (1 | fac)), text = list(formula = '~ h:s'),
  values  = list(groups = meta$g), named = list(groups = stats::setNames(meta$g, ids)[12:1]), both = list(groups = 'h', strata = meta$fac),
  several = list(y = c('num', 'h')), table = list(y = meta[c('num', 'h')]), other = list(y = as.matrix(meta[12:1, c('num', 'h')])), dists = list(y = dm, groups = 'g'),
  square  = list(y = as.matrix(dm)[12:1, 12:1], groups = 'g'), none = list(groups = 's'), all = list(groups = 'all'), nothing = list(groups = 'no'), short = list(groups = 1:3),
  perms   = list(groups = 'g', permutations = matrix(1:12, 1L)), number = list(groups = 'g', permutations = 9) )
for (i in names(inputs)) {
  inp <- setdiff(names(inputs[[i]]), 'margin')
  for (v in names(vars)) {
    use <- setdiff(names(vars[[v]]), 'permutations')
    expect_true(rule(c(inputs[[i]], vars[[v]], list(data = meta)), inp, use), info = paste(i, v))
    expect_true(rule(c(inputs[[i]], vars[[v]]), inp, use), info = paste(i, v, 'without data'))
  }
  for (d in list(meta[12:1, ], rbind(meta, z = meta[1L, ]), meta[-1L, ], `rownames<-`(meta, NULL), as.matrix(meta[c('g', 's')]), `rownames<-`(cbind(meta, .sample = ids), NULL)))
    expect_true(rule(c(inputs[[i]], list(data = d, groups = 'g')), inp, 'groups'), info = i)
  expect_true(rule(c(inputs[[i]], list(data = stats::setNames(meta$g, ids), groups = 'group')), inp, 'groups'), info = i)
}
expect_true(rule(list(x = t(m), y = m, groups = 'g', data = meta), 'x', c('y', 'groups'), x_margin = 2L))
expect_true(rule(list(x = m, dm = dm, groups = 'g', data = meta), c('dm', 'x'), 'groups'))
expect_true(rule(list(x = m[1:5, ], dm = dm, groups = 'g', data = meta), c('dm', 'x'), 'groups'))


# The taxonomy, and features by group ========================================

tax  <- matrix(c('Bacteria', 'Bacteria', 'Archaea', 'Firmicutes', '', NA, 'x', 'y', 'z'), 3L, dimnames = list(c('f1', 'f2', 'f3'), c('Kingdom', 'Phylum', 'Class')))
taxa <- list(
  matrix = tax, bare = unname(tax), frame = as.data.frame(tax, stringsAsFactors = FALSE), factors = as.data.frame(tax, stringsAsFactors = TRUE), numbers = data.frame(a = 1:3, b = c(1.5, NA, 2)),
  otu = data.frame(.otu = rownames(tax), tax, stringsAsFactors = FALSE), lineages = c(f3 = 'a; b ;c', f1 = 'a;;d;', f2 = NA), unnamed = c('a;b', '', ';x'), factor = factor(c(f1 = 'a;b', f2 = 'c', f3 = 'a')),
  more = rbind(tax, f4 = 'q'), less = tax[-1L, ], twice = `rownames<-`(tax, c('f1', 'f1', 'f2')), named_twice = rbind(tax, f1 = 'q'), none = tax[0L, ], no_ranks = tax[, 0L], empty = character(0),
  list = list(1), number = 1, true = TRUE, false = FALSE )
same_table <- function (r, n) identical(call_outcome(r), call_outcome(n))
for (nm in names(taxa)) for (f in list(NULL, c('f1', 'f2', 'f3'), c('f3', 'f2'), paste0('g', 1:7), c('f1', 'f2', 'f9'))) expect_true(
  same_table(taxonomy_table(taxa[[nm]], f), native_call('.taxonomy', taxonomy = taxa[[nm]], features = f)), info = paste(nm, length(f)) )

# The name of a rank: of the taxonomy that the table carries.
carried <- structure(matrix(1, 2, 3), .taxonomy = tax)
expect_error(native_call('.feature_groups', feature_groups = 'Genus', counts = carried, p = 3L),
             '`feature_groups` must name a rank of the taxonomy in `counts` ("Kingdom", "Phylum", "Class"), not "Genus".', fixed = TRUE)
expect_identical(native_call('.taxonomy', taxonomy = TRUE, counts = carried), taxonomy_table(tax))


# Why a level has no result ==================================================

for (p in list(c('a(b|cd)?e', 'xaeb'), c('a(b|cd)?e', 'xacde'), c('^.*(: [^:]*)[.] R$', 'a: b: c. R'), c('[0-9]+ (more )?s', 'at 12 more s'), c('x*$', 'aaxx'),
                 c('\\(([0-9]+)\\)', 'a (12) b'), c('(a|ab)c', 'abc'), c('^b', 'ab'), c('[^ab]+', 'abcd'), c('a.c', 'abbc'), c('(a|b|)$', 'xb'))) {
  hit <- regmatches(p[[2L]], regexec(p[[1L]], p[[2L]], perl = TRUE))[[1L]]
  one <- if (!length(hit)) NA_character_ else if (length(hit) > 1L && (nzchar(hit[[2L]]) || !nzchar(hit[[1L]]))) hit[[2L]] else hit[[1L]]
  expect_identical(native_call('.pattern', pattern = p[[1L]], text = p[[2L]]), one, info = p[[1L]])
}

messages <- c(
  '`groups` must have at least two different values.', 'All samples are in one group.', "'site' has a single value", '`y` has the same value for all', 'compares two groups, and `groups` has 1',
  '`x` must have at least two samples.', '`counts` must have at least 3 samples.', 'This test needs at least two more samples than groups: more samples than groups (4 samples, 3 groups).',
  'The model needs more samples than design columns (5 samples, 6 columns).', 'no residual degrees of freedom', 'No group has two or more samples.', 'needs at least 4 samples in the two groups',
  '`n_folds` is 5', '`boot_fraction` is', 'has 2 samples with no observations: S1, S2. Remove them first.', '`counts` has 9 samples with no observations.', '`counts` is empty', 'Samples have no counts',
  'Fewer than `min_sites` (5) samples', 'With `plots`, whole plots are exchanged. "dose" changes within plot "1" (1, 2). To test it, x.', 'With `plots`, whole plots are exchanged, so `groups` too',
  'All distances in `dm` are 0', '`dm` has the same distance for', '`x` has no variation', '`y` has no variation', '`x` must not contain NA', 'Too few samples for umap()', 'No pairs of samples',
  'The covariance is singular. Use fewer features, or others', 'No feature passes the filters', '`axes` must be between 1 and 1.', 'It is so already.', 'Its words\nstay.',
  'mgcv::gam(): `groups` failed. Give `groups` as a column. Then `cut()` it (see cut2())', 'something  went wrong', 'a. Use `x`. Set `y` to 1. b', '',
  'Subject "3" has more than one sample in "a": a paired test takes one sample per subject in each group.', '`contrast` group "b" is not one of the groups in `groups` (with samples): "a", "c".',
  'No stratum has samples of both "a" and "b": a stratified test compares the groups within strata.', 'no sinks here', '`control` must be one of a, b' )
labels <- replace(SPLIT_ARG_WORDS, c('groups', 'y'), c("'Body Site'", "'ph'"))
same   <- list(none = character(0), groups = c("'Body Site'" = "'gut'"), values = c('the strata' = '7'), more = c("'ph'" = '6.5', "'site'" = "'x'"))
for (n in c(1L, 2L, 5L)) for (s in names(same)) expect_identical(
  vapply(messages, function (msg) native_call('.split_why', msg = msg, labels = labels, same = same[[s]], n = n), ''),
  vapply(messages, function (msg) split_why(msg, list(labels = labels, same = same[[s]], n = n)), ''), info = paste(n, s) )


# The arguments for which the core takes a study's metadata though they name
# no column of it (COLUMN_ARGS, src/core/dataset.c) are those by which R does
# (names_none(), R/design.r), of the functions that take both.
local({
  file <- file.path('..', '..', '..', 'src', 'core', 'dataset.c')
  if (!file.exists(file)) return ()
  text  <- paste(readLines(file), collapse = ' ')
  text  <- sub('.*COLUMN_ARGS\\[\\] = \\{([^}]*)\\}.*', '\\1', text)
  known <- gsub('[" ]', '', strsplit(text, ',')[[1L]])
  schema <- mieco_schema()
  wanted <- character(0)
  for (fn in intersect(native_functions(), names(schema))) {
    ps  <- schema[[fn]]$params
    nms <- vapply(ps, `[[`, '', 'name')
    if (!all(c('counts', 'data') %in% nms) || fn %in% FROM_COUNTS_SKIP) next
    wanted <- c(wanted, nms[vapply(ps, function (p) p$type %in% c('samples', 'columns', 'model'), NA)])
  }
  expect_identical(sort(known), sort(setdiff(unique(wanted), 'test_samples')))
})


# `given`, the covariates of a fit, as an object =============================

# Its sample metadata, as `data` gives them.
x     <- matrix(1 + (0:239 * 7919) %% 101, 40, dimnames = list(paste0('S', 1:40), paste0('f', 1:6)))
meta  <- data.frame(age = 20 + (0:39 * 31) %% 47, ph = 5 + (0:39 * 17) %% 23 / 10, row.names = rownames(x))
y     <- stats::setNames(meta$ph * 2 + log(x[, 1L] / x[, 2L]), rownames(x))
biom  <- structure(list(metadata = meta), class = 'rbiom')
moxi  <- read_moxi(system.file('extdata', 'example.moxi', package = 'mieco'))
moxi$matrices[[1L]]$values <- x
moxi$axes$samples$fields   <- meta
none  <- structure(list(metadata = NULL), class = 'rbiom')
cls   <- environment()
setClass('phyloseq', representation(sam_data = 'ANY'), where = cls)
setClass('mock_sd', contains = 'list', representation(names = 'character', row.names = 'character'), where = cls)
phy   <- methods::new('phyloseq', sam_data = methods::new('mock_sd', unname(as.list(meta)), names = names(meta), row.names = rownames(meta)))
calls <- list(
  elastic_net         = function (g, ...) elastic_net(x, y, given = g, lambda = 0.1, ...),
  coda_lasso          = function (g, ...) coda_lasso(x, y, given = g, lambda = 0.1, ...),
  coda_lasso_pairwise = function (g, ...) coda_lasso_pairwise(x, y, given = g, lambda = 0.1, ...),
  cross_assoc         = function (g, ...) cross_assoc(x, data.frame(y = y), given = g, ...) )
quiet <- function (e) suppressWarnings(suppressMessages(e))
for (fn in names(calls)) {
  want <- quiet(calls[[fn]](meta))
  expect_identical(quiet(calls[[fn]](biom)), want, info = fn)
  expect_identical(quiet(calls[[fn]](phy)),  want, info = fn)
  expect_identical(quiet(calls[[fn]](moxi)), want, info = fn)
  # The samples' names in a column, as rbiom has them, and in another order.
  expect_identical(quiet(calls[[fn]](cbind(.sample = rownames(meta), `rownames<-`(meta, NULL))[40:1, ])), want, info = fn)
  err  <- tryCatch(quiet(calls[[fn]](none)), error = identity)
  expect_inherits(err, 'mieco_input_error', info = fn)
  expect_identical(err$arg, 'given', info = fn)
  expect_identical(conditionMessage(err), '`given`: the object has no metadata of its samples to use.', info = fn)
}
# Where `given` is columns of `data`, an object is what a table is.
says <- function (g) tryCatch(quiet(da_test(x, 'linda', y, given = g)), error = conditionMessage)
expect_identical(says(biom), '`given` must name columns of `data`.')
for (k in c('phyloseq', 'mock_sd')) removeClass(k, where = cls)
