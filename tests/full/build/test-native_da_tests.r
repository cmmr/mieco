# The two-group tests of features as the C core runs them by name (native_call(),
# R/native_call.r) against the R functions: the same object, its attributes in the
# same order, the same errors, warnings and messages (plans/core_call.md, "Parity is
# the test"). native_differ() is in helper.r. test-native_alpha_tests.r has the same
# for the tests of alpha diversity, and more of the metadata.

fns <- c('da_wilcoxon', 'da_ttest')
expect_true(all(fns %in% native_functions()))

differ <- function (args, of = fns, ...) {
  more  <- list(...)
  cases <- list()
  for (fn in of) for (nm in names(args)) {
    a <- args[[nm]]
    a <- c(a, more[setdiff(names(more), names(a))])
    cases[[paste(fn, nm)]] <- c(list(fn), a[names(a) %in% names(formals(fn))])
  }
  native_differ(cases)
}
agree <- function (args, ..., info = NULL) expect_identical(differ(args, ...), character(0), info = info)


# Fixed numbers, not R's generator: 24 samples, 7 features, some absent from some
# samples, and one from half of them.
n <- 24L
X <- matrix((1:(7L * n) * 7919L) %% 31L, n, 7L, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('f', 1:7)))
X[X < 6L] <- 0L
X[1:12, 2L] <- 0L
X[, 7L]     <- 4L
meta <- data.frame(
  row.names = rownames(X),
  two     = rep(c('skin', 'gut'), n / 2),
  three   = rep(c('b', 'a', 'c'), n / 3),
  dose    = rep(c(10, 2.5), n / 2),
  day     = rep(c(3L, 1L), each = n / 2),
  used    = rep(c(TRUE, FALSE), n / 2),
  when    = as.Date('2024-02-28') + rep(c(2, 0), n / 2),
  subject = rep(1:(n / 2), each = 2),
  block   = rep(c('p', 'q', 'r'), each = n / 3),
  gap     = replace(rep(c('x', 'y'), n / 2), c(2, 5), NA),
  hole    = replace(rep(c('x', 'y'), n / 2), 7, NA),
  same    = 'all',
  stringsAsFactors = FALSE )
meta$fac   <- factor(meta$three, levels = c('c', 'none', 'b', 'a'))
meta$ord   <- factor(meta$two, levels = c('skin', 'gut'), ordered = TRUE)
meta$level <- addNA(factor(meta$gap))


# The table ==================================================================

tables <- list(
  ints     = X,
  doubles  = X + 0,
  flags    = X > 9,
  bare     = unname(X),
  no_rows  = `rownames<-`(X, NULL),
  no_cols  = `colnames<-`(X, NULL),
  twice    = `colnames<-`(X, c('a', 'a', 'b', 'c', 'b', 'd', 'e')),
  na_cols  = `colnames<-`(X, c('a', NA, 'b', 'c', NA, 'd', 'e')),
  na_rows  = `rownames<-`(X, replace(rownames(X), 3L, NA)),
  same     = `rownames<-`(X, replace(rownames(X), 3L, 'S01')),
  one      = X[, 1L, drop = FALSE],
  no_zeros = X + 1L,
  constant = X * 0 + 3,
  zeros    = X * 0,
  empty    = replace(X, col(X) > 0 & row(X) == 5L, 0L),
  frame    = as.data.frame(X),
  missing  = replace(X, 3L, NA),
  infinite = replace(X + 0, 3L, Inf),
  negative = replace(X, 3L, -1L),
  parts    = X / 7,
  relative = X / rowSums(X),
  percent  = normalize(X, 'percent'),
  clr      = suppressMessages(normalize(X, 'clr')),
  rarefied = rarefy(X, depth = 30),
  vector   = X[, 1L],
  none     = X[, 0L],
  no_row   = X[0L, ],
  text     = matrix('a', n, 2L),
  array    = array(1, c(2, 2, 2)),
  list     = as.list(X[, 1L]),
  null     = NULL )
if (requireNamespace('Matrix', quietly = TRUE)) {
  dgT <- Matrix::sparseMatrix(row(X)[X > 0], col(X)[X > 0], x = X[X > 0] + 0, dims = dim(X), dimnames = dimnames(X))
  tables$dgC <- dgT
  tables$dge <- Matrix::Matrix(X + 0, sparse = FALSE)
  dgT        <- methods::as(dgT, 'TsparseMatrix')
  tables$dgT <- dgT
  k <- 1:3   # Repeated cells: summed, and one of the sums is 0.
  dgT@i <- c(dgT@i, dgT@i[k]); dgT@j <- c(dgT@j, dgT@j[k]); dgT@x <- c(dgT@x, dgT@x[1:2], 1)
  tables$repeats <- dgT
  tables$bare_dgC <- Matrix::sparseMatrix(row(X)[X > 0], col(X)[X > 0], x = X[X > 0] + 0, dims = dim(X))
}
if (requireNamespace('slam', quietly = TRUE)) {
  tables$slam      <- slam::as.simple_triplet_matrix(X)
  tables$bare_slam <- slam::as.simple_triplet_matrix(unname(X))
}
cases <- lapply(tables, function (x) list(counts = x))
agree(cases, groups = 'two', data = meta)
agree(cases, groups = 'gap', data = `rownames<-`(meta, NULL), norm = 'percent')
agree(cases, groups = 'two', data = meta, norm = 'none', subjects = 'subject')
agree(cases, groups = 'two', data = meta, split = 'block', norm = 'percent')
agree(cases[!names(cases) %in% 'vector'], groups = 'two', data = meta, split = 'day', pseudocount = 1)

# Samples in columns.
turned <- lapply(tables[lengths(lapply(tables, dim)) == 2L & !names(tables) %in% c('percent', 'clr', 'rarefied')], function (x)
  list(counts = if (inherits(x, 'simple_triplet_matrix')) slam::as.simple_triplet_matrix(t(as.matrix(x))) else if (isS4(x)) Matrix::t(x) else t(x)))
turned$percent <- list(counts = normalize(t(X), 'percent', margin = 2L))
agree(turned, groups = 'two', data = meta, margin = 2L)
agree(turned, groups = 'gap', data = meta, margin = 2, split = 'block', norm = 'tmm')

# A table that a binding turned (Python's, whose arrays lie row by row): `margin`,
# and so history, stay as the user has them.
for (m in 1:2) for (split in list(NULL, 'block')) for (zeros in list(NULL, 'czm')) {
  args <- list(groups = 'gap', data = meta, margin = m, split = split, norm = 'percent', zeros = zeros)
  mine <- if (m == 1L) X else t(X)
  expect_identical(suppressWarnings(do.call(native_call, c(list('da_ttest', counts = structure(t(mine), .margin = 3L - m)), args))), suppressWarnings(do.call(da_ttest, c(list(mine), args))), info = paste(m, split, zeros))
}

# An object's table, and its metadata.
own  <- X
objs <- list(
  rbiom    = structure(list(counts = t(own + 0), metadata = cbind(.sample = rownames(meta), meta)), class = 'rbiom'),
  bare     = structure(list(counts = t(own)), class = 'rbiom'),
  moxi     = moxi_object(own, data = meta), flipped = moxi_object(t(own), data = meta, flip = TRUE),
  rarefied = moxi_object(rarefy(own, depth = 30), data = meta) )
agree(lapply(objs, function (o) list(counts = o)), groups = 'two')
agree(lapply(objs, function (o) list(counts = o)), groups = 'gap', split = 'block')
agree(lapply(objs, function (o) list(counts = o)), groups = 'two', split = 'block', zeros = 'mult')
agree(lapply(objs, function (o) list(counts = o, data = o)), groups = 'two', subjects = 'subject')
agree(lapply(objs, function (o) list(counts = o)), groups = meta$two, data = meta)


# The groups =================================================================

named <- stats::setNames(meta$three, rownames(meta))
groups <- c(as.list(stats::setNames(nm = names(meta))), stats::setNames(lapply(meta, function (v) v), paste(names(meta), 'values')), list(
  turned   = rev(named),
  others   = c(named, extra = 'a'),
  few      = named[-1L],
  short    = meta$two[-1L],
  one      = 'a',
  na       = NA,
  all_na   = rep(NA, n),
  # (Two numbers of one text are two groups here, and one of alpha_wilcoxon()'s.)
  close    = rep(c(0.3, 0.1 + 0.2, 3), n / 3),
  minus    = rep(c(-1.5, 0, -10), n / 3),
  as_is    = I(meta$two),
  empty    = character(0),
  null     = NULL,
  list     = as.list(meta$two),
  matrix   = matrix(meta$two),
  frame    = meta['two'],
  formula  = ~ two ))
g <- lapply(groups, function (g) list(groups = g))
agree(g, counts = X, data = meta)
agree(g, counts = X)
agree(g, counts = unname(X), data = `rownames<-`(meta, NULL), split = 'block', pseudocount = 1)

datas <- list(
  turned   = meta[n:1, ],
  less     = meta[-(3:4), ],
  no_names = `rownames<-`(meta, NULL),
  short    = `rownames<-`(meta, NULL)[-1L, ],
  sample   = `rownames<-`(cbind(.sample = rev(rownames(meta)), meta[n:1, ]), NULL),
  matrix   = as.matrix(meta[c('two', 'gap')]),
  no_cols  = matrix(meta$two, n),
  vector   = stats::setNames(meta$two, rownames(meta)),
  factor   = factor(meta$two),
  list     = as.list(meta),
  null     = NULL,
  empty    = meta[0L, ] )
for (g in c('two', 'gap', 'group', 'V1')) agree(lapply(datas, function (d) list(data = d)), counts = X, groups = g, info = g)
agree(lapply(datas, function (d) list(data = d)), counts = X, groups = meta$two)
agree(lapply(datas, function (d) list(data = d)), counts = X, groups = meta$two, split = meta$block)

contrasts <- list(
  none = NULL, first = c('b', 'a'), last = c('a', 'c'), rest = c('c', NA), factor = factor(c('b', 'a')), same = c('a', 'a'), other = c('a', 'z'), na = c(NA, 'a'),
  one = 'a', number = 1:2, list = list('a', 'b'), named = c(x = 'a', y = 'b'), empty = character(0), text = 'three', formula = ~ a )
agree(lapply(contrasts, function (v) list(contrast = v)), counts = X, groups = 'three', data = meta)
agree(lapply(contrasts, function (v) list(contrast = v)), counts = X, groups = 'three', data = meta, split = 'block')
agree(list(numbers = list(contrast = c(10, 2.5)), text = list(contrast = c('10', '2.5')), nan = list(contrast = c(10, NaN))), counts = X, groups = 'dose', data = meta)
agree(list(date = list(contrast = meta$when[1:2]), text = list(contrast = as.character(meta$when[2:1]))), counts = X, groups = 'when', data = meta)

# A side of one sample.
single <- c('a', rep('b', n - 1L))
agree(list(trt = list(groups = single), ref = list(groups = single, contrast = c('b', 'a')), equal = list(groups = single, var_equal = TRUE)), counts = X)


# Norms, pseudocounts, and zeros replaced ====================================

for (norm in c('none', 'percent', 'chord', 'hellinger', 'binary', 'clr', 'rclr', 'log', 'css', 'tmm', 'rle', 'rle_poscounts', 'gmpr')) agree(list(
  plain = list(), subjects = list(subjects = 'subject'), strata = list(strata = 'block'), split = list(split = 'block'), turned = list(counts = t(X), margin = 2L), zeros = list(zeros = 'sq'),
  given = list(pseudocount = 0.25), negative = list(counts = X - 5L), cpus = list(cpus = 1L)), counts = X, groups = 'two', data = meta, norm = norm, info = norm)
for (zeros in list('mult', 'czm', 'gbm', 'sq', 'bl', 'GBM', 'cmultRepl', 'Bayes', 'count zero', 's', 'squ', 'b', 'x', '', '9', NA, NA_character_, c('sq', 'bl'), 1, TRUE, list('sq'))) agree(list(
  plain = list(), log = list(norm = 'log'), subjects = list(subjects = 'subject', norm = 'percent'), split = list(split = 'block'), turned = list(counts = t(X), margin = 2L),
  both = list(pseudocount = 1), auto = list(pseudocount = 'auto'), null = list(pseudocount = NULL), depths = list(norm = 'css'), parts = list(counts = X / 7), empty = list(counts = tables$empty),
  absent = list(counts = cbind(X, f8 = 0L)), bare = list(counts = unname(cbind(X, 0L))), rare = list(counts = cbind(X, f8 = c(1L, rep(0L, n - 1L)))), sparse = list(counts = tables$dgC),
  missing = list(counts = tables$missing), negative = list(counts = tables$negative), done = list(counts = tables$percent), log_done = list(counts = tables$clr), rarefied = list(counts = tables$rarefied),
  one = list(counts = X[1L, , drop = FALSE]), few = list(counts = matrix(c(1, 0, 0, 0, 1, 1, 1, 1), 2L), groups = 1:2) ), counts = X, groups = 'two', data = meta, zeros = zeros, info = format(zeros))
# The core's table of these is R's: by every name and alias, and its first letters.
aliases <- unlist(strsplit(gsub('[^a-z ]', '', tolower(c(ZERO_REPLACEMENTS$id, ZERO_REPLACEMENTS$alt_ids, gsub(' ', '', ZERO_REPLACEMENTS$name)))), ' '))
agree(lapply(stats::setNames(nm = c(aliases, substr(aliases, 1L, 5L), substr(aliases, 1L, 2L))), function (z) list(zeros = z)), counts = X, groups = 'two', data = meta)


# The other arguments, and what is refused ===================================

bad <- list(
  null = NULL, na = NA, na_real = NA_real_, na_text = NA_character_, two = c(1, 2), none = integer(0), text = 'a', flag = TRUE, not = FALSE,
  flags = c(TRUE, FALSE), half = 0.5, zero = 0, one = 1, whole = 2L, inf = Inf, minus = -1, list = list(1), factor = factor('holm'), holm = 'holm',
  start = 'bonf', several = 'ho', empty = '', upper = 'BH', within = 'Within', methods = c('van', 'coin'), clr = 'CLR', chisq = 'chisq', ch = 'ch', rl = 'rl',
  named = c(a = TRUE), probs = c(a = 0.1, b = 0.9), formula = y ~ x, matrix = matrix(TRUE), numbers = matrix(0.5), subject = 'subject', block = 'block', gap = 'gap', all = 'all', level = 'level' )
bad$date <- as.Date('2024-01-01')
for (fn in fns) for (a in setdiff(names(formals(fn)), c('counts', 'groups', 'data', 'split', 'zeros'))) {
  # (match.arg()'s own words, which R's versions write in different quotes.)
  vals <- bad[setdiff(names(bad), if (a == 'strata_method') setdiff(names(which(vapply(bad, is.character, NA))), c('na_text', 'within', 'methods')))]
  for (more in list(list(), list(split = 'block'), list(strata = 'block'), list(subjects = 'subject'))) {
    if (length(more) && (names(more) == a || !names(more) %in% names(formals(fn)))) next
    if (all(c('subjects', 'strata') %in% c(a, names(more)))) next
    cases <- lapply(vals, function (v) c(list(fn, counts = X, groups = 'two', data = meta), stats::setNames(list(v), a), more))
    expect_identical(native_differ(cases), character(0), info = paste(fn, a, names(more)))
  }
}
for (p in stats::p.adjust.methods) agree(list(plain = list(), split = list(split = 'block'), level = list(split = 'block', split_adjust = 'level')),
                                         counts = X, groups = 'two', data = meta, p_adjust = p, alpha = 0.5, info = p)
agree(list(level = list(conf_level = 0.5), equal = list(var_equal = TRUE), named = list(var_equal = c(a = TRUE)), paired = list(var_equal = TRUE, subjects = 'subject'),
           split = list(var_equal = TRUE, split = 'block')), counts = X, groups = 'two', data = meta, of = 'da_ttest')
agree(list(one = list(gfc_probs = 0.5), ends = list(gfc_probs = c(0, 1)), default = list(gfc_probs = seq(0.1, 0.9, 0.05)), short = list(gfc_probs = c(a = 0.2, b = 0.8)),
           above = list(gfc_probs = 1.1), paired = list(gfc_probs = 0.5, subjects = 'subject'), strata = list(gfc_probs = 0.5, strata = 'block')), counts = X, groups = 'two', data = meta, of = 'da_wilcoxon')

# Which error comes first, and arguments that are not there.
agree(list(none = list(), counts = list(counts = X), groups = list(groups = 'two'), data = list(counts = X, data = meta), split = list(split = 'block', data = meta),
           cpus = list(counts = 'a', groups = 'nothing', cpus = 0), level = list(counts = X, groups = 'nothing', conf_level = 2, alpha = NA), norm = list(counts = X, norm = 'x', cpus = 0),
           both = list(counts = X, subjects = 1, strata = 2, zeros = 'x'), margin = list(counts = X, margin = 3, zeros = 'sq')))


# Pairs and strata ===========================================================

lone  <- meta; lone$subject[c(1, 4)] <- c(90, 91); lone$block[1:2] <- c('only', 'alone')
twice <- meta; twice$subject[3L] <- 1L
apart <- meta; apart$subject <- seq_len(n); apart$block <- meta$two
pairs <- list(
  subjects = list(subjects = 'subject'), vector = list(subjects = meta$subject), factor = list(subjects = factor(meta$subject, levels = 30:1)),
  text = list(subjects = paste('subject', meta$subject)), lone = list(subjects = 'subject', data = lone), twice = list(subjects = 'subject', data = twice),
  apart = list(subjects = 'subject', data = apart), gap = list(subjects = 'subject', groups = 'gap'), hole = list(subjects = 'hole'), other = list(subjects = 'nothing'),
  both = list(subjects = 'subject', strata = 'block'), rest = list(subjects = rep(1:8, each = 3), groups = 'three', contrast = c('a', NA)),
  three = list(subjects = rep(1:8, each = 3), groups = 'three', contrast = c('c', 'a')) )
for (norm in c('clr', 'rclr', 'none')) agree(pairs, counts = X, groups = 'two', data = meta, norm = norm, info = norm)
agree(pairs, counts = X, groups = 'two', data = meta, split = 'day')
for (m in list(NULL, 'coin', 'within', 'van_elteren', 'VAN')) agree(list(
  strata = list(strata = 'block'), vector = list(strata = meta$block), numbers = list(strata = 'day'), lone = list(strata = 'block', data = lone),
  apart = list(strata = 'block', data = apart), hole = list(strata = 'hole'), rclr = list(strata = 'block', norm = 'rclr'), constant = list(strata = 'block', counts = tables$constant),
  split = list(strata = 'day', split = 'block') ), counts = X, groups = 'two', data = meta, of = 'da_wilcoxon', strata_method = m, info = m)


# A split: features that a level lacks, and groups that it hasn't ============

wide <- meta
wide$site <- rep(c('gut', 'skin', 'ear'), c(12, 9, 3))
wide$two[wide$site == 'ear'] <- 'gut'                   # A level without two groups,
wide$tiny <- replace(rep('a', n), n, 'b')                # one of one sample,
wide$lost <- replace(wide$gap, wide$site == 'ear', NA)   # and one without any.
wide$p_value <- wide$site
wide$three[13:14] <- 'z'                                 # A group of one level only.
for (adjust in c('all', 'level')) agree(list(
  site = list(split = 'site'), vector = list(split = wide$site), factor = list(split = factor(wide$site, levels = c('skin', 'x', 'gut', 'ear'))),
  named = list(split = stats::setNames(wide$site, rownames(wide)), data = NULL, groups = wide$two), bare = list(split = wide$site, data = NULL, groups = wide$two, counts = unname(X)),
  tiny = list(split = 'tiny'), lost = list(split = 'site', groups = 'lost'), missing = list(split = 'gap'), both = list(split = 'gap', groups = 'hole'),
  number = list(split = 'dose', groups = 'three'), flag = list(split = 'used', groups = 'three'), date = list(split = 'when', groups = 'three'), taken = list(split = 'p_value'),
  groups = list(split = 'site', groups = 'three'), contrast = list(split = 'site', groups = 'three', contrast = c('b', 'a')), once = list(split = 'site', groups = 'three', contrast = c('b', 'z')),
  fac = list(split = 'site', groups = 'fac'), ord = list(split = 'ord', groups = 'fac'), level = list(split = 'level', groups = 'three'), same = list(split = 'same'),
  twice = list(split = 'site', counts = tables$twice), na_cols = list(split = 'site', counts = tables$na_cols), percent = list(split = 'site', counts = tables$percent),
  rarefied = list(split = 'site', counts = tables$rarefied), rclr = list(split = 'site', norm = 'rclr'), only = list(split = 'site', counts = X[, 2L, drop = FALSE]),
  zeros = list(split = 'site', zeros = 'bl'), apart = list(split = 'site', groups = rep(c('u', 'v', 'w', 'x'), each = 6)) ),
  counts = X, groups = 'two', data = wide, split_adjust = adjust, info = adjust)
agree(list(
  itself = list(split = 'two'), each = list(split = rownames(meta)), many = list(split = c('two', 'block')), nothing = list(split = 'nothing'), na = list(split = NA),
  list = list(split = as.list(meta$two)), short = list(split = 1:3), formula = list(split = ~ block), frame = list(split = meta['block']),
  no_groups = list(split = 'block', groups = NULL), bad_groups = list(split = 'block', groups = 'nothing'), bad_data = list(split = 'block', data = as.list(meta)),
  adjust = list(split = 'block', split_adjust = 'none'), alone = list(split_adjust = 'level'), fails = list(split = 'block', groups = 'same'), margin = list(split = 'block', margin = 3),
  strata = list(split = 'block', strata = 'block'), permute = list(split = 'block', p_adjust = 'x') ), counts = X, groups = 'two', data = meta)

r <- native_call('da_wilcoxon', counts = X, groups = 'two', data = wide, split = 'day', pseudocount = 2)
expect_true('Absent: 0 in every sample of this level.' %in% r$reason)
expect_identical(da_table(r), da_table(da_wilcoxon(X, 'two', wide, split = 'day', pseudocount = 2)))


# What only R can do =========================================================

late <- meta; late$when <- as.POSIXct('2024-02-28', tz = 'UTC') + rep(c(86400, 0), n / 2)
e    <- call_outcome(native_call('da_ttest', counts = X, groups = 'when', data = late))
expect_identical(e[c('error', 'arg')], list(error = c('mieco_not_native', 'mieco_error', 'error', 'condition'), arg = 'groups'))


# Any number of threads.
for (fn in fns) for (norm in c('clr', 'tmm')) expect_identical(
  native_call(fn, counts = X, groups = 'two', data = meta, norm = norm, pseudocount = 1, cpus = 1L),
  native_call(fn, counts = X, groups = 'two', data = meta, norm = norm, pseudocount = 1, cpus = 2L), info = paste(fn, norm) )
