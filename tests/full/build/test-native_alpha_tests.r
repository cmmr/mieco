# The two- and k-group tests of alpha diversity as the C core runs them by name
# (native_call(), R/native_call.r) against the R functions: the same object,
# its attributes in the same order, the same errors, warnings and messages
# (plans/core_call.md, "Parity is the test"). native_differ() is in helper.r. The
# parts of the frame that they are built of are in test-native_data.r.

fns <- c('alpha_wilcoxon', 'alpha_ttest', 'alpha_kruskal')
expect_true(all(fns %in% native_functions()))
two <- fns[1:2]

# The cases `args` (lists of arguments, by name), for each function of `of`,
# with those that it has.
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


# Fixed numbers, not R's generator: three metrics, one with ties; 24 samples.
n    <- 24L
X    <- cbind(shannon = ((1:n * 7919L) %% 101L) / 17, observed = (1:n * 31L) %% 9L, mine = sqrt(1:n) - (1:n %% 5))
rownames(X) <- sprintf('S%02d', seq_len(n))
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
  `Body Site` = rep(c('\u00e9t\u00e9', '\u4e2d'), n / 2),
  stringsAsFactors = FALSE, check.names = FALSE )
meta$fac   <- factor(meta$three, levels = c('c', 'none', 'b', 'a'))
meta$ord   <- factor(meta$two, levels = c('skin', 'gut'), ordered = TRUE)
meta$level <- addNA(factor(meta$gap))


# The values =================================================================

v    <- X[, 1L]
rare <- shannon(rarefy(big_mtx, depth = 5))
g104 <- rep(c('u', 'v'), 52)
xs   <- list(
  matrix   = X,
  frame    = as.data.frame(X),
  ints     = X[, 2L, drop = FALSE] + 0L,
  vector   = v,
  bare     = unname(v),
  short    = v[1:8],
  no_names = unname(X),
  no_cols  = `colnames<-`(X, NULL),
  blank    = `colnames<-`(X, c('a', '', NA)),
  twice    = `colnames<-`(X, c('a', 'a', 'b')),
  na_name  = `rownames<-`(X, replace(rownames(X), 3L, NA)),
  na_names = `rownames<-`(X, replace(rownames(X), 3:4, NA)),
  same     = `rownames<-`(X, replace(rownames(X), 3L, 'S01')),
  missing  = replace(X, c(3, 30, 31, 50, 70), c(NA, NaN, Inf, -Inf, NA)),
  holes    = replace(X, 1:24, NA),
  constant = X * 0 + 1,
  numbered = data.frame(a = v, row.names = NULL),
  row_ints = data.frame(a = c(v, 1))[seq_len(n), , drop = FALSE],
  dates    = data.frame(a = structure(unname(v), class = 'Date')),
  none     = X[, 0L],
  no_rows  = X[0L, ],
  one_row  = X[1L, , drop = FALSE],
  array    = array(1, c(2, 2, 2)),
  text     = matrix('a', n, 1L),
  flags    = X > 2,
  factor   = factor(v),
  list     = as.list(v),
  null     = NULL,
  formula  = y ~ x )
for (g in list('two', unname(meta$two))) for (pw in c(FALSE, TRUE)) {
  mine <- lapply(xs, function (x) list(x = x, groups = if (length(g) > 1L) g[seq_len(max(1L, NROW(x)))] else g, pairwise = pw))
  agree(mine, data = if (length(g) == 1L) meta, info = paste(length(g), pw))
}

# The values of a metric are named for it, and their history goes on. A vector
# is named for its variable.
agree(list(alpha = list(x = rare, groups = g104), data = list(x = shannon(counts), groups = c('a', 'b', 'a', 'b')),
           hill = list(x = hill(big_mtx, q = 1), groups = g104, pairwise = TRUE), sum = list(x = rare + 1, groups = g104),
           score = list(x = structure(v, method = 'dysbiosis_score', class = 'mieco', .mieco = list(kind = 'alpha')), groups = meta$two)))
some_values <- v
expect_identical(native_call('alpha_ttest', x = some_values, groups = meta$two), alpha_ttest(some_values, meta$two))
expect_identical(native_call('alpha_ttest', x = some_values, groups = 'two', data = meta, split = 'block')$metric, rep('some_values', 3L))
expect_identical(native_call('alpha_ttest', x = v + 0, groups = meta$two)$metric, 'x')


# The groups and the metadata ================================================

cols <- names(meta)

# Dates are groups in every version of R, and times too (R's factor() reads the
# levels as numbers before R 4, and later by a text without "00:00:00").
expect_identical(alpha_factor(as.Date('2024-02-28') + c(2, 0, NA, 2)), factor(c('2024-03-01', '2024-02-28', NA, '2024-03-01')))
expect_identical(as.integer(alpha_factor(as.POSIXct('2024-02-28', tz = 'UTC') + c(3600, 0, NA, 3600))), c(2L, 1L, NA, 2L))
for (pw in c(FALSE, TRUE)) {
  agree(lapply(stats::setNames(nm = cols), function (g) list(groups = g)),        x = X, data = meta, pairwise = pw, info = pw)
  agree(lapply(stats::setNames(nm = cols), function (g) list(groups = meta[[g]])), x = X, pairwise = pw, info = pw)
}
named <- stats::setNames(meta$three, rownames(meta))
groups <- list(
  turned   = rev(named),
  others   = c(named, extra = 'a'),
  few      = named[-1L],
  unnamed  = unname(named),
  short    = meta$two[-1L],
  one      = 'a',
  no_col   = 'nothing',
  na       = NA,
  na_text  = NA_character_,
  all_na   = rep(NA, n),
  nan      = replace(meta$dose, 2L, NaN),
  close    = rep(c(1e15, 1e15 + 2, 3), n / 3),
  sizes    = rep(c(1e5, 123456, 1e-5, 0.1 + 0.2), n / 4),
  minus    = rep(c(-1.5, 0, -10), n / 3),
  whole    = rep(c(100000L, 7L), n / 2),
  as_is    = I(meta$two),
  same     = rep('a', n),
  each     = letters[seq_len(n)],
  empty    = character(0),
  null     = NULL,
  list     = as.list(meta$two),
  matrix   = matrix(meta$two),
  frame    = meta['two'],
  formula  = ~ two,
  text     = '~ two',
  twice    = stats::setNames(meta$two, rep(c('a', 'b'), n / 2)),
  own_na   = factor(rep(c('NA', NA), n / 2), exclude = NULL) )
for (pw in c(FALSE, TRUE)) {
  g <- lapply(groups, function (g) c(list(groups = g), if (is.null(g)) NULL))
  agree(g, x = X, pairwise = pw)
  agree(g, x = X, pairwise = pw, data = meta)
  agree(g, x = unname(X), pairwise = pw)
}

datas <- list(
  turned   = meta[n:1, ],
  more     = rbind(meta, extra = meta[1L, ]),
  less     = meta[-(3:4), ],
  no_names = `rownames<-`(meta, NULL),
  part     = `rownames<-`(rbind(meta, meta), NULL)[seq_len(n), ],
  short    = `rownames<-`(meta, NULL)[-1L, ],
  numbers  = `rownames<-`(meta, n:1),
  sample   = `rownames<-`(cbind(.sample = rev(rownames(meta)), meta[n:1, ]), NULL),
  sample2  = `rownames<-`(cbind(.sample = 'a', meta), NULL),
  matrix   = as.matrix(meta[c('two', 'gap')]),
  no_cols  = matrix(meta$two, n),
  repeats  = { d <- as.matrix(meta[c(1:n, 3, 3), 'two', drop = FALSE]); rownames(d)[n + 1:2] <- 'S03'; d },
  vector   = stats::setNames(meta$two, rownames(meta)),
  factor   = factor(meta$two),
  list     = as.list(meta),
  null     = NULL,
  empty    = meta[0L, ],
  no_col   = meta[, 0L],
  odd      = { d <- meta; d$l <- as.list(1:n); d$m <- matrix(1:(2 * n), n); d },
  numeric  = `rownames<-`(meta, NULL) )
for (g in c('two', 'gap', 'group', 'V1')) {
  agree(lapply(datas, function (d) list(data = d)), x = X, groups = g, info = g)
  agree(lapply(datas, function (d) list(data = d)), x = unname(X), groups = g, info = g)
}
agree(lapply(datas, function (d) list(data = d)), x = X, groups = meta$two)
agree(lapply(datas[c('turned', 'numbers', 'numeric')], function (d) list(data = d)), x = `rownames<-`(X, n:1), groups = 'two')
agree(lapply(c(head = 1, all = 2), function (k) list(data = if (k == 1) utils::head(datas$no_names, 12L) else datas$no_names[1:12, ])),
      x = `rownames<-`(X[1:12, ], 12:1), groups = 'two')
agree(list(matrix = list(groups = 'm'), split = list(groups = 'two', split = 'm')), x = X, data = datas$odd)
# (A list as a column: base R's own error, or what it makes of the list.)
expect_error(native_call('alpha_ttest', x = X, groups = 'l', data = datas$odd), '`groups` must have one number, text or logical value per sample.', fixed = TRUE)

# The metadata of an object, whose history goes on.
own  <- counts_int[rep(1:4, 3), ]
rownames(own) <- rownames(X)[1:12]
objs <- list(
  rbiom = structure(list(counts = t(own), metadata = cbind(.sample = rownames(meta), meta)), class = 'rbiom'), bare = structure(list(counts = t(own)), class = 'rbiom'),
  moxi  = moxi_object(own, data = meta[1:12, ]), rare = moxi_object(rarefy(own, depth = 5), data = meta[1:12, ]) )
agree(lapply(objs, function (d) list(data = d)), x = X[1:12, ], groups = 'two')
agree(lapply(objs, function (d) list(data = d)), x = shannon(own), groups = 'two', split = 'day')

# Missing values: left out with one warning, whose fields are the same.
agree(list(subjects = list(groups = 'gap', subjects = 'subject'), strata = list(groups = 'gap', strata = 'hole'),
           both = list(groups = meta$gap, strata = meta$hole), named = list(groups = stats::setNames(meta$gap, rownames(meta)))), x = X, data = meta, of = two)
w <- call_outcome(native_call('alpha_ttest', x = X, groups = 'gap', data = meta))$warnings[[1L]]
expect_identical(w[[1L]][1:2], c('mieco_na_dropped', 'mieco_warning'))
expect_identical(w[-(1:2)], list(samples = c('S02', 'S05'), columns = 'gap', n_dropped = 2L, n_used = 22L))
expect_identical(call_outcome(native_call('alpha_ttest', x = X, groups = rep(NA, n)))$error[1:2], c('mieco_na_error', 'mieco_input_error'))


# The other arguments, and what is refused ===================================

bad <- list(
  null = NULL, na = NA, na_real = NA_real_, na_text = NA_character_, two = c(1, 2), none = integer(0), text = 'a', flag = TRUE, not = FALSE,
  flags = c(TRUE, FALSE), half = 0.5, zero = 0, one = 1, whole = 2L, inf = Inf, list = list(1), factor = factor('holm'), holm = 'holm',
  start = 'bonf', several = 'ho', empty = '', upper = 'BH', dunn = 'dunn', kruskal = 'kruskal', within = 'Within', methods = c('van', 'coin'),
  named = c(a = TRUE), formula = y ~ x, matrix = matrix(TRUE), subject = 'subject', block = 'block', gap = 'gap', all = 'all', level = 'level' )
for (fn in fns) for (a in setdiff(names(formals(fn)), c('x', 'groups', 'data', 'split'))) {
  # (match.arg()'s own words, which R's versions write in different quotes.)
  vals <- bad[setdiff(names(bad), if (a == 'strata_method') setdiff(names(which(vapply(bad, is.character, NA))), c('na_text', 'within', 'methods')))]
  for (more in list(list(), list(pairwise = TRUE), list(split = 'block'), list(strata = 'block'))) {
    if (length(more) && (names(more) == a || !names(more) %in% names(formals(fn)))) next
    if (a == 'subjects' && 'strata' %in% names(more)) next
    cases <- lapply(vals, function (v) c(list(fn, x = X, groups = 'two', data = meta), stats::setNames(list(v), a), more))
    expect_identical(native_differ(cases), character(0), info = paste(fn, a, names(more)))
  }
}
e <- call_outcome(native_call('alpha_wilcoxon', x = X, groups = 'two', data = meta, strata = 'block', strata_method = 'x'))
expect_identical(e[2:3], list(message = "`strata_method` must be 'coin', 'within' or 'van_elteren'.", arg = 'strata_method'))
expect_error(alpha_wilcoxon(X, 'two', meta, strata = 'block', strata_method = 'x'), 'should be one of')

agree(list(
  first = list(contrast = c('b', 'a')), last = list(contrast = c('a', 'c')), rest = list(contrast = c('c', NA)), factor = list(contrast = factor(c('b', 'a'))),
  same = list(contrast = c('a', 'a')), none = list(contrast = c('a', 'z')), na = list(contrast = c(NA, 'a')), one = list(contrast = 'a'),
  number = list(contrast = 1:2), list = list(contrast = list('a', 'b')), pairs = list(contrast = c('a', 'b'), pairwise = TRUE),
  subjects = list(contrast = c('a', NA), subjects = 'subject'), strata = list(contrast = c('b', NA), strata = 'block') ), x = X, groups = 'three', data = meta, of = two)
agree(list(numbers = list(contrast = c(10, 2.5)), text = list(contrast = c('10', '2.5')), nan = list(contrast = c(10, NaN))), x = X, groups = 'dose', data = meta, of = two)
agree(list(yes = list(var_equal = TRUE), pairs = list(var_equal = TRUE, pairwise = TRUE), split = list(var_equal = TRUE, split = 'block'),
           paired = list(var_equal = TRUE, subjects = 'subject')), x = X, groups = 'two', data = meta, of = 'alpha_ttest')
for (level in c(0.5, 0.8, 0.9, 0.99, 0.9999)) agree(list(level = list(conf_level = level), paired = list(conf_level = level, subjects = 'subject')),
                                                    x = X, groups = 'two', data = meta, of = two)
for (m in stats::p.adjust.methods) agree(list(pairs = list(p_adjust = m), split = list(p_adjust = m, split = 'block')), x = X, groups = 'three', data = meta, pairwise = TRUE, info = m)
agree(list(holm = list(posthoc = 'dunn'), kruskal = list(posthoc = 'kruskal'), missing = list(x = xs$missing), split = list(posthoc = 'kruskal', split = 'two')),
      x = X, groups = 'three', data = meta, pairwise = TRUE, of = 'alpha_kruskal')

# Which error comes first, and arguments that are not there.
agree(list(none = list(), x = list(x = X), groups = list(groups = 'two'), data = list(x = X, data = meta), split = list(split = 'block', data = meta),
           cpus = list(x = 'a', groups = 'nothing', cpus = 0), level = list(x = X, groups = 'nothing', conf_level = 2, pairwise = NA)))


# Pairs and strata ===========================================================

lone  <- meta; lone$subject[c(1, 4)] <- c(90, 91); lone$block[1:2] <- c('only', 'alone')
twice <- meta; twice$subject[3L] <- 1L
apart <- meta; apart$subject <- seq_len(n); apart$block <- meta$two
agree(list(
  subjects = list(subjects = 'subject'), vector = list(subjects = meta$subject), factor = list(subjects = factor(meta$subject, levels = 30:1)),
  text = list(subjects = paste('subject', meta$subject)), lone = list(subjects = 'subject', data = lone), twice = list(subjects = 'subject', data = twice),
  apart = list(subjects = 'subject', data = apart), missing = list(subjects = 'subject', x = xs$missing), other = list(subjects = 'nothing'),
  both = list(subjects = 'subject', strata = 'block'), pairs = list(subjects = 'block', groups = 'three', pairwise = TRUE),
  constant = list(subjects = 'subject', x = xs$constant) ), x = X, groups = 'two', data = meta, of = two)
agree(list(pairs = list(subjects = rep(1:8, each = 3), groups = 'three', pairwise = TRUE), one = list(subjects = rep(1:8, each = 3), groups = 'three', contrast = c('c', 'a'))),
      x = X, data = meta, of = two)
for (m in list(NULL, 'coin', 'within', 'van_elteren', 'VAN')) agree(list(
  strata = list(strata = 'block'), vector = list(strata = meta$block), numbers = list(strata = 'day'), lone = list(strata = 'block', data = lone),
  apart = list(strata = 'block', data = apart), missing = list(strata = 'block', x = xs$missing), pairs = list(strata = 'block', groups = 'three', pairwise = TRUE),
  constant = list(strata = 'block', x = xs$constant), split = list(strata = 'day', split = 'block') ),
  x = X, groups = 'two', data = meta, of = 'alpha_wilcoxon', strata_method = m, info = m)


# A correlation ==============================================================

num <- meta
num$ph    <- ((1:n * 13L) %% 17L) / 3
num$whole <- (1:n * 5L) %% 7L
num$holed <- replace(num$ph, c(3, 9), NA)
num$inf   <- replace(num$ph, 3L, Inf)
num$flat  <- 2
num$up    <- X[, 1L]
for (method in c('spearman', 'pearson')) {
  agree(lapply(stats::setNames(nm = names(num)), function (g) list(groups = g)),        x = X, data = num, method = method, of = 'alpha_cor', info = method)
  agree(lapply(stats::setNames(nm = names(num)), function (g) list(groups = num[[g]])), x = X, method = method, of = 'alpha_cor', info = method)
  agree(lapply(xs, function (x) list(x = x, groups = num$ph[seq_len(max(1L, NROW(x)))])), method = method, of = 'alpha_cor', info = method)
  agree(lapply(stats::setNames(nm = 2:6), function (k) list(x = X[seq_len(k), ], groups = num$ph[seq_len(k)])), method = method, of = 'alpha_cor', info = method)
  # Metrics with 0 to 5 values.
  few <- replace(X[, rep(1:3, 2)], row(X[, rep(1:3, 2)]) > col(X[, rep(1:3, 2)]) - 1L, NA)
  agree(list(few = list(x = few), down = list(x = cbind(X, a = -num$ph, b = num$ph)), level = list(conf_level = 0.5), split = list(split = 'block'), each = list(split = 'block', split_adjust = 'level'),
             gap = list(split = 'gap'), few_split = list(x = few, split = 'block'), flat = list(groups = 'flat', split = 'block'), itself = list(split = 'ph'), text = list(groups = 'two', split = 'block')),
        x = X, groups = 'ph', data = num, method = method, of = 'alpha_cor', info = method)
}
for (a in c('method', 'conf_level', 'p_adjust', 'split_adjust', 'cpus')) for (more in list(list(), list(split = 'block'))) {
  cases <- lapply(c(bad, list(pearson = 'pearson', short = 'pear')), function (v) c(list('alpha_cor', x = X, groups = 'ph', data = num), stats::setNames(list(v), a), more))
  expect_identical(native_differ(cases), character(0), info = paste('alpha_cor', a, names(more)))
}
agree(list(none = list(), x = list(x = X), groups = list(groups = num$ph), text = list(x = X, groups = letters[1:24]), null = list(x = X, groups = NULL)), of = 'alpha_cor')
agree(list(alpha = list(x = rare)), groups = sqrt(1:104), of = 'alpha_cor')
some_values <- X[, 1L]
expect_identical(native_call('alpha_cor', x = some_values, groups = num$ph), alpha_cor(some_values, num$ph))


# A split ====================================================================

wide <- meta
wide$site <- rep(c('gut', 'skin', 'ear'), c(12, 9, 3))
wide$two[wide$site == 'ear'] <- 'gut'                   # A level without two groups,
wide$tiny <- replace(rep('a', n), n, 'b')                # one of one sample,
wide$lost <- replace(wide$gap, wide$site == 'ear', NA)   # and one without any.
wide$p_value <- wide$site
wide$three[13:14] <- 'z'                                 # A group of one level only.
for (pw in c(FALSE, TRUE)) for (adjust in c('all', 'level')) agree(list(
  site = list(split = 'site'), vector = list(split = wide$site), factor = list(split = factor(wide$site, levels = c('skin', 'x', 'gut', 'ear'))),
  named = list(split = stats::setNames(wide$site, rownames(wide)), data = NULL, groups = wide$two), bare = list(split = wide$site, data = NULL, groups = wide$two, x = unname(X)),
  tiny = list(split = 'tiny'), lost = list(split = 'site', groups = 'lost'), missing = list(split = 'gap'), both = list(split = 'gap', groups = 'hole'),
  gap = list(split = wide$gap, groups = wide$hole, data = NULL, x = unname(X)), number = list(split = 'dose', groups = 'three'), flag = list(split = 'used', groups = 'three'),
  date = list(split = 'when', groups = 'three'), taken = list(split = 'p_value'), other = list(split = 'Body Site', groups = 'three'),
  groups = list(split = 'site', groups = 'three'), fac = list(split = 'site', groups = 'fac'), ord = list(split = 'ord', groups = 'fac'), level = list(split = 'level', groups = 'three'),
  same = list(split = 'same'), values = list(split = 'site', x = xs$missing), frame = list(split = 'site', x = xs$frame), short = list(split = rep(1:2, each = 4), x = v[1:8], groups = rep(1:2, 4), data = NULL),
  one = list(split = 'site', x = v), alpha = list(split = rep(1:4, each = 26), x = rare, groups = g104, data = NULL) ),
  x = X, groups = 'two', data = wide, pairwise = pw, split_adjust = adjust, info = paste(pw, adjust))
agree(list(
  itself = list(split = 'two'), each = list(split = rownames(meta)), many = list(split = c('two', 'block')), nothing = list(split = 'nothing'), na = list(split = NA),
  all_na = list(split = rep(NA, n)), list = list(split = as.list(meta$two)), short = list(split = 1:3), formula = list(split = ~ block), frame = list(split = meta['block']),
  number = list(split = 1), x = list(split = 'block', x = as.list(v)), no_groups = list(split = 'block', groups = NULL), bad_groups = list(split = 'block', groups = 'nothing'),
  bad_data = list(split = 'block', data = as.list(meta)), less = list(split = 'block', data = meta[-1L, ]), adjust = list(split = 'block', split_adjust = 'none'),
  fails = list(split = 'block', groups = 'same'), mixed = list(split = 'block', groups = replace(meta$same, 1L, 'other')) ), x = X, groups = 'two', data = meta)
agree(list(
  strata = list(split = 'block', strata = 'block'), contrast = list(split = 'site', groups = 'three', contrast = c('b', 'z')), three = list(split = 'site', groups = 'three'),
  subjects = list(split = 'site', subjects = 'subject'), lone = list(split = 'block', subjects = 'subject', data = lone), apart = list(split = 'block', subjects = 'subject', data = apart),
  twice = list(split = 'block', subjects = 'subject', data = twice), welch = list(split = 'tiny', groups = replace(wide$two, 2:12, 'skin')),
  number = list(split = 'block', subjects = 3) ), x = X, groups = 'two', data = wide, of = two)

# One level's result, and what the result's own functions make of it.
r <- native_call('alpha_kruskal', x = X, groups = 'three', data = wide, split = 'site', pairwise = TRUE)
expect_identical(split_level(r, 'gut'), split_level(alpha_kruskal(X, 'three', wide, split = 'site', pairwise = TRUE), 'gut'))
expect_identical(as.data.frame(r, part = 'pairwise'), as.data.frame(alpha_kruskal(X, 'three', wide, split = 'site', pairwise = TRUE), part = 'pairwise'))
expect_true(native_agrees('shannon', list(counts = r)))   # Refused: it has several levels.


# What only R can do =========================================================

late <- meta; late$when <- as.POSIXct('2024-02-28', tz = 'UTC') + rep(c(86400, 0), n / 2)
e    <- call_outcome(native_call('alpha_ttest', x = X, groups = 'when', data = late))
expect_identical(e[c('error', 'arg')], list(error = c('mieco_not_native', 'mieco_error', 'error', 'condition'), arg = 'groups'))
expect_true(grepl('values of the class "POSIXct"', e$message, fixed = TRUE))
expect_inherits(alpha_ttest(X, 'when', late), 'mieco')


# Any number of threads.
for (fn in fns) expect_identical(
  native_call(fn, x = X, groups = 'three', data = meta, pairwise = TRUE, cpus = 1L),
  native_call(fn, x = X, groups = 'three', data = meta, pairwise = TRUE, cpus = 2L), info = fn )
