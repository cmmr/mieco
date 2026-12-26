# The tests of distances as the C core runs them by name (native_call(),
# R/native_call.r) against the R functions: the same object, its attributes in the
# same order, with the same permutations by `seed`, the same errors, warnings and
# messages (plans/core_call.md, "Parity is the test"). native_differ() is in
# helper.r. Its validation twin has random calls.

groups_of <- c('permanova', 'anosim', 'mrpp', 'permdisp')
mantels   <- c('mantel', 'mantel_partial', 'mantel_correlogram')
fns       <- c(groups_of, mantels, 'mantel_regression', 'bioenv', 'distance_decay', 'mirkat', 'dist_test')
expect_true(all(fns %in% native_functions()))

# The cases `args` (lists of arguments, by name), for each function of `of`,
# with those that it has.
differ <- function (args, of = groups_of, ...) {
  more  <- list(...)
  cases <- list()
  for (fn in of) for (nm in names(args)) {
    a    <- args[[nm]]
    a    <- c(a, more[setdiff(names(more), names(a))])
    has  <- names(formals(fn))
    if (fn %in% mantels && !is.null(a$groups) && is.null(a$y)) names(a)[names(a) == 'groups'] <- 'y'
    if (fn == 'distance_decay' && is.null(a$space)) a$space <- c('lat', 'lon')
    if (fn == 'mantel_partial' && !'given' %in% names(a)) a$given <- 'lat'
    if (fn == 'distance_decay' && is.null(a$n_draws)) a$n_draws <- 20
    cases[[paste(fn, nm)]] <- c(list(fn), if ('...' %in% has) a else a[names(a) %in% has])
  }
  native_differ(cases)
}
agree <- function (args, of = groups_of, ..., info = NULL) expect_identical(differ(args, of, ...), character(0), info = info)
utf8  <- isTRUE(l10n_info()[['UTF-8']])


# Fixed numbers, not R's generator: 24 samples.
n    <- 24L
ids  <- sprintf('S%02d', seq_len(n))
x    <- matrix((seq_len(n * 6L) * 7919L) %% 13L, n, dimnames = list(ids, NULL))
d    <- bray(x)
e    <- stats::dist(x %% 5)
D    <- as.matrix(d)
E    <- as.matrix(e)
turn <- c(5:n, 4:1)
meta <- data.frame(
  row.names = ids,
  two    = rep(c('skin', 'gut'), n / 2),
  three  = rep(c('b', 'a', 'c'), n / 3),
  ph     = ((1:n * 31L) %% 17L) / 3,
  dose   = rep(c(10, 2.5), n / 2),
  lat    = ((1:n * 911L) %% 101L) / 7,
  lon    = sqrt(1:n),
  day    = rep(c(3L, 1L), each = n / 2),
  used   = rep(c(TRUE, FALSE), n / 2),
  when   = as.Date('2024-02-28') + rep(c(2, 0), n / 2),
  block  = rep(c('p', 'q', 'r'), each = n / 3),
  plot   = rep(1:8, each = 3),
  whole  = rep(rep(c('A', 'B'), each = 3), 4),
  uneven = rep(c(1:4, 5, 6), c(4, 4, 4, 4, 5, 3)),
  apart  = rep(1:4, c(3, 5, 7, 9)),
  gap    = replace(rep(c('x', 'y'), n / 2), c(2, 5), NA),
  hole   = replace(((1:n * 5L) %% 7L) / 2, 7, NA),
  lone   = c('alone', rep(c('x', 'y'), length.out = n - 1L)),
  same   = 'all',
  id     = ids,
  `Body Site` = rep(if (utf8) c('\u00e9t\u00e9', '\u4e2d') else c('u', 'v'), n / 2),
  Between = rep(c('Between', 'b'), n / 2),
  stringsAsFactors = FALSE, check.names = FALSE )
meta$fac   <- factor(meta$three, levels = c('c', 'none', 'b', 'a'))
meta$ord   <- factor(meta$two, levels = c('skin', 'gut'), ordered = TRUE)
meta$level <- addNA(factor(meta$gap))
B <- 19L


# The distances ==============================================================

low <- D; low[2, 1] <- low[1, 2] <- -1e-15
dms <- list(
  dist = d, matrix = D, plain = stats::as.dist(D), frame = as.data.frame(D), turned = D[turn, turn], unnamed = unname(D), unnamed_dist = stats::as.dist(unname(D)),
  ints = stats::as.dist(round(E)), int_matrix = structure(as.integer(round(E)), dim = dim(E), dimnames = dimnames(E)), rows = `colnames<-`(D, NULL),
  cols = `rownames<-`(D, NULL), clust = bray(x, clust = 'average'), clust_unnamed = bray(unname(x), clust = 'average'), below = low, flat = d * 0 + 0.3,
  zero = d * 0, sums = d + 0, titled = euclidean(x), labels = structure(d, Labels = NULL),
  na = replace(D, 2, NA), inf = replace(d, 3, Inf), minus = D - 0.5, large = d * 1e160, square = D[, -1], skew = replace(D, 2, 5), text = matrix('a', 3, 3), flags = D > 0.5,
  two = D[1:2, 1:2], one = D[1, 1, drop = FALSE], number = 5, none = NULL, list = list(1), formula = ~ two, word = 'dm',
  bad = structure(1:4, Size = 3L, class = 'dist'), text_dist = structure(rep('a', 3), Size = 3L, class = 'dist') )
if (requireNamespace('Matrix', quietly = TRUE)) dms$sparse <- as(D, 'CsparseMatrix')
all_of <- c(groups_of, mantels, 'distance_decay', 'mirkat')
agree(lapply(dms, function (v) list(dm = v)), all_of, groups = 'ph', data = meta, permutations = B, similarity = FALSE)
agree(lapply(dms, function (v) list(dm = v)), groups_of, groups = 'two', data = meta, permutations = B, pairwise = TRUE)
agree(lapply(dms, function (v) list(dm = v)), c('mantel_regression', 'bioenv'), formula = ~ ph + lat, data = meta, permutations = B)
agree(lapply(dms, function (v) list(dm = v)), c(mantels, 'mirkat', 'permanova'), groups = meta$ph, permutations = B)
agree(lapply(dms, function (v) list(dm = v)), c('anosim', 'mirkat', 'mantel_correlogram'), groups = 'ph', data = meta, permutations = B, split = 'block')


# The groups and the metadata ================================================

cols <- names(meta)
for (pw in c(FALSE, TRUE)) {
  agree(lapply(stats::setNames(nm = cols), function (g) list(groups = g)), dm = d, data = meta, permutations = B, pairwise = pw, info = pw)
  agree(lapply(stats::setNames(nm = cols), function (g) list(groups = meta[[g]])), dm = d, permutations = B, pairwise = pw, strata = 'block', data = meta, info = pw)
}
agree(lapply(stats::setNames(nm = cols), function (g) list(groups = g)), c(mantels, 'mirkat'), dm = d, data = meta, permutations = B)
agree(lapply(stats::setNames(nm = cols), function (g) list(groups = g)), 'distance_decay', dm = d, data = meta, permutations = B)
agree(lapply(stats::setNames(nm = cols), function (g) list(space = g)), 'distance_decay', dm = d, data = meta, permutations = B)

named <- stats::setNames(meta$three, ids)
vals  <- list(
  turned = rev(named), others = c(named, extra = 'a'), few = named[-1L], unnamed = unname(named), short = meta$two[-1L], one = 'a', na = NA, na_text = NA_character_,
  all_na = rep(NA, n), nan = replace(meta$dose, 2L, NaN), inf = replace(meta$dose, 2L, Inf), same = rep('a', n), each = letters[seq_len(n)], empty = character(0), null = NULL,
  list = as.list(meta$two), matrix = matrix(meta$two), frame = meta['two'], formula = ~ two, own_na = factor(rep(c('NA', NA), n / 2), exclude = NULL),
  numbers = stats::setNames(meta$ph, rev(ids)), dist = e, far = c(-1e308, 1e308, rep(0, n - 2)) )
agree(lapply(vals, function (g) list(groups = g)), c(groups_of, mantels, 'mirkat'), dm = d, permutations = B)
agree(lapply(vals, function (g) list(groups = g)), c(groups_of, mantels, 'mirkat'), dm = d, permutations = B, data = meta)
agree(lapply(vals, function (g) list(strata = g, groups = 'ph')), c(groups_of, mantels, 'mirkat', 'mantel_regression'), dm = d, permutations = B, data = meta)
agree(lapply(vals, function (g) list(strata = g, groups = meta$ph)), c(groups_of, 'mantel'), dm = unname(D), permutations = B)

datas <- list(
  turned = meta[n:1, ], more = rbind(meta, extra = meta[1L, ]), less = meta[-(3:4), ], no_names = `rownames<-`(meta, NULL), short = `rownames<-`(meta, NULL)[-1L, ],
  numbers = `rownames<-`(meta, n:1), sample = `rownames<-`(cbind(.sample = rev(ids), meta[n:1, ]), NULL), matrix = as.matrix(meta[c('two', 'gap')]),
  num_matrix = as.matrix(meta[c('ph', 'lat')]), vector = stats::setNames(meta$two, ids), factor = factor(meta$two), list = as.list(meta), null = NULL, empty = meta[0L, ], no_col = meta[, 0L] )
agree(lapply(datas, function (v) list(data = v)), c(groups_of, mantels, 'mirkat', 'distance_decay'), dm = d, groups = 'two', permutations = B)
agree(lapply(datas, function (v) list(data = v)), c(groups_of, mantels, 'mirkat', 'distance_decay'), dm = d, groups = meta$ph, permutations = B)
agree(lapply(datas, function (v) list(data = v)), c('permanova', 'mantel_regression', 'bioenv'), dm = d, formula = ~ ph + lat, permutations = B)
agree(lapply(datas, function (v) list(data = v)), c('bioenv', 'mantel', 'mantel_regression'), dm = unname(D), groups = 'ph', permutations = B)


# permanova()'s forms ========================================================

forms <- list(
  one = ~ three, three = ~ three + ph + dose, times = ~ three * ph, dot = ~ ., given = ~ three + Condition(block), only = ~ Condition(two), aliased = ~ two + used, none = ~ 1,
  gap = ~ gap + ph, logs = ~ log(lat) + I(ph^2), site = ~ `Body Site`, bare = '~ three', text = 'three', words = 'Body Site', wrong = '~ three +', missing = ~ nothing,
  outside = ~ foo(ph), number = 5, null = NULL, vector = meta$three, lhs = d ~ three, condition = ~ ph + Condition(two + dose), names = ~ id, same = ~ same, list = list(1) )
for (by in c('overall', 'terms', 'margin', 'onedf'))
  agree(lapply(forms, function (f) list(formula = f)), 'permanova', dm = d, data = meta[setdiff(cols, 'id')], by = by, permutations = B, info = by)
agree(lapply(forms, function (f) list(formula = f)), 'permanova', dm = d, data = meta, permutations = B, pairwise = TRUE)
agree(lapply(forms, function (f) list(formula = f)), c('permanova', 'mirkat'), dm = d, data = meta, groups = 'dose', permutations = B)
agree(lapply(forms, function (f) list(formula = f)), 'permanova', dm = d, data = meta, permutations = B, split = 'used')
agree(lapply(forms, function (f) list(formula = f)), 'permanova', dm = d, permutations = B)
agree(lapply(forms, function (f) list(formula = f)), 'mantel_regression', dm = d, data = meta, permutations = B)
agree(lapply(forms, function (f) list(formula = f)), 'bioenv', dm = d, data = meta)
no_dist <- 1
agree(list(
  lhs = list(dm = d ~ three, data = meta), second = list(dm = d ~ three, groups = meta), both = list(dm = d ~ three, formula = ~ ph, data = meta), matrix = list(dm = D ~ ph, data = meta),
  no_data = list(dm = d ~ three), nothing = list(dm = no_such_thing ~ three, data = meta), split = list(dm = d ~ three, data = meta, split = 'block'), number = list(dm = no_dist ~ three, data = meta),
  data = list(dm = d, data = ~ three), groups = list(dm = d, groups = ~ three, data = meta), column = list(dm = d, formula = 'two', data = meta), values = list(dm = d, formula = meta$two),
  twice = list(dm = d, formula = 'two', groups = 'three', data = meta) ), 'permanova', permutations = B)
agree(list(
  plots = list(groups = 'whole', plots = 'plot'), vector = list(groups = meta$whole, plots = meta$plot), uneven = list(groups = 'whole', plots = 'uneven'), apart = list(groups = 'same', plots = 'apart'),
  pairs = list(groups = 'whole', plots = 'plot', pairwise = TRUE), inside = list(groups = 'three', plots = 'plot'), of_vector = list(groups = meta$three, plots = 'plot'),
  formula = list(formula = ~ whole + three, plots = 'plot'), given = list(formula = ~ whole + Condition(three), plots = 'plot'), cross = list(formula = ~ three:ph + whole, plots = 'plot'),
  both = list(groups = 'whole', plots = 'plot', strata = 'block'), one = list(groups = 'whole', plots = 'same'), each = list(groups = 'whole', plots = 'id'), gap = list(groups = 'whole', plots = 'gap'),
  none = list(groups = 'whole', plots = 'plot', permutations = 0), column = list(groups = 'whole', plots = 'nothing'), split = list(groups = 'whole', plots = 'plot', split = 'day'),
  factor = list(groups = 'whole', plots = factor(meta$plot)), many = list(formula = ~ id, plots = 'plot') ), 'permanova', dm = d, data = meta, permutations = B)


# What dm is compared with ===================================================

ys <- list(
  dist = e, matrix = E, turned = E[turn, turn], frame = as.data.frame(E), unnamed = unname(E), others = `dimnames<-`(E, list(rev(LETTERS[1:n]), rev(LETTERS[1:n]))), few = E[1:9, 1:9],
  twice = `dimnames<-`(E, list(rep('a', n), rep('a', n))), column = 'ph', text = 'two', none = 'nothing', na = NA_character_, vector = meta$ph, ints = 1:n, dates = meta$when, flags = meta$used,
  columns = c('lat', 'lon'), columns2 = c('lat', 'two'), columns3 = c('lat', 'x'), table = meta[c('lat', 'lon')], turned_table = meta[turn, c('lat', 'lon')], mixed = meta[c('lat', 'two')],
  coords = as.matrix(meta[c('lat', 'lon')]), short = as.matrix(meta[1:5, c('lat', 'lon')]), own = euclidean(x), itself = d, flat = e * 0 + 1, hole = meta$hole, holes = meta[c('hole', 'lat')],
  null = NULL, list = list(1, 2), zeros = E * 0 )
agree(lapply(ys, function (y) list(y = y)), mantels, dm = d, data = meta, permutations = B)
agree(lapply(ys, function (y) list(y = y)), mantels, dm = d, permutations = B, given = e)
agree(lapply(ys, function (y) list(given = y)), c('mantel_partial', 'bioenv'), dm = d, y = 'ph', data = meta[c('ph', 'lat', 'lon', 'two', 'dose')], permutations = B)
agree(lapply(ys, function (y) list(space = y)), 'distance_decay', dm = d, data = meta, groups = 'two', permutations = B)
agree(lapply(ys, function (y) list(space = y)), 'distance_decay', dm = d, permutations = B)
agree(lapply(ys, function (y) list(term = y)), 'mantel_regression', dm = d, data = meta, permutations = B, formula = ~ dose)
agree(lapply(ys, function (y) list(term = y)), 'mantel_regression', dm = d, permutations = B)
for (m in c('pearson', 'spearman', 'kendall'))
  agree(lapply(ys[c('dist', 'turned', 'column', 'columns', 'table')], function (y) list(y = y, given = 'dose')), c(mantels, 'bioenv'), dm = d, data = meta, permutations = B, method = m, strata = 'block')

# Terms in `...`, with and without names.
expect_true(identical(native_call('mantel_regression', dm = d, e, 'ph', data = meta, permutations = 9), mantel_regression(d, e, 'ph', data = meta, permutations = 9), attrib.as.set = FALSE))
expect_identical(native_call('mantel_regression', dm = d, meta$ph * 2, permutations = 9)$coefficients$term, c('(Intercept)', 'meta$ph * 2'))
agree(list(
  two = list(a = e, b = 'ph'), backward = list(a = e, b = 'ph', c = 'lat', backward = TRUE, alpha = 0.1), all = list(a = 'dose', backward = TRUE, alpha = 0), kept = list(a = e, backward = TRUE, alpha = 1),
  ranks = list(a = e, b = 'ph', method = 'spearman', backward = TRUE), same = list(a = e, b = e), many = list(a = e, b = 'two', c = 'fac', formula = ~ ph + level), names = list(dose = e, formula = ~ dose),
  formula = list(a = ~ ph), data = list(a = e, data = ~ ph), no_perm = list(a = e, backward = TRUE, permutations = 0), none = list(), given = list(euc = euclidean(x), jac = jaccard(x)),
  large = list(a = as.list(1:3), b = e) ), 'mantel_regression', dm = d, data = meta, permutations = B)
agree(list(few = list(formula = ~ ph + lat + lon)), 'mantel_regression', dm = D[1:3, 1:3], data = meta[1:3, ], permutations = 3)

agree(list(
  many = list(), formula = list(formula = meta), second = list(formula = meta, data = ~ ph + lat), one = list(max_vars = 1), two = list(max_vars = 2.0), half = list(max_vars = 1.5), zero = list(max_vars = 0),
  given = list(given = 'ph'), values = list(given = meta$ph), itself = list(given = d), few = list(data = meta[c('two', 'same')]), numbers = list(data = data.frame(a = 1, b = meta$id)),
  left = list(data = meta[c('ph', 'same', 'two', 'three', 'id')]), out = list(data = cbind(meta[c('ph', 'lat')], c1 = 1, c2 = 2, c3 = 3, c4 = NA_real_, gone = replace(meta$ph, 1:22, NA))),
  gower = list(metric = 'gower'), man = list(metric = 'manhattan'), mah = list(metric = 'mah'), large = list(data = data.frame(a = meta$ph * 1e308, b = meta$lat)) ),
  'bioenv', dm = d, data = meta)


# mirkat() and its kernels ===================================================

lists <- list(two = list(d, e), named = list(a = d, b = E), alike = list(a = d, a = e, 5 * e), turned = list(d, E[turn, turn]), unnamed = list(d, unname(E)), other = list(d, E[1:9, 1:9]),
              names = list(d, `dimnames<-`(E, list(letters[1:n], letters[1:n]))), one = list(own = d), empty = list(), wrong = list(d, 'a'), flat = list(d, d * 0))
for (p in c('davies', 'liu', 'moment', 'permutation')) for (o in c('permutation', 'cauchy'))
  agree(lapply(lists, function (v) list(dm = v)), 'mirkat', groups = 'two', data = meta, p_method = p, omnibus = o, permutations = B, info = paste(p, o))
for (g in c('two', 'ph')) agree(lapply(lists, function (v) list(dm = v)), 'mirkat', groups = g, data = meta, formula = ~ lat + three, permutations = B, info = g)
agree(list(split = list(split = 'block'), separate = list(formula = ~ used), gap = list(formula = ~ gap), many = list(formula = ~ id)), 'mirkat', dm = list(d, e), groups = 'two', data = meta, permutations = B)


# The other arguments, and what is refused ===================================

bad <- list(
  null = NULL, na = NA, na_real = NA_real_, na_text = NA_character_, two = c(1, 2), none = integer(0), text = 'a', flag = TRUE, not = FALSE, flags = c(TRUE, FALSE), half = 0.5, zero = 0, one = 1,
  whole = 2L, minus = -1, inf = Inf, large = 1e10, list = list(1), factor = factor('holm'), holm = 'holm', start = 'bonf', several = 'ho', empty = '', upper = 'BH', sidak = 'sid', within = 'Within',
  named = c(a = TRUE), formula = y ~ x, matrix = matrix(TRUE), block = 'block', gap = 'gap', all = 'all', level = 'level', pearson = 'pearson', spear = 'spear', median = 'med', greater = 'greater',
  less = 'less', sign = 'sign', terms = 'terms', overall = 'over', glm = 'glm', power = 'power', liu = 'liu', cauchy = 'cauchy', weights = 'n - 1', perms = t(vapply(1:3, function (k) c(k:n, seq_len(k - 1L)), 1L[seq_len(n)])),
  wrong_perms = matrix(1, 2, n), few_perms = matrix(1:3, 1) )
# (match.arg()'s own words, which R's versions write in different quotes.)
OPTIONS <- c('by', 'type', 'alternative', 'method', 'metric')
for (fn in setdiff(fns, 'dist_test')) {
  base <- switch(fn, permanova = , anosim = , mrpp = , permdisp = , mirkat = list(groups = 'two'), mantel_partial = list(y = 'ph', given = 'lat'), distance_decay = list(space = c('lat', 'lon'), n_draws = 5),
                 mantel_regression = list(formula = ~ ph + lat), bioenv = list(data = meta[c('ph', 'lat')]), list(y = 'ph'))
  base <- c(list(fn, dm = d), base, if (fn != 'bioenv') list(data = meta, permutations = 9))
  for (a in setdiff(names(formals(fn)), c('dm', 'groups', 'data', 'split', 'formula', 'y', 'given', 'space', '...', 'max_vars'))) {
    ok <- names(bad)
    if (a %in% OPTIONS) {
      said <- vapply(bad, function (v) call_outcome(do.call(fn, c(utils::modifyList(base[-1L], list()), stats::setNames(list(v), a)), quote = TRUE))[['message']] %||% '', '')
      ok   <- ok[!grepl('should be one of', said)]
    }
    for (more in list(list(), list(pairwise = TRUE), list(split = 'block'))) {
      if (length(more) && (names(more) == a || !names(more) %in% names(formals(fn)))) next
      # (With another argument, a third of the values.)
      cases <- lapply(bad[if (length(more)) ok[seq(1L, length(ok), 3L)] else ok], function (v) c(base[names(base) != a], stats::setNames(list(v), a), more))
      expect_identical(native_differ(cases), character(0), info = paste(fn, a, names(more)))
    }
  }
}
e1 <- call_outcome(native_call('permanova', dm = d, groups = 'two', data = meta, by = 'x'))
expect_identical(e1[2:3], list(message = "`by` must be one of 'overall', 'terms', 'margin', 'onedf'.", arg = 'by'))
expect_error(permanova(d, groups = 'two', data = meta, by = 'x'), 'should be one of')

for (m in stats::p.adjust.methods) agree(list(pairs = list(pairwise = TRUE), split = list(split = 'day', pairwise = TRUE), level = list(split = 'day', pairwise = TRUE, split_adjust = 'level')),
                                         groups_of, dm = d, groups = 'three', data = meta, permutations = B, p_adjust = m, info = m)
agree(list(
  few = list(permutations = 9), many = list(permutations = 199), level = list(split_adjust = 'level'), all = list(split_adjust = 'all'), progressive = list(progressive = FALSE, split_adjust = 'all'),
  sidak = list(progressive = FALSE, p_adjust = 'sidak'), vector = list(split = meta$day), gap = list(split = 'gap'), hole = list(groups = 'hole'), one = list(split = 'same'), each = list(split = 'id'),
  strata = list(strata = 'two'), twice = list(strata = 'block'), perms = list(permutations = bad$perms), lone = list(split = 'lone'), pairs = list(pairwise = TRUE), none = list(permutations = 0) ),
  setdiff(fns, c('mantel_regression', 'bioenv', 'dist_test')), dm = d, groups = 'ph', data = meta, split = 'block', permutations = 19)
agree(list(same = list(groups = ifelse(meta$block == 'p', 'a', meta$three)), lone = list(groups = 'lone'), id = list(groups = 'id'), pairs = list(pairwise = TRUE)), groups_of,
      dm = d, groups = 'three', data = meta, split = 'block', permutations = 19)
agree(list(median = list(type = 'median'), bias = list(bias_adjust = TRUE), both = list(type = 'median', bias_adjust = TRUE)), 'permdisp', dm = d, groups = 'lone', data = meta, pairwise = TRUE, permutations = B)
agree(list(median = list(type = 'median'), far = list(dm = d^2, type = 'median'), far_mean = list(dm = d^3)), 'permdisp', dm = d, groups = 'three', data = meta, pairwise = TRUE, permutations = B)
agree(list(n = list(weights = 1), n1 = list(weights = 'n-1'), nn = list(weights = 'n(n-1)/2'), each = list(groups = 'id')), 'mrpp', dm = d, groups = 'lone', data = meta, pairwise = TRUE, permutations = B)
agree(list(breaks = list(breaks = c(0, 1, 2, 9)), above = list(breaks = c(1, 2)), down = list(breaks = 3:1), both = list(breaks = 1:3, n_classes = 3), n = list(n_classes = 4), one = list(n_classes = 1)),
      'mantel_correlogram', dm = d, y = 'ph', data = meta, permutations = B, cutoff = FALSE)
for (m in c('linear', 'exponential', 'power')) for (f in c('ols', 'glm'))
  agree(list(one = list(), groups = list(groups = 'three'), lone = list(groups = 'lone'), log = list(log_space = TRUE), d = list(similarity = FALSE), step = list(dm = d * 0 + (E > 2)), flat = list(space = 'same2'),
             zero = list(space = 'dose'), units = list(space = structure(e + 1, units = 'km')), split = list(split = 'block', groups = 'two')),
        'distance_decay', dm = d / 2, space = c('lat', 'lon'), data = cbind(meta, same2 = 1), model = m, fit = f, permutations = B, info = paste(m, f))

# Which error comes first, and arguments that are not there.
agree(list(dm = list(dm = d), wrong = list(dm = 'a', groups = 'nothing', cpus = 0), seed = list(dm = 'a', seed = 0.5)), setdiff(fns, c('mantel_regression', 'dist_test', 'distance_decay')))
# (R 4.5 has a class for these; and of the Mantel tests, R warns too of "restarting interrupted promise evaluation".)
for (fn in setdiff(fns, c('dist_test', 'distance_decay', 'mantel_partial'))) {
  expect_error(suppressWarnings(get(fn)()), 'argument "dm" is missing, with no default', fixed = TRUE, info = fn)
  expect_error(native_call(fn), 'argument "dm" is missing, with no default', fixed = TRUE, info = fn)
}
expect_error(native_call('anosim', dm = d, group = 'two'), '`anosim()` has no argument `group`.', fixed = TRUE)
expect_error(native_call('anosim', dm = d ~ two, data = meta, split = 'block'), class = 'mieco_not_native')
expect_error(native_call('anosim', dm = d, groups = as.POSIXct(meta$when)), class = 'mieco_not_native')


# dist_test() ================================================================

tests <- c('anosim', 'mantel', 'mantel_partial', 'mirkat', 'mrpp', 'permanova', 'permdisp')
for (g in list('two', 'ph', 'three', 'fac', 'gap', meta$two, meta$ph, meta$when, c('two', 'ph'), NULL, 'zz')) agree(
  c(lapply(stats::setNames(nm = tests), function (t) list(test = t)),
    lapply(stats::setNames(nm = paste(tests, 'dose')), function (t) list(test = sub(' .*', '', t), given = 'dose')),
    lapply(stats::setNames(nm = paste(tests, 'both')), function (t) list(test = sub(' .*', '', t), given = c('dose', 'Body Site'), seed = 3)),
    lapply(stats::setNames(nm = paste(tests, 'split')), function (t) list(test = sub(' .*', '', t), split = 'block', seed = 3)),
    lapply(stats::setNames(nm = paste(tests, 'model')), function (t) list(test = sub(' .*', '', t), formula = ~ dose))),
  'dist_test', dm = d, groups = g, data = meta, permutations = B, info = paste('groups', g[1L]))
agree(lapply(list(name = 'Mantel Test', alias = 'betadisper', start = 'permdi', both = 'perm', none = 'zz', number = '1', na = NA_character_, two = c('mrpp', 'anosim'), one = 1, da = 'linda', alpha = 'kruskal',
                  other = 'wilcoxon', null = NULL), function (t) list(test = t)), 'dist_test', dm = d, groups = 'two', data = meta, permutations = B)
agree(list(formula = list(given = ~ dose), text = list(given = '~ dose'), none = list(given = 'x'), tick = list(given = 'a`b'), same = list(given = 'two'), dist = list(given = e), pairs = list(pairwise = TRUE),
           strata = list(strata = 'block'), matrix = list(data = as.matrix(meta), given = 'dose'), no_data = list(data = NULL), clash = list(formula = ~ ph, given = 'dose')),
      'dist_test', dm = d, test = 'permanova', groups = 'two', data = cbind(meta, `a\`b` = 1), permutations = B)
expect_error(native_call('dist_test', dm = d), 'argument "test" is missing, with no default', fixed = TRUE)


# Many terms, and results of results =========================================

own <- native_call('bray', counts = x)
expect_identical(get_mieco(native_call('mantel', dm = own, y = euclidean(x), permutations = 9), 'title'), 'Mantel test (Pearson) of Bray-Curtis Dissimilarity and Euclidean Distance')
expect_identical(get_mieco(native_call('permanova', dm = own ~ ph, data = meta, permutations = 9), 'history')[[1L]]$fn, 'bray')
expect_error(do.call(native_call, c(list('mantel_regression', dm = d), stats::setNames(rep(list(e), 40), paste0('t', 1:40)))), class = 'mieco_not_native')

# Names that a result has rows of its own by, and pairs of groups that would
# have the same name.
alike <- rep(c('a', 'a-b', 'b-c', 'c'), 6L)
between <- list(one = rep(c('Between', 'b'), 12L), both = rep(c('Between', 'b', 'Between groups'), 8L), all = rep(c('Between', 'Between groups', 'Between groups.1'), 8L), other = rep(c('between', 'b'), 12L))
agree(lapply(between, function (g) list(groups = g)), groups_of, dm = d, permutations = 9)
agree(lapply(between, function (g) list(groups = g)), 'anosim', dm = d, permutations = 9, pairwise = TRUE)
agree(lapply(between, function (g) list(groups = g)), 'anosim', dm = d, permutations = 9, split = rep(1:2, 12L))
expect_identical(rownames(anosim(d, between$one, permutations = 9)$ranks), c('Between groups', 'Between', 'b'))
expect_identical(rownames(anosim(d, between$all, permutations = 9)$ranks)[1L], 'Between groups.2')
expect_identical(rownames(anosim(d, between$other, permutations = 9)$ranks), c('Between', 'b', 'between'))
agree(list(pairs = list(pairwise = TRUE), none = list(), split = list(pairwise = TRUE, split = rep(1:2, each = 12L))), groups_of, dm = d, groups = alike, permutations = 9)
for (fn in groups_of)
  expect_error(do.call(fn, list(d, alike, pairwise = TRUE, permutations = 9)), "Two pairs of groups have the same name, \"a-b-c\": 'a' with 'b-c', and 'a-b' with 'c'. Give a group another name.", fixed = TRUE, class = 'mieco_input_error', info = fn)
own_rows <- cbind(meta, Residual = meta$ph, Total = meta$two, Conditional = meta$dose)
agree(unlist(lapply(c(o = 'overall', t = 'terms', m = 'margin', d = 'onedf'), function (by) lapply(list(a = ~ Residual, b = ~ Total, c = ~ two + Residual, d = ~ ph + Total, e = ~ Conditional, f = ~ Conditional + Condition(ph), g = ~ ph * Residual, h = ~ ph + Condition(Residual), i = ~ Residual + Total),
  function (f) list(formula = f, by = by))), recursive = FALSE), 'permanova', dm = d, data = own_rows, permutations = 9)
agree(list(name = list(groups = 'Total'), values = list(groups = own_rows$Total), split = list(groups = 'Total', split = 'three')), 'permanova', dm = d, data = own_rows, permutations = 9)
e <- tryCatch(permanova(d, ~ two + Residual, own_rows, by = 'terms', permutations = 9), error = identity)
expect_identical(e[c('arg', 'columns')], list(arg = 'data', columns = 'Residual'))

# An outcome whose squares overflow, or vanish: its unit makes no difference.
for (p in c('davies', 'liu', 'moment', 'permutation')) for (f in list(NULL, ~ lat)) {
  agree(lapply(c(up = 2^900, down = 2^-900, big = 1e200, small = 1e-200, most = 1e305), function (u) list(groups = meta$ph * u)), 'mirkat', dm = d, data = meta, formula = f, p_method = p, permutations = B, info = p)
  same <- function (u) no_mieco(mirkat(d, meta$ph * u, meta, formula = f, p_method = p, permutations = 19))
  expect_identical(same(2^900), same(1), info = p)
  expect_identical(same(2^-900), same(1), info = p)
  expect_equal(same(1e200), same(1), info = p)
}

# What isn't the same (plans/core_call.md, "Family B4, as built"): base R's own words.
expect_error(mantel(d, 5), 'times')
expect_error(native_call('mantel', dm = d, y = 5), '`y` has 1 samples, but `dm` has 24.', fixed = TRUE)
expect_error(native_call('dist_test', dm = d, test = 'anosim', groups = 'two', data = meta, nothing = 1), '`anosim()` has no argument `nothing`.', fixed = TRUE)
