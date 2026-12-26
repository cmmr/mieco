# Variance partitioning and vif() as the C core runs them by name (native_call(),
# R/native_call.r) against the R functions: the same object, its attributes in the
# same order, the same errors, warnings and messages (plans/core_call.md, "Parity is
# the test"). native_differ() is in helper.r. The validation tier has thousands of
# random calls.

both <- c('varpart', 'varpart_hierarchical')
expect_true(all(c(both, 'vif') %in% native_functions()))

agree <- function (args, ..., of = both, info = NULL) {
  more  <- list(...)
  cases <- list()
  if (is.null(names(args))) names(args) <- seq_along(args)
  # (`...` without names: `more` only adds what the case doesn't have.)
  for (fn in of) for (i in seq_along(args)) {
    a <- c(args[[i]], more[setdiff(names(more), names(args[[i]]))])
    cases[[paste(fn, names(args)[[i]])]] <- c(list(fn), a[is.null(names(a)) | !names(a) %in% setdiff(c('adjusted', 'test_permutations'), names(formals(fn)))])
  }
  expect_identical(native_differ(cases), character(0), info = info)
}
each <- function (name, values) lapply(values, function (v) stats::setNames(list(v), name))

# Fixed numbers, not R's generator.
n    <- 20L
wave <- function (k, m = 97) ((seq_len(n) * k) %% m) / m
X    <- matrix((seq_len(6L * n) * 7919L) %% 41L, n, 6L, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('f', 1:6)))
meta <- data.frame(
  row.names = rownames(X), ph = 6 + wave(31), temp = round(30 * wave(13)), site = rep(c('b', 'a', 'c', 'a'), 5), lon = wave(5), lat = wave(3), wet = rep(c(TRUE, FALSE), 10), fac = factor(rep(c('u', 'v'), 10), levels = c('v', 'w', 'u')),
  gap = replace(wave(7), 3L, NA), hole = replace(rep(c('x', 'y'), 10), 5:6, NA), inf = replace(wave(7), 3L, Inf), same = 1, when = as.Date('2024-01-01') + 1:n, `Body Site` = rep(c('p', 'q'), each = 10), check.names = FALSE, stringsAsFactors = FALSE )
meta$twice <- 3 * meta$ph - 1
D <- stats::dist(sqrt(X))


# The sets ===================================================================

sets <- list(
  two = list(~ ph + temp, ~ site), three = list(env = ~ ph + temp, ~ site, space = ~ lon * lat), four = list(~ ph, ~ site, ~ lon, ~ wet), five = list(~ ph, ~ site, ~ lon, ~ wet, ~ fac), one = list(~ ph + site + lon), single = list(~ ph), none = list(),
  names = list(a = ~ ph, a = ~ temp), x = list(data = ~ ph, b = ~ temp), site = list(`a b` = ~ `Body Site`, ~ ph), lhs = list(ph ~ temp, ~ site), condition = list(~ ph, ~ temp + Condition(site)), missing = list(~ gap, hole = ~ hole), dot = list(~ ph, ~ .),
  nobody = list(~ nobody, ~ ph), inf = list(~ inf, ~ ph), collinear = list(~ ph + lon, ~ twice), constant = list(~ ph, ~ same), log = list(~ log(ph), ~ poly(lon, 2) + 0), rank = list(~ rank(ph), ~ ph),
  frames = list(env = meta[c('ph', 'temp')], meta['site']), frame = list(meta[c('ph', 'site', 'fac')]), frame_gap = list(meta[c('gap', 'temp')], meta['hole']), frame_inf = list(meta['inf'], meta['ph']), empty = list(meta[0L], ~ ph), turned = list(meta[n:1, c('ph', 'site')], ~ temp),
  short = list(meta[-1L, c('ph', 'site')], ~ temp), short_bare = list(`rownames<-`(meta[-1L, 'ph', drop = FALSE], NULL), ~ temp), matrix = list(as.matrix(meta[c('ph', 'lon')]), ~ temp), bare = list(unname(as.matrix(meta[c('ph', 'lon')])), ~ temp),
  one_matrix = list(as.matrix(meta[c('ph', 'lon')])), one_bare = list(b = unname(as.matrix(meta[c('ph', 'lon')]))), flags = list(as.matrix(meta['wet']), ~ temp), text = list(as.matrix(meta['site']), ~ temp), infinite = list(as.matrix(meta['inf']), ~ temp),
  vectors = list(meta$ph, meta$site, meta$fac, wet = meta$wet), named = list(stats::setNames(meta$ph, rev(rownames(meta))), ~ temp), twice = list(stats::setNames(meta$ph, rep('a', n)), ~ temp), dates = list(meta$when, ~ temp), date = list(~ when, ~ temp),
  gaps = list(replace(meta$ph, 2L, NA), ~ temp), alpha = list(even = shannon(X), ~ temp), alphas = list(shannon(X), a = simpson(X), ~ temp), few = list(1:3, ~ temp), column = list('ph', ~ temp), null = list(NULL, ~ temp), list = list(list(1, 2), ~ temp), fun = list(~ ph, mean) )
for (nm in c('X', 'D')) for (adjusted in c(TRUE, FALSE)) agree(lapply(sets, function (s) c(list(x = get(nm)), s)), data = meta, adjusted = adjusted, info = nm)
agree(lapply(sets, function (s) c(list(x = X), s)))
agree(lapply(sets, function (s) c(list(x = X), s)), data = meta, chisquare = TRUE, permutations = 19L)
agree(lapply(sets, function (s) c(list(x = unname(X)), s)), data = `rownames<-`(meta, NULL), norm = 'hellinger')
agree(lapply(sets[-5L], function (s) c(list(x = X), s)), data = meta, test_permutations = 20L, seed = 3, of = 'varpart_hierarchical')

# As the user writes them: the labels of the result.
expect_identical(attr(native_call('varpart', x = X, ~ ph+temp, b = meta["site"], data = meta), 'set_labels'), attr(varpart(X, ~ ph+temp, b = meta["site"], data = meta), 'set_labels'))
expect_true(identical(native_call('varpart', x = X, ~ ph+temp, b = meta["site"], data = meta), varpart(X, ~ ph+temp, b = meta["site"], data = meta), attrib.as.set = FALSE))

given <- list(
  columns = list(env = c('ph', 'temp'), space = c('lon', 'lat')), text = list(env = '~ ph + temp', b = 'site'), formulas = list(a = ~ ph, b = ~ `Body Site`), site = list(a = 'Body Site', b = 'ph'), one = list(all = c('ph', 'site', 'lon')), unnamed = list('ph', 'temp'),
  half = list(a = 'ph', 'temp'), na = list(a = NA_character_, b = 'ph'), blank = list(a = '', b = 'ph'), number = list(a = 1, b = 'ph'), none = list(), empty = list(a = character(0), b = 'ph'), broken = list(a = '~ ph +', b = 'ph'), hint = list(a = '~ Body Site', b = 'ph'),
  lhs = list(a = 'ph ~ temp', b = 'site'), twice = list(a = 'ph', a = 'site'), gap = list(a = 'gap', b = 'hole'), nobody = list(a = 'nobody', b = 'ph'), frame = meta['ph'], vector = 'ph', nothing = list(a = NULL, b = 'ph') )
agree(each('sets', given), x = X, data = meta)
agree(each('sets', given), x = D)
agree(lapply(each('sets', given), function (a) c(list(x = X), a, list(~ ph))), data = meta)


# The community ==============================================================

xs <- list(
  doubles = X + 0, bare = unname(X), others = `rownames<-`(X, paste0('T', 1:n)), fewer = X[3:14, ], two = X[1:2, ], one = X[, 1L, drop = FALSE], frame = as.data.frame(X), constant = X * 0 + 1, zeros = X * 0, empty = replace(X, row(X) %in% 3:9, 0L),
  missing = replace(X, 3L, NA), negative = replace(X, 3L, -1L), text = matrix('a', n, 2L), percent = normalize(X, 'percent'), dist = D, bray = bray(X), clust = bray(X, clust = 'average'), bare_dist = stats::dist(unname(X)), na_dist = replace(D, 2L, NA),
  bad_dist = structure(1:4, Size = 9L, class = 'dist'), flat = D * 0, formula = ~ ph, null = NULL, moxi = moxi_object(X, data = meta), list = as.list(1:3) )
if (requireNamespace('Matrix', quietly = TRUE)) xs$dgC <- Matrix::sparseMatrix(row(X)[X > 0], col(X)[X > 0], x = X[X > 0] + 0, dims = dim(X), dimnames = dimnames(X))
if (requireNamespace('slam', quietly = TRUE))   xs$slam <- slam::as.simple_triplet_matrix(X)
for (more in list(list(), list(norm = 'clr'), list(chisquare = TRUE, permutations = 19), list(norm = 'log', test_permutations = 9L)))
  # (A list with a norm of logs: the core has the words of range(), R's for a list.)
  agree(each('x', xs[setdiff(names(xs), if (identical(more$norm, 'log') || identical(more$norm, 'clr')) 'list')]), sets = list(env = c('ph', 'gap'), space = 'site'), data = meta, norm = more$norm %||% 'none', chisquare = isTRUE(more$chisquare), permutations = more$permutations %||% 1000L, test_permutations = more$test_permutations %||% 0L, info = names(more))
agree(list(turned = list(margin = 2L), norm = list(margin = 2, norm = 'percent')), x = t(X), sets = list(env = c('ph', 'gap'), space = 'site'), data = meta)
datas <- list(turned = meta[n:1, ], less = meta[-(3:4), ], short = `rownames<-`(meta, NULL)[-1L, ], matrix = as.matrix(meta[c('site', 'hole')]), vector = meta$ph, list = as.list(meta), text = 'a', null = NULL)
agree(each('data', datas), x = X, sets = list(a = 'site', b = 'hole'))


# The other arguments, and what is refused ===================================

perms <- t(vapply(1:9, function (k) order((seq_len(n) * (k + 1L)) %% 23L), integer(n)))
bad <- list(
  null = NULL, na = NA, na_real = NA_real_, two = c(1, 2), none = integer(0), text = 'a', flag = TRUE, not = FALSE, half = 0.5, zero = 0, one = 1, whole = 19L, inf = Inf, minus = -1, list = list(1), named = c(a = TRUE), named_one = c(a = 5), formula = y ~ x,
  matrix = perms, doubles = perms + 0, half_matrix = perms + 0.5, narrow = perms[, -1L], wrong = replace(perms, 1L, perms[1L, 2L]), beyond = perms + 5, na_matrix = replace(perms, 4L, NA), no_rows = perms[0L, ], big = 3e9, clr = 'clr', percent = 'per' )
for (a in c('norm', 'pseudocount', 'margin', 'chisquare', 'permutations', 'seed', 'cpus', 'adjusted', 'test_permutations'))
  for (more in list(list(), list(chisquare = TRUE), list(norm = 'log'))) {
    if (a %in% names(more)) next
    # (More permutations than there is time for, or threads than are shown.)
    vals <- bad[setdiff(names(bad), if (a %in% c('permutations', 'test_permutations')) 'big')]
    agree(lapply(each(a, vals), c, more, if (a != 'permutations' && !is.null(more$chisquare)) list(permutations = 9)), x = X, sets = list(a = c('ph', 'site'), b = 'lon'), data = meta,
          of = if (a %in% names(formals(varpart))) both else 'varpart_hierarchical', info = paste(a, names(more)))
  }
agree(list(split = list(~ ph + site), sets = list(~ ph, ~ site)), x = X, data = meta, test_permutations = perms, of = 'varpart_hierarchical')
agree(list(split = list(~ ph + site), sets = list(~ ph, ~ gap)), x = X, data = meta, test_permutations = 30, seed = 9L, of = 'varpart_hierarchical')
for (fn in both) expect_identical(native_call(fn, x = X, ~ ph, ~ site, data = meta, norm = 'clr', cpus = 1L), native_call(fn, x = X, ~ ph, ~ site, data = meta, norm = 'clr', cpus = 2L), info = fn)
# (R 4.5's error for an argument that is missing has a class of its own.)
for (fn in c(both, 'vif')) expect_identical(call_outcome(native_call(fn))$message, call_outcome(do.call(fn, list()))$message, info = fn)


# vif() ======================================================================

ords <- list(
  rda = rda(X, ~ ph + temp + site, meta), cca = cca(X, ~ ph + twice, meta), dbrda = dbrda(D, ~ ph + lon, meta), capscale = capscale(D, ~ ph, meta), none = rda(X), pcoa = pcoa(D), dist = bray(X), matrix = X, null = NULL, text = 'rda',
  prc = tryCatch(principal_response_curves(X, rep(c('a', 'b'), 10), rep(1:5, each = 4)), error = function (e) NULL), titled = structure(rda(X, ~ ph, meta), mine = 1) )
expect_identical(native_differ(lapply(ords, function (o) list('vif', ord = o))), character(0))


# forward_select() ===========================================================

forward <- function (args, ..., info = NULL) {
  more  <- list(...)
  cases <- lapply(stats::setNames(nm = names(args)), function (nm) { a <- args[[nm]]; c(list('forward_select'), a, more[setdiff(names(more), names(a))]) })
  for (i in seq_along(cases)) if (inherits(cases[[i]]$formula, 'formula')) environment(cases[[i]]$formula) <- globalenv()
  expect_identical(native_differ(cases), character(0), info = info)
}
Y  <- X; Y[, 1:3] <- Y[, 1:3] + round(40 * (meta$site == 'a')) + round(20 * meta$lon)   # Two of the variables count.
fs <- list(
  all = NULL, plain = ~ site + lon + ph, text = '~ site + lon', bare = 'site + lon', name = 'Body Site', one = ~ lon, cross = ~ site * lon + ph, only = ~ site:lon, given = ~ lon + Condition(site), given_all = ~ twice + Condition(ph), given_only = ~ Condition(ph), poly = ~ poly(lon, 2) + site, dot = ~ .,
  collinear = ~ ph + twice, same = ~ same, same_too = ~ same + site, gap = ~ gap + site, hole = ~ hole, inf = ~ inf, nobody = ~ nobody, lhs = y ~ site + lon, many = ~ site * lon * ph * temp * wet, order = ~ ph + lon + site, none = ~ 1, wrong = 'site +', hint = 'Body Site + ph', number = 1, na = NA_character_, words = c('site', 'lon'), dates = ~ when )
fs  <- lapply(fs, function (f) list(formula = f))
bray_y <- bray(Y)
forward(fs, x = Y, data = meta, permutations = 49L)
forward(fs, x = bray_y, data = meta, permutations = 49L, alpha = 0.5)
forward(fs, x = Y, data = meta, permutations = 0L, norm = 'hellinger')
forward(fs, x = Y, data = meta, permutations = 29L, norm = 'log', global_test = FALSE, strata = 'wet', alpha = 1)
forward(fs[c('plain', 'all')], x = Y)
xs$list <- NULL
forward(each('x', xs), data = meta, permutations = 19L, alpha = 1)
forward(each('x', xs), data = meta, formula = ~ site + lon + gap, permutations = 19L, norm = 'clr', alpha = 1)
forward(list(turned = list(x = t(Y), margin = 2L), turned_one = list(x = t(Y)), third = list(margin = 3)), x = Y, data = meta, permutations = 19L)
forward(each('data', list(turned = meta[n:1, ], less = meta[-1L, ], bare = `rownames<-`(meta, NULL), matrix = as.matrix(meta[c('ph', 'lon')]), text = as.matrix(meta[c('site', 'fac')]), no_names = unname(as.matrix(meta[c('ph', 'lon')])), vector = meta$ph, factor = meta$fac, list = as.list(meta), null = NULL,
  formula = ~ ph, empty = meta[0L, ], none = meta[, 0L], constant = meta['same'], few = meta[c('lon', 'site')], sample = cbind(.sample = rownames(meta), `rownames<-`(meta[c('lon', 'site')], NULL)))), x = Y, permutations = 19L)
forward(each('strata', list(column = 'site', values = meta$site, gap = 'hole', lost = 'nothing', short = 1:3, date = 'when', factor = meta$fac, matrix = matrix(meta$site), null = NULL)), x = Y, data = meta[c('lon', 'site', 'ph', 'hole', 'when')], permutations = 19L, alpha = 1)
forward(each('permutations', list(matrix = t(sapply(1:9, function (i) (seq_len(n) * c(1, 3, 7, 9, 11, 13, 17, 19, 1)[i]) %% 20 + 1)), wrong = matrix(1L, 3L, n), few = matrix(1:3, 1L), one = 1L)), x = Y, data = meta, formula = ~ site + lon, alpha = 1)
forward(list(both = list(strata = 'wet', permutations = matrix(1:n, 1L)), max = list(max_vars = 1), max_two = list(max_vars = 2L), max_inf = list(max_vars = Inf), strict = list(alpha = 1e-9), saturated = list(x = Y[1:5, ], data = meta[1:5, ]), three = list(x = Y[1:3, ], data = meta[1:3, ])), x = Y, data = meta, formula = ~ site + lon + ph + temp, permutations = 19L, alpha = 1)
odd <- list(null = NULL, na = NA, na_real = NA_real_, two = c(1, 2), none = integer(0), text = 'a', flag = TRUE, not = FALSE, half = 0.5, zero = 0, one = 1, whole = 19L, inf = Inf, minus = -1, list = list(1), named = c(a = TRUE), clr = 'clr', auto = 'auto', big = 3e9, formula = y ~ x)
for (a in c('norm', 'pseudocount', 'margin', 'alpha', 'max_vars', 'global_test', 'permutations', 'seed', 'cpus'))
  forward(each(a, odd), x = Y, data = meta, formula = ~ site + lon, info = a)
