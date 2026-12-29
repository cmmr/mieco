# composition_power(), as the C core runs it by name, against the R function
# (plans/core_remaining.md).
source('../native_forms.r', local = TRUE)
expect_true('composition_power' %in% native_functions())
agree <- function (cases, info = NULL) {
  if (is.null(names(cases))) names(cases) <- seq_along(cases)
  expect_identical(native_differ(cases), character(0), info = info)
}
n <- 12L; D <- 5L
X    <- matrix((1:(D * n) * 7919L) %% 31L, n, D, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('t', 1:D)))
meta <- data.frame(row.names = rownames(X), g = rep(c('b', 'a'), n / 2), three = rep(c('z', 'x', 'y'), each = n / 3), num = rep(1:2, n / 2), flag = rep(c(TRUE, FALSE), each = n / 2), gap = replace(rep(c('b', 'a'), n / 2), 3L, NA), one = 'q', alone = c('z', rep('y', n - 1L)),
                   lone = c('z', 'x', rep('y', n - 2L)), six = rep(letters[1:6], 2), day = as.Date('2024-01-01') + rep(0:1, n / 2), stringsAsFactors = FALSE)
meta$fac <- factor(meta$g, levels = c('b', 'none', 'a'))
meta$naf <- addNA(factor(meta$gap))
cp <- function (...) { a <- list(...); c(list('composition_power'), a, if (!'n_draws' %in% names(a)) list(n_draws = 20), if (!'sizes' %in% names(a)) list(sizes = c(2, 5))) }
tables <- native_tables(X)
for (g in c('g', 'three')) {
  agree(lapply(c(tables, native_objects(X, meta)), function (x) cp(counts = x, groups = g, data = meta)), info = g)
  agree(lapply(c(tables, native_objects(X, meta)), function (x) cp(counts = x, groups = g, data = meta, sizes = 'auto', df = 'test')), info = g)
}
agree(lapply(native_objects(X, meta), function (x) cp(counts = x, groups = 'g')))
agree(lapply(native_turned(tables), function (x) cp(counts = x, groups = 'g', data = meta, margin = 2L)))
groups <- c(as.list(stats::setNames(nm = names(meta))), list(values = meta$g, named = stats::setNames(meta$three, rev(rownames(X))), factor = meta$fac, short = meta$g[1:3], none = 'zz', null = NULL, na = NA, all_na = rep(NA, n), numbers = 1:12, list = list(1), matrix = matrix(meta$g)))
agree(lapply(groups, function (g) cp(counts = X, groups = g, data = meta)))
agree(lapply(groups, function (g) cp(counts = unname(X), groups = g, sizes = 'auto', seed = 3)))
agree(lapply(list(meta = meta, few = meta[1:4, ], turned = meta[n:1, ], null = NULL, text = 'a', list = as.list(meta), bare = `rownames<-`(meta, NULL), matrix = as.matrix(meta[1:2]), vector = meta$g), function (d) cp(counts = X, groups = 'g', data = d)))
for (a in c('n_draws', 'alpha', 'conf_level', 'df', 'margin', 'seed', 'cpus', 'pi', 'theta')) agree(native_cases('composition_power', c(list(counts = X, groups = meta$g), if (a != 'n_draws') list(n_draws = 5)), a), info = a)

P  <- rbind(a = c(x = 5, y = 3, z = 2), b = c(4, 4, 2)) / 10
pis <- list(named = P, bare = unname(P), counts = P * 70, ints = `storage.mode<-`(P * 10, 'integer'), frame = as.data.frame(P), bare_frame = data.frame(x = c(1, 2), y = c(3, 4)), mixed = data.frame(x = c('a', 'b'), y = 1:2), one_row = P[1L, , drop = FALSE], one_col = P[, 1L, drop = FALSE], negative = -P, na = replace(P, 2L, NA), zeros = P * 0, zero_row = P * c(1, 0), hole = replace(P, 1:2, 0), wide = rbind(P, c = c(1, 1, 1), d = c(0, 0, 1)),
            vector = P[1L, ], text = matrix('a', 2, 2), list = list(1, 2), null = NULL, twice = `rownames<-`(P, c('a', 'a')), rows = `colnames<-`(P, NULL), cols = `rownames<-`(P, NULL), flags = P > 0.3, one = 1, na_names = `rownames<-`(P, c('a', NA)))
agree(lapply(pis, function (p) cp(pi = p, theta = 0.02, depths = 500)))
agree(lapply(pis, function (p) cp(pi = p, theta = c(0.01, 0.1), depths = list(100, c(50, 60)), df = 'test')))
thetas <- list(zero = 0, each = c(0, 0.2), named = c(q = 0.1), three = c(0.1, 0.1, 0.1), one = 1, half = 0.5, minus = -0.1, na = NA_real_, inf = Inf, text = 'a', null = NULL, matrix = matrix(0.1), int = 0L, some = c(0.1, 1))
agree(lapply(thetas, function (t) cp(pi = P, theta = t, depths = c(100, 200, 300))))
depths <- list(one = 50, some = c(20, 30, 1000), int = 1:3, zero = 0, half = 10.5, minus = -1, text = 'a', none = numeric(0), na = c(5, NA), inf = Inf, big = 2^54, list = list(10, 20), short_list = list(10), long_list = list(1, 2, 3), bad_list = list(10, 'a'), empty_list = list(10, numeric(0)), named = list(a = 5, b = 6:9), frame = data.frame(a = 1:3, b = 4:6), null = NULL, flag = TRUE, lists = list(10, list(5)))
agree(lapply(depths, function (d) cp(pi = P, theta = 0.05, depths = d)))
agree(lapply(depths, function (d) cp(counts = X, groups = 'g', data = meta, depths = d)))
sizes <- list(auto = 'auto', null = NULL, one = 4, some = c(1, 2, 3), again = c(3, 3), zero = 0, half = 2.5, big = 1e6 + 1, na = NA, text = 'a', none = numeric(0), matrix = rbind(c(2, 3), c(4, 5)), named = rbind(c(b = 2, a = 9)), other = rbind(c(b = 2, z = 9)), wide = matrix(2, 1, 3), int = matrix(2:5, 2), names = c(a = 3, b = 4), frame = data.frame(a = 1:2, b = 3:4), many = 2:30, dims = matrix(3, 1, 2, dimnames = list('r', NULL)))
agree(lapply(sizes, function (s) cp(pi = P, theta = 0.05, depths = 100, sizes = s)))
agree(lapply(sizes, function (s) cp(counts = X, groups = 'g', data = meta, sizes = s)))
few <- X; few[, 3:5] <- 0L
flat <- matrix(rep(c(10L, 20L, 30L), each = 8), 8, 3)
agree(list(none = list('composition_power'), counts = list('composition_power', counts = X), pi = list('composition_power', pi = P), theta = list('composition_power', pi = P, theta = 0.1), sizes = list('composition_power', pi = P, theta = 0.1, depths = 5), default = list('composition_power', counts = X, groups = meta$g, n_draws = 10),
           two_taxa = cp(counts = few, groups = 'g', data = meta), two_three = cp(counts = few, groups = 'three', data = meta), one_taxon = cp(counts = replace(few, 13:24, 0L), groups = 'g', data = meta), same = cp(counts = flat, groups = rep(c('u', 'v'), 4)), parts = cp(counts = X / 3, groups = 'g', data = meta), quarters = cp(counts = X / 4, groups = 'g', data = meta, depths = 100),
           six = cp(counts = X, groups = 'six', data = meta), many = cp(counts = X, groups = 'g', data = meta, n_draws = 300, cpus = 2L), both = cp(counts = X, groups = 'g', data = meta, theta = 1), alpha = cp(alpha = 2, df = 'x'), order = cp(counts = X, groups = 'zz', data = meta, depths = -1)))
