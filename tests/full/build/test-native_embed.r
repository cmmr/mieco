# The embeddings of distances as the C core runs them by name (native_call(),
# R/native_call.r) against the R functions: the same object, its attributes in the same
# order, the same errors, warnings and messages (plans/core_call.md, "Parity is the
# test"). native_differ() is in helper.r.

fns <- c('tsne', 'umap', 'largevis', 'pacmap', 'phate', 'diffusion_map', 'isomap')
expect_true(all(fns %in% native_functions()))

# (Few iterations: the layouts' own tests are elsewhere.)
QUICK <- list(tsne = list(max_iters = 60L), umap = list(n_epochs = 20L), largevis = list(n_epochs = 20L), pacmap = list(n_iters = c(5, 5, 20)))
agree <- function (args, ..., of = fns, quick = TRUE, info = NULL) {
  more  <- list(...)
  cases <- list()
  for (fn in of) for (nm in names(args)) {
    a <- args[[nm]]
    a <- c(a, more[setdiff(names(more), names(a))])
    a <- a[names(a) %in% names(formals(fn))]
    if (quick) a <- c(a, QUICK[[fn]][setdiff(names(QUICK[[fn]]), names(a))])
    cases[[paste(fn, nm)]] <- c(list(fn), a)
  }
  expect_identical(native_differ(cases), character(0), info = info)
}
each <- function (name, values) lapply(values, function (v) stats::setNames(list(v), name))

# Fixed numbers, not R's generator.
n  <- 40L
X  <- matrix((seq_len(4L * n) * 7919L) %% 101L / 7, n, 4L, dimnames = list(sprintf('S%02d', seq_len(n)), NULL)) + rep(c(0, 9, 30), length.out = n)
D  <- stats::dist(X)
at <- function (i) stats::dist(X[i, , drop = FALSE])
square <- as.matrix(D)


# The distances ==============================================================

dms <- list(
  dist = D, matrix = square, bare = stats::dist(unname(X)), bare_matrix = unname(square), bray = bray(round(X)), clustered = bray(round(X), clust = 'average'), clustered_bare = bray(unname(round(X)), clust = 'average'), frame = as.data.frame(square),
  none = structure(numeric(0), Size = 0L, class = 'dist'), one = structure(numeric(0), Size = 1L, Labels = 'a', class = 'dist'), two = at(1:2), three = at(1:3), four = at(1:4), five = at(1:5), six = at(1:6), seven = at(c(1:6, 9L)), nine = at(1:9),
  same = D * 0, twins = stats::dist(X[c(1:20, 1:20), ]), ties = stats::dist(round(X / 20)), line = stats::dist(X[, 1L]), tiny = D * 1e-200, small = D * 2^-70, large = D * 1e60, huge = D * 1e140, over = D * 1e149, beyond = D * 1e200,
  apart = stats::dist(X + rep(c(0, 1e4), each = n / 2)), missing = replace(D, 3L, NA), infinite = replace(D, 3L, Inf), negative = replace(D, 3L, -1), text = 'a', number = 1, null = NULL, formula = ~ a, list = list(1), short = structure(1:3, Size = 9L, class = 'dist'), lopsided = matrix(1:9, 3),
  labels = `attr<-`(D, 'Labels', letters[1:3]) )
agree(each('dm', dms))
agree(each('dm', dms), n_axes = 1L, init = 'random', seed = 3L, kernel = 'umap', t = 2)
agree(each('dm', dms[c('one', 'two', 'three', 'four', 'five', 'six', 'nine', 'ties', 'apart')]), n_axes = 3L, n_neighbors = 3L, perplexity = 2, kernel = 'adaptive')
agree(each('dm', dms[c('two', 'three', 'five', 'dist')]), radius = 12, n_axes = 5L, epsilon = 3, of = c('isomap', 'diffusion_map'))
agree(list(missing = list()))
# As the user calls them.
agree(list(tsne = list()), dm = at(1:20), quick = FALSE)


# The other arguments, and what is refused ===================================

bad <- list(
  null = NULL, na = NA, na_real = NA_real_, na_text = NA_character_, two = c(1, 2), none = integer(0), text = 'a', flag = TRUE, half = 0.5, zero = 0, one = 1, whole = 4L, three = 3, inf = Inf, minus = -1, list = list(1), named = c(a = 5), named_auto = c(a = 'auto'), factor = factor('auto'),
  formula = y ~ x, matrix = matrix(3), big = 3e9, huge = 1e300, auto = 'auto', near = 0.995, date = as.Date('2024-01-01'), phases = c(3, 0, 9), phases_big = c(2e9, 2e9, 1), phases_na = c(1, NA, 3), exact = 'exact', hut = 'barnes_hut', pcoa = 'pcoa', random = 'random', spectral = 'spectral',
  start = X[, 1:2], start_int = round(X[, 1:2]) + 0L, start_wide = X, start_flat = cbind(X[, 1], 1), start_na = replace(X[, 1:2], 3, NA), start_text = matrix('a', n, 2L), start_frame = as.data.frame(X[, 1:2]), start_flags = X[, 1:2] > 5, bgh = 'bgh', gauss = 'gauss', adaptive = 'adaptive', umap = 'umap', u = '' )
for (fn in fns) for (a in setdiff(names(formals(fn)), c('dm', 'data', 'split'))) {
  skip <- if (a %in% c('max_iters', 'n_epochs', 'n_iters')) c('big', 'huge', 'phases_big', if (a == 'n_iters') 'huge') else if (a %in% c('n_axes', 'negative_sample_rate', 't', 'max_iters')) c('big', 'huge')   # (Which would take for ever.)
  agree(each(a, bad[setdiff(names(bad), skip)]), dm = D, of = fn, info = paste(fn, a))
}
agree(list(large = list(n_axes = 3e9), wide = list(n_axes = 1e8)), dm = D)
agree(list(phases = list(n_iters = c(2e9, 2e9, 1)), part = list(n_iters = c(1, -1, 2)), fast = list(learning_rate = 1e300, n_iters = 60), few = list(n_iters = 150)), dm = D, of = 'pacmap')
agree(list(
  exact = list(gradient = 'exact'), hut = list(gradient = 'barnes_hut'), hut_deep = list(gradient = 'barnes_hut', n_axes = 4L), deep = list(n_axes = 4L), start = list(init = X[, 1:2]), theta = list(gradient = 'barnes_hut', theta = 0), long = list(max_iters = 400L), fast = list(learning_rate = 1e200),
  given = list(perplexity = 5, learning_rate = 20), over = list(perplexity = 30), early = list(early_exaggeration = 4)), dm = D, of = 'tsne')
many <- stats::dist(cbind((1:600 * 7919) %% 1009, (1:600 * 104729) %% 997) / 9)
agree(list(auto = list(), axes = list(n_axes = 3L)), dm = many, max_iters = 5L, of = 'tsne')
agree(list(
  auto = list(n_epochs = 'auto'), random = list(init = 'random'), pcoa = list(init = 'pcoa'), deep = list(n_axes = 39L), start = list(init = X[, 1:2], n_epochs = 0), none = list(n_epochs = 0), spread = list(spread = 2, min_dist = 0.5), odd = list(spread = 1e30), all = list(n_neighbors = 99),
  mixed = list(set_op_mix_ratio = 0.3, local_connectivity = 2.5, bandwidth = 2, repulsion_strength = 3, negative_sample_rate = 2), fast = list(learning_rate = 1e30, repulsion_strength = 1e30)), dm = D, of = 'umap')
agree(list(
  auto = list(n_epochs = 'auto'), perp = list(perplexity = 5), near = list(n_neighbors = 9), both = list(perplexity = 5, n_neighbors = 9), less = list(perplexity = 9, n_neighbors = 9), many = list(perplexity = 60), all = list(n_neighbors = 99), much = list(perplexity = 45, n_neighbors = 60),
  one = list(perplexity = 1, n_neighbors = 2), fast = list(learning_rate = 1e30, repulsion_strength = 1e30)), dm = D, of = 'largevis')
agree(list(few = list(n_neighbors = 1), wide = list(n_neighbors = 60), ratios = list(mn_ratio = 3, fp_ratio = 0.1), least = list(mn_ratio = 0), half = list(n_neighbors = 5), start = list(init = X[, 1:2])), dm = D, of = 'pacmap')
agree(list(auto = list(), t = list(t = 3), long = list(t = 1e6), gamma = list(gamma = 0), log = list(gamma = -1), near = list(gamma = 0.995), decay = list(decay = 2), nn = list(n_neighbors = 12, n_axes = 6L), all = list(n_neighbors = 100)), dm = D, of = 'phate')
agree(list(auto = list(), apart = list(n_neighbors = 2), eps = list(epsilon = 2), eps_adaptive = list(epsilon = 2, kernel = 'adaptive'), t = list(t = 0), half = list(t = 0.5), long = list(t = 7), alpha = list(alpha = 0), one = list(alpha = 1), all = list(n_neighbors = 99, n_axes = 50)), dm = D, of = 'diffusion_map')
agree(list(auto = list(), apart = list(n_neighbors = 1), radius = list(radius = 8), none = list(radius = 0), inf = list(radius = Inf), both = list(radius = 3, n_neighbors = 4), all = list(n_neighbors = 99, n_axes = 50)), dm = D, of = 'isomap')


# A split, and any number of threads =========================================

meta <- data.frame(row.names = rownames(X), site = rep(c('a', 'b'), n / 2), part = c('x', rep(c('y', 'z'), length.out = n - 1L)), gap = replace(rep(c('a', 'b'), n / 2), 3, NA), stringsAsFactors = FALSE)
agree(list(site = list(split = 'site'), part = list(split = 'part'), gap = list(split = 'gap'), values = list(split = meta$site), lost = list(split = 'nothing'), number = list(split = 1:n), start = list(split = 'site', init = X[, 1:2]), same = list(dm = D * 0, split = 'site'),
           neighbours = list(split = 'site', n_neighbors = 30)), dm = D, data = meta)
for (fn in fns) expect_identical(do.call(native_call, c(list(fn, dm = D, cpus = 1L), QUICK[[fn]])), do.call(native_call, c(list(fn, dm = D, cpus = 2L), QUICK[[fn]])), info = fn)
# (So many axes are refused before anything is allocated.)
agree(list(axes = list(n_axes = 2e6)), dm = D, of = c('tsne', 'umap', 'largevis', 'pacmap'))
