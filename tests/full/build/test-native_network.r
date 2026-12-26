# Association networks and what is computed of one, as the C core runs them by name
# (native_call(), R/native_call.r) against the R functions: the same object, its
# attributes in the same order, the same errors, warnings and messages
# (plans/core_call.md, "Family B7, as built").
source('../native_forms.r', local = TRUE)
expect_true(all(c('assoc_network', 'assoc_network_compare', 'assoc_network_diff', 'assoc_network_random', 'assoc_network_robustness',
                  'assoc_network_vulnerability', 'assoc_cohesion', 'assoc_rmt') %in% native_functions()))
agree <- function (cases, info = NULL) expect_identical(native_differ(cases), character(0), info = info)
quiet <- function (x) suppressWarnings(suppressMessages(x))

# Fixed numbers, not R's generator: 24 samples, 14 features in three blocks.
n <- 24L; D <- 14L
X <- matrix((1:(D * n) * 7919L) %% 211L, n, D, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('f', 1:D)))
for (j in c(2:4, 7:9)) X[, j] <- X[, if (j < 5) 1L else 6L] + X[, j] %/% 6L
X[, 10L] <- 220L - X[, 9L]
X[X < 12L] <- 0L
other <- X[, D:1] + matrix((1:(D * n) * 104729L) %% 50L, n)
meta  <- data.frame(row.names = rownames(X), two = rep(c('b', 'a'), 12), three = rep(1:3, 8), gap = replace(rep(c('p', 'q'), each = 12), 4L, NA), site = rep(c('u', 'v'), each = 12), stringsAsFactors = FALSE)

p  <- assoc_pearson(X, norm = 'percent')
R  <- cor(X)
xs <- list(
  pearson = p, order = assoc_pearson(X, norm = 'percent', clust = 'average'), spearman = assoc_spearman(X), bare = assoc_spearman(unname(X), clust = 'single'), sparcc = quiet(sparcc(X, n_draws = 3)),
  net = quiet(spiec_easi_mb(X, n_subsamples = 5)), secom = quiet(secom_pearson(X)), rho = rho_p(X + 1L), vlr = vlr(X + 1L), phi = phi_s(X + 1L), matrix = R, plain = unname(R), whole = diag(12L), signs = 2 * diag(12L) - 1,
  ints = 2L * diag(12L) - 1L, zero = R * diag(D), high = R * 2, na = replace(R, cbind(1:2, 2:1), NA), small = R[1:4, 1:4], one = matrix(1), twice = `dimnames<-`(R, rep(list(rep('a', D)), 2)), text = 'a', null = NULL, dist = stats::dist(X), number = 3, list = list(1),
  constant = quiet(assoc_pearson(cbind(X, z = 0L), norm = 'none')) )

# assoc_network() -------------------------------------------------------------
agree(native_cases('assoc_network', list(), 'x', xs))
agree(native_cases('assoc_network', list(threshold = 0), 'x', xs))
agree(native_cases('assoc_network', list(threshold = 0.4, alpha = 0.1, sign = 'unsigned'), 'x', xs))
agree(native_cases('assoc_network', list(threshold = 'rmt'), 'x', xs))
agree(native_cases('assoc_network', list(threshold = 0.5, sign = 'positive', clusters = 'none', weighted_degree = TRUE), 'x', xs))
for (arg in setdiff(names(formals(assoc_network)), 'x')) agree(native_cases('assoc_network', list(x = p), arg, NATIVE_BAD[setdiff(names(NATIVE_BAD), if (arg %in% c('alpha', 'hub_quantile')) 'numbers')]), info = arg)
agree(lapply(list(two = c('degree', 'closeness'), twice = c('degree', 'degree'), all = c('eigenvector', 'betweenness', 'closeness', 'degree'), wrong = c('degree', 'x'), named = c(a = 'degree')), function (h) list('assoc_network', x = p, hubs = h, hub_quantile = 0.5)))
agree(lapply(list(low = c(0.5, 0.1), whole = 2:1, named = c(a = 1, b = 0.5), out = c(1, 2)), function (r) list('assoc_network', x = p, role_cutoffs = r)))
agree(list(none = list('assoc_network'), high = list('assoc_network', x = p, threshold = 1), weighted = list('assoc_network', x = p, threshold = 0.3, weighted_degree = TRUE, p_adjust = 'none', alpha = 0.05)))

# assoc_rmt() -----------------------------------------------------------------
agree(native_cases('assoc_rmt', list(), 'x', xs))
agree(native_cases('assoc_rmt', list(unfold = 'gaussian', thresholds = c(0.1, 0, 0.1, 0.5)), 'x', xs))
for (arg in c('thresholds', 'unfold', 'alpha', 'cpus')) agree(native_cases('assoc_rmt', list(x = p), arg, NATIVE_BAD[setdiff(names(NATIVE_BAD), if (arg == 'alpha') 'numbers')]), info = arg)
agree(lapply(list(all = seq(0.3, 0.99, 0.01), low = c(0, 0.05, 0.1), high = c(0.98, 0.99), named = c(a = 0.2, b = 0.1)), function (t) list('assoc_rmt', x = p, thresholds = t, alpha = 0.2)))

# Of a network ----------------------------------------------------------------
nets <- list(net = assoc_network(p, threshold = 0.4), dense = assoc_network(p, threshold = 0), unsigned = assoc_network(p, threshold = 0.5, sign = 'unsigned'), none = assoc_network(p, threshold = 1),
             plain = assoc_network(R, clusters = 'none'), small = assoc_network(R[1:3, 1:3], threshold = 0.1), pair = assoc_network(p, threshold = max(abs(p))), ones = assoc_network(matrix(1, 12, 12)),
             x = p, null = NULL, list = list(nodes = 1), text = 'a')
for (fn in c('assoc_network_random', 'assoc_network_robustness', 'assoc_network_vulnerability')) {
  args <- switch(fn, assoc_network_random = list(n_random = 5), assoc_network_robustness = list(n_draws = 4, weighted = FALSE))
  agree(native_cases(fn, args, 'net', nets), info = fn)
  for (arg in setdiff(names(formals(fn)), c('net', 'counts', 'margin'))) agree(native_cases(fn, c(list(net = nets$net), args), arg), info = paste(fn, arg))
  agree(list(none = list(fn)), info = fn)
}
agree(unlist(lapply(c('net', 'pair', 'dense', 'small'), function (k) list(gnm = list('assoc_network_random', net = nets[[k]], model = 'gnm', n_random = 5, seed = 2), one = list('assoc_network_random', net = nets[[k]], n_random = 1),
  connected = list('assoc_network_random', net = nets[[k]], connected = TRUE, n_random = 4), both = list('assoc_network_random', net = nets[[k]], connected = TRUE, model = 'gnm'), swaps = list('assoc_network_random', net = nets[[k]], n_swaps = 1, n_random = 6))), recursive = FALSE))
agree(lapply(nets, function (x) list('assoc_network_vulnerability', net = x, lengths = 'distance')))
for (r in c('random', 'degree', 'betweenness', 'keystone')) agree(c(
  lapply(nets, function (x) list('assoc_network_robustness', net = x, counts = X, removal = r, n_draws = 3)),
  list(few = list('assoc_network_robustness', net = nets$net, counts = X, removal = r, n_draws = 3, fractions = c(0.5, 0, 0.51, 0.5, 1)), nat = list('assoc_network_robustness', net = nets$net, counts = X, removal = r, n_draws = 1, natural_connectivity = FALSE))), info = r)
tables <- native_tables(X)
agree(lapply(tables, function (x) list('assoc_network_robustness', net = nets$net, counts = x, n_draws = 2, fractions = 0.3)))
agree(lapply(native_turned(tables), function (x) list('assoc_network_robustness', net = nets$net, counts = x, margin = 2, n_draws = 2, fractions = 0.3)))

# assoc_cohesion() ------------------------------------------------------------
cohesion <- function (...) list('assoc_cohesion', n_draws = 4, ...)
agree(lapply(tables, function (x) cohesion(counts = x)))
agree(lapply(native_turned(tables), function (x) cohesion(counts = x, margin = 2, null_model = 'row_shuffle')))
agree(lapply(native_objects(X, meta), function (x) cohesion(counts = x, split = 'two')))
agree(native_cases('assoc_cohesion', list(counts = X), 'x', c(xs, list(half = R[1:9, 1:9], turned = R[D:1, D:1]))))
for (arg in setdiff(names(formals(assoc_cohesion)), c('counts', 'x', 'split', 'data', 'margin'))) agree(native_cases('assoc_cohesion', list(counts = X, n_draws = 3), arg, NATIVE_BAD[setdiff(names(NATIVE_BAD), if (arg %in% c('persistence', 'min_abundance')) 'numbers')]), info = arg)
agree(lapply(list(two = 'two', gap = 'gap', three = 'three', values = meta$two, named = stats::setNames(meta$two, rev(rownames(X))), one = rep(1, n), many = 1:n, lost = 'z', null = NULL), function (s) cohesion(counts = X, data = meta, split = s)))
agree(lapply(list(two = 'two', gap = 'gap'), function (s) list('assoc_cohesion', counts = X, x = p, data = meta, split = s, persistence = 0.5)))

# assoc_network_diff() --------------------------------------------------------
q  <- assoc_pearson(other, norm = 'percent', clust = 'complete')
ys <- c(xs, list(q = q, same = p, few = assoc_pearson(X[1:3, ], norm = 'percent'), bare_n = structure(q, n_samples = NULL), renamed = assoc_pearson(`colnames<-`(X, paste0('g', 1:D)), norm = 'percent')))
agree(native_cases('assoc_network_diff', list(x = p), 'y', ys))
agree(native_cases('assoc_network_diff', list(y = p), 'x', ys))
agree(native_cases('assoc_network_diff', list(y = R, n_samples = 24), 'x', ys))
agree(native_cases('assoc_network_diff', list(y = xs$secom), 'x', list(turned = quiet(secom_pearson(other, clust = 'average')), gaps = quiet(secom_pearson(replace(X, X < 100, 0L))))))
for (arg in c('alpha', 'p_adjust')) agree(native_cases('assoc_network_diff', list(x = p, y = q), arg, NATIVE_BAD[setdiff(names(NATIVE_BAD), if (arg == 'alpha') 'numbers')]), info = arg)
agree(native_cases('assoc_network_diff', list(x = R, y = cor(other)), 'n_samples', c(NATIVE_BAD, list(sizes = c(10, 24), named = c(a = 10, b = 5), four = 4, long = 5:7))))

# assoc_network_compare() -----------------------------------------------------
a  <- assoc_network(p, threshold = 0.3)
b  <- assoc_network(q, threshold = 0.3)
compare <- function (...) list('assoc_network_compare', ..., permutations = 9)
agree(native_cases('assoc_network_compare', list(x = a, permutations = 9), 'y', c(nets, list(b = b, renamed = assoc_network(ys$renamed), few = assoc_network(R[1:5, 1:5]), spearman = assoc_network(xs$spearman)))))
agree(native_cases('assoc_network_compare', list(y = assoc_network(R)), 'x', nets))
for (arg in setdiff(names(formals(assoc_network_compare)), c('x', 'y', 'counts', 'groups', 'data'))) agree(native_cases('assoc_network_compare', c(list(x = a, y = b), if (arg != 'permutations') list(permutations = 9)), arg), info = arg)
half <- function (v, k) assoc_network(assoc_pearson(X[which(v == k), ], norm = 'percent'), threshold = 0.4)
u <- half(meta$two, 'a'); w <- half(meta$two, 'b')
grouped <- function (...) c(compare(x = u, y = w, network_args = list(threshold = 0.4), assoc_args = list(norm = 'percent')), list(...))
agree(list(
  plain   = grouped(counts = X, groups = meta$two), data = grouped(counts = X, groups = 'two', data = meta), gap = grouped(counts = X, groups = 'gap', data = meta), three = grouped(counts = X, groups = 'three', data = meta),
  none    = grouped(counts = X), alone = grouped(groups = 'two', data = meta), lost = grouped(counts = X, groups = 'z', data = meta), object = grouped(counts = native_objects(X, meta)$rbiom, groups = 'two'),
  turned  = c(compare(x = u, y = w, network_args = list(threshold = 0.4), assoc_args = list(norm = 'percent', margin = 2L)), list(counts = t(X), groups = meta$two)),
  matrix  = compare(x = assoc_network(R), y = assoc_network(cor(other)), counts = X, groups = meta$two), wrong = c(compare(x = u, y = w, assoc_args = list(norm = 'x')), list(counts = X, groups = meta$two)),
  says    = c(compare(x = half(meta$two, 'a'), y = w, assoc_args = list(norm = 'clr')), list(counts = X, groups = meta$two)), zero = list('assoc_network_compare', x = u, y = w, permutations = 0, counts = X, groups = meta$two),
  sparcc  = list('assoc_network_compare', x = quiet(assoc_network(sparcc(X[meta$two == 'a', ], n_draws = 2))), y = quiet(assoc_network(sparcc(X[meta$two == 'b', ], n_draws = 2))), permutations = 3, counts = X, groups = meta$two, assoc_args = list(n_draws = 2), seed = 5) ))
