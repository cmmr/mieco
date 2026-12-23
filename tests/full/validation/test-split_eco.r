# `split` of the curves, the models of features and samples, source tracking,
# comparisons of configurations and random forests: many levels, options and
# page shapes. The contract itself is in the build tier.

ns <- asNamespace('mieco')
op <- options(mieco.plot_note = FALSE)
grDevices::pdf(NULL)
quiet <- function (expr) suppressWarnings(suppressMessages(expr))

# Fourteen levels of 12 samples, but one of two samples and one of one, in no
# order; a factor whose order isn't that of its names.
set.seed(21)
lev  <- c(sprintf('L%02d', 14:1))
site <- rep(lev, c(rep(12, 12), 2, 1))
n    <- length(site)
meta <- data.frame(
  row.names = paste0('S', 1:n), site = factor(site, lev), arm = rep_len(c('x', 'y'), n), subj = rep_len(paste0('p', 1:4), n),
  age = round(runif(n, 20, 70)), lon = runif(n), lat = runif(n), stringsAsFactors = FALSE )
meta$day <- ave(seq_len(n), meta$site, FUN = function (i) (seq_along(i) - 1) %/% 4)
meta$src <- ifelse(meta$day == 0, meta$arm, NA)
D <- 20
x <- matrix(rnbinom(n * D, mu = rep(exp(seq(4, 0, length.out = D)), each = n), size = 2), n, D, dimnames = list(rownames(meta), paste0('F', 1:D)))
x[, 1] <- x[, 1] + 1
o <- sample(n)
meta <- meta[o, ]; x <- x[o, ]
site <- as.character(meta$site)
dm   <- bray(x)
v    <- stats::setNames(shannon(x), rownames(x))
nwk  <- function (tips) if (length(tips) == 1L) paste0(tips, ':1') else {
  k <- ceiling(length(tips) / 2)
  paste0('(', nwk(tips[seq_len(k)]), ',', nwk(tips[-seq_len(k)]), '):1')
}
tree <- read_tree(paste0(sub(':1$', '', nwk(colnames(x))), ';'))
sub_dm <- function (d, i) stats::as.dist(as.matrix(d)[i, i])
tables <- function (r) {
  p <- result_parts(r)
  if (!length(p)) list(as.data.frame(r)) else lapply(stats::setNames(nm = p), function (k) as.data.frame(r, part = k))
}

calls <- list(
  function (i, ...) rarefaction_curve(x[i, , drop = FALSE], c('observed', 'simpson'), analytic = FALSE, times = 3, average = 'median', ...),
  function (i, ...) rarefaction_curve(x[i, , drop = FALSE], depths = c(10, 50, 100), ...),
  function (i, ...) species_accumulation(x[i, , drop = FALSE], 'random', data = meta[i, ], permutations = 20, ...),
  function (i, ...) species_accumulation(x[i, , drop = FALSE], 'rarefaction', 'arm', meta[i, ], ...),
  function (i, ...) species_accumulation(x[i, , drop = FALSE], conditioned = FALSE, data = meta[i, ], ...),
  function (i, ...) species_pool_accumulation(x[i, , drop = FALSE], 'arm', meta[i, ], permutations = 10, abundance = TRUE, ...),
  function (i, ...) hill_extrapolation(x[i, , drop = FALSE], n_depths = 6, n_bootstraps = 5, ...),
  function (i, ...) core_features(x[i, , drop = FALSE], data = meta[i, ], detection = 0.001, prevalence = 0.8, ...),
  function (i, ...) core_features(x[i, , drop = FALSE], 'arm', meta[i, ], detection = 5, ...),
  function (i, ...) core_occupancy(x[i, , drop = FALSE], 'arm', meta[i, ], rule = 'elbow', ...),
  function (i, ...) abundance_classes(x[i, , drop = FALSE], 'arm', meta[i, ], rule = 'mean', ...),
  function (i, ...) permanova_power(sub_dm(dm, i), 'arm', meta[i, ], n_draws = 20, permutations = 39, replace = TRUE, ...),
  function (i, ...) alpha_power(v[i], 'arm', meta[i, ], test = 'wilcoxon', n_draws = 50, ...),
  function (i, ...) alpha_power(v[i], 'arm', meta[i, ], power = 0.8, ...),
  function (i, ...) volatility(v[i], states = 'day', data = meta[i, ], n_bootstraps = 20, ...),
  function (i, ...) first_differences(v[i], 'subj', 'day', meta[i, ], baseline = 0, ...),
  function (i, ...) first_differences(x[i, , drop = FALSE], 'subj', 'day', meta[i, ], norm = 'clr', ...),
  function (i, ...) first_distances(sub_dm(dm, i), 'subj', 'day', meta[i, ], ...),
  function (i, ...) dysbiosis_score(sub_dm(dm, i), 'arm', 'y', meta[i, ], average = 'mean', ...),
  function (i, ...) mantel_correlogram(sub_dm(dm, i), stats::dist(meta[i, c('lon', 'lat')]), data = meta[i, ], permutations = 39, method = 'spearman', cutoff = FALSE, ...),
  function (i, ...) mantel_correlogram(sub_dm(dm, i), 'age', meta[i, ], permutations = 39, strata = 'arm', p_adjust = 'BH', ...),
  function (i, ...) phylo_signal(x[i, , drop = FALSE], meta[i, c('age', 'lon', 'site')], ~ age + lon, tree, n_classes = 5, permutations = 39, ...),
  function (i, ...) distance_decay(sub_dm(dm, i), 'age', data = meta[i, ], model = 'exponential', fit = 'glm', permutations = 39, ...),
  function (i, ...) distance_decay(sub_dm(dm, i), c('lon', 'lat'), 'arm', meta[i, ], log_space = TRUE, permutations = 39, n_draws = 50, ...),
  function (i, ...) neutral_model(x[i, , drop = FALSE], data = meta[i, ], pool = colSums(x), ...),
  function (i, ...) assoc_cohesion(x[i, , drop = FALSE], n_draws = 5, null_model = 'row_shuffle', ...),
  function (i, ...) beta_partition(x[i, , drop = FALSE], 'bray', norm = 'percent', ...),
  function (i, ...) beta_partition_multi(x[i, , drop = FALSE], 'jaccard', ...),
  function (i, ...) stochasticity_ratio(x[i, , drop = FALSE], 'arm', meta[i, ], 'bray', n_draws = 10, n_bootstraps = 19, ...),
  function (i, ...) assembly_processes(x[i, , drop = FALSE], tree, groups = 'arm', data = meta[i, ], n_draws = 19, ...),
  function (i, ...) icamp(x[i, , drop = FALSE], tree, groups = 'arm', data = meta[i, ], max_distance = 0.9, min_bin_size = 4, index = 'ses_rc', n_draws = 19, ...),
  function (i, ...) sourcetracker(x[i, , drop = FALSE], 'src', meta[i, ], depth = NULL, n_restarts = 2, n_burnin = 3, ...),
  function (i, ...) sourcetracker(x[i, , drop = FALSE], 'src', meta[i, ], depth = 30, n_restarts = 2, n_burnin = 3, loo = TRUE, ...),
  function (i, ...) feast(x[i, , drop = FALSE], 'src', meta[i, ], max_iters = 50, ...),
  function (i, ...) random_forest(x[i, , drop = FALSE], 'arm', meta[i, ], n_trees = 20, folds = 'day', importance = 'both', ...),
  function (i, ...) random_forest(x[i, , drop = FALSE], 'age', meta[i, ], n_trees = 20, max_features = c(2, 5), n_folds = 0, ...),
  function (i, ...) coinertia(sub_dm(dm, i), x[i, , drop = FALSE], x_method = 'pcoa', y_method = 'ca', permutations = 39, ...),
  function (i, ...) procrustes_test(sub_dm(dm, i), jaccard(x[i, , drop = FALSE]), permutations = 39, axes = 1:2, strata = meta$arm[i], ...),
  function (i, ...) procrustes(sub_dm(dm, i), jaccard(x[i, , drop = FALSE]), symmetric = TRUE, ...) )

for (f in calls) {
  id   <- paste(substr(paste(deparse(body(f)), collapse = ' '), 1, 90))
  fn   <- as.character(body(f)[[1]])
  tabs <- ns$SPLIT_FNS[[fn]]$tables
  uses <- grepl('data = |meta\\[i, |meta\\[i, c', id) || grepl('data = meta', paste(deparse(body(f)), collapse = ' '))
  run  <- function (i, cpus, ...) do.call(f, c(list(i, ...), if ('cpus' %in% names(formals(get(fn)))) list(cpus = cpus)))
  s1   <- quiet(if (uses) run(1:n, 1, split = 'site') else run(1:n, 1, data = meta, split = 'site'))
  s2   <- quiet(if (uses) run(1:n, 2, split = 'site') else run(1:n, 4, data = meta, split = 'site'))
  expect_identical(tables(s1), tables(s2), info = id)
  lt   <- as.data.frame(s1, part = 'levels')
  expect_identical(as.character(lt[[1]]), lev, info = id)
  expect_identical(lt$n_samples, c(rep(12L, 12), 2L, 1L), info = id)

  # Each level is the direct call, or has its error as the reason.
  for (l in lev) {
    own <- tryCatch(quiet(run(which(site == l), 1)), error = identity)
    i   <- match(l, lev)
    if (inherits(own, 'error')) expect_identical(lt$reason[i], conditionMessage(own), info = paste(id, l))
    else if (lt$tested[i]) expect_equal(tables(split_level(s1, l)), tables(own), info = paste(id, l))
    else expect_true(nzchar(lt$reason[i]), info = paste(id, l))
  }

  # The pooled families.
  for (p in names(tabs)) if (attr(s1, 'split')$adjust == 'all' && p %in% result_parts(s1)) {
    tb  <- as.data.frame(s1, part = p)
    key <- if (length(tabs[[p]])) paste(tb[[tabs[[p]]]]) else rep('', nrow(tb))
    for (u in setdiff(unique(key), 'NA')) expect_equal(tb$p_adjusted[key == u], p.adjust(tb$p_value[key == u], 'holm'), info = paste(id, p, u))
  }

  # Every plot, on pages of several shapes.
  for (p in attr(s1, '.mieco')$plots) for (sz in list(c(11, 8), c(5, 4), c(3, 8), c(8, 2.5), c(2.6, 2.4))) {
    grDevices::pdf(NULL, sz[1], sz[2])
    expect_identical(quiet(get(paste0('plot_', p))(s1)), s1, info = paste(id, p, sz[1]))
    grDevices::dev.off()
  }
  expect_true(any(grepl('Split by site: 14 levels', utils::capture.output(print(s1)), fixed = TRUE)), info = id)
  expect_true(nzchar(methods_text(s1)[['text']]), info = id)
}
grDevices::dev.off()


# Null data: Holm over the levels keeps the family-wise error of the tests of
# two configurations and of the distance decay. ====

set.seed(22)
hits <- vapply(1:100, function (i) {
  a <- matrix(rnorm(48 * 3), 48); b <- matrix(rnorm(48 * 3), 48); s <- rep(1:4, each = 12)
  c(coin = min(coinertia(a, b, permutations = 199, seed = i, split = s, cpus = 1)$p_adjusted),
    proc = min(procrustes_test(a, b, permutations = 199, seed = i, split = s, cpus = 1)$p_adjusted),
    dec  = min(distance_decay(stats::dist(a), a[, 1] * 0 + rnorm(48), similarity = FALSE, permutations = 199, seed = i, split = s, cpus = 1)$p_adjusted)) <= 0.05
}, logical(3))
expect_true(all(rowMeans(hits) < 0.13))


# plot_abundance(): the blocks hold the samples of their levels, whatever the
# options. ====

grDevices::pdf(NULL, 11, 8)
for (cl in list('average', 'pcoa', 'none')) for (nm in c('percent', 'clr')) for (g in list(NULL, 'arm')) for (mn in c(FALSE, TRUE)) {
  r <- quiet(plot_abundance(x, g, meta, split = 'site', clust = cl, norm = nm, group_means = mn, max_panels = 14, annotations = if (!mn) 'day', cpus = 1))
  expect_identical(site[r$samples], rep(lev, c(rep(12, 12), 2, 1)))
  expect_identical(as.character(r$level), site[r$samples])
  if (!is.null(g)) for (l in lev) expect_false(is.unsorted(meta$arm[r$samples][r$level == l]))
  expect_identical(ncol(r$values), if (!mn) n else if (is.null(g)) 14L else 27L)
}
grDevices::dev.off()
options(op)
