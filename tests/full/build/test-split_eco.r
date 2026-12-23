# `split` of the curves, the models of features and of samples, source
# tracking, the comparisons of two configurations, and random forests
# (R/split.r, ?mieco_split). Their figures are in test-split_eco_plots.r;
# sweeps over options and shapes in the validation tier.

ns <- asNamespace('mieco')
op <- options(mieco.plot_note = FALSE)
grDevices::pdf(NULL)
quiet <- function (expr) suppressWarnings(suppressMessages(expr))

# Three sites of 12 samples, and one of a single sample ('nose').
set.seed(11)
site <- c(rep(c('gut', 'mouth'), each = 12), 'nose', rep('skin', 12))
n    <- length(site)
meta <- data.frame(
  row.names = paste0('S', 1:n), `Body Site` = site, arm = rep_len(c('x', 'y'), n), subj = rep_len(paste0('p', 1:4), n),
  day = c(rep(rep(0:2, each = 4), 2), 0, rep(0:2, each = 4)), age = round(runif(n, 20, 70)), lon = round(runif(n), 3), lat = round(runif(n), 3),
  check.names = FALSE, stringsAsFactors = FALSE )
meta$src <- ifelse(meta$day == 0, meta$arm, NA)
D  <- 10
x  <- matrix(rpois(n * D, rep(c(40, 25, 12, 9, 7, 5, 3, 2, 1, 1), each = n)), n, D, dimnames = list(rownames(meta), paste0('F', 1:D)))
x[, 1] <- x[, 1] + 100 - rowSums(x) + 40
x[x < 0] <- 0
v  <- stats::setNames(rowSums(x > 0) + meta$age / 50, rownames(x))
dm <- bray(x)
tree <- read_tree(paste0('((((F1:1,F2:1):1,(F3:1,F4:1):1):1,F5:2):1,((F6:1,F7:2):1,(F8:1,(F9:1,F10:1):1):1):1);'))

S     <- 'Body Site'
sites <- c('gut', 'mouth', 'skin')
sub_dm <- function (d, i) stats::as.dist(as.matrix(d)[i, i])

# A result as its tables: what every level's rows are compared by.
tables <- function (r) {
  p <- result_parts(r)
  if (!length(p)) list(as.data.frame(r)) else lapply(stats::setNames(nm = p), function (k) as.data.frame(r, part = k))
}


# Every function: the contract. ====

# f(i, ...): the call on the samples `i`.
P     <- 19L
calls <- list(
  rarefaction_curve = function (i, ...) rarefaction_curve(x[i, ], c('observed', 'shannon'), n_depths = 4, times = 2, cpus = 1, ...),
  species_accumulation = function (i, ...) species_accumulation(x[i, ], groups = 'arm', data = meta[i, ], cpus = 1, ...),
  species_pool_accumulation = function (i, ...) species_pool_accumulation(x[i, ], data = meta[i, ], permutations = 5, cpus = 1, ...),
  hill_extrapolation = function (i, ...) hill_extrapolation(x[i, ], q = 0, n_depths = 4, n_bootstraps = 3, cpus = 1, ...),
  hill_incidence = function (i, ...) hill_extrapolation(x[i, ], q = 0, incidence = TRUE, groups = 'arm', data = meta[i, ], n_bootstraps = 3, cpus = 1, ...),
  core_features = function (i, ...) core_features(x[i, ], 'arm', meta[i, ], cpus = 1, ...),
  core_occupancy = function (i, ...) core_occupancy(x[i, ], data = meta[i, ], cpus = 1, ...),
  abundance_classes = function (i, ...) abundance_classes(x[i, ], data = meta[i, ], cpus = 1, ...),
  permanova_power = function (i, ...) permanova_power(sub_dm(dm, i), 'arm', meta[i, ], n_draws = 5, permutations = P, cpus = 1, alpha = 0.1, ...),
  alpha_power = function (i, ...) alpha_power(v[i], 'arm', meta[i, ], sizes = c(5, 10), cpus = 1, ...),
  volatility = function (i, ...) volatility(v[i], 'subj', 'day', 'arm', meta[i, ], n_bootstraps = 5, ...),
  first_differences = function (i, ...) first_differences(v[i], 'subj', 'day', meta[i, ], ...),
  first_differences_table = function (i, ...) first_differences(t(x[i, ]), 'subj', 'day', meta[i, ], margin = 2, norm = 'percent', baseline = 0, ...),
  first_distances = function (i, ...) first_distances(sub_dm(dm, i), 'subj', 'day', meta[i, ], ...),
  dysbiosis_score = function (i, ...) dysbiosis_score(sub_dm(dm, i), 'arm', 'x', meta[i, ], subjects = 'subj', ...),
  mantel_correlogram = function (i, ...) mantel_correlogram(sub_dm(dm, i), c('lon', 'lat'), meta[i, ], n_classes = 4, permutations = P, cpus = 1, ...),
  phylo_signal = function (i, ...) phylo_signal(x[i, ], meta[i, ], ~ age, tree, n_classes = 4, permutations = P, cpus = 1, ...),
  distance_decay = function (i, ...) distance_decay(sub_dm(dm, i), c('lon', 'lat'), 'arm', meta[i, ], permutations = P, n_draws = 20, cpus = 1, ...),
  neutral_model = function (i, ...) neutral_model(x[i, ], data = meta[i, ], cpus = 1, ...),
  assoc_cohesion = function (i, ...) assoc_cohesion(x[i, ], n_draws = 3, cpus = 1, ...),
  beta_partition = function (i, ...) beta_partition(x[i, ], cpus = 1, ...),
  beta_partition_multi = function (i, ...) beta_partition_multi(x[i, ], n_sites = 4, n_draws = 5, cpus = 1, ...),
  stochasticity_ratio = function (i, ...) stochasticity_ratio(x[i, ], 'arm', meta[i, ], n_draws = 5, n_bootstraps = 9, cpus = 1, ...),
  assembly_processes = function (i, ...) assembly_processes(x[i, ], tree, groups = 'arm', data = meta[i, ], n_draws = 9, cpus = 1, ...),
  icamp = function (i, ...) icamp(x[i, ], tree, groups = 'arm', data = meta[i, ], max_distance = 0.9, min_bin_size = 3, n_draws = 9, cpus = 1, ...),
  sourcetracker = function (i, ...) sourcetracker(x[i, ], 'src', meta[i, ], depth = 50, n_restarts = 1, n_burnin = 2, cpus = 1, ...),
  feast = function (i, ...) feast(x[i, ], 'src', meta[i, ], environments = TRUE, max_iters = 20, cpus = 1, ...),
  random_forest = function (i, ...) random_forest(x[i, ], 'arm', meta[i, ], n_trees = 10, n_folds = 2, cpus = 1, ...),
  coinertia = function (i, ...) coinertia(x[i, ], c('age', 'lon'), meta[i, ], permutations = P, cpus = 1, ...),
  procrustes_test = function (i, ...) procrustes_test(sub_dm(dm, i), jaccard(x[i, ]), permutations = P, cpus = 1, ...),
  procrustes = function (i, ...) procrustes(sub_dm(dm, i), jaccard(x[i, ]), cpus = 1, ...) )

# Those that take `data` for `split` alone.
only <- c('rarefaction_curve', 'hill_extrapolation', 'assoc_cohesion', 'beta_partition', 'beta_partition_multi', 'procrustes_test', 'procrustes')
res  <- list()
for (id in names(calls)) {
  f <- calls[[id]]
  r <- res[[id]] <- quiet(if (id %in% only) f(1:n, data = meta, split = S) else f(1:n, split = S))
  expect_true(is.data.frame(r) && is_mieco(r, 'split'), info = id)
  tb <- tables(r)
  expect_identical(names(tb)[length(tb)], 'levels', info = id)
  lt <- tb$levels
  expect_identical(as.character(lt[[1]]), c('gut', 'mouth', 'nose', 'skin'), info = id)
  expect_identical(lt$n_samples, c(12L, 12L, 1L, 12L), info = id)
  # One sample is not enough, or is an ordinary result.
  expect_identical(lt$tested[c(1, 2, 4)], rep(TRUE, 3), info = id)
  expect_identical(!lt$tested[3], !id %in% c('rarefaction_curve', 'species_accumulation', 'hill_extrapolation', 'hill_incidence', 'core_features', 'abundance_classes'), info = id)
  for (p in setdiff(names(tb), 'levels')) {
    expect_identical(names(tb[[p]])[c(1, ncol(tb[[p]]))], c(S, 'reason'), info = paste(id, p))
    expect_identical(levels(tb[[p]][[1]]), as.character(lt[[1]]), info = paste(id, p))
  }
  if (!lt$tested[3]) expect_true(nzchar(r$reason[r[[1]] == 'nose']) && !anyNA(r$reason[r[[1]] == 'nose']), info = id)

  # Each level's result is that of the call on its samples: every table.
  for (l in sites) {
    own <- quiet(f(which(site == l)))
    lev <- split_level(r, l)
    expect_identical(ns$mieco_kind(own), ns$mieco_kind(lev), info = paste(id, l))
    expect_equal(tables(lev), tables(own), info = paste(id, l))
    # And its rows are the level's in the split table.
    main <- tb[[1]][tb[[1]][[1]] == l, , drop = FALSE]
    mine <- if (id == 'coinertia') as.data.frame(own, part = 'test') else tables(own)[[1]]
    expect_identical(nrow(main), nrow(mine), info = paste(id, l))
    for (nm in setdiff(intersect(names(mine), names(main)), 'p_adjusted')) expect_equal(as.vector(main[[nm]]), as.vector(mine[[nm]]), info = paste(id, l, nm))
  }
  expect_error(split_level(r, 'nope'), '`level` must be a level', info = id)

  # Print, and the methods text.
  out <- utils::capture.output(v1 <- print(r))
  expect_true(any(grepl('# Split by Body Site: 4 levels', out, fixed = TRUE)) && identical(v1, r), info = id)
  expect_true(grepl('separately in each of 4 levels of "Body Site"', methods_text(r)[['text']], fixed = TRUE), info = id)
  h <- attr(r, '.mieco')$history
  expect_identical(h[[length(h)]]$split$n_levels, 4L, info = id)
}


# P-values. ====

# Distance decay: the slopes of every level and group; the comparisons apart.
r <- res$distance_decay
expect_equal(r$p_adjusted, p.adjust(r$p_value, 'holm'))
cm <- as.data.frame(r, part = 'comparisons')
expect_equal(cm$p_adjusted, p.adjust(cm$p_value, 'holm'))
r2 <- quiet(calls$distance_decay(1:n, split = S, split_adjust = 'level', p_adjust = 'BH'))
expect_identical(r2$p_value, r$p_value)
expect_identical(r2$p_adjusted, r2$p_value)
expect_true(any(grepl('over the 3 levels tested', utils::capture.output(print(r)))))

# The stochasticity ratios' comparisons, for each index.
cm <- as.data.frame(res$stochasticity_ratio, part = 'comparisons')
for (k in c('st', 'nst', 'mst')) expect_equal(cm$p_adjusted[cm$index %in% k], p.adjust(cm$p_value[cm$index %in% k], 'holm'))

# Two configurations: a row per level.
for (id in c('coinertia', 'procrustes_test')) {
  expect_equal(res[[id]]$p_adjusted, p.adjust(res[[id]]$p_value, 'holm'))
  expect_identical(names(res[[id]])[1:4], c(S, 'test', 'stat_name', 'statistic'))
}
r <- coinertia(x, c('age', 'lon'), meta, permutations = 0, split = S, cpus = 1)
expect_true(all(is.na(r$p_value)) && identical(r$n_perm[c(1, 2, 4)], rep(0L, 3)) && all(is.finite(r$statistic[-3])))
expect_warning(coinertia(x, 'age', meta, permutations = 19, split = S, cpus = 1), 'Give at least `permutations = 59`')
expect_error(coinertia(x, 'age', meta, p_adjust = 'BH'), '`p_adjust` is only used with `split`')
expect_error(procrustes_test(dm, jaccard(x), p_adjust = 'BH'), '`p_adjust` is only used with `split`')
expect_error(procrustes_test(dm, jaccard(x), split_adjust = 'level'), '`split_adjust` is only used with `split`')

# Correlograms: progressively within each level; or, without `progressive`,
# over all of them.
r <- res$mantel_correlogram
expect_identical(attr(r, 'split')$adjust, 'level')
expect_true(any(grepl('P-values adjusted within each level: each class', gsub('\n# *', ' ', paste(utils::capture.output(print(r)), collapse = '\n')), fixed = TRUE)))
for (l in sites) expect_equal(r$p_adjusted[r[[1]] == l], split_level(r, l)$p_adjusted)
expect_error(calls$mantel_correlogram(1:n, split = S, split_adjust = 'all'), 'decides within each level.*progressive')
expect_error(calls$phylo_signal(1:n, split = S, split_adjust = 'all'), 'decides within each level')
expect_identical(quiet(calls$mantel_correlogram(1:n, split = S, split_adjust = 'level'))$p_adjusted, r$p_adjusted)
for (m in c('holm', 'sidak')) {
  r <- quiet(calls$mantel_correlogram(1:n, split = S, progressive = FALSE, p_adjust = m))
  p <- r$p_value
  ok <- !is.na(p)
  expect_equal(r$p_adjusted[ok], if (m == 'holm') p.adjust(p[ok], m) else 1 - (1 - p[ok]) ^ sum(ok))
  expect_identical(attr(r, 'split')$adjust, 'all')
}


# What each function does in its own way. ====

# `x` as a column of `data`.
r <- quiet(volatility('age', 'subj', 'day', data = meta, n_bootstraps = 5, split = S))
expect_equal(tables(split_level(r, 'gut')), tables(quiet(volatility('age', 'subj', 'day', data = meta[site == 'gut', ], n_bootstraps = 5))))
expect_identical(ns$mieco_info(split_level(r, 'gut'))$ylab, 'age')
r <- quiet(first_differences('age', 'subj', 'day', meta, split = S))
expect_equal(tables(split_level(r, 'skin')), tables(first_differences('age', 'subj', 'day', meta[site == 'skin', ])))
# A subject sampled at several sites at each time: an error, but not split.
expect_error(first_differences(v, 'subj', 'day', meta), 'Detected replicate samples')

# A missing subject is the level's own error, not a sample left out.
m2 <- meta
m2$subj[2] <- NA
r  <- quiet(first_distances(dm, 'subj', 'day', m2, split = S))
expect_true(!as.data.frame(r, part = 'levels')$tested[1] && grepl('Missing values', r$reason[1]))

# NA in `sources` marks the sinks; in `split`, a sample to leave out.
r <- res$feast
expect_identical(r$sample[!is.na(r$sample)], rownames(meta)[is.na(meta$src)])
expect_true(grepl('no sinks', r$reason[r[[1]] == 'nose']))
m2 <- meta
m2[[S]][1:3] <- NA
expect_warning(r2 <- feast(x, 'src', m2, split = S, environments = TRUE, max_iters = 20, cpus = 1), '3 samples with a missing value')
expect_identical(as.data.frame(r2, part = 'levels')$n_samples, c(9L, 12L, 1L, 12L))
# As values, by name.
sr <- stats::setNames(meta$src, rownames(meta))
expect_equal(as.data.frame(quiet(feast(x, rev(sr), split = site, environments = TRUE, max_iters = 20, cpus = 1)))[-c(1, ncol(r))], as.data.frame(r)[-c(1, ncol(r))])   # (`reason` names the column)

# Dysbiosis scores: the controls of the level.
r <- res$dysbiosis_score
expect_identical(names(r), c(S, 'sample', 'group', 'control', 'dysbiosis_score', 'dysbiotic', 'cutoff', 'reason'))
expect_equal(unique(r$cutoff[r[[1]] == 'gut']), attr(split_level(r, 'gut'), 'cutoff'))
no <- meta
no$arm[site == 'gut'] <- 'y'
r  <- quiet(dysbiosis_score(dm, 'arm', 'x', no, split = S))
expect_true(identical(r$reason[1], "It has no controls to compare with: none of its samples has the control's value of 'arm'."))
z  <- as.data.frame(res$dysbiosis_score)
expect_true(is_mieco(quiet(alpha_wilcoxon(z$dysbiosis_score, z$group, split = z[[S]], cpus = 1)), 'split'))

# Assembly from given results, without the counts.
b  <- beta_nti(x, tree, n_draws = 9, cpus = 1)
rc <- raup_crick_bray(x, n_draws = 9, cpus = 1)
r  <- quiet(assembly_processes(beta_nti = b, rc_bray = rc, groups = 'arm', data = meta, split = S))
i  <- which(site == 'mouth')
expect_equal(tables(split_level(r, 'mouth')), tables(assembly_processes(beta_nti = sub_dm(b, i), rc_bray = sub_dm(rc, i), groups = 'arm', data = meta[i, ])))

# What is for all the samples can't be divided.
expect_error(beta_partition(x, pairs = 1:3, data = meta, split = S), '`pairs` names pairs of all the samples', fixed = TRUE)
expect_error(permanova_power(dm, 'arm', meta, split = 'arm'), '`split` and `groups` both use')
expect_error(species_accumulation(x, method = 'random', permutations = t(replicate(5, sample(n))), data = meta, split = S), '`permutations` is a matrix')
expect_error(alpha_power(groups = 2, effect_size = 0.5, split = rep(1:2, 5)), "`x` can't be split", fixed = TRUE)
expect_error(hill_extrapolation(x, data = meta), '`groups` and `data` are used only with')

# Other tables: a sparse one, an ordination, another order of the samples.
if (requireNamespace('slam', quietly = TRUE)) {
  y  <- cbind(a = v, b = meta$age)
  r1 <- coinertia(slam::as.simple_triplet_matrix(x), y, data = meta, permutations = P, split = S, cpus = 1)
  r2 <- coinertia(x, slam::as.simple_triplet_matrix(y[n:1, ]), data = meta, permutations = P, split = S, cpus = 1)
  expect_equal(r1$statistic, r2$statistic)
  expect_equal(quiet(rarefaction_curve(slam::as.simple_triplet_matrix(x), n_depths = 4, data = meta, split = S, cpus = 1))$value,
               quiet(rarefaction_curve(x, n_depths = 4, data = meta[n:1, ], split = S, cpus = 1))$value)
}
o  <- pcoa(dm)
r1 <- quiet(procrustes_test(o, pcoa(jaccard(x))[n:1, ], permutations = P, data = meta, split = S, cpus = 1))
i  <- which(site == 'gut')
expect_equal(r1$statistic[1], unname(procrustes_test(o[i, ], pcoa(jaccard(x))[i, ], permutations = P, cpus = 1)$statistic))
expect_identical(as.vector(ns$split_levels_table(sites, S, rep(1L, 3), rep(TRUE, 3), rep(NA, 3))[[1]]), sites)

# Regression, and more than two classes.
expect_identical(attr(quiet(random_forest(x, 'age', meta, n_trees = 10, split = S, cpus = 1)), '.mieco')$plots, 'scatter')
expect_identical(attr(res$random_forest, '.mieco')$plots, c('roc', 'pr'))
expect_error(predict(res$random_forest, x), 'split_level(object, "gut")', fixed = TRUE)

# The same for any number of threads.
for (id in c('core_features', 'random_forest', 'neutral_model')) {
  a <- quiet(calls[[id]](1:n, split = S))
  f <- calls[[id]]
  b <- body(f)
  b$cpus <- 2
  body(f) <- b
  expect_identical(tables(quiet(f(1:n, split = S))), tables(a), info = id)
}


# Plain results: their new parts, the rest unchanged. ====

r <- neutral_model(x, 'arm', meta, cpus = 1)
expect_identical(result_parts(r), c('features', 'fit'))
f <- as.data.frame(r, part = 'fit')
expect_identical(f$group, c('x', 'y'))
expect_equal(f$m, unname(attr(r, 'm')))
expect_false('group' %in% names(as.data.frame(neutral_model(x, cpus = 1), part = 'fit')))
r <- quiet(assembly_processes(x, tree, n_draws = 9, cpus = 1))
expect_identical(as.data.frame(r, part = 'proportions'), attr(r, 'proportions'))
r <- quiet(assoc_cohesion(x, n_draws = 3, cpus = 1))
expect_identical(as.data.frame(r, part = 'connectedness'), attr(r, 'connectedness'))
expect_identical(as.data.frame(r), as.data.frame(r, part = 'samples'))

# The kinds whose label counts something are called by their titles.
label <- function (id) ns$split_print_label(res[[id]])
expect_identical(label('core_features'), 'Core features')
expect_identical(label('neutral_model'), 'Neutral Community Model')
expect_identical(label('hill_extrapolation'), 'Interpolated and extrapolated Hill numbers')
expect_identical(label('random_forest'), 'Random forest classification')
expect_identical(label('feast'), 'Source contributions (FEAST)')
expect_identical(label('beta_partition'), 'Partition of Sorensen Dissimilarity')
expect_identical(label('beta_partition_multi'), 'Multiple-site partition of Sorensen Dissimilarity')
expect_identical(label('stochasticity_ratio'), 'Stochasticity Ratios')

# A level whose table is empty, though nothing said why.
e <- ns$split_empty(list(fit = data.frame(a = 1)[0, , drop = FALSE], said = list(), n = 2L))
expect_identical(conditionMessage(e$error), 'It has nothing to compute from.')
expect_error(quiet(procrustes(dm, jaccard(x)[1:3])), 'must')

options(op)
grDevices::dev.off()
