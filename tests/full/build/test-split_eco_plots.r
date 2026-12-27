# The figures of the split results of test-split_eco.r's functions, and
# plot_abundance() with `split`: panels on shared axes, or one figure.

ns <- asNamespace('mieco')
use_schema_source('SPLIT_ONE_FIGURE', 'when_null')
PANEL <- ns$PANEL  # an environment: the state of the panels
op <- options(mieco.plot_note = FALSE)
grDevices::pdf(NULL)
quiet <- function (expr) suppressWarnings(suppressMessages(expr))

set.seed(12)
site <- c(rep(c('gut', 'mouth'), each = 12), 'nose', rep('skin', 12))
n    <- length(site)
meta <- data.frame(
  row.names = paste0('S', 1:n), site = site, arm = rep_len(c('x', 'y'), n), subj = rep_len(paste0('p', 1:4), n),
  day = c(rep(rep(0:2, each = 4), 2), 0, rep(0:2, each = 4)), age = round(runif(n, 20, 70)), lon = round(runif(n), 3), lat = round(runif(n), 3),
  stringsAsFactors = FALSE )
meta$three <- rep_len(c('u', 'v', 'w'), n)
meta$src   <- ifelse(meta$day == 0, meta$arm, NA)
x  <- matrix(rpois(n * 10, rep(c(140, 25, 12, 9, 7, 5, 3, 2, 1, 1), each = n)), n, 10, dimnames = list(rownames(meta), paste0('F', 1:10)))
v  <- stats::setNames(rowSums(x > 0) + meta$age / 50, rownames(x))
dm <- bray(x)
tree <- read_tree('((((F1:1,F2:1):1,(F3:1,F4:1):1):1,F5:2):1,((F6:1,F7:2):1,(F8:1,(F9:1,F10:1):1):1):1);')

# The pages that `expr` draws; and every string that text() draws.
pages <- function (expr, w = 9, h = 7) {
  dir <- tempfile('pages'); dir.create(dir)
  grDevices::pdf(file.path(dir, 'p%03d.pdf'), w, h, onefile = FALSE)
  on.exit(unlink(dir, recursive = TRUE))
  tryCatch(force(expr), finally = grDevices::dev.off())
  length(list.files(dir))
}
words <- function (expr, w = 9, h = 7) {
  grDevices::pdf(NULL, w, h)
  tryCatch({
    grDevices::dev.control('enable')
    force(expr)
    out <- unlist(lapply(grDevices::recordPlot()[[1]], function (op) {
      a <- as.list(op[[2]])
      if (identical(a[[1]]$name, 'C_text')) as.character(a[[3]])
    }))
  }, finally = grDevices::dev.off())
  gsub('\n', ' ', out, fixed = TRUE)
}
has <- function (w, s) any(grepl(s, w, fixed = TRUE))


# Every plot: one page, the value given back, the panels where they belong. ====

res <- quiet(list(
  rare    = rarefaction_curve(x, n_depths = 4, data = meta, split = 'site', cpus = 1),
  accum   = species_accumulation(x, method = 'random', groups = 'arm', data = meta, permutations = 5, split = 'site', cpus = 1),
  pool    = species_pool_accumulation(x, data = meta, permutations = 5, split = 'site', cpus = 1),
  hill    = hill_extrapolation(x, q = 0, n_depths = 4, n_bootstraps = 3, data = meta, split = 'site', cpus = 1),
  hilli   = hill_extrapolation(x, q = 0, incidence = TRUE, groups = 'arm', n_bootstraps = 3, data = meta, split = 'site', cpus = 1),
  core    = core_features(x, 'arm', meta, split = 'site', cpus = 1),
  core1   = core_features(x, data = meta, split = 'site', cpus = 1),
  occ     = core_occupancy(x, data = meta, split = 'site', cpus = 1),
  occg    = core_occupancy(x, 'arm', meta, split = 'site', cpus = 1),
  class   = abundance_classes(x, data = meta, split = 'site', cpus = 1),
  classm  = abundance_classes(x, 'arm', meta, rule = 'mean', split = 'site', cpus = 1),
  power   = permanova_power(dm, 'arm', meta, n_draws = 5, permutations = 19, alpha = 0.1, split = 'site', cpus = 1),
  power2  = alpha_power(cbind(a = v, b = v^2), 'arm', meta, sizes = c(5, 10), split = 'site', cpus = 1),
  vol     = volatility(v, 'subj', 'day', 'arm', meta, n_bootstraps = 5, split = 'site'),
  diffs   = first_differences(v, 'subj', 'day', meta, split = 'site'),
  dists   = first_distances(dm, 'subj', 'day', meta, split = 'site'),
  dysb    = dysbiosis_score(dm, 'arm', 'x', meta, split = 'site'),
  mcorr   = mantel_correlogram(dm, c('lon', 'lat'), meta, n_classes = 4, permutations = 19, split = 'site', cpus = 1),
  phylo   = phylo_signal(x, meta, ~ age, tree, n_classes = 4, permutations = 19, split = 'site', cpus = 1),
  decay   = distance_decay(dm, c('lon', 'lat'), 'arm', meta, permutations = 19, n_draws = 20, split = 'site', cpus = 1),
  neutral = neutral_model(x, data = meta, split = 'site', cpus = 1),
  cohes   = assoc_cohesion(x, n_draws = 3, data = meta, split = 'site', cpus = 1),
  part    = beta_partition(x, data = meta, split = 'site', cpus = 1),
  multi   = beta_partition_multi(x, data = meta, split = 'site', cpus = 1),
  multin  = beta_partition_multi(x, n_sites = 4, n_draws = 5, data = meta, split = 'site', cpus = 1),
  ratio   = stochasticity_ratio(x, 'arm', meta, n_draws = 5, n_bootstraps = 9, split = 'site', cpus = 1),
  ratio1  = stochasticity_ratio(x, data = meta, n_draws = 5, n_bootstraps = 9, split = 'site', cpus = 1),
  assem   = assembly_processes(x, tree, groups = 'arm', data = meta, n_draws = 9, split = 'site', cpus = 1),
  assem1  = assembly_processes(x, tree, data = meta, n_draws = 9, split = 'site', cpus = 1),
  icamp   = icamp(x, tree, groups = 'arm', data = meta, max_distance = 0.9, min_bin_size = 3, n_draws = 9, split = 'site', cpus = 1),
  icamp1  = icamp(x, tree, data = meta, max_distance = 0.9, min_bin_size = 3, n_draws = 9, split = 'site', cpus = 1),
  feast   = feast(x, 'src', meta, environments = TRUE, max_iters = 20, split = 'site', cpus = 1),
  forest  = random_forest(x, 'arm', meta, n_trees = 10, n_folds = 2, split = 'site', cpus = 1),
  forest3 = random_forest(x, 'three', meta, n_trees = 10, n_folds = 2, split = 'site', cpus = 1),
  forestr = random_forest(x, 'age', meta, n_trees = 10, n_folds = 2, split = 'site', cpus = 1),
  coin    = coinertia(x, c('age', 'lon'), meta, permutations = 19, split = 'site', cpus = 1),
  procr   = procrustes_test(dm, jaccard(x), permutations = 19, data = meta, split = 'site', cpus = 1),
  rotate  = procrustes(dm, jaccard(x), data = meta, split = 'site', cpus = 1) ))

# Without groups: one figure of the levels, in place of panels of one bar.
merged <- c('core1 curve', 'core1 scatter', 'ratio1 bar', 'ratio1 box', 'assem1 bar', 'icamp1 bar')
one    <- c('forest roc', 'forest pr', 'forest3 roc', 'forest3 pr', 'coin dotchart', 'procr dotchart', 'multi partition', 'multin partition')
for (id in names(res)) {
  r <- res[[id]]
  expect_true(length(attr(r, '.mieco')$plots) > 0L, info = id)
  for (p in attr(r, '.mieco')$plots) {
    f    <- get(paste0('plot_', p))
    info <- paste(id, p)
    PANEL$last <- NULL
    expect_identical(pages(val <- quiet(f(r))), 1L, info = info)
    expect_identical(val, r, info = info)
    expect_null(ns$PANEL$now, info = info)
    last <- ns$PANEL$last$panels
    if (info %in% c(merged, one)) { expect_null(last, info = info); next }
    expect_identical(names(last), c('gut', 'mouth', 'nose', 'skin'), info = info)
    expect_identical(unname(vapply(last, `[[`, NA, 'ok')), as.data.frame(r, part = 'levels')$tested, info = info)
    # Cells apart, on the page; shared axes the same in each.
    box <- lapply(last, `[[`, 'rect')
    for (i in seq_along(box)) {
      a <- box[[i]]
      expect_true(all(a >= -1e-6 & a <= c(9, 7, 9, 7) + 1e-6), info = info)
      for (j in seq_len(i - 1L)) {
        b <- box[[j]]
        expect_true(min(a[3], b[3]) <= max(a[1], b[1]) + 1e-6 || min(a[4], b[4]) <= max(a[2], b[2]) + 1e-6, info = info)
      }
    }
    kind <- ns$mieco_kind(r)
    usr  <- do.call(rbind, lapply(last, `[[`, 'usr'))
    usr  <- usr[vapply(last, `[[`, NA, 'ok'), , drop = FALSE]
    if (ns$split_axes(kind, p) == 'both' && !id %in% c('part', 'feast'))
      expect_true(all(abs(sweep(usr, 2, usr[1, ])) < 1e-6 * max(abs(usr))), info = info)
    # A small page draws the levels it has room for; one level, an ordinary plot.
    expect_identical(pages(quiet(f(r, shared_axes = 'none')), 4, 4), 1L, info = info)
    expect_identical(pages(quiet(f(r)), 2.6, 2.4), 1L, info = info)
  }
  for (p in attr(r, '.mieco')$plots) expect_identical(pages(quiet(get(paste0('plot_', p))(r, panels = 'gut'))), 1L, info = paste(id, p))
}

# With `groups` they are panels, though every level has one group (the diets of
# cages): a bar each, with the group's name and place. So `one_figure` of the
# schema is without `groups`, whatever the data.
cage <- transform(meta, diet = ifelse(site %in% c('gut', 'mouth'), 'chow', 'fat'))
each <- list(
  assembly            = quiet(assembly_processes(x, tree, groups = 'diet', data = cage, n_draws = 9, split = 'site', cpus = 1)),
  icamp               = quiet(icamp(x, tree, groups = 'diet', data = cage, max_distance = 0.9, min_bin_size = 3, n_draws = 9, split = 'site', cpus = 1)),
  stochasticity_ratio = quiet(stochasticity_ratio(x, 'diet', cage, n_draws = 5, split = 'site', cpus = 1)),
  core_features       = quiet(core_features(x, 'diet', cage, split = 'site')) )
for (k in names(each)) {
  if (k != 'core_features') expect_null(get(paste0('split_merge_mieco_', k), ns)(each[[k]], 'bar'), info = k)   # (The core draws that.)
  expect_identical(SPLIT_ONE_FIGURE[[k]], list(when_null('groups')), info = k)
}
strings <- function (expr) {
  grDevices::pdf(NULL, 9, 7)
  on.exit(grDevices::dev.off())
  grDevices::dev.control('enable')
  force(expr)
  unlist(rapply(lapply(grDevices::recordPlot()[[1]], function (op) as.list(op[[2]])[-1]), as.character, 'character', how = 'list'))
}
for (k in c('assembly', 'icamp')) {
  PANEL$last <- NULL
  w <- strings(quiet(plot_bar(each[[k]])))
  expect_true(length(ns$PANEL$last$panels) == 4L && all(c('chow', 'fat') %in% w) && !'All pairs' %in% w, info = k)
}
expect_true('All pairs' %in% strings(quiet(plot_bar(assembly_processes(x, tree, n_draws = 9, cpus = 1)))))

# The plots that can't show a split name those that can.
bad <- list(core = 'detection', core = 'groups', assem = 'scatter', icamp = 'heatmap', forest = 'bar', forest = 'heatmap')
for (k in seq_along(bad)) {
  e <- tryCatch(get(paste0('plot_', bad[[k]]))(res[[names(bad)[k]]]), error = identity)
  expect_true(inherits(e, 'mieco_split_plot_error') && grepl('split_level(x, "gut")', conditionMessage(e), fixed = TRUE), info = bad[[k]])
}


# What the figures say. ====

w <- words(plot(res$accum))
expect_identical(sum(w == 'Species Accumulation Curve, Split by site'), 1L)
w <- words(plot(res$mcorr))
expect_true(has(w, 'Filled: p <= 0.05') && has(w, "p-values adjusted progressively, by Holm's method within each level"))
expect_true(has(w, 'Not tested: It has one sample, and at least 3'))
w <- words(plot(res$decay))
expect_true(any(grepl('^x: -?[0-9.e-]+, p = .* y: ', w)) && has(w, "each group's slope") && has(w, 'over the 3 levels tested') && !has(w, 'pairs of samples'))
meta$five <- rep_len(letters[1:5], n)
many <- quiet(distance_decay(dm, c('lon', 'lat'), 'five', meta, permutations = 9, compare = FALSE, split = 'site', cpus = 1))
expect_true(has(words(plot(many)), 'of 5 slopes with p <= 0.05'))
w <- words(plot_neutral(res$neutral))
expect_true(any(grepl('^m = [^,]*, R2 = ', w)))
w <- words(plot_partition(res$multi))
expect_true(has(w, 'larger with more samples') && has(w, "No result: 'nose'"))
expect_true(has(words(plot_partition(res$multin, max_panels = 2)), 'Means over 5 draws of 4 samples; the first 2 of 4 levels of site'))
w <- words(plot_roc(res$forest))
expect_true(has(w, "of the class 'y'") && has(w, 'Random Forest ROC, Split by site'))
expect_true(has(words(plot_roc(res$forest3)), 'macro-average') && has(words(plot_pr(res$forest3)), 'micro-average'))
mixed <- meta
mixed$three[site == 'gut'] <- mixed$arm[site == 'gut']
f <- quiet(random_forest(x, 'three', mixed, n_trees = 10, n_folds = 0, split = 'site', cpus = 1))
w <- words(plot_roc(f))
expect_true(has(w, 'average of the classes, or of the second of two') && has(w, 'Out-of-bag'))
w <- words(plot_dotchart(res$coin))
expect_true(has(w, 'RV coefficient of the two tables') && has(w, 'adjusted p') && has(w, 'Not tested: It has one sample'))
none <- coinertia(x, 'age', meta, permutations = 0, split = 'site', cpus = 1)
expect_identical(pages(plot(none)), 1L)
expect_false('null' %in% attr(split_level(none, 'gut'), '.mieco')$plots)
w <- words(plot_scatter(res$coin, 'arm', meta))
expect_true(has(w, 'RV = ') && has(w, 'each panel is an ordination of its own'))
expect_false(has(words(plot_null(res$coin)), 'arbitrary direction'))
for (p in c('panels')) for (r in list(res$multi, res$forest)) {
  f <- get(paste0('plot_', attr(r, '.mieco')$plots[[1]]))
  expect_error(f(r, panels = 'nose'), 'None of these levels has a result to plot')
}

# One figure for levels without groups: titled with the split, a level without
# a result named in the caption; panels again when asked for.
w <- words(plot(res$assem1))
expect_true(has(w, 'Community Assembly Processes, Split by site') && has(w, "No result: 'nose'") && all(c('gut', 'mouth', 'nose', 'skin') %in% w))
expect_true(has(words(plot(res$assem1, max_panels = 2)), 'he first 2 of 4 levels of site'))
expect_error(plot(res$assem1, panels = c('nose')), 'None of these levels has a result to plot')
PANEL$last <- NULL
quiet(plot(res$assem1, shared_axes = 'y'))
expect_identical(length(ns$PANEL$last$panels), 4L)
two <- quiet(assembly_processes(x[c(1:12, 25), ], tree, data = meta[c(1:12, 25), ], n_draws = 9, split = 'site', cpus = 1))
expect_error(ns$plot_split_merged(two, 'bar', identity, 2L, 2L, list()), 'None of these levels has a result to plot')

# A level without counts has a place, and no points.
zero <- x
zero[site == 'nose', ] <- 0
z <- quiet(core_features(zero, data = meta, split = 'site', cpus = 1))
expect_identical(as.data.frame(z, part = 'levels')$tested, c(TRUE, TRUE, FALSE, TRUE))
for (p in c('curve', 'scatter')) expect_true('nose' %in% words(quiet(get(paste0('plot_', p))(z))), info = p)
# The plain plots say what a panel leaves out.
expect_true(has(words(plot_occurrence(split_level(res$class, 'nose'))), '1 sample;'))
expect_true(has(words(plot_occurrence(split_level(res$class, 'gut'))), '12 samples;'))

# Neutral models of several groups: one of them.
g <- quiet(neutral_model(x, 'arm', meta, split = rep(c('a', 'b', 'c'), c(12, 13, 12)), cpus = 1))
expect_error(plot(g), "Each panel shows one group: choose it in `group`, one of 'x', 'y'.", fixed = TRUE)
expect_error(plot(g, group = c('x', 'y')), "`group` must be one of 'x', 'y'.", fixed = TRUE)
expect_error(plot(g, group = 'z'), "`group` must be one of 'x', 'y'.", fixed = TRUE)
expect_error(plot(res$neutral, group = 'x'), '`group` is only for a result made with `groups`')
# A level without it: a panel that says so. (Alone, an error.)
lack <- transform(meta, arm = ifelse(site == 'gut', 'x', arm), stringsAsFactors = FALSE)
g2   <- quiet(neutral_model(x[site != 'nose', ], 'arm', lack[site != 'nose', ], split = 'site', cpus = 1))
w    <- words(plot(g2, group = 'y'))
expect_true(has(w, "Not drawn: it has no samples of the group 'y'.") && sum(grepl('^m = ', w)) == 2L)
expect_identical(words(plot(g2, group = 2)), w)
expect_error(plot(g2, group = 'y', panels = 'gut'), "None of these levels has the group 'y': 'gut'.", fixed = TRUE)
one <- quiet(neutral_model(x[site != 'nose', ], rep(c('u', 'v', 'w'), each = 12), split = site[site != 'nose'], cpus = 1))
expect_identical(pages(plot(one)), 1L)                          # one group in each level: nothing to choose

# Power: each panel its own sample sizes, from 2 to a few or to thousands.
set.seed(2)
val <- rnorm(60); ar <- rep(c('x', 'y'), 30); lv <- rep(c('big', 'small'), each = 30)
val <- val + (ar == 'y') * ifelse(lv == 'big', 3, 0.1)
pw  <- quiet(alpha_power(val, ar, split = lv, test = 'ttest', cpus = 1))
quiet(plot(pw))
usr <- lapply(ns$PANEL$last$panels, `[[`, 'usr')
expect_true(usr$small[2] > 2 * usr$big[2])
expect_equal(usr$small[3:4], usr$big[3:4])
expect_identical(pages(plot(g, group = 'x')), 1L)

# `groups` for all the samples: each panel its own, one colour for each.
for (f in list(function (...) plot_curve(res$rare, ...), function (...) plot_scatter(res$cohes, ...), function (...) plot_scatter(res$part, ...))) {
  w <- words(f(groups = 'arm', data = meta))
  expect_identical(pages(f(groups = 'day', data = meta)), 1L)
  expect_identical(pages(f(groups = meta$arm)), 1L)
  expect_error(f(groups = 1:3), '`groups` has 3 values')
}
ch <- assoc_cohesion(x, n_draws = 3, cpus = 1)
expect_identical(pages(plot_scatter(ch, 'arm', data = meta)), 1L)
expect_identical(pages(plot_scatter(ch, meta$arm)), 1L)
expect_identical(pages(plot_scatter(ch, 'day', data = meta)), 1L)
expect_error(plot_scatter(ch, 1:3), 'must have one value per sample')

# Many sinks: no names under them.
expect_true(has(words(plot(res$feast)), 'S5'))
big <- quiet(feast(x[rep(1:24, 6), ], rep_len(c('a', NA, NA, NA, NA, NA), 144), environments = TRUE, max_iters = 2, split = rep(1:2, 72), cpus = 1))
expect_identical(pages(plot(big), 5, 4), 1L)
expect_identical(pages(plot(res$feast, horiz = TRUE)), 1L)

# The coefficient of a model, as its variable and level.
expect_identical(ns$term_label('dietfibre', list(diet = c('control', 'fibre'))), 'diet = fibre')
expect_identical(ns$term_label('dietfibre:sexm', list(diet = c('control', 'fibre'), sex = c('f', 'm'))), 'diet = fibre:sex = m')
expect_identical(ns$term_label('age', list(diet = 'fibre')), 'age')
expect_identical(ns$term_label('`Body Site`gut', list(`Body Site` = 'gut')), 'Body Site = gut')
expect_identical(ns$da_plot_sub('armb, abundance', TRUE, x = structure(list(covariate = 'armb'), design = structure(1, xlevels = list(arm = c('a', 'b'))))),
                 'arm = b, abundance: 1 of 1 features differentially abundant')


# plot_abundance(): a block of columns per level. ====

r <- plot_abundance(x, data = meta, split = 'site', cpus = 1)
expect_identical(names(r)[8:9], c('level', 'split'))
expect_identical(as.character(r$level), sort(site))
expect_identical(rownames(x)[r$samples], colnames(r$values))
expect_identical(nrow(r$split$levels), 4L)
w <- words(plot_abundance(x, 'arm', meta, split = 'site', annotations = 'three', cpus = 1))
expect_true(has(w, 'Samples by arm, Split by site') && all(c('gut', 'mouth', 'nose', 'skin') %in% w) && sum(w == 'F1') == 1L)
r <- plot_abundance(x, 'arm', meta, split = 'site', cpus = 1)
expect_false(is.unsorted(order(r$level, meta$arm[r$samples])))
# The means of each group within each level; of the levels.
r <- plot_abundance(x, 'arm', meta, group_means = TRUE, split = 'site', cpus = 1)
expect_identical(colnames(r$values), c('x', 'y', 'x', 'y', 'x', 'x', 'y'))
p <- 100 * x / rowSums(x)
expect_equal(r$values['F1', 4], mean(p[site == 'mouth' & meta$arm == 'y', 'F1']))
r <- plot_abundance(x, data = meta, group_means = TRUE, split = 'site', cpus = 1)
expect_identical(colnames(r$values), c('gut', 'mouth', 'nose', 'skin'))
expect_true(has(words(plot_abundance(x, data = meta, group_means = TRUE, split = 'site', cpus = 1)), 'olumns are level means'))
# Some of the levels; samples without one; levels without counts.
r <- plot_abundance(x, data = meta, split = 'site', panels = c('skin', 'gut'), dm = dm, cpus = 1)
expect_identical(sort(unique(as.character(r$level))), c('gut', 'skin'))
expect_true(has(words(plot_abundance(x, data = meta, split = 'site', max_panels = 2, cpus = 1)), 'he first 2 of 4 levels of site'))
gone <- meta
gone$site[1:2] <- NA
expect_warning(r <- plot_abundance(x, data = gone, split = 'site', annotations = meta['age'], dm = dm, cpus = 1), '2 samples with a missing value')
expect_identical(length(r$samples), 35L)
expect_true(all(r$samples > 2L))
expect_true(has(quiet(words(plot_abundance(zero, data = meta, split = 'site', cpus = 1))), "No sample with counts: 'nose'"))
expect_error(quiet(plot_abundance(zero, data = meta, split = 'site', panels = 'nose', cpus = 1)), 'None of these levels has a sample with counts')
expect_error(plot_abundance(x, data = meta, panels = 1), '`panels` is only used with `split`')
expect_error(plot_abundance(x, data = meta, split = 'site', shared_axes = 'x'), 'plot_abundance() draws one figure', fixed = TRUE)
expect_error(plot_abundance(x, data = meta, group_means = TRUE), '`group_means = TRUE` needs `groups`')
expect_error(plot_abundance(x, 'site', meta, split = 'site'), '`split` and `groups` both use')

options(op)
grDevices::dev.off()
