# The small branches of many methods that no method's own file runs: one
# cheap call each, on the probes' data (../schema_probes.r). Singular and
# plural messages, metadata without row names, unnamed tables, drawing
# functions called without a type, results stripped of attributes, and
# formulas given as text.

source('../schema_probes.r', local = TRUE)
fx <- schema_fixtures()
parent.env(fx) <- environment()

err   <- function (expr, msg) expect_error(suppressMessages(suppressWarnings(expr)), msg, fixed = TRUE)
quiet <- function (expr) suppressMessages(suppressWarnings(expr))
warns <- function (expr) {   # the warnings of `expr`
  w <- character(0)
  suppressMessages(withCallingHandlers(expr, warning = function (e) {
    w <<- c(w, conditionMessage(e)); invokeRestart('muffleWarning') }))
  w
}
has  <- function (x, txt) any(grepl(txt, x, fixed = TRUE))
bare <- function (x) {       # the result without its history
  if (is.list(x) && !is.data.frame(x)) for (k in seq_along(x)) if (is.list(x[[k]]) || !is.null(attributes(x[[k]]))) x[[k]] <- bare(x[[k]])
  attr(x, '.mieco') <- NULL
  x
}

local(envir = fx, {

  m0 <- meta; rownames(m0) <- NULL       # rows in the samples' order
  un <- unname(counts)


  # Formulas as text. ====

  expect_equal(bare(cca(counts, '~ grp', meta)), bare(cca(counts, ~ grp, meta)))
  expect_equal(bare(rda(counts, '~ grp', meta)), bare(rda(counts, ~ grp, meta)))
  expect_equal(bare(capscale(dm, '~ grp', meta)), bare(capscale(dm, ~ grp, meta)))
  expect_equal(bare(dbrda(dm, '~ grp', meta)), bare(dbrda(dm, ~ grp, meta)))
  err(da_formula_groups('~ grp +', 'da_ttest', cols = names(meta)), '`formula` must be a formula, such as `~ status`.')
  err(formula_random(~ x + (1 + 1 | subj), slopes = TRUE), 'has none.')
  err(formula_random(~ x + (x + day | subj), slopes = TRUE), 'has 2 variables.')
  rs <- formula_random(~ x + (day | subj), slopes = TRUE)
  rs$env <- NULL
  expect_identical(nrow(random_slope_z(rs, meta)$Z), 20L)
  err(da_lm(counts, ~ grp, meta, groups = 'grp', term = 'grp'), 'Give `term` (with `formula`) or `groups` (alone), not both.')
  err(da_lm(counts, data = meta, term = 'grp'), '`term` names a term of `formula`.')


  # Metadata without row names. ====

  expect_identical(bare(core_features(counts, 'grp', m0)), bare(core_features(counts, 'grp', meta)))
  expect_identical(bare(species_accumulation(counts, groups = 'grp', data = m0)), bare(species_accumulation(counts, groups = 'grp', data = meta)))
  expect_identical(bare(species_accumulation(counts, groups = factor(meta$grp, c('a', 'b', 'c')))), bare(species_accumulation(counts, groups = meta$grp)))
  expect_identical(splsda_data_rows(m0, 20L, rownames(counts)), 1:20)


  # Missing and non-finite values, with and without names. ====

  mna <- meta; mna$x[2] <- NA; mna$grp[3:4] <- NA; mna$subj[5] <- NA
  err(envfit(ord, strata = rep(NA, 20), data = meta), 'Every sample has a missing value (NA) in `strata`')
  uo <- unclass(ord); dimnames(uo) <- NULL
  expect_true(has(warns(envfit(uo, data.frame(x = mna$x), permutations = 9)), 'NA'))
  err(qmp_scale(un, mna$x + 1), '`load` has missing values (NA) for 1 sample: ')
  err(qmp_scale(counts, replace(meta$x + 1, 2:3, 0)), 'is not for 2 samples')
  err(qmp_scale(counts, replace(meta$x + 1, 2, 0)), "is not for 1 sample: 'S2'")
  err(moran_i(replace(meta$x, 2, NA), dm), 'has missing values (NA) for 1 sample: ')
  err(moran_i('grp2', dm, transform(meta, grp2 = mna$x)), 'has missing values')
  err(mrm_values_dist(c(1, NA, 3), 'x', 3L), "Term 'x' must not contain NA")
  err(mantel_coords(data.frame(lat = c(1, Inf))), 'must not contain NA, NaN, or infinite values.')
  err(first_distances(dm, mna$subj, meta$day), "for 1 sample: 'S5'")
  err(first_distances(dm, 'grp', 'day', mna), "for 2 samples: 'S3', 'S4'")
  ud <- dm; attr(ud, 'Labels') <- NULL
  err(first_distances(ud, mna$subj, meta$day), "for 1 sample: '5'")
  err(volatility(shan, rep(NA, 20), meta$day), 'Every sample has a missing value (NA) in `subjects`')
  mall <- transform(meta, subj = NA, day = NA)
  err(volatility(shan, 'subj', 'day', data = mall), "Every sample has a missing value (NA) in `data` columns 'subj', 'day'")
  err(volatility(shan, 'subj', data = meta), '`states` is required')
  err(test_groups('grp', mna, 20L, rownames(counts)), "Missing values (NA) in `data` column 'grp'.")
  err(test_groups(mna$grp, meta, 20L, rownames(counts)), '`groups` must not contain NAs.')
  err(rarefy(-counts, coverage = 0.9), 'negative')
  err(qmp_scale(counts, mna$x + 1), "`load` has missing values (NA) for 1 sample: 'S2'")
  err(moran_i(mna$x[1:20], ud), 'has missing values (NA) for 1 sample: ')
  err(moran_i(replace(meta$x, 2:3, NA), dm), 'has missing values (NA) for 2 samples: ')


  # One sample, or several, in a message. ====

  dep <- rowSums(counts); dep[1:3] <- dep[1:3] + 1L
  expect_true(has(warns(rarefy(counts, depth = dep, warn = TRUE)), '3 samples have fewer observations than their `depth` and will be'))
  y <- cbind(a = shan, b = shan); y[1:4, 1] <- NA; y[1, 2] <- NA
  w <- warns(subject_summary(y, 'subj', 'day', meta))
  expect_true(has(w, "1 sample with a missing or non-finite value (NA, NaN, or Inf) was left out of its subject's summary."))
  expect_true(has(w, "4 samples with a missing or non-finite value (NA, NaN, or Inf) were left out of their subjects' summary."))
  expect_true(has(w, "1 subject has too few values for `measure = 'mean'` (no values)"))
  y[2:3, 1] <- NA; y[4, 1] <- 1
  expect_true(has(warns(subject_summary(y, 'subj', 'day', meta, measure = 'slope')), 'it needs two or more time points'))
  ml <- meta; ml$l <- as.list(1:20)
  expect_false('l' %in% names(subject_summary(shan, 'subj', 'day', ml)))
  d0 <- structure(c(1, Inf, Inf), Size = 3L, class = 'dist')
  err(bhattacharyya_finite(d0), "distance is infinite (and 1 more pairs)")
  attr(d0, 'Labels') <- c('a', 'b', 'c'); d0[3] <- 1
  err(bhattacharyya_finite(d0), "Samples 'a', 'c' share no feature")
  err(dist_finite_check(structure(c(NaN, NaN, 1), Size = 3L, class = 'dist')), '2 distances are not finite')
  k1 <- counts; k1[, 1] <- 3L
  expect_true(has(warns(assoc_spearman(k1, norm = 'none')), 'The correlations of 1 feature are NA'))
  k1[, 2] <- 4L
  expect_true(has(warns(assoc_spearman(k1, norm = 'none')), 'The correlations of 2 features are NA'))
  err(assoc_spearman(counts[1:2, ]), '`counts` must have at least 3 samples to correlate')
  err(assoc_spearman(counts, permutations = 9, strata = c('a', 'b', rep(NA, 18))), 'at least 3 samples with a stratum')
  err(species_accumulation(counts, 'random', permutations = matrix(0L, 0, 20)), '`permutations` must be')
  expect_identical(cld_list(letters[1:8]), 'a, b, c, d, e, and 3 more')


  # Limits, choices and settings. ====

  err(check_limits(5, 'conf_level', 'alpha_ttest'), 'less than 1')
  err(check_limits(5, 'coverage', 'rarefy'), 'greater than 0 and at most 1')
  e <- new.env(); makeActiveBinding('pairs', function () stop('no'), e)
  e$counts <- counts; e$margin <- 1L
  err(validate_pairs(e), '`pairs` could not be evaluated')
  expect_null(norm_arg_id(NULL))
  expect_identical(norm_arg_id('philr'), 'philr')
  expect_identical(norm_step_label('philr'), 'the PhILR transform')
  err(pacmap(dm, n_neighbors = 1, fp_ratio = 0.1), 'would get no further pairs.')
  err(pacmap(dm, n_neighbors = 0), '`n_neighbors`')
  expect_identical(gradient_colors(NULL, default = c('red', 'blue')), gradient_colors(c('red', 'blue')))
  expect_identical(length(gradient_colors(NULL, 5)), 5L)
  expect_identical(fr_total_keep(1:3, 0), rep(TRUE, 3))
  expect_identical(fr_text(0, Inf), '> 0 in every sample')
  expect_identical(fr_text(0, Inf, 5), '> 0 in every sample (5 of 5)')
  err(surface_spec(5, 'tp', NA, FALSE, TRUE), '`fx` must be TRUE or FALSE, or one for each axis.')
  err(ord_surface(ord, 'g3', meta), 'must be numeric (or logical)')
  err(ord_surface(ord, 'z', transform(meta, z = Inf)), 'has infinite values')
  o2 <- uo[, 1:2]; o2[, 1] <- NA
  err(ord_surface(o2, meta$x), 'Every sample has a missing value (NA) in `ord`')


  # Results without some of their attributes, and prints. ====

  expect_identical(test_title(structure(list(), class = 'mieco', .mieco = list(kind = 'permanova'))), 'permanova')
  expect_identical(test_title(structure(list(), class = 'mieco', .mieco = list())), 'Permutation test')
  p0 <- permanova(dm, 'grp', meta, permutations = 0)
  err(test_plot_null(p0), 'There are no permutations to plot')
  expect_null(print_df_label(structure(data.frame(a = 1), class = c('mieco', 'data.frame'), .mieco = list(kind = 'ancombc'))))
  for (r in list(species_accumulation(counts), species_pool(counts), species_pool_accumulation(counts, permutations = 5)))
    expect_true(length(capture.output(print(r))) > 2)
  expect_identical(length(network_random_label(structure(list(), class = 'mieco', .mieco = list(kind = 'zz')))), 1L)
  expect_identical(log_ratio_plain(1:3), 1:3)
  mr <- mantel_regression(dm, x = meta$x, permutations = 9)
  expect_identical(rownames(as.data.frame(mr, row.names = c('u', 'v'))), c('u', 'v'))
  err(cld_alpha_tests(structure(data.frame(), method = 'alpha_kruskal'), NULL, 0.05), 'run alpha_kruskal() with `pairwise = TRUE`.')
  err(cld_alpha_tests(structure(data.frame(), method = 'alpha_wilcoxon'), NULL, 0.05), 'with `pairwise = TRUE` or on two groups.')
  pd <- data.frame(k = factor(c('u', 'u', 'u')), group1 = c('a', 'a', 'b'), group2 = c('b', 'c', 'c'), p_value = c(0.01, 0.5, 0.01))
  expect_identical(cld_table_tests(pd, 'k', 'p_value', 0.05)[[1]]$keys$k, 'u')


  # Letters of comparisons: pairs that no column still holds together,
  # and a letter only one group has. ====

  set.seed(3)
  for (i in 1:20) {
    D <- matrix(stats::runif(49) < 0.6, 7); D[lower.tri(D)] <- t(D)[lower.tri(D)]; diag(D) <- FALSE
    M <- cld_matrix(D)
    expect_identical(M %*% t(M) == 0, D, info = i)   # no letter in common = they differ
  }
  expect_identical(cld_absorb(matrix(TRUE, 2, 1)), matrix(TRUE, 2, 1))
  D <- matrix(FALSE, 7, 7)
  D[cbind(c(1, 2, 3, 5), c(4, 3, 4, 7))] <- TRUE
  D <- D | t(D)
  M <- cld_matrix(D)
  expect_identical(M %*% t(M) == 0, D)


  # Methods' options. ====

  m3 <- quiet(maaslin3(cz, ~ grp, meta, median_comparison_prevalence = TRUE, n_draws = 50L, cpus = 1L))
  expect_true(is_mieco(m3, 'maaslin3'))
  tab <- list(coef = matrix(1:4 / 4, 2), se = matrix(1, 2, 2), p = cbind(NA_real_, c(0.99, 0.99)), null = matrix(0, 2, 2),
              error = cbind(c('no fit', 'no fit'), NA_character_))
  expect_true(all(is.na(m3_median(tab, matrix(1, 2, 2), 0, FALSE, 10L, 0L, 0L, NULL, c('u', 'v'), 1L)$median)))
  mo <- mirkat(dm, 'x', meta, p_method = 'moment')
  expect_true(mo$p_value > 0 && mo$p_value < 1)
  l1 <- lefse(xd, g12, subgroups = rep(c('u', 'v'), 6), same_subgroups = TRUE, n_bootstraps = 5L, cpus = 1L)
  expect_true(is_mieco(l1, 'lefse'))
  err(cross_assoc(counts, shan, given = replace(meta$x, 1:10, NA), permutations = 9, strata = replace(meta$g3, 11:20, NA)), 'Every sample has a missing value (NA) in `given` or `strata`')
  err(cross_assoc(counts, shan, permutations = 9, strata = rep(NA, 20)), 'Every sample has a missing value (NA) in `given` or `strata`')
  expect_true(has(warns(cross_assoc(counts, shan, given = mna$x, permutations = 9, strata = replace(meta$g3, 3, NA))), '`given` and `strata`'))
  err(cross_x(matrix(0, 0, 0), 1L, 'none', NULL, 1L), '`x` must be a valid numeric matrix')
  err(cross_x(counts, 3L, 'none', NULL, 1L), '`margin`')
  err(cross_x(-counts, 1L, 'log', NULL, 1L), '`x`')
  err(cross_x(cz, 1L, 'log', -1, 1L), '`pseudocount`')
  err(bioenv(dm, transform(meta, z = x - 0.5), ~ log(z) + day), 'NA')
  expect_equal(bare(quiet(forward_select(dm, data = meta[, c('grp', 'x')], permutations = 9, alpha = 1))),
               bare(quiet(forward_select(dm, ~ grp + x, meta, permutations = 9, alpha = 1))))
  expect_true(is_mieco(quiet(forward_select(cz, data = meta[, c('grp', 'x')], norm = 'log', permutations = 9, alpha = 1))))
  expect_true(is_mieco(quiet(forward_select(counts, data = meta[, c('grp', 'x')], norm = 'log', permutations = 9, alpha = 1))))
  expect_true(is_mieco(quiet(principal_response_curves(cz, meta$grp, meta$g3, norm = 'log', permutations = 9))))
  expect_true(is_mieco(quiet(principal_response_curves(counts, meta$grp, meta$g3, norm = 'log', permutations = 9))))
  sb <- quiet(secom_pearson(counts, n_splits = 2L, bias_counts = nc, cpus = 1L))
  expect_equal(bare(quiet(secom_pearson(counts, n_splits = 2L, bias_counts = nc[20:1, ], cpus = 1L))), bare(sb))
  expect_equal(bare(quiet(secom_pearson(t(counts), n_splits = 2L, bias_counts = t(nc[20:1, ]), margin = 2L, cpus = 1L))), bare(sb))
  pn <- quiet(assoc_network_compare(net, net2, permutations = 9L, counts = counts[, 1:10], groups = rep(1:2, 10), cpus = 1L))
  expect_equal(bare(quiet(assoc_network_compare(net, net2, permutations = 9L, counts = counts[, 1:10], groups = factor(rep(1:2, 10), 1:3), cpus = 1L))), bare(pn))
  sp1 <- counts; sp1[, 1] <- 0L; sp1[1:2, 1] <- 5L
  ct <- quiet(conqur_tune(sp1, 'grp', data = meta, prevalence = c(0, 0.2, 1), quantile_type = 'standard', taus = c(0.25, 0.5, 0.75), cpus = 1L))
  expect_true(is_mieco(ct))
  en <- quiet(elastic_net(counts, 'x', meta, n_folds = 3, cpus = 1L))
  expect_true(has(warns(predict(en, counts[, -1])), "1 of the fit's 12 features is not in `counts`"))
  expect_true(has(warns(predict(en, counts[, -(1:2)])), "2 of the fit's 12 features are not in `counts`"))
  sl <- splsda(counts, 'grp', meta, n_features = 4)
  s2 <- splsda(counts, 'grp', meta, n_features = 4, scale = FALSE)
  expect_equal(as.vector(predict(s2, counts, type = 'scores')), as.vector(unclass(s2)), tolerance = 1e-6)
  expect_true(has(warns(splsda(counts, 'grp', meta, n_features = 4, max_iters = 1, tol = 1e-15)), 'components 1, 2 did not converge'))
  expect_true(has(warns(splsda(counts, 'grp', meta, n_features = 4, n_axes = 1, max_iters = 1, tol = 1e-15)), 'component 1 did not converge'))
  lo <- quiet(splsda_tune(counts[7:14, ], meta$grp[7:14], n_features = 2, n_axes = 1, n_folds = 8, n_repeats = 1))
  expect_true(has(capture.output(print(lo)), 'sPLS-DA tuning: 1 component, 8 folds, 1 repeat;'))
  ff <- quiet(filter_features(un, prevalence = 30, other = TRUE))
  expect_identical(dim(ff), c(20L, 1L))
  # A threshold that drops some features, of named and unnamed tables.
  cut <- stats::median(colSums(counts)) + 0.5
  for (x in list(counts, un)) for (other in c(TRUE, FALSE)) {
    fd <- filter_features(x, total = cut, other = other)
    if (requireNamespace('slam', quietly = TRUE)) {
      fs <- filter_features(slam::as.simple_triplet_matrix(x), total = cut, other = other)
      expect_equal(as.vector(as.matrix(fs)), as.vector(fd))
      expect_identical(colnames(fs), colnames(fd))
    }
    if (requireNamespace('Matrix', quietly = TRUE)) {
      fm <- filter_features(Matrix::Matrix(x * 1, sparse = FALSE), total = cut, other = other)
      expect_equal(as.vector(as.matrix(fm)), as.vector(fd))
      expect_identical(colnames(fm), colnames(fd))
    }
  }
  if (requireNamespace('Matrix', quietly = TRUE)) {
    expect_true(is_mieco(quiet(feature_volatility(Matrix::Matrix(un * 1, sparse = TRUE), 'subj', 'day', 'grp', m0, n_trees = 10L, n_bootstraps = 20L, cpus = 1L))))
  }
  expect_true(is_mieco(quiet(feature_volatility(t(counts), 'subj', 'day', 'grp', meta, margin = 2L, n_trees = 10L, n_bootstraps = 20L, cpus = 1L))))
  rb <- structure(list(counts = t(ec), tree = tree, metadata = data.frame(ox = c(5, 6, 8, 1), row.names = rownames(ec))), class = 'rbiom')
  expect_true(is_mieco(quiet(phylo_signal(rb, n_classes = 3, permutations = 9, cpus = 1L)), 'phylo_signal'))
  err(varpart_sets(list(a = 'x', 'y')), '`sets` must name every set.')
  expect_identical(new_mieco_test('mrpp', 'T', c(A = 1), 0.5, 1, 1, 5, perm = 1)$p_value, 0.5)


  # decontam() by batch, and its frequency plot. ====

  err(decontam(counts, conc, batch = mna$grp), "is missing (NA) for")
  err(decontam(un, conc, batch = mna$grp), "is missing (NA) for")
  grDevices::pdf(NULL)
  expect_silent(plot_frequency(counts, 'F1', conc, neg))
  expect_silent(plot_frequency(t(un), 1:2, conc, margin = 2L, norm = 'none', log = FALSE))
  grDevices::dev.off()


  # Plots. ====

  grDevices::pdf(NULL)

  ac <- abundance_classes(counts, cpus = 1L)
  expect_identical(abundance_classes_label(structure(ac, abundant = NULL)), mieco_title(ac))
  expect_silent(plot(quiet(abundance_classes(counts, groups = rep(c('a', 'b'), c(1, 19))))))
  expect_identical(ac_pct_ticks(c(-0.5, -0.4), 0.35)$labels, '35%')
  ap <- quiet(assoc_pairs(assoc, threshold = 0))
  expect_silent(plot(ap, n_pairs = 2))
  expect_silent(plot(structure(ap[1, ], alpha = 0.05, p_adjust = 'BH')))
  co <- assoc_cohesion(counts, n_draws = 5L, cpus = 1L)
  attr(co, 'connectedness') <- NULL
  expect_silent(plot(co))
  bp <- beta_partition(counts, cpus = 1L)
  expect_silent(plot(bp, groups = meta$g3))
  expect_silent(plot(bp, groups = 'day', data = meta))
  cf <- core_features(counts, 'grp', meta)
  expect_silent(plot_mieco_core_features(cf))
  expect_silent(plot_mieco_core_features(core_features(counts)))
  hc <- bray(counts, clust = 'average')
  expect_silent(plot(hc, groups = 'x', data = meta))
  err(plot_mieco_dist(assoc, type = 'curve'), 'plot_curve() cannot draw a result of sparcc()')
  graphics::plot(1)
  expect_silent(decay_density(c(1, 1, 1), c(1, 1, 1), FALSE))
  expect_silent(plot(nv <- assoc_network_vulnerability(net, cpus = 1L)))
  nv$vulnerability <- NA_real_
  err(plot(nv), 'No feature has a vulnerability')
  rob <- quiet(assoc_network_robustness(net, weighted = FALSE, n_draws = 5L, cpus = 1L))
  expect_silent(plot(rob, sub = 'Mine'))
  expect_silent(plot(rob, ann = FALSE))
  sf <- function (...) shared_features(counts, ...)
  expect_silent(plot_mieco_shared_features(sf('grp', meta)))
  expect_silent(plot_mieco_shared_features(sf('g3', meta)))
  is_ <- indicator_species(cz, 'grp', meta, permutations = 29, cpus = 1L)
  err(plot_mieco_indicator_species(is_, n_features = 0), '`n_features` must be at least 1.')
  # A clade whose name is longer than its arc gets a code in the key.
  tx <- cbind(Kingdom = 'k', Phylum = rep(c('A phylum with quite a long name, longer than its arc', 'p2', 'p3'), c(3, 13, 14)),
              Genus = paste0('g', 1:30))
  rownames(tx) <- colnames(xd)
  lt <- lefse(xd, g12, taxonomy = tx, n_bootstraps = 5L, cpus = 1L)
  grDevices::pdf(NULL, width = 5, height = 4)
  expect_silent(plot_tree(lt))
  grDevices::dev.off()
  err(plot_mieco_lefse(l1, n_features = 0), '`n_features` must be at least 1.')
  et <- quiet(enterotype(counts, n_types = 2:3, cpus = 1L))
  err(plot_mieco_types(et, n_features = 0), '`n_features` must be at least 1.')
  attr(et, '.mieco')$title <- NULL
  expect_true(length(capture.output(print(et))) > 1)
  sa <- species_accumulation(counts)
  expect_silent(plot_mieco_species_accumulation(sa))
  expect_silent(plot_mieco_species_accumulation(sa, type = 'curve'))
  ses <- quiet(mpd_ses(ec, tree, n_draws = 9L, cpus = 1L))
  expect_silent(plot(ses, sub = 'Mine'))

  # An ordination's one-axis strips by a numeric variable, its arrows as a
  # data frame or unnamed, and the centroids of non-syntactic columns.
  o1 <- pcoa(dm, n_axes = 1)
  expect_silent(plot(o1, 'x', meta, legend = 'bottom'))
  expect_silent(plot(o1, 'x', meta))
  ar <- matrix(1:4 / 4, 2)
  expect_identical(dim(ord_plot_arrows(data.frame(PCoA1 = 1:3, PCoA2 = 3:1), ord, 1:2)), 3:2)
  expect_identical(rownames(ord_plot_arrows(ar, ord, 1:2)), c('1', '2'))
  expect_identical(ord_formula_vars(ord), NULL)
  h <- function (f) ord_formula_vars(structure(1, .mieco = list(history = list(list(args = list(formula = f))))))
  expect_identical(h('Body Site'), 'Body Site')
  expect_identical(h('~ a + b'), c('a', 'b'))
  gb <- list(f = factor(c('u', 'v')), title = 'Body Site')
  expect_identical(ord_centroid_labels(c('`Body Site`u', '`Body Site`v'), gb, list(pal = 1:2))$labels, c('u', 'v'))

  # da_lm()'s F-tests: a term by its bare name, one named by `term`; the
  # effect's name without a log base.
  bs <- meta; bs[['Body Site']] <- bs$grp
  df <- quiet(da_lm(counts, ~ `Body Site` + x, bs, by = 'margin', cpus = 1L))
  expect_silent(plot(df, covariate = 'Body Site'))
  expect_silent(plot(df))
  expect_silent(plot(quiet(da_lm(counts, ~ `Body Site` + x, bs, term = 'x', by = 'margin', cpus = 1L))))
  err(da_need_coef(df, 'This'), 'has F-tests')
  err(da_need_coef(quiet(da_lm(counts, ~ grp + x, meta, by = 'margin', statistic = 'lrt', cpus = 1L)), 'This'), 'has tests of whole terms')
  expect_identical(da_table_effect_label(structure(1, effect_name = 'W')), 'Effect (W)')
  expect_identical(da_table_effect_label(1), 'Effect')
  # The log base of a result that lost it: its method's.
  lb <- function (x) { attr(x, 'log_base') <- NULL; attr(da_table(x), 'log_base') }
  expect_identical(lb(fit), exp(1))
  expect_identical(lb(quiet(linda(counts, ~ grp, meta, cpus = 1L))), 2)
  expect_identical(lb(quiet(da_ttest(counts, 'grp', meta, cpus = 1L))), NA_real_)

  grDevices::dev.off()

})
