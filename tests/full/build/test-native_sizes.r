# Numbers that size memory, or say how often a loop goes round, have an upper bound that
# is checked before anything else (COUNT_LIMITS, R/validate.r, which has the rule;
# plans/core_call.md, "Family B11, as built"): in R by mieco_begin(), in the core by
# mi_frame_begin(). `phylo_signal(n_classes = 3e9)` asked for 22 GB, which Linux refuses;
# Windows granted it, and R was gone. Whether memory that is refused is an error, wherever a
# function asks for it, is tested without R (test_core.c, starved_call()).

# The core's table is R's.
own  <- native_call('.registries')$counts
fns  <- sort(getNamespaceExports('mieco'), method = 'radix')
fns  <- fns[vapply(fns, function (fn) is.function(getExportedValue('mieco', fn)), NA) & !startsWith(fns, 'plot_')]
here <- do.call(rbind, lapply(fns, function (fn) do.call(rbind, lapply(intersect(names(formals(get(fn))), COUNT_ARGS), function (nm)
  if (!is.null(m <- count_limit(fn, nm))) data.frame(fn = fn, arg = nm, most = m, stringsAsFactors = FALSE)))))
expect_identical(own$fn, here$fn)
expect_identical(own$arg, here$arg)
expect_identical(own$most, as.double(here$most))
expect_true(nrow(here) > 100L)

# Each is an input error of that argument, with the same words, above its bound, in every
# function that is native and in R: before the function finds that it has nothing else.
native <- native_functions()
says   <- function (r, arg, most) identical(r$error[[1L]], 'mieco_input_error') && identical(r$arg, arg) &&
  identical(r$message, sprintf('`%s` must be at most %s.', arg, format(most, big.mark = ',', scientific = FALSE)))
for (i in seq_len(nrow(here))) {
  fn <- here$fn[[i]]; arg <- here$arg[[i]]; most <- here$most[[i]]
  for (x in list(most + 1, 3e9, c(1, 1e300))) {
    a <- stats::setNames(list(x), arg)
    expect_true(says(call_outcome(do.call(fn, a)), arg, most), info = paste('R', fn, arg, x[[1L]]))
    if (fn %in% native) expect_true(says(call_outcome(do.call(native_call, c(list(fn), a))), arg, most), info = paste('core', fn, arg, x[[1L]]))
  }
  # The bound itself is allowed; what is no finite number is the function's to refuse.
  for (x in list(most, Inf, NaN, 'a')) {
    a <- stats::setNames(list(x), arg)
    expect_false(says(call_outcome(do.call(fn, a)), arg, most), info = paste('R', fn, arg, x))
    if (fn %in% native) expect_false(says(call_outcome(do.call(native_call, c(list(fn), a))), arg, most), info = paste('core', fn, arg, x))
  }
}
# Those that go through a wrapper's `...`, and the levels of a split.
X <- matrix(1:40, 8, 5)
expect_error(count_ord(X, 'rpca', max_iters = 3e9), '`max_iters` must be at most 1,000,000.', fixed = TRUE)
expect_error(da_test(X, 'corncob', rep(1:2, 4), n_draws = 3e9), '`n_draws` must be at most 10,000,000.', fixed = TRUE)
expect_error(dist_test(bray(X), 'permanova', rep(1:2, 4), permutations = 3e9), '`permutations` must be at most 100,000,000.', fixed = TRUE)
expect_error(nmds(bray(X), n_starts = 1001, split = rep(1:2, 4)), '`n_starts` must be at most 1,000.', fixed = TRUE)
# (A matrix of permutations has samples' numbers, not a count.)
expect_silent(permanova(bray(X), rep(1:2, 4), permutations = rbind(1:8, 8:1)))

# Every other number that a native function takes is here, with why it needs none: a new
# argument belongs in one of the two lists.
BY_DATA <- c(            # More than there are samples, features, groups or reads is an error, or is that many.
  'axes', 'level', 'n', 'n_axes', 'n_sites', 'n_neighbors', 'n_orthogonal', 'max_pcoa_axes', 'max_exclusions', 'n_folds', 'combinations', 'depth', 'depths', 'max_depth', 'sink_depth', 'fp_ratio', 'mn_ratio', 'max_features', 'max_order', 'min_order', 'max_rank', 'max_vars', 'max_samples', 'min_samples_leaf', 'min_samples_split', 'min_split', 'min_bin_size',
  'labels', 'min_controls', 'min_depth', 'min_replicates', 'min_samples', 'min_sites', 'min_subgroup', 'n_features', 'n_feature_groups', 'n_shrink_features', 'n_test_samples', 'n_types', 'nodes', 'pairs', 'perplexity', 'rfe_folds', 'rfe_step', 'subsample_size', 'seed', 'cpus', 'margin' )
MEASURES <- c(           # A threshold, a weight, a rate: it is compared, or computed with.
  'alpha1', 'alpha2', 'at', 'bandwidth', 'baseline', 'beta', 'breaks', 'cutoff', 'decay', 'detection', 'detections', 'early_exaggeration', 'effect_size', 'epsilon', 'eta', 'exclusion_threshold', 'gini_tolerance', 'increase', 'lambda', 'limits', 'lda_threshold', 'learning_rate', 'lfc_threshold', 'load_sd',
  'local_connectivity', 'max_bias_corr', 'max_distance', 'median_comparison_abundance_threshold', 'median_comparison_prevalence_threshold', 'min_abundance', 'min_dist', 'min_feature_count', 'min_sample_count', 'min_variance', 'mu', 'nti_threshold', 'nu', 'pch', 'power', 'prevalence', 'prevalences', 'prior', 'pseudocount', 'q',
  'radius', 'rc_threshold', 'repulsion_strength', 'resources', 'role_cutoffs', 'scale_sd', 'sensitivity', 'spread', 't', 'threshold', 'tol', 'total', 'totals' )
open <- unlist(lapply(native, function (fn) lapply(mieco_schema(fn)$params, function (p)
  if (any(c(p$type, unlist(p$forms)) %in% c('integer', 'number')) && is.null(p[['max']]) && !p$name %in% c(BY_DATA, MEASURES)) paste0(fn, '$', p$name))))
expect_identical(open, NULL)
