# feature_volatility(): q2-longitudinal's feature-volatility pipeline.
# Ported from q2-longitudinal 2026.10.0 (feature_volatility(),
# plot_feature_volatility(), _importance_filtering() and
# _summarize_feature_stats()) and q2-sample-classifier 2026.10.0
# (regress_samples(): split_table(), fit_regressor(), the accuracy of the
# held-out samples' predictions), with its recursive feature elimination
# (_rfecv_feature_selection()). The random forest is random_forest()'s
# (src/core/random_forest.c: scikit-learn 1.9.1), the recursive feature
# elimination is scikit-learn's RFECV (rf_rfe() in R/random_forest.r), and
# the train/test split is scikit-learn's train_test_split() (ShuffleSplit)
# with PCG draws (scikit-learn: BSD-3, Copyright (c) 2007-2026 The
# scikit-learn developers; see inst/COPYRIGHTS).
#
# BSD 3-Clause License
#
# Copyright (c) 2017-2026, QIIME 2 development team.
# All rights reserved.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
#
# * Redistributions of source code must retain the above copyright notice, this
#   list of conditions and the following disclaimer.
#
# * Redistributions in binary form must reproduce the above copyright notice,
#   this list of conditions and the following disclaimer in the documentation
#   and/or other materials provided with the distribution.
#
# * Neither the name of the copyright holder nor the names of its
#   contributors may be used to endorse or promote products derived from
#   this software without specific prior written permission.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
# AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
# IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
# DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
# FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
# DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
# SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
# CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
# OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
# OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
#
# From R/feature_volatility.r, for the tests alone: README.md, here.

# The same, with the internals the tests need:
#   numpy_random_state   NULL, or an integer: split and grow as
#                        q2-sample-classifier does with that random_state
#                        (numpy's RandomState permutation, scikit-learn's
#                        tree seeds) instead of PCG.
#   sparse               As random_forest_details()'s.
# Returns the result with `split`: list(train, test), sample positions in
# the order drawn.
feature_volatility_details <- function (
    counts, subjects, states, groups = NULL, data = NULL,
    n_features = 100L, test_size = 0.2, rfe = FALSE, rfe_step = 0.05,
    rfe_folds = 'auto', importance = 'impurity',
    margin = 1L, norm = 'percent', pseudocount = 'auto', n_trees = 100L,
    conf_level = 0.95, n_bootstraps = 1000L, seed = 0L, cpus = n_cpus(),
    ..., numpy_random_state = NULL, sparse = NULL ) {

  if (missing(subjects)) subjects <- NULL
  if (missing(states))   states   <- NULL
  fv_run(environment(), list(...), numpy_random_state = numpy_random_state,
         sparse = sparse, details = TRUE)
}

# The forest settings that `...` may give.
FV_FOREST_ARGS <- c(
  'max_features', 'min_samples_leaf', 'min_samples_split', 'max_depth',
  'criterion', 'max_samples', 'n_folds', 'keep_forest' )

fv_run <- function (env, dots, numpy_random_state = NULL, sparse = NULL, details = FALSE) {

  # Samples with a missing subject, state or group are left out
  # (?mieco_missing): feature_volatility() pairs no samples.
  na_rule(env, 'counts', c('subjects', 'states', 'groups'))

  # The forest's own arguments, before validation changes them.
  rf <- mget(c('counts', 'margin', 'norm', 'pseudocount', 'n_trees', 'importance',
               'seed', 'cpus'), envir = env)

  with(env, {
    validate_counts()
    validate_margin()
    validate_seed()
    validate_cpus()
  })
  counts <- env$counts; margin <- env$margin; seed <- env$seed; cpus <- env$cpus

  if (length(dots)) {
    nm <- names(dots)
    if (is.null(nm) || any(!nzchar(nm)))
      stop_input('Arguments in `...` must be named: they are settings of the forest.')
    bad <- setdiff(nm, FV_FOREST_ARGS)
    if (length(bad))
      stop_input('Unknown argument', if (length(bad) > 1) 's', ' ', name_list(bad),
           '. `...` takes these settings of random_forest(): ',
           paste0('`', FV_FOREST_ARGS, '`', collapse = ', '), '.')
    if (anyDuplicated(nm))
      stop_input('Arguments in `...` must not be repeated.')
  }

  n_features <- env$n_features
  if (!is.numeric(n_features) || length(n_features) != 1 || is.na(n_features) ||
      n_features < 1 || (is.finite(n_features) && n_features != floor(n_features)))
    stop_input('`n_features` must be a whole number, at least 1, or `Inf`.', arg = 'n_features')

  test_size <- env$test_size
  if (!is.numeric(test_size) || length(test_size) != 1 || is.na(test_size) ||
      test_size < 0 || test_size >= 1)
    stop_input('`test_size` must be a number from 0 up to (not including) 1.', arg = 'test_size')

  rfe <- env$rfe
  if (!is.logical(rfe) || length(rfe) != 1 || is.na(rfe))
    stop_input('`rfe` must be TRUE or FALSE.', arg = 'rfe')
  rfe_step <- env$rfe_step
  if (!is.numeric(rfe_step) || length(rfe_step) != 1 || !is.finite(rfe_step) || rfe_step <= 0 ||
      (rfe_step >= 1 && rfe_step != floor(rfe_step)))
    stop_input('`rfe_step` must be a fraction below 1 or a whole number of features.', arg = 'rfe_step')
  rfe_folds <- env$rfe_folds
  if (!is_auto(rfe_folds) && (
      !is.numeric(rfe_folds) || length(rfe_folds) != 1 || !is.finite(rfe_folds) ||
      rfe_folds < 2 || rfe_folds != floor(rfe_folds) || rfe_folds > 63 ))
    stop_input('`rfe_folds` must be a whole number from 2 to 63.', arg = 'rfe_folds')

  imp_type <- env$importance
  if (!is.character(imp_type) || length(imp_type) != 1 || !imp_type %in% c('impurity', 'permutation'))
    stop_input("`importance` must be 'impurity' or 'permutation'.", arg = 'importance')

  conf_level <- env$conf_level
  if (!is.numeric(conf_level) || length(conf_level) != 1 || is.na(conf_level) ||
      conf_level <= 0 || conf_level >= 1)
    stop_input('`conf_level` must be a number strictly between 0 and 1.', arg = 'conf_level')
  n_bootstraps <- env$n_bootstraps
  if (!is.numeric(n_bootstraps) || length(n_bootstraps) != 1 || !is.finite(n_bootstraps) ||
      n_bootstraps < 1 || n_bootstraps %% 1 != 0 || n_bootstraps > 1e7)
    stop_input('`n_bootstraps` must be a whole number from 1 to 1e7.', arg = 'n_bootstraps')
  n_bootstraps <- as.integer(n_bootstraps)


  #--------------------------------------------------------
  # The samples' subjects, states and groups.
  #--------------------------------------------------------
  smp <- count_samples(counts, margin)
  n   <- smp$n
  if (n < 2) stop_input('`counts` must have at least two samples.', arg = 'counts')
  inp <- c(list(labels = smp$labels, n = n, ref = '`counts`'),
           long_data(env$data, smp$labels, n, '`counts`'))
  md  <- long_meta(inp, env$subjects, env$states, FALSE, is.null(env$states), subjects_ok = TRUE)
  st  <- md$states
  g   <- if (is.null(env$groups)) NULL else long_var(env$groups, 'groups', inp)
  grp <- if (is.null(g)) factor(rep('all', n)) else long_factor(g$val)
  labels <- if (is.null(smp$labels)) as.character(seq_len(n)) else smp$labels


  #--------------------------------------------------------
  # The split (scikit-learn's ShuffleSplit): the first
  # ceil(test_size * n) of a random permutation are held out.
  #--------------------------------------------------------
  n_test  <- as.integer(ceiling(test_size * n))
  n_train <- n - n_test
  if (n_train < 2)
    stop_input(sprintf('`test_size` (%s) leaves fewer than two of the %d samples to train on.',
                 format(test_size), n), arg = 'test_size')
  if (n_test == 0) {
    train <- seq_len(n)
    test  <- integer(0)
  }
  else {
    perm <- if (!is.null(numpy_random_state))
              as.integer(.Call(C_rf_rng_test, 5L, as.double(numpy_random_state), as.double(n), n)) + 1L
            else .Call(C_rf_shuffle, seq_len(n), seed, 2^62 + 2^48)
    test  <- perm[seq_len(n_test)]
    train <- perm[n_test + seq_len(n_train)]
  }

  # Recursive feature elimination's folds: by default 5, or as many as
  # leave two training samples in each (but at least 2).
  if (rfe && is_auto(rfe_folds)) {
    rfe_folds <- max(2L, min(5L, n_train %/% 2L))
    say_auto('rfe_folds', rfe_folds, auto_line(
      'rfe_folds', rfe_folds, if (rfe_folds < 5L) sprintf('the training set has %d samples', n_train) ))
  }


  #--------------------------------------------------------
  # The forest, on the training samples.
  #--------------------------------------------------------
  fenv <- new.env()
  fvals <- c(rf, list(
    y = unname(st), data = NULL, max_features = 'all', min_samples_leaf = 1L,
    min_samples_split = 2L, max_depth = NULL, criterion = 'squared_error',
    class_weight = NULL, max_samples = NULL, n_folds = 0L, folds = NULL,
    keep_forest = TRUE ))
  fvals[names(dots)] <- dots
  for (k in names(fvals)) assign(k, fvals[[k]], envir = fenv)
  fit <- rf_run(
    fenv, numpy_random_state = numpy_random_state, sparse = sparse, details = details, train = train,
    rfe = if (rfe) list(step = rfe_step, n_folds = as.integer(rfe_folds)) )

  ho <- fit$holdout
  fit$holdout <- NULL
  rfe_res <- fit$rfe
  fit$rfe <- NULL
  feats <- count_features(counts, margin)
  if (!is.null(rfe_res)) names(rfe_res$ranking) <- feats


  #--------------------------------------------------------
  # The most important features.
  #--------------------------------------------------------
  imp   <- fit$importance
  if (!is.null(rfe_res))
    imp <- imp[rfe_res$ranking[match(imp$feature, feats)] == 1L, , drop = FALSE]
  top   <- utils::head(imp, min(nrow(imp), n_features))
  j     <- match(top$feature, feats)
  rel   <- fv_relative(counts, margin, j, n, cpus)
  dimnames(rel) <- list(smp$labels, top$feature)

  stats <- fv_stats(rel, st)
  features <- data.frame(
    feature    = top$feature,
    importance = top[[imp_type]],
    stats,
    stringsAsFactors = FALSE )
  rownames(features) <- NULL


  #--------------------------------------------------------
  # The chart's means and intervals: cell k of feature f
  # draws from PCG stream 2^52 + (f - 1) * cells + k.
  #--------------------------------------------------------
  vc <- long_vol_cells(rel, st, grp, n_bootstraps, seed, 1 - conf_level, stream_hi = 2^20)
  means <- vc$means
  means$variable <- top$feature[means$variable]
  names(means)[[1]] <- 'feature'
  rownames(means) <- NULL


  #--------------------------------------------------------
  # Samples, held-out predictions and performance.
  #--------------------------------------------------------
  set <- rep('train', n)
  set[test] <- 'test'
  samples <- data.frame(sample = labels, stringsAsFactors = FALSE)
  if (!is.null(md$subjects)) samples$subject <- md$subjects
  samples$group <- grp
  samples$state <- st
  samples$set   <- set

  oob_r2 <- unname(fit$performance[['oob_r_squared']])
  if (length(ho$index)) {
    obs  <- st[ho$index]
    pred <- ho$value
    predictions <- data.frame(
      sample = labels[ho$index], observed = obs, predicted = pred,
      stringsAsFactors = FALSE )
    lr <- rf_linregress(obs, pred)
    performance <- c(
      mse = core_mean((pred - obs)^2), r_squared = rf_r2(obs, pred),
      slope = lr[[1]], intercept = lr[[2]], r = lr[[3]], oob_r_squared = oob_r2 )
  }
  else {
    predictions <- NULL
    performance <- c(
      mse = NA_real_, r_squared = NA_real_, slope = NA_real_, intercept = NA_real_,
      r = NA_real_, oob_r_squared = oob_r2 )
  }

  res <- list(
    features = features, means = means, abundances = rel, samples = samples,
    predictions = predictions, performance = performance, rfe = rfe_res, forest = fit )
  if (details) res$split <- list(train = train, test = test)

  res <- structure(
    res,
    class       = 'mieco', .mieco = mieco_stamp('feature_volatility', norm = norm_arg_id(rf$norm)),
    method      = 'feature_volatility',
    conf_level  = conf_level,
    n_bootstraps = n_bootstraps,
    test_size   = test_size )

  set_mieco(
    res, title = 'Feature Volatility', xlab = md$states_col,
    legend = if (!is.null(g)) g$col )
}

# The feature names of `counts` (as random_forest() names them).
count_features <- function (counts, margin) {
  switch(
    EXPR = get_matrix_package(counts),
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )
  f <- 3L - margin
  if (length(dn[[f]])) dn[[f]] else sprintf('F%d', seq_len(dims[[f]]))
}

# Relative abundances of features `j` (q2's relative frequencies): a dense
# n x length(j) matrix, without densifying the rest of a sparse table.
fv_relative <- function (counts, margin, j, n, cpus) {

  if (get_matrix_package(counts) == 'base') {
    x <- .Call(C_normalize, counts, margin, NORM_PERCENT, numeric(0), TRUE, cpus)
    if (margin == 2L) x <- t(x)
    x <- x[, j, drop = FALSE]
    storage.mode(x) <- 'double'
    dimnames(x) <- NULL
    return (x)
  }

  tr <- .Call(C_normalize, counts, margin, NORM_PERCENT, numeric(0), FALSE, cpus)
  ri <- if (margin == 2L) tr$j else tr$i
  rj <- if (margin == 2L) tr$i else tr$j
  k  <- match(rj + 1L, j)
  ok <- !is.na(k)
  x  <- matrix(0, n, length(j))
  x[cbind(ri[ok] + 1L, k[ok])] <- as.double(tr$x[ok])
  x
}

# q2-longitudinal's _summarize_feature_stats(): the columns of `rel`
# (samples x features) summarized over states `st`. A data frame, one row
# per feature.
fv_stats <- function (rel, st) {

  st_u <- sort(unique(st))
  si   <- match(st, st_u)
  n    <- nrow(rel)

  one <- function (v) {
    sm  <- vapply(seq_along(st_u), function (s) { w <- v[si == s]; core_sum(w) / length(w) }, 0)
    d   <- diff(sm)
    dec <- core_sum(d[d < 0])
    inc <- core_sum(d[d > 0])
    gm  <- core_sum(v) / n
    gv  <- core_sum((gm - v)^2) / (n - 1)
    gs  <- sqrt(gv)
    c(dec, inc, dec + inc, gv, gm, core_median(v), gs, gs / gm)
  }

  m <- if (ncol(rel)) t(vapply(seq_len(ncol(rel)), function (k) one(rel[, k]), numeric(8)))
       else matrix(numeric(0), 0, 8)  # nocov: there is always a top feature
  colnames(m) <- c(
    'cumulative_avg_decrease', 'cumulative_avg_increase', 'net_avg_change',
    'global_variance', 'global_mean', 'global_median', 'global_sd', 'global_cv' )
  as.data.frame(m)
}
