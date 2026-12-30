# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# dirmult_ttest() follows dirmult_ttest() from scikit-bio 0.7.4
# (skbio/stats/composition/_dirmult.py) and _check_trt_ref_groups() and
# _adjust_pvalues() (_utils.py), Copyright (c) 2013--, scikit-bio
# development team, under the BSD-3 license given in src/core/dirmult.c and
# inst/COPYRIGHTS. Its scale model (scale_sd) follows clr.sm() from ALDEx3
# 1.4.0 (R/scale.R), and its pooled_sd and effect columns aldex.effect()
# and .aldex_pooled_var() (R/aldex-summary.R), Copyright (c) 2026 ALDEx3
# authors, under the MIT license given in src/core/dirmult.c and
# inst/COPYRIGHTS.
#
# From R/dirmult_ttest.r, for the tests alone: README.md, here.

# dirmult_ttest() for the tests: the same arguments, plus `gamma_draws` (an
# n x D x n_draws array of Gamma draws to use instead of sampling, samples
# and features as in `counts`' default orientation); returns list(result,
# draws, shift), `draws` holding each draw's diff, se, dof, t, p_tail
# (one-sided), lower, upper, pooled_sd and mean (n_draws x D matrices,
# natural logs), and `shift` each draw's scale shift (natural logs; 0 with
# scale_sd = 0).
dirmult_ttest_details <- function (
    counts, groups, data = NULL, contrast = NULL, margin = 1L,
    pseudocount = 0.5, scale_sd = 0, n_draws = 128L, alpha = 0.05,
    conf_level = 0.95, p_adjust = 'BH', seed = 0L, cpus = n_cpus(),
    gamma_draws = NULL ) {

  if (missing(groups)) groups <- NULL
  dirmult_ttest_fit(environment(), details = TRUE, gamma_draws = gamma_draws)
}

dirmult_ttest_fit <- function (env, details = FALSE, gamma_draws = NULL) {

  info <- dirmult_input(env)
  counts <- env$counts
  margin <- env$margin
  cpus   <- env$cpus
  validate_seed(env)
  seed <- env$seed

  pc <- env$pseudocount
  if (!is.numeric(pc) || length(pc) != 1L || !is.finite(pc) || pc <= 0)
    stop_input('`pseudocount` must be a single positive number.', arg = 'pseudocount')
  pc <- as.double(pc)

  scale_sd <- env$scale_sd
  if (!is.numeric(scale_sd) || length(scale_sd) != 1L || !is.finite(scale_sd) || scale_sd < 0)
    stop_input('`scale_sd` must be a single non-negative number.', arg = 'scale_sd')
  scale_sd <- as.double(scale_sd)

  n_draws <- env$n_draws
  if (!is.numeric(n_draws) || length(n_draws) != 1L || !is.finite(n_draws) ||
      n_draws < 1 || n_draws %% 1 != 0 || n_draws > .Machine$integer.max)
    stop_input('`n_draws` must be a single positive integer.', arg = 'n_draws')
  n_draws <- as.integer(at_most(n_draws, 'n_draws'))

  for (arg in c('alpha', 'conf_level')) {
    v <- env[[arg]]
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || !(v > 0 && v < 1))
      stop_input('`', arg, '` must be a single number strictly between 0 and 1.', arg = arg)
  }
  alpha      <- as.double(env$alpha)
  conf_level <- as.double(env$conf_level)

  p_adjust <- pairwise_method(TRUE, env$p_adjust, TRUE)


  #--------------------------------------------------------
  # The two sides of the contrast.
  #--------------------------------------------------------
  des <- test_group_values(env$groups, env$data, info$n, info$samples, ref = '`counts`')
  ct  <- dirmult_contrast(des$groups, env$contrast)
  n1  <- sum(ct$side == 1L)
  n2  <- sum(ct$side == 2L)

  if (n1 < 2L || n2 < 2L)
    warning(
      'The ', if (n1 < 2L) 'treatment' else 'reference', ' side of `contrast` ',
      'has a single sample, so no variance: `t`, the p-values and the ',
      'intervals are NaN.', call. = FALSE )


  #--------------------------------------------------------
  # Draws given by the tests.
  #--------------------------------------------------------
  if (!is.null(gamma_draws)) {
    stopifnot(
      is.numeric(gamma_draws),
      identical(as.integer(dim(gamma_draws)), c(info$n, info$D, n_draws)) )
    storage.mode(gamma_draws) <- 'double'
  }

  res <- .Call(
    C_dirmult_ttest, counts, margin, ct$side, pc, n_draws,
    (1 + conf_level) / 2, scale_sd * ct$scale_sign, seed, gamma_draws,
    details, cpus )

  p_adjusted <- core_p_adjust(res$p_value, p_adjust)

  lo <- res$ci_lower
  hi <- res$ci_upper
  reject <- p_adjusted <= alpha & ((lo > 0 & hi > 0) | (lo < 0 & hi < 0))
  reject[is.na(reject)] <- FALSE

  D <- info$D
  features <- if (is.null(info$features)) as.character(seq_len(D)) else info$features

  out <- data.frame(
    feature    = features,
    t          = res$t,
    log2_fc    = res$log2_fc,
    ci_lower   = lo,
    ci_upper   = hi,
    pooled_sd  = res$pooled_sd,
    mean       = res$mean,
    effect     = res$effect,
    p_value    = res$p_value,
    p_adjusted = p_adjusted,
    reject     = reject,
    stringsAsFactors = FALSE )

  attr(out, 'method')      <- 'dirmult_ttest'
  attr(out, 'contrast')    <- ct$contrast
  attr(out, 'n')           <- c(treatment = n1, reference = n2)
  attr(out, 'n_draws')     <- n_draws
  attr(out, 'pseudocount') <- pc
  attr(out, 'scale_sd')    <- scale_sd
  attr(out, 'alpha')       <- alpha
  attr(out, 'conf_level')  <- conf_level
  attr(out, 'p_adjust')    <- p_adjust
  attr(out, 'seed')        <- seed
  attr(out, 'log_base')    <- 2
  attr(out, 'n_samples') <- env_n_samples(env)
  out <- new_mieco(out, c('dirmult_ttest', 'da', 'features'), base = 'data.frame')

  if (!details) return (out)

  draws <- lapply(res$draws, function (m) { colnames(m) <- features; m })
  list(result = out, draws = draws, shift = res$shift)
}

# Each sample's side of the contrast (1 treatment, 2 reference, 0 left
# out), as scikit-bio's _check_trt_ref_groups(), the contrast's labels, and
# the sign of the scale model's shift (-1 when the reference group comes
# before the treatment).
# `val` is each sample's group (unused factor levels dropped).
dirmult_contrast <- function (val, contrast) {

  lev <- if (is.factor(val)) levels(val) else sort(unique(val), method = 'radix')
  lab <- as.character(lev)
  gi  <- if (is.factor(val)) as.integer(val) else match(val, lev)

  if (length(lev) < 2L)
    stop_input('`groups` must have at least two different values.', arg = 'groups')

  if (is.null(contrast)) {
    trt <- 1L
    ref <- NA_integer_
  }
  else {
    if (is.factor(contrast)) contrast <- as.character(contrast)
    if (!is.atomic(contrast) || length(contrast) != 2L || is.na(contrast[[1]]))
      stop_input(
        '`contrast` must be two groups, c(treatment, reference), or ',
        'c(treatment, NA) to compare with all other samples.', arg = 'contrast' )

    find <- function (x) {
      i <- match(as.character(x), lab)
      if (is.na(i))
        stop_input(
          '`contrast` group "', x, '" is not one of the groups in `groups` ',
          '(with samples): ', paste0('"', lab, '"', collapse = ', '), '.', arg = 'contrast' )
      i
    }
    trt <- find(contrast[[1]])
    ref <- if (is.na(contrast[[2]])) NA_integer_ else find(contrast[[2]])
    if (identical(trt, ref))
      stop_input('The two groups in `contrast` must be different.', arg = 'contrast')
  }

  side <- integer(length(gi))
  side[gi == trt] <- 1L
  if (is.na(ref)) side[gi != trt] <- 2L
  else            side[gi == ref] <- 2L

  # The scale model's shift is drawn for the earlier group against the
  # later one, so that reversing a pair mirrors the results exactly.
  list(
    side       = side,
    scale_sign = if (!is.na(ref) && ref < trt) -1 else 1,
    contrast   = c(treatment = lab[[trt]], reference = if (is.na(ref)) NA_character_ else lab[[ref]]) )
}

# The table's checks: any input type, numeric, finite and non-negative, at
# least two features (`what` names the method in that message). Returns
# list(D, n, features, samples).
dirmult_input <- function (env, what = 'a Dirichlet-multinomial t-test') {

  validate_counts(env)
  validate_margin(env)
  na_rule(env, 'counts', c('groups', 'formula', 'load'))
  validate_cpus(env)

  counts <- env$counts
  margin <- env$margin

  if (is.logical(counts) && is.matrix(counts)) {
    storage.mode(counts) <- 'double'
    env$counts <- counts
  }

  pkg  <- get_matrix_package(counts)
  vals <- switch(pkg, base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals))
    stop_input('`counts` must be numeric.', arg = 'counts')
  if (!all(is.finite(vals)))
    stop_input('`counts` must not contain NA, NaN, or infinite values.', arg = 'counts')
  if (any(vals < 0))
    stop_input('`counts` must not contain negative values.', arg = 'counts')
  remove('vals')

  switch(
    EXPR = pkg,
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )

  D <- as.integer(dims[[3L - margin]])
  n <- as.integer(dims[[margin]])
  if (D < 2L)
    stop_input('`counts` must have at least 2 features for ', what, '.', arg = 'counts')

  list(
    D        = D,
    n        = n,
    features = if (length(dn[[3L - margin]])) as.character(dn[[3L - margin]]),
    samples  = if (length(dn[[margin]]))      as.character(dn[[margin]]) )
}
