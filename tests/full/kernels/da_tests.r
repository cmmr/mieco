# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/da_tests.r, for the tests alone: README.md, here.

#------------------------------------------------------------------------------
# Checks of the arguments the three tests share. Sets env's norm (to its
# code), pseudocount, margin, cpus, alpha, p_adjust (and conf_level when
# env has one). Returns list(D, n, features, samples, norm (the name),
# log_base).
#------------------------------------------------------------------------------
da_input <- function (env) {

  validate_counts(env)
  validate_margin(env)
  na_rule(env, 'counts', c('groups', 'formula', 'strata', 'subjects', 'subgroups', 'load'))
  validate_cpus(env)

  counts <- env$counts
  margin <- env$margin

  if (is.logical(counts) && is.matrix(counts)) {
    storage.mode(counts) <- 'double'
    env$counts <- counts
  }

  # Every normalization but 'chisq' (see FN_NORMS in schema_specs.r).
  norm  <- env$norm
  norms <- c('none', 'percent', 'chord', 'hellinger', 'binary', 'clr', 'rclr', 'log',
             'css', 'tmm', 'rle', 'rle_poscounts', 'gmpr')
  m <- if (is.character(norm) && length(norm) == 1L && !is.na(norm)) pmatch(tolower(norm), norms)
  if (length(m) != 1L || is.na(m))
    stop_input(
      "`norm` must be one of 'clr', 'log', 'rclr', 'percent', 'chord', ",
      "'hellinger', 'binary', 'css', 'tmm', 'rle', 'rle_poscounts', 'gmpr', ",
      "or 'none'.", arg = 'norm' )
  norm_name <- norms[[m]]

  pkg  <- get_matrix_package(counts)
  vals <- switch(pkg, base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals))
    stop_input('`counts` must be numeric.', arg = 'counts')
  if (!all(is.finite(vals)))
    stop_input('`counts` must not contain NA, NaN, or infinite values.', arg = 'counts')
  if (norm_name != 'none' && any(vals < 0))
    stop_input("`counts` must not contain negative values (except with norm = 'none').", arg = 'counts')
  remove('vals')

  validate_norm(env)
  validate_pseudocount(env)

  for (arg in c('alpha', 'conf_level')) {
    if (!exists(arg, envir = env, inherits = FALSE)) next
    v <- env[[arg]]
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || !(v > 0 && v < 1))
      stop_input('`', arg, '` must be a single number strictly between 0 and 1.', arg = arg)
    env[[arg]] <- as.double(v)
  }
  env$p_adjust <- pairwise_method(TRUE, env$p_adjust, TRUE)

  switch(
    EXPR = pkg,
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )

  D <- as.integer(dims[[3L - margin]])
  n <- as.integer(dims[[margin]])
  if (D < 1L) stop_input('`counts` must have at least one feature.', arg = 'counts')  # nocov: validate_counts() needs one

  features <- if (length(dn[[3L - margin]])) as.character(dn[[3L - margin]])
  list(
    D        = D,
    n        = n,
    features = if (is.null(features)) as.character(seq_len(D)) else features,
    samples  = if (length(dn[[margin]])) as.character(dn[[margin]]),
    norm     = norm_name,
    log_base = if (norm_name %in% c('clr', 'rclr', 'log')) exp(1) else NA_real_ )
}

# The exact null distributions of Wilcoxon's W without ties, P(W = 0 ..
# m n), one list element per (m, n) pair, from mieco's own counts: its
# intervals, like its p-values (src/core/stats_tests.c), don't depend on the
# running R's [pq]wilcox() (rewritten in R 4.6.0, and wrong in every R 4.6 so
# far, 4.6.2 included, for a smaller m or n after a larger one in the same
# call: PR#19375).
wilcox_dist <- function (m, n) .Call(C_wilcox_dist, as.integer(m), as.integer(n))

# t.test(x, y, var.equal, conf.level) from C_da_tests()'s t-test columns
# (n1, n2, mean1, mean2, var1, var2). NaN where t.test() stops: a side
# without values, no variance, or "data are essentially constant".
# Returns list(t, dof, p, ci_lower, ci_upper, pooled_sd).
da_ttest_values <- function (res, var_equal, conf_level) {

  m1 <- res[, 1]; m2 <- res[, 2]
  q1 <- ifelse(m1 > 1, (m1 - 1) * res[, 5], 0)
  q2 <- ifelse(m2 > 1, (m2 - 1) * res[, 6], 0)
  pooled <- sqrt((q1 + q2) / (m1 + m2 - 2))
  pooled[!(m1 + m2 > 2)] <- NaN

  tt <- core_t_tests(res[, c(1, 3, 5, 2, 4, 6), drop = FALSE], conf_level, var_equal)
  tt$dof[is.nan(tt$t)] <- NaN
  c(tt, list(pooled_sd = pooled))
}

# p.adjust() over the non-NaN p-values; reject where p_adjusted <= alpha.
da_adjust <- function (p, p_adjust, alpha) {
  padj <- p
  ok   <- !is.na(p)
  padj[ok] <- core_p_adjust(p[ok], p_adjust)
  list(p_adjusted = padj, reject = !is.na(padj) & padj <= alpha)
}
