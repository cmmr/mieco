# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# ancom() follows ancom(), _log_compare(), _adjust_pvalues() and
# _check_grouping() from scikit-bio 0.7.4 (skbio/stats/composition/_ancom.py
# and _utils.py), Copyright (c) 2013--, scikit-bio development team, under
# the BSD-3 license given in src/core/ancom.c and inst/COPYRIGHTS.
#
# From R/ancom.r, for the tests alone: README.md, here.

# ancom()'s statistics and p-values, for the tests: the same arguments, and
# returns list(result, statistic (packed triangle over the features, row by
# row as a `dist`), p_value (D x D, symmetric, NaN on the diagonal),
# p_adjusted (D x D, row i is feature i's family; 1 on the diagonal)).
ancom_details <- function (
    counts, groups, data = NULL, margin = 1L, pseudocount = 'auto',
    alpha = 0.05, tau = 0.02, theta = 0.1, p_adjust = 'BH',
    sig_test = 'anova', cpus = n_cpus() ) {

  if (missing(groups)) groups <- NULL
  ancom_fit(environment(), details = TRUE)
}

ancom_fit <- function (env, details) {

  na_rule(env, 'counts', c('groups', 'formula'))
  info <- log_ratio_input('ANCOM', env = env, dense_out = FALSE)
  counts      <- env$counts
  margin      <- env$margin
  pseudocount <- env$pseudocount
  cpus        <- env$cpus

  for (arg in c('alpha', 'tau', 'theta')) {
    v <- env[[arg]]
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || !(v > 0 && v < 1))
      stop_input('`', arg, '` must be a single number strictly between 0 and 1.', arg = arg)
  }
  alpha <- as.double(env$alpha)
  tau   <- as.double(env$tau)
  theta <- as.double(env$theta)

  p_adjust <- ancom_p_adjust(env$p_adjust)
  sig_test <- ancom_sig_test(env$sig_test)


  #--------------------------------------------------------
  # Each sample's group, in counts' order.
  #--------------------------------------------------------
  des <- test_group_values(env$groups, env$data, info$n, info$samples, ref = '`counts`')
  val <- des$groups
  lev <- if (is.factor(val)) levels(val) else sort(unique(val), method = 'radix')
  gi  <- if (is.factor(val)) as.integer(val) else match(val, lev)

  if (length(lev) < 2L)
    stop_input('`groups` must have at least two different values.', arg = 'groups')
  if (length(lev) == info$n)
    stop_input(
      'Every sample is in a group of its own: ANCOM needs replicates ',
      'within at least one group.', arg = 'groups' )


  D   <- info$D
  # BY's sum(1 / (1:m)) for a family of m.
  by_q <- if (p_adjust == 'BY') core_cumsum(1 / seq_len(D)) else NULL
  res <- .Call(
    C_ancom, counts, margin, gi - 1L, length(lev),
    switch(sig_test, anova = 1L, kruskal = 2L),
    switch(p_adjust, none = 0L, bonferroni = 1L, holm = 2L, BH = 3L, BY = 4L),
    by_q, alpha, pseudocount, details, cpus )

  W <- if (details) res$W else res


  cut    <- ancom_cutoff(W, D, tau, theta)
  reject <- cut$reject
  nu     <- cut$nu

  features <- if (is.null(info$features)) as.character(seq_len(D)) else info$features

  out <- data.frame(
    feature = features, W = W, reject = reject,
    stringsAsFactors = FALSE )

  attr(out, 'method')      <- 'ancom'
  attr(out, 'groups')      <- if (is.factor(val)) lev else as.character(lev)
  attr(out, 'sig_test')    <- sig_test
  attr(out, 'p_adjust')    <- p_adjust
  attr(out, 'alpha')       <- alpha
  attr(out, 'tau')         <- tau
  attr(out, 'theta')       <- theta
  attr(out, 'cutoff')      <- nu
  attr(out, 'pseudocount') <- pseudocount
  attr(out, 'n_samples') <- env_n_samples(env)
  out <- new_mieco(out, c('ancom', 'da', 'features'), base = 'data.frame')

  if (!details) return (out)

  p <- matrix(NaN, D, D, dimnames = list(features, features))
  p[lower.tri(p)] <- res$p_value      # as a `dist` stores it
  p[upper.tri(p)] <- t(p)[upper.tri(p)]

  padj <- t(res$p_adjusted)
  dimnames(padj) <- list(features, features)

  list(result = out, statistic = res$statistic, p_value = p, p_adjusted = padj)
}

# scikit-bio's choice of cutoff from the W of D features. Returns
# list(reject, nu); nu is NA when the largest W is below theta * D.
ancom_cutoff <- function (W, D, tau, theta) {

  c_start <- max(W) / D
  if (c_start < theta)
    return (list(reject = logical(length(W)), nu = NA_real_))

  # numpy.linspace(0.05, 0.25, 5): its third value is not 0.15.
  steps    <- (0:4) * ((0.25 - 0.05) / 4) + 0.05
  steps[5] <- 0.25
  cutoff   <- c_start - steps
  prop_cut <- vapply(cutoff, function (cut) sum(W > D * cut) / D, numeric(1))
  dels     <- abs(prop_cut - c(prop_cut[-1], prop_cut[1]))
  dels[5]  <- 0

  nu <- if      (dels[1] <  tau && dels[2] < tau && dels[3] < tau) cutoff[2]
        else if (dels[1] >= tau && dels[2] < tau && dels[3] < tau) cutoff[3]
        else if (dels[2] >= tau && dels[3] < tau && dels[4] < tau) cutoff[4]
        else                                                      cutoff[5]

  list(reject = W >= nu * D, nu = nu)
}

# ancom()'s `p_adjust`: the methods with ANCOM's own adjustment in C.
ancom_p_adjust <- function (p_adjust) {
  ok <- c('holm', 'bonferroni', 'BH', 'BY', 'none')
  m  <- tryCatch(pairwise_method(TRUE, p_adjust, TRUE), error = function (e) NA)
  if (identical(m, 'fdr')) m <- 'BH'
  if (!isTRUE(m %in% ok))
    stop_input(
      '`p_adjust` must be one of ', paste0("'", ok, "'", collapse = ', '),
      " (or 'fdr', the same as 'BH').", arg = 'p_adjust' )
  m
}

# ancom()'s `sig_test`: 'anova' (or scikit-bio's 'f_oneway') or 'kruskal'.
ancom_sig_test <- function (sig_test) {
  msg <- "`sig_test` must be 'anova' or 'kruskal'."
  if (!is.character(sig_test) || length(sig_test) != 1L || is.na(sig_test))
    stop_input(msg, arg = 'sig_test')
  s <- tolower(sig_test)
  if (s == 'f_oneway') return ('anova')
  m <- pmatch(s, c('anova', 'kruskal'))
  if (is.na(m)) stop_input(msg, arg = 'sig_test')
  c('anova', 'kruskal')[[m]]
}
