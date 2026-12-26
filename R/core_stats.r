# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# The core's own versions of R's descriptive statistics, tests and
# distributions (src/core/stats.h, src/core/dist.h), which stand in for R's
# in mieco's functions: mean(x), stats::sd(x), stats::pt(q, df), ... Their
# arithmetic is the definition, the same on every platform and in every
# binding; R's differs from it in the last digits (plans/core_stats.md and
# core_library.md, "Distributions", say by how much). For vectors and matrices
# of numbers (they become doubles), without missing values but where a
# function says otherwise.

core_number <- function (fn, x, y = NULL, opts = 0) .Call(C_core_stats, fn, as.double(x), y, opts)

core_sum      <- function (x) core_number('sum', x)
core_mean     <- function (x) core_number('mean', x)
core_var      <- function (x) core_number('var', x)
core_sd       <- function (x) core_number('sd', x)
core_cumsum   <- function (x) core_number('cumsum', x)
core_median   <- function (x, na.rm = FALSE) core_number('median', x, NULL, as.double(na.rm))
core_mad      <- function (x) core_number('mad', x)
core_bw_nrd0  <- function (x) core_number('bw.nrd0', x)
core_cor      <- function (x, y) core_number('cor', x, as.double(y))

# mean(x, trim = trim), and stats::weighted.mean(x, w, na.rm = TRUE).
core_mean_trim     <- function (x, trim) core_number('mean_trim', x, NULL, trim)
core_weighted_mean <- function (x, w) core_number('weighted.mean', x, as.double(w), 1)

# stats::quantile(x, probs, names = FALSE, type = 7).
core_quantile <- function (x, probs) core_number('quantile', x, as.double(probs))


# colSums(x), colMeans(x), rowSums(x), apply(x, 2, stats::sd) and apply(x, 1, stats::sd) of a matrix,
# without names.
core_col_sums  <- function (x) .Call(C_core_stats, 'colSums', la_num(x), NULL, 0)
core_col_means <- function (x) .Call(C_core_stats, 'colMeans', la_num(x), NULL, 0)
core_row_sums  <- function (x) .Call(C_core_stats, 'rowSums', la_num(x), NULL, 0)
core_row_means <- function (x) .Call(C_core_stats, 'rowMeans', la_num(x), NULL, 0)
core_col_sds   <- function (x) vapply(seq_len(ncol(x)), function (j) core_sd(x[, j]), 0)
core_row_sds   <- function (x) vapply(seq_len(nrow(x)), function (i) core_sd(x[i, ]), 0)

# rowsum(x, grp) / table(grp): a matrix's mean in each level of a factor (NaN in one that none has).
core_group_means <- function (x, grp) {
  k <- nlevels(grp)
  .Call(C_core_stats, 'rowsum', la_num(x), as.integer(grp) - 1L, as.double(k)) / tabulate(as.integer(grp), k)
}

# rowsum(x, grp) of a vector, of the groups 1 .. k (0 for one that none has).
core_group_sums <- function (x, grp, k)
  as.vector(.Call(C_core_stats, 'rowsum', matrix(as.double(x), ncol = 1L), as.integer(grp) - 1L, as.double(k)))

# stats::cor(x), stats::cov(x) and stats::cor(x, use = 'pairwise.complete.obs')
# of a matrix's columns.
core_cor_matrix   <- function (x) core_by_column('cor_matrix', x)
core_cov_matrix   <- function (x) core_by_column('cov_matrix', x)
core_cor_pairwise <- function (x) core_by_column('cor_pairwise', x)
core_by_column    <- function (fn, x) {
  out <- .Call(C_core_stats, fn, la_num(x), NULL, 0)
  if (!is.null(colnames(x))) dimnames(out) <- list(colnames(x), colnames(x))
  out
}

# scale(x, scale = scale), a matrix with x's dimnames and no other attributes.
core_scale <- function (x, scale = TRUE) {
  out <- .Call(C_core_stats, 'scale', la_num(x), NULL, c(1, scale))$x
  dimnames(out) <- dimnames(x)
  out
}


# Student's t tests from summaries, one per row of `x`: columns n, mean and
# variance (t.test(x)), or both sides' (t.test(x, y)). Returns list(t, dof, p,
# ci_lower, ci_upper), two-sided; all NaN where t.test() stops (too few
# values, or "data are essentially constant"), and all but dof where every
# value is 0.
core_t_tests <- function (x, conf_level, var_equal = FALSE) {
  out <- .Call(C_core_stats, 't_tests', x, NULL, c(conf_level, var_equal))
  list(t = out[, 1], dof = out[, 2], p = out[, 3], ci_lower = out[, 4], ci_upper = out[, 5])
}

# t.test(x, alternative = 'greater')$p.value, NaN where that stops.
core_t_greater <- function (x) .Call(C_core_test, 't', as.double(x), NULL, c(2, 0.95, 0, 0, 0))$p_value


# stats::p.adjust(p, method, n), missing p-values left out (n = 0: as many
# comparisons as there are p-values).
core_p_adjust <- function (p, method, n = 0) {
  method <- match.arg(method, c(stats::p.adjust.methods, 'sidak'))   # (And Sidak's, 1 - (1 - p)^n, as vegan has it.)
  out    <- .Call(C_core_p_adjust, as.double(p), method, as.double(n))
  names(out) <- names(p)
  out
}


# A distribution's function `fn`: R's arguments in R's order, recycled to the
# longest, from which (the first of them) the result has its names and dim, as
# R's has. A missing argument gives a missing value; there are no warnings.
core_prob <- function (fn, args, lower.tail = TRUE) {
  n   <- if (all(lengths(args))) max(lengths(args)) else 0L
  out <- if (n == 0L) numeric(0)
         else if (fn %in% c('pbinom', 'phyper', 'pcauchy', 'dchisq', 'pt_nc', 'pf_nc'))
           .Call(C_core_dist, fn, lapply(args, function (a) rep_len(as.double(a), n)), lower.tail, FALSE)
         else .Call(C_core_math, fn, lapply(args, as.double), lower.tail, FALSE)
  for (a in args) if (length(a) == n && !is.null(attributes(a))) {
    for (k in c('dim', 'dimnames', 'names')) attr(out, k) <- attr(a, k, exact = TRUE)
    break
  }
  out
}

core_pnorm   <- function (q, lower.tail = TRUE)              core_prob('pnorm',   list(q, 0, 1), lower.tail)
core_qnorm   <- function (p)                                 core_prob('qnorm',   list(p, 0, 1))
core_dnorm   <- function (x, sd)                             core_prob('dnorm',   list(x, 0, sd))
core_plogis  <- function (q)                                 core_prob('plogis',  list(q, 0, 1))
core_pcauchy <- function (q, lower.tail = TRUE)              core_prob('pcauchy', list(q, 0, 1), lower.tail)
core_pt      <- function (q, df, lower.tail = TRUE)          core_prob('pt',      list(q, df), lower.tail)
core_qt      <- function (p, df, lower.tail = TRUE)          core_prob('qt',      list(p, df), lower.tail)
core_pf      <- function (q, df1, df2, lower.tail = TRUE)    core_prob('pf',      list(q, df1, df2), lower.tail)
core_qf      <- function (p, df1, df2, lower.tail = TRUE)    core_prob('qf',      list(p, df1, df2), lower.tail)
# pt(q, df, ncp) and pf(q, df1, df2, ncp).
core_pt_nc   <- function (q, df, ncp, lower.tail = TRUE)     core_prob('pt_nc',   list(q, df, ncp), lower.tail)
core_pf_nc   <- function (q, df1, df2, ncp, lower.tail = TRUE)
  core_prob('pf_nc', list(q, df1, df2, ncp), lower.tail)
core_pchisq  <- function (q, df, lower.tail = TRUE)          core_prob('pchisq',  list(q, df), lower.tail)
core_qchisq  <- function (p, df)                             core_prob('qchisq',  list(p, df))
core_dchisq  <- function (x, df)                             core_prob('dchisq',  list(x, df))
core_pbeta   <- function (q, shape1, shape2, lower.tail = TRUE)
  core_prob('pbeta', list(q, shape1, shape2), lower.tail)
core_pbinom  <- function (q, size, prob, lower.tail = TRUE)  core_prob('pbinom',  list(q, size, prob), lower.tail)
core_phyper  <- function (q, m, n, k, lower.tail = TRUE)     core_prob('phyper',  list(q, m, n, k), lower.tail)
core_trigamma <- function (x)                                core_prob('trigamma', list(x))
