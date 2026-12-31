# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/core_stats.r, for the tests alone: README.md, here.

core_sum      <- function (x) core_number('sum', x)

core_mean     <- function (x) core_number('mean', x)

core_cumsum   <- function (x) core_number('cumsum', x)

core_mad      <- function (x) core_number('mad', x)

core_bw_nrd0  <- function (x) core_number('bw.nrd0', x)

# mean(x, trim = trim), and stats::weighted.mean(x, w, na.rm = TRUE).
core_mean_trim     <- function (x, trim) core_number('mean_trim', x, NULL, trim)

# colSums(x), colMeans(x), rowSums(x), apply(x, 2, stats::sd) and apply(x, 1, stats::sd) of a matrix,
# without names.
core_col_sums  <- function (x) .Call(C_core_stats, 'colSums', la_num(x), NULL, 0)

core_row_sums  <- function (x) .Call(C_core_stats, 'rowSums', la_num(x), NULL, 0)

core_row_means <- function (x) .Call(C_core_stats, 'rowMeans', la_num(x), NULL, 0)

core_row_sds   <- function (x) vapply(seq_len(nrow(x)), function (i) core_sd(x[i, ]), 0)

# rowsum(x, grp) of a vector, of the groups 1 .. k (0 for one that none has).
core_group_sums <- function (x, grp, k)
  as.vector(.Call(C_core_stats, 'rowsum', matrix(as.double(x), ncol = 1L), as.integer(grp) - 1L, as.double(k)))

core_cov_matrix   <- function (x) core_by_column('cov_matrix', x)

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

core_dnorm   <- function (x, sd)                             core_prob('dnorm',   list(x, 0, sd))

core_pt      <- function (q, df, lower.tail = TRUE)          core_prob('pt',      list(q, df), lower.tail)

core_qf      <- function (p, df1, df2, lower.tail = TRUE)    core_prob('qf',      list(p, df1, df2), lower.tail)

core_dchisq  <- function (x, df)                             core_prob('dchisq',  list(x, df))

core_pbeta   <- function (q, shape1, shape2, lower.tail = TRUE)
  core_prob('pbeta', list(q, shape1, shape2), lower.tail)

core_pbinom  <- function (q, size, prob, lower.tail = TRUE)  core_prob('pbinom',  list(q, size, prob), lower.tail)

core_trigamma <- function (x)                                core_prob('trigamma', list(x))

core_sd       <- function (x) core_number('sd', x)

core_col_means <- function (x) .Call(C_core_stats, 'colMeans', la_num(x), NULL, 0)

core_col_sds   <- function (x) vapply(seq_len(ncol(x)), function (j) core_sd(x[, j]), 0)

core_qchisq  <- function (p, df)                             core_prob('qchisq',  list(p, df))


core_var      <- function (x) core_number('var', x)


# stats::quantile(x, probs, names = FALSE, type = 7).
core_quantile <- function (x, probs) core_number('quantile', x, as.double(probs))
