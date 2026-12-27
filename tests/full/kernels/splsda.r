# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/splsda.r, for the tests alone: README.md, here.

# The number of components: sequential one-sided paired t-tests of the
# repeats' errors against the best so far (mixOmics' rule).
splsda_choose_axes <- function (err_rep, alpha) {
  if (nrow(err_rep) < 3) return (NA_integer_)
  best <- 1L
  for (h in seq_len(ncol(err_rep))[-1]) {
    d <- err_rep[, best] - err_rep[, h]
    p <- core_t_greater(d)
    if (is.nan(p)) p <- if (d[[1]] > 0) 0 else 1   # Every repeat differs by as much.
    if (p < alpha) best <- h
  }
  best
}
