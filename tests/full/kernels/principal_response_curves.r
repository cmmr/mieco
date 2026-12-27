# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/principal_response_curves.r, for the tests alone: README.md, here.

# Permutations of whole plots: each plot's series moves to another plot,
# keeping its time points, and `trt`, one treatment. Returns perm_matrix()'s list.
prc_plot_perms <- function (plots, tim, n_perm, seed, trt = NULL) {

  pf <- sorted_factor(plots)
  np <- nlevels(pf)
  nt <- nlevels(tim)
  n  <- length(pf)

  pos <- matrix(NA_integer_, np, nt)
  ok  <- n == np * nt && !anyDuplicated(cbind(as.integer(pf), as.integer(tim)))
  if (ok) pos[cbind(as.integer(pf), as.integer(tim))] <- seq_len(n)
  if (!ok || anyNA(pos))
    stop_input(
      '`plots` must give each plot one sample at each time point, so that ',
      'whole plots can be permuted.', arg = 'plots' )
  if (!is.null(trt)) check_whole_plots(
    list(trt), plots, 'treatment',
    tip = 'Give every sample of a plot the plot\'s own treatment, those taken before it was applied too.' )
  if (np < 2)  # nocov start: one plot's treatments vary only with time, so the fit fails first
    stop_input('`plots` must have at least two plots to permute.', arg = 'plots')  # nocov end

  block_perms(list(pos), n, n_perm, seed)
}
