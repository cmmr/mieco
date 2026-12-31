# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/plot.r, for the tests alone: README.md, here.

# The colors of `k` groups, safe for color vision deficiencies: the
# Okabe-Ito palette (Okabe & Ito 2008, as grDevices::palette.colors() of
# R >= 4.0 has it), yellow and black last, for up to 8 groups. No palette
# of more colors is distinguishable to everyone: for 9 or more,
# hcl.colors()'s "Dark 3", even hues at one lightness (R >= 3.6.0).
PLOT_OKABE_ITO <- c('#E69F00', '#56B4E9', '#009E73', '#0072B2', '#D55E00', '#CC79A7', '#F0E442', '#000000')


plot_palette <- function (k) {
  if (k <= length(PLOT_OKABE_ITO)) return (PLOT_OKABE_ITO[seq_len(k)])
  grDevices::hcl.colors(k, 'Dark 3')
}


# Colour of the marks that don't stand out.
PLOT_MUTED <- 'grey50'
