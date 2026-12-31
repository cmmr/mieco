# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/plot_core.r, for the tests alone: README.md, here.

# The colour of what has none of its own.
plot_fg <- function () if (is.null(PLOT_CORE$page)) graphics::par('fg') else '#000000'
