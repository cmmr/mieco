# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/plot_tables.r, for the tests alone: README.md, here.

# "95%", from a confidence level.
plot_pct <- function (level) {
  if (!is.numeric(level) || length(level) != 1L || is.na(level)) return ('')
  paste0(format(100 * level, digits = 6), '%')
}
