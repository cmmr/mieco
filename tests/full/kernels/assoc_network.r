# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Association networks: the analysis layer that NetCoMi (Peschel et al.
# 2021) made standard, written from textbook formulas, the papers cited
# below and NetCoMi's documentation and outputs (NetCoMi and igraph are
# GPL: no source of either was read). See plans/assoc_network.md and
# src/core/assoc_network.c.
#
# From R/assoc_network.r, for the tests alone: README.md, here.

# The four node roles of Olesen et al. (2007), as factor levels.
NETWORK_ROLES <- c('peripheral', 'connector', 'module_hub', 'network_hub')

network_choice <- function (x, choices, name) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !x %in% choices)
    stop_input(
      '`', name, '` must be one of ',
      paste0('"', choices, '"', collapse = ', '), '.', arg = name )
  x
}
