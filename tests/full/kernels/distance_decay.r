# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# distance_decay() is written from Nekola & White (1999), Gomez-Rodriguez &
# Baselga (2018), Martinez-Santalla et al. (2022) and Martin-Devasa et al.
# (2022). betapart (GPL) was run only to check its outputs: decay.model()'s
# GLM fits, and boot.coefs.decay()'s and zdep()'s site-block bootstrap and
# Z statistic. The refits are in src/core/distance_decay.c.
#
# From R/distance_decay.r, for the tests alone: README.md, here.

#------------------------------------------------------------------------------
# One of `choices`, matched exactly or by a unique prefix.
#------------------------------------------------------------------------------
decay_choice <- function (v, choices, arg) {
  m <- if (is.character(v) && length(v) == 1 && !is.na(v)) pmatch(v, choices) else NA_integer_
  if (is.na(m))
    stop_input(
      '`', arg, '` must be one of ', paste0("'", choices, "'", collapse = ', '), '.',
      arg = arg )
  choices[[m]]
}
