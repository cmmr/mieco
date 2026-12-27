# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/da_design.r, for the tests alone: README.md, here.

# The fixed formula with the random term added back: ~ g + (1 | id), or the
# random slopes' term as written.
formula_with_random <- function (fixed, random, term = NULL) {
  if (is.null(term)) term <- call('(', call('|', 1, as.name(random)))
  rhs <- call('+', fixed[[length(fixed)]], term)
  stats::as.formula(call('~', rhs), env = environment(fixed))
}
