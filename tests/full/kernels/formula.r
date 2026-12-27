# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/formula.r, for the tests alone: README.md, here.

# The design matrix of `f` in `data` (rows as they are, NA where a variable is
# missing), with its `assign`. With `xlevels`, a fit's levels by column, its
# columns are the fit's; and with `fit`, da_design()'s, so are the centres and
# knots of its functions (`scale()`, `poly()`, `ns()`, `bs()`). `arg`: the
# argument that errors name.
formula_matrix <- function (f, data, xlevels = NULL, fit = NULL, arg = 'formula')
  formula_call('design', formula = formula_text(f), data = data, xlevels = xlevels, fit = fit, own = 1L,
               who = paste0('`', arg, '`'), arg = arg)$design

# 1 where `codes` (from 1) is 2, 3, ..., k: a category's treatment contrasts.
treatment_columns <- function (codes, k) {
  x <- outer(codes, seq_len(k)[-1L], '==') + 0
  matrix(x, length(codes))
}
