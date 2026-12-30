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

# The terms of a formula (or of its text, whose `~` may be missing), as a
# list: `labels`, `order`, `intercept`, `factors` (variables by terms: 0 not in
# it, 1 coded by contrasts, 2 in full), `variables` (columns by their names,
# `I()` by its text), `columns` (those of `data` that it names), `droppable`
# (the labels of the terms that no other contains) and `text`. `data`: its
# columns are what a `.` stands for. The left side is left out.
formula_model <- function (f, data = NULL)
  formula_call('model', formula = formula_text(f), data = data, own = 1L)$terms

# The same, or NULL for what isn't a formula of mieco's.
formula_model_or_null <- function (f, data = NULL) {
  txt <- formula_text(f)
  if (is.null(txt)) return (NULL)
  tryCatch(formula_model(txt, data), mieco_input_error = function (e) NULL)
}
