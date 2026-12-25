# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#------------------------------------------------------------------------------
# Model formulas and design matrices, as the core reads and makes them
# (src/core/formula.h, through src/r_formula.c), so that R, Python and the
# command line build the same design from the same text and data. A formula
# takes columns of `data`: names, `+ - : * / ^ %in%`, `.`, and the functions
# that the core itself defines and runs (`I()`, `log()`, `log2()`, `log10()`,
# `log1p()`, `exp()`, `sqrt()`, `abs()`, `scale()`, `poly()`, `ns()`, `bs()`,
# `cbind()`, `factor()`), never R's; and, where a function has them, `Condition()` and
# random terms such as `(1 | subject)`. A call of any other function is an input
# error (plans/formula_spec.md, sections 2, 5.5 and 11). Text
# columns' levels are sorted by code point, whatever the locale, and every
# category, ordered or not, gets treatment contrasts, whatever
# options("contrasts") says. (alpha_gam()'s formulas are mgcv's, and stay in
# R.)
#
#   formula_call()    one of the core's functions on formulas; its errors are
#                     input errors here.
#   formula_text()    a formula as text for the core.
#   formula_model()   its terms.
#   terms_at()        which terms some labels name.
#   terms_addable()   which terms can be added to some others (add.scope()).
#   formula_matrix()  the design matrix of a formula and data.
#   given_design()    that of the covariates `given`.
#   sorted_factor()   factor(), with a text's levels sorted by code point.
#   treatment_columns()  the indicator columns of a category's levels but the
#                     first.
#------------------------------------------------------------------------------


# `.what` of C_formula(), with its arguments by name. An error of the core's is
# raised as one of stop_input()'s.
formula_call <- function (.what, ...) {
  res <- .Call(C_formula, .what, list(...))
  e   <- res$error
  if (!is.null(e))
    stop_input(
      e$message, arg = e$arg, samples = e$samples, columns = e$columns,
      class = if (e$class != 'mieco_input_error') e$class )
  res
}


# A formula, or its text, as one string; NULL for anything else. Numbers are
# written so that they are read back as they were.
formula_text <- function (f) {
  if (is.character(f)) return (if (length(f) == 1L && !is.na(f)) as.vector(f))
  if (!inherits(f, 'formula')) return (NULL)
  attributes(f) <- NULL
  txt <- code_text(f)
  if (identical(tryCatch(str2lang(txt), error = function (e) NULL), f)) return (txt)
  paste(deparse(f, width.cutoff = 500L, control = c('keepNA', 'keepInteger', 'digits17')), collapse = ' ')
}

# An expression as one string.
code_text <- function (e) paste(deparse(e, width.cutoff = 500L, backtick = TRUE), collapse = ' ')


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


# Which of a model's term labels each of `x` names, as a label ("a:b"), a
# column's name ("Body Site"), or written another way ("b:a", "Body Site:a"):
# numbers, NA for none.
terms_at <- function (x, labels) {
  if (!length(x) || !length(labels)) return (rep(NA_integer_, length(x)))
  formula_call('model', formula = paste('~', paste(labels, collapse = ' + ')), keep_order = 1L, find = as.character(x))$at
}


# Of the terms of `labels`, the numbers of those that can be added to a model
# of the terms numbered `chosen`: every term they contain is in it.
terms_addable <- function (labels, chosen)
  formula_call('model', formula = paste('~', paste(labels, collapse = ' + ')), keep_order = 1L, `in` = as.integer(chosen))$at


# The design matrix of `f` in `data` (rows as they are, NA where a variable is
# missing), with its `assign`. With `xlevels`, a fit's levels by column, its
# columns are the fit's; and with `fit`, da_design()'s, so are the centres and
# knots of its functions (`scale()`, `poly()`, `ns()`, `bs()`). `arg`: the
# argument that errors name.
formula_matrix <- function (f, data, xlevels = NULL, fit = NULL, arg = 'formula')
  formula_call('design', formula = formula_text(f), data = data, xlevels = xlevels, fit = fit, own = 1L,
               who = paste0('`', arg, '`'), arg = arg)$design


# The design of the covariates `given`, a formula (or NULL: every column of
# `data`), without its intercept; a sample with a missing covariate is missing
# in every column. list(x (n x k), xlevels, fit, text (the formula, for new
# data)). With `xlevels` and `fit`, a fit's, `x` has the fit's columns, and its
# intercept.
given_design <- function (given, data, xlevels = NULL, fit = NULL) {
  res <- formula_call('given', formula = formula_text(given), data = data, xlevels = xlevels, fit = fit,
                      who = '`given`', arg = 'given')
  attributes(res$x) <- list(dim = dim(res$x), dimnames = list(NULL, colnames(res$x)))
  if (!is.null(given) && !'.' %in% all.vars(given)) res$text <- formula_text(given)
  res
}


# factor(x, exclude = exclude), but that a text's levels are sorted by code
# point, as everywhere in the core, not in the order of the session's locale.
sorted_factor <- function (x, exclude = NA) {
  if (!is.character(x)) return (factor(x, exclude = exclude))
  lev <- sort(unique(as.vector(x)), method = 'radix', na.last = if (anyNA(exclude)) NA else TRUE)
  factor(x, levels = lev, exclude = exclude)
}


# 1 where `codes` (from 1) is 2, 3, ..., k: a category's treatment contrasts.
treatment_columns <- function (codes, k) {
  x <- outer(codes, seq_len(k)[-1L], '==') + 0
  matrix(x, length(codes))
}


#' Model Formulas
#'
#' What the `formula` of a mieco function may hold. mieco reads formulas and
#' makes their design matrices itself, in its C core, so that one formula and
#' one table give the same model in R, in Python and on the command line. It
#' writes them as R does: `~ treatment * log(age)` is what it is for [lm()],
#' with the same columns of the same names. R's own functions are not called.
#'
#' @details
#'
#' **Terms.** A formula is one-sided, or its left side is ignored, and names
#' columns of `data`, never other variables of the R session. A name that is
#' not syntactic goes in backticks: `` ~ `Body Site` + age ``.
#'
#' | Written | Means |
#' | :------ | :---- |
#' | `a + b` | both terms |
#' | `a:b` | their interaction |
#' | `a * b` | `a + b + a:b` |
#' | `a / b` | `a + a:b`: `b` within `a` |
#' | `a %in% b` | `a:b` |
#' | `(a + b + c)^2` | the terms and their pairs |
#' | `- a` | without that term |
#' | `0 + a`, `a - 1` | without the intercept |
#' | `.` | every column of `data` |
#' | `Condition(a + b)` | what to remove first, where a function's help says so |
#'
#' and, where a function's help says so, random effects: `(1 | subject)`,
#' `(day | subject)`.
#'
#' **Functions.** These, and no others, may be called in a formula:
#'
#' | Function | Gives |
#' | :------- | :---- |
#' | `I(x^2)`, `I(a / b)` | arithmetic on numeric columns: `+ - * / ^ %% %/%` and parentheses |
#' | `log(x)`, `log(x, base)`, `log2()`, `log10()`, `log1p()`, `exp()`, `sqrt()`, `abs()` | as in R |
#' | `scale(x, center, scale)` | centred and divided by its standard deviation; each of the two may be `FALSE` or a number |
#' | `poly(x, degree)` | orthogonal polynomials, of `degree` columns; with `raw = TRUE`, the powers |
#' | `ns(x, df, knots, intercept, Boundary.knots)` | a natural cubic spline, as [splines::ns()] |
#' | `bs(x, df, knots, degree, intercept, Boundary.knots)` | B-splines, as [splines::bs()] |
#' | `cbind(lat, lon)` | several numeric columns as one variable |
#' | `factor(x)`, `as.factor(x)` | a numeric column, such as a year, as categories |
#'
#' `x` may itself hold arithmetic and those of the functions that give one
#' number per sample, as in `log(n / p)` or `poly(sqrt(depth), 2)`; every other
#' argument is a constant, written out (`knots = c(7, 14)`, not a variable
#' that holds the knots). The package may be named, as in `splines::ns(day,
#' 3)`. Where a function of a sample's value is no number, as `log(0)`, it is an
#' error.
#'
#' A call of any other function is an error, that names it. Add its values to
#' `data` as a column of their own, and name that:
#'
#' ```
#' meta$rank_ph <- rank(meta$ph)
#' permanova(dm, ~ rank_ph, meta)
#' ```
#'
#' `offset()` is an error too: none of these models has an offset.
#'
#' **Categories.** Factors, text and logical columns are categories, coded by
#' treatment contrasts: a column for every level but the first, the
#' reference. That goes for ordered factors as well, whatever
#' `options("contrasts")` says. A factor's levels come in its own order, those
#' of text in that of its characters' codes (digits, then capitals, then small
#' letters), whatever the language of the session. For another reference, make
#' the column a factor with that level first ([stats::relevel()]).
#'
#' **The exception** is [alpha_gam()], whose formula is given to the mgcv
#' package: it takes mgcv's smooth terms (`s()`, `te()`), offsets, and any
#' function of R's.
#'
#' @section Differences from R:
#' The columns of `poly()`, `ns()`, `bs()` and `scale()` are R's to about 12
#' digits; the others are the same numbers. (Knots at the ends of the values,
#' which many equal values can give, are moved inside as R 4.3 and later do.)
#' `factor(x)` takes no other arguments.
#'
#' @seealso [mieco_missing] for samples with missing values.
#'
#' @name mieco_formula
#'
#' @examples
#'
#'     dm   <- bray(iris[, 1:4])
#'     permanova(dm, ~ Species + log(Petal.Length), iris, by = 'terms')
#'
#'     # The same formula as text.
#'     permanova(dm, '~ Species + log(Petal.Length)', iris, by = 'terms')
#'
NULL
