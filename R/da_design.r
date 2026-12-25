# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#------------------------------------------------------------------------------
# The design of the differential-abundance model methods (ancombc(),
# ancombc2(), da_lm()): `data` aligned with the samples, `formula` turned
# into a model matrix with an intercept (unless removed) and treatment
# contrasts for every factor, as patsy's in scikit-bio. The formula and the
# matrix are the core's (R/formula.r).
#
# `groups` follows the convention of da_test(): with `formula`, the name of
# the term of interest (a column of `data` and a term of `formula`); alone,
# the same as `formula = ~ groups`: a column name of `data`, or one value
# per sample, which becomes the `data` column `group`.
#
#   formula, data, groups  As the methods' arguments.
#   labels, n              The samples' names (or NULL) and number.
#   what                   The method's name, for messages.
#   standardize            TRUE: centre and scale every numeric variable of
#                          `formula` (scale()) before the model matrix is
#                          made, as LinDA does (linda()).
#
# Returns a list:
#   X          n x P model matrix (assign and contrasts attributes kept).
#   formula    The formula used.
#   groups     The term of interest, or NULL.
#   intercept  0-based column of the intercept, or -1.
#   factors    One integer vector per factor with a main-effect term, for
#              C_ancombc: c(standard, rebase, L, level_col, codes) (see
#              src/core/ancombc.c).
#   data       `data`, one row per sample (with `group` from `groups`
#              values), its formula's variables as used.
#   terms      The model's terms (formula_model()'s list).
#   fit        The centres, knots, ... of the formula's functions, by which
#              formula_matrix() makes their columns at new values (lm_grid()).
#------------------------------------------------------------------------------
da_design <- function (formula, data, groups, labels, n, what, standardize = FALSE) {

  if (is.null(formula) && is.null(groups))
    stop_input(
      '`formula` or `groups` is required, such as `formula = ~ status + age` ',
      'or `groups = "status"`.', arg = 'formula' )

  if (!is.null(data) && is.null(dim(data)) && is.atomic(data)) {
    nms  <- names(data)
    data <- data.frame(group = data, stringsAsFactors = FALSE)
    if (!is.null(nms) && !anyDuplicated(nms)) rownames(data) <- nms
  }
  if (!is.null(data) && !is.data.frame(data)) {
    if (!is.matrix(data))
      stop_input('`data` must be a data.frame, matrix, vector, or factor.', arg = 'data')
    data <- as.data.frame(data, stringsAsFactors = FALSE)
  }

  idx <- NULL
  if (!is.null(data)) {
    dn  <- if (.row_names_info(data) > 0) rownames(data) else NULL
    idx <- match_rows(labels, n, dn, nrow(data), ref = '`counts`')
  }


  #--------------------------------------------------------
  # `groups`: a column name, or values (which become the
  # column `group`).
  #--------------------------------------------------------
  group_vals <- NULL
  if (!is.null(groups)) {

    if (!is.atomic(groups) || !is.null(dim(groups)))
      stop_input(
        '`groups` must be the name of a column of `data`, or a vector with ',
        'one value per sample.', arg = 'groups' )

    is_name <- is.character(groups) && length(groups) == 1L && !is.na(groups) &&
      !is.null(data) && groups %in% names(data)

    if (!is_name) {
      if (!is.null(formula))
        stop_input(
          '`term` must name the term of interest: a ',
          'column of `data` in `formula`.', arg = 'term' )
      if (!is.null(data) && 'group' %in% names(data))
        stop_input(
          '`data` already has a column named "group": give `groups` as the ',
          'name of a column of `data`.', arg = 'data' )
      group_vals <- per_sample(groups, 'groups', data, idx, labels, n, ref = '`counts`')
      groups     <- 'group'
    }

    if (is.null(formula))
      formula <- stats::as.formula(call('~', as.name(groups)), env = globalenv())
  }

  if (is.null(data)) {
    if (is.null(group_vals))
      stop_input('`data` is required: a data.frame of sample metadata.', arg = 'data')
    data <- data.frame(group = group_vals, stringsAsFactors = FALSE)
  }
  else {
    data <- data[idx, , drop = FALSE]
    if (!is.null(group_vals)) data[['group']] <- group_vals
  }


  #--------------------------------------------------------
  # The formula (text as an object too, without a left side),
  # and the design.
  #--------------------------------------------------------
  if (is.null(formula_text(formula)))
    stop_input('`formula` must be a formula, such as `~ status + age`.', arg = 'formula')
  if (is.character(formula))
    formula <- text_formula(formula, names(data), msg = '`formula` must be a formula, such as `~ status + age`.')
  if (length(formula) == 3L) {
    env     <- environment(formula)
    formula <- formula[-2L]
    environment(formula) <- if (is.null(env)) globalenv() else env
  }

  des <- formula_call(
    'da_design', formula = formula_text(formula), data = data, groups = groups,
    by = what, standardize = as.integer(standardize) )
  if (des$deficient)
    warning(
      'The design is rank deficient: some of its columns are combinations of ',
      'others, so their coefficients are not unique.', call. = FALSE )

  # The variables as the model has them: categories as factors, and numbers
  # standardized.
  for (v in des$terms$columns) {
    if (standardize && is.numeric(data[[v]])) data[[v]] <- as.vector(core_scale(as.matrix(data[[v]])))
    if (is.factor(des$frame[[v]])) data[[v]] <- des$frame[[v]]
  }

  # For the post-hoc tests: the terms, and the levels of each factor.
  X <- des$x
  dimnames(X) <- list(rownames(data), colnames(X))
  attr(X, 'term.labels') <- des$term_labels
  attr(X, 'xlevels')     <- if (length(des$xlevels)) des$xlevels else stats::setNames(list(), character(0))

  list(
    X         = X,
    formula   = formula,
    groups    = groups,
    intercept = des$intercept,
    factors   = des$factors,
    data      = data,
    terms     = des$terms,
    fit       = des$fit )
}



# Splits a random intercept, `(1 | id)`, from `formula`: list(fixed (the
# formula without it, or `formula` as given), random (the grouping
# variable's name, or NULL), term (the random term as written), rhs (NULL
# for a random intercept, else the random slopes' expression, such as
# `day` or `splines::ns(day, 2)`), diag (TRUE for `||`)). Shared by the
# mixed models: linda(), dirmult_lm(), maaslin3(), alpha_lm() and da_lm();
# with `slopes`, random slopes are accepted too (alpha_lm(), da_lm()):
# `(rhs | id)` and `(rhs || id)`, rhs an expression of one variable, with
# its intercept.
formula_random <- function (formula, slopes = FALSE) {

  txt <- formula_text(formula)
  if (is.null(txt)) return (list(fixed = formula, random = NULL))
  rnd <- formula_call('formula_random', formula = txt, slopes = as.integer(slopes))
  if (is.null(rnd$random)) return (list(fixed = formula, random = NULL))

  env   <- if (inherits(formula, 'formula')) environment(formula) else globalenv()
  fixed <- eval(str2lang(rnd$fixed))
  environment(fixed) <- env
  out   <- list(fixed = fixed, random = rnd$random, term = NULL, rhs = NULL, diag = FALSE)
  if (is.null(rnd$slopes)) return (out)
  list(fixed = fixed, random = rnd$random, term = str2lang(rnd$term), rhs = str2lang(rnd$slopes), diag = rnd$diag)
}


# The fixed formula with the random term added back: ~ g + (1 | id), or the
# random slopes' term as written.
formula_with_random <- function (fixed, random, term = NULL) {
  if (is.null(term)) term <- call('(', call('|', 1, as.name(random)))
  rhs <- call('+', fixed[[length(fixed)]], term)
  stats::as.formula(call('~', rhs), env = environment(fixed))
}


# Random slopes' columns (n x q, the intercept first) from `data`, and
# their names.
random_slope_z <- function (rnd, data) {
  Z  <- formula_call('formula_random', formula = paste('~ 1 +', code_text(rnd$term)), slopes = 1L, data = data)$z
  nm <- colnames(Z)
  attributes(Z) <- list(dim = dim(Z))
  list(Z = Z, names = nm)
}



# The term of interest of a model method. `groups` alone is the model
# `~ groups`, and its own term of interest; with `formula`, `term` names the
# term of interest. Returns what da_design() takes as `groups`.
da_term <- function (formula, groups, term) {

  if (!is.null(term)) {
    if (!is.null(groups))
      stop_input('Give `term` (with `formula`) or `groups` (alone), not both.')
    if (is.null(formula))
      stop_input(
        '`term` names a term of `formula`. Without a `formula`, give `groups`: ',
        'the model is then `~ groups`.', arg = 'term' )
    return (term)
  }

  if (!is.null(groups) && !is.null(formula))
    stop_input(
      'With `formula`, name its term of interest with `term`, not `groups`. ',
      '`groups` alone is the model `~ groups`.' )

  groups
}
