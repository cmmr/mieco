# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#------------------------------------------------------------------------------
# The design of the differential-abundance model methods (ancombc(),
# ancombc2(), da_lm()): `data` aligned with the samples, `formula` turned
# into a model matrix with an intercept (unless removed) and treatment
# contrasts for every factor, as patsy's in scikit-bio.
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
#   terms      The model frame's terms, whose `predvars` hold a spline's
#              knots: model.frame(terms, newdata) evaluates the design at
#              new values with the knots the samples placed (lm_grid()).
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
  # The formula.
  #--------------------------------------------------------
  env <- globalenv()
  if (is.character(formula) && length(formula) == 1L && !is.na(formula)) {
    f <- formula_lang(formula, names(data))
    if (!is.call(f) || !identical(f[[1]], as.name('~')))
      stop_input(
        '`formula` must be a formula, such as `~ status + age`.',
        backtick_hint(formula, names(data)), arg = 'formula' )
    formula <- eval(f)
    environment(formula) <- env
  }
  if (!inherits(formula, 'formula'))
    stop_input('`formula` must be a formula, such as `~ status + age`.', arg = 'formula')
  if (length(formula) == 3L) {
    env     <- environment(formula)
    formula <- formula[-2L]
    environment(formula) <- if (is.null(env)) globalenv() else env
  }

  tt <- tryCatch(
    stats::terms(formula, data = data),
    error = function (e) stop_input('Invalid `formula`: ', conditionMessage(e), arg = 'formula') )

  vars    <- all.vars(tt)
  missing <- vars[!vars %in% names(data)]
  if (length(missing))
    stop_input('Not found in `data`: ', name_list(missing), backtick_hint(formula, names(data), '.'), arg = 'formula')

  na <- vars[vapply(data[vars], anyNA, logical(1))]
  if (length(na))
    stop_input('Missing values (NA) in `data` column', if (length(na) > 1) 's', ': ',
         name_list(na), arg = 'data', columns = na, class = 'mieco_na_error')

  inf <- vars[vapply(data[vars], function (v) is.numeric(v) && !all(is.finite(v)), logical(1))]
  if (length(inf))
    stop_input('Infinite values in `data` column', if (length(inf) > 1) 's', ': ',
         name_list(inf), arg = 'formula')


  if (standardize) {
    const <- vars[vapply(data[vars], function (v) is.numeric(v) && !isTRUE(stats::sd(v) > 0), logical(1))]
    if (length(const))
      stop_input(
        'A numeric variable in `formula` has a single value, so it can\'t be ',
        'standardized: ', name_list(const), arg = 'formula' )
    for (v in vars) if (is.numeric(data[[v]])) data[[v]] <- as.vector(scale(data[[v]]))
  }


  #--------------------------------------------------------
  # Categorical variables: factors with treatment contrasts,
  # levels in their own order (factors) or sorted.
  #--------------------------------------------------------
  as_levels <- function (x) {
    if (is.factor(x))    return (factor(as.character(x), levels = levels(x)[levels(x) %in% as.character(x)]))
    if (is.logical(x))   return (factor(x, levels = c(FALSE, TRUE)[c(FALSE, TRUE) %in% x]))
    if (is.character(x)) return (factor(x, levels = sort(unique(x), method = 'radix')))
    x
  }
  for (v in vars) data[[v]] <- as_levels(data[[v]])

  mf <- if (standardize) suppressWarnings(stats::model.frame(tt, data, na.action = stats::na.pass))
        else stats::model.frame(tt, data, na.action = stats::na.pass)
  for (i in seq_along(mf)) mf[[i]] <- as_levels(mf[[i]])

  is_fac <- vapply(mf, is.factor, logical(1))
  one    <- names(mf)[is_fac][vapply(mf[is_fac], nlevels, integer(1)) < 2L]
  if (length(one))
    stop_input('A categorical variable in `formula` has a single value: ', name_list(one), arg = 'formula')

  ctr <- stats::setNames(rep(list('contr.treatment'), sum(is_fac)), names(mf)[is_fac])
  X   <- tryCatch(
    stats::model.matrix(tt, mf, contrasts.arg = if (length(ctr)) ctr),
    error = function (e) stop_input('Invalid `formula`: ', conditionMessage(e), arg = 'formula') )
  if (standardize && !all(is.finite(X)))
    stop_input(
      'The design has non-finite values. With `standardize = TRUE`, ',
      'functions in `formula` (such as log(x)) apply to the standardized ',
      'variables: use `standardize = FALSE`.', arg = 'formula' )

  P <- ncol(X)
  if (P == 0L)
    stop_input('`formula` has no terms.', arg = 'formula')
  if (n <= P)
    stop_input(
      what, ' needs more samples than design columns: ', n, ' sample',
      if (n != 1L) 's', ', ', P, ' column', if (P != 1L) 's', '.', arg = 'formula' )
  if (qr(X)$rank < P)
    warning(
      'The design is rank deficient: some of its columns are combinations of ',
      'others, so their coefficients are not unique.', call. = FALSE )


  #--------------------------------------------------------
  # Factors with a main-effect term (_r_fit_info()).
  #--------------------------------------------------------
  asg       <- attr(X, 'assign')
  fac       <- attr(tt, 'factors')
  ord       <- attr(tt, 'order')
  intercept <- if (attr(tt, 'intercept') == 1L) 0L else -1L
  factors   <- list()

  for (v in names(mf)[is_fac]) {
    if (!v %in% rownames(fac)) next  # nocov: mf's columns are tt's variables
    main <- which(fac[v, ] > 0 & colSums(fac > 0) == 1L)
    if (length(main) != 1L) next
    cols <- which(asg == main) - 1L
    L    <- nlevels(mf[[v]])
    if      (length(cols) == L - 1L) { standard <- 1L; lcol <- c(-1L, cols) }
    else if (length(cols) == L)      { standard <- 0L; lcol <- cols }
    else next  # nocov: a main effect has L - 1 or L treatment columns
    in_ia  <- any(fac[v, ] > 0 & ord > 1L)
    rebase <- as.integer(standard == 1L && !in_ia && intercept >= 0L)
    factors[[length(factors) + 1L]] <- as.integer(c(
      standard, rebase, L, lcol, as.integer(mf[[v]]) - 1L ))
  }


  #--------------------------------------------------------
  # The term of interest. The post-hoc tests check that it
  # is categorical, with at least three levels.
  #--------------------------------------------------------
  if (!is.null(groups)) {
    term <- match(groups, gsub('`', '', attr(tt, 'term.labels'), fixed = TRUE))
    if (is.na(term))
      stop_input('`groups` must be a term in `formula`: ', name_list(groups), ' is not.', arg = 'groups')
  }

  # For the post-hoc tests: the terms, and the levels of each factor.
  attr(X, 'term.labels') <- attr(tt, 'term.labels')
  attr(X, 'xlevels')     <- lapply(mf[is_fac], levels)

  list(
    X         = X,
    formula   = formula,
    groups    = groups,
    intercept = intercept,
    factors   = factors,
    data      = data,
    terms     = attr(mf, 'terms') )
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

  f <- formula
  if (is.character(f) && length(f) == 1L && !is.na(f)) {
    txt <- if (grepl('~', f, fixed = TRUE)) f else paste('~', f)
    f   <- tryCatch(eval(str2lang(txt)), error = function (e) NULL)
    if (inherits(f, 'formula')) environment(f) <- globalenv()
  }
  if (!inherits(f, 'formula')) return (list(fixed = formula, random = NULL))

  rhs   <- f[[length(f)]]
  split <- function (e)
    if (is.call(e) && identical(e[[1L]], as.name('+')) && length(e) == 3L)
      c(split(e[[2L]]), split(e[[3L]]))
    else list(e)
  parts <- split(rhs)
  bar   <- vapply(parts, function (e) any(all.names(e) %in% c('|', '||')), logical(1))
  if (!any(bar)) return (list(fixed = formula, random = NULL))

  bars <- if (slopes) c('|', '||') else '|'
  ok <- function (e) {
    if (!is.call(e) || !identical(e[[1L]], as.name('('))) return (FALSE)
    e <- e[[2L]]
    is.call(e) && any(vapply(bars, function (b) identical(e[[1L]], as.name(b)), logical(1))) &&
      length(e) == 3L && (slopes || identical(e[[2L]], 1)) && is.name(e[[3L]])
  }
  if (!all(vapply(parts[bar], ok, logical(1))) || sum(bar) > 1L) {
    if (!slopes)
      stop_input(
        'Of random effects, `formula` may have one random intercept, such as ',
        '`(1 | subject)`, of a column of `data`.', arg = 'formula' )
    stop_input(
      'Of random effects, `formula` may have one term, of columns of `data`: ',
      'a random intercept, such as `(1 | subject)`, or random slopes, such ',
      'as `(day | subject)`, `(day || subject)` or ',
      '`(splines::ns(day, 2) | subject)`.', arg = 'formula' )
  }
  if (all(bar))
    stop_input('`formula` must have at least one fixed effect besides `(1 | ...)`.', arg = 'formula')

  fixed <- Reduce(function (a, b) call('+', a, b), parts[!bar])
  out   <- stats::as.formula(call('~', fixed), env = environment(f))
  term  <- parts[bar][[1L]]
  inner <- term[[2L]]
  rhs   <- inner[[2L]]
  id    <- as.character(inner[[3L]])
  if (identical(rhs, 1))
    return (list(fixed = out, random = id, term = NULL, rhs = NULL, diag = FALSE))

  # Random slopes: one variable, and the intercept.
  tt <- tryCatch(stats::terms(stats::as.formula(call('~', rhs))), error = function (e) NULL)
  if (is.null(tt) || attr(tt, 'intercept') == 0L)
    stop_input(
      'Random slopes always have their random intercept: `', paste(deparse(term), collapse = ' '),
      '` must not remove it (no `0 +` or `- 1`).', arg = 'formula' )
  v <- all.vars(rhs)
  if (length(v) != 1L)
    stop_input(
      'Random slopes are of one numeric variable, such as `(day | subject)` ',
      'or `(splines::ns(day, 2) | subject)`; `', paste(deparse(term), collapse = ' '), '` has ',
      if (length(v)) paste(length(v), 'variables') else 'none', '.', arg = 'formula' )
  list(
    fixed = out, random = id, term = term, rhs = rhs,
    diag = identical(inner[[1L]], as.name('||')), env = environment(f) )
}


# The fixed formula with the random term added back: ~ g + (1 | id), or the
# random slopes' term as written.
formula_with_random <- function (fixed, random, term = NULL) {
  if (is.null(term)) term <- call('(', call('|', 1, as.name(random)))
  rhs <- call('+', fixed[[length(fixed)]], term)
  stats::as.formula(call('~', rhs), env = environment(fixed))
}


# Random slopes' columns (n x q, the intercept first) from `data`, and
# their names. The expression's knots (ns(), poly()) are placed on these
# samples, as the fixed part's.
random_slope_z <- function (rnd, data) {
  v <- all.vars(rnd$rhs)
  if (!v %in% names(data))
    stop_input('Not found in `data`: ', name_list(v), arg = 'formula')
  x <- data[[v]]
  if (!is.numeric(x))
    stop_input(
      'Random slopes are of a numeric variable: `', v, '` is ', class(x)[[1]],
      '. For a random intercept per level, use `(1 | ', v, ')`.', arg = 'formula' )
  if (anyNA(x))
    stop_input('Missing values (NA) in `data` column ', name_list(v), arg = 'data', columns = v, class = 'mieco_na_error')  # nocov: na_rule() has left out samples with NA in the random slopes' column
  Z <- tryCatch(
    stats::model.matrix(stats::as.formula(call('~', rnd$rhs), env = if (is.null(rnd$env)) globalenv() else rnd$env), data),
    error = function (e) stop_input('Random slopes `', paste(deparse(rnd$term), collapse = ' '), '`: ', conditionMessage(e), arg = 'formula') )
  q <- ncol(Z)
  if (q > 4L)
    stop_input(
      'Random slopes `', paste(deparse(rnd$term), collapse = ' '), '` have ', q, ' columns with ',
      'the intercept; at most 4 can be estimated here. Use fewer degrees of ',
      'freedom, or `||`.', arg = 'formula' )
  if (q < 2L || qr(Z)$rank < q)
    stop_input('Random slopes `', paste(deparse(rnd$term), collapse = ' '), '` vary too little to be estimated.', arg = 'formula')
  nm <- colnames(Z)
  attributes(Z) <- list(dim = dim(Z))
  storage.mode(Z) <- 'double'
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
