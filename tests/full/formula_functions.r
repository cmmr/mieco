# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# Shared by both tiers' test-formula.r: what mieco's R functions make of a
# formula (R/formula.r: the core's design), against R's own model.frame() and
# model.matrix() on the same formula and data, under mieco's rules: levels
# that occur, text by code point, treatment contrasts for every category.

R_ENV    <- new.env(parent = asNamespace('stats'))
R_ENV$ns <- splines::ns
R_ENV$bs <- splines::bs

# The categories of `d` as mieco has them. `logical`: only the values that
# occur (da_design(), batch_covariates()).
as_mieco <- function (d, logical = TRUE) {
  d[] <- lapply(d, function (x) {
    if (is.factor(x))               factor(as.character(x), levels = levels(x)[levels(x) %in% as.character(x)])
    else if (is.character(x))       factor(x, levels = sort(unique(x), method = 'radix'))
    else if (is.logical(x) && logical) factor(x, levels = c(FALSE, TRUE)[c(FALSE, TRUE) %in% x])
    else x
  })
  d
}

# R's design matrix of `f` (text) in `d`, with `assign` and `labels`; an
# error as NULL.
r_design <- function (f, d, intercept = NULL) {
  f <- eval(str2lang(f))
  environment(f) <- R_ENV
  old <- options(contrasts = c('contr.treatment', 'contr.treatment'))
  on.exit(options(old))
  suppressWarnings(tryCatch({
    mf <- stats::model.frame(f, d, na.action = stats::na.pass)
    for (v in names(mf)) if (is.numeric(mf[[v]]) && !all(is.finite(mf[[v]]))) stop('not finite')
    tt <- attr(mf, 'terms')
    if (!is.null(intercept)) attr(tt, 'intercept') <- intercept
    X  <- stats::model.matrix(tt, mf)
    list(X = X, assign = as.integer(attr(X, 'assign')), labels = as.character(attr(tt, 'term.labels')))
  }, error = function (e) NULL))
}

# mieco's, as the same list, or its error's message.
mieco_design <- function (expr) tryCatch(withCallingHandlers(expr, warning = function (w) invokeRestart('muffleWarning')),
                                         mieco_input_error = function (e) conditionMessage(e))

# The largest difference between two matrices of the same column names; Inf
# when these, or their shapes, differ.
off_by <- function (now, want) {
  if (!identical(dim(now), dim(want)) || (ncol(now) && !identical(colnames(now), colnames(want)))) return (Inf)
  if (length(now)) max(abs(now - want)) else 0
}

centre <- function (X) X - rep(colMeans(X), each = nrow(X))

# One formula through each of mieco's functions: what is wrong, as text.
# `exact`: the values must be the same to the bit (but for centring).
check_design <- function (f, d, exact = !grepl('scale\\(|poly\\(|ns\\(|bs\\(', f)) {

  n   <- nrow(d)
  tol <- if (exact) 0 else 1e-10
  bad <- character(0)
  say <- function (...) bad <<- c(bad, paste0(f, ': ', ...))
  one <- function (d) names(d)[vapply(d, function (x) !is.numeric(x) && length(unique(x)) < 2L, NA)]

  # da_design()
  want <- r_design(f, as_mieco(d))
  now  <- mieco_design(da_design(f, d, NULL, NULL, n, 'A model'))
  if (is.null(want)) { if (!is.character(now)) say('da_design() has a design, R has an error') }
  else if (is.character(now)) {
    if (ncol(want$X) && ncol(want$X) < n) say('da_design(): ', now)
  }
  else {
    if (off_by(now$X, want$X) > tol) say('da_design() is off by ', off_by(now$X, want$X))
    if (!identical(attr(now$X, 'assign'), want$assign)) say('da_design(): assign')
    if (!identical(attr(now$X, 'term.labels'), want$labels)) say('da_design(): labels')
    if (!identical(rownames(now$X), rownames(d))) say('da_design(): row names')
    WORST_OFF[['da_design']] <<- max(WORST_OFF[['da_design']], off_by(now$X, want$X))
  }

  # batch_covariates(): always with an intercept, which it leaves out.
  want <- r_design(f, as_mieco(d), 1L)
  now  <- mieco_design(batch_covariates(f, d, seq_len(n), n))
  if (is.null(want)) { if (!is.character(now)) say('batch_covariates() has a design, R has an error') }
  else if (is.character(now)) say('batch_covariates(): ', now)
  else if (off_by(now, want$X[, want$assign > 0L, drop = FALSE]) > tol) say('batch_covariates()')

  # model_design(): centred, without an intercept; a logical keeps both levels.
  want <- r_design(f, as_mieco(d, FALSE))
  now  <- mieco_design(model_design(d, f, n = n, allow_empty = TRUE))
  if (is.null(want)) { if (!is.character(now)) say('model_design() has a design, R has an error') }
  else if (is.character(now)) {
    if (length(want$labels)) say('model_design(): ', now)
  }
  else {
    W <- centre(want$X[, want$assign > 0L, drop = FALSE])
    if (off_by(now$x, W) > 1e-12 * max(1, abs(want$X))) say('model_design() is off by ', off_by(now$x, W))
    if (!identical(now$term_labels, want$labels)) say('model_design(): labels')
  }
  bad
}
WORST_OFF <- list(da_design = 0)
